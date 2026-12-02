# Debate D6 — Stage 1 Raw Verified Facts Only (Cycle 4 Post-V5 Audit)

> **STRICT ZERO-ANCHORING PROTOCOL:** This document contains ONLY raw verified Cycle 4 observations (`S11`, `S12`, `S13`), exact independently audited measurements (`V5A` & `V5B`, Codex `gpt-6.2-sol` `xhigh`), exact mathematical/geometric constraints, open gates, and previously established facts from Cycles 1–3B. It contains **ZERO** Lead-proposed hypotheses, candidate research tracks, or search mechanisms.

---

## 1. Established Reference Baselines & Prior Verified Context (Cycles 1–3B)

- **Weaire–Phelan (`A15`, `Pm-3n`, $N=8$, $2\times Z_{12} + 6\times Z_{14}$, $f_4=0$):** Locked continuum estimate $S_{\text{WP}} = 5.28833899 \pm 10^{-8}$ `[V]`; certified pure-rational PL upper bound `5.28834731315` (`M1/r4`, 70,656 facets) `[P]`.
- **Kelvin (`BCC`, `Im-3m`, $N=2$, $2\times Z_{14}(6,0,8)$):** Locked continuum $5.30627602 \pm 10^{-8}$ `[V]`; pure-rational PL UB `5.30628597341` `[P]`.
- **Sadoc–Mosseri $s^k t$ TCP Intergrowths (`f4=0`, `n16=0`, $n_{15} = 2$ per primitive cell):**
  - `sigma` ($s^1 t$, $N=30$, $x_{15}=1/15$): `5.294196` `[V]`
  - `s^2 t` ($N=23$, $x_{15}=2/23$): `5.2930128` `[V]`
  - `s^3 t` ($N=31$, $x_{15}=2/31$): `5.29181207` (`p4/r2`, $\Delta E_{\text{wall}} = +0.1076654$ over $S_{\text{WP}}$) `[V]`
  - `s^4 t` ($N=39$, $x_{15}=2/39$): `5.2911035` `[V]`
  - `N56` (`I4_1/amd`, $N_{\text{prim}}=38$, $12 Z_{12} + 22 Z_{14} + 4 Z_{15}$, $c/a \approx 9.45$): fixed-lattice `p4/r2 = 5.29400647` (`M1/r3 = 5.29403453`, residual tetragonal stress drops `p4/r1` at $h=-0.001$ to `5.29400192`, quadratic estimate $\approx 5.294000$) `[V]`.
  - Linear excess slope along $s^k t$ and `N56`: $\Delta S / x_{15} \approx +0.0538$ per $Z_{15}$ fraction.
- **Lowest Known Compact Bulk Non-TCP Equal-Volume Periodic Foam (`s10_N12_f13_0_stressfree`, $N=12$, $P\bar{1}$, `1×Z12 + 2×Z13(1,10,2) + 4×Z14(0,12,2) + 5×Z14(2,8,4)`):** Locked continuum `5.3032499 ± 1e-7` `[V]`, pure-rational PL UB `5.30331576963` `[P]`, strictly below `C2/c` reconstruction of Gabbrielli `P42a` (`5.3033682 ± 5e-7`, `[P]` PL UB `5.30344103297`).
- **TCP Catalog Reference (`HyukdongKim/tcp-foam-catalog v1.3.0`, 136 catalogued structures covering Dutour Sikirić–Delgado-Friedrichs–Deza 2010 `n20` + 2012 `n21` + Shoemaker + alloys):** `A15` ($2\times Z_{12} + 6\times Z_{14}$) is the ONLY catalogued structure with $n_{15} = n_{16} = 0$.

---

## 2. Raw Verified Cycle 4 Facts — Spec S11 (`{Z12, Z14}` Local/Periodic Rigidity, Zipper, Twin Slabs, Lean 4)

All facts below are audited in `docs/verifications/V5_cycle4_audit.md` (`V5A-1`..`V5A-5`, `V5A-9`, and `V5B` backfill check).

### 2.1 Lean 4 Modules (`KelvinFoam/Z14Unique.lean`, `KelvinFoam/A15NoZ12Z12Rigidity.lean`)
- Both build cleanly under Lean `4.36.0` (`lake build +KelvinFoam.Z14Unique +KelvinFoam.A15NoZ12Z12Rigidity`, 0 errors, 0 `sorry`, 0 `native_decide`; axioms subset of `[propext, Classical.choice, Quot.sound]`).
- `Z14Unique.lean` (`[propext]` only): kernel-verifies finite disk-peeling enumerator runs returning unique `(0,12,0)` (`Z12`), empty `(0,12,1)` (`13`-hedron), and unique `(0,12,2)` (`Z14`), and rooted-code automorphism counts `120/60` (`Z12`) and `24/12` (`Z14`) (independently confirmed by dart-map extension `[P]`). Mathematical completeness/injectivity of disk peeling over all rotation systems is not quantified in Lean.
- `A15NoZ12Z12Rigidity.lean`:
  - Over the partial local chart/involution interface `SimpleFoamMap` (which does not include cell IDs, vertex-link sphericity, connectivity, or Euclidean realization):
    - Given `IsolatedZ12` (no `Z12–Z12` face), `MeridionalHexWaist` (no equatorial `(5,5)` `Z14` waist dart on any `Z14–Z14` hexagonal edge), and closure `nextD^6 a = a`, proves `unique_hex_waist_belt_A15`: the 6 waist-dart **classes** around a `Z14–Z14` hexagon must be one of the 3 rotations of `[Z12, M1, M2, Z12, M1, M2]`.
    - `z14_antipodal_4_blocked_bool` (axiom-free): finite lookup confirming that for each of the 12 antipodal hexagon dart pairs on `Z14`, prototype face adjacency blocks exactly 4 of the 6 pentagonal waist slots (`slots 1, 2, 4, 5`).
    - `finite_exact_stoichiometry_1_to_3`: arithmetic proof deriving $n_{14} = 3 n_{12}$ given explicit dart-count hypotheses (`60 n12` total `Z12` darts and `20 n14` `Z12`-facing `Z14` darts).
  - **Explicit 576-dart 8-cell counterexample (`lobell8Sigma`):** Independently proved `[P]` from the 576 dart entries to form a connected closed orientable 8-cell 3-manifold with **$V=48, E=96, F=56, N=8$**, **$H_1(\mathbb{Z}) = \mathbb{Z}$**, all **$K_4$ vertex links**, **`0` self-contacts**, **`32` equatorial `Z14` hex-waist incidences** (violating `MeridionalHexWaist` while vacuously satisfying `IsolatedZ12`). Every one of the $\binom{8}{2} = 28$ unordered cell pairs shares **exactly 2 faces** (`28 × 2 = 56`), so the quotient **fails cell simplicity** (double-contact quotient) and cannot be a translation torus or a smooth right-angled hyperbolic 3-manifold (3 right-angled cells per edge give $3\pi/2 < 2\pi$).
  - **Open status (`V5A-1`, `V5A-9`):** Full arbitrary-$N$ universal-cover rigidity of `A15` in Euclidean $\mathbb{R}^3$ (or flat 3-tori $\mathbb{T}^3$) remains **unproved**.

### 2.2 Arm 1 Fixed-Seed Waist-Belt Backtracking (`151` Belts)
- All `151` rotation-canonical length-6 `no-Z12-Z12` waist belts around a `Z14–Z14` hexagon were tested under fixed-seed creation (separate cells `A, B` and fresh unassigned waist cells; DFS branches over unused equal-degree half-faces of existing cells plus fresh representatives; 5-solution limit, 0 node-capped).
- `139/151` terminated in contradiction with `0` completions; `12/151` reached the `5`-solution cap (`Belt 0` = `A15` class word `0-1-2-0-1-2`, zero equatorial `Z14` waist edges; `11` non-`A15` belts all containing equatorial `Z14` waist edges).
- Independent examination of the first full C leaf for `Belt 0` (`16` cells, $V=92, E=184, F=108$, zero equatorial `Z14` waist edges) yielded **$H_1(\mathbb{Z}) = \mathbb{Z}/4 \oplus \mathbb{Z}/4$** (a closed 16-cell manifold failing the translation-torus guard even with the meridional `A15` belt!). With a 1,000-solution limit, `Belt 0` reaches 1,000 completions at 246,286 nodes and `Belt 128` at 7,219 nodes.
- `V5A-3`: Because seed creation instantiates fresh waist cells rather than branching on arbitrary pre-seed identifications, Arm 1 does not discharge `V4B B1` over arbitrary pre-seed quotients.

### 2.3 Arm 2 Periodic Zipper (`fast_foam_zipper.c`) & Sweep `11C` Flat Probes
- `V4B B4` unanchored self-gluing root fix and propagation queue bound ($< 2\,\mathrm{MAX\_D}$) verified `[V/P]`.
- **Exact Uncapped Periodic Horizon = `N = 12` in BOTH modes (`[V]` independently replayed across all `78` restricted + `90` unrestricted low-$N$ tuples at `budget = 3,000,000`, `max_sols = 4`):**
  - `11A_noZ12` (`N=1..28`, `406` tuples): `180` exhaustive, `226` capped (first cap at $N=13$: `4` capped tuples). Exact `N = 1..12` uncapped: **`A15 (2,6)` is the UNIQUE $b_1 \ge 3$ solution (`0` non-`A15`)**.
  - `11A_unrestricted` (`Z12–Z12` allowed, `N=1..28`, `434` tuples): `176` exhaustive, `258` capped (first cap at $N=13$: `6` capped tuples). Exact `N = 1..12` uncapped: **`A15 (2,6)` is the UNIQUE $b_1 \ge 3$ solution (`0` non-`A15`)**.
  - `11B_targeted` (`N=29..36`, $n_{14}/n_{12} \in [2,4]$, `74` tuples, `budget = 60,000`): `74/74` capped, `0` non-`A15` found. No universal search conclusion extends beyond $N = 12$.
- **Positive-control certificates (`V5A-4` backfill `[P/V]` verified):** All 8 recovered control witnesses (`3` restricted `A15`, `3` unrestricted `A15`, `2` restricted index-2 `2×A15` covers matching sublattices $x+y+z \equiv 0 \pmod 2$ and $y+z \equiv 0 \pmod 2$) are persisted with complete `sigma`, `mates`, and integer `gains`; all 8 satisfy $H_1(\mathbb{Z}) = \mathbb{Z}^3$ and Smith invariants `(1, 1, 1)`.
- **Pure-`Z14` accepted gluing leaves across `N = 1..12` (un-deduplicated under global isomorphism):** **`1,172,708`** total, split **`1,118,254 / 53,952 / 502 / 0`** across modular $b_1 = 0, 1, 2, \ge 3$ (growing roughly $\sim 2.18^N$ per unit increase in $N$: `48, 192, 542, 1388, 2724, 6228, 12852, 28962, 63860, 135264, 289116, 631532`).
- **Sweep `11C` (`25` explicit `(100)/(110)/(210)` flat Laguerre probes):** Pristine `(110)` $N=32$ and `(210)` $N=40$ reproduce `A15` (`S_Lag = 5.2969504173`, `0` quads). Of `23` faulted seeds, `4` have exact site coincidences and all `19` instantiated Laguerre complexes produce quads (`8..86` quad half-faces, `S_Lag = 5.378..5.786`). No Plateau SE relaxation or `N=12, 20` slabs were run in `11C`.

---

## 3. Raw Verified Cycle 4 Facts — Spec S12 (`3D A15` $\Delta N = \pm 1$ Point-Defect Spectroscopy)

All facts below are independently audited in `docs/verifications/V5_cycle4_audit.md` (`V5B-1`..`V5B-6`).

### 3.1 Calibration Controls (`G0-2`)
- `cal_A15_2x2x1_N32` ($N=32$): `M1/r2 = 5.2884616263`, independent `p4/r2 = 5.2883390012` (`vol_err = 8.0e-15`, `0` intersections, `184` exact $K_4$ links, `0` `>3`-sheet edges).
- `cal_A15_2x2x2_N64` ($N=64$): `M1/r2 = 5.2884617912`, independent `p4/r1 = 5.2883389972` (`vol_err = 1.6e-14`, `0` intersections, `368` exact $K_4$ links, `0` `>3`-sheet edges).
- `cal_s3t_1x1x4_N31` ($N=31$): `M1/r2 = 5.2919270435`, independent `p4/r2 = 5.2918120667` (`vol_err = 1.4e-14`, `0` intersections, `178` exact $K_4$ links, $\Delta E_{\text{wall}} = +0.1076654$). Note (`V5B-1`): this `p4/r2` area is `3.24e-8` below the sealed lower endpoint `5.29181210` (and $\Delta E$ is `4.60e-6` below `+0.107670`) because `p4/r2` lowered energy slightly relative to Cycle 2's `p3` benchmark (`5.29181308`). The script passed its own looser `2e-5` tolerance; formal sealed `G0-2` / `PASS`/`KILL` gates are therefore kept open.

### 3.2 Ten-System Canonical Point-Defect Matrix (`5` Parent Orbits × `2` Supercells)
- **Parent orbits in implemented Hall 520 orientation (`V5B-2`):** `Vac-Z12` removes occupied `2a` `(0,0,0)`; `Vac-Z14` removes occupied `6c` `(1/4,0,1/2)`; `Int-V1a-16i` inserts at rounded `16i` `(0.21,0.21,0.21)` (`Z12 + 3 Z14`, within `2.0e-5` of exact equal-volume dual vertex); `Int-V1b-24k` inserts at rounded `24k` `(0,0.1575,0.3150)` (`Z12 + 3 Z14`, within `2.0e-5`); `Int-V2` inserts at empty `6d` `(0,1/4,1/2)` (`4 Z14`). In `2×2×1`, anisotropic short-axis symmetry splits `6c, 24k, 6d` into multiple sub-orbits; each `2×2×1` run samples one representative.
- **Optimization & Relaxation Scope (`V5B-3`, `V5B-4`):** All `200` SHA-256-seeded `L-BFGS-B` Laguerre starts (`20`/system, moving `14` or `16` core sites + 5D exact $\det(\exp S)=1$ strain) achieved usable inner equal-volume solves and exited at their outer function-evaluation caps (`maxfun = 700/550`). `26` selected basins were polished and relaxed in SE (`M1/r2` + T1 check + 25-eval `r1` Powell strain; `b0` additionally ran `p4/r2` for $N \le 33$ or `p4/r1` for $N \ge 63$; `b0` small cells also ran `M1/r3`, retaining identical face-vector spectra).
- **Embedding & Exact $K_4$ Plateau Audit (`V5B` independent verification of all `36` dumps):**
  - **`24/26`** defect basins have **`0` improper periodic triangle intersections**, `max_vol_rel_err <= 7.25e-14`, **`0` edges with $>3$ sheets**, and **100% exact reduced simple $K_4$ vertex links** at every junction vertex!
  - **`2/26`** (`Vac-Z12 N63 b2` and `Vac-Z14 N63 b2`) failed with `2` and `16` improper intersections and are cleanly excluded.
- **Complete Best-Basin Spectroscopy Table (incorporating `V5B` independent `p4` replays & sealed 1-neighbor `N_core`):**

| System (Best Basin) | $N$ | M1/r2 $S$ | Curved `p4` $S$ (level) | $\Delta E_{\text{def}} = N(S - S_{\text{WP}})$ | Changed Cells | Sealed $N_{\text{core}}$ | $\Delta e_{\text{core}} = \Delta E / N_{\text{core}}$ | Quad Half-Faces | Exact $K_4$ Links |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Vac-Z12` (`2×2×1`, `b0`) | 31 | `5.3135905` | `5.3133555` (`p4/r2`) | **`+0.77551`** | 8 | 28 | `0.02770` | 20 | 180 |
| `Vac-Z14` (`2×2×1`, `b0`) | 31 | `5.3108092` | **`5.3106133`** (`p4/r2`) | **`+0.69050`** | 11 | 29 | `0.02381` | 12 | 179 |
| `Int-V1a-16i` (`2×2×1`, `b0`) | 33 | `5.3113497` | `5.3111550` (`p4/r2`) | **`+0.75293`** | 6 | 24 | `0.03137` | 10 | 191 |
| `Int-V1b-24k` (`2×2×1`, `b0`) | 33 | `5.3097924` | `5.3095925` (`p4/r2`) | **`+0.70136`** | 10 | 28 | `0.02505` | 16 | 191 |
| `Int-V2-6d` (`2×2×1`, `b0`) | 33 | `5.3097862` | `5.3095860` (`p4/r2`) | **`+0.70115`** | 10 | 28 | `0.02504` | 16 | 191 |
| `Vac-Z12` (`2×2×2`, `b1`) | 63 | `5.3021430` | `5.3019674` (`p4/r1`, `V5B`) | **`+0.85859`** | 6 | 40 | `0.02146` | 8 | 363 |
| `Vac-Z14` (`2×2×2`, `b0`) | 63 | `5.3001151` | **`5.2999392`** (`p4/r1`) | **`+0.73081`** | 14 | 53 | `0.01379` | 18 | 364 |
| `Int-V1a-16i` (`2×2×2`, `b0`) | 65 | `5.3011106` | `5.3009174` (`p4/r1`) | **`+0.81760`** | 12 | 54 | `0.01514` | 24 | 375 |
| `Int-V1b-24k` (`2×2×2`, `b0`) | 65 | `5.3005116` | `5.3003496` (`p4/r1`) | **`+0.78069`** | 8 | 41 | `0.01904` | 10 | 374 |
| **`Int-V2-6d` (`2×2×2`, `b0`)** | **65** | **`5.2993463`** | **`5.2991838`** (`p4/r1`) | **`+0.70491`** | **13** | **49** | **`0.01439`** | **16** | **375** |

- **Quantitative Observations from `S12`:**
  1. Every single one of the `24` embedded defect basins has strongly positive formation energy $\Delta E_{\text{def}} \in [+0.69050, +0.94759]$, exceeding the 2D `s3t` stacking-fault wall energy (`+0.10767`) by **$> 6.4\times$**.
  2. Every single one of the `24` embedded defect basins retains physical quadrilateral faces (`8..24` quad half-faces, `is_tcp = False`) after T1-enabled SE relaxation; `0/24` relaxed to a quad-free TCP shell. For example, `Int-V2-6d` (`N=65`) has `12 Z12 + 40 Z14` (pristine A15 matrix) plus `8×Z13(0,1,10,2,0,0) + 4×Z15(0,1,10,4,0,0) + 1×Z12(0,4,4,4,0,0)`; `Int-V1b-24k` (`N=65`) has `14 Z12 + 43 Z14 + 1 Z15(0,0,12,3,0,0) + 2 Z13(0,1,10,2,0,0) + 1 Z12(0,2,8,2,0,0) + 3 Z15(0,1,10,4,0,0) + 1 Z10(0,3,6,1,0,0)` (no 7-gons).
  3. **`9` embedded `M1/r2` quad-bearing defect basins** lie below `5.30325` (`s10_N12_f13_0_stressfree`), and **`2`** break `5.300` (`Int-V2-6d N=65` already `5.299346` at PL `M1/r2` and `5.299184` at `p4/r1`; `Vac-Z14 N=63` `5.299939` at `p4/r1`) purely via $1/N$ dilution $S_N = S_{\text{WP}} + \Delta E(N)/N$.
  4. **Residual PL lattice stress (`V5B-4`):** Trace-free PL strain-derivative Frobenius norm on the 6 headline dumps is `0.001023..0.008782` (vs `~2e-7` for pristine A15); probing `-0.001` along the normalized stress gradient on the 3 large headline cells lowers re-relaxed `M1/r2` area by `2.28e-7 .. 8.18e-6`. Note also that in `2×2×2`, the 1-neighbor core covers `40–54` of the `63–65` cells (finite-size elastic/periodic-image overlap remains nonzero; $\Delta E_{\text{def}}$ changes by `+0.0038` on `Int-V2` and `+0.040..+0.083` on the other 4 orbits between `2×2×1` and `2×2×2`).

---

## 4. Raw Verified Cycle 4 Facts — Spec S13 (`S9-B` Non-Regular Tier-3 Diagnostic & Repaired Wyckoff Sweep)

All facts below are independently audited in `docs/verifications/V5_cycle4_audit.md` (`V5A-6`..`V5A-9` and `V5B` backfill check).

### 4.1 Part A — `G0-3A` Exact Rational $\mathbb{Q}$ Tier-3 Regularity Proof & Topology-Locked `A1`/`A2`
- **`G0-3A` (`s9b_nr_014`, $N=12$, sole survivor of Cycle 3B's `52` flip-annealed Tier-1 non-regular duals):**
  - Under `330`-step topology-locked SE (`NO t; NO o; NO u; NO r;`), `g03a_nr014_se.dmp` preserves signed incidence and equilibrates at `S = 5.312586254585`, `vol_err = 5.6e-15`, `min_edge = 0.082424`, `0` improper intersections across `9,195` overlapping AABBs `[V]`.
  - **Independently PROVED `[P]` over exact rational $\mathbb{Q}$ (`fractions.Fraction`):** At its unwrapped SE-relaxed cell centroids (`max_disp = 0.1894` from original perturbed coordinates), the abstract periodic triangulation $\mathcal{T}_{014}$ (`70` oriented tets, `140` two-sided ridges, `12` spherical links, exact signed volume sum `= |det P|`) is **Tier-3 regular** (realizable as a strict weighted-Delaunay / Laguerre dual): `min_tet_det_Q = 0.53680864`, Schur-complement height margin `+0.23855039`, reversed-side height margin `+0.18161709`, and exact radical-center power check over all **`53,480` non-incident periodic site images** confirms strictly higher power everywhere (smallest positive power gap `+0.18161709 > 0`)!
- **`A1` (`10` collapsed Cycle 3B topologies, incl. `s9b_nr_004` $N=8$ & `s9b_nr_020` $N=14$) & `A2` (`10` primal-co-adapted non-regular topologies, $N \in \{12, 14\}$):**
  - All `10` `A2` adapted placements (`X_adapted`, `P`, `tets_serialized`, sorted ridge keys, exact `Fraction` Farkas multipliers persisted via `V5A-6`) are independently **PROVED `[P]` fixed-site Tier-1 non-regular over exact $\mathbb{Q}$**, with exact height upper bounds in `[-0.368455, -0.066508]` (all `< -0.05`).
  - Under `330`-step strictly topology-locked SE (`NO t; NO o; NO u; NO r;`, signed incidence verified preserved on all `20/20` dumps; pre-SE smoothing moved vertices toward wrapped neighbor averages without tangential projection), **`19/20` pinched below `min_edge = 1e-4` (`5.5e-14 .. 2.8e-5`) and/or developed improper periodic intersections (`2..334`)**.
  - The **ONLY** positive-edge survivor among all `20` dumps is `A2 nr014` (`S = 5.3125866`, `min_edge = 0.08234`, `0` intersections) — whose abstract triangulation $\mathcal{T}_{014}$ is `G0-3A`'s exact $\mathbb{Q}$-regular topology. Total qualifying Tier-3 non-Laguerre survivors `< 5.305` in the executed sample = **`0`**.

### 4.2 Part B — `G0-3B` Repaired Crystallography & `178`-Family Wyckoff Sweep
- **`G0-3B` (`[V/P]`):** All `16` affine operator sets match Spglib Hall settings (`#194 P6_3/mmc` with `c/2` glide reproduces `C14` $N=12$ `8 Z12 + 4 Z16` at `S_Lag = 5.3279034`, `S_r2 = 5.3242826`, `vol_err = 5.6e-15`, `0` intersections; `#131 4k = (x,1/2,1/2)` mult `4`; `#214 24g/24h` distinct `12`-site primitive orbits; basis-specific 27-image minimum-image helper proved exact for primitive hex & obverse rhombohedral bases; cross-process SHA-256 catalog determinism confirmed).
- **`178`-family `4–9` DOF sweep across all `4` crystal systems (`15` eligible space groups; cubic `Ia-3d` requires $\ge 64$ primitive sites for `4` DOFs):**
  - `164/178` returned usable inner Laguerre solves (`160` unambiguous population matches, `4` floating orbit-deduplication site drops, `14` failures). `1,424` start slots logged (`48` init-rejected, `607` eval-limit exits, `22` abnormal, `2` iter-limit, `745` stage-1 success flags including flat penalty hits; stage-2/basin-hop exits not separately logged).
  - **`0/164`** usable Laguerre endpoints were TCP — notably, unseeded 8-start random `L-BFGS-B` on the nominal $\sigma$ family (`P4_2/mnm 2a+4f+8i+8i+8j`) returned non-TCP at `S_Lag = 5.532036` rather than finding the known `sigma` basin (`S_Lag = 5.301338`).
  - Measured SE `M1/r2` finalists: `I4_1/amd::16h+16h+16h` (`N=24`, `S_r2 = 5.3070794`, `vol_err = 1.67e-14`, `0` intersections, `0` `>3`-sheet edges — a `24`-cell supercell of the Kelvin `Z14(0,6,0,8)` foam!); `P6_3/mmc::2d+4f+6h+12k` (`N=24`, collapsed, improper intersections + `48` four-sheet edges); `Pm-3n::12f+16i+24k` (`N=52`, `S_r2 = 5.349090`, `48` four-sheet edges); `R-3m::18g+18h+18h+3b` (`N=19`, `S_r2 = 5.370806`, `24` four-sheet edges & `15` non-$K_4$ junctions).
  - **Open status (`V5A-8`, `V5A-9`):** Zero measured basins crossed `5.2920` (TCP) or `5.3020` (non-TCP), while `V4B B6/B8` remain **partially addressed** and formal sealed `G9-B` closure remains **open** pending strict generic-population enforcement, complete stage-2/kick logging, and a seeded $\sigma$ optimizer sensitivity check.

---

## 5. Raw Summary of Executed Measurements & Open Verification Status

1. **Best Measured `S_cell` Through Cycle 4:** Across all independently audited equal-volume periodic foams through Cycle 4 (`A15`, `sigma`, `H`, `Z`, `C14`, `C15`, `s^2t`, `s^3t`, `s^4t`, `N56`, unconstrained Laguerre `N <= 16`, `178` Wyckoff families, `52` non-regular flip duals + `20` topology-locked replays, and `10` `A15` $\Delta N = \pm 1$ defect systems at $N \in \{31,33,63,65\}$), **zero** structures have achieved $S < S_{\text{WP}} = 5.28833899$.
2. **Combinatorial `{Z12, Z14}` Measured Boundaries:** `A15 (2,6)` is the unique $b_1 \ge 3$ solution uncapped through $N = 12$ (both `no-Z12-Z12` and unrestricted), while pure-`Z14` closed 3-manifold gluing leaves grow as $\sim 2.18^N$ (`1,172,708` leaves by $N = 12$, all $b_1 \le 2$), `Belt 0` admits a 16-cell $H_1 = \mathbb{Z}/4 \oplus \mathbb{Z}/4$ leaf, and `Belt 128` admits a non-cell-simple 8-cell $H_1 = \mathbb{Z}$ leaf. All `V5A` sealed arbitrary-$N$ rigidity and discovery gates remain open.
3. **Measured `A15` Excess-Area Scale Comparison:**
   - `s^k t` / `N56` (`f4 = 0`, quad-free TCP with $Z_{15}$): $\Delta E \approx +0.1077$ per `2×Z15` unit ($+0.0538$ per $Z_{15}$).
   - Executed $\Delta N = \pm 1$ `A15` point-defect matrix (`Vac-Z12`, `Vac-Z14`, `Int-16i`, `Int-24k`, `Int-6d`, quad-bearing non-TCP): $\Delta E_{\text{def}} \in [+0.6905, +0.9476]$ ($\approx 6.4\times$ to $8.8\times$ the `s^3 t` excess), retaining `8..24` quad half-faces in exact simple-$K_4$ Plateau complexes, with 1-neighbor core size $N_{\text{core}} = 24..29$ (at $N=31,33$) and $40..54$ (at $N=63,65$).
   - Unseeded random `8`-start `L-BFGS-B` on `178` Wyckoff families (`4–9` DOFs) returned `0/164` TCP basins (including missing the known `sigma` basin in `P4_2/mnm 2a+4f+8i+8i+8j` at `5.532` vs `5.301`), while `19/20` locked non-regular duals pinched/intersected and the sole positive-edge survivor (`s9b_nr_014`) was proved `[P]` Tier-3 regular over $\mathbb{Q}$.
