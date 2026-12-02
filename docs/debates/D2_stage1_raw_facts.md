# Debate D2 — Stage 1 Raw-Facts-Only Input (Post-Cycle-1 Verified Evidence)

> **STRICT ZERO-ANCHORING NOTICE (`AGENTS.md` Rule 1):** This document contains **ONLY** raw verified Cycle 1 measurements, independent Opus L3 audit outcomes (`docs/verifications/V2_cycle1_experiments_audit.md`), verified literature updates, and exact mathematical/combinatorial observations. It intentionally contains **ZERO** Lead-proposed hypotheses, **ZERO** candidate Cycle 2 tracks, and **ZERO** mechanism hints.

---

## 1. Locked V1 Baselines (Unchanged `[V]`)
- **Weaire–Phelan (`A15`, $N=8$, $Pm\bar{3}n$):** continuum $S_{\text{cell}} = 5.28833899 \pm 10^{-8}$, verified PL UB `5.2883473131` (`M1 r4`). Per-cell areas: $2\times Z_{12}(0,12,0)$ at `5.256158`, $6\times Z_{14}(0,12,2)$ at `5.299066`; pressure gap $p_{12}-p_{14}=+0.166202$. Flat equal-vol Laguerre $S_{\text{Lag}} = 5.29695042$; $\Delta_{\text{relax}} = 0.008611$.
- **Kelvin (`BCC`, $N=2$, $Im\bar{3}m$):** continuum $S_{\text{cell}} = 5.30627602 \pm 10^{-8}$, verified PL UB `5.3062859734` (`M1 r5`). Flat $S_{\text{Lag}} = 5.31473970$; $\Delta_{\text{relax}} = 0.008464$.
- **Strict record gate to beat WP:** verified embedded equal-volume PL UB `< 5.28833898` AND like-for-like high-order quadrature continuum `< 5.28833899`.

---

## 2. Raw Verified Results from Spec S2 (Metric-Free FK & `s^k t` Intergrowths; Opus V2 Audited `[V]`)

### 2.1 A15 Shear/Stretch Stability
- Volume-preserving strains on `A15` ($E_g$ tetragonal $\epsilon_{\text{tet}}=\pm 0.02$, $T_{2g}$ shear $\gamma_{xy}=0.03$, combined): all strictly increase area ($\Delta S_{\text{SE}} = +3.84\times 10^{-4}$ to $+2.15\times 10^{-3}$). Both cubic quadratic strain moduli are strictly positive.

### 2.2 Frank–Kasper Alloy-XRD vs. Flat-Laguerre Metric-Unlocked Audit
| Phase | $N$ | Composition | $S_{\text{Lag}}$ | Opus-Audited Continuum $S_{\text{SE}}$ | $\Delta_{\text{relax}} = S_{\text{Lag}} - S_{\text{SE}}$ | Metric-Unlock Shift |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: |
| $\sigma$ (alloy XRD $a/c=1.90$) | 30 | $10 Z_{12}+16 Z_{14}+4 Z_{15}$ | `5.301523` | `5.294215` | `0.007308` | — |
| $\sigma$ (unlocked $a/c=1.908$) | 30 | $10 Z_{12}+16 Z_{14}+4 Z_{15}$ | `5.301443` | `5.2941954 ± 1e-6` | `0.007248` | `-2.0e-5` |
| H (alloy XRD $a:b:c=1:3.88:1$) | 15 | $5 Z_{12}+8 Z_{14}+2 Z_{15}$ | `5.304634` | `5.2966763 ± 1e-6` | `0.007957` | — |
| H (unlocked $b/a=3.728$) | 15 | $5 Z_{12}+8 Z_{14}+2 Z_{15}$ | `5.302790` | `5.2955041 ± 1e-6` | `0.007286` | **`-1.172e-3`** |
| Z (alloy XRD $c/a=0.993$) | 7 | $3 Z_{12}+2 Z_{14}+2 Z_{15}$ | `5.312914` | `5.306891` | `0.006023` | — |
| Z (unlocked) | 7 | $3 Z_{12}+2 Z_{14}+2 Z_{15}$ | `5.312333` | `5.3067285 ± 1e-6` | `0.005604` | `-1.63e-4` |
| C14 (unlocked) | 12 | $8 Z_{12}+4 Z_{16}$ | `5.327899` | `5.3242036` | `0.003695` | `-2.0e-6` |
| C15 (cubic) | 24 | $16 Z_{12}+8 Z_{16}$ | `5.327904` | `5.3242037` | `0.003700` | — |

- Metric unlocking of `H` removes Reddy et al.'s stretched alloy-XRD aspect ratio ($3.88 \to 3.728$, ideal square–triangle $2+\sqrt{3}=3.732$), matching an unrefereed public TCP catalogue (Kim Nov 2026 `[S]`: `Phys25 = 5.295503`); $\sigma$ still beats `H` by `-0.001309`.

### 2.3 Sadoc–Mosseri Periodic `s^k t` Series ($k=0..4$, $N = 8k+7$, $x_{15} = 2/(8k+7)$)
| $k$ | Structure | $N$ | $x_{15}$ | $S_{\text{Lag}}$ | Verified PL UB (`M1 r2`) | Opus Continuum $S_{\text{SE}}$ | $\Delta_{\text{relax}}$ | $(S_{\text{SE}} - S_{\text{WP}})/x_{15}$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0 | `fk_Z_opt` ($t$) | 7 | `0.28571` | `5.312333` | `5.306830` | `5.3067285` | `0.005604` | `+0.06436` |
| 1 | `fk_H_opt` ($st$) | 15 | `0.13333` | `5.302790` | `5.2956205` | `5.2955041` | `0.007286` | `+0.05374` |
| 2 | `skt_s2t` ($s^2t$) | 23 | `0.08696` | `5.300787` | `5.2931312` | `5.2930128` | `0.007774` | `+0.05375` |
| 3 | `skt_s3t` ($s^3t$) | 31 | `0.06452` | `5.299809` | `5.2919335` | `5.2918131` | `0.007996` | `+0.05385` |
| 4 | `skt_s4t` ($s^4t$) | 39 | `0.05128` | `5.299229` | `5.2912261` | `5.2911035` | `0.008125` | `+0.05391` |

- All three $s^2t, s^3t, s^4t$ are verified embedded (0 self-intersections), equal-volume, and stable; they beat $\sigma$, H, P, and Kelvin, but belong to the previously named Sadoc–Mosseri Appendix B family and confirm a strictly positive, non-decreasing defect slope $+0.0539\,x_{15}$ as $x_{15} \to 0^+$ (**H5 KILLED on `s^k t`**).
- From Kim (Nov 2026) `[S]` TCP catalogue (131 topologies, $\ge 15$ below Kelvin including `N56 = 5.294032 < sigma`), other TCP intergrowth defect slopes are also strictly positive (`sigma`: `+0.044`, `K`: `+0.047`, `F`: `+0.049`, `N56`: `+0.054`, `J`: `+0.059`).

---

## 3. Raw Verified Results from Spec S3 (Anti-Glass Laguerre Global Discovery; Opus V2 Audited `[V]`)

### 3.1 Regime A — Unconstrained Triclinic Equal-Volume Laguerre Multi-Start ($N \in \{3,4,5,6,7,8,9,10,12\}$)
- `790` local minima across `143` distinct topologies (36 starts for $N\le 8$, 24 for $N=9,10$, 18 for $N=12$).
- Unconstrained lowest flat $S_{\text{Lag}}$ rediscovered from random triclinic starts:
  - $N \in \{3,4,5,6,9,10,12\}$: BCC (`5.314740`, curved `5.3062762`).
  - $N = 7$: FK Z phase (`5.312644`, curved `5.306971`).
  - $N = 8$: Weaire–Phelan A15 (`5.296950`, curved `5.2883390`).
- **Lowest non-BCC, non-FK $F=13$ Laguerre basins discovered from unconstrained noise and audited in SE:**
  1. **`s3_uncon_N12_f13_0_curvedopt` ($N=12$, Opus V2 PASS-conditional for Level 2):**
     - Flat $S_{\text{Lag}} = 5.3176209$ (higher than flat BCC `5.314740`!).
     - Verified embedded PL upper bound (`M1 r3`, 0 self-intersections in 198,900 pairs, $\max |V_i-1| \le 8.1\times 10^{-15}$): **`5.3033423281`** (`-0.0029337` below Kelvin!).
     - Opus-audited continuum (`Lagrange p=4` on `r3`, two independent meshes agree to `4e-9`): **`5.3032764 ± 5e-7`** (`-0.0029996` below Kelvin, beats FK `P` phase `5.304074`).
     - **Curved relaxation drop:** **$\Delta_{\text{relax}} = 0.0143445$** (67% larger than `A15`'s `0.008611`, 3.9× larger than `C15`'s `0.003700`!).
     - **Stability:** strictly stable local minimum modulo 3 torus translation modes (Ritz gap `+3.70e-3` on `r3`, SE `saddle` = not a saddle, 4,000-step drift saturates with unchanged topology; min foam-face area `0.137`, min triple segment `0.321`).
     - **Exact combinatorics (primitive, $\gcd(1,2,4,5)=1$, centrosymmetric $P\bar{1}$ to `9e-6` with two occupied inversion centers at $Z_{12}$ and one $Z_{14}(2,8,4)$):**
       - Unique faces (`82` total): **`6 × 4-gon`, `60 × 5-gon`, `16 × 6-gon`** (0 triangles, 0 heptagons); $\langle F \rangle = 13.6667$, $F_{\text{rms}} = 0.6794$.
       - Cell inventory & measured individual relaxed normalized cell areas $S_i$ (at `M1 r2`):
         - `1 × Z12 (0, 12, 0)`: `S_i = 5.2582`
         - `2 × Z13 (1, 10, 2)`: `S_i = 5.2914`
         - `4 × Z14 (0, 12, 2)`: `S_i = 5.2944 – 5.2995`
         - `5 × Z14 (2,  8, 4)`: `S_i = 5.3166 – 5.3349`
       - **Exact 4-gon adjacency graph (6 squares):** a closed 3-cycle of three `Z14(2,8,4)` cells (`3` squares) + an open 4-cell chain `Z13(1,10,2) — Z14(2,8,4) — Z14(2,8,4) — Z13(1,10,2)` (`3` squares). The `1 Z12 + 4 Z14(0,12,2)` cells touch zero squares.
  2. **`s3_uncon_N12_f13_1_curvedopt` ($N=12$, does NOT beat Kelvin):**
     - Flat $S_{\text{Lag}} = 5.3202030$, verified PL UB `5.3064771`, continuum `5.306408` (`+1.3e-4` above Kelvin), **$\Delta_{\text{relax}} = 0.013795$**.
     - Inventory: `1×Z12(0,12,0) [5.2618] + 2×Z13(1,10,2) [5.2887] + 2×Z13(2,8,3) [5.3019] + 4×Z14(0,12,2) [5.2921–5.3034] + 1×Z14(2,8,4) [5.3347] + 2×Z15(2,8,5) [5.3561]`.
     - Note individual cell area of `Z13(1,10,2)` here is **`5.28868`** (lower than WP's `Z14(0,12,2)` barrel `5.29907`!).
  3. **`s3_uncon_N10_f13_0` ($N=10$):** `S_Lag=5.325889 -> S_SE=5.315182`, $\Delta_{\text{relax}} = 0.010707$, `2 Z12 + 4 Z13 + 4 Z15`, `gon={4:6, 5:48, 6:14}`.
  4. **`s3_uncon_N10_f13_1` ($N=10$):** `S_Lag=5.334119 -> S_SE=5.320947`, $\Delta_{\text{relax}} = 0.013173$, `2 Z13 + 6 Z14 + 2 Z15`, `gon={4:22, 5:16, 6:32}`.

### 3.2 Regime B — Curated Space-Group Wyckoff Scan (68 families, 14 space groups)
- Only 10 distinct topologies achieved $S_{\text{Lag}} < 5.45$; only 3 below `5.34`: `A15` (`5.296950`), `Ia-3d` `16a` (BCC supercell `5.314740`), and chiral **`beta-Mn` (`P4_132` `8c+12d`, $N=20$)** (`8×Z12 + 12×Z14(2,12,0)`, `gon={4:12, 5:120}`, zero hexagons): `S_Lag = 5.332527 -> S_SE = 5.321865`, **$\Delta_{\text{relax}} = 0.010662$** (zero $F=13$ cells, yet still large $\Delta_{\text{relax}}$ with 4-gons!).

### 3.3 Updated Primary/Mirror Literature Fact on Gabbrielli (2009) `P42a` (`[S+]`, Opus V2)
- Full text via mirror: Gabbrielli's `P42a` has **$N=14$ cells**, space group **`C12/c1`** (monoclinic; `"P42"` is a Swift–Hohenberg point-pattern label, not a space group), cost **`5.303`** (reported to 3 decimals), mean $F = 13.71$, inventory **`4×[1-10-2] (Z13) + 4×[1-10-3] (Z14) + 4×[2-8-4] (Z14) + 2×[0-12-2] (Z14)`** (zero $Z_{12}$). Note it shares 3 of its 4 cell types with our $N=12$ foam and near-ties its area (`5.303` vs `5.30328`).

---

## 4. Raw Verified Results from Spec S4 (Direct SE `pop_edge_to_tri` T1 Surgery on `A15`; Opus V2 Audited `[V]`)
- `A15` ($N=8$) has 4 symmetry-distinct triple-edge classes: `E0` (len `0.2772`, 8 edges, `14-14-14`), `E1` (`0.4137`, 24 edges), `E2` (`0.4811`, 48 edges), `E3` (`0.6300`, 12 edges).
- All `14/14` tested single and paired `pop_edge_to_tri` operations (all 4 edge classes on $N=8$, $\pm 15\%$ tetragonal stretches, paired/2x/4x/8x pops, and isolated $2\times 1\times 1$ $N=16$ supercell pops) collapsed the newly created triangular face(s) rapidly to zero area (area decays ~10× per 5 CG steps, `minE3 ~ 1e-9` at `r0`, independently confirmed at `r1` by Opus `0.263 -> 2e-10`).
- **Critical Opus V2 technical finding on S4:** Single `pop_edge_to_tri` on `E0` creates triangle-bearing $Z_{13}(f_3=1, f_4=0, f_5=9, f_6=3)$ cells, NOT quadrilateral-bearing $Z_{13}(f_4=1, f_5=10, f_6=2)$ cells; the paired pop left two triangles (`3:2`) rather than a clean triangle-free 4-gon; and Protocol `T1-B` (2–3/3–2 Pachner flip sequences on the dual Delaunay complex) was not executed.

---

## 5. Observed Empirical Regularities Across All Cycle 1 Data (Raw Numbers Only)
- **$\Delta_{\text{relax}} = S_{\text{Lag}} - S_{\text{SE}}$ varies by nearly 4× across equal-volume foams:**
  - `C14/C15` ($Z_{12}+Z_{16}$, 0 quads): `0.00370`
  - `Z` ($Z_{12}+Z_{14}+Z_{15}$, 0 quads): `0.00560`
  - `sigma` / `H` ($Z_{12}+Z_{14}+Z_{15}$, 0 quads): `0.00725 – 0.00729`
  - `s2t` / `s3t` / `s4t` ($Z_{12}+Z_{14}+Z_{15}$, 0 quads): `0.00777 – 0.00813`
  - `BCC` (6 quads/cell) & `A15` (0 quads): `0.00846 – 0.00861`
  - `beta-Mn` (`8 Z12 + 12 Z14(2,12,0)`, 12 quads, 0 hex, 0 $Z_{13}$): `0.01066`
  - `N10_f13_0`, `N10_f13_1`, `N12_f13_1`, `N12_f13_0` (sparse-quad + $Z_{13}$): **`0.01071`, `0.01317`, `0.01380`, `0.01434`**
- **No Cycle 1 structure beat Weaire–Phelan (`5.28833899`).** Best verified non-WP areas remain `s4t` (`5.2911035`, $+0.00276$ above WP) in the FK family, and `N12_f13_0` (`5.3032764`, $+0.01494$ above WP, $-0.00300$ below Kelvin) in the non-FK quadrilateral-bearing family.
