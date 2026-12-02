# Debate D2 — Stage 1 Unanchored Abduction Synthesis (Post-Cycle-1)

**Date (UTC):** 2026-12-02 | **Role:** Unanchored Abduction Partner (`gemini-4-carbon-high`)  
**Basis:** Strictly `docs/debates/D2_stage1_raw_facts.md` (`[V]` Cycle 1 S2/S3/S4 + Opus V2 audit; zero pre-seeded tracks).

---

## 1. Post-Cycle-1 Status of D1 Hypotheses & Emergent Structural Regularities

### Updated Status of D1 Hypotheses (`H1`–`H6`)
- **`H1` (Null / WP Optimality) — STRENGTHENED (`SURVIVES`):** Weaire–Phelan (`5.28833899`) proved strictly shear/stretch-stable (`A15` $E_g, T_{2g}$ moduli $>0$), holding a `-0.00276` lead over the best FK challenger (`s4t`: `5.2911035`) and `-0.01494` over the best non-FK challenger (`N12_f13_0`: `5.3032764`).
- **`H2` (Metric-Locking Artifact) — CONFIRMED ON `H`, KILLED AS WP-BEATER:** Unlocking lattice metrics fixed Reddy et al.'s stretched `H` phase (`b/a: 3.88 -> 3.728`, $\Delta S_{\text{SE}} = -1.172\times 10^{-3}$ to `5.2955041`), but shifted $\sigma$ (`-2.0e-5`), `Z` (`-1.63e-4`), and `C14` (`-2.0e-6`) negligibly, leaving $\sigma$ ahead of `H` by `-0.001309`.
- **`H5` (Dilute-$Z_{15}$ 1D Intergrowth Screening) — FALSIFIED (`KILLED`):** Across Sadoc–Mosseri `s^k t` ($k=1..4$, $N=15..39$), $(S_{\text{SE}} - S_{\text{WP}})/x_{15}$ converges to a strictly positive, slightly rising plateau (`+0.05374` $\to$ `+0.05391`) as $x_{15} \to 0^+$, matched across Kim's 131-TCP slopes (`+0.044` to `+0.059`). Planar $Z_{15}$ sheets act as positive-tension walls.
- **`H3` & `H4` (Low-Dispersion Laguerre & $F=13$ Sparse-Quad Bridge) — REFINED BY `N12_f13_0`:** Unconstrained triclinic Laguerre ($N \le 12$) discovered a strictly stable centrosymmetric $P\bar{1}$ $N=12$ foam (`N12_f13_0`, `5.3032764`, `-0.00300` below Kelvin), proving sparse-quad $Z_{13}$ crystals beat Kelvin while exposing why flat-$S_{\text{Lag}}$ descent and single `2-3` pops (`S4`) missed the low-$\langle F\rangle$ `H4` regime.
- **`H6` (Non-Laguerre / PDE Topologies) — UNTESTED (`OPEN`):** Elevated in priority by `N12_f13_0`'s large curvature drop and Gabbrielli's $N=14$ `C12/c1` `P42a` (`5.303`).

### Three Diagnostic Tensions in Cycle 1 Data
1. **3.9$\times$ Spread in $\Delta_{\text{relax}} = S_{\text{Lag}} - S_{\text{SE}}$ (`0.00370` to `0.01434`):** In 0-quad FK foams, $\Delta_{\text{relax}}$ *shrinks* monotonically as natural volume disparity rises (`A15` `0.00861` $\to$ `s4t` `0.00813` $\to$ $\sigma$/`H` `0.00725` $\to$ `Z` `0.00560` $\to$ `C14/C15` `0.00370`), because large Laguerre weight shifts pre-strain flat faces against $120^\circ$ relaxation. Conversely, non-cubic 4-gon foams (`beta-Mn` `0.01066` with zero $Z_{13}$; `N12_f13_0` **`0.01434`**) release massive dihedral/saddle strain—allowing `N12_f13_0` to start `+0.00288` *above* flat BCC (`5.31762` vs. `5.31474`) yet finish `-0.00300` *below* curved Kelvin. Minimizing flat $S_{\text{Lag}}$ systematically misranks curved Plateau basins.
2. **Cell-Area Anatomy of `N12_f13_0`, `N12_f13_1`, and `P42a`:** Individual `Z13(1,10,2)` cells achieve **`5.28868`** (`N12_f13_1`) and **`5.2914`** (`N12_f13_0`)—beating WP's `Z14(0,12,2)` (`5.29907`), *yet losing by `+0.0111`* to WP's `(1 Z12 + 1 Z14)` pair mean (`0.5 × [5.25616 + 5.29907] = 5.27761`). In `N12_f13_0`, the 7 zero-/single-quad cells (`1 Z12 + 2 Z13(1,10,2) + 4 Z14(0,12,2)`) average **`5.2899`**, but **five `Z14(2,8,4)` cells (`5.3166–5.3349`)** plus $Z_{12}$ depletion (`8.3%` vs. `25%` in WP; `0%` in `P42a`) drag $S_{\text{SE}}$ to `5.3033`. Every 4-gon foam found (`N12_f13_0`: `13.67`, `N12_f13_1`: `13.67`, `N10_f13_0`: `13.60`, `P42a`: `13.71`) pushed $\langle F\rangle$ **above `13.50`**—away from $F^* \approx 13.397$. To beat WP, `Z13(1,10,2)` must replace `Z14(0,12,2)` **without** depleting $x_{12} \approx 0.25$ or spawning $f_4 \ge 2$ (`Z14(2,8,4)`) and $Z_{\ge 15}$ defects ($\langle F\rangle \in [13.25, 13.45]$).
3. **Why `Z14(2,8,4)` Proliferated & Why S4 Collapsed:** Single `pop_edge_to_tri` (`2-3` flip) adds a face ($\Delta F_f=+1$) and creates $60^\circ$-strained triangles (`Z13(f_3=1, f_4=0, f_5=9, f_6=3)`), which collapse in 5 CG steps (`14/14` in `S4`). Meanwhile, flipping a 5-tetrahedron pentagonal bipyramid to 6 tetrahedra (`1 pentagon -> 2 squares`, triangle-free) creates two 4-gon chords sharing one equatorial vertex, *forcing* $f_4=2$ `Z14(2,8,4)` chains unless split by octahedral `4-4` (`2-3`+`3-2`) flips.

---

## 2. Five Competing Cycle 2 Hypotheses & Sharpest Falsification Tests

### `C2-H1` — Skeptical / Disclination-Rod Optimality of Weaire–Phelan (`Null + Obstruction Proof`)
- **Mechanism:** `A15` routes 6-fold disclinations through antipodal hexagons of `Z14(0,12,2)` in straight rods while preserving `25%` `Z12(0,12,0)` (`5.2562`). Any $Z_{15}/Z_{16}$ junction costs $\ge +0.044\,x_{15}$, whereas `Z13(1,10,2)` places its two hexagons adjacent to its 4-gon, bending 6-fold disclination lines so periodic closure forces either $Z_{12}$ loss or `Z14(2,8,4)`/$Z_{\ge 15}$ defects ($\langle F\rangle > 13.5$).
- **Sharpest Falsification Test:** Solve an exact combinatorial cell-complex / ILP feasibility search ($N \le 32$, $f_3=f_{\ge 7}=0$) testing whether *any* valid 3D periodic foam exists with $\langle F\rangle < 13.48$, $x_{12} \ge 0.20$, $x_{f_4\ge 2}=0$, and $x_{Z\ge 15}=0$ (pure `{Z12, Z13(1,10,2), Z14(0,12,2)}` with isolated `Z13===Z13` shared-square dimers). Topological infeasibility (or cell-sum bound $>5.28834$) kills `H4` globally and yields a publishable obstruction theorem.

### `C2-H2` — Triangle-Free Compound Pachner (`T1-B`) / Isolated `Z13===Z13` Dimer Hypothesis
- **Mechanism:** Pure `{Z12, Z13(1,10,2), Z14(0,12,2)}` foams at $\langle F\rangle \in [13.25, 13.45]$ (replacing `2 Z14` by `2 Z13`, naive cell-sum $\approx 5.2858$) exist, but require compound multi-step Pachner moves (`2-3`+`3-2` octahedral `4-4` chord splits and face contractions) on the dual triangulation to bypass intermediate triangles.
- **Sharpest Falsification Test:** Execute combinatorial `T1-B` dual-complex surgery on `N12_f13_0` (splitting `Z14(2,8,4)` chains via `4-4` flips) and on $N=16, 24, 32$ `A15` supercells (contracting `Z14–Z14` faces into `Z13===Z13` dimers), relaxing directly in SE (`M 1`); killed if every triangle-free move spawns $f_4\ge 2$/$Z_{\ge 15}$ defects or relaxes to $S_{\text{SE}} > 5.28834$.

### `C2-H3` — Curved-Objective (`S_SE` / Surrogate-$\Delta_{\text{relax}}$) Landscape Inversion Hypothesis
- **Mechanism:** Because $\Delta_{\text{relax}}$ varies 3.9$\times$, curved `S_SE` minima with high curvature release sit on non-stationary slopes of flat $S_{\text{Lag}}(\mathbf{x}, P)$ and roll into `BCC`/`A15` during flat-Laguerre descent—especially in untested $N \in \{13..20\}$ (including Gabbrielli's $N=14$ sector).
- **Sharpest Falsification Test:** Couple a Plateau vertex-tension surrogate $\hat{S}_{\text{SE}} = S_{\text{Lag}} - \widehat{\Delta}_{\text{relax}}$ (calibrated on Cycle 1's 143 topologies) with direct outer-loop optimization on live SE `S_SE` across $N \in \{12, 14, 16\}$ (`C2/c`, `P\bar{1}`, `P2_1/c`); killed if curved-objective search finds zero basins below `5.300` outside `A15`/`s^k t`.

### `C2-H4` — 3D Isotropic Disclination-Quadrupole Cancellation Hypothesis (`3D Point-Defect TCPs`)
- **Mechanism:** 3D multi-axis TCPs have smaller defect slopes (`sigma`: `+0.044`, `K`: `+0.047`, `N56 = 5.294032`) than 1D `s^k t` planar walls (`+0.0539`) or `Z` (`+0.0644`) via 3D quadrupole stress cancellation. Dilute 0D cubic/tetrahedral $Z_{15}$ point-clusters inside a 3D `A15` host ($N \in \{46..68\}$, $x_{15}<0.07$, $x_{16}=0$) remain untested.
- **Sharpest Falsification Test:** Relax 2–3 isotropic cubic `A15`-host $Z_{15}$ point-cluster supercells (plus audit `N56`) at equal volume; killed permanently if $(S_{\text{SE}} - S_{\text{WP}})/x_{15} > +0.020$.

### `C2-H5` — Non-Laguerre Two-Scale Spectral Field Hypothesis (`Z12`-Preserving PDE Foams)
- **Mechanism:** Gabbrielli's PDE-derived `P42a` (`N=14`, `C12/c1`, `5.303`) wiped out `Z12` (`0%`) due to single-scale Swift–Hohenberg modes; two-scale spectral fields superposing `A15` $Z_{12}$-preserving harmonics with subharmonic modulations can reach non-Laguerre curved basins.
- **Sharpest Falsification Test:** Run LP inverse-Laguerre realizability on `N12_f13_0` and reproduced $N=14$ `P42a`, plus two-scale `A15`-perturbed spectral initialization ($N=14, 16$) into SE; killed if both are Laguerre-realizable and spectral runs yield zero non-Laguerre foams below `5.295`.
