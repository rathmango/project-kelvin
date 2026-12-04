# Debate D5 — Stage 2: Critical Evaluation of Challenges 1–5 & Converged Cycle 4 Proposal (Carbon High)

**Protocol Compliance (`assay` `I3.c–d`, `I4`, `I6`, `I7.d`, `I9`):**
This Stage 2 response critically evaluates all five adversarial cross-challenges in `docs/debates/D5_stage2_lead_challenge.md`, explicitly **kills** flawed or low-ROI proposals from *both* Stage 1 and Stage 2, and converges on a tightly scoped, fail-fast **3-Spec Cycle 4 Roadmap** engineered for decisive hypothesis discrimination and clean `V5` verification.

---

## 1. Ruthless Evaluation of Challenges 1–4 (Explicit Kills & Refinements)

### Evaluation of Challenge 1: Pure `{Z12(0,12,0), Z14(0,12,2)}` Rigidity — **Concede Local `Z12–Z12` Vulnerability & Enforce `G0` Literature/Probe Gate**

1. **Concession & Explicit Kill on Unrestricted Local-Ball Rigidity (`Stage 1` Overreach Killed):**
   - Challenge 1.2 identifies a **genuine combinatorial obstruction** to proving *unrestricted* `{Z12, Z14}` rigidity via local 3-ball SAT alone. Let us verify the incidence geometry explicitly: take two `Z14(0,12,2)` cells $A, B$ glued on their shared hexagon $H_{AB}$ ($6$ edges $e_0, \dots, e_5$) and place **six `Z12(0,12,0)` dodecahedra** $C_0, \dots, C_5$ around the waist of $H_{AB}$, with adjacent `Z12` cells $C_r, C_{r+1}$ meeting along pentagons $F_{r,r+1}$. Every vertex $v_r \in H_{AB}$ has exact $K_4$ link $(A, B, C_r, C_{r+1})$! Geometrically, this threads a single $-72^\circ$ disclination line (closed into a 10-cell `Z14` ring in $S^3$) through the positively curved $\{5,3,3\}$ 120-cell `Z12` sea — the **exact `{Z12, Z14}` analogue of `S8-B 1A` (`80×Z12 + 2×Z13 + 12×Z14`)**.
   - **Verdict:** **KILL** any attempt to prove *unrestricted* `{Z12, Z14}` rigidity via local 3-ball SAT.
2. **Where Local Rigidity Survives (`no-Z12-Z12`) vs. How to Test Unrestricted Periodic Twins (`H-Comb-Alt`):**
   - Under **`no-Z12-Z12`** (isolated-$Z_{12}$ Frank–Kasper rule), no two `Z12` cells can occupy adjacent slots $(C_r, C_{r+1})$ around $H_{AB}$, completely eliminating the $\{5,3,3\}$ positive-curvature `Z12` bath. Combined with `Z14`'s $D_{6d}$ symmetry ($30^\circ$ stagger between antipodal hexagons), 2-shell / 3-shell local SAT around a `Z14–Z14` hex pair under `no-Z12-Z12` (with full multi-pair shell-identification handling per `V4B B1`) remains a sharp candidate for an **arbitrary-$N$ (periodic and aperiodic) Lean 4 rigidity theorem**.
   - Meanwhile, for **unrestricted periodic `{Z12, Z14}`** (`Z12–Z12` allowed — testing whether coherent `A15` twin/glide/anti-phase boundaries at $N > 20$ yield a zero-quad, zero-$Z_{15}$ foam!), `Z12` ($|Aut| = 240$) and `Z14` ($|Aut| = 24$) have huge symmetry groups (`A15` at $N=8$ ran in `0.60s` unrestricted in `S8-B`), making exact periodic zipper sweeps over $N \in [10, 36]$ plus explicit `(100)/(110)/(210)` `A15` twin-slab constructions fast and decisive.
3. **Mandatory Prior-Art Gate (`G0-1a`):**
   - **Fully Endorsed.** Zero Lean 4 lines are written until primary sources (Delgado-Friedrichs & O'Keeffe on `MEP`/clathrate nets; Deza, Dutour Sikirić & Shtogrin on space fullerenes; Rivier/Sadoc/Sullivan on TCP foams) are checked `[V]` to verify whether `no-Z12-Z12` arbitrary-$N$ uniqueness or $N > 20$ unrestricted `{Z12, Z14}` polytypes are already established (`[U]` at present).

---

### Evaluation of Challenge 2: `A15` Point-Defect Spectroscopy — **Kill $\Delta N = 0$ Ad-Hoc T1 Hand-Crafting; Lock $\Delta N = \pm 1$ Canonical Defects & Strict Dilution Accounting**

1. **Impact of Cycle 2 `S5B` (`C021`) — Explicit Kill of $\Delta N = 0$ Ad-Hoc T1 Perturbations:**
   - Cycle 2 `S5B` (`N=16` compound T1 flip collapsing to `min_edge = 4.5e-14` and unzipping back to `A15`) proves that at $\Delta N = 0$ ($N = 8k$), there is **no topological invariant** preventing gradient flow from unwinding local T1 perturbations straight back into `A15`.
   - **Verdict:** **KILL** open-ended $\Delta N = 0$ T1 hand-crafting in `A15` supercells from Stage 1's Priority 2.
2. **Why $\Delta N = \pm 1$ Canonical 0D Point Defects ($N \in \{31, 33, 63, 65\}$) Are Decisive & Parameter-Free:**
   - Because $8 \nmid (8k \pm 1)$, single-cell deletions (**vacancies** at `A15`'s 2 symmetry-distinct cell orbits: `2a Z12` and `6d Z14`) and single-cell insertions (**interstitials** at `A15`'s 2 symmetry-distinct dual tetrahedral vertices: `Z12–3×Z14` and `4×Z14`) are **topologically protected** against unwinding to `A15`.
   - Even better, we already hold a `[V]` 2D planar-defect anchor at **$N = 31$**: `s3t` ($1\times 1\times 4$ `A15` rod minus 1 cell, $S = 5.2918131$, $\Delta E_{\text{wall}} = 31(S_{s3t} - S_{\text{A15}}) = \mathbf{+0.10770}$). Comparing $N = 31$ in $1\times 1\times 4$ (2D planar wall, `s3t`) vs. $N = 31, 33$ in $2\times 2\times 1$ (1D line-like periodic array) vs. $N = 63, 65$ in $2\times 2\times 2$ (3D-isolated 0D point defects, image separation $2a \approx 4.0$) directly measures dimensional defect thermodynamics around `A15`!
3. **Enforcing Challenge 2.1's Dilution Guard:**
   - **Fully Endorsed.** Every run must report *both* global $S_{\text{cell}}(N)$ and **net defect formation energy** $\Delta E_{\text{def}}(N) = N(S_N - S_{\text{A15}})$ (plus excess area per non-`A15` core cell $\Delta e_{\text{core}}$).
   - A metastable non-TCP point defect at $N=63$ or $N=65$ with $\Delta E_{\text{def}} > 0$ and $S_N \in (5.28834, 5.30325)$ is logged strictly as **dilute `A15`-hosted defect confirmation of `H-Art-2`** (refuting a universal mathematical spectral gap for non-TCP foams while **corroborating `H-Null-1`** for `A15` stability), never misrepresented as a competitive bulk non-TCP crystal motif. Conversely, if all 4 canonical $\Delta N = \pm 1$ defects relax into **100% quad-free TCP shells** (`{Z12, Z14, Z15, Z16}`), that proves **active topological quad expulsion** (`H4.1`).

---

### Evaluation of Challenge 3: 3D Volume-Preserving MBO vs. Non-Regular Diagnostics — **KILL Voxel MBO Pipeline; Rescue Core Insight via Co-Adapted Primal Relaxation Inside SE**

Let us test Challenge 3's proposed **3D Periodic Volume-Preserving MBO (`64^3`–`96^3` FFT Grid + Voxel-to-SE Extraction)** against quantitative numerical scaling before committing a single line of code:

1. **Why Full Voxel MBO + Non-Laguerre Mesh Extraction Fails Risk/Reward (**KILL**):**
   - **Diffusion Blur vs. Short Foam Edges (Pinning Trap):** For $N=16$ unit-volume cells ($L_{\text{box}} = 16^{1/3} = 2.520$), grid spacing is $\Delta x = 0.0394$ at $64^3$ and $\Delta x = 0.0263$ at $96^3$. Standard MBO threshold dynamics freezes (pins to the cubic lattice) unless the Gaussian diffusion width satisfies $\sigma = \sqrt{2\,\delta t} \gtrsim 2.0\text{--}2.2\,\Delta x \approx \mathbf{0.058\text{--}0.087}$. Yet in non-TCP and non-regular 3D foams (`N12_f13_0`, `P42a`, `s9b_nr_014`), short quadrilateral and triple-junction edges routinely have physical length $L_e \in [0.02, 0.15]$ — **comparable to or smaller than the MBO blur radius $\sigma$ (`2–5` voxels)**! Thus MBO systematically triggers spurious voxel-scale T1 merges, imposes cubic `(100)/(110)` lattice anisotropy, and washes out precisely the delicate non-regular short-edge topologies it was meant to find.
   - **The Voxel-to-`.fe` Catch-22:** On a 3D cubic grid, each $2\times 2\times 2$ dual corner can meet up to **8 phases**, violating $K_4$ foam vertex simplicity. Resolving $>4$-way voxel corners into $K_4$ trees *is* making arbitrary local bistellar flip choices; meanwhile, writing and `V5`-certifying a periodic, volume-exact, self-intersection-free multi-material marching-tetrahedra `.fe` exporter (without falling back to Laguerre reconstruction on centroids, which would erase non-regularity!) is a high-bug-surface engineering sink.
   - **Redundancy with Surface Evolver:** **Surface Evolver itself is already a grid-free, exact-volume, arbitrary-curvature 3D Plateau flow engine with zero Laguerre assumption!**
2. **Rescuing Challenge 3's Valid Critique (Upgrading Priority 3 Without Voxels):**
   - Challenge 3 is **100% right** that Stage 1's Priority 3 only tested *fixed-site Tier-1* `S9-B` flips rather than *site-co-adapted Tier-3* non-Laguerre foams.
   - Instead of voxel MBO, we achieve **co-adapted non-Laguerre generation cleanly inside our already-verified `V4B` exact manifold pipeline** in `< 80` lines of code:
     - Given a Farkas-certified non-regular periodic triangulation $\mathcal{T}$, **optimize the primal vertex coordinates $x_1, \dots, x_N \in \mathbb{T}^3$** to maximize minimum tetrahedron determinant / dual edge separation **subject to maintaining strict LP non-regularity** ($\mu_{\text{LP}}(\mathcal{T}, x) \le -0.05$), export a **Laplacian-smoothed** manifold dual `.fe` mesh (`0` voxel ambiguity, `0` initial self-intersections), evolve in **topology-locked Surface Evolver (`NO t; NO o;`)**, and finally test **Tier-3 global non-regularity** ($\max_{y,w} \mu_{\text{LP}}(\mathcal{T}, y, w) < 0$) on any positive-edge-length survivor!

---

### Evaluation of Challenge 4: Wyckoff Repair & Post-Stage-1 Pruning — **Kill Expansions & `N56` Rational Cert; Keep Strictly Time-Boxed ~15-Min `G9-B` Bug-Fix Closure**

1. **Explicit Kills (`Stage 1` Pruning):**
   - **KILL** any expansion of Wyckoff searches beyond $c/a \le 4.5$ or $> 5$ orbits (`N56`'s exact identification as `(12,22,4) = sigma + A15` with $\Delta S / x_{15} = +0.0538$ completely explains the anisotropic multi-orbit TCP tail).
   - **KILL** Stage 1's optional exact-rational $\mathbb{Q}$ `r3` PL upper-bound certification on `N56` (`565,860` triangles on a settled $+0.00567$ structure wastes `V5` audit budget for zero scientific gain).
   - **KILL** pushing `S8-B` `{Z12, Z13_iso_0, Z14}` periodic zipper runs to $N = 15..28$ (`1,094+` capped tuples, low energetic upside).
2. **Why a Strict ~15-Minute Bug-Fixed Wyckoff Closure (`#194`, `#131`, `#214` + `44` Families via `fast_laguerre.c`) Should Be Kept:**
   - Under `assay` `I4.c`/`I4.e`, leaving `G9-B` stranded at `76/120` valid families with known coordinate bugs in three prime minimal-surface / Frank–Kasper space groups (`P6_3/mmc` #194, `P4_2/mmc` #131, `I4_132` #214) leaves avoidable `[U]` debt. Using C `L-BFGS-B` (`fast_laguerre.c`) and gating SE `M1/r2` relaxation **strictly** on $\hat{S} < 5.305$ (non-TCP) or $< 5.295$ (non-`s^k t` TCP) caps total runtime at **~15 minutes** and retires `G9-B` (`V4B B8`) permanently.

---

## 2. Summary Ledger of Killed Ideas (Stage 1 + Stage 2 Combined)

| Proposal | Origin | Stage 2 Verdict | Reason for Kill |
|---|---|---|---|
| Unrestricted local-ball SAT proof for `{Z12, Z14}` | Carbon Stage 1 (`H-Obs-2`) | **KILLED** | `6×Z12` belt around a `Z14–Z14` hex pair (`Z12–Z12` allowed) embeds in a positively curved $\{5,3,3\}$-like `Z12` sea (`S^3`), mimicking `S8-B 1A`. Scope local SAT to `no-Z12-Z12`; use $\mathbb{T}^3$ zipper for unrestricted. |
| Ad-hoc $\Delta N = 0$ T1 perturbations in `A15` | Carbon Stage 1 (`Priority 2`) | **KILLED** | Cycle 2 `S5B` (`C021`) showed $\Delta N = 0$ T1 flips lack topological protection and unzip back to `A15` (`4.5e-14`). Replace with topologically protected $\Delta N = \pm 1$ defects ($N=31,33,63,65$). |
| 3D Voxel MBO (`64^3–96^3`) + Multi-Material `.fe` Extractor | Lead Stage 2 (`Challenge 3`) | **KILLED** | Anti-pinning blur $\sigma \gtrsim 2\Delta x \approx 0.06\text{--}0.09$ washes out short foam edges ($0.02\text{--}0.15$), introduces 8-phase cubic grid corners, and duplicates SE's exact grid-free continuous Plateau solver. |
| Wyckoff expansion ($>5$ orbits, $c/a > 4.5$) & `N56` `r3` $\mathbb{Q}$-PL cert | Carbon Stage 1 (`Priority 4`) | **KILLED** | Rendered redundant by the `N56 = sigma + A15` (`+0.0538 x_15`) intergrowth law; `565,860`-facet rational cert on `N56` has negative ROI. |
| `S8-B` `{Z12, Z13_iso_0, Z14}` $N = 15..28$ brute-force zipper | Cycle 3B / Stage 1 | **KILLED** | Severe node caps (`80–87%`) on an energetically non-competitive alphabet (`5.30325` floor when relaxed via quad isomers). |

---

## 3. Converged Cycle 4 Roadmap: Three Tightly Scoped, Fail-Fast Specs

### `Spec C4-1` (`S11`): Pure `{Z12(0,12,0), Z14(0,12,2)}` Space-Fullerene Rigidity & Twin Probe
- **Competing Hypotheses Tested:** `H-Obs-2` (`A15` is the unique isolated-$Z_{12}$ `{Z12, Z14}` foam for arbitrary $N$, and unique unrestricted periodic `{Z12, Z14}` $\mathbb{T}^3$ foam up to $N^*$) vs. `H-Comb-Alt` (a non-`A15` `{Z12, Z14}` periodic polytype/twin with $f_4=0, x_{15}=0$ exists at $N > 20$).
- **Fast Calibration / Fail-Fast Gate (`G0-1`, $\le 15$ min, BEFORE any Lean 4 work):**
  1. `G0-1a` (*Primary Literature Check*): Verify Delgado-Friedrichs & O'Keeffe, Deza–Dutour Sikirić–Shtogrin, and Sadoc/Sullivan primary sources. If already proved $\implies$ log `[V]` citation and **halt Lean 4**; if an $N > 20$ counterexample is published $\implies$ jump directly to SE `p4/r2` evaluation.
  2. `G0-1b` (*10-Minute SAT & Zipper Falsification Probe*):
     - Run 2-shell / 3-shell local SAT around `2×Z14` glued on a hexagon under **`no-Z12-Z12`** (explicitly enumerating non-conflicting shell-identification mergers per `V4B B1`).
     - Run unrestricted periodic `{Z12, Z14}` zipper ($b_1 \ge 3$, $K_4$ links, `Z12–Z12` allowed) across $N \in [10, 36]$ + test explicit `(100)/(110)/(210)` `A15` twin/glide interfaces.
- **Outcomes (`PASS` / `KILL` / `INCONCLUSIVE`):**
  - **Deductive `PASS` (`H-Obs-2`):** `G0-1a` open + `no-Z12-Z12` local SAT uniquely forces the `A15` universal cover $\implies$ prove `sorry`-free Lean 4 package (`Z14Unique.lean` + `A15NoZ12Z12Rigidity.lean` covering `(0,12,1)` = 0 isomers, `(0,12,2)` = 1 isomer, and arbitrary-$N$ isolated-$Z_{12}$ `A15` uniqueness), plus exact uncapped unrestricted periodic `{Z12, Z14}` uniqueness through $N^* \ge 28$.
  - **Discovery `PASS` (`H-Comb-Alt`):** Any non-`A15` torsion-free $\mathbb{T}^3$ witness found $\implies$ relax in SE (`M1/r2 -> p4/r2`, full metric unlock) and test $S \lessgtr S_{\text{WP}}$.
  - **`KILL` / `INCONCLUSIVE`:** `KILL` Lean 4 branch if settled in literature (`G0-1a`) or if `no-Z12-Z12` local shell branches infinitely; report exact uncapped $N^*$ horizon (`INCONCLUSIVE` above $N^*$).
- **Compute & `V5` Footprint:** `G0-1` $\le 15$ min; deterministic `lake build` (< 2 min, standard axioms only) + compact RUP/SNF certificates (`< 50 KB`).

---

### `Spec C4-2` (`S12`): Topologically Protected 3D `A15` Point-Defect Spectroscopy ($N \in \{31, 33, 63, 65\}$)
- **Competing Hypotheses Tested:** `H-Geom-1` (0D point vacancy/interstitial in `A15` achieves $\Delta E_{\text{def}} < 0$) vs. `H-Null-1` ($\Delta E_{\text{def}} > 0$ across all canonical 0D point defects), and `H-Art-2` (dilute non-TCP point defects survive in `(5.28834, 5.30325)` with $\Delta E_{\text{def}} > 0$) vs. `H4.1` (`A15` expels quads into pure TCP shells).
- **Fast Calibration / Fail-Fast Gate (`G0-2`, $\le 10$ min):**
  - Reproduce `A15` at $N=32$ ($2\times 2\times 1$) and $N=64$ ($2\times 2\times 2$) to $|S - 5.28833899| < 10^{-7}$ and reproduce `s3t` at $N=31$ ($1\times 1\times 4$, $S = 5.2918131 \pm 10^{-6}$, $\Delta E_{\text{wall}} = +0.10770$) through the identical `L-BFGS-B` Laguerre $\to$ metric-unlocked SE (`M1/r2 -> p4/r2`) pipeline (`0` improper intersections).
- **Execution (`4` Canonical $\Delta N = \pm 1$ Defects $\times$ `2` Supercells = `8` Parameter-Free Cells):**
  - **Vacancies ($N = 31$ in $2\times 2\times 1$; $N = 63$ in $2\times 2\times 2$):** `Vac-Z12` (remove `2a`) and `Vac-Z14` (remove `6d`).
  - **Interstitials ($N = 33$ in $2\times 2\times 1$; $N = 65$ in $2\times 2\times 2$):** `Int-V1` (insert at `Z12–3×Z14` vertex) and `Int-V2` (insert at `4×Z14` vertex).
  - Run 20 perturbed `L-BFGS-B` Laguerre starts per cell $\to$ deduplicate topologies $\to$ full metric-unlocked SE (`M1/r2 -> M1/r3` & `p4/r1 -> p4/r2`) on top basins. Report **both** $S_{\text{cell}}(N)$ and $\Delta E_{\text{def}}(N) = N(S_N - S_{\text{A15}})$ alongside exact cell face-vector spectra.
- **Outcomes (`PASS` / `KILL`):**
  - **Record `PASS` (`H-Geom-1`):** Verified zero-intersection embedded equilibrium with $\Delta E_{\text{def}} < -10^{-5}$ ($S < 5.288338$, escalated to `V5` + exact rational $\mathbb{Q}$ PL certificate).
  - **Stability & Landscape `PASS` (`H-Null-1`):** All 8 canonical cells satisfy $\Delta E_{\text{def}} > 0$ (**`H-Geom-1` KILLED**), establishing `A15`'s 3D 0D vacancy/interstitial energy table (`Vac-Z12`, `Vac-Z14`, `Int-V1`, `Int-V2` vs. 2D `s3t` $+0.10770$) and cleanly deciding `H-Art-2` (dilute non-TCP $< 5.30325$) vs. `H4.1` (100% TCP reconstruction).
- **Compute & `V5` Footprint:** ~35–45 CPU min (`8–12` SE relaxations at $N = 31\text{--}65$, matching proven `N56` $N=38/76$ scale); `V5` replays persisted `.fe` files (`vol_err < 1e-12`, `0` improper intersections).

---

### `Spec C4-3` (`S13`): Clean Audit Closure of `S9-B` (Co-Adapted Non-Regular Diagnostic + 15-Min Bug-Fixed Wyckoff `G9-B` Completion)
- **Competing Hypotheses Tested:** `H-Null-2` (low-area dry foams are strictly inside the Laguerre cone; non-regular nerves T1-collapse or stay $> 5.305$) vs. `H-Art-1` (`S9-B` collapsed due to Tier-1 site mismatch + `t 1e-3; o;`), and `H-Art-3` (repaired `#194/#131/#214` Wyckoff groups hide a `< 5.292` TCP or `< 5.302` non-TCP basin).
- **Fast Calibration / Fail-Fast Gates (`G0-3A` & `G0-3B`, $\le 10$ min total):**
  - `G0-3A`: Run exact rational lifting LP on `s9b_nr_014`'s **SE-relaxed cell centroids** + variable-site `L-BFGS-B` lifting margin search $\max_{y,w} \mu_{\text{LP}}(\mathcal{T}, y, w)$ to test whether `S9-B`'s sole survivor (`5.312526`) is even **Tier-3** non-regular!
  - `G0-3B`: Unit-test repaired Wyckoff generators `#194 P6_3/mmc` (recover `C14` $N=12$), `#131 P4_2/mmc`, and `#214 I4_132` (exact multiplicity & ITA Wyckoff coordinates) before running optimization.
- **Execution (`~30` min total, Strictly Time-Boxed):**
  - **Part A (Co-Adapted Topology-Locked Non-Regular Test — Zero Voxels):**
    1. Re-run `10` collapsed `S9-B` topologies (`s9b_nr_004`, `s9b_nr_020`, + 8 stratified across $N=8..16$) with Laplacian-smoothed dual meshes and **topology-locked SE (`NO t; NO o;`)**, logging $\min_e L_e$.
    2. Take `10` Farkas-certified non-regular topologies ($N \in \{12, 14, 16\}$) and **co-adapt primal coordinates** ($\max_x \min\det(\mathcal{T}, x)$ s.t. $\mu_{\text{LP}}(\mathcal{T}, x) \le -0.05$) prior to smoothed topology-locked SE relaxation + Tier-3 audit on any positive-edge survivor.
  - **Part B (15-Min Bug-Fixed Wyckoff Closure):**
    - Run C `L-BFGS-B + basin-hopping` (`fast_laguerre.c`) on repaired `#194`, `#131`, `#214` + `44` clean `4–12` DOF families ($c/a \le 4.5$, $2\text{--}5$ orbits) to reach $\ge 120$ valid bug-free families; screen all converged basins (`136` prior + new) and relax in SE `M1/r2` (with repaired `verify_mesh_geometry`) **only** those passing $\hat{S} < 5.305$ (non-TCP) or $< 5.295$ (non-`s^k t` TCP).
- **Outcomes (`PASS` / `KILL`):**
  - **Clean `G9-B` `KILL` (`H-Null-2` Confirmed, `H-Art-3` Closed):** Zero verified embedded Tier-3 non-Laguerre survivors $< 5.305$ in Part A **and** zero standalone Wyckoff basins $< 5.2920$ (TCP) / $< 5.3020$ (non-TCP) across $\ge 120$ valid bug-free families in Part B $\implies$ **permanently close both `S9-B` gates (`B6`, `B8`)**.
  - **Escalation `PASS`:** Any verified zero-intersection Tier-3 survivor $< 5.30325$ or Wyckoff basin $< 5.2920$ / $< 5.3020$ advances to `p4/r2` + `V5` certification.
- **Compute & `V5` Footprint:** ~30 CPU min total (~15 min Part A + ~15 min Part B); `V5` audits exact $\mathbb{Q}$ Farkas/lifting certificates, topology-locked `.fe` edge-length/intersection logs, and `3` repaired space-group unit tests.
