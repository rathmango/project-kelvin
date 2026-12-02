# V2 — Independent Adversarial Audit of Cycle 1 Experiments S2, S3, S4 (incl. Level 2 Discovery Audit)

- **Audit ID:** `V2`
- **Specs audited:**
  - `docs/specs/S2_metric_free_fk_intergrowths.spec.md` (sealed in `d318f2e`)
  - `docs/specs/S3_laguerre_global_discovery.spec.md` (sealed in `694f2da`)
  - `docs/specs/S4_evolver_t1_surgery.spec.md` (sealed in `694f2da`)
- **Auditor:** Claude Code Opus 5.5 (`xhigh`), independent verifier, Orca task `task_e9637bac6193` / dispatch `ctx_c61e8bcb247e`
- **Independence level:** `L3`. I used neither `verify_mesh_geometry.py` nor the Lead's relaxation protocol for any independent number. The Lead's code was run only:
  - to reproduce engine-gate outputs (G2.0, G3.0), in temporary directories;
  - to read its logic.
- **Repository touched:** only this file. All auditor scripts, dumps and logs live in the session scratchpad and are not in git.
- **Date (UTC):** 2026-12-02

---

## 0. Executive Verdict Table

| Gate | Pre-registered criterion (abridged) | Independent finding | Verdict |
| :--- | :--- | :--- | :---: |
| **G2.0** Engine certification | Flat BCC/A15 parity $<10^{-10}$; curved parity $<10^{-6}$; geometry OK | **Flat:** BCC and A15 match exact values to $\le 1.8\times10^{-15}$. **Curved:** BCC $5.306276022$, A15 $5.288338996$ ($\le 3\times10^{-9}$ from V1 locks). **Exporter:** SE area of every unrelaxed `.fe` I checked equals $S_{\text{Lag}}$ to $\le 5\times10^{-13}$. | **PASS** |
| **G2.1** H2 metric-locking | PASS if unlocking lowers σ/H/Z by $\ge 5\times10^{-4}$ | **H:** $-1.172\times10^{-3}$ (5.2966763 → 5.2955041). **σ:** $-2.0\times10^{-5}$. **Z:** $-1.63\times10^{-4}$. **C14:** $-2\times10^{-6}$. **Ranking:** σ < H unchanged; Reddy Figs. 9–10 reproduced at the XRD metric to $\le 6\times10^{-6}$ in $\mathcal{A}$. | **PASS** (letter of gate). Caveats C-H2a–c (§3.1). |
| **G2.2** H5 dilute-$Z_{15}$ intergrowths | KILL if excess slope $> +0.01\,x_{15}$ for all $s^kt$ | Independent slopes 0.0644 / 0.0537 / 0.0537 / 0.0538 / 0.0539 ($k=0..4$), with positive excess throughout | **PASS — H5 KILL confirmed** for the $s^kt$ family |
| **G2.3** Level 2/3 record gate (S2) | Genuinely novel structure beating Kelvin, plus geometry and L3 audit | **Numerics:** $s^2t, s^3t, s^4t$ are verified embedded, equal-volume, quadrature-stable and Hessian-stable; they beat σ, H, P and Kelvin. **Novelty:** they are previously described members of the Sadoc–Mosseri family, and Cox et al. (2017) explicitly predicted near-A15 areas. **Not a novel structure.** | **CONDITIONAL** — record as *verified first equal-volume computation*, **not** Level 2 |
| **G3.0** C-kernel parity | $\lvert S_C-S_{Py}\rvert<10^{-12}$; volumes $<10^{-11}$; identical face counts | Re-run: $2.66\times10^{-15}$; $8.98\times10^{-14}$; 0 mismatches over 23 cases | **PASS** |
| **G3.1** A15 rediscovery | Unconstrained $N=8$ reaches $S_{\text{Lag}}\le5.2970$ and $S_{\text{SE}}\le5.2884$ | `s3_uncon_N8_best`: $S_{\text{Lag}}=5.296950418$. My M1 r2 is $5.2884663$, Lagrange p3 is $5.2883390$. Topology is $2Z_{12}+6Z_{14}$, faces 5:48 and 6:6. | **PASS** |
| **G3.2 / Level 2** Novel Kelvin-beater | Novel vs Reddy 2018 / Cox 2017 / Gabbrielli 2009 / Dutour Sikirić 2010; $S_{\text{SE}}<5.306276$; geometry plus L3 audit | `s3_uncon_N12_f13_0_curvedopt` passes every numerical, geometric, stability and embeddedness test, on two independent meshes. It is combinatorially distinct from all four named corpora, including Gabbrielli's P42a, whose primary text I obtained. **Important:** it is a **near-tie** with Gabbrielli's P42a (5.303) and shares 3 of P42a's 4 cell types. | **PASS — conditional** on claim wording R1–R4, R10 (§7) |
| **G3.3** Laguerre-H4 / $\Delta_{\text{relax}}$ | PASS if any $F=13$ Laguerre foam beats Kelvin or has $\Delta_{\text{relax}}\ge0.012$ | Both prongs met by N12_f13_0 ($\Delta_{\text{relax}}=0.01434$; beats Kelvin by 0.0030). The $\Delta_{\text{relax}}$ prong is also met by N10_f13_1 (0.01317) and N12_f13_1 (0.0138). Spectrum reproduced. | **PASS**. Caveat on interpretation (§4.6). |
| **G3.4 / Level 3** Beat WP | Verified PL UB $<5.28833898$ and continuum $<5.28833899$ | No candidate below WP. Best non-WP value is $s^4t$ at 5.2911035. | **NOT MET** (no claim made) |
| **G4.0** T1 surgery integrity | Every post-T1 mesh: 0 open edges, $\chi=2$, $\sum V$, doubling 2 | Spot-check of 2 post-surgery dumps with my parser: volumes $2\times10^{-15}$, $\chi=2$, doubling 2.0, 0 holonomy/wedge defects | **PASS** |
| **G4.1** Non-Laguerre H4 on A15 | KILL if all single/paired T1s collapse or stay above WP | **Reproduced exactly** (E0: $S=5.2991504809$, minE3 ~1e-8). Collapse is genuine: area decays about 10× per 5 steps. Confirmed at **r1** as well (min triple edge 0.26 → 2e-10). **Scope gaps:** Protocol T1-B not executed; the target $Z_{13}(1,10,2)$ quad state was never actually constructed (§5). | **CONDITIONAL** — KILL valid only for the executed single/paired `pop_edge_to_tri` basin |

**Bottom line**
- The Cycle 1 numerics are sound. Every headline mesh I independently re-derived is embedded (0 self-intersections), equal-volume ($\le 7\times10^{-12}$), topologically valid, quadrature-stable ($\lvert q-(q+6)\rvert\le 6\times10^{-14}$) and normal-Hessian-stable modulo 3 translation modes.
- The N = 12 F = 13 foam is a genuine, stable, embedded equal-volume Kelvin counterexample that is new relative to the pre-registered comparison corpus.
- Four headline statements must be corrected before ledger or dashboard updates:
  1. A Lagrange **mislabeling bug** (R1).
  2. The **Gabbrielli comparison facts** (R3).
  3. The **novelty framing** of $s^kt$ (R4).
  4. The **S4 scope** (R8).

---

## 1. Methods (auditor side, independent)

1. **Geometry: own torus-dump parser** (same code as V1, extended).
   - **Cell assembly:** wedge-paired BFS assembly of each cell, with a holonomy check, closure check and divergence-theorem volumes.
   - **Per-cell output:** $\chi$, and foam-face decomposition with per-cell type $(F; f_3,f_4,f_5,f_6,f_7,f_8)$.
   - **Global output:** unique-face gon histogram, minimum foam-face area, minimum triple-line segment length, volume centroids, Plateau-angle residual.
   - **Periodic self-intersection test:** segment-vs-triangle over all 27 periodic images. Grid spacing uses lattice-plane spacings, which handles skewed triclinic lattices. Re-validated on V1 Kelvin r3 (identical counts) and with V1's positive control (a 1.0 push gives 12 detected intersections).
2. **Independent SE protocol**, differing from the Lead's on purpose.
   - Pure uniform refinement `r` with **no** `u`/`V`.
   - At each level: `g 50; hessian_seek×3; g 30; hessian_seek×2` with `hessian_normal on`.
   - Levels r0→r2 for every audited structure; r3 for N12.
3. **Lagrange continuum:** orders $p=3,4,5$ on my own r2/r3 dumps and on the Lead's r3 dump.
   - `integral_order_2d` $q=\max(12,2p+8)$, re-evaluated at $q+6$.
   - Line-search-only steps (`g 10; hessian_seek×5`). An earlier attempt with raw `hessian` steps diverged and was discarded; no number from it is used.
4. **Stability:**
   - `eigenprobe` at several shifts, plus `ritz(-0.01,8)`. Inertia counts near 0 proved unreliable for some meshes, so Ritz values are decisive.
   - SE `saddle`.
   - 4 000-step long-relaxation drift test with topology re-check.
5. **Literature:** local primary PDFs (`papers_local/`), plus two web sources fetched during this audit:
   - The full text of Gabbrielli (2009) via a third-party mirror: <https://silo.tips/download/a-new-counter-example-to-kelvin-s-conjecture-on-minimal-surfaces>. Treat as `[S+]`: full text, but not the publisher copy.
   - An unrefereed public catalogue of equal-volume TCP foam costs (H. Kim, Nov 2026; Zenodo concept DOI 10.5281/zenodo.24053852): <https://github.com/HyukdongKim/tcp-foam-catalog>. `[S]`.

---

## 2. Engine Integrity (G2.0, G3.0)

| Check | Lead claim | Independent result |
| :--- | :--- | :--- |
| Flat BCC $S_{\text{Lag}}$ | 5.31473970 | 5.314739699971955; exact $3(1+2\sqrt3)/4^{2/3}=5.314739699971957$ |
| Flat equal-volume A15 $S_{\text{Lag}}$ | 5.29695042 | 5.296950417263705; Kusner–Sullivan exact 5.296950417263704 |
| Curved BCC (Lead pipeline, M1 r3 + Lagrange p4) | 5.30627602 | 5.306276022 ($+2\times10^{-9}$ vs V1 lock) |
| Curved A15 (M1 r2 + Lagrange p4) | 5.28833899 | 5.288338996 ($+3\times10^{-9}$ vs V1 lock) |
| C vs Python parity (BCC, A15, σ, 20 random triclinic) | $<10^{-12}$ | $2.66\times10^{-15}$; volumes $8.98\times10^{-14}$; 0 face-count mismatches (23/23) |
| Exporter → SE flat area (N12 curvedopt, $s^2t$, H_opt, H_xrd, σ_opt, N8) | n/a | SE `total_area` of each unrelaxed `.fe` equals $S_{\text{Lag}}$ to $\le 5\times10^{-13}$; volume deviations $\le 6.3\times10^{-13}$ |
| A15 lattice-shear stability | Positive for all sampled strains | Confirmed from JSON. Both cubic strain moduli ($E_g$ via $\epsilon_{\text{tet}}$, $T_{2g}$ via $\gamma_{xy}$) are positive. By cubic symmetry this covers all 5 volume-preserving directions at quadratic order. The $\Delta S$ values (3.8e-4 to 2.1e-3) are far above the Lagrange r2 error (~2e-7). |

---

## 3. Spec S2 — H2 metric-locking (G2.1), H5 intergrowths (G2.2), record gate (G2.3)

### 3.1 FK metric audit (G2.1)

$S_{\text{cell}}$ values; mine come from an independent mesh.

| Structure | Lead M1 r2 (PL) | My M1 r2 (PL) | Lead Lagrange p3 (r2) | My Lagrange p3 / p4 (r2) | $\mathcal{A}$ (mine) | Reddy $\mathcal{A}$ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| H (XRD 1:3.88:1) | 5.29679395 | 5.29679397 | 5.29667621 | 5.29667650 / **5.29667627** | 1.0952652 | 1.095271 (Fig. 9) |
| H (unlocked) | 5.29562047 | 5.29562055 | 5.29550413 | 5.29550431 / **5.29550413** | 1.0950229 | — |
| σ (XRD a/c=1.90) | 5.29433124 | 5.29433110 | 5.29421503 | **5.29421526** (p3) | 1.0947564 | 1.094759 (Fig. 10) |
| σ (unlocked) | 5.29431126 | 5.29431091 | 5.29419552 | 5.29419572 / **5.29419543** | 1.0947519 | — |
| Z (XRD) | 5.30699596 | 5.30699236 | 5.30689132 | **5.30689122** (p3, Lead dump) | 1.0973775 | 1.097376 (Fig. 11) |
| Z (unlocked) | 5.30683036 | 5.30682819 | 5.30672848 | **5.30672848** (p3) | — | — |
| C14 (unlocked) | 5.32428403 | 5.32426854 | 5.32420357 | **5.32420358** (p3) | — | 1.100958 |
| C15 (cubic) | 5.32428395 | 5.32426848 | 5.32420366 | **5.32420366** (p3) | — | 1.100958 |

Notes on the table:
- **Geometry on the Lead's dumps** (my parser): σ_opt, H_opt and H_xrd all have $\chi=2$, doubling 2.0, 0 holonomy defects, **0 self-intersections** (64–128k candidate pairs), and minimum foam-face areas of 0.27–0.28.
- **Volume errors:** H_opt $7.3\times10^{-12}$; σ_opt $7.6\times10^{-14}$. H_xrd's $4.7\times10^{-11}$ was correctly flagged by the Lead. On my own H_xrd mesh the error is $\le 1.6\times10^{-11}$ at M1 and $4\times10^{-14}$ at Lagrange.
- **Hessian** (Lead's H_opt r2): 3 translation modes ($1.6$–$6.0\times10^{-5}$), next eigenvalue $+1.12\times10^{-2}$, so index 0.

**Findings**
- **Drop sizes:** H drops by $-1.1722\times10^{-3}$, which meets the pre-registered $\ge5\times10^{-4}$ threshold. σ ($-2.0\times10^{-5}$), Z ($-1.63\times10^{-4}$) and C14 ($-2\times10^{-6}$) do not.
- **Ranking:** σ ($5.2941954$) still beats H_opt ($5.2955041$) by $-1.309\times10^{-3}$.
- **Reddy Footnote 7:** Reddy's Figs. 9–10 values are reproduced at the alloy metric to within $6\times10^{-6}$ in $\mathcal{A}$. The footnote's printed inequality "$\mathcal{A}(\sigma)=1.094759>\mathcal{A}(H)=1.095271$" is numerically false as written. Both the figures and our runs give σ < H.

**Caveats**
- **C-H2a — where the H drop comes from.** The entire H effect is the alloy aspect ratio. Reddy's H uses $b/a=3.88$, while the ideal square–triangle stacking has $b/a = 2+\sqrt3 = 3.732$. The Lead's optimum is $b/a = 7.4444/1.9970 = 3.728$. "Metric locking" therefore matters only where the alloy metric deviates from the ideal tiling metric. The substantive H2 premise, that unlocked metrics might hide a WP-threatening FK phase, is **not supported**: nothing came within 0.002 of WP; σ remains $+0.00586$ above.
- **C-H2b — prior art for H.** An independent, unrefereed TCP catalogue (Kim, Nov 2026) lists `n20:Phys25` (Cmmm, 30 cells, $n_{12}{:}n_{14}{:}n_{15}=10{:}16{:}4$, i.e. H) at **5.295503** extrapolated. This matches H_opt (5.2955041) to $1\times10^{-6}$. Its σ is 5.294214 (README SE value 5.294193), which matches σ_opt. The "unlocked H" value is therefore **not new**.
- **C-H2c — spec deviation.** `optimize_metric_laguerre()` minimizes the **flat** $S_{\text{Lag}}$ only. Spec §2.2 required optimizing on both $S_{\text{Lag}}$ and the relaxed SE $S_{\text{cell}}$. The catalogue's Z (5.306703) lies $2.5\times10^{-5}$ below our "Z_opt" (5.306728), consistent with flat-only metric optimization leaving a small curved gain unrealised. This does not affect any verdict.

### 3.2 H5 — Sadoc–Mosseri $s^kt$ intergrowths (G2.2)

**Composition check.**
- **Sadoc–Mosseri Eq. (1)** (`1609.01624.txt` l. 209–219): $n_{12}=2n_s+\tfrac32 n_t$, $n_{14}=6n_s+n_t$, $n_{15}=n_t$.
- **Applied to $s^kt$:** with $n_s=k$ and $n_t=2$ per period, this gives $N=8k+7$ and $(n_{12},n_{14},n_{15})=(2k+3,\,6k+2,\,2)$.
- **Measured:** my parser finds exactly $7/14/2$ ($s^2t$), $9/20/2$ ($s^3t$) and $11/26/2$ ($s^4t$), with unique faces 155/209/263 (pentagons 138/186/234, hexagons 17/23/29).
- **Geometry:** row heights in the Lead's lattices ($Y\approx 2k+\sqrt3$ with edge $\ell\approx2$) match the ideal square–triangle rows.

Independent verification of the series:

| Structure | $N$ | My M1 r2 (PL UB) | Lead M1 r2 | My Lagrange p3 / p4 (r2) | Lead p3 | Max $\lvert V_i-1\rvert$ (Lead dump / mine) | Self-int. (Lead / mine) | Hessian (Lead r2) |
| :--- | ---: | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $s^2t$ | 23 | 5.29313120 | 5.29313237 | 5.29301285 / **5.29301284** | 5.29301286 | $6.4\times10^{-13}$ / $1.5\times10^{-10}$ | 0 / 0 (98.6k / 108.6k pairs) | 3 translation modes ~5e-5, next $+5.1\times10^{-3}$ |
| $s^3t$ | 31 | 5.29193352 | 5.29193421 | 5.29181308 / **5.29181307** | 5.29181308 | $7.2\times10^{-13}$ | 0 (132.7k) | — |
| $s^4t$ | 39 | 5.29122627 | 5.29122609 | **5.29110354** (p3) | 5.29110354 | $5.2\times10^{-13}$ | 0 (167.4k) | — |

For all three structures: $\chi=2$, doubling exactly 2.0, minimum foam-face area 0.281, minimum triple segment 0.297, and quadrature $\lvert q14-q20\rvert \le 6\times10^{-15}$.

Defect-insertion slope $(S-S_{\text{WP}})/x_{15}$, with $S_{\text{WP}}=5.28833899$ and my values:

| $k$ | Structure | $x_{15}$ | $S$ (mine) | Slope (mine) | Lead slope |
| ---: | :--- | :--- | :--- | :--- | :--- |
| 0 | Z_opt | 2/7 | 5.30672848 | 0.06436 | 0.06436 |
| 1 | H_opt | 2/15 | 5.29550413 | 0.05374 | 0.05374 |
| 2 | $s^2t$ | 2/23 | 5.29301284 | 0.05375 | 0.05375 |
| 3 | $s^3t$ | 2/31 | 5.29181307 | 0.05385 | 0.05385 |
| 4 | $s^4t$ | 2/39 | 5.29110354 | 0.05391 | 0.05391 |

**Verdict G2.2: PASS — H5 KILL confirmed for the $s^kt$ family.** Excess area is linear in $x_{15}$ with a positive slope of about $+0.054$ ($\gg +0.01$), and the slope is non-decreasing as $x_{15}\to0^+$.

**Context beyond the spec.**
- From the catalogue's other intergrowth-type TCP structures I computed excess slopes of **0.044** (σ, 5.294214), **0.047** (Shoemaker K), **0.049** (F), **0.054** (N56) and **0.059** (J). All are positive, so the KILL plausibly generalizes.
- A15–σ commensurate intergrowths, mentioned in the spec "if constructed", were **not** constructed (R7).

### 3.3 G2.3 — do $s^2t/s^3t/s^4t$ beat σ, H, P, Kelvin?

**Margins (my continuum values):**

| Structure | vs σ (5.2941954) | vs H (5.2955041) | vs P, Reddy (5.304074) | vs Kelvin (5.30627602) |
| :--- | :--- | :--- | :--- | :--- |
| $s^2t$ | $-0.0011826$ | $-0.0024913$ | $-0.0110612$ | $-0.0132632$ |
| $s^3t$ | $-0.0023823$ | $-0.0036910$ | $-0.0122609$ | $-0.0144629$ |
| $s^4t$ | $-0.0030919$ | $-0.0044006$ | $-0.0129705$ | $-0.0151725$ |

- Even the **verified PL upper bounds** ($s^2t$ 5.2931312) lie strictly below σ's continuum value.
- They also lie below the catalogue's N56 (5.294032), K (5.295246) and F (5.295844).
- **Statement supported:** these are, to our knowledge, the lowest computed equal-volume areas after WP.

**Why this is near-trivial:** beating σ is a direct consequence of the dilution law. With slope 0.0538 and σ's excess 0.00586, any $s^kt$ with $x_{15}<0.109$, i.e. $k\ge2$, beats σ. These structures approach A15 as $k\to\infty$. See §6.2 for the novelty verdict.

---

## 4. Spec S3 — Headline discovery `s3_uncon_N12_f13_0_curvedopt` (G3.1–G3.4)

### 4.1 Lattice, volumes, topology (independent)

| Quantity | Lead claim | Independent result |
| :--- | :--- | :--- |
| $\lvert\det P\rvert$ | 12.0 | 12.000000000000 (upper-triangular $P$ = diag(2.0320644, 1.9408954, 3.0425776) with small off-diagonals) |
| Cell volumes, Lead r3 dump | max rel err $8.0\times10^{-15}$ | $8.1\times10^{-15}$; $\sum V_i - 12 = 8.9\times10^{-15}$ |
| Cell volumes, **my own r3 mesh** | — | $7.4\times10^{-15}$ |
| Doubling ratio | 2.0 | 2.000000000000000 (both meshes) |
| Holonomy / closure / wedge-body consistency | 0 | Max $2.2\times10^{-15}$ / 0 unmatched edges / 0 mismatches |
| $\chi$ per cell | 2 | 2 for all 12 cells (both meshes) |
| **Periodic self-intersections** | n/a | **0**: Lead r2 (51.8k pairs), Lead r3 (187.2k), **my r3 (198.9k)**, plus both long-relaxed r2 meshes |
| Cell inventory | $1Z_{12}(0,12,0)+2Z_{13}(1,10,2)+4Z_{14}(0,12,2)+5Z_{14}(2,8,4)$ | **Identical** on Lead r2, Lead r3, my r3 and long-relaxed meshes (no 3-, 7- or 8-gons) |
| Unique faces | 82 = 6×4 + 60×5 + 16×6 | 82 = 6×4 + 60×5 + 16×6 |
| Euler per cell | — | $\sum(6-n)f_n=12$ holds for all four cell types |
| Mean $F$ / $F_{\text{rms}}$ | 13.6667 / 0.679 | 164/12 = 13.6667 / 0.6794 |
| Degeneracy margins | — | Minimum foam-face area **0.137**; minimum triple-line segment **0.321**; no near-T1 feature |
| Plateau angle residual (r3) | — | Max 4.0° (discretization, decreasing with $h$) |

### 4.2 Kelvin superiority (PL bound and continuum)

| Estimate | Value | vs Kelvin 5.30627602 |
| :--- | :--- | :--- |
| Lead M1 r3, printed | 5.303342338 | — |
| Lead M1 r3, **dumped mesh** (my exact recomputation; this is the mesh actually verified) | **5.3033423281** | $-0.0029337$ |
| My independent M1 r3 (pure `r`, no `u`/`V`) | **5.3033436259** | $-0.0029324$ |
| Long-relaxed r2 PL (4 000 `g`, topology unchanged, embedded): Lead mesh / my mesh | 5.3035157 / 5.3035185 | $-0.00276$ |
| Lagrange on my r2: p3 / p4 / p5 | 5.3032771393 / 5.3032767694 / 5.3032766710 | — |
| Lagrange on **my r3**: p3 / p4 | 5.3032764160 / **5.3032763733** | — |
| Lagrange on **Lead r3**: p3 / p4 | 5.3032764037 / **5.3032763770** | — |
| **Recommended continuum lock** | **5.3032764 ± 5×10⁻⁷** ($\mathcal{A}=1.0966300$) | **$-0.0029996$** |
| Quadrature, all Lagrange runs | $\lvert q-(q+6)\rvert\le 1.4\times10^{-14}$ in $A_{\text{int}}$ | — |

**Conclusions.** Both the verified embedded equal-volume PL upper bound and the high-order continuum lie strictly below Kelvin, by about 0.0029–0.0030. They also lie below Reddy's P phase (5.304074) and the catalogue's P (5.303968).

> **R1 (bug):** In `S3_n12_f13_curvedopt_results.json`, the fields `S_Lag_p3_r2` and `S_Lag_p4_r3` are **the same number**, `se_r2["lagrange"]["S_cell"]`. That value is a Lagrange **p = 4 on the r2** mesh (`polish_s3_n12_discoveries.py`), so both labels are wrong. The same mislabeled value (5.3032773256) went into the dashboard. The correct p = 4 on r3 value is 5.3032764 (above). The Kelvin margin is unaffected (−0.0030), but the continuum value moves by $-9.5\times10^{-7}$ and $\Delta_{\text{relax}}$ becomes 0.0143445. The same bug affects `s3_uncon_N12_f13_1_curvedopt`: my p4 r2 is 5.3064076, above Kelvin, consistent with the Lead.

> **R2 (PL-UB provenance):** `relax_fe_in_evolver()` prints the M1 area, runs `g 2`, then dumps. Every "PL upper bound" in the S2/S3 JSONs therefore refers to an **un-dumped** state that differs from the verified dumped mesh by ~1e-8. Cite the dumped-mesh area (here 5.3033423281) as the verified bound.

### 4.3 Second-order stability (genuine local minimum, not a saddle)

| Mesh | Ritz lowest 3 (translations) | Next eigenvalue | Other tests |
| :--- | :--- | :--- | :--- |
| Lead r3 dump | $+1.58, +1.61, +1.72\times10^{-5}$ | **$+3.70\times10^{-3}$** | SE `saddle`: "Lowest eigenvalue 1.60e-05. **Not a saddle point.**" |
| My r3 mesh | $-5.2, -4.5, -4.2\times10^{-4}$ | **$+2.96\times10^{-3}$** | — |
| My r2 mesh | $-1.9\times10^{-4}, -9.6\times10^{-5}, -7.8\times10^{-6}$ | **$+1.35\times10^{-2}$** | `saddle` along lowest mode lowers $A$ by only $5\times10^{-9}$ (translation-like) |
| H_opt r2 (control) | $+1.6, +5.3, +6.0\times10^{-5}$ | $+1.12\times10^{-2}$ | — |

- In every mesh there are **exactly three** near-zero modes, the torus translations, followed by a clear positive gap.
- The r2/r3 gap ratio ($1.35\times10^{-2}/3.0\times10^{-3}\approx4.5$) matches the expected $h^2$ scaling of the normal Hessian.
- SE inertia counts (`eigenprobe`) near zero proved **numerically unreliable** on some meshes. The Lead's N12 r2 dump even returned a negative count. Ritz values and `saddle` are the decisive evidence (R9).
- **Long-relaxation drift test** (4 000 `g` steps from the Lead's r2 and my r2): the area decreases and **saturates** (Lead's mesh: $\Delta A_{\text{int}}=-1.42\times10^{-4}$, constant to $10^{-14}$ after ~2 800 steps). The cell inventory, minimum face area (0.136) and minimum triple segment (0.3205) are **unchanged**, and there are 0 self-intersections. The drift is tangential mesh relaxation, not a slow T1.
- **Verdict:** a strictly stable Plateau foam modulo translations.
- **Not informative:** a random-jiggle test was attempted. SE's `jiggle` amplitude was not controlled by `temperature`, and it tangled the control (H_opt) as well. I report no conclusion from it.

### 4.4 Symmetry and primitivity

- **Primitivity.** The structure contains exactly one $Z_{12}$ per 12-cell lattice, so no non-trivial translation can map it onto itself ($\gcd(1,2,4,5)=1$). Numerically, the best non-trivial translation residual on cell centroids is 1.009, so no translation symmetry exists. It **cannot** be a supercell of a smaller periodic foam.
- **Centrosymmetry.** An inversion maps the 12 cell centroids onto same-type cells with maximum mismatch $9.1\times10^{-6}$ and per-cell area mismatch $4.3\times10^{-6}$. That is $\bar{P}1$ to discretization accuracy, **not exact**.
- **Inversion fixes two cells:** the $Z_{12}$ **and one $Z_{14}(2,8,4)$**. These are two distinct occupied inversion centres, not "only around the $Z_{12}$".
- **Orbit structure:** $Z_{12}$ (on centre), $Z_{14}(2,8,4)$ (on centre) + 2 pairs, $Z_{14}(0,12,2)$ in 2 pairs, $Z_{13}$ in 1 pair (R7).

### 4.5 Novelty (G3.2) — see §6.1 for the full assessment

### 4.6 $\Delta_{\text{relax}}$ spectrum and Laguerre-H4 (G3.3)

| Structure | $\Delta_{\text{relax}}=S_{\text{Lag}}-S_{\text{SE}}$ (Lead) | Independent recomputation |
| :--- | :--- | :--- |
| C14 / C15 | 0.00370 / 0.00370 | 0.003695 (opt), 0.003700 (C15): consistent with my p3 values |
| Z_opt / Z_xrd | 0.00560 / 0.00602 | 0.005604 / 0.006023 |
| σ_opt / H_opt / H_xrd | 0.00725 / 0.00729 / 0.00796 | 0.007248 / 0.007286 / 0.007957 (H_xrd is an outlier from the alloy metric) |
| BCC / A15 | 0.00846 / 0.00861 | 0.008464 / 0.008611 |
| β-Mn ($8Z_{12}+12Z_{14}(2,12,0)$, N = 20) | 0.01066 | $5.332527-5.321865=0.010662$. My p3 is 5.3218648; my parser confirms the inventory and 0 self-intersections. |
| N10_f13_0 / N10_f13_1 | 0.01071 / 0.01317 | From JSON (not re-run) |
| N12_f13_1 (curvedopt) | 0.0138 | $5.320203-5.306408=0.013795$ (my p4 r2 = 5.3064076) |
| N12_f13_0 (curvedopt) | 0.01434 | **0.0143445** (with corrected continuum) |

**Verdict G3.3: PASS — Laguerre-H4 PASS.**
- N12_f13_0 beats Kelvin, and three $F=13$ foams have $\Delta_{\text{relax}}\ge0.012$.
- **Interpretation caveat:** $\Delta_{\text{relax}}$ is not intrinsic. It depends on the flat Laguerre reference at a given lattice. β-Mn has no $F=13$ cell but does have 4-gons, and its $\Delta_{\text{relax}}=0.0107$. That suggests large $\Delta_{\text{relax}}$ tracks quadrilateral-face curvature generally, not $F=13$ specifically.
- **Rule:** use $S_{\text{SE}}$, not $\Delta_{\text{relax}}$, as the figure of merit.

### 4.7 G3.1 and G3.4

- **G3.1 PASS:** unconstrained $N=8$ rediscovered A15 (seed 801160, hop 0). My M1 r2 is 5.2884663 and my p3 is 5.2883390.
- **G3.4 NOT MET:** no WP beater.

**S3 scope deviations (R7):**
- Restarts were 36 ($N\le8$), 24 ($N=9,10$) and **18 ($N=12$)**, against the pre-registered "≥ 40".
- `s3_wyck_betaMn_N20` was SE-evaluated (`.fe`, dump and geometry audit exist) but is **missing** from `se_evaluated_candidates`.
- Regime B produced only 10 distinct topologies.

---

## 5. Spec S4 — Direct T1 surgery (G4.0, G4.1)

**Reproduction**
- **Base mesh:** I regenerated the Lead's flat equal-volume Laguerre A15 with the Lead's exporter in a temporary directory and popped the shortest triple edge: E0, length **0.277219**, identical to the Lead's.
- **Trajectory:** the new triangle starts at area $4.54\times10^{-2}$ with edges ~0.26. It shrinks about 10× per 5 conjugate-gradient steps: $3.0\times10^{-3}$ (5 steps), $2.5\times10^{-4}$ (10), $1.4\times10^{-6}$ (20), $2.5\times10^{-9}$ (70), at which point "Zero area for facet" warnings appear.
- **Match to Lead:** the plateau value **$S=5.2991504809$** reproduces the Lead's `coarse_S_cell = 5.299150481`.
- **Relaxed-base control:** the same happens on relaxed upstream `phelanc.fe` (E0 length 0.3133).
- **Refinement control:** after popping at r0 and **refining to r1**, the minimum triple edge goes 0.263 → 1.9e-3 → 1.7e-6 → 2e-10. The collapse is not a coarse-mesh artefact.
- **Not circular:** SE seeds the new triangle at finite size (vertices spread by $(\text{side}_1+\text{side}_2)/6$, `popfilm.c`), so the collapse criterion cannot be satisfied trivially.

**G4.0 PASS.** My parser on `s4_N8_single_E0_0277_r0` and `s4_N8_pair_E0_adjE2_r0` gives volumes $2.3\times10^{-15}$, $\chi=2$, doubling 2.0 and 0 defects. These are degenerate (zero-area) meshes, so this is a weak but valid integrity check.

**G4.1 CONDITIONAL.** The KILL is valid for the executed basin: single and paired `pop_edge_to_tri` on A15, $N=8$ and $N=16$, plus two stretched lattices. Scope gaps:
1. **Spec Protocol T1-B was not executed.** That protocol was exact 2–3/3–2 Pachner flips on the dual Delaunay complex, with direct polyhedral construction and outer lattice optimization. The script uses only SE `pop_edge_to_tri` at r0, and lattice relaxation is limited to two fixed tetragonal stretches.
2. **The target H4 cell was never constructed.**
   - Single pops create triangle-bearing $Z_{13}(f_3{=}1,f_5{=}9,f_6{=}3)$ cells (my parser), not the H4 sparse-quadrilateral $Z_{13}(f_4{=}1,f_5{=}10,f_6{=}2)$.
   - `has_f13: True` in `S4_evolver_t1_results.json` conflates these two types.
   - The "adjacent double-T1 (E0 + adj E2 → 4-gon on Z13)" produced **two triangles** (gon histogram 3:2). Only one incidental $Z_{13}(1,10,2)$ appears, alongside triangles and heptagons.
   - Cause: the second edge was selected before the first pop deleted the shared vertex.
3. **Relaxation was coarse only:** r0, `g 120`, with no r1/r2 or Hessian test on the post-pop states. My r1 retest covers E0 only.
4. **`pop_count` is only the last command's count.** SE resets the counter per command, so `pop_count: 1` for 8-edge cases does not certify 8 pops. The gon histograms (8 triangles for `all8xE0`) do show that all pops happened.
5. **Context:** S3 itself shows that $Z_{13}(1,10,2)$ cells exist in a stable, Kelvin-beating foam (N12). The S4 KILL must stay scoped to "A15-adjacent single/paired edge→triangle T1 basin". It must not be generalized to "non-Laguerre $F=13$ cells are unstable".

---

## 6. Adversarial Novelty Assessment

### 6.1 `s3_uncon_N12_f13_0_curvedopt` (N = 12, $\bar{P}1$-approximate)

**Inventory:** $1Z_{12}(0,12,0)+2Z_{13}(1,10,2)+4Z_{14}(0,12,2)+5Z_{14}(2,8,4)$; faces 6:4, 60:5, 16:6; $S=5.3032764$.

| Comparison structure | Relationship | Same structure? |
| :--- | :--- | :---: |
| **All FK/TCP phases.** Reddy 2018 (11 phases); Dutour Sikirić et al. 2010 (84 with ≤ 20 cells per fundamental domain, + 37 with 21 cells); the 131-topology TCP catalogue | TCP cells are only $Z_{12,14,15,16}$ with only pentagons and hexagons. N12 has 4-gons and $Z_{13}$. | **No** (impossible) |
| Kelvin (BCC, $Z_{14}(6,0,8)$) | Different cell types | **No** |
| Weaire–Phelan ($2Z_{12}+6Z_{14}(0,12,2)$) | Shares the $Z_{12}$ and $Z_{14}(0,12,2)$ types. WP has no 4-gons or $Z_{13}$, and $N=8$ vs 12. | **No** |
| Cox et al. 2017 DQ-A/B1/B2 | FK quasicrystal duals | **No** |
| **Gabbrielli 2009 "P42a"** (full text via mirror, `[S+]`) | **14 cells:** $4\,[1\text{-}10\text{-}2]+4\,[1\text{-}10\text{-}3]+4\,[2\text{-}8\text{-}4]+2\,[0\text{-}12\text{-}2]$. **No $Z_{12}$** (the paper states [0-12-0] is "not present in P42a"). Space group C12/c1 per Table 2 (row mapping inferred from a garbled table). Cost **5.303** (3 decimals); mean $F=13.71$. | **No.** Different $N$ (12 vs 14) and inventory: N12 has $Z_{12}$ and no $[1\text{-}10\text{-}3]$. However, **3 of P42a's 4 cell types reappear in N12**, and the costs **tie** within P42a's stated precision. |
| Williams (1968) β-tetrakaidecahedron packing | Pure $[2\text{-}8\text{-}4]$ cells | **No** |
| Supercell of any smaller foam | Excluded: unique $Z_{12}$, and translation residual ≈ 1.0 | **No** |

**Corrections to the Lead's framing of Gabbrielli (R3):**
- **Composition:** the brief's "10 Z14 + 4 Z13, zero Z12" is correct in counts but omits that the 10 $Z_{14}$ are of **three different types**.
- **Space group:** "tetragonal $P4_2/mnm$ / P42" is **wrong**. "P42" is the name of the Swift–Hohenberg *point pattern* ($L=12.9$), not a space group. The paper's Table 2 gives **C12/c1** (monoclinic).
- **Ledger:** C010 should be upgraded from `[S]` to `[S+]` with these facts, pending the publisher PDF.

**Verdict on Level 2 (G3.2): PASS — conditional.**
- **What is established:** against the pre-registered comparison corpus (Reddy 2018, Cox 2017, Gabbrielli 2009, Dutour Sikirić 2010), N12 is a **combinatorially new**, verified (embedded, equal-volume, stable, quadrature-checked) periodic equal-volume foam that beats Kelvin. That is exactly the G3.2 criterion.
- **Conditions on public wording:**
  1. It is the **second known non-FK, quadrilateral-bearing Kelvin counterexample**, after P42a, and belongs to the same "Matzke-like" cell family. It must not be described as the first such foam.
  2. Its area **cannot be ranked against P42a** until P42a's area is known to $\ge 5$ decimals, which requires reconstruction or the publisher text.
  3. Literature exhaustiveness beyond the named corpus is **not** certified. Not checked: Phelan (1996) "generalisations", Kraynik–Reinelt–van Swol ordered structures, Sullivan's foam constructions, and post-2009 Matzke-like periodic foams.
  4. Claim the symmetry as "$\bar{P}1$ to discretization accuracy", not exact.

### 6.2 $s^2t$, $s^3t$, $s^4t$

- **Sadoc & Mosseri (2016), App. B.** The text (`1609.01624.txt` l. 451–458) explicitly defines this family: "linear rows of squares and of triangles, which alternate with **any sequence** and relative densities … periodic, quasiperiodic, disordered". Combined with their unique FK decoration rule (Eq. 1), every periodic $s^kt$ is a **previously described structure**.
- **Cox et al. (2017), Conclusion.** The text (`1610.09286.txt` l. 518–523) states that these structures "would fall very close to the A15 point, and can be seen as an A15 crystal interrupted by planar defects. They should therefore have very close surface area values, **presumably lower than those discussed in the present paper**". This is precisely the observed outcome.
- **Not previously computed (best available evidence).**
  - Reddy (2018) and Cox (2017) give no equal-volume areas for them.
  - The TCP catalogue has no row with ratios 7:14:2, 9:20:2 or 11:26:2, and its enumeration stops at 21 cells per fundamental domain (plus a few alloy phases).
  - Dutour Sikirić et al. 2010 covers ≤ 20 cells, while $N=23,31,39$ are larger.
  - Sullivan (1998/2000) "Foams and Emulsions" was not available locally; whether it lists $s^kt$ areas is `[U]`.
- **Verdict:** **not genuinely novel structures → Level 2 not granted** for G2.3. The correct record is *"first (to our knowledge) verified equal-volume areas of the Sadoc–Mosseri $s^kt$ intergrowths, quantitatively confirming Cox et al.'s conjecture and yielding the lowest computed non-A15 areas ($s^4t$: 5.2911035)"*. This is a solid `[V]` computational result, not a discovery of a new foam topology.

---

## 7. Required Corrections / Caveats (before updating `CLAIM_LEDGER.md`, `RESEARCH_PROTOCOL.md`, `dashboard/`)

- **R1 — Lagrange mislabeling bug (S3).**
  - Fix `polish_s3_n12_discoveries.py`. `S_Lag_p3_r2` and `S_Lag_p4_r3` both store the p4-on-r2 value.
  - Replace the N12_f13_0 headline continuum with **5.3032764 ± 5×10⁻⁷** (p4 on r3; two independent meshes agree to $4\times10^{-9}$).
  - Update `A_sphere`, `Q_iso` and `delta_relax_curved` (0.0143445), and the dashboard `S_cell`.
- **R2 — PL-UB provenance.** Cite the **dumped** mesh area as the verified PL bound: 5.3033423281 for N12 r3. Either remove the `g 2` between print and `dump` in `relax_fe_in_evolver()`, or recompute the area from the dump.
- **R3 — Gabbrielli facts.**
  - Correct as in §6.1: 14 cells, four types including [1-10-3], no $Z_{12}$, C2/c (Table 2), "P42" = point pattern, cost 5.303.
  - Record a near-tie with N12 and no ranking.
  - Upgrade C010 to `[S+]` and obtain the publisher PDF.
- **R4 — $s^kt$ novelty.** Reclassify as "first verified computation of a previously described family". Cite Sadoc–Mosseri App. B and Cox et al. §Conclusion. Do not claim Level 2 for $s^kt$. State that beating σ follows from the dilution law ($k\ge2$).
- **R5 — H2 framing.**
  - The PASS is on the letter of the gate.
  - The effect is confined to H's alloy aspect ratio (3.88 vs ideal 3.732).
  - The H_opt value matches an independent prior computation (catalogue Phys25 = 5.295503, `[S]`).
  - The substantive "hidden WP threat" premise is not supported.
- **R6 — Footnote 7.** Record as a typographical inconsistency in Reddy et al. Figs. 9–10 (σ < H) are reproduced; the footnote's printed inequality is false as written.
- **R7 — Undeclared spec deviations.**
  - S2: metric optimized on flat $S_{\text{Lag}}$ only; A15–σ intergrowths not built.
  - S3: restarts 36/24/18 < 40; β-Mn missing from `se_evaluated_candidates`; Regime B coverage thin.
  - S4: Protocol T1-B not executed; no lattice relaxation beyond two fixed stretches.
  - Record all of these as amendments or waivers (`assay` sealed-spec discipline).
- **R8 — S4 scope and labels.**
  - Restrict the KILL to "A15-adjacent single/paired edge→triangle T1 basin".
  - Split `has_f13` into $Z_{13}$ types; the single-pop $Z_{13}$ are triangle-bearing (1,0,9,3).
  - Fix the "4-gon on Z13" description of the paired case (it produced two triangles).
  - Fix or rename `pop_count`.
  - Do not generalize to "non-Laguerre $F=13$ cells are unstable"; S3's N12 contradicts that.
- **R9 — Stability reporting.**
  - Report N12 stability as "normal Hessian positive definite modulo 3 translation modes (gap $+3.7\times10^{-3}$ at r3 on the Lead's mesh, $+3.0\times10^{-3}$ on an independent r3 mesh); SE `saddle`: not a saddle point".
  - Note that `eigenprobe` inertia counts near zero are unreliable on these meshes; use Ritz.
- **R10 — Symmetry wording.** Use "$\bar{P}1$ to discretization accuracy ($9\times10^{-6}$)", with two occupied inversion centres ($Z_{12}$ and one $Z_{14}(2,8,4)$).
- **R11 — Dashboard.**
  - `s3_uncon_N12_f13_1` (5.306408) does **not** beat Kelvin; label it accordingly.
  - Set `opus_verified: true` only for structures verified here: N12_f13_0, $s^2t$, $s^3t$, $s^4t$, σ_opt, H_opt (numerics).
  - Novelty labels per §6.
- **R12 — Literature review update.**
  - LITERATURE_REVIEW §3.5 ("only five distinct structures beat Kelvin") is outdated. The TCP catalogue (`[S]`, unrefereed, Nov 2026) reports ≥ 15 TCP topologies below Kelvin, including N56 (5.294032 < σ).
  - Add it as a new `[S]` source with its Zenodo DOIs.
- **R13 — Reporting of Hessian runs and Lagrange protocol.** Raw `hessian` steps after Lagrange conversion diverged on these meshes in my runs; line-search-only steps were stable. Keep `hessian_seek` (as the Lead does) and never mix in raw `hessian` for Lagrange stages on Laguerre-derived meshes.

---

## 8. Recommended Locked Values (Cycle 1)

| Structure | Verified PL upper bound (embedded, equal-volume, independently re-parsed) | Continuum estimate | Status |
| :--- | :--- | :--- | :--- |
| N12_f13_0 (novel vs pre-registered corpus) | **5.3033423281** (Lead r3 dump); independent r3: 5.3033436259 | **5.3032764 ± 5×10⁻⁷** | Kelvin counterexample `[V]`; novelty conditional |
| $s^4t$ ($N=39$) | 5.2912261 (Lead r2 dump) | **5.2911035 ± 1×10⁻⁶** (p3, r2) | `[V]`; family previously described |
| $s^3t$ ($N=31$) | 5.2919342 (Lead r2 dump) | **5.2918131 ± 1×10⁻⁶** | `[V]` |
| $s^2t$ ($N=23$) | 5.2931324 (Lead r2 dump) | **5.2930128 ± 1×10⁻⁶** | `[V]` |
| σ (metric-unlocked) | 5.2943113 (Lead r2 dump) | **5.2941954 ± 1×10⁻⁶** | `[V]`; matches catalogue |
| H (metric-unlocked) | 5.2956205 (Lead r2 dump) | **5.2955041 ± 1×10⁻⁶** | `[V]`; matches catalogue Phys25 |
| H (Reddy XRD metric) | 5.2967939 (Lead r2 dump; volume error 4.7e-11) | **5.2966763 ± 1×10⁻⁶** | `[V]`; reproduces Reddy Fig. 9 |

The ±1×10⁻⁶ on r2-based values reflects the V1-measured r2 Lagrange discretization error (~2–3×10⁻⁷) with margin.

---

## 9. Reproduction Notes

- **Location.** Auditor scripts and outputs are in the session scratchpad (`audit/indep_geom.py`, `audit/v2/{se,lag,eig,stab,t1,geom}/`), not in git.
- **Commands used:**
  - Independent SE protocol: §1.2.
  - Lagrange: `lagrange p; integral_order_2d := q; g 10; hessian_seek×5`, then a recheck at $q+6$.
  - Stability: `eigenprobe`, `ritz(-0.01,8)`, `saddle`, and the 4 000-step `g` drift test.
- **Lead code.** It was run only in temporary directories, with `PYTHONDONTWRITEBYTECODE=1`, via `.venv/bin/python` (G2.0 self-test, G3.0 certification, regeneration of flat A15 for S4).
- **Repository state.** No Lead script, result JSON or structure file was modified. Pre-existing uncommitted Lead changes (`.gitignore`, `dashboard/data/manifest.json`, `docs/RESEARCH_PROTOCOL.md`) were left untouched.
- **Web sources** (read during the audit; untrusted, treated as data):
  - Gabbrielli (2009) full text, third-party mirror: <https://silo.tips/download/a-new-counter-example-to-kelvin-s-conjecture-on-minimal-surfaces>. DOI 10.1080/09500830903022651.
  - TCP foam catalogue: <https://github.com/HyukdongKim/tcp-foam-catalog>, raw CSV `data/tcp_foam_catalog.csv`, v1.3 (Nov 10, 2026).
