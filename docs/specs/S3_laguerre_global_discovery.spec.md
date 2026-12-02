# Sealed Pre-Registration Specification — S3 (C1-2): Anti-Glass Periodic Laguerre Global Discovery (Unconstrained Small-$N$ + Crystallographic Wyckoff Orbits)

- **Spec ID:** `S3` (Cycle 1, Campaign `C1-2` from Debate `D1`)
- **Hypotheses Tested:** **H3** (Unscreened equal-volume space-fullerenes & low-$\text{Var}(V_{\text{Vor}})$ packings), **Laguerre-H4** ($F=13$ sparse-quadrilateral $f_4=1$ topological bridges), and **$\Delta_{\text{relax}}$ Non-Uniformity Check** (Carbon High Stage 2 Guardrail 1)
- **Author:** Lead Researcher (Gemini 4 Neon XHigh)
- **Independent Auditor:** Claude Code Opus (`xhigh`, Dispatch `ctx_6f3e054ab1a2`, `L3`)
- **Date (UTC):** 2026-12-02

---

## 1. Scientific Questions

1. **Unconstrained Global Landscape (Small $N$, Anti-Glass Regime A):** For $N \in \{3, 4, 5, 6, 7, 8, 9, 10, 12\}$ equal-volume cells on a completely unconstrained triclinic 3D flat torus $P \in SL_3(\mathbb{R})$ ($|\det P| = N$), what are the lowest-area flat equal-volume Laguerre topologies and their Surface-Evolver-relaxed continuum areas? Does unconstrained global optimization independently rediscover `A15` ($N=8$) and `BCC` ($N=2, 4, 8, \dots$), AND does it uncover any novel non-FK / $F=13$-bearing periodic foams beating Kelvin ($< 5.306276$) or threatening Weaire–Phelan ($< 5.28833898$)?
2. **Crystallographic Wyckoff-Orbit & Space-Group Discovery (Larger $N$, Anti-Glass Regime B):** To prevent Kraynik-glass trapping at $N \ge 12$, what equal-volume Laguerre + Surface Evolver foams arise across symmetry-constrained Wyckoff-orbit searches in high-symmetry 3D space groups — specifically including chiral/gyroid cubic groups ($I\bar{4}3d$, $Ia\bar{3}d$, $I4_132$, $P4_132$, $Pm\bar{3}$, $Im\bar{3}$, $Pm\bar{3}n$, $Fd\bar{3}m$), tetragonal groups ($P4_2/mnm$, $I4/mmm$, $I\bar{4}2d$, $P4_2/mmc$), hexagonal/trigonal groups ($P6/mmm$, $P6_3/mmc$, $R\bar{3}m$), and orthorhombic groups ($Immm$, $Fddd$, $Pbam$, $Cmmm$), plus 3D icosahedral approximant ($1/1$ cubic $Pm\bar{3} / Im\bar{3}$) and multi-wave level-set seeds?
3. **H4 ($F=13$ Sparse-Quadrilateral Bridge) & $\Delta_{\text{relax}}$ Spread Test:** Do $F=13$-bearing ($f_4=1, f_5=10, f_6=2$) equal-volume periodic foams achieve lower $F_{\text{rms}}$ and/or anomalously large curved relaxation gains $\Delta_{\text{relax}} = S_{\text{Lag}} - S_{\text{SE}} > 0.012$ compared to cubic `BCC` (`0.00846`) and `A15` (`0.00861`)?

---

## 2. Exact Algorithms & Numerical Standards

1. **C-Accelerated Exact 3D Periodic Equal-Volume Laguerre Kernel (`experiments/scripts/fast_laguerre.c`):**
   - Exact C99 port of `laguerre_periodic.py`'s 3D halfspace clipping + analytical Jacobian $J_{ij} = -A_{ij}/(2d_{ij})$ damped Newton equal-volume solver, compiled via `clang -O3 -shared -fPIC` and wrapped via `ctypes`.
   - **Mandatory Kernel Certification Gate (`G3.0`):** Before any discovery run, certify `fast_laguerre.c` against pure-Python `laguerre_periodic.py` on `BCC`, `A15`, `sigma`, and 20 random triclinic seeds ($N=4..16$): flat $S_{\text{Lag}}$ parity `< 1e-12`, volume equality `< 1e-11`, identical cell face counts.
2. **Two-Regime Anti-Glass Global Optimizer (`experiments/scripts/run_s3_global_discovery.py`):**
   - **Regime A (Unconstrained Triclinic Multi-Start, $N \in \{3, 4, 5, 6, 7, 8, 9, 10, 12\}$):**
     - Per $N$: $\ge 40$ independent randomized restarts initialized from Sobol/jittered packings + Lloyd centroidal Voronoi warmup + random unimodular lattice shears $P \in SL_3(\mathbb{R})$.
     - Optimize all $3N - 3$ site degrees of freedom + 5 unimodular lattice parameters (upper-triangular $P$ with $\det P = N$) using multi-stage Powell / coordinate-pattern + Nelder–Mead / L-BFGS-B + basin-hopping random kicks, tracking exact topological fingerprints `(N, sorted(Z_p), face_gon_hist)` to deduplicate basins.
   - **Regime B (Crystallographic Wyckoff-Orbit Discovery, $N \in \{4..32\}$):**
     - Enumerate single-orbit and 2-orbit/3-orbit combinations across curated cubic, chiral/gyroid, tetragonal, hexagonal, and orthorhombic space groups (generating full crystallographic orbits from 1–4 free Wyckoff parameters + 0–2 cell aspect ratios, typically only 1–6 total continuous variables!).
     - Run dense global multi-start optimization (Latin hypercube / Sobol + Nelder–Mead / Powell) over the low-dimensional Wyckoff parameter space at exact equal volume $V_i = 1$.
3. **Wide Surface Evolver Handoff Gate (Honoring Carbon High Stage 2 Guardrail 1):**
   - Hand off to exact `laguerre_periodic.py` `.fe` export + Opus-V1-safe Surface Evolver relaxation (`M 1` `r0..r2` + `Lagrange p=3` with `integral_order_2d := 14` & `20` quadrature check) + `verify_mesh_geometry.py`:
     - **Every** distinct topology reaching $S_{\text{Lag}} \le 5.3065$, **PLUS**
     - Top-3 distinct $F=13$-bearing topologies per $N$ (and top-10 Wyckoff $F=13$-bearing topologies) up to $S_{\text{Lag}} \le 5.312$, **PLUS**
     - Overall best topology per $N \in \{3..12\}$ regardless of threshold (so the exact small-$N$ Pareto frontier is recorded honestly without selection bias).
   - Any candidate achieving $S_{\text{SE}} < 5.306276$ (beats Kelvin) or $< 5.28833898$ (beats WP) is re-run at higher refinement (`M 1 r3` + `Lagrange p=4` quadrature check) and queued for independent **Claude Code Opus L3 audit (`V2`)**.

---

## 3. Pre-Registered PASS / KILL Gates

| Gate | Criterion | Threshold |
| :--- | :--- | :--- |
| **G3.0 C-Kernel Parity** | `fast_laguerre.c` vs Python `laguerre_periodic.py` on `BCC`, `A15`, `sigma`, and 20 random triclinic seeds | `max |S_C - S_Py| < 1e-12`, `max |V_i - 1| < 1e-11`, 100% identical face-count vectors |
| **G3.1 Rediscovery Sanity** | Unconstrained Regime A at $N=8$ independently rediscovers `A15` (`S_Lag <= 5.2970`, `S_SE <= 5.2884`) from random starts | Rediscovered in $\ge 1$ unconstrained random start |
| **G3.2 H3/H4 Novel Kelvin-Beater (Level 2)** | Discover $\ge 1$ genuinely novel (absent from Reddy 2018 / Cox 2017 / Gabbrielli 2009 / Dutour Sikirić 2010) equal-volume periodic foam beating Kelvin (`S_SE < 5.306276`) | Passes `verify_mesh_geometry.py` (`all_ok=True`) + independent **Opus L3 audit (`V2`)** including novelty check |
| **G3.3 H4 ($F=13$) & $\Delta_{\text{relax}}$ Verdict** | Compare $F=13$-bearing basins against pure FK basins on both $S_{\text{SE}}$ and $\Delta_{\text{relax}} = S_{\text{Lag}} - S_{\text{SE}}$ | **Laguerre-H4 PASS** if any $F=13$-bearing Laguerre foam beats Kelvin (`< 5.306276`) or exhibits $\Delta_{\text{relax}} \ge 0.012$; **Laguerre-H4 KILL** if all discovered $F=13$ Laguerre basins remain $> 5.3063$ with $\Delta_{\text{relax}} < 0.012$ |
| **G3.4 Level 3 Record Gate** | Any candidate beating Weaire–Phelan | Independently verified embedded equal-volume PL (`M 1`) upper bound `< 5.28833898` AND like-for-like high-order quadrature continuum `< 5.28833899` + **Opus L3 audit** |

---

## 4. Exposure & Waivers
- **Declared waivers:** None.
- **Target outputs:** `experiments/scripts/fast_laguerre.c`, `experiments/scripts/run_s3_global_discovery.py`, `experiments/results/S3_global_discovery_results.json`, reproducible `.fe` and cell JSONs in `structures/candidates/`, dashboard refresh, and Opus L3 audit (`V2`).
