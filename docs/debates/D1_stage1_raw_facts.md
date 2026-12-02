# Debate D1 — Stage 1 Raw Verified Observations & Constraints (Zero-Anchoring Input)

**Date (UTC):** 2026-12-02  
**Zero-Anchoring Audit:** This document contains **ONLY** verified mathematical definitions, Opus-L3-audited Level 1 measurements, exact geometric constraints, and verified primary-source literature status. It contains **ZERO** Lead-proposed hypotheses, candidate lists, track names, or strategy hints.

---

## 1. Problem Statement & Verified Normalization

Partition $\mathbb{R}^3$ into equal-volume cells ($V_i = V_0$) minimizing average boundary area per unit-volume cell (shared-face convention):
$$S_{\text{cell}} = \frac{2 A_{\text{int}}}{N V_0^{2/3}} = \frac{2 A_{\text{int}}}{N^{1/3} V_{\text{torus}}^{2/3}}, \quad \mathcal{A} = \frac{S_{\text{cell}}}{(36\pi)^{1/3}}, \quad Q = \frac{36\pi}{S_{\text{cell}}^3}$$
where $(36\pi)^{1/3} = 4.8359758620494089...$ (single-sphere lower bound; cannot tile $\mathbb{R}^3$).

## 2. Independently Audited Level 1 Baselines (`V1_baselines_audit.md`, Opus L3 PASS)

| Structure | Cell Types & Topology | Flat Voronoi / Weighted Voronoi $S_{\text{cell}}$ | Continuum Estimate $S_{\text{cell}}$ (`[V]` numerical) | Verified Embedded Equal-Vol PL Upper Bound (`M1`) | Per-Cell Areas & Pressures (at $V_i=1$) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Kelvin** (`twointor.fe`, BCC $Im\bar{3}m$, $N=2$) | 1 type: $F=14$ (6 planar curved-edge quads, 8 zero-MC saddle hexagons) | Exact flat BCC: $3(1+2\sqrt{3})/4^{2/3} = 5.31473970$ ($\mathcal{A}=1.09900046$, $Q=0.75336663$) | **$5.30627602 \pm 10^{-8}$** (central `5.306276020`, $\mathcal{A}=1.0972503113$, $Q=0.7569773097$; Lagrange $p=6$ r3 = `5.306276020266`) | `5.306285973371` (`M1 r5`, 73,728 facets, 0 self-intersections, vol rel err $\le 3.3\times 10^{-16}$) | Both identical: $S = 5.306276$, $p = 0$ |
| **Weaire–Phelan** (`phelanc.fe`, A15 $Pm\bar{3}n$, $N=8$) | 2 types: $2\times Z_{12}$ ($12\times 5$-gons) + $6\times Z_{14}$ ($12\times 5$-gons + $2\times 6$-gons); $\langle F \rangle = 13.5$ | Exact flat equal-vol weighted Voronoi (Kusner–Sullivan Eq. A14, $c=2^{1/3}$): $5.296950417...$ ($\mathcal{A}=1.09532193$) | **$5.28833899 \pm 10^{-8}$** (central `5.288338993`, $\mathcal{A}=1.0935412301$, $Q=0.7647060285$; Lagrange $p=5$ r3 = `5.288338993177`) | `5.288347313140` (`M1 r4`, 70,656 facets, 0 self-intersections, vol rel err $\le 1.2\times 10^{-15}$) | $Z_{12}$: $S = 5.256158$, $p_{12}-p_{14} = +0.166202$ (outward bulge); $Z_{14}$: $S = 5.299066$ |

- Relative reduction of WP vs. Kelvin: **`0.338034%`** ($\Delta S_{\text{cell}} = -0.01793703$).
- Unweighted A15 Voronoi volumes prior to equalization: $V_{Z12} \approx 0.9765$, $V_{Z14} \approx 1.0078$ ($\sim 3\%$ disparity).
- Both baselines have positive-definite normal Hessians (0 negative eigenvalues modulo 3 global translations).
- **Numerical pitfall verified in V1:** Under default 6th-order Gauss quadrature in Surface Evolver `M 2`, over-relaxed meshes can under-report true area by up to 1.3%. Thus `M 2` is a **non-bound**; verified record claims require an independently verified embedded equal-volume PL (`M 1`) upper bound $< 5.28833898$ plus like-for-like high-order quadrature-converged continuum comparison $< 5.28833899$. **No rigorous mathematical lower bound exists** for Kelvin, WP, or the global problem.

## 3. Exact Geometric Constraints & Primary-Source Literature Status

- **Plateau / Almgren–Taylor (1976):** Smooth CMC faces meet 3-fold at $120^\circ$ along edges; edges meet 4-fold at $\theta_t = \arccos(-1/3) \approx 109.47122^\circ$ at vertices. Euler per simple cell: $(6 - \langle e_F \rangle) F = 12$.
- **Ideal Flat-Faced Plateau Cell (Coxeter 1958; Hilgenfeldt et al. 2004):** $e_F^* = 2\pi/(\pi - \theta_t) \approx 5.1043$, $F^* \approx 13.397$; interpolated heuristic area $\approx 5.254$ (unproved).
- **Frank–Kasper / TCP Dual Foams (Reddy et al. 2018, `arXiv:1806.01726` Figs. 7–18, SE equal-vol $\mathcal{A}$ vs unequal-vol CVP $\mathcal{A}_{\text{CVP}}$):**
  - `A15` ($n=8, \langle Z\rangle=13.500$, $Z_{12}, Z_{14}$): equal `1.093541` (`5.28834`), CVP `1.094924`
  - `sigma` ($n=30, \langle Z\rangle=13.467$, $Z_{12}, Z_{14}, Z_{15}$): equal `1.094759` (`5.29423`), CVP `1.094909` *(note primary-source Footnote 7 inconsistency on sigma/H)*
  - `H` ($n=30, \langle Z\rangle=13.467$): equal `1.095271` (`5.29670`), CVP `1.094832`
  - `P` ($n=56, \langle Z\rangle=13.429$): equal `1.096795` (`5.30407`), CVP `1.094704`
  - `BCC` ($n=2, \langle Z\rangle=14.000$): equal `1.097251` (`5.30628`), CVP `1.099000`
  - `Z` ($n=7, \langle Z\rangle=13.429$): equal `1.097376`, CVP `1.093898`
  - `delta` ($n=56, \langle Z\rangle=13.429$): equal `1.097710`, CVP `1.096451`
  - `M` ($n=52, \langle Z\rangle=13.385$): equal `1.099034`, CVP `1.094161`
  - `mu` ($n=39, \langle Z\rangle=13.385$): equal `1.099231`, CVP `1.094396`
  - `p-sigma` ($n=26, \langle Z\rangle=13.385$): equal `1.099258`, CVP `1.094626`
  - `C14` ($n=12, \langle Z\rangle=13.333$, $Z_{12}, Z_{16}$): equal `1.100958`, CVP `1.093925`
  - `C15` ($n=24, \langle Z\rangle=13.333$, $Z_{12}, Z_{16}$): equal `1.100958`, CVP `1.093382` (unconstrained variable-volume $\mathcal{A}=1.085426$; natural CVP volumes $V_{Z12} \approx 0.92$, $V_{Z16} \approx 1.16$)
- **Quasicrystalline Foams (Cox, Graner, Mosseri & Sadoc 2017, `arXiv:1610.09286`):** 3 dodecagonal quasicrystalline FK foams (2D quasiperiodic, 1D periodic, finite discs up to ~2000 bubbles): `DQ-A` (only $Z_{12}, Z_{14}, Z_{15}$, $\langle Z\rangle \approx 13.464$) beat Kelvin and approached but did not beat WP; `DQ-B1/B2` (with $Z_{16}$) $\ge$ Kelvin. Across FK phases (including Kraynik's 162-site `Bergman` & `SM`), area followed empirical fit $S_{\text{cell}} \approx 5.274 + 0.02\,F_{\text{rms}}$ where $F_{\text{rms}} = \sqrt{\langle (F - 13.39)^2 \rangle}$.
- **Other Literature:** Gabbrielli (2009, `[S]`): non-FK periodic foam with 4-, 5-, 6-sided faces from 3D Swift–Hohenberg beat Kelvin but not WP. Kraynik et al. (2003): random monodisperse foams did not beat WP. Dutour Sikirić et al. (2010, `[S]`): enumerated 84 FK space-fullerenes (vs. 27 known alloys). Cesaroni & Novaga (2023–2026, `arXiv:2302.07112`, `2407.07534`, `2603.27221`): proved existence/regularity of minimal lattice-periodic foams and strict local minimality of BCC among parallelohedra; confirmed Kelvin problem and single-cell lattice Kelvin remain open. Domokos et al. (2025, `arXiv:2412.04491`): linked Kelvin cell to Schwarz P/D soft tilings.
- **Compute Environment:** Apple Silicon macOS, Surface Evolver 2.70a (8-cell WP to 10 digits in <10s), Python 3.10 (`numpy`, `scipy`, `mpmath`, `sympy`, `trimesh`), Lean 4.
