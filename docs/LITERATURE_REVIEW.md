# Project Kelvin — Primary-Source Literature Review (Cycle 1)

**Date (UTC):** 2026-12-02  
**Evidence Discipline:** All quantitative claims are tagged per `assay` I1 (`[V]` verified first-hand from downloaded primary-source PDF/HTML/code; `[S]` secondary search summary awaiting primary PDF access; `[E]` derived/estimated; `[U]` unknown). Full primary PDFs are cached locally in `papers_local/` (gitignored).

---

## 1. Problem Formulation & Standard Normalization Conventions

The **Kelvin Problem** (W. Thomson, Lord Kelvin, *Phil. Mag.* 24:503–514 / *Acta Math.* 11:121–134, 1887) asks for a partition of $\mathbb{R}^3$ into cells of equal volume ($V_i = V_0$) minimizing total interfacial surface area per unit volume.

Because the literature uses four mathematically equivalent normalizations, Project Kelvin explicitly reports all four and standardizes on **$S_{\text{cell}}$** (shared-face convention, unit-volume cells) as the primary headline metric:

| Symbol | Definition (for $N$ cells of equal volume $V_0 = V_{\text{torus}}/N$, unshared interface area $A_{\text{int}}$) | Sphere Lower Bound | Flat BCC (Truncated Octahedron) |
| :--- | :--- | :---: | :---: |
| **$S_{\text{cell}}$** (primary) | Average cell boundary area per unit-volume cell: $\dfrac{2 A_{\text{int}}}{N V_0^{2/3}} = \dfrac{2 A_{\text{int}}}{N^{1/3} V_{\text{torus}}^{2/3}}$ | $(36\pi)^{1/3} \approx 4.83597586$ | $\dfrac{3(1 + 2\sqrt{3})}{4^{2/3}} \approx 5.31473970$ |
| **$S_{\text{int}}$** | Unshared interfacial area per unit-volume cell: $\dfrac{A_{\text{int}}}{N V_0^{2/3}} = \dfrac{1}{2} S_{\text{cell}}$ | $\approx 2.41798793$ | $\approx 2.65736985$ |
| **$\mathcal{A}$** (Reddy–Grason) | Sphere-normalized dimensionless area: $\dfrac{S_{\text{cell}}}{(36\pi)^{1/3}}$ | $1.000000$ | $\approx 1.09900046$ |
| **$Q$** (Isoperimetric quotient) | $Q = \dfrac{36\pi}{S_{\text{cell}}^3} = \mathcal{A}^{-3}$ (higher is better) | $1.000000$ | $\approx 0.75336663$ |

---

## 2. Historical Benchmarks, Lower Bounds & Necessary Conditions

### 2.1 Regularity & Plateau's Laws
- **F. J. Almgren Jr. (1976)** (*Mem. AMS* 4(165)) and **J. E. Taylor (1976)** (*Ann. Math.* 103:489–539, 541–546) proved existence/almost-everywhere regularity and classified area-minimizing singular cones in $\mathbb{R}^3$: smooth constant-mean-curvature faces meet in threes along smooth edges at $120^\circ$, and edges meet in fours at vertices at the tetrahedral angle $\theta_t = \arccos(-1/3) \approx 109.47122^\circ$ `[V: cited & summarized in arXiv:1610.09286 §2.1 & arXiv:2407.07534 Prop. 5.1]`.
- For any simple foam (3-fold edges, 4-fold vertices), Euler's formula on each individual cell implies $(6 - \langle e_F \rangle) F = 12$ `[V: arXiv:1610.09286 §2.1]`.

### 2.2 Theoretical Lower Bounds & Idealized Benchmarks
- **Trivial Single-Cell Isoperimetric Bound (Sphere):** $S_{\text{cell}} \ge (36\pi)^{1/3} \approx 4.83597586$ ($\mathcal{A} = 1$) `[V: elementary / arXiv:1610.09286 §2.2]`. Cannot tile $\mathbb{R}^3$.
- **Hypothetical Ideal Flat-Faced Plateau Cell ("Coxeter Statistical Honeycomb"):** Enforcing flat identical faces meeting at $\theta_t = \arccos(-1/3)$ gives ideal edges per face $e_F^* = 2\pi / (\pi - \theta_t) \approx 5.1043$ and ideal faces per cell $F^* = 12 / (6 - e_F^*) \approx 13.397$ (Coxeter 1958, *Illinois J. Math.* 2:746–758) `[V: arXiv:1610.09286 §2.2]`. Interpolating analytic regular-cell areas (Hilgenfeldt, Kraynik, Reinelt, Sullivan 2004, *EPL* 67:484–490) gives a **heuristic/conjectural** ideal-bubble surface area of $S_{\text{cell}} \approx 5.254$ `[V: arXiv:1610.09286 §2.2, explicitly noted as unproved conjecture]`.
- **Kusner (1992):** *Proc. R. Soc. Lond. A* 439:683–686 proved that for equal-pressure minimal foams (zero mean curvature faces, e.g., single-cell-type foams), the average number of faces per cell satisfies $\langle F \rangle \ge 13.397...$ `[S: secondary summary; primary PDF not yet downloaded]`.
- **2D Analogue Solved (Hales 2001):** T. C. Hales (*Discrete Comput. Geom.* 25:1–22, 2001) proved the Honeycomb Conjecture in $\mathbb{R}^2$: regular hexagons minimize perimeter among all equal-area partitions of $\mathbb{R}^2$ `[V: cited in arXiv:1610.09286 §2.2, arXiv:2302.07112 Thm. 4.1]`.
- **Rigorous Global Lower Bound in $\mathbb{R}^3$:** Remains **completely open**; no non-trivial rigorous lower bound close to $5.25$–$5.29$ is known for general equal-volume partitions of $\mathbb{R}^3$ `[V: confirmed open in arXiv:2302.07112, arXiv:2407.07534, arXiv:2603.27221]`.

### 2.3 Kelvin (1887) vs. Weaire–Phelan (1994) & Analytic Proof (1996)
- **Kelvin Structure (1887):** Curved bitruncated cubic honeycomb (BCC lattice, space group $Im\bar{3}m$, $n_X = 2$ cells per cubic cell, 1 cell type: $F = 14$ with 6 planar curved-edge quadrilaterals and 8 zero-mean-curvature saddle hexagons). Flat BCC Voronoi cell has exact $S_{\text{cell}} = 3(1 + 2\sqrt{3})/4^{2/3} \approx 5.31473970$ ($\mathcal{A} \approx 1.09900046$, $Q \approx 0.75336663$) `[V: arXiv:2603.27221 Thm. 3.1 & mpmath/SE audit V1]`. Relaxed curved Kelvin foam has literature $S_{\text{cell}} \approx 5.30628$ ($\mathcal{A} = 1.097251$ in Reddy et al. 2018 Fig. 7) `[V: arXiv:1806.01726 Fig. 7]`, and independently verified continuum estimate $S_{\text{cell}} = 5.30627602 \pm 10^{-8}$ (`[V: V1_baselines_audit.md]`).
- **Weaire–Phelan Structure (1994):** D. Weaire & R. Phelan (*Phil. Mag. Lett.* 69(2):107–110, 1994) discovered a periodic foam dual to the **A15** Frank–Kasper phase ($Pm\bar{3}n$, $n_X = 8$ cells in $2\times 2\times 2$ cubic fundamental domain: 2 irregular pentagonal dodecahedra $Z_{12}$ and 6 tetrakaidecahedra $Z_{14}$ with 2 hexagons + 12 pentagons, $\langle F \rangle = 13.5$). Relaxed literature value: $\mathcal{A} = 1.093541 \implies S_{\text{cell}} \approx 5.288338$ ($\approx 0.338\%$ lower than Kelvin) `[V: arXiv:1806.01726 §B2 & Fig. 8]`, and independently verified continuum estimate $S_{\text{cell}} = 5.28833899 \pm 10^{-8}$ (`[V: V1_baselines_audit.md]`).
- **Kusner & Sullivan Analytic Comparison (1996):** R. Kusner & J. M. Sullivan (*Forma* 11(3):233–242, 1996) gave an exact analytic formula for the **flat-faced** weighted Voronoi (power) partition of A15 parameterized by dodecahedron size $c$ (with $V_{Z12} = c^3/2$, $V_{Z14} = (4 - V_{Z12})/3$):
  $$S_{\text{flat-WP}}(c) = \frac{3}{2} + \frac{3\sqrt{6}}{2} + \frac{1}{8}\left(6\sqrt{5} - 4\sqrt{6} - 3\right)c^2$$
  At equal volume ($c = 2^{1/3}$), this yields exact $S_{\text{flat-WP}}(2^{1/3}) = 5.296950417...$ ($\mathcal{A} \approx 1.09532193$) `[V: reproduced from arXiv:1806.01726 Eq. (A14) & verified in V1]`. Brakke's summary page reports that Kusner & Sullivan proved analytically that this polyhedral Weaire–Phelan foam beats any foam with the Kelvin topology, independent of Surface Evolver numerics `[S: kenbrakke.com/kelvin/kelvin.html; Forma 1996 primary PDF not yet read directly]`.

---

## 3. Comprehensive Catalog of Competing Structures & Failed Attempts

### 3.1 Periodic Frank–Kasper / Tetrahedrally Close-Packed (TCP) Dual Foams
Primary source: **A. Reddy, M. B. Buckley, A. Arora, F. S. Bates, K. D. Dorfman, G. M. Grason (2018)**, *"Stable Frank-Kasper phases of self-assembled, soft matter spheres"*, *PNAS* (`arXiv:1806.01726`, Appendix B Figs. 7–18) `[V]`. Surface Evolver equal-volume minimal areas $\mathcal{A}(X)$ (relaxed until $\Delta \mathcal{A} < 10^{-6}$ across mesh refinements) converted via $S_{\text{cell}} = \mathcal{A} \cdot (36\pi)^{1/3}$:

| Structure | Space Group | $n_X$ (cells/UC) | $\langle Z \rangle = \langle F \rangle$ | Equal-Vol $\mathcal{A}(X)$ `[V]` | Converted $S_{\text{cell}}$ `[E]` | CVP (Unequal-Vol) $\mathcal{A}_{\text{CVP}}$ `[V]` | Status vs. Kelvin / WP |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **A15 (Weaire–Phelan)** | $Pm\bar{3}n$ | 8 | 13.500 | `1.093541` | `5.288338` | `1.094924` | **Best known record** |
| **$\sigma$** | $P4_2/mnm$ | 30 | 13.467 | `1.094759` | `5.294228` | `1.094909` | Beats Kelvin (+0.111% above WP) |
| **H** | $Cmmm$ | 30 | 13.467 | `1.095271` | `5.296704` | `1.094832` | Beats Kelvin (+0.158% above WP) |
| **P** | $Pbnm$ | 56 | 13.429 | `1.096795` | `5.304074` | `1.094704` | Beats Kelvin (+0.298% above WP) |
| **BCC (Kelvin)** | $Im\bar{3}m$ | 2 | 14.000 | `1.097251` | `5.306280` | `1.099000` | Classical reference (+0.339% above WP) |
| **Z** | $P6/mmm$ | 7 (14 orth.) | 13.429 | `1.097376` | `5.306884` | `1.093898` | Worse than Kelvin |
| **$\delta$** | $P2_12_12_1$ | 56 | 13.429 | `1.097710` | `5.308499` | `1.096451` | Worse than Kelvin |
| **M** | $Pnam$ | 52 | 13.385 | `1.099034` | `5.314902` | `1.094161` | Worse than Kelvin |
| **$\mu$** | $R\bar{3}m$ | 39 (78 orth.) | 13.385 | `1.099231` | `5.315855` | `1.094396` | Worse than Kelvin |
| **$p\sigma$** | $Pbam$ | 26 | 13.385 | `1.099258` | `5.315985` | `1.094626` | Worse than Kelvin |
| **C14** | $P6_3/mmc$ | 12 (24 orth.) | 13.333 | `1.100958` | `5.324206` | `1.093925` | Worse than Kelvin |
| **C15** | $Fd\bar{3}m$ | 24 | 13.333 | `1.100958` | `5.324206` | `1.093382` | Worse than Kelvin (note: CVP beats equal-vol A15!) |

*Notable raw observation in Reddy et al. (2018) Figs. 7–18:* Under unequal-volume Centroidal Voronoi Partitions (CVP), `C15` achieves $\mathcal{A}_{\text{CVP}} = 1.093382$ (lower than equal-volume A15's $1.093541$), and under unconstrained variable-volume relaxation, `C15` drops to $\mathcal{A} = 1.085426$; however, enforcing **equal volume** ($V_i = V_0$) causes `C15` to jump to $\mathcal{A} = 1.100958$, because its natural Voronoi volumes are strongly bimodal ($V_{Z12} \approx 0.92, V_{Z16} \approx 1.16$). By contrast, `A15` has the smallest natural Voronoi volume disparity ($V_{Z12} \approx 0.9765, V_{Z14} \approx 1.0078$). Also note Footnote 7 of Reddy et al. (2018) notes minor discrepancies with Phelan (1996) for $\sigma$ and H.

- **Other Periodic TCP/FK Enumerations:**
  - **Dutour Sikirić, Delgado-Friedrichs & Deza (2010)** (*Acta Cryst. A* 66:602–615) enumerated 84 space-fullerene / Frank–Kasper structures (compared against 27 naturally occurring alloy phases) `[S: search summary + cited in arXiv:1610.09286 Ref. 38]`.
  - **Kraynik, Reinelt & van Swol (2003)** (*Phys. Rev. E* 67:031403) computed Surface Evolver areas for random monodisperse foams and additional TCP phases including **Bergman** and **SM** (162 sites/UC, entangled disclination networks); plotted in Cox et al. (2017) Fig. 7 alongside C15, Z, $\sigma$ — none beat Weaire–Phelan `[V: cited & plotted in arXiv:1610.09286 §4 & Fig. 7–8]`.
  - **TCP Foam Catalogue (H. Kim, Nov 2026, unrefereed public dataset, v1.3):** GitHub `HyukdongKim/tcp-foam-catalog`, Zenodo concept DOI `10.5281/zenodo.24053852` `[S: audited via V2]`. Compiles equal-volume Surface Evolver costs across 131 TCP topologies ($\le 21$ cells per fundamental domain plus alloy phases), reporting $\ge 15$ distinct TCP topologies strictly below Kelvin — including **`N56` (`5.294032`, beating $\sigma$)**, `sigma` (`5.294193` SE / `5.294214` extrap.), `K` (`5.295246`), `Phys25` (`H` metric-relaxed, `5.295503`, matching our `fk_H_opt` `5.2955041` to `1e-6`), `F` (`5.295844`), `P` (`5.303968`), and `Z` (`5.306703`). None beat Weaire–Phelan.

### 3.2 Non-Frank–Kasper Counterexamples to Kelvin
- **Gabbrielli (2009):** R. Gabbrielli (*Phil. Mag. Lett.* 89(8):483–491, 2009; DOI `10.1080/09500830903022651`) generated the **`P42a`** periodic foam from Voronoi modification of the 3D Swift–Hohenberg point pattern `P42` (`L = 12.9`; `"P42"` is a point-pattern name, **not** a space group). Full text accessed via mirror `[S+: audited in V2]`:
  - **Unit cell & symmetry:** $N = 14$ equal-volume cells, space group **$C12/c1$** (monoclinic, Table 2), mean faces $\langle F \rangle = 13.71$.
  - **Four distinct cell types (quadrilaterals + pentagons + hexagons; NO $Z_{12}$):** $4\times Z_{13}(1,10,2) + 4\times Z_{14}(1,10,3) + 4\times Z_{14}(2,8,4) + 2\times Z_{14}(0,12,2)$ (explicitly notes `[0-12-0]` is absent from `P42a`).
  - **Surface area cost:** reported to 3 decimals as **`5.303`** (beats Kelvin `5.30628`, does not beat Weaire–Phelan `5.28834`; cannot be ranked to 5+ decimals against our Cycle 1 $N=12$ foam `5.3032764` without reconstructing `P42a` or checking the publisher PDF).

### 3.3 Quasiperiodic / Quasicrystalline Foams (2017)
Primary source: **S. J. Cox, F. Graner, R. Mosseri, J.-F. Sadoc (2017)**, *"Quasicrystalline three-dimensional foams"*, *J. Phys.: Condens. Matter* 29:114001 (`arXiv:1610.09286`) `[V]`:
- Constructed dual foams of three dodecagonal quasicrystalline Frank–Kasper phases (quasiperiodic in $x,y$, periodic in $z$), truncated to circular discs up to $N \approx 1500$–$2000$ internal bubbles in Surface Evolver:
  - **DQ-A** (only $Z_{12}, Z_{14}, Z_{15}$, $\langle Z \rangle \approx 13.464$, no $Z_{16}$): achieved $S_{\text{cell}}$ well below Kelvin and close to (but slightly above) Weaire–Phelan (Fig. 6b: $\sim 5.293$–$5.296$ for finite clusters; periodic W-P cluster sits $\lesssim 0.05\%$ above infinite W-P).
  - **DQ-B1** (dense double-edge circuits with $Z_{16}$): comparable to finite Kelvin clusters ($\sim 5.31$).
  - **DQ-B2** (sparse double-edge circuits): higher than Kelvin ($\sim 5.318$).
- **Key Empirical Observation (Fig. 7):** Across all tested Frank–Kasper phases (A15, $\sigma$, Z, C15, Bergman, SM, DQ-A, DQ-B1, DQ-B2), normalized area correlated linearly with $F_{\text{rms}} = \sqrt{\langle (F - 13.39)^2 \rangle}$ along $S_{\text{cell}} \approx 5.274 + 0.02\,F_{\text{rms}}$ (note: Kelvin does not lie on this line because it has low $F_{\text{rms}}$ but high $e_{\text{rms}}$ due to 6 squares + 8 hexagons and zero pentagons).
- **Explicit Open Extensions Noted by Authors (§5):** (a) Fully 3D icosahedral quasicrystalline dual foams (quasiperiodic in all 3 directions); (b) 1D-quasiperiodic / 2D-periodic "A15 interrupted by planar defects" falling very close to A15 in Fig. 8 barycentric coordinates.

### 3.4 Recent Mathematical Developments (2022–2026)
- **Milman & Neeman (2022–2023):** *Acta Math.* (`arXiv:2205.09102`, `arXiv:2307.08164`) resolved multi-bubble conjectures up to $q \le n+1$ clusters on $\mathbb{R}^n$ and $\mathbb{S}^n$ (triple/quadruple in $\mathbb{R}^3/\mathbb{R}^4$, quintuple in $\mathbb{S}^n/\mathbb{R}^n$ for $n\ge 5$) via spectral analysis of Jacobi operators on soap-bubble networks `[S: arXiv summary]`.
- **Cesaroni & Novaga (2023–2024):**
  - `arXiv:2302.07112` (*"Minimal periodic foams with equal cells"*, 2023/2024) `[V]`: Proved existence and $C^\infty$ regularity (outside singular set $\Sigma$) of a minimal lattice-periodic fundamental domain $D$ minimizing isotropic or anisotropic perimeter in $\mathbb{R}^n$ (Thm. 3.3, Cor. 3.4), indecomposability of $D$ in $n \in \{2,3\}$ (Cor. 3.6), and high-dimensional asymptotic bounds $n\omega_n^{1/n} \le c(n) \le \frac{2}{(2\zeta(n))^{1/n}} n\omega_n^{1/n}$. Explicitly confirms the Kelvin problem and even the **single-cell lattice-periodic Kelvin problem** remain open in $\mathbb{R}^3$.
  - `arXiv:2407.07534` (*"Minimal periodic foams with fixed inradius"*, 2024) `[V]`: Proved existence/regularity of fixed-inradius periodic foams, proved neither the rhombic dodecahedron (Prop. 5.1) nor the Kelvin cell (Prop. 5.3) solves the fixed-inradius problem in $\mathbb{R}^3$.
- **Domokos, Goriely, Horváth & Regős (2024–2025):** `arXiv:2412.04491` (*"Soft cells, Kelvin's foam and the minimal surfaces of Schwarz"*, *Proc. R. Soc. A* 482:20250322) `[V]`: Introduced Extended Edge Bending (EEB) for corner-free "soft tilings"; connected Schwarz P, Schwarz D, and gyroid TPMS to the combinatorial $(e_2)$ BCC tiling and embedded the Kelvin cell in a one-parameter family bridging standard and non-standard soft tilings. (Does not construct a lower-area equal-volume foam than Weaire–Phelan.)
- **Cesaroni & Novaga (March 2026):** `arXiv:2603.27221` (*"Local minimality of the truncated octahedron for the isoperimetric problem on parallelohedra"*) `[V]`: Derived an explicit closed-form formula (Eq. 8) for the isoperimetric quotient $F(\rho)$ of any 3D lattice Voronoi cell in terms of the 6 Selling parameters $\rho_{ij}$, proved **BCC is a strict local minimizer** among 3D parallelohedra (Thm. 3.1), **FCC is a saddle point** (Thm. 3.3), **SC is non-stationary** (Thm. 3.4), and **BCC is the global minimizer** on the 2-parameter opposite orbit $\{(p,q,q,q,q,p)\}$ interpolating BCC and FCC (Thm. 4.2).

### 3.5 Summary of Open Status (as of Dec 2026)
- **No structure** (periodic, quasiperiodic, or aperiodic) with equal-volume cells has ever been verified to beat the Weaire–Phelan (A15) area $S_{\text{cell}} = 5.28833899 \pm 10^{-8}$ `[V: confirmed across 2017–2026 primary papers, Nov-2026 TCP catalogue, and Project Kelvin Cycle 1]`.
- **Known Kelvin counterexamples ($S_{\text{cell}} < 5.306276$):**
  - *Frank–Kasper / TCP periodic duals:* Reddy et al. (2018) verified **A15**, **$\sigma$**, **H**, and **P** `[V]`; Kim (Nov 2026) unrefereed TCP catalogue reports $\ge 15$ TCP topologies below Kelvin including **N56** (`5.294032 < \sigma`), **K**, and **F** `[S]`; Project Kelvin Cycle 1 (`V2`) provided the first verified equal-volume computations of Sadoc–Mosseri's periodic **$s^2t$ (`5.2930128`)**, **$s^3t$ (`5.2918131`)**, and **$s^4t$ (`5.2911035`)** intergrowths `[V]`.
  - *Quasicrystalline FK duals:* Cox et al. (2017) **DQ-A** `[V]`.
  - *Non-FK quadrilateral-bearing periodic foams:* **Gabbrielli (2009) `P42a`** ($N=14$, $C12/c1$, `5.303`, zero $Z_{12}$) `[S+]` and **Project Kelvin Cycle 1 `s3_uncon_N12_f13_0_curvedopt`** ($N=12$, $P\bar{1}$-approximate, `5.3032764 ± 5e-7`, `1×Z12 + 2×Z13(1,10,2) + 4×Z14(0,12,2) + 5×Z14(2,8,4)`, verified in `V2`) `[V]`.
- **Global optimality** of Weaire–Phelan (and even global optimality of Kelvin among single-cell lattice tilings) remains **completely open** `[V: arXiv:2302.07112, arXiv:2407.07534, arXiv:2603.27221]`.
