# Debate D1 — Stage 1 Unanchored Abduction Analysis (Carbon High)

**Date (UTC):** 2026-12-02 | **Role:** Unanchored Abduction Partner (`gemini-4-carbon-high`)  
**Basis:** Strictly `AGENTS.md` and `docs/debates/D1_stage1_raw_facts.md` (`[V]`/`[P]` facts; zero pre-seeded tracks).

## Diagnostic Tensions in Raw Observations

1. **Flat-Seed Dominance:** Kelvin (`5.314740` $\to$ `5.306276`, $\Delta = -0.008464$) and Weaire–Phelan (`5.296950` $\to$ `5.288339`, $\Delta = -0.008611$) gain nearly identical area reductions upon Plateau relaxation `[V]`; `99.2%` of WP's `-0.017937` gain already exists in flat equal-volume Laguerre geometry.
2. **CVP-to-Equal-Volume Inversion:** Across Frank–Kasper (FK) foams (Reddy et al. 2018), unequal-volume CVP area drops as $\langle Z\rangle \to F^* \approx 13.397$ (`C15` hits $\mathcal{A}_{\text{CVP}}=1.093382$, below `A15`'s equal-volume `1.093541`), yet equal-volume enforcement reverses rankings (`C15` jumps to `1.100958` from $0.92$ vs. $1.16$ natural volume spread, whereas `A15` has $\sim 3\%$ spread: $0.9765$ vs. $1.0078$).
3. **The $F=13$ Fullerene Gap:** By Euler's formula $\sum(6-k)f_k=12$ `[P]`, pure $\{5,6\}$-gon cells fix $f_5=12$ and forbid $f_6=1$ (no 22-vertex fullerene). Every FK/space-fullerene foam skips $F=13$, locking `A15` at $F_{\text{rms}}\approx 0.873$ and pressure mismatch $p_{12}-p_{14}=+0.166202$, despite Cox et al.'s fit $S_{\text{cell}}\approx 5.274+0.02\,F_{\text{rms}}$.

## Competing Mechanistic Hypotheses

### H1 — Null / Discrete-Minimax Optimality of Weaire–Phelan (`[C]`)
- **(a) Mechanism grounded in raw data:** Since $f_6\neq 1$ forbids $F=13$ fullerenes, $\{Z_{12},Z_{14}\}$ is the tightest $\{5,6\}$-support bracketing $F^*\approx 13.397$. Lowering $\langle F\rangle < 13.500$ in FK phases requires $Z_{15}/Z_{16}$ cells (`sigma`, `Z`, `C15`, `DQ-A`), whose Voronoi volume variance imposes equal-volume pressurization work exceeding CVP gains; unlocking $F=13$ via 4-gons ($f_4\ge 1$) incurs vertex-angle strain away from $e_F^*\approx 5.1043$. WP sits at the Pareto minimum of both discrete penalties, while zero rigorous lower bounds exist `[V]`.
- **(b) Discriminating falsification test:** Falsified if any audited `M 1` equal-volume periodic foam achieves $S_{\text{cell}} < 5.28833898$; corroborated if a rigorous cell-level isoperimetric + pressure-work bound proves unavoidable penalties for $f_4\ge 1$ and $Z_{\ge 15}$ defects above $(36\pi)^{1/3}$.
- **(c) First concrete Cycle 1 step:** Decompose `twointor.fe` and `phelanc.fe` area into flat Laguerre, polygon-angle strain, and $\Delta p$ curvature work, and formulate a Lean-4-targetable lower bound above `4.835976`.

### H2 — Representation, Metric-Locking & Quadrature Artifact Hypothesis (`[C]`)
- **(a) Mechanism grounded in raw data:** Literature surveys rely on fixed-symmetry cells and Surface Evolver defaults, where `V1` showed `M 2` 6th-order quadrature under-reports area by up to `1.3%` (~4$\times$ the `0.338%` WP–Kelvin gap) and Reddy et al. Footnote 7 exhibits an unresolved `sigma`/`H` inconsistency. Locking lattice metrics or Wyckoff symmetries during CVP seeding penalizes sheared equal-volume equilibria and masks T1-adjacent basins.
- **(b) Discriminating falsification test:** Re-optimize `A15`, `sigma`, `H`, `Z`, and `C15` at $V_i=1$ over all 6 lattice-metric parameters ($G\in SL_3(\mathbb{R})$) and free coordinates under audited `M 1` + $p=6$ quadrature; falsified if metric relaxation shifts $S_{\text{cell}}$ by $<10^{-5}$ without rank changes or T1 flips.
- **(c) First concrete Cycle 1 step:** Build an automated `M 1` + $p=6$ quadrature + full lattice-tensor relaxation pipeline and re-audit `sigma`, `H`, and `Z` to resolve Footnote 7.

### H3 — Unscreened Space-Fullerene Volume-Homogeneity Hypothesis (`[C]`)
- **(a) Mechanism grounded in raw data:** Equal-volume FK performance tracks pre-equalization Voronoi volume variance $\text{Var}(V_{\text{Vor}})$ rather than $\langle Z\rangle$ (`sigma` `1.094759` beats `Z` `1.097376` and `C15` `1.100958`). Only ~12 alloy phases out of Dutour Sikirić et al.'s 84 FK space-fullerenes were tested at equal volume, leaving ~70 geometric space-fullerenes unscreened for low $\text{Var}(V_{\text{Vor}})$.
- **(b) Discriminating falsification test:** Optimize exact equal-volume flat Laguerre area $S_{\text{Lag}}(V_i=1)$ over sites, weights, and lattice vectors across all 84 space-fullerenes; since relaxation saves $\approx 0.0085$–$0.0095$, if all non-`A15` structures yield $S_{\text{Lag}} > 5.2985$, H3 is falsified.
- **(c) First concrete Cycle 1 step:** Implement a differentiable 3D periodic Laguerre solver validated against `5.31473970` (BCC) and `5.296950417` (`A15`), then sweep the 84-structure catalog.

### H4 — $F=13$ Sparse-Quadrilateral Topological Bridge Hypothesis (`[C]`)
- **(a) Mechanism grounded in raw data:** One 4-gon unlocks the $F=13$ cell ($f_4=1, f_5=10, f_6=2$). Periodic $\{Z_{13},Z_{14}\}$ mixtures near $\langle F\rangle\approx 13.40$ cut $F_{\text{rms}}$ from `0.873` (`A15`) to `0.489` and suppress $\Delta p$, targeting Cox et al.'s `5.274` intercept. Neither Gabbrielli's PDE foams (excess 4-gons) nor Kraynik's random foams (high $F_{\text{rms}}$) sampled ordered, dilute-$f_4$ crystals.
- **(b) Discriminating falsification test:** Execute targeted T1 flips on `A15`/`sigma` supercells converting $\{Z_{12},Z_{14}\}$ motifs into $Z_{13}$ cells; falsified if every single/paired T1 move yields $\Delta S_{\text{cell}} > 0$ after equal-volume + lattice relaxation.
- **(c) First concrete Cycle 1 step:** Enumerate symmetry-distinct T1 transitions generating $Z_{13}$ cells in $2\times 2\times 2$ `A15` ($N=64$) and `sigma` ($N=30$), relaxing each in Surface Evolver (`M 1` audited).

### H5 — Dilute-$Z_{15}$ Modulated Intergrowth Screening Hypothesis (`[C]`)
- **(a) Mechanism grounded in raw data:** `A15` fixes $\langle F\rangle = 13.500 > 13.397$, while `sigma`/`H` (`13.467`) over-concentrate $Z_{15}$ defects and Cox et al.'s `DQ-A` (`13.464`) used finite non-periodic discs (~2000 bubbles). Periodic `A15`–`sigma`/`H` intergrowths ($13.47 < \langle F\rangle < 13.50$) could elastically screen dilute $Z_{15}$ volume strain across `A15` slabs without boundary penalties.
- **(b) Discriminating falsification test:** Measure relaxed equal-volume $S_{\text{cell}}(x_{15})$ across periodic `A15`–`sigma` superlattices as $Z_{15}$ fraction $x_{15}\to 0^+$; falsified if $\partial S_{\text{cell}}/\partial x_{15}|_{0^+} > 0$.
- **(c) First concrete Cycle 1 step:** Construct commensurate `A15`–`sigma` intergrowth unit cells ($N=22, 38$) and compute $\partial S_{\text{cell}}/\partial x_{15}$ under full lattice + volume relaxation.

### H6 — Non-Laguerre / Curvature-Balanced Multi-Field Topology Hypothesis (`[C]`)
- **(a) Mechanism grounded in raw data:** Convex Laguerre seeds exclude non-star-shaped cells and leave WP paying $+0.166202$ pressure-bulge curvature cost—whereas Kelvin has $p=0$ zero-MC saddles (linked by Domokos et al. 2025 to Schwarz P/D soft tilings) and Gabbrielli (2009) beat Kelvin via a 3D PDE field. Spectral/TPMS-like multi-field partitions could pair $\Delta p\approx 0$ saddle interfaces with pentagonal dominance.
- **(b) Discriminating falsification test:** Relax Voronoi-free spectral/phase-field periodic partitions ($N\in\{4,6,8,12,16\}$) in Surface Evolver; falsified if all low-area basins reduce to Laguerre topologies or satisfy $S_{\text{cell}}\ge 5.28834$.
- **(c) First concrete Cycle 1 step:** Test inverse-Laguerre realizability on T1-perturbed foams and run low-mode Fourier multi-cell partitioning ($N=4, 8, 12$) converted to `M 1` Surface Evolver meshes.
