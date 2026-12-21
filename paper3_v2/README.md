# Project Kelvin — Paper 3 (`v2.0.0`)

**Title:** *Existence and Quantitative Local Minimality of the Weaire–Phelan Foam on a Fixed Cubic Torus*  
**Author:** Mingyu Jeong (`ORCID: 0009-0004-7781-2004`, Independent Researcher, South Korea)  
**Version:** `2.0.0` (supersedes `v1.0.0` — Zenodo `10.5281/zenodo.25240201`, GitHub `v3.0.0-paper3`, Hexagon `hexagon:2612.02396v1`)  
**Archival Version DOI:** `10.5281/zenodo.25474964` *(to be minted as Zenodo New Version of `10.5281/zenodo.25240201`; continues Paper 1 `10.5281/zenodo.24756007` and Paper 2 `10.5281/zenodo.24779921`)*

## Version Notice (Superseding `v1.0.0`)

Version `2.0.0` **replaces and supersedes** Version `1.0.0` (`10.5281/zenodo.25240201` / `v3.0.0-paper3` / `hexagon:2612.02396v1`). Preprint screening of `v1.0.0` identified defects in the original existence proof and supporting arguments—specifically an $e_{24}$ mirror-incidence error, an omitted boundary-bound term in the harmonic corner lemma, and reliance on a minimal-surface application of Kinderlehrer–Nirenberg–Spruck without explicit pressure terms.

Rather than patching `v1.0.0`, `v2.0.0` rebuilds the entire existence (Goal A), unrestricted second-variation coercivity and uniqueness (Goal B), and geometric verification and $L^1$ local minimality (Goal C) pipeline from scratch over 224-bit Arb ball arithmetic and exact FLINT integer/rational algebra, eliminating the C99 floating-point stability kernel. The original `v1.0.0` artifacts remain preserved in `paper3/` and on Zenodo/GitHub/Hexagon for scientific transparency.

## Main Result and Scope

On the fixed cubic three-torus $\mathbb{T}^3 = (\mathbb{R}/2\mathbb{Z})^3$, we prove:
1. **Existence, embeddedness, and Kelvin comparison (Goal A):** There exists a globally embedded ($\deg = 1$ on $B(10^{-6})$) $Pm\bar{3}n$-equivariant equal-volume eight-chamber curved Weaire–Phelan CMC Plateau equilibrium $\mathcal{E}^*$ within radius $r_{\mathrm{exist}} \le 4.502612 \times 10^{-8}$ of an exact-incidence welded reference center (right-inverse Newton–Kantorovich $h_{\mathrm{NK}} \le 0.682123 < 1$, 797 trial columns, 69 SHA-256 pins), with specific interfacial area $S_{\mathrm{cell}}(\mathcal{E}^*) \in [5.2883376287, 5.2883403575]$ strictly below the curved Kelvin benchmark (`S19a` Gate 19A-1): $S_{\mathrm{Kelvin}} - S_{\mathrm{cell}}(\mathcal{E}^*) \ge 0.01793566 > 0$.
2. **Symmetry-free coercivity and full-ball uniqueness (Goal B):** The uncut second-variation form $Q_*$ is strictly coercive modulo the 3D translation space $T_{1u}$ on the full volume-preserving coupled-$H^1$ space ($\lambda_4 \ge 1.8537324666415381$, $c_0 > 0.00394567$), certified via an exact $W^{1,1}$ perturbation bridge, pairwise disjoint dual Hardy tip caps ($b=0.085$, min separation $\ge 0.3175 > 2b=0.17$), Crouzeix–Raviart comparison on $96{,}000$ triangles ($145{,}120$ coupled DOFs), $128$ signed regular-arc Robin enclosures, and exact integer verification of $32{,}776{,}692$ lower-triangle $LDL^T$ products across all eight $D_{4h}$ symmetry sectors. Coercivity of the invariant `++++` sector forces $\ker D\mathcal{F}(u^*) = \{0\}$, non-circularly upgrading right-inverse existence to two-sided invertibility and local uniqueness in $\overline{B}(10^{-7})$ within the fixed equivariant gauged material coordinates.
3. **Unrestricted quantitative $L^1(\mathbb{T}^3)$ local minimality (Goal C):** Combining pressure-inclusive triple-curve analyticity, repaired harmonic corner asymptotics, $415$ strict 224-bit Arb geometric gates ($22/22$ adversarial mutations rejected), a stratified $C^{1,\alpha}$ Banach gauge slice, a global $C^{0,\beta}\cap W^{1,5}(\mathbb{T}^3)$ paired calibration across all 28 chamber pairs, dual Almgren volume-correction trees, KKM simplex centering, and two variational selections via uniform Leonardi–Maggi Theorem A yields $P(\mathcal{E}) - P_* \ge c_* D(\mathcal{E})^2$ for every sufficiently close equal-volume finite-perimeter partition $\mathcal{E}$ of $\mathbb{T}^3$ (allowing arbitrary symmetry breaking and topology changes), with equality iff $\mathcal{E}$ is a torus translate of $\mathcal{E}^*$.

**Open problems / scope limits:** The period lattice $\mathbb{T}^3 = (\mathbb{R}/2\mathbb{Z})^3$ and chamber count ($8$ equal-volume cells) are fixed throughout. Explicit numerical lower bounds on $c_L(\alpha_*)$ and the neighborhood radius $\varepsilon$, nonvanishing of the conical $\nu_2$ mode at $24k$ or $6d$, variable-period stability, supercell stability, and global optimality in Kelvin's problem remain open.

## Mathematical Freeze & Cross-Platform Verification

- **Frozen mathematical baseline:** commit `13c6db9` (local tag `freeze/paper3-v2-math-13c6db9`, built on upstream `fca105b`).
- **Unified Goals A+B+C certificate (`research_v2/all_goals_abc_cert.json`) SHA-256:**
  `675c88a2c7bc737d467692164df6d53528feb202f0aec4488e518cee326dbceb`
- **Cross-platform verification:** Replayed with exit status `0` on macOS ARM64, macOS x86-64, and a clean Docker `linux/amd64` container (`python:3.12-slim`, Debian 13, GLIBC 2.41, Python 3.12.16, `python-flint 0.9.0`, `numpy 2.5.5`, `mpmath 1.3.0`, `sympy 1.14.0`, read-only archive mount, empty `HOME`). Verbatim log and runner script are preserved in `research_v2/verification_logs/`.
- **Coverage limits:** The optional extended Goal A `--deep` replay (`verify_goal_a_master.py --deep`) still calls a macOS dynamic library helper in Zone 1 and was not re-run on Linux. The analytic reductions and proofs require independent human mathematical peer review.

## Reproducing the Verification

Install Python $\ge 3.10$ with `python-flint==0.9.0`, `numpy`, `mpmath`, and `sympy`, unpack the verification archive into an empty directory (retaining the 9 large `.json`/`.npz` binary witnesses in their relative paths), and run with assertions enabled (`python3 -B`, never `-O`):

```bash
python3 -B research_v2/cert/verify_goal_a_master.py --workers 8 --verify
python3 -B research_v2/cert/verify_s19a_kelvin_area.py
python3 -B research_v2/goal_b/b1_bridge_check.py
python3 -B research_v2/goal_b/verify_goal_b_coercivity.py --verify --workers 8
python3 -B research_v2/goal_b/verify_goal_b_coercivity.py --negative-tests
python3 -B research_v2/goal_c/verify_goal_c_gates.py --verify
python3 -B research_v2/goal_c/verify_goal_c_gates.py --negative-tests
python3 -B research_v2/verify_all_goals_abc.py --verify
python3 -B paper3_v2/scripts/generate_v2_ssot_macros.py
```

To rebuild the four vector PDF figures and compile the manuscript:
```bash
python3 -B paper3_v2/scripts/generate_v2_figures.py
SOURCE_DATE_EPOCH=1797600000 tectonic -X compile paper3_v2/main.tex
```

## AI Assistance, Provenance, and Peer-Review Status

Mingyu Jeong selected the research problem and objectives, designed the research framework and verification protocols, made the principal strategic decisions, supervised the AI agents, inspected machine-verified outputs and cross-platform reproduction logs, and made the release decision. Large language model agents developed mathematical proofs, performed derivations, implemented verification and figure code, drafted the manuscript, and conducted separate-session adversarial checks. The author takes responsibility for this release and does not claim to have personally re-derived every proof or audited every line of code. Internal and external AI reviews do not constitute human expert peer review. **This work is a preprint and has not been peer reviewed.**

## Licenses

- **CC BY 4.0** (`paper3_v2/LICENSE-PAPER`): manuscript, figures, and Markdown proof/documentation files.
- **Apache-2.0** (`paper3_v2/LICENSE-CODE`, `paper3_v2/NOTICE`): verification software, scripts, and JSON/NPZ certificates.
