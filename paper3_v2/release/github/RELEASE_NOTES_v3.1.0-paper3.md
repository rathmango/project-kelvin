# Project Kelvin — Paper 3 (`v2.0.0`)

**Existence and Quantitative Local Minimality of the Weaire–Phelan Foam on a Fixed Cubic Torus**

Mingyu Jeong (ORCID: [0009-0004-7781-2004](https://orcid.org/0009-0004-7781-2004)) · Preprint (not peer reviewed)  
GitHub Tag: `v3.1.0-paper3` · Zenodo Version DOI: `10.5281/zenodo.25474964` (New Version superseding v1.0.0 `10.5281/zenodo.25240201`)

> **Version Replacement Notice (`v2.0.0` supersedes `v1.0.0`):**  
> This release (`v2.0.0`, tag `v3.1.0-paper3`) **replaces and supersedes** Paper 3 `v1.0.0` ([`v3.0.0-paper3`](https://github.com/rathmango/project-kelvin/releases/tag/v3.0.0-paper3), Zenodo [`10.5281/zenodo.25240201`](https://doi.org/10.5281/zenodo.25240201), Hexagon `hexagon:2612.02396v1`). During preprint screening of `v1.0.0`, defects were identified in the v1 existence and regularity arguments (specifically an $e_{24}$ mirror-incidence error, an omitted boundary estimate in the harmonic corner lemma, and reliance on a minimal-surface application of Kinderlehrer–Nirenberg–Spruck without explicit pressure terms). Rather than issuing a narrow patch, `v2.0.0` rebuilds the entire existence, coercivity, uniqueness, and geometric verification proofs from scratch over 224-bit Arb ball arithmetic and exact FLINT integer/rational algebra, removing the C99 floating-point stability kernel. All `v1.0.0` archives remain publicly preserved in `paper3/` and on Zenodo/GitHub/Hexagon for scientific transparency.

## Overview and Main Results

On the fixed cubic three-torus $\mathbb{T}^3 = (\mathbb{R}/2\mathbb{Z})^3$, this work gives a computer-assisted proof of the existence and quantitative local minimality of the curved Weaire–Phelan Plateau foam:

- **Goal A — Right-Inverse Existence, Global Embeddedness & Kelvin Area Beat:** Using an exact-incidence welded reference center (`e12`, `e24`, `e48`, `e8`) and a right-inverse Newton–Kantorovich contraction ($h_{\mathrm{NK}} \le 0.682123 < 1$, 797 trial columns, 69 SHA-256 pins, 224-bit Arb + exact FLINT), we construct a $Pm\bar{3}n$-equivariant equal-volume eight-chamber CMC Plateau equilibrium $\mathcal{E}^*$ within radius $r_{\mathrm{exist}} \le 4.502612 \times 10^{-8}$. Coning from the eight chamber sites yields a degree-$1$ global homeomorphism on $B(10^{-6})$, and specific interfacial area satisfies $S_{\mathrm{cell}}(\mathcal{E}^*) \in [5.2883376287, 5.2883403575]$, strictly beating the curved Kelvin benchmark (`S19a` Gate 19A-1): $S_{\mathrm{Kelvin}} - S_{\mathrm{cell}}(\mathcal{E}^*) \ge 0.01793566 > 0$.
- **Goal B — Symmetry-Free Coercivity & Non-Circular Full-Ball Uniqueness:** Without imposing symmetry on variations, we prove coupled-$H^1$ coercivity of the uncut second variation modulo the 3D translation space $T_{1u}$ ($\lambda_4 \ge 1.8537324666415381$, $c_0 > 0.00394567$) via an exact $W^{1,1}$ perturbation bridge, pairwise disjoint dual Hardy tip caps ($b=0.085$, min tip separation $\ge 0.3175 > 2b=0.17$), Crouzeix–Raviart comparison on $96{,}000$ triangles ($145{,}120$ coupled DOFs), $128$ individually signed regular-arc Robin enclosures, and exact 128-bit integer verification of $32{,}776{,}692$ lower-triangle $LDL^T$ products across all eight $D_{4h}$ symmetry sectors (minimum Gershgorin row margin $\ge 2.3835 \times 10^{-7}$). Coercivity of the invariant `++++` sector forces $\ker D\mathcal{F}(u^*) = \{0\}$, non-circularly upgrading right-inverse existence to two-sided invertibility and local uniqueness in $\overline{B}(10^{-7})$ within the fixed equivariant gauged material coordinates.
- **Goal C — Unrestricted Quantitative $L^1(\mathbb{T}^3)$ Local Minimality:** Pressure-inclusive fixed-boundary analyticity along triple curves, repaired harmonic corner asymptotics, $415$ strict 224-bit Arb geometric gates ($22/22$ adversarial mutations rejected), a stratified $C^{1,\alpha}$ Banach gauge slice, a global $C^{0,\beta}\cap W^{1,5}(\mathbb{T}^3)$ paired calibration across all 28 chamber pairs, dual Almgren volume-correction trees (T1/T2), KKM simplex centering, and two variational selections using uniform Leonardi–Maggi Theorem A yield $P(\mathcal{E}) - P_* \ge c_* D(\mathcal{E})^2$ for every sufficiently close equal-volume finite-perimeter partition $\mathcal{E}$ of $\mathbb{T}^3$, allowing arbitrary symmetry breaking and topology changes, with equality iff $\mathcal{E}$ is a torus translate of $\mathcal{E}^*$.

**Scope and open problems:** The period lattice $\mathbb{T}^3 = (\mathbb{R}/2\mathbb{Z})^3$ and eight equal-volume chambers are fixed throughout. Explicit numerical lower bounds on $c_L(\alpha_*)$ and the neighborhood radius $\varepsilon$, nonvanishing of the conical $\nu_2$ mode at $24k$ or $6d$, variable-period stability, supercell stability, and global optimality in Kelvin's problem remain open.

## Mathematical Freeze, Cross-Platform Verification & Coverage Limits

- **Frozen mathematical baseline:** Commit `13c6db9` (local freeze tag `freeze/paper3-v2-math-13c6db9`, built on upstream `fca105b`). Subsequent manuscript updates add four certificate-driven vector figures (`paper3_v2/figures/fig{1..4}_*.pdf`) and release metadata without altering a single byte of any mathematical proof text, SSOT macro, verifier, or certificate.
- **Unified certificate digest (`research_v2/all_goals_abc_cert.json`):** `675c88a2c7bc737d467692164df6d53528feb202f0aec4488e518cee326dbceb`.
- **Verified environments:**
  - macOS ARM64 (Apple Silicon, native `python-flint 0.9.0`)
  - macOS x86-64 (Rosetta 2 emulation)
  - Clean Docker `linux/amd64` container (`python:3.12-slim` digest `sha256:d348349087e79cfc52b4a3eda389c62ff9cee8f71f01cafb9e0f4e3e7eb70c14`, Debian 13, GLIBC 2.41, Python 3.12.16, `python-flint 0.9.0`, `numpy 2.5.5`, `mpmath 1.3.0`, `sympy 1.14.0`, read-only archive mount, empty `HOME`): full replay of manifests, Goal A master, `S19a` Kelvin area, Goal B bridge + `-O` guard + 6/6 negative tests + full 224-bit Arb containment & exact integer $LDL^T$ replay (`8m 44s` wall), Goal C 415 strict gates + 22/22 negative tests, unified join, and 70 SSOT macros (`exit 0`). The verbatim log and runner script are archived in `research_v2/verification_logs/`.
- **Coverage limits:** The optional extended Goal A `--deep` replay (`verify_goal_a_master.py --deep`) still invokes a macOS dynamic library helper in Zone 1 and was not re-run on Linux. External independent AI review checked archive hashes, Goal A master, `S19a` Kelvin area, Goal B integer $LDL^T$ residual replay (`32,776,692` products), Goal C 415 gates + negative tests, and manuscript numerical consistency, but did not complete full Goal B 224-bit geometry replay inside its own sandbox due to execution-environment constraints; full Linux Goal B replay was completed directly in the local Docker `linux/amd64` container above.
- **Trusted computing base:** Python $\ge 3.10$, `python-flint 0.9.0` (FLINT/Arb), `numpy`, `mpmath`, `sympy`, operating system, and hardware. No C99 floating-point rounding-mode changes are required. The analytic reductions require human mathematical peer review.

## Reproducing the Verification

Unpack the verification archive into an empty directory (retaining the 9 large `.json`/`.npz` witness files in their relative locations) and run with assertions enabled (`python3 -B`, never `-O`):

```bash
python3 -m venv .venv && . .venv/bin/activate
python3 -m pip install python-flint==0.9.0 numpy mpmath sympy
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

## AI Assistance and Author Responsibility

Mingyu Jeong selected the research problem and objectives, designed the research framework and verification protocols, made the major strategic decisions, supervised the AI agents, inspected machine-verified outputs and cross-platform reproduction logs, and made the release decision. Large language model agents developed mathematical proofs, carried out derivations, implemented the verification and figure software, drafted the manuscript, and conducted separate-session adversarial checks. The author accepts responsibility for the manuscript and its claims and does not claim to have independently re-derived every proof or audited every line of code. Internal and external AI reviews do not constitute human expert peer review. **This release is a preprint and has not been peer reviewed.**

## Release Assets (verified deterministic builds; see `SHA256SUMS_v2.0.0.md`)

| Asset | License | Size | SHA-256 |
|---|---|---|---|
| `Paper3_WeairePhelan_LocalMinimality_v2.0.0.pdf` | `CC-BY-4.0` | 1.12 MiB | `6a20c43b54a9c2a670a58d4424711af5261fdeaad10d67cae1282c3723e64f95` |
| `Paper3_LaTeX_Source_v2.0.0.tar.gz` | `CC-BY-4.0` | 671.08 KiB | `18881e5538bd2d14618e112564e068072f80a197f7b7c34c1be1c0cd75efa937` |
| `Paper3_Verification_Certificates_v2.0.0.tar.gz` | `Apache-2.0 / CC-BY-4.0` | 203.60 MiB | `b62d42240c9ed0d57ec3b6b58b3e47d7c52866b8d1e2e4f7ab0ec7bbd1d8920d` |
| `Paper3_Hexagon_pdfLaTeX_Source_v2.0.0.zip` | `CC-BY-4.0` | 677.02 KiB | `aadd22d7f1c7f38dec81e80a9c4279b523ff123430af70606581428cdf590ea6` |
| `SHA256SUMS_v2.0.0.md` | `CC-BY-4.0` | 1.80 KiB | `9c9cd3ad69662aa36c363df08e5495f53e0017feb0e3609edbd98ca11b8527e7` |

## Licenses and Related Records

- **CC BY 4.0:** manuscript, figures, documentation, and companion Markdown proof documents (`paper3_v2/LICENSE-PAPER`).
- **Apache-2.0:** verification software, scripts, and JSON/NPZ certificates (`paper3_v2/LICENSE-CODE`, `paper3_v2/NOTICE`).
- **Supersedes:** Paper 3 `v1.0.0` ([`10.5281/zenodo.25240201`](https://doi.org/10.5281/zenodo.25240201), GitHub `v3.0.0-paper3`, Hexagon `hexagon:2612.02396v1`).
- **Continues:** Paper 1 ([`10.5281/zenodo.24756007`](https://doi.org/10.5281/zenodo.24756007)) and Paper 2 ([`10.5281/zenodo.24779921`](https://doi.org/10.5281/zenodo.24779921)).
