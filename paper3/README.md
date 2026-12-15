# Project Kelvin — Paper 3 (`v1.0.0`)

**Title:** *A Computer-Assisted Proof of Existence and Quantitative Local Minimality of the Weaire–Phelan Foam with Fixed Period*  
**Author:** Mingyu Jeong (`ORCID: 0009-0004-7781-2004`, Independent Researcher, South Korea)  
**Archival DOI:** `10.5281/zenodo.25240201` (continues Paper 1 `10.5281/zenodo.24756007` and Paper 2 `10.5281/zenodo.24779921`)

## Result and scope

On the fixed cubic three-torus, the paper proves existence and global embeddedness of an equal-volume eight-chamber Weaire–Phelan Plateau equilibrium with less specific area than the curved Kelvin foam. Its perimeter deficit controls the square of the L¹ distance modulo translations for all sufficiently close equal-volume finite-perimeter eight-clusters, including topology changes. Equality holds precisely for translates. Variable periods, supercells and global optimality remain open.

Curvature grows as r^(ν₂−2) on four sheets at each of 30 tetrahedral vertices. In ray-pair order (01, 02, 03, 12, 13, 23), the active sectors are 1–4. At 24k these are two F1 and two F2 sheets. Sector 5 is F1 with zero leading coefficient and sector 0 is F3. At 6d all four active sheets are F2 and both others are F3. At 16i all six coefficients vanish by symmetry. The active sheets fail closed-face C² and C²,¹ regularity at these corners. F3 is planar throughout.

The argument combines interval-certified equilibrium and coercivity estimates, a stratified deformation gauge, a paired calibration and variational selection. In the cluster metric, D and |D − dₖ| are 1-Lipschitz. Multiplication by M gives an M-Lipschitz penalty. No Lipschitz bound is asserted for perimeter plus penalty.

## Author responsibility and verification limits

Mingyu Jeong selected the problem and goals, designed the research framework and the exploration and verification protocols, made the principal decisions, supervised the agents, checked the certificate gates and reproduction results, and made the final publication decision. Large language model agents developed the mathematical arguments, searched for proofs, implemented the verification code, drafted the manuscript and conducted internal audits in isolated sessions. The author takes responsibility for the work and does not claim to have re-derived the complete proof or reviewed all code line by line. Internal AI audits do not constitute human expert peer review. This work has not been peer reviewed.

Round 7 remains FAIL (0/2/2). The subsequent TARGETED_PASS covers clean forward recalculation + extracted S23 replay + independent review of changes and affected consumers. No full cold archive replay or exhaustive independent proof or code review of this revision is claimed.

Round 7 sampled the C99 Taylor-model kernels, the inverse harmonic estimates (bound_nu3_harmonic_iv) and the Stage 2 C43 block. The graded seminorms, tame Neumann lift and C43 Gårding transfer were checked for consistency with certificates without independent re-derivation. Historical scripts outside the archive were outside that review.

The computation depends on the trusted computing base in `paper3/supplement/REPRODUCIBILITY.md`, including CPython, interval and array arithmetic, directed floating-point rounding, C99 kernels, compiler flags and hardware. The analytic arguments require mathematical review. Floating-point trajectories are corroboration only.

## Citation and licenses

Cite Mingyu Jeong, *A Computer-Assisted Proof of Existence and Quantitative Local Minimality of the Weaire–Phelan Foam with Fixed Period*, Project Kelvin, Paper 3, preprint v1.0.0 (2026), using the archival DOI above. See `CITATION.cff`. CC BY 4.0 covers the manuscript, figures, proof documents and Markdown documentation. Apache-2.0 covers software, verifiers and JSON certificates. See `NOTICE`, `LICENSE-PAPER` and `LICENSE-CODE`.

## Repository Layout & Release Archive Contents

### (a) Repository Layout (`paper3/`)

- `main.tex`, `references.bib`, `main.bbl`, `main.pdf` — LaTeX manuscript compiled with `tectonic` (the release pipeline compiles with the fixed build date `SOURCE_DATE_EPOCH=1797100525`, so that the PDF depends only on the sources).
- `generated/pub_macros.tex`, `generated/ssot_constants.json` — Unidirectional SSOT numerical constants (218 macros, verifying the 15-file SHA-256 certificate chain) extracted from frozen JSON certificates with strict directional `Decimal` rounding (`ROUND_FLOOR` for lower bounds, `ROUND_CEILING` for upper bounds).
- `figures/` — Vector PDF figures (`*.pdf`, embedded in `main.tex`, byte-reproducible with `CreationDate=None`) and 300-DPI raster PNG previews (`*.png`) rendered directly from the certified `A15` surrogate/LTPS geometry and verification JSONs (`fig1_a15_geometry.{pdf,png}`, `fig2_spectral_coercivity.{pdf,png}`, `fig3_nonlinear_gauge_and_crosscheck.{pdf,png}`, `fig4_l1_calibration_and_selection.{pdf,png}`).
- `supplement/REPRODUCIBILITY.md` — Hardware/toolchain specifications, compiler-flag disclosures, execution-order rules, and expected wall-clock runtimes.
- `supplement/A1_R2_INTERIOR_ACCOUNTING.md`, `supplement/A1_R3_RAY_ACCOUNTING.md`, `supplement/A1_macro_history.json` — Accounting tables of the residual bounds on the innermost corner caps: the interior residual on both tail paths and the incidence and angle residuals on the shifted rays (every truncating call with its source location, weights and premises, and a completeness check against the source), and the lists of all SSOT macro changes across the remediation rounds R1, R2 and R3 of Spec S20v2 Amendment A1 (historical values labelled as such); linked from `supplement/REPRODUCIBILITY.md`.
- `scripts/`
  - `generate_ssot_macros.py` — Unidirectional SSOT constant/macro compiler.
  - `generate_figures.py` — Vector PDF figure and 300-DPI raster PNG preview generator.
  - `verify_paper3.py` — Automated manuscript & PDF QA verifier.
  - `a1_r2_accounting.py` — Generator and byte-for-byte checker of `supplement/A1_R2_INTERIOR_ACCOUNTING.md` and `supplement/A1_R3_RAY_ACCOUNTING.md`.
  - `build_release_packages.py` — Deterministic (`mtime=0`) Zenodo `v1.0.0` release archiver (E1 reading copies and R3 export copies of the pre-registered specifications, see `supplement/REPRODUCIBILITY.md`).
  - `stamp_doi.py` — Pre-reserved Zenodo DOI stamper and rebuilder.
  - `reproduce_all.sh` — Isolated temporary-directory verification runner comparing all non-timing JSON leaf fields bit-for-bit.
- `LICENSE-PAPER` (`CC-BY-4.0` for manuscript, vector PDF & 300-DPI PNG figures, `paper3/` documentation, and `docs/proofs/` + `docs/specs/` Markdown documents), `LICENSE-CODE` (pure `Apache-2.0` for software, C99 cores, scripts, and JSON certificates), and `NOTICE` (dual-license scope notice).
- `CITATION.cff` and `.zenodo.json` — Archival citation and Zenodo release metadata.
- `release/` — Deterministic Zenodo `v1.0.0` release assets and `SHA256SUMS.md`.

### (b) Contents of `Paper3_LaTeX_Source_v1.0.0.tar.gz` (`CC-BY-4.0`)

Self-contained LaTeX source package compilable standalone with `tectonic main.tex` (with `SOURCE_DATE_EPOCH=1797100525` in the environment the result is bit-for-bit the released PDF):
- `main.tex`, `main.bbl`, `references.bib`, `generated/pub_macros.tex`, `LICENSE-PAPER`, `README.md`, and the 4 vector PDF figures (`figures/fig1_a15_geometry.pdf`, `figures/fig2_spectral_coercivity.pdf`, `figures/fig3_nonlinear_gauge_and_crosscheck.pdf`, `figures/fig4_l1_calibration_and_selection.pdf` — vector PDFs only; raster PNG previews are not duplicated in the LaTeX source archive).

### (c) Contents of `Paper3_Verification_Certificates_v1.0.0.tar.gz` (`Apache-2.0` / `CC-BY-4.0`)

Complete reproducible verification package:
- C99 interval-arithmetic headers/cores and Python verification harnesses (`experiments/scripts/`), frozen SHA-256-chained JSON certificates (`structures/certificates/` and `experiments/results/`), companion analytic proof supplements (`docs/proofs/S21_analytic_S1_S3_S8_and_LM2017_gap.md`, `docs/proofs/S22_stage1_nonlinear_local_minimality_proof.md`, `docs/proofs/S23_stage2_3_l1_local_minimality_proof.md`), and the archived specification documents (`docs/specs/S20v2_certified_curved_a15_twonorm_graded_theorem.md`, `docs/specs/S20v2_A1_exact_subthreshold_corner_basis_amendment.md`, its amendment log `docs/specs/S20v2_A1_amendment_log.md` and the round R3 registration `docs/specs/S20v2_A1_R3_shifted_ray_enclosures.md`, `docs/specs/S20v3_certified_curved_a15_hanzawa_quotient_theorem.md`, `docs/specs/S20v4_certified_curved_a15_diffeo_smooth_collar_theorem.md`, `docs/specs/S21_stage0_operator_identity_coercivity_and_gmt_gap.md`, `docs/specs/S22_stage1_nonlinear_local_minimality.md`, `docs/specs/S23_stage2_3_l1_local_minimality.md`; six of them are shipped as marked reading copies, two of these with three masked spans of non-scientific local metadata, as described in `paper3/supplement/REPRODUCIBILITY.md`);
- Unidirectional SSOT outputs (`paper3/generated/pub_macros.tex`, `paper3/generated/ssot_constants.json`), build/QA/reproduction scripts (`paper3/scripts/`), reproducibility supplement (`paper3/supplement/REPRODUCIBILITY.md`, with the accounting documents `paper3/supplement/A1_R2_INTERIOR_ACCOUNTING.md` and `paper3/supplement/A1_R3_RAY_ACCOUNTING.md` and their data file `paper3/supplement/A1_macro_history.json`), dual-license/citation metadata (`LICENSE-CODE`, `LICENSE-PAPER`, `NOTICE`, `CITATION.cff`, `.zenodo.json`), and the 4 300-DPI raster PNG figure previews (`paper3/figures/fig{1,2,3,4}_*.png`, regenerable together with the vector PDFs via `python3 paper3/scripts/generate_figures.py`). Extracting `Paper3_Verification_Certificates_v1.0.0.tar.gz` at an empty root and `Paper3_LaTeX_Source_v1.0.0.tar.gz` into `paper3/` passes `python3 paper3/scripts/verify_paper3.py` cleanly out of the box.

## Reproduce from the archives

Unpack the verification tarball into an empty directory and change into it. For manuscript builds, unpack the LaTeX tarball into its `paper3/` subdirectory. Use CPython 3.10+ and Clang on PATH. The reference numerical environment uses CPython 3.10.21. The quick witness requires mpmath. The command below checks it without writing to the certificate tree.

```bash
export PYTHONDONTWRITEBYTECODE=1 SOURCE_DATE_EPOCH=1797100525
python3 -m venv .venv
. .venv/bin/activate
bash paper3/scripts/reproduce_all.sh --help
python3 -m pip install mpmath==1.3.0
python3 -B experiments/scripts/s20v2_a1_subthreshold_witness.py --no-write
python3 -m pip install numpy==2.2.6 scipy==1.15.3 'sympy>=1.12'
python3 -B paper3/scripts/a1_r2_accounting.py
bash paper3/scripts/reproduce_all.sh
```

The default runner starts with the accounting check, witness and exact expansion identity, then runs S23, S22 and S21 in isolation. Use `--all` for the longer chain including Kelvin. See the supplement for runtime estimates and compiler details.

## Build & Verify Commands

From the repository root or combined extraction, activate the environment above. Install Matplotlib for figure generation and Tectonic and Poppler for PDF checks. The distributed figures can be used directly. Set the same build epoch as above.

```bash
# 1. Regenerate directional SSOT macros
python3 paper3/scripts/generate_ssot_macros.py

# 2. Regenerate vector PDF figures and 300-DPI raster PNG previews
python3 paper3/scripts/generate_figures.py

# 3. Compile manuscript and run automated SSOT / hygiene / PDF QA checks
python3 paper3/scripts/verify_paper3.py

# 4. Build deterministic Zenodo v1.0.0 release assets in paper3/release/
python3 paper3/scripts/build_release_packages.py

# 5. Re-execute computer-assisted verification certificates in an isolated temp workspace
#    (default checks accounting, runs the exact A1 witness and the exact A1 expansion identity, then S23 -> S22 -> S21;
#     add --with-gate20b, --with-existence, --with-surrogate, --with-kelvin, or --all for the full
#     eight-stage chain down to Gate 20A-2A)
bash paper3/scripts/reproduce_all.sh
```
