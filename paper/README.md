# Project Kelvin — Paper 1 Reproducibility Map (Frozen Cycle 3A Corpus, Commit `5a68e12`)

This directory contains the self-contained LaTeX manuscript, verified BibTeX database, reproducible figure-generation pipeline, pre-submission coordinate inquiry draft, and automated manuscript verification suite for **Paper 1**, strictly frozen to the verified Cycle 3A corpus (`commit 5a68e12`).

---

## 1. Directory Contents

| File | Description |
| :--- | :--- |
| `paper/main.tex` | Complete, self-contained `amsart` LaTeX manuscript (standard packages only, zero placeholders). |
| `paper/references.bib` | Verified BibTeX bibliography built exclusively from primary sources in `papers_local/` and audited ledger metadata in `docs/`. |
| `paper/scripts/generate_figures.py` | Reproducible Python script generating all four vector PDF and 300-DPI PNG figures strictly from frozen repository JSONs. |
| `paper/scripts/verify_paper.py` | Automated audit script verifying figures, citations, labels, balanced LaTeX syntax, and exact numerical parity against Cycle 3A JSONs/`V4A`. |
| `paper/figures/fig1_area_comparison.{pdf,png}` | Equal-volume foam spectrum (TCP vs. non-TCP, `N12_f13_0` vs. `P42a-rec` inset) and $\Delta_{\mathrm{relax}}$ spectrum. |
| `paper/figures/fig2_n12_structure_and_cells.{pdf,png}` | Real curved 3D unit-cell packing, isolated cells of all 4 cell types, and $r{=}3$ per-cell areas grouped by $P\bar{1}$ orbits. |
| `paper/figures/fig3_rational_cert_and_convergence.{pdf,png}` | $M_1$ log-log convergence + 6 `[P]` rational certificates, `p=4` stall resolution (`V4A` Finding F1), and $r{=}3$ Ritz spectrum. |
| `paper/figures/fig4_s9a_laguerre_landscape.{pdf,png}` | Audited 153-topology $N{=}12\dots 16$ Laguerre landscape and zero-parameter `ns_psd_quad` surrogate validation + `P21c_b01` audit. |
| `paper/gabbrielli_inquiry_draft.md` | Courteous pre-submission coordinate verification inquiry draft to Dr. Ruggero Gabbrielli (`P42a`, 2009). |
| `paper/README.md` | This reproducibility map. |

---

## 2. Theorem, Proposition, Table & Figure Traceability Matrix

Every claim, theorem, table, and figure in `paper/main.tex` maps directly to immutable Cycle 3A artifacts:

| Paper Element | Epistemic Tag | Frozen Source Artifact(s) | Independent Audit Reference |
| :--- | :---: | :--- | :--- |
| **Section 2 — Baseline Locks** (`Kelvin`, `WP`) | `[V]` | `experiments/results/S1_baselines_results.json`, `structures/baselines/{twointor,phelanc}.fe` | `docs/verifications/V1_baselines_audit.md` (§6), `CLAIM_LEDGER.md` `C012` |
| **Section 3 — `s10_N12_f13_0_stressfree` (Proposition II)** | `[V]` | `structures/candidates/s10_N12_f13_0_stressfree.fe`, `experiments/results/S10_part1_stressfree_n12_results.json`, `S10_N12_f13_0_stressfree_r3_geom_audit.json` | `docs/verifications/V4A_cycle3a_audit.md` (§2, `C1–C3`, `C15`), `CLAIM_LEDGER.md` `C028` |
| **Section 3 — `P42a-rec` & Ranking (Proposition III)** | `[V]` | `structures/candidates/s6_P42a_curvedopt.fe`, `experiments/results/S6_p42a_and_curved_search_results.json`, `S6_s6_P42a_curvedopt_r3_geom_audit.json` | `docs/verifications/V3_cycle2_experiments_audit.md` (§5, `R1–R5`, `R11`), `V4A` (§0, §3.7), `CLAIM_LEDGER.md` `C023`, `C024`, `C028` |
| **Table 1 — Audited Foam Comparison** | `[P]` / `[V]` | `S1_baselines_results.json`, `S2_fk_intergrowths_results.json`, `S6_surrogate_calibration.json`, `S6_p42a_and_curved_search_results.json`, `S10_part1_stressfree_n12_results.json`, `S10_part2_rational_certificates.json` | `V1` §6, `V2` §§3–4, `V3` §5, `V4A` §§2–3 |
| **Section 4 & Table 2 — Proposition I Pure-Rational Certificates** | `[P]` | `experiments/scripts/certify_rational_pl_foam.py`, `experiments/results/S10_part2_rational_certificates.json`, `structures/certificates/{weaire_phelan_r4,weaire_phelan_r3,s10_N12_f13_0_stressfree_r3,s6_P42a_curvedopt_r3,kelvin_r5,kelvin_r3}_exact_rational_cert.json.gz` | `docs/verifications/V4A_cycle3a_audit.md` (§3, `C4–C6`, `C14`, 5/5 negative controls), `CLAIM_LEDGER.md` `C029` |
| **Section 5 — Theorem 5.1 (`Z13Unique.lean`)** | `[P]` / `[V]` | `lean/KelvinFoam/Z13Unique.lean`, `experiments/results/S8A_lean4_and_z12_z14_audit.json` | `V4A` §§4.1–4.2 (`plantri 5.5` cross-validation `n=11..16`), `CLAIM_LEDGER.md` `C019`, `C030` |
| **Section 5 — Theorems 5.2 & 5.3 (`Z13Halo.lean`, incl. Derived Cap)** | `[P]` | `lean/KelvinFoam/Z13Halo.lean`, `experiments/results/S8A_lean4_and_z12_z14_audit.json`, `docs/specs/S8_S9_S10_amendment_log.md` (§2) | `V4A` §4.3 + post-`V4A` `C7` bridge build (`0 sorry`, axioms $\subseteq \{\text{propext}, \text{Quot.sound}\}$), `CLAIM_LEDGER.md` `C030` |
| **Section 5.3 — `{Z12, Z14}` Catalog Audit (`S8-L4`)** | `[V]` | `experiments/results/S8A_lean4_and_z12_z14_audit.json` | `V4A` §4.4, `CLAIM_LEDGER.md` `C031` |
| **Section 6 & Table 3 — `ns_psd_quad` Surrogate & `S9-A` Sweep** | `[V]` | `experiments/scripts/plateau_surrogate.py`, `experiments/results/S6_surrogate_calibration.json`, `S9A_persisted_N12_to_16_basins.json`, `S9A_audited_N12_to_16_results.json` | `V4A` §5 (`C8–C13`), `docs/specs/S8_S9_S10_amendment_log.md` (§3), `CLAIM_LEDGER.md` `C022`, `C025` |
| **Figure 1 (`fig1_area_comparison`)** | `[P]` / `[V]` | `S1`, `S2`, `S6_surrogate_calibration`, `S6_p42a`, `S10_part1`, `S10_part2` JSONs | `paper/scripts/generate_figures.py` (`make_fig1`) |
| **Figure 2 (`fig2_n12_structure_and_cells`)** | `[V]` | `structures/candidates/s10_N12_f13_0_stressfree_cells.json`, `S10_N12_f13_0_stressfree_r3_geom_audit.json` | `paper/scripts/generate_figures.py` (`make_fig2`) |
| **Figure 3 (`fig3_rational_cert_and_convergence`)** | `[P]` / `[V]` | `S1`, `S6_p42a`, `S10_part1`, `S10_part2` JSONs + `V4A` §2.4 converged traces | `paper/scripts/generate_figures.py` (`make_fig3`) |
| **Figure 4 (`fig4_s9a_laguerre_landscape`)** | `[V]` | `S9A_persisted_N12_to_16_basins.json`, `S9A_audited_N12_to_16_results.json`, `S6_surrogate_calibration.json` | `paper/scripts/generate_figures.py` (`make_fig4`) |

---

## 3. Reproduction & Verification Commands

Run all commands from the repository root `/Users/mingyu/project-kelvin`:

### A. Regenerate All 4 Figures (PDF + 300-DPI PNG)
```bash
.venv/bin/python paper/scripts/generate_figures.py
```

### B. Verify Manuscript Integrity, Citations, Labels & Exact Numerical Parity
```bash
.venv/bin/python paper/scripts/verify_paper.py
```

### C. Rebuild and Check Pure-Kernel Lean 4 Formalization (Zero `sorry`, Zero `native_decide`)
```bash
cd lean && lake clean && lake build
```

### D. Compile LaTeX Manuscript (on any system with TeX Live / Overleaf)
```bash
cd paper
pdflatex main.tex
bibtex main
pdflatex main.tex
pdflatex main.tex
```
*(Note: TeX binaries are not installed in the current build host; `paper/scripts/verify_paper.py` validates balanced LaTeX syntax, environments, citations, cross-references, figure paths, and numerical parity.)*
