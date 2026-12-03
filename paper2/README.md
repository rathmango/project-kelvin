# Project Kelvin — Paper 2 Manuscript (`paper2/`)

**Title:** *Certified Multi-Cell Laguerre Local Optimality, Kernel-Checked Universal-Cover Rigidity, and Point-Defect Spectroscopy of the Weaire–Phelan (`A15`) Foam*  
**Author:** Mingyu Jeong (ORCID: `0009-0004-7781-2004`)  
**Scope:** Pure-`A15` multi-scale monograph (Cycles 3B–5):
1. **Section 2 (`S15 Part A`):** Exact-$\mathbb{Q}$ $LDL^\top$ local optimality of equal-volume Laguerre `A15` at $N=8$ ($26$-DOF) and $N=64$ ($194$-DOF across all eight $\mathbb{Z}_2^3$ Bloch sectors), plus curved Surface Evolver `Lagrange p=4/r=2` shear softening and Zener anisotropy flip (`V6A`/`V6B`).
2. **Section 3 (`S11/S14/S8-B`):** Isolated zero-dependency Lean 4 (`v4.36.0`) selected project `formalization_a15/` (`Challenge.lean` = 291 lines, 7 compared theorems, 6 checkers via `lake comparator --paranoid`), 266+1 sampled Belt-0 geometric platycosm covers (conditional $\mathcal{G}_5=0$ exclusion for Euclidean quotients of `A15`, 16-cell Hantzsche–Wendt leaf), uncapped $N^*=12$ periodic zipper horizon, and local-ball $Z_{13}$ SAT/RUP boundaries (`V4B`/`V5A`/`V6A`).
3. **Section 4 (`S15 Part B / S12`):** Stress-free PL and fixed-lattice matched-$p=4$ 0D vacancy and interstitial spectroscopy in `A15` across $N=31,33,63,65,215,217$ (`13/13` strict simple-$K_4$ PL meshes, qualitative Grünbaum–Motzkin + Eshelby $2A$-unit analogy, `V6B`).

Companion non-`A15` datasets (`S9-B/S13` 4D lifting Farkas & `s9b_nr_014` Tier-3 regularity, independent `N56` $N_{\mathrm{prim}}=38$ verification, and `S16` 178-family Wyckoff soft-sphere sweep) are archived separately in `paper2_note/`.

## Build & Verify

```bash
# Regenerate all figures from audited JSONs
python3 paper2/scripts/generate_figures.py

# Verify citations, cross-references, syntax, and headline numerical parity
python3 paper2/scripts/verify_paper2.py

# Compile PDF (Tectonic or pdflatex + bibtex)
cd paper2 && tectonic --keep-intermediates main.tex
```

## Isolated Lean 4 Verification (`formalization_a15/`)

```bash
cd formalization_a15
lake build Challenge Solution
lake comparator --config comparator.json --paranoid
```
