# Journal Submission Guide & Cover Letter — Project Kelvin Paper 2

**Manuscript:** *Certified Multi-Cell Laguerre Local Optimality, Kernel-Checked Universal-Cover Rigidity, and Point-Defect Spectroscopy of the Weaire–Phelan (`A15`) Foam*  
**Author:** Mingyu Jeong (ORCID: `0009-0004-7781-2004`, `rathmango9@gmail.com`)  
**Archive:** `paper2/release/journal_submission.zip` (LaTeX source, compiled 19-page `main.pdf`, 3 vector PDF figures, BibTeX)

---

## Recommended Target Venues (Ranked)

1. ***Experimental Mathematics*** (Taylor & Francis) — ideal fit for combined computer-assisted exact-rational certificates (`S15 Part A`), zero-dependency Lean 4 universal-cover formalization (`formalization_a15/`), platycosm/zipper enumerations, and high-precision Surface Evolver spectroscopy.
2. ***Discrete & Computational Geometry*** (Springer) — strong fit for certified Laguerre power-diagram local minimality (`N=8, 64`), Frank–Kasper combinatorial rigidity, and Grünbaum–Motzkin defect obstructions.
3. ***SIAM Journal on Discrete Mathematics*** or ***SIAM Journal on Applied Geometry and Algebra*** — strong fit for exact-rational $LDL^\top$ certification + combinatorial universal-cover rigidity.
4. ***Proceedings of the Royal Society A*** or ***Philosophical Magazine*** — strong fit for the continuum elasticity / Zener anisotropy flip / Kraynik–Reinelt / Eshelby point-defect physics combined with rigorous mathematical proofs.

---

## Ready-to-Send Cover Letter Template

> Dear Editors,
>
> Please consider our manuscript *"Certified Multi-Cell Laguerre Local Optimality, Kernel-Checked Universal-Cover Rigidity, and Point-Defect Spectroscopy of the Weaire–Phelan (`A15`) Foam"* for publication.
>
> Following the 2026 resolution of K. Bezdek's single-cell Truncated Octahedral Conjecture (Hales–Song; Cesaroni–Novaga), the multi-cell Kelvin landscape surrounding Weaire–Phelan (`A15`) has lacked rigorous local stability certificates, arbitrary-$N$ combinatorial uniqueness theorems, and stress-free zero-dimensional point-defect spectroscopy. This manuscript addresses all three scales around `A15` under a strict epistemic separation between exact-arithmetic / Lean 4 kernel proofs `[P]`, independently audited high-precision computations `[V]`, numerical estimates `[E]`, and explicitly flagged open questions `[U]`:
>
> 1. **Certified Multi-Cell Laguerre Local Optimality (`[P]`) & Curved Shear Softening (`[V]/[E]`):** Using exact rational cubic root bracketing, $Pm\bar{3}n$ Reynolds-projector stationarity, exhaustive power-gap certification, and exact-$\mathbb{Q}$ $LDL^\top$ factorizations with outward-rounded interval enclosures, we prove that equal-volume Laguerre `A15` is a strictly isolated local minimum in both $N=8$ ($26$-DOF) and the $2\times 2\times 2$ supercell $N=64$ ($194$-DOF across all eight $\mathbb{Z}_2^3$ Bloch sectors, lowest mode at $X_{x,y,z}$). Comparing against curved Surface Evolver `Lagrange p=4/r=2` strain probes uncovers strong curvature softening ($-28.9\%$ in $E_g$, $-44.5\%$ in $T_{2g}$) and a Zener anisotropy flip across unity ($1.22863 \to 0.95912$), reproducing Kraynik and Reinelt's Voigt shear modulus ($0.8684$) to four digits.
> 2. **Kernel-Checked Universal-Cover Rigidity (`[P]`):** In a self-contained zero-dependency Lean 4 (`v4.36.0`) selected project (`formalization_a15/`, `Challenge.lean` = 291 lines, 7 compared theorems verified across six checkers via `lake comparator --paranoid`), we prove that two purely local Frank–Kasper rules (`IsolatedZ12`, `MeridionalHexWaist`) force unconditional finite $1:3$ stoichiometry, hexagonal waist-belt rigidity, and a type-preserving, dart-surjective, cell-chart-bijective combinatorial covering homomorphism (`FoamHom`, uniquely determined by the root image) from infinite periodic `A15` onto every nonempty dart-connected simple 3-manifold foam dart complex over $\{Z_{12}, Z_{14}\}$ obeying both predicates, with sharpness proved via a dart-connected 8-cell pure-$Z_{14}$ 3-per-edge foam witness. Outside Lean, we audit 266+1 sampled Belt-0 geometric platycosm covers (with conditional $\mathcal{G}_5=0$ exclusion for Euclidean quotients of `A15` by cubic $O$ symmetry, including a 16-cell Hantzsche–Wendt leaf) and establish an uncapped $N^*=12$ periodic zipper horizon.
> 3. **Stress-Free 0D Point-Defect Spectroscopy (`[V]`):** Across $N=31\dots 217$ (13/13 independently audited simple-$K_4$ PL meshes), all canonical vacancies and interstitials in `A15` incur large positive formation energies $\Delta E \in [+0.690, +0.858]$ retaining 8–18 quadrilateral half-faces, explained by Grünbaum–Motzkin's $(0,12,1)=0$ theorem and Eshelby shear elasticity.
>
> All verification scripts, exact rational witness payloads, audited Surface Evolver meshes, and the standalone Lean 4 project are prepared under Apache-2.0 at `https://github.com/rathmango/project-kelvin` (Zenodo DOI: `10.5281/zenodo.24779921`, continuing Paper 1 concept DOI `10.5281/zenodo.24756007`). AI coding and auditing assistance is fully disclosed in Section 5.3; every proof claim `[P]` is mechanically verified independently of any LLM. This manuscript is original, unpublished, and not under consideration elsewhere.
>
> Sincerely,  
> Mingyu Jeong (ORCID: `0009-0004-7781-2004`)
