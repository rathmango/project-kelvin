# Hexagon (`hexagonmath.org`) Submission Metadata — Copy-Paste Ready

> **Verified against official Hexagon guidelines (`https://hexagonmath.org/about`, checked 2026-12-03):**
> - **Contributors:** Human contributors only, linked via ORCID iD (`Artificial-intelligence systems cannot be contributors`).
> - **Source Archive:** Upload `paper/release/hexagon_submission.zip` (LaTeX `.tex`, `.bbl`, `.bib`, `figures/fig1..4.pdf` only; `< 2 MiB` vs. 100 MiB ZIP / 250 MiB expanded cap). **Zero Lean/Python code** is included inside the ZIP (`Code such as Lean formalizations is not accepted as part of a Hexagon submission`).
> - **Optional AI Supplementary File:** Attach `paper/release/HEXAGON_AI_DISCLOSURE.md`.
> - **Daily Account Limit:** New accounts can deposit 1 work per UTC day; automated compilation + human moderation typically completes within 48h Mon–Fri.

---

## Title
Certified Periodic Piecewise-Linear Foam Upper Bounds, a Stress-Free Primitive 12-Cell Non-TCP Kelvin Counterexample, and Kernel-Checked Combinatorial $Z_{13}$ Halo Obstructions

## Contributors
- **Mingyu Jeong** — ORCID: `0009-0004-7781-2004` (`https://orcid.org/0009-0004-7781-2004`), Independent Researcher, Seoul, South Korea (`rathmango9@gmail.com`)
*(AI systems are NOT listed as contributors per Hexagon policy; full AI provenance is disclosed below and in `HEXAGON_AI_DISCLOSURE.md`.)*

## Classification
- **Primary Subject:** Metric Geometry (`math.MG`)
- **Secondary Subjects:** Combinatorics (`math.CO`), Differential Geometry (`math.DG`), Optimization and Control (`math.OC`), Logic in Computer Science (`cs.LO`)
- **MSC 2020:** Primary `52C17`, `49Q05`; Secondary `52B10`, `65G20`, `68V20`

## Recommended Distribution License
- **CC BY 4.0** (recommended for manuscripts on Hexagon; repository code and formalizations are licensed under `Apache-2.0`).

## External Links (Formalization & Archival Data)
- **GitHub Repository (Paper 1 revised `v1.1.0`):** `https://github.com/rathmango/project-kelvin`
- **Companion Lean 4 Formalization (v4.36.0, 15 compared combinatorial theorems, locally verified across six checkers in total via `lake comparator --paranoid`):** `https://github.com/rathmango/project-kelvin` *(companion formalization only; not a Palomar Registry entry; see Paper 2 `formalization_a15/` for the dedicated Palomar candidate)*
- **Zenodo Concept DOI (all versions):** `10.5281/zenodo.24756007` (`v1.1.0` version DOI: `10.5281/zenodo.24779895`; prior `v1.0.0` version DOI: `10.5281/zenodo.24756008`)

## Abstract
We study the three-dimensional Kelvin problem—minimizing total interfacial area per unit volume among partitions of $\mathbb{R}^3$ into equal-volume cells—under a strict epistemic separation between exact-arithmetic or kernel-checked proofs `[P]` and independently verified high-precision numerical equilibria `[V]`. First, a library-free exact-rational (`fractions.Fraction`) certifier proves exact unit-volume, gap-free, overlap-free periodic piecewise-linear (PL) upper bounds across six witness bundles (independently re-proved from scratch with 5/5 corruption rejections): Weaire–Phelan (`r=4`) $\le 5.288347313148799$, Kelvin (`r=5`) $\le 5.306285973407985$, our primitive 12-cell non-TCP foam `s10_N12_f13_0_stressfree` (`r=3`) $\le 5.303315769628412$, and our $C2/c$ reconstruction `s6_P42a_curvedopt` (`r=3`) of Gabbrielli (2009) `P42a` $\le 5.303441032970862$. Second, Surface Evolver Lagrange $p=4$ relaxation locks `s10_N12_f13_0_stressfree` ($P\bar{1}$ within $3\times 10^{-5}$) at $5.3032499 \pm 10^{-7}$ `[V]` (strictly Ritz stable, positive-definite 5D strain Hessian, $-1.183\times 10^{-4}$ below `P42a-rec` at $5.3033682 \pm 5\times 10^{-7}$). Third, a zero-dependency Lean 4 (`v4.36.0`) companion formalization (zero `sorry`, zero `native_decide`, constructive axioms `[propext, Quot.sound]`, locally verified across six checkers in total via `lake comparator --paranoid`) proves a disk-peeling uniqueness run for $Z_{13,\mathrm{iso}_0}(1,10,2)$ (root-code symmetry count 4), abstract `PureCellSimpleFoam` halo pentagon bounds, and separate `PureFoamFaceAccounting` arithmetic discharging inequalities. Fourth, a bit-reproducible 936-start $N=12\dots 16$ Laguerre search (153 persisted triangle-free topologies) screened by a nullspace-PSD KKT surrogate finds zero non-FK Laguerre basins below $5.3000$. The Kelvin problem itself remains open.

## AI Usage Disclosure Statement (Paste into Hexagon Submission Form)
This work was human-directed, curated, and audited by Mingyu Jeong (ORCID: `0009-0004-7781-2004`) using a structured multi-agent AI research workflow (`AGENTS.md`): Gemini 4 Neon XHigh assisted with numerical optimization, Python certifier implementation, Lean 4 proof engineering, and LaTeX manuscript drafting; Gemini 4 Carbon High served as an unanchored abductive debate partner; and Claude Opus / Codex `gpt-6.2-sol` conducted independent adversarial audits (`V1`–`V4A` and post-review scope audit) including from-scratch re-verification of all exact-rational certificates and Lean modules. No AI system is a contributor; the human author bears full responsibility for all claims, proofs, and verified primary citations. Every proof claim `[P]` is mechanically verified independently of any LLM—via zero-shared-code $\mathbb{Q}$-arithmetic replay (`fractions.Fraction`, 5/5 corruption rejections) or six checkers in total via `lake comparator --paranoid` (Lean default, Lean paranoid, `lean4lean`, `nanoda`, `con-leche`, and `con-ron`). Detailed provenance is attached in `HEXAGON_AI_DISCLOSURE.md`.
