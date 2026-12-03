# Journal Submission Package & Cover Letter Guide

## Recommended Target Journals (Ranked by Scope Fit)

1. **Experimental Mathematics** (Taylor & Francis) — *Top fit*: ideal for rigorous exact-rational geometric certification (`[P]`), high-precision variational computational discovery (`s10_N12_f13_0_stressfree`), zero-dependency Lean 4 combinatorial formalization, and transparent negative/landscape exploration (`S9-A`).
2. **SIAM Journal on Applied Geometry and Algebra (SIAGA)** — Strong fit for exact-rational PL certification, KKT curved-relaxation surrogate, and periodic foam geometry.
3. **Discrete & Computational Geometry (DCG)** — Strong fit if emphasizing exact-rational periodic PL certification, Hales–Song parallelohedra contrast, and combinatorial $Z_{13}$ halo obstructions.
4. **Philosophical Magazine Letters** (Taylor & Francis) — Historic home of both Weaire & Phelan (1994) and Gabbrielli (2009); best suited for a shortened Letter version focused on `s10_N12_f13_0_stressfree` vs. `P42a` + rational upper bound once Gabbrielli's original `P42a` coordinates are cross-checked.

> **Pre-Submission Note:** Remember to send `paper/gabbrielli_inquiry_draft.md` to Dr. Ruggero Gabbrielli *before* journal submission so `s6_P42a_curvedopt` can ideally be confirmed against his original `P42a` coordinates.

---

## Ready-to-Use Journal Cover Letter Template

**Subject:** Manuscript Submission — *Certified Periodic Piecewise-Linear Foam Upper Bounds, a Stress-Free Primitive 12-Cell Non-TCP Kelvin Counterexample, and Kernel-Checked Combinatorial $Z_{13}$ Halo Obstructions*

Dear Editor-in-Chief and Editorial Board,

I am pleased to submit the manuscript *"Certified Periodic Piecewise-Linear Foam Upper Bounds, a Stress-Free Primitive 12-Cell Non-TCP Kelvin Counterexample, and Kernel-Checked Combinatorial $Z_{13}$ Halo Obstructions"* for consideration as a research article.

This work investigates the classical three-dimensional Kelvin problem (equal-volume minimal-area partitions of $\mathbb{R}^3$) under a strict epistemic separation between exact-arithmetic or proof-assistant results (`[P]`) and independently audited high-precision numerical equilibria (`[V]`):
1. A zero-dependency exact-rational ($\mathbb{Q}$) periodic piecewise-linear space-partition certifier proving exact unit-volume, gap-free, overlap-free area upper bounds across six durable witness bundles (Weaire–Phelan $r=4$, Kelvin $r=5$, our primitive 12-cell non-TCP foam `s10_N12_f13_0_stressfree` $r=3$, and our $C2/c$ reconstruction `s6_P42a_curvedopt` $r=3$ of Gabbrielli's 2009 `P42a`).
2. High-precision Surface Evolver `Lagrange` $p=4$, Ritz local stability, and 5D strain-Hessian characterization of `s10_N12_f13_0_stressfree` ($5.3032499 \pm 10^{-7}$, $-3.026\times 10^{-3}$ below Kelvin and $-1.183\times 10^{-4}$ below our reconstruction of `P42a`), representing to our knowledge the lowest-area verified stable non-TCP periodic equal-volume foam.
3. A zero-dependency Lean 4 (`v4.36.0`) formalization (15 compared theorems verified across six independent Lean kernels via `lake comparator --paranoid`) establishing a kernel-checked disk-peeling uniqueness run for $Z_{13,\mathrm{iso}_0}(1,10,2)$ and pure-alphabet $\{Z_{12}, Z_{13,\mathrm{iso}_0}, Z_{14}(0,12,2)\}$ 3D foam halo discharging bounds.
4. A bit-reproducible 936-start $N=12\dots 16$ Laguerre landscape audit screened by a zero-parameter nullspace-PSD KKT curved-relaxation surrogate.

**Declarations:**
- **Originality & Exclusivity:** This manuscript is original and is not under simultaneous consideration at any other peer-reviewed journal (preprint versions are archived on Zenodo / Hexagon / arXiv as linked in the manuscript).
- **AI Assistance Disclosure:** As detailed in Section 7, multi-agent AI tools assisted with numerical exploration, proof engineering, and drafting under my direct supervision; every exact proof claim `[P]` is mechanically verified independently of any LLM, and I assume full responsibility for all contents and citations.
- **Data & Code Availability:** All rational witness bundles, Surface Evolver inputs, Lean 4 formalization files, verification scripts, and independent audit logs are openly available under the Apache-2.0 license at `https://github.com/rathmango/project-kelvin` (Zenodo `v1.1.0` DOI: `10.5281/zenodo.24779895`; concept DOI: `10.5281/zenodo.24756007`; prior `v1.0.0` DOI: `10.5281/zenodo.24756008`).
- **Competing Interests:** The author declares no competing financial or non-financial interests.

Thank you for your time and consideration.

Sincerely,  
**Mingyu Jeong**  
Independent Researcher, Seoul, South Korea  
ORCID: `0009-0004-7781-2004`  
Email: `rathmango9@gmail.com`
