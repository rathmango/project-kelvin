# AI Usage, Provenance, and Independent Verification Disclosure (Supplementary File for Hexagon — Paper 2)

**Manuscript:** *Certified Multi-Cell Laguerre Local Optimality, Kernel-Checked Universal-Cover Rigidity, and Point-Defect Spectroscopy of the Weaire–Phelan (`A15`) Foam*  
**Human Author & Sole Contributor:** Mingyu Jeong (ORCID: `0009-0004-7781-2004`, `rathmango9@gmail.com`)  
**Repository:** `https://github.com/rathmango/project-kelvin` (branch `paper2-release`, anchored to audited Cycle 5 commit `58ef9d5`; isolated Lean 4 `v4.36.0` selected project under `formalization_a15/`)

---

## 1. Role Division: Human Oversight vs. AI Systems

No AI system is listed as an author or contributor. Mingyu Jeong defined the research goals, enforced the verification and zero-anchoring research protocol (`AGENTS.md`, `docs/RESEARCH_PROTOCOL.md`), maintained a strict firewall between manuscript/publication sessions and ongoing discovery sessions, reviewed every audit finding and caveat disclosure, and bears full scholarly responsibility for the manuscript, all computations, all formal statements, and all bibliographic citations.

Three AI model roles operated under this protocol:
1. **Lead Research & Coding Agent (Gemini 4 Neon XHigh):** Implemented the high-precision interval/exact-$\mathbb{Q}$ Laguerre Hessian certifier (`S15 Part A`), Surface Evolver supercell defect relaxation pipelines (`S15 Part B`), Lean 4 universal-cover proof modules (`formalization_a15/KelvinA15/*`), C/Python zipper & platycosm tools (`S8-B`, `S11`, `S14`), figure generators, and LaTeX drafts.
2. **Abduction Strategy Partner (Gemini 4 Carbon High):** Conducted logged two-stage unanchored abduction debates (`docs/debates/`) strictly from raw verified measurements prior to pre-registered experimental specs (`docs/specs/`).
3. **Independent Adversarial Verifier (Codex `gpt-6.2-sol` `xhigh` / Claude Opus):** Conducted independent audits (`docs/verifications/V4B`, `V5`, `V6`, `paper2/audit/PAPER2_FACTUAL_AUDIT.md`) and an independent 7-pass local `PalomarPolicy` v10 Stage B review of `formalization_a15/` (`docs/verifications/palomar_a15_review.json`), writing independent replay code and forcing explicit inline disclosure of every caveat (`V4B`, `V5A-1..2`, `V5B-1`, `V6A-1..4`, `V6B-1..4`).

---

## 2. Mechanical Verification Independence (Zero LLM Trust for `[P]` Claims)

No mathematical proof claim `[P]` relies on trusting LLM reasoning:
- **Section 2 Laguerre Local Optimality (`[P]`):** Independently verified by the zero-dependency Python standard-library rational checker `experiments/scripts/verify_s15_rational_ldl.py` (exact `fractions.Fraction` cubic root, $Pm\bar{3}n$ Reynolds projectors, exhaustive power-gap check, exact rational $LDL^\top$ across $N=8$ and all 8 Bloch sectors of $N=64$) plus an independent dyadic-interval replay in `V6B`.
- **Section 3 Lean 4 Universal-Cover Rigidity (`[P]`, `formalization_a15/`):** All 7 compared theorems in `formalization_a15/Challenge.lean` (289 lines, 27.1 KiB, zero imports) / `Solution.lean` contain zero `sorry` in `Solution`, zero `native_decide`, zero external dependencies, and standard axioms `[propext, Classical.choice, Quot.sound]` only, verified across six checkers in total via `lake comparator --config comparator.json --paranoid` (Lean default, Lean paranoid, `lean4lean`, `nanoda`, `con-leche`, and `con-ron`).
- **Section 3 Local-Ball `S8-B` `1B`/`1C` UNSAT (`[P]`):** Independently checked RUP proofs (`1,138` and `656` clauses).
- **Sections 2–4 Numerical Results (`[V]`/`[E]`):** Independently replayed in Brakke's Surface Evolver `2.70a`, independent periodic triangle intersection checks, exact-decimal volume verification, and independent C/Python homology/cover reconstruction (`V4B`–`V6B`).
- **Bibliographic Integrity:** All 28 entries in `paper2/references.bib` were audited against primary sources (`0` fabricated or unverified references).

---

## 3. Scope Boundaries & Honest Limitations

- **Open Problem:** The 3D Kelvin problem remains open; none of our perturbations lowers area below Weaire–Phelan (`5.28833899`).
- **Lean 4 / Palomar Scope:** Strictly limited to the 7 combinatorial dart-complex theorems in `formalization_a15/`; `FoamHom` is a combinatorial dart-complex homomorphism (not Mathlib `IsCoveringMap` or Euclidean metric realizability). Local `palomar-preflight` verification establishes local compliance against pinned `PalomarPolicy` and `PalomarSubmission` standards, not an issued official Palomar Registry ID until registered at `submit.palomar-registry.org`.
- **Companion Non-`A15` Datasets:** Archived transparently with full `V4B/V5A/V6A-5..7` disclosures in the companion technical note `paper2_note/main.pdf`.
