# AI Usage, Provenance, and Independent Verification Disclosure (Supplementary File for Hexagon)

**Manuscript:** *Certified Periodic Piecewise-Linear Foam Upper Bounds, a Stress-Free Primitive 12-Cell Non-TCP Kelvin Counterexample, and Kernel-Checked Combinatorial $Z_{13}$ Halo Obstructions*  
**Human Author & Sole Contributor:** Mingyu Jeong (ORCID: `0009-0004-7781-2004`, `rathmango9@gmail.com`)  
**Repository:** `https://github.com/rathmango/project-kelvin` (Paper 1 revised `v1.1.0`, anchored to Cycle 3A commit `5a68e12`, with companion Lean `v4.36.0` formalization at repository root)

---

## 1. Role Division: Human Oversight vs. AI Systems

No AI system is listed as an author or contributor. Mingyu Jeong defined the research objectives, governed the verification protocol (`AGENTS.md` and `docs/RESEARCH_PROTOCOL.md`), reviewed audit findings and epistemic claim downgrades, and takes full scholarly responsibility for the entire manuscript, all computations, and all bibliographic citations.

Three AI model roles operated under a pre-registered, adversarial multi-agent workflow:
1. **Lead Research & Coding Agent (Gemini 4 Neon XHigh):** Wrote Python/C Laguerre solvers, Surface Evolver automation scripts, the pure-rational `fractions.Fraction` PL certifier, Lean 4 proof modules (`KelvinFoam/Z13Unique.lean`, `KelvinFoam/Z13Halo.lean`), publication figure scripts, and initial LaTeX manuscript drafts.
2. **Abduction Strategy Partner (Gemini 4 Carbon High):** Conducted logged two-stage unanchored abduction debates (`docs/debates/D1`–`D4`) solely from raw verified measurements before committing to experimental specifications (`docs/specs/`).
3. **Independent Adversarial Verifier (Claude Opus, `xhigh` effort):** Audited every cycle (`docs/verifications/V1`–`V4A`) independently of the Lead agent, writing zero-shared-code verification scripts from scratch, injecting adversarial corruptions, auditing literature claims against primary PDFs, and forcing explicit epistemic downgrades and amendment logs (`C1`–`C15`) whenever a pre-registered threshold was missed.

---

## 2. Mechanical Verification Independence (Zero LLM Trust for `[P]` Claims)

No mathematical proof claim `[P]` relies on trusting LLM reasoning:
- **Proposition I (`[P]`, Exact-Rational Periodic PL Upper Bounds):** Verified in pure Python `fractions.Fraction` exact arithmetic across all six git-tracked witness bundles (`structures/certificates/*.json.gz`), independently re-implemented from scratch in `V4A` (`0` shared code lines, `5/5` adversarial corruption tests rejected).
- **Section 5 Combinatorial Theorems (`[P]`, Lean 4 `v4.36.0`):** All 15 declared theorems in `Challenge.lean` / `Solution.lean` (`KelvinFoam.Z13Unique` and `KelvinFoam.Z13Halo`) contain zero `sorry`, zero `native_decide`, zero external dependencies, and use only constructive standard axioms (`[propext, Quot.sound]`). All 15 declarations pass `lake comparator --config comparator.json --paranoid` across six checkers in total: Lean's default and paranoid checkers plus four independent reimplementations (`lean4lean`, `nanoda`, `con-leche`, and `con-ron`). Scope: root-code symmetry count `4` (`autCountAtQuad`), abstract `PureCellSimpleFoam` halo pentagon caps, and separate unbridged `PureFoamFaceAccounting` arithmetic discharging inequalities.
- **Propositions II–III & `S9-A` (`[V]` Numerical Claims):** Independently reproduced using Brakke's Surface Evolver `2.70a`, independent periodic triangle intersection checks, Ritz eigenvalue stability verification, and bit-exact seed replay (`3/3` seeds matched to `10^-15`).
- **Bibliographic Integrity:** All 32 entries in `references.bib` (including Gabbrielli's 2009 Bath PhD thesis, §4.2) were audited against primary sources (`0` fabricated or unverified references).

---

## 3. Scope Boundaries & Honest Limitations

- **Open Problem:** The 3D Kelvin problem remains open; none of our foams beats Weaire–Phelan (`5.28833899`).
- **Lean 4 Companion Scope:** Strictly limited to the 15 pure-alphabet `{Z12(0,12,0), Z13_iso_0(1,10,2), Z14(0,12,2)}` combinatorial theorems in Section 5 (not submitted for Palomar Registry listing; the dedicated Palomar candidate is Paper 2's `formalization_a15/`); the Python exact-rational PL certificates, Surface Evolver continuum estimates, `plantri 5.5` cross-validation of enumerator completeness, and `S9-A` Laguerre search are verified outside Lean.
- **Full Audit Trail:** Complete debate transcripts (`docs/debates/`), sealed pre-registrations & amendment logs (`docs/specs/`), and adversarial verification reports (`docs/verifications/V1`–`V4A`) are permanently archived in the public repository.
