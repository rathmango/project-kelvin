# Independent Palomar Stage B review of the A15 formalization

**Verdict [V].** The local Stage B outcome is `neutral` at `22aab5a`. All seven passes completed and the validator exited `0` with `gate_pass: true`, zero errors, zero warnings, and zero requested changes. This verdict applies to the local preflight. Official Palomar registration is a separate submission. [Review JSON](palomar_a15_review.json)

**Evidence scope [V].** As of `2026-12-03T10:44:46Z`, this isolated review covered `formalization_a15/` and the companion release prose at `22aab5a1a84c1957633d42110ddd45c31f3c7e8b` on `paper2-release`, using PalomarPolicy `4edd8c6c26840049501177ee876baa45d4cb998b`. The supplied Stage A receipt records the exact commit and `dirty: false`. It was a pre-existing worktree update and its six input SHA-256 digests match the pinned source blobs. The receipt SHA-256 is `f8b73d97c5d73150aae26e097599a87b61f91a894c5e777cdb8662b6d62b8a8e`. The receipt records acceptance from Lean default, Lean paranoid, lean4lean, nanoda, con-leche and con-ron with standard axioms only. It records the documented macOS run with Bubblewrap disabled. The compared declarations and Lean files are unchanged from the prior pin. [Stage A receipt](palomar_a15_mechanical.json) · [Pinned policy rubric](https://github.com/PalomarRegistry/PalomarPolicy/blob/4edd8c6c26840049501177ee876baa45d4cb998b/rubric.json)

| Pass | Outcome | Evidence |
|:--|:--|:--|
| 0. Classification | Neutral | Audited all eight arXiv and MSC2020 categories in metadata order. They fit discrete geometry, combinatorics, covering-space context, or proof verification. |
| 1. Metadata and provenance | Neutral | Human author and maintainer fields, separate AI attribution, licence, verification status, and the selected project's boundaries are consistent across the pinned sources. |
| 2. Statement alignment | Neutral | Audited all seven signatures. The cover requires a nonempty dart-connected target under both local predicates and has explicit type, surjectivity, and chart-bijection clauses. Theorem 7's combinatorial conclusions and the independent witness topology are attributed separately. |
| 3. Definition fidelity | Neutral | The prototype bounds, periodic lookup domains, dart permutations, chart conditions and exact face-orbit count are inspectable. The periodic table lookup's fallback is unreachable for typed inputs. |
| 4. Literature and research interest | Neutral | The forced ratio, unbounded combinatorial covering theorem and explicit sharpness witness support a research note for discrete geometers and combinatorial topologists studying three-dimensional tilings. Primary literature access limits are recorded in the review. |
| 5. Proof account | Neutral | The account tracks the antipodal forcing and involution count, phase-aligned root, integer translations, sound rewrite certificates, source reachability, and finite table witness through the imported Solution. |
| 6. Synthesis | Neutral | The synthesis incorporates the six evidence checks in order. The exact validation result appears below. |

The inherited prior-pin finding is closed. The independent 576-dart replay found `H_1 = Z` and full tetrahedral links at every vertex. The manuscript and long-form metadata attribute those properties to `V5A-2` outside Lean. The short arXiv form explicitly places the homology outside Lean and omits the audit identifier. The release audit also records a fresh-rebuild timestamp difference for the arXiv gzip wrapper. Both items are outside the selected formalization's editorial gate. [Factual closure audit](../../paper2/audit/PAPER2_FACTUAL_AUDIT.md)

Both the pinned PalomarPolicy Draft 2020-12 schema and the supplied local review validator passed. The validator prints `gate_pass` in its result object.

```json
{
  "valid": true,
  "outcome": "neutral",
  "gate_pass": true,
  "errors": [],
  "warnings": []
}
```

The prior `revision_required` review remains in Git at `22aab5a`. The preceding factual verdict remains below the final closure entry.
