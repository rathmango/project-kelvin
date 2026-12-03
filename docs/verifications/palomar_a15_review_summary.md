# Independent Palomar Stage B review of the A15 formalization

**Outcome `revision_required`.** The seven selected Lean statements match Paper 2, Section 3. The submission checklist directs authors to paste a standalone arXiv abstract that omits the nonempty and dart-connected target hypotheses for covering existence. That copy needs a scope correction before submission. [Stage B JSON](palomar_a15_review.json) · [Factual closure audit](../../paper2/audit/PAPER2_FACTUAL_AUDIT.md)

[V] This local review covers `formalization_a15/` at `e7ca8f7836bda2b77f7f911f365177c0952ce606`, using PalomarPolicy `4edd8c6c26840049501177ee876baa45d4cb998b`. The JSON timestamp is the review's as-of date. The locally supplied Stage A record gives the reviewed commit with `dirty: false`. Its six input digests match the Git blobs for the Lakefile, comparator, Challenge, Solution, licence and metadata, and the Challenge has 291 physical lines. The report records acceptance by Lean default, Lean paranoid, lean4lean, NanoDa, con-leche and con-ron, with `propext`, `Classical.choice` and `Quot.sound` for all seven Solution declarations. I checked the report and its input identities. The checker executions are taken from Stage A, which also records that macOS execution used no Bubblewrap sandbox. [Stage A report](palomar_a15_mechanical.json)

| Ordered pass | Outcome | Audit evidence |
|:--|:--|:--|
| 0. Classification | Neutral | All eight codes fit the mathematical subject or verification methods. The coverage manifest preserves metadata order. |
| 1. Metadata | Neutral | The human authorship and maintenance fields are consistent with the companion manuscript. The AI contributions are disclosed. The source resolves at the pinned commit. The revised checklist makes the local Stage B result a condition before official submission and supplies no predetermined outcome. |
| 2. Statement alignment | Failure | The seven selected declarations agree with the Challenge documentation, metadata, selected-project README and Section 3. The checklist-linked arXiv abstract extends covering existence to arbitrary complexes satisfying the two local predicates. It also puts the witness's first Betti number in the Lean result clause. |
| 3. Definition fidelity | Neutral | The core-only Challenge has an inspectable finite prototype and periodic table. Typed chart bounds, table lengths and checked destination ranges exclude the material default branches. The face-start list indexes fourteen distinct hexagonal-barrel face orbits. |
| 4. Literature and notability | Neutral | Exact local forcing, an all-size conditional combinatorial cover, and a concrete sharpness example form a specialist research contribution for readers in combinatorial tilings and Frank–Kasper cellular topology. The bounded space-fullerene catalog and the classical foam and flat-manifold literature provide the relevant comparison. |
| 5. Proof account | Neutral | The selected proofs implement local belt and screw forcing, exact dart and chart identities, aligned-root construction with translation before local evaluation, uniqueness from word reachability, and the explicit eight-cell witness. |
| 6. Synthesis | Revision required | Correct the standalone statement and homology attribution. The review requests one change. |

## Basis for the requested change

[P] The empty target satisfies both predicates and has no possible dart image for the canonical A15 root. For a nonempty counterexample, the disjoint union of two A15 dart complexes satisfies both local predicates on each component. Since the four dart operators preserve each component, a homomorphism from the connected source can reach only one component and cannot be dart-surjective. Theorem 5 explicitly takes both a witness of nonemptiness and a dart-connectivity hypothesis. Section 3 gives that domain correctly and attributes the witness's homology to the separate V5A replay. The arXiv abstract must carry those distinctions on its own. [Challenge](../../formalization_a15/Challenge.lean#L271) · [Section 3](../../paper2/main.tex#L265) · [arXiv template](../../paper2/release/ARXIV_METADATA.txt#L26) · [Checklist](../../paper2/release/PUBLICATION_CHECKLIST.md#L63)

[V] Independent finite-table checks traversed both cell prototypes and all 552 periodic A15 darts, checking valid target indices, reciprocal shifts, face reversal and the translated three-step edge identity. The A15 table satisfies the two local predicates, and all six Z14 charts have twenty darts facing Z12 charts. A separate parse of the 576-entry witness gave one dart component, 32 equatorial waist violations, zero cell self-contacts, and two face orbits for each of the 56 ordered distinct cell pairs. The finite checks support the exposed definitions. The proof transport, generic covering construction and uniqueness are traced to the pinned Solution and its imports. [A15 bridge](../../formalization_a15/KelvinA15/A15Bridge.lean) · [Universal-cover proof](../../formalization_a15/KelvinA15/A15UniversalCoverTheorem.lean) · [V5A](V5_cycle4_audit.md) · [V6A](V6_cycle5_audit.md)

## Validation

The pinned Draft 2020-12 review schema passed, including URI and date-time format checks. The synthesis copies the finding in order and binds the fresh Stage A report by SHA-256. The requested `validate_review_json.py` command returned exit code `2`. Its complete output was:

```json
{
  "valid": true,
  "outcome": "revision_required",
  "gate_pass": false,
  "errors": [],
  "warnings": []
}
```
