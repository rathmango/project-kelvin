# Independent Palomar Stage B re-review of the A15 formalization

**Outcome `revision_required`.** The local proof evidence matches the pinned source. The release checklist's claim of a neutral editorial outcome still needs correction. The requested change concerns release provenance.

[V] This independent local review covered `formalization_a15/` and Paper 2, Section 3, at `b9a587cea8deb295e3e0f880a247cb0e5ded0aab`. It applied PalomarPolicy v10 at `4edd8c6c26840049501177ee876baa45d4cb998b`, including the contributor standard, materiality policy, classification guide, official review schema and all seven prompts in rubric order. The audit timestamp is recorded as `reviewed_at` in the JSON and applies to the scope of every [V] check here. This review was carried out in an isolated auditor session and the result is a local pre-flight decision. [Stage B JSON](palomar_a15_review.json) · [Stage A report](palomar_a15_mechanical.json) · [Publication re-audit](../../paper2/audit/PAPER2_FACTUAL_AUDIT.md)

## Resolution of the prior requested changes

| ID | Re-audit result | Evidence |
|:--|:--|:--|
| RC-1 | [V] **Partially resolved** | The companion source and selected project resolve at the exact local Git pin. The refresh reports `dirty: false` with matching YAML, Challenge, Solution, comparator and Lakefile SHA-256 hashes. The YAML digest is `ee4a0cc3d5fbc36e0936bacdb5a5f536c38e8ab6c3d8b4d7525ad7f0b854aaaa`, and the Challenge has 291 lines. The manuscript correctly describes a local preparation and pending public publication. The selected-project release checklist, lines 12 and 42, still states that Stage B returned `neutral`. |
| RC-2 | [V] Resolved | The Challenge, README, YAML and manuscript give the direction from the fixed A15 source to a nonempty dart-connected target with both local predicates. Theorem 5 supplies type preservation, surjectivity on darts and individual cell-chart bijectivity beyond the four commutation fields of `FoamHom`. Theorem 6 compares maps from the same fixed source and requires equality at the root, with neither target predicate required. |
| RC-3 | [V] Resolved | Paper 2, Section 3, and YAML fidelity notes leave arbitrary geometric realization and deck recognition open. Section 3 reports the verified 266 sampled covers and one C leaf outside Lean. The exclusion of `G_5` applies to Euclidean A15 quotients with proper cubic holonomy. |
| RC-4 | [V] Resolved | The selected metadata and Paper 2 distinguish Frank–Kasper Parts I and II. The Dutour Sikirić et al. comparison records orientability, no self-adjacency, permitted repeated adjacency and their qualified completeness up to the reduced-domain bound. The sole A15 observation is restricted to the catalog. [Frank–Kasper I](https://api.crossref.org/works/10.1107/S0365110X58000487) · [Frank–Kasper II](https://journals.iucr.org/paper?buy=yes&cnor=a02569) · [Dutour Sikirić et al., §4](https://micheldeza.altervista.org/tomyaccount/SpaceFullJCr.pdf#page=7) |
| RC-5 | [V] Resolved | Remark 3.3 evaluates the integer powers of X, Y and Z on the chosen aligned root, then the local word on the translated dart. `A15UniversalCoverTheorem.lean:2066–2078` has that order. `A15PhaseOK` at lines 953–964 gives prototype automorphism and phase compatibility. Existence of a compatible root is proved separately near lines 2862–2903. |

## Seven ordered passes

| Pass | Result | Evidence inspected |
|:--|:--|:--|
| Classification | Neutral | All eight codes in metadata order cover discrete geometry, tilings, polyhedra, covering spaces or formal verification. |
| Metadata | Failure | Human authorship and maintenance, the AI role, proof provenance, scope and local pin were checked. The release checklist overstates the editorial outcome. The public branch and commit are pending and the manuscript labels them accordingly. |
| Statement alignment | Neutral | All seven declarations were matched to the Challenge, metadata, README and companion statements. The root, predicates, finiteness and nonemptiness have the specified roles. |
| Definition fidelity | Neutral | Typed charts and independently checked array domains exclude fallback values where the selected theorems use the operations. The core-only specification has high trust. |
| Literature and notability | Neutral | The two-predicate local-to-global implication, exact incidence count and concrete sharpness witness support a specialist article or note for researchers in combinatorial tilings and Frank–Kasper cellular topology. |
| Proof account | Neutral | Local forcing, explicit prototype and gluing checks, phase-aligned construction, rewrite soundness, root uniqueness and the finite sharpness witness match the proof implementation. |
| Synthesis | Revision required | Correct the selected-project release status and cite the actual review record at the pinned revision. |

The mechanical report records acceptance by Lean default, Lean paranoid, lean4lean, NanoDa, con-leche and con-ron, with `propext`, `Classical.choice` and `Quot.sound` for each compared proof. It records macOS execution with Bubblewrap disabled. This re-review inspected the sources and verified the report hashes without rerunning the six checkers. The Challenge theorem placeholders are distinct from the proved Solution declarations.

| Compared declaration in `KelvinA15.A15UC` | Independent trace |
|:--|:--|
| `CellCompleteFoam.unconditional_finite_a15_stoichiometry` | The antipodal screw and local slot checks force 20 facing darts per Z14. The face-gluing involution matches them to 60 per Z12. The integer equality also holds for the empty model. |
| `unique_hex_waist_belt_p2` | Both predicates and a hex dart give three rotated representatives. The distance-three waist relation and the excluded adjacent-hexagon pair restrict the local word, then the finite belt test finishes the claim. |
| `a15Inf_is_valid_model_p2` | The bridge gives an explicit model and the exact type and raw-array gluing equalities. |
| `a15Inf_isolated_and_meridional_p2` | The bridge rewrites any model with those exact equalities to the checked model and transports both predicates. |
| `every_nonempty_connected_model_covered_by_a15Inf_p2` | A cell witness yields a Z14 and a compatible phase. The translated-root construction and finite certificates prove commutation. The word reachability proof uses dart connectivity for global surjectivity and the local automorphism proof gives chart bijectivity. |
| `a15Inf_covering_hom_unique_p2` | Evaluation of source words from the canonical root determines both homomorphisms on every dart. |
| `meridional_waist_sharpness_counterexample` | Independent parsing of the 576-entry table checked connectivity, gluing and edge cycles, the equatorial violation, zero self-contact and two face orbits for each of the 56 ordered distinct pairs. The witness's integral homology and tetrahedral-link evidence come from the separate V5A audit. |

Independent checks on the A15 table also covered all 552 destinations and reciprocal lattice shifts, exact prototype domains, orientation reversal and the translated edge-cycle identity. The `Fin` bounds and array lengths exclude out-of-range default reads. The face-orbit check enumerated the fourteen Z14 face cycles and confirmed that the gluing reverses each cycle to one target cycle. The selected subproject uses core Lean and an empty Lake dependency manifest.

## Requested change

Update the selected A15 release checklist and associated submission material to report the local Stage A pass and the actual Stage B outcome for the pinned source. [Release checklist](../../paper2/release/PUBLICATION_CHECKLIST.md)

## Validation

The supplied validator returned exit code `2` with the following output. This is a valid review artifact with a closed editorial gate.

```json
{
  "valid": true,
  "outcome": "revision_required",
  "gate_pass": false,
  "errors": [],
  "warnings": []
}
```

The pinned policy checkout uses `schemas/review.schema.json` for the editorial report. Its Draft 2020-12 validation, with URI and date-time checks, also passed. The synthesis copies the single material finding into the editorial warnings without duplication.
