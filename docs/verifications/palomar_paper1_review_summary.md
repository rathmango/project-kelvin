# Paper 1 Palomar editorial review

**Outcome `revision_required`.** The local Stage B validator returned exit code `2` with no contract errors. Stage A records six checker acceptances. The release gate remains blocked by the editorial findings below.

The review used Paper 1 source at `58ef9d566c517eaab2d6537868a04c96e65ee949`, `comparator.json`, and PalomarPolicy `4edd8c6c26840049501177ee876baa45d4cb998b`. The Stage A report comes from a dirty local checkout and records that Bubblewrap was disabled. The reviewed Paper 1 Lakefile was taken from the source commit and matches the recorded digest. [Stage A mechanical report](palomar_paper1_mechanical.json) · [Combined Stage B review](palomar_paper1_review.json)

| Pass | Result |
| --- | --- |
| Classification | Reviewed all eight submitted codes in metadata order. |
| Metadata and provenance | Correct the checker accounting and the scope of V4A's audit. |
| Statement alignment | State the separate pentagon premise for the sharper bound. |
| Definition fidelity | Correct the description of the abstract incidence record. |
| Literature and notability | Attribute the overlapping topology and local matching argument to the earlier dissertation. |
| Proof account | Compared the informal proof architecture against the imported Solution proofs for all selected declarations. |
| Synthesis | Release requires the corrections below. |

## Required changes

1. Report six accepting checkers in total, comprising Lean's default and paranoid checkers plus four independent reimplementations. The current automation note counts six in addition to Lean. [Metadata](../../formalization.yaml#L203) · [Stage A report](palomar_paper1_mechanical.json)
2. Separate V4A's earlier audit from the later derived pentagon-cap theorem. V4A documented the missing derivation. Attribute the later result to its recorded mechanical verification and cite any independent follow-up audit that actually covers it. [Review notes](../../formalization.yaml#L238) · [V4A audit](V4A_cycle3a_audit.md#L290) · [Manuscript](../../paper/main.tex#L398)
3. State `e13_14_pent ≥ 2 × n13` in the sharper pentagon theorem's README entry. The separate condition `e13_13_hex = 0` is insufficient. A Lean-checked accounting record with `n12 = 4`, `n13 = n14 = 2` and no Z13–Z13 hexagonal faces makes the sharper inequality read `48 ≤ 44`. [README theorem table](../../README.md#L50) · [Challenge statements](../../Challenge.lean#L572)
4. Describe `PureCellSimpleFoam` as abstract incidence data with assumed compatibility fields. A Lean-checked record with two Z13 indices and distinct quad partners permits each index to be its own equatorial and pentagonal neighbor. State the scope of the geometric realization and extraction claims accordingly. [Incidence definition](../../Challenge.lean#L486)
5. Cite Gabbrielli's 2009 dissertation, section 4.2, pages 37–39, as a substantive antecedent. It gives the single `[1‑10‑2]` topology and analyzes the aligned and quarter-turn Z13 pairs and their adjacent slots. Update the structured source relationship and distinguish this prior work from the submitted Lean computation and restricted-alphabet deductions. [Metadata sources](../../formalization.yaml#L39) · [Gabbrielli dissertation](https://purehost.bath.ac.uk/ws/portalfiles/portal/187956347/UnivBath_PhD_2009_R_Gabbrielli.pdf#page=50)
