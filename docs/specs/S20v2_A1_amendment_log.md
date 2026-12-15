# S20v2 Amendment A1 — Amendment Log

This log records post-registration corrections to `S20v2_A1_exact_subthreshold_corner_basis_amendment.md` (sealed and committed before any A1 code was written). The sealed text is not edited; every entry below supersedes it only where stated. Earlier verdicts stand as recorded.

## E1 — Erratum: interval precision (2026-12-11, after cold L3 final-audit round 1)

- The sealed spec (Section 2) and several project documents describe the interval layer as "166-bit `mpmath.iv`". All verifiers set `mp.iv.dps = 50`, which under mpmath 1.3.0 gives `mp.iv.prec == 169`. The correct statement is **169-bit (`mp.iv.dps = 50`)**. The actual precision is higher than stated, so no bound is affected; the statement is corrected wherever it appears in the manuscript, the supplement, metadata, verifier text and certificate field names.

## R1 — Remediation round 1 (pre-registered 2026-12-11, before any remediation code)

Trigger: cold L3 final audit round 1 returned `FAIL (0 P0 / 0 P1 / 4 P2)` with notes N1–N5 (archived out-of-band). Scope of this round:

1. **P2-1** (precision statement) — erratum E1, applied everywhere.
2. **P2-2** (superseded-certificate disclosure) — disclose every stale pre-A1 digest recorded by the superseded certificates (Gate 20A-2A `1d4444f4…accf` and supplement `d7395478…7ea4`) and the historical pins in the pre-registered specs S20v3, S20v4 and S21_stage0.
3. **P2-3** — correct the stale input-certificate name in the docstring of `s21_gate20a2c_certify_contraction.py`.
4. **P2-4** — correct the parenthetical on sector convexity in Lemma 8.1 Step 3 (P-, Y- and T-charts).
5. **N1, N2, N3** — state the L² quadrature assembly of `K_{3,hom,top}` with four-digit components; cite the correct step and constant in Lemma 8.1 Step 3; remove the stray "×" in Figure 2(b).
6. **N4** (corner-cap ray model truncation) — make the corner-cap certificate independent of any interpretation of the ray shift: every series term discarded inside the corner-cap boundary-residual evaluation (power products of the ray shift inside the Taylor re-expansion) must either enter the certified tail bounds or be proved absent, and the role of the ray shift (exact fixed point versus the explicit truncated iterate used as the defining parametrization) must be stated in the manuscript and shown consistent with every other component of the pipeline; if any component assumes the exact fixed point, the fixed-point defect must be bounded and included as well.

### Gates for round R1 (all must PASS; no tolerance may be loosened)

- **G1–G7** of the sealed spec continue to apply to the regenerated chain.
- **G8 (no discarded terms):** in `certify_corner_caps_mpiv` and every helper it calls on the corner-cap residual path, no series term is discarded without being bounded in the certificate; a grep-level table lists every truncating call on that path and how its tail is accounted.
- **G9 (statement consistency):** no remaining "166-bit" statement for `mp.iv.dps = 50` anywhere in shipped files except this log's quotation of the erratum; the superseded-digest disclosure is complete; all theorem margins printed in the manuscript still hold, and every changed SSOT macro is listed with old and new values.

## E1 implementation decision — 2026-12-12, before the R1 archive check

- **E1.1 [V]** (2026-12-12 10:44 UTC, mpmath 1.3.0 in the reproduction environment). Setting `mp.iv.dps = 50` returned `mp.iv.prec == 169`. This corrects the reported bit count. The arithmetic setting stays fixed.
- **E1.2 [V]** (2026-12-12 10:45 UTC, archive selection and source documents at `def9d25`). Six historical specifications selected for the verification archive contain the old label. The three proof documents are current exposition. The S22 and S23 verifiers pin the proof inputs they consume.
- **Decision based on E1.1 and E1.2.** Apply E1 to all three proof documents and refresh their dependent pins before verification. Preserve the pre-registered source files byte for byte. At the same archive paths, distribute clearly labelled E1 reading copies of the six specifications below. Identify the original by SHA-256 and point to this log in a separate header. In the body, change only the three precision digits immediately before the case-insensitive bit suffix, preserving case and all historical digest pins. Removing the header and reversing those digit substitutions must recover the original SHA-256. Document the distinction in the reproduction guide.
- G9 covers every shipped file, including the reading copies. Its sole quotation exception remains as registered. No new waiver, altered hypothesis, numerical tolerance, or change to an earlier verdict is involved. This implements the existing editorial correction within R1 (I3.e, I4.b, I4.d). The R1 archive check remains pending.

| Specification | Original SHA-256 | E1 substitutions |
| --- | --- | ---: |
| S20v2 A1 | `71736f32964aeb93ab5ffe99d882e99d1ab3f814796e92f37fb8377656241976` | 1 |
| S20v3 | `061d6180e138ce5faddae8dfa87a2ccb30b22ed8e682dc47a7efb1df4b7f97fa` | 1 |
| S20v4 | `058953485cb30c5ac1f4edfa7749584cc21972871e8e6aafc80e428cbddfd533` | 7 |
| S21 stage 0 | `4253645d644258bc50279c0ee4ef2adca209d2160e62d874f1ea7618e7dcfbf8` | 2 |
| S22 | `6205ed84e04c235e480246e7db424fe7e953f88e1dd4e75f96d48d8f06ffef87` | 2 |
| S23 | `47083866d206005b37e16b57cf260c35be8403c32d9882f9a64c3edc20c5b794` | 6 |

## R2 — Interior residual enclosures (2026-12-13 KST, registered before R2 implementation and evaluation)

**Reason and scope.** [L] Cold review of R1 returned FAIL (0 P0 / 1 P1 / 2 P2). The archived computation reproduced, but G8 and G9 failed. Neither that replay nor diagnostic substitutions certify the printed bounds. Both earlier review verdicts stand. R2 asks whether complete corner residual bounds support the same theorem under the existing criteria. This is a deductive re-certification of the fixed instance. There are no empirical splits or new waivers. The hypotheses, definitions, quantifiers, precision, tolerances and all G1–G9 requirements remain fixed. Record one R2 candidate, all attempts and failures, and every change to a stated numerical conclusion. Budget for a full forward chain and a separate archive reproduction (several hours each). No result may be inferred from a timeout.

**Baseline.** [V] At 2026-12-12 18:34 UTC the R1 candidate manifest had SHA-256 `69ffbd982fe4b3bb01b1936f2f5a7565c98e842aac93de377d9a13f7b9fcfce1`. The R1 surrogate and inverse scripts had digests `58876e54370950b02276e66702a289b11bfd96f05871db2edd79ae599a93686c` and `90b85522afcd2b5168a72a9744ee04811fdbf997988160b1dc114a863c5833b7`. The R1 macro file had digest `bc65e05058ef1883610c0cb771a0672df4a0e923401a380f72ec0111c52416f5`. Keep the sealed A1 inputs `125e3d00f9d538130d64cc82c8c6e0a91c853b086877540d34088dddf31aa2ee` and `939d10af763d04fef49ff9c1b53ee2f033e8602c091069dff6e02dd1dc6375b4`, the E1 reading-copy rule, and the approved title and abstract (lines 69–90, SHA-256 `9d1c5be9ba1ed10d1dc28f312241a415354fc71d34106d92e8966459cc7068b9`).

**Required checks.**

1. [V] In the R1 real sector and complex polydisk, the retained numerator uses a coefficient of −2 on the mixed product. The second truncation charges its unscaled discarded products once. Cover the absolute multiplicities of all products in both paths, including at least twice the mixed tail and at least 3|d|/8 times the tail of the squared retained gradient energy, where d denotes the pressure coefficient. Cross-check the actual source and arithmetic in the expansion-identity verification. Negative controls must detect loss of the mixed multiplicity in either path.
2. With retained gradient energy G and discarded part E, cover the polynomial difference d((3/2 + 3G/4)E + 3E²/8) on each domain, separately from the Taylor remainder at G + E, or establish equivalent joint coverage. Prove any zero contribution. Check loss of this coverage with a negative control. Justify every smallness premise by interval bounds, including the actual retained and omitted inputs to any Lipschitz estimate. Use outward absolute bounds over whole intervals.
3. Verify derivative and chart factors for every retained and discarded contribution, including high modes, angular and logarithmic powers, nonlinear remainders, radius weights and area change. Replace unsupported estimates with proved majorants. Require executable interval checks of numerical premises and document the inequalities they enforce. Keep the norm and acceptance thresholds fixed.
4. Regenerate the witness, exact identity and all eight certification stages from the fixed inputs in dependency order. Require every original assertion, strict inclusion, margin and pin check. No substituted output or disabled check qualifies. Synchronize proofs, manuscript, figures, macros and digest disclosures with the new certificates using directed bounds. Ship a G8 table locating each truncation, weight and enclosure in both paths and a G9 list of every macro change, addition or removal for pre-R1 to R1 and R1 to R2. Clearly distinguish historical values. Verify both tables against the final files.
5. Require G1–G9, two deterministic release builds, archive hygiene and a fresh cold review including full reproduction from the archives with zero non-timing discrepancies. Any failed inequality or missing justification blocks acceptance. Report every failed or unresolved check and stop for review before any further change of method or scope. All R2 outcomes are pending at registration.
