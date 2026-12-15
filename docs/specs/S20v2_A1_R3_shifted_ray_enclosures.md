# S20v2 Amendment A1, R3 — Shifted-ray enclosures

Registered 2026-12-13 KST before any R3 implementation or evaluation. Parent registration 4945a5e. The original A1 specification and the amendment log through R2 remain sealed. Every prior verdict stands. R3 inherits G1–G9 and the five R2 checks without changing the hypotheses, definitions, quantifiers, norm, tolerances, or waiver set.

## Question and evidence

Can the complete shifted-ray angle and incidence enclosures certify the same fixed theorem? This is deductive verification on the existing instance. There is no holdout or empirical selection. This is one candidate after the original A1, R1 and R2 attempts. Report all attempts, including stopped runs and changes in check counts. Budget for the full forward computation and a separate archive reproduction, several hours each.

[V] Source inspection at 2026-12-12 22:55–22:58 UTC. In the R2 surrogate certifier the Taylor tables for the Cartesian gradient stop at order three. The fourth term for a mode of order u and a displacement of order u has radial power (u − 5) + 4u. The charge at line 2799 uses 5u − 4. For 1.644 < u < 1.645 the former power is below 3.50. [L] A diagnostic reported nonzero sheet components. The three-sheet sum enclosed zero without an exact cancellation proof. The R2 documentation check stopped. The R2 chain status does not establish G8 or the corresponding G9 statement. No conclusion about the actual theorem constants follows from this diagnostic.

## SHA-256 inputs and baseline

- A1 original: `71736f32964aeb93ab5ffe99d882e99d1ab3f814796e92f37fb8377656241976`.
- Amendment log through R2: `2ba966d82376a4350095d086c1c7cc67faa0f9e738830d6aa493c3042986d3eb`.
- Pinned ltps: `125e3d00f9d538130d64cc82c8c6e0a91c853b086877540d34088dddf31aa2ee`.
- Pinned surrogate: `939d10af763d04fef49ff9c1b53ee2f033e8602c091069dff6e02dd1dc6375b4`.
- Approved manuscript lines 69–90: `9d1c5be9ba1ed10d1dc28f312241a415354fc71d34106d92e8966459cc7068b9`.
- R2 verification archive: `69c7e6ef184e7a5014e4a2a3d3b92d021baacde8889ae643147ce72c5fad462b`.
- R2 surrogate certifier: `4fd3e5737f5841d98a49128d90d944ab17c0d17e05fa3d7285645c221960ceca`.
- R2 exact expansion check: `3afcd80c131cce2fba484ab59b427dbdacea50744ae422a70aecebaf096ce456`.
- R2 macro file: `8e33412ce650372a6b964d89b2e817aab295d65fe60d72c312208bcec3aec02c`.

## Method and mandatory checks

1. Retain the Taylor polynomial through order four for w and both components of its gradient on every incident sheet. Keep final cuts 4.55 and 3.55. Use intermediate power and cross-product cuts at least four above the final cuts and prove the corresponding lower bounds for every table exponent. Account for every omitted pair. Verify the leading fourth-order component by direct contraction of the fifth derivatives with four leading displacements divided by 4!, separately from the truncated multiplication path. Check all representatives and components, including zero cases. Compare against a higher intermediate cut. Do not rely on numerical cancellation.
2. Bound the order-five remainder of the gradient by sixth derivatives of w on the entire shifted Taylor segment. Verify the radial power 6u − 6 for the leading mode and the incidence analogue 6u − 5, with all log, angular, frequency and chart factors. Prove the weights for both components, all incident sheets, and the normalized angle map. Establish the complex domain, majorants, smallness and Lipschitz assumptions by explicit inequalities and executable interval checks. Include the high modes, normal-series remainder, symmetry coverage, fixed point, arclength change, displacement and real and complex consumers through the weighted integrals. No division by a power of the outer radius may conceal a divergence at zero.
3. Update the exact expansion and source verification. Require controls detecting an omitted fourth gradient order, an insufficient intermediate cut, and an invalid radial remainder power. Retain all previous controls. Require a complete source-located G8 table of every truncating call and its bound or proof of absence, including the ray path and both interior paths.
4. Regenerate the witness, identity, eight stages, dependent pins, proofs, manuscript, figures, macro history through R3 and release assets. Require exact checks without substitution and safe directional rounding. Distinguish the interval shift used for matrix assembly from diagnostics based on rounded output. Verify current and historical digest disclosures.
5. Require deterministic double builds including PDF under a documented fixed epoch, archive hygiene, and full cold reproduction with no non-timing discrepancies. Retain and verify all six reversible E1 transformations against sealed originals. After that verification, apply a separate privacy projection only to non-scientific local metadata in the S22 and S23 export copies. Verify the projection against the originals locally, pin both forms, and label the export and its limits on reconstruction. Do not distribute private restoration information. No scientific text or historical input pin may change in a specification.

All G1–G9 and these checks are required. Any failed inequality, missing justification or inconsistent printed bound blocks acceptance. Stop and record unresolved failures before changing the method or scope. All R3 outcomes remain pending.
