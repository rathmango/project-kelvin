> **E1 READING COPY — not the pre-registered source file.** This file is distributed in the verification archive at the path of the pre-registered specification `docs/specs/S20v2_A1_exact_subthreshold_corner_basis_amendment.md`, whose original bytes have SHA-256 `71736f32964aeb93ab5ffe99d882e99d1ab3f814796e92f37fb8377656241976` and are preserved unmodified in the project repository. Following erratum E1 and the "E1 implementation decision" of `docs/specs/S20v2_A1_amendment_log.md`, the interval-precision label was corrected at 1 place(s) in the body below: only the three digits immediately before the "-bit" suffix were replaced (new value 169, the significand precision `mp.iv.prec` given by `mp.iv.dps = 50`; the superseded value is the one quoted in erratum E1 of that log). Every other byte of the body, including every historical SHA-256 pin, is unchanged, so line numbers of the original are shifted by four here. Deleting this header (four lines, through the blank line after the end marker) and restoring the superseded digits at those 1 place(s) reproduces the original file bit for bit; `paper3/scripts/build_release_packages.py --check-e1` verifies this.

<!-- END OF E1 READING-COPY HEADER -->

# S20v2 Amendment A1 — Exact Algebraic Sub-Threshold Corner Basis (P0 Closure)

- Status: PRE-REGISTERED (written and committed before any remediation code or re-certification run).
- Date: 2026-12-11
- Parent specs: `S20v2_certified_curved_a15_twonorm_graded_theorem.md` (Gate 20a2a), and every downstream spec whose certificate consumes the Gate 20a2a surrogate (S20v4 supplement, S21 Gates 20a2b / 20a2c / 20b, S21 Stage 0, S22 Stage 1, S23 Stages 2–3).
- Reason for amendment (I4.b): an external audit reported a soundness defect in the definition of the corner-cap surrogate. Earlier verdicts stand as recorded; this amendment supersedes them only for the corner-cap sub-threshold coefficients.

## 1. Defect statement (evidence tag `[L]` until reproduced under G1)

`structures/certificates/s20v2_a15_rect48_y3reg_ltps.json` stores the corner-cap expansion coefficients with exponents `nu <= 2.75` (`nu2 = pi/arccos(-1/3)`, `2`, `nu3 = 2 nu2 - 1`, `nu2 + 1`) as finite dyadic quad-double numbers. The exact eigenmode ratios at these orders are irrational, so the literal dyadic surrogate has a nonzero three-sector boundary residual at order `nu3 < gamma = 2.75` (reported: `-3.4484e-68` on the `16i` ray `e8`, exact rational arithmetic). Any nonzero `O(r^{nu3})` residual makes the weighted Kondratiev `V_{2.75}` residual integral `int_0^R r^{2(nu3 - 2.75) - 1} dr` diverge. The current certifier replaces only the `nu = 2` coefficients by exact values and masks the remaining sub-threshold residuals with `assert |v| < 1e-44` followed by `continue`.

## 2. Amended surrogate definition

On each corner cap, the certified surrogate is
`w_f^exact = w_{f,sub}^exact + w_{f,>2.75}`,
where `w_{f,>2.75}` is the exact finite dyadic sum of the `ltps.json` terms with `nu > 2.75` (unchanged), and `w_{f,sub}^exact` is defined exactly from the pinned jet scalars in `s20v2_a15_rect48_y3reg_surrogate.json["jet_qd4_hex"]`:

1. `nu2` mode: exact harmonic `E`-mode `c_{v,nu2} b_f sin(nu2 theta)` with exact integer sector signs.
2. `nu = 2`: exact `-(Delta p_f / 4) r^2`.
3. `nu3`: `c_{v,nu3} phi_hom(theta) + c_{v,nu2}^2 phi_quad(theta)`, with `phi_hom` the exact closed-form kernel vector of `M(nu3)` (surds in `sqrt 2, sqrt 3, sqrt 6`) and `phi_quad` the unique solution in `(ker M(nu3))^perp` of `M(nu3) x = -rhs_quad` (range condition certified by symmetry / interval projection onto `ker M(nu3)^T`).
4. `nu2 + 1`: the unique solution of the nonsingular system `M(nu2 + 1) x = -rhs_bilin`.

Existence and uniqueness of every non-closed-form coefficient vector is certified by a verified interval linear-system enclosure (Krawczyk / Rump, strict-inclusion test) in 169-bit `mpmath.iv`. The sub-threshold residuals vanish because of this exact definition, not because of a floating-point threshold. The input data files (`ltps.json`, `surrogate.json`) are NOT modified; their SHA-256 pins stay unchanged.

## 3. Pre-registered gates (PASS requires all; any failure = KILL of this attempt, reported honestly; no tolerance may be loosened after results, I4.d)

- **G1 (pre-fix witness):** reproduce, in exact rational arithmetic on the unmodified inputs, the nonzero `nu3` boundary residual on `16i` ray `e8` and record its exact value. A zero result is reported as a contradiction of the defect statement and escalated before any further step.
- **G2 (exact basis):** for every orbit / sector / sub-threshold exponent, an enclosure `X_exact` is produced; every Krawczyk test passes with strict inclusion; the `nu3` range condition holds (`0` contained in the projection onto `ker M(nu3)^T`); the closed-form `phi_hom` satisfies `0 in M(nu3) phi_hom`; and `|v_json - X_exact| < 1e-48` for every replaced coefficient (cross-check only).
- **G3 (no masking):** in the corner-cap certifier, every sub-threshold residual coefficient interval `v` satisfies `v.a <= 0 <= v.b` AND `iv_abs_ub(v) < 1e-44`; no sub-threshold term is skipped without both conditions.
- **G4 (propagation):** zero raw `ltps.json` coefficients with `nu <= 2.75` reach any Python `mp.iv` or C99 `dd_iv` evaluator reachable from the eight shipped verifiers (`s20v2_gate20a2a_certify_surrogate.py`, `s20v4_gate20a2a_supplement.py`, `s21_gate20a2b_certify_inverse.py`, `s21_gate20a2c_certify_contraction.py`, `s21_gate20b_certify_stability.py`, `s21_stage0_verify.py`, `s22_stage1_verify.py`, `s23_stage2_3_verify.py`) or any module they import; every `dd_iv` coefficient handed to C carries an outward-rounded radius that the C evaluator honours.
- **G5 (re-certification):** all eight verifiers PASS with every check reported; any change in a check count is listed with its reason; all downstream SHA-256 pins are updated; `paper3/scripts/reproduce_all.sh --all` reproduces the full chain bit-for-bit.
- **G6 (release):** SSOT macro regeneration with every macro shift listed; figures regenerated with Figure 3(a) clearance visually confirmed at 300 DPI; `build_release_packages.py` exits 0 with 0 LaTeX warnings, 0 overfull boxes, deterministic double build, passing smoke tests, and no `.so` / `__pycache__` in archives.
- **G7 (frozen items):** Title and Abstract in `paper3/main.tex` byte-identical; `ltps.json` SHA-256 `125e3d00f9d538130d64cc82c8c6e0a91c853b086877540d34088dddf31aa2ee` and `surrogate.json` SHA-256 `939d10af763d04fef49ff9c1b53ee2f033e8602c091069dff6e02dd1dc6375b4` unchanged.

## 4. Verification

Execution results are `[L-PROBE]` until a fresh, unexposed cold L3 verifier independently reproduces the pipeline and audits the exact basis construction; release remains on hold until L3 returns `PASS (0 P0 / 0 P1 / 0 P2)` and the human gate is cleared.
