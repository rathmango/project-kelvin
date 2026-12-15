#!/usr/bin/env python3
"""
Spec S20v2 Amendment A1, amendment log rounds R2 and R3 (Spec S20v2 A1 R3): generator and checker of
the two supplement documents

    paper3/supplement/A1_R2_INTERIOR_ACCOUNTING.md
    paper3/supplement/A1_R3_RAY_ACCOUNTING.md

The first carries (i) the Gate G8 table of the interior residual accounting on both tail paths (real
sector of Gate 20A-2A, complex polydisk of Gate 20A-2B): every truncating call, every charge, its
weight, the executable premise that justifies it, each with its location in the shipped source
files, and the per-sector numbers recorded in the shipped certificates; and (ii) the Gate G9 lists
of every change, addition and removal of an SSOT macro from the pre-R1 generation to R1, from R1 to
R2 and from R2 to the shipped generation (R3).

The second (round R3) carries the Gate G8 table of the shifted-ray path of Gate 20A-2A: the
truncating helpers, every truncating call of the ray block, the fourth-order cross-checks, the
remainders, the executable premises and the consumers of the ray bounds, with the numbers recorded
in the shipped certificates; and the completeness check of the tables of BOTH documents against the
source: every call of a truncating routine in the scripts of the certification chain must be the
location of a row.

The documents are pure functions of shipped files:
    experiments/scripts/s20v2_gate20a2a_certify_surrogate.py      (source locations)
    experiments/scripts/s21_gate20a2b_certify_inverse.py          (source locations)
    experiments/scripts/s20v4_gate20a2a_supplement.py             (source locations of a consumer)
    the other scripts of the certification chain                  (scanned for call sites)
    experiments/results/S20v2_gate20a2a_surrogate_certificate.json  (per-sector and per-ray accounting)
    experiments/results/S21_gate20a2b_inverse_certificate.json      (per-sector accounting, complex polydisk)
    experiments/results/S20v2_A1_exact_expansion_identity.json      (tests and negative controls)
    paper3/generated/pub_macros.tex                                 (current macros)
    paper3/supplement/A1_macro_history.json                         (macro values of the superseded generations)

Usage:
    python3 paper3/scripts/a1_r2_accounting.py            # check: regenerate in memory, compare byte for byte
    python3 paper3/scripts/a1_r2_accounting.py --write    # rewrite the documents

Every source location is found by searching for a code fragment that must occur on exactly one
line of the file; a fragment that is missing or ambiguous is an error. Printed numbers are rounded
in the safe direction (upper bounds up, lower bounds down). Exit code 0 iff the document on disk
equals the regenerated one (check mode) and all internal cross-checks hold.
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR
from pathlib import Path

sys.dont_write_bytecode = True

PAPER3 = Path(__file__).resolve().parents[1]
ROOT = PAPER3.parent
DOC_REL = "paper3/supplement/A1_R2_INTERIOR_ACCOUNTING.md"
DOC_RAY_REL = "paper3/supplement/A1_R3_RAY_ACCOUNTING.md"
HISTORY_REL = "paper3/supplement/A1_macro_history.json"
SRC_A = "experiments/scripts/s20v2_gate20a2a_certify_surrogate.py"
SRC_B = "experiments/scripts/s21_gate20a2b_certify_inverse.py"
SRC_D = "experiments/scripts/s20v4_gate20a2a_supplement.py"
SRC_F = "experiments/scripts/s21_gate20b_certify_stability.py"
CERT_A = "experiments/results/S20v2_gate20a2a_surrogate_certificate.json"
CERT_B = "experiments/results/S21_gate20a2b_inverse_certificate.json"
CERT_ID = "experiments/results/S20v2_A1_exact_expansion_identity.json"
MACROS_REL = "paper3/generated/pub_macros.tex"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sci(x, direction: str, sig: int = 4) -> str:
    """Scientific rendering of a non-negative float with `sig` significant digits, rounded up
    (direction 'up', upper bounds) or down (direction 'dn', lower bounds)."""
    d = D(repr(float(x)))
    assert d >= 0
    if d == 0:
        return "0"
    q = D(1).scaleb(d.adjusted() - (sig - 1))
    m = d.quantize(q, rounding=ROUND_CEILING if direction == "up" else ROUND_FLOOR)
    return f"{m:.{sig - 1}e}"


def load_macros(text: str) -> dict:
    out = {}
    for line in text.splitlines():
        m = re.match(r"\\newcommand\{\\(\w+)\}\{(.*)\}\s*$", line)
        if m:
            assert m.group(1) not in out, f"duplicate macro {m.group(1)}"
            out[m.group(1)] = m.group(2)
    return out


class Source:
    """A shipped source file with unique-fragment line lookup."""

    def __init__(self, rel: str):
        self.rel = rel
        self.lines = (ROOT / rel).read_text(encoding="utf-8").splitlines()

    def find(self, fragment: str, occurrence: int = 1, total: int = 1) -> int:
        """Line of the fragment. By default the fragment must occur on exactly one line; a fragment that
        legitimately occurs on `total` lines is addressed by its `occurrence` (1-based), and the number
        of lines is still checked."""
        hits = [i + 1 for i, ln in enumerate(self.lines) if fragment in ln]
        if len(hits) != total:
            raise RuntimeError(f"{self.rel}: fragment occurs on {len(hits)} lines (must be exactly {total}): {fragment!r}")
        return hits[occurrence - 1]


# ----------------------------------------------------------------------------------------------
# Gate G8 rows.  (id, file key, code fragment, what is truncated / bounded, accounting)
# ----------------------------------------------------------------------------------------------
ROWS_SHARED = [
    ("S1", "A", "def ltps_mul_trunc(g: dict, a: dict, b: dict, nu_cap: float, with_modes: bool = False) -> tuple[dict, list]:",
     "truncating product of two series: pairs with exponent > `nu_cap` are not expanded",
     "every such pair is emitted once in the returned `tail` list (rows S2, S7-S13); nothing else is dropped"),
    ("S2", "A", "tail.append((na, nb, p, q, iv_abs_ub(prod), m_sum))",
     "one discarded pair `v1 v2 r^nu (ln r)^p theta^q trig(m1 theta) trig(m2 theta)`",
     "recorded with an upper bound of `|v1 v2|` over the whole interval and an upper bound of `|m1| + |m2|`"),
    ("S3", "A", 'assert (ma, mb) == (0, 0), f"non-integer-zero frequency treated as zero: {(ma, mb)}"',
     "`sin(0 theta)` terms of kept products",
     "identically zero; the zero frequency is asserted to be the exact integer pair (0, 0)"),
    ("S4", "A", 'assert not (t1 or t2 or t3 or t4), "ltps_dx_dy: unexpected truncation"',
     "the four products inside the Cartesian differentiation",
     "asserted to discard nothing"),
    ("S5", "A", "def cap_pde_numerator_enclosure(g: dict, w_lo: dict, w_hi: dict, dp_f, R_dom, h_dom,",
     "shared interior routine (called once by each tail path, rows R4 and C6)",
     "returns `C_pde`, `C_sub` with `|N(w)| <= C_pde |r|^2.50 + C_sub |r|^0.90` on the domain"),
    ("S6", "A", "d_abs = mp.iv.mpf(iv_abs_ub(dp_f))",
     "pressure coefficient `d` (may be negative)",
     "`|d|` is the outward absolute bound over the whole interval; used in every pressure charge"),
    ("S7", "A", "wx2, t_wx2 = ltps_mul_trunc(g, wx, wx, PDE_CUT + 1.0, with_modes=True)",
     "`w_x^2 = wx2 + tau_xx`, cap 3.55",
     "`tau_xx` charged in D (row S23, weight `CAP_W_HESS`) and in E (row S25, weight `CAP_W_PRESS |d|`)"),
    ("S8", "A", "wy2, t_wy2 = ltps_mul_trunc(g, wy, wy, PDE_CUT + 1.0, with_modes=True)",
     "`w_y^2 = wy2 + tau_yy`, cap 3.55",
     "`tau_yy` charged in D (row S23) and in E (row S25)"),
    ("S9", "A", "wxwy, t_wxwy = ltps_mul_trunc(g, wx, wy, PDE_CUT + 1.0, with_modes=True)",
     "`w_x w_y = wxwy + tau_xy`, cap 3.55",
     "`tau_xy` charged in D (row S23); it does not enter the pressure term"),
    ("S10", "A", "g2_sq, t_g2sq = ltps_mul_trunc(g, g2, g2, PDE_CUT, with_modes=True)",
     "`G^2 = g2_sq + T_G`, `G = wx2 + wy2`, cap 2.55",
     "`(3/8) d T_G` charged in C (row S22) with weight `CAP_W_TG >= 3 |d| / 8` (premise, row S21)"),
    ("S11", "A", "p1, tp1 = ltps_mul_trunc(g, p_wy, wxx, PDE_CUT, with_modes=True)",
     "`(1 + wy2) w_xx = p1 + T_1`, cap 2.55",
     "`T_1` charged in B1 (row S18) with weight `CAP_W_T1 = 1`"),
    ("S12", "A", "p2, tp2 = ltps_mul_trunc(g, wxwy, wxy, PDE_CUT, with_modes=True)",
     "`wxwy w_xy = p2 + T_2`, cap 2.55; `N(w)` contains `-2 T_2`",
     "`2 |T_2|` charged in B2 (row S19) with weight `CAP_W_T2 = 2`"),
    ("S13", "A", "p3, tp3 = ltps_mul_trunc(g, p_wx, wyy, PDE_CUT, with_modes=True)",
     "`(1 + wx2) w_yy = p3 + T_3`, cap 2.55",
     "`T_3` charged in B3 (row S20) with weight `CAP_W_T3 = 1`"),
    ("S14", "A", "dp_ser = ltps_add(ltps_add(one_s, g2, mp.iv.mpf(1.5)), g2_sq, mp.iv.mpf(0.375))",
     "`d (1 + |grad w_lo|^2)^{3/2}` replaced by `d (1 + (3/2) G + (3/8) g2_sq)`",
     "the difference is exactly C + E + F: `(3/8) d T_G` (row S22), `d ((3/2 + (3/4) G) E + (3/8) E^2)` (row S25), `d R_3(G + E)` (row S27)"),
    ("S15", "A", 'assert v.a <= 0 <= v.b, f"Sub-threshold PDE term {key} excludes 0: {v}"',
     "retained coefficients with exponent <= 0.75",
     "identically zero for the exact basis (Gate G3): zero containment asserted here, magnitude `< 1e-44` on the next line; none is skipped"),
    ("S16", "A", "C_sub += absv * sup_r_delta_log_p(R_dom, nu_iv - ALPHA_SUB, p, c_log)",
     "retained coefficients with exponent in (0.75, 2.50)",
     "kept and charged in `C_sub |r|^0.90`; those with exponent >= 2.50 are charged in A (`C_ret`, previous branch)"),
    ("S17", "A", 'assert W_T1.a >= 1 and W_T2.a >= 2 and W_T3.a >= 1, "charged weights below the multiplicities (1, 2, 1) of N(w)"',
     "multiplicities of `T_1 - 2 T_2 + T_3`",
     "executable guard: the charged weights are at least (1, 2, 1)"),
    ("S18", "A", "C_B1 = W_T1 * S_T1", "B1: tail `T_1`", "weight `CAP_W_T1 = 1`"),
    ("S19", "A", "C_B2 = W_T2 * S_T2", "B2: mixed tail, `2 |T_2|`", "weight `CAP_W_T2 = 2`"),
    ("S20", "A", "C_B3 = W_T3 * S_T3", "B3: tail `T_3`", "weight `CAP_W_T3 = 1`"),
    ("S21", "A", 'premise("W_TG_ge_3d_over_8", mp.iv.mpf(3) * d_abs / mp.iv.mpf(8), W_TG, "3 |d| / 8 <= weight charged on T_G")',
     "premise of C", "`3 |d| / 8 <= CAP_W_TG` in interval arithmetic"),
    ("S22", "A", "C_C = W_TG * S_TG", "C: squared-energy tail `(3/8) d T_G`", "weight `CAP_W_TG = 1`"),
    ("S23", "A", "C_D = W_HESS * d2_lo * S_HESS",
     "D: Hessian part of the first-product tails, `tau_yy w_xx - 2 tau_xy w_xy + tau_xx w_yy`",
     "`(|tau_xx| + |tau_yy| + |tau_xy|) sup(|w_xx| + 2 |w_xy| + |w_yy|)` with weight `CAP_W_HESS = 2` (required: 1, asserted two lines above)"),
    ("S24", "A", 'premise("W_PRESS_ge_poly_difference_factor",',
     "premise of E", "`3/2 + (3/4) sup|G| + (3/8) sup|E| <= CAP_W_PRESS` with interval bounds of `sup|G|` (retained) and `sup|E|` (discarded)"),
    ("S25", "A", "C_E = W_PRESS * d_abs * S_PRESS",
     "E: pressure part of the first-product tails, `d ((3/2 + (3/4) G) E + (3/8) E^2)`, `E = tau_xx + tau_yy`",
     "`CAP_W_PRESS |d| (|tau_xx| + |tau_yy|)`, weight `CAP_W_PRESS = 1.51`; zero iff `d = 0` (then `|d| = 0`)"),
    ("S26", "A", 'premise("complex_gradient_energy_le_quarter", s_sup, mp.iv.mpf("0.25"),',
     "premise of F on the complex domain", "`sup |grad w_lo . grad w_lo| <= 1/4`, so that `|R_3(s)| <= |s|^3 / 12`; on the real sector `s >= 0` and `|R_3(s)| <= s^3 / 16` without a premise"),
    ("S27", "A", "C_F = d_abs * (g_sc ** 6) / rem_den * (R_dom ** ex_rem)",
     "F: cubic remainder `d R_3(G + E)`, `G + E = |grad w_lo|^2`",
     "`|d| g_sc^6 |r|^{6 (nu2 - 1)} / 16` (real) or `/ 12` (complex); the exponent `6 (nu2 - 1) > 2.50` is asserted"),
    ("S28", "A", 'premise("hi_D2_weight", iv1 + q_sq_sup, mp.iv.mpf(2 * CAP_W_HI_D2), "1 + sup|q|^2 <= 2 * CAP_W_HI_D2")',
     "premise of G (second derivatives of `w_hi`)", "`1 + sup |grad w|^2 <= 4`"),
    ("S29", "A", 'premise("hi_D1_hessian_weight", mp.iv.mpf(2) * mp.iv.sqrt(mp.iv.mpf(2)) * (R_dom ** ex_g), mp.iv.mpf(CAP_W_HI_D1_HESS),',
     "premise of G (first derivatives of `w_hi` times the Hessian of `w_lo`)", "`2 sqrt(2) R_dom^{nu2 - 1} <= 6`"),
    ("S30", "A", 'premise("hi_D1_pressure_weight", mp.iv.mpf(3) * mp.iv.sqrt(iv1 + s_sup) * g_sc * R_dom, mp.iv.mpf(CAP_W_HI_D1_PRESS),',
     "premise of G (pressure Lipschitz term; inputs: retained and omitted gradients)", "`3 sqrt(1 + sup|s|) g_sc R_dom <= 3`"),
    ("S31", "A", "C_G = mp.iv.mpf(CAP_W_HI_D2) * d2_hi_scaled \\",
     "G: high-order part `N(w) - N(w_lo)` (terms of `w` with exponent > 4.55)",
     "`4 (|K_xx| + |K_xy| + |K_yy|) + (6 g_sc d2_lo + 3 |d|) (|delta_x| + |delta_y|) |r|^{nu2 - 2}`, `delta = grad w_hi`, `K = D^2 w_hi`"),
    ("S32", "A", "C_pde = C_ret + C_B + C_C + C_D + C_E + C_F + C_G",
     "total of A-G", "`|N(w)| <= C_pde |r|^2.50 + C_sub |r|^0.90`"),
    ("S33", "A", "_tf_cache[m_ub] = ch if ch.b >= ang_fac.b else ang_fac",
     "angular factor on the complex domain",
     "a single term is charged `max(cosh(16 im_theta), cosh(|m| im_theta))`, a discarded product `max(cosh(16 im_theta), cosh((|m1| + |m2|) im_theta))`; factor 1 on the real sector"),
    ("S34", "A", "acc_add(J, j_T1, float(CAP_W_T1)); acc_add(J, j_T2, float(CAP_W_T2)); acc_add(J, j_T3, float(CAP_W_T3))",
     "first and second derivatives of the tails `T_1, T_2, T_3` (real sector)",
     "pair-by-pair product rule (`ltps_tail_jets`), same weights (1, 2, 1); all other pieces are differentiated in the lines that follow"),
    ("S35", "A", 'assert abs(j_t[0][k_t] - v_ref) <= 1e-9 * v_ref + 1e-300, f"tail jet mismatch ({t_name}) at {k_t}"',
     "consistency of the differentiated tails with the tail lists",
     "the order-0 majorants of all seven tails reproduce the `ltps_mul_trunc` tail lists (same discarded pairs)"),
    ("S36", "A", "C2, C2_sub = maj_sup_split(g, J[2], 2, R_dom)",
     "derivative majorants (real sector)",
     "`r |grad N| <= C1 r^2.50 + C1_sub r^0.90` (previous line) and `r^2 ||D^2 N||_F <= C2 r^2.50 + C2_sub r^0.90`"),
]

ROWS_REAL = [
    ("R1", "A", "w_hi = [{k: v for k, v in sec.items() if _ab_val(g, k[0], k[1]) >  NU_CUT + 1e-9} for sec in w_full]",
     "split `w = w_lo + w_hi` at exponent 4.55", "`w_hi` is bounded in G (row S31)"),
    ("R2", "A", "W_orb, edge_dev = cap_edge_deviation(g, w_full, R_sec, h_ext, TH_EXT)",
     "cap domain: the half-face is bounded by the true triple curves, not by straight rays",
     "the cap image lies in `{r <= R_sec, |theta| <= h_ext}`, `h_ext = h_th + 1e-4`; the edge deviation is asserted below the margin"),
    ("R3", "A", 'assert r_sec_req.b < R_sec.a, f"R_sec too small at {(orb, f)}: {r_sec_req} vs {R_sec}"',
     "sector radius of the face cap", "`||M|| r_face + |a| sup|w| < R_sec = 1.55 r_tiny`"),
    ("R4", "A", "enc = cap_pde_numerator_enclosure(g, w_lo[f], w_hi[f], dp6[f], R_sec, h_ext, with_jets=True)",
     "call of the shared routine on the real sector", "rows S5-S36"),
    ("R5", "A", "K_J = (1, 30, 900)",
     "derivative constants charged for `j = 0, 1, 2` (area factor 2.5 on the next line)",
     "unchanged values; proved by row R6"),
    ("R6", "A", "assert lhs[j].b <= rhs.a, \\",
     "chart, radius weights, area and derivative constants",
     "`kappa_hi^3.5 jdet <= 2.5 K_0^2`, `kappa_hi^1.5 beta^2 jdet D1^2 <= 2.5 K_1^2 C^2`, `rho_inv^0.5 beta^4 jdet D2^2 <= 2.5 K_2^2 C^2`, for the main and the sub part"),
    ("R7", "A", "cap_pde_y3_sq[fid] += base_sq * mp.iv.mpf(K_J[0] ** 2 + K_J[1] ** 2)",
     "contribution to the cap part of `Y_0^(3)` (and of `Y_0^(4)` on the next line)",
     "`2 R0^5.5 (2 h_ext) 2.5 (C_pde^2 int r^2.5 dr + C_sub^2 int r^-0.7 dr) sum_j K_j^2`"),
]

ROWS_COMPLEX = [
    ("C1", "B", "w_hi = {k: v for k, v in w_full.items() if G20A._ab_val(g, k[0], k[1]) > NU_CUT + 1e-9}",
     "split `w = w_lo + w_hi` at exponent 4.55", "`w_hi` is bounded in G (row S31)"),
    ("C2", "B", "W_orb, edge_dev = G20A.cap_edge_deviation(g, orbits_exact_iv[orb], R_real, h_ext, TH_EXT)",
     "real centres of the polydisks", "lie in `{r <= R_real, |theta| <= h_ext}` (same edge-deviation bound as row R2)"),
    ("C3", "B", 'assert (mp.iv.atan2(rho_z, mp.iv.sqrt(mp.iv.mpf(1) - rho_z ** 2)) + c_arg).b < (mp.iv.pi / mp.iv.mpf(2)).a, "angle_branch"',
     "complex polar angle", "`|Im theta| <= asinh(sh_im)`, `|theta - theta0| <= asin(sh_im)`, on the branch `|Re(theta - theta0)| < pi/2`"),
    ("C4", "B", "assert max(max_mode_ub(w_full), max_mode_ub(wx_full), max_mode_ub(wy_full)) <= G20A.CAP_MODE_UNIFORM",
     "angular frequencies of the series and of its gradient", "at most 16, so the uniform factor `cosh(16 im_theta)` bounds every trigonometric factor used outside the shared routine"),
    ("C5", "B", 'assert img_rad.b <= rho_z.a, f"polydisk_image_radius: {img_rad} vs {rho_z}"',
     "image of the polydisk under the chart", "`sqrt(2) ||M|| rho_u rho_inv / (1 - |a| sup|grad w|) <= rho_z`"),
    ("C6", "B", "enc = G20A.cap_pde_numerator_enclosure(g, w_lo, w_hi, dp_f, R_cx_max, h_th_cx,",
     "call of the shared routine on the complex domain", "rows S5-S33 with `c_log`, `im_th`, `ang_fac`"),
    ("C7", "B", 'assert ((mp.iv.mpf(1) - s_sup_cx) ** mp.iv.mpf("-1.5")).b <= inv_g32_cx.a, "denominator factor not dominated"',
     "denominator `(1 + grad w . grad w)^{3/2}` on the complex domain", "`(1 - sup|grad w . grad w|)^{-3/2}` is dominated by the factor used"),
    ("C8", "B", 'assert face_opening.b <= mp.iv.pi.a, f"Face-chart opening of the cap exceeds pi: {face_opening}"',
     "angular measure of the cap in the face chart", "at most `pi` (the value charged)"),
    ("C9", "B", "c_d3_sq = mp.iv.mpf(96) / (rho_u ** 6)",
     "Cauchy estimate of `D^3 F` on the polydisk of radius `rho_u r_face`", "`||D^3 F||_F^2 <= 96 M^2 / (rho_u r_face)^6`, weight `r_face^2.5 R0^5.5`"),
]

# Statements of the tables about neighbouring lines: (file key, fragment, line offset, fragment
# that must occur on the line at that offset).
NEIGHBOURS = [
    ("A", 'assert v.a <= 0 <= v.b, f"Sub-threshold PDE term {key} excludes 0: {v}"', +1, "assert err_v < A1_SUB_RES_TOL"),
    ("A", "C_sub += absv * sup_r_delta_log_p(R_dom, nu_iv - ALPHA_SUB, p, c_log)", -2, "C_ret += absv * sup_r_delta_log_p(R_dom, nu_iv - ALPHA_PDE, p, c_log)"),
    ("A", "C_D = W_HESS * d2_lo * S_HESS", -2, "assert W_HESS.a >= 1"),
    ("A", "C_F = d_abs * (g_sc ** 6) / rem_den * (R_dom ** ex_rem)", -7, 'assert ex_rem.a > 0, "6 (nu2 - 1) must exceed 2.50"'),
    ("A", "C2, C2_sub = maj_sup_split(g, J[2], 2, R_dom)", -1, "C1, C1_sub = maj_sup_split(g, J[1], 1, R_dom)"),
    ("A", "K_J = (1, 30, 900)", +1, 'jac_face_over_sec = mp.iv.mpf("2.5")'),
    ("A", "cap_pde_y3_sq[fid] += base_sq * mp.iv.mpf(K_J[0] ** 2 + K_J[1] ** 2)", +1,
     "cap_pde_y4_sq[fid] += base_sq * mp.iv.mpf(K_J[0] ** 2 + K_J[1] ** 2 + K_J[2] ** 2)"),
]

PIECES = [
    ("A_retained_series", "A"), ("B1_tail_T1", "B1"), ("B2_mixed_tail_2_T2", "B2"), ("B3_tail_T3", "B3"),
    ("C_squared_energy_tail", "C"), ("D_hessian_of_first_tails", "D"), ("E_pressure_of_first_tails", "E"),
    ("F_cubic_remainder", "F"), ("G_high_order_part", "G"),
]

# ----------------------------------------------------------------------------------------------
# Round R3: Gate G8 rows of the shifted-ray path.
# (id, file key, fragment or (fragment, occurrence, total), what is truncated / bounded, accounting)
# ----------------------------------------------------------------------------------------------
ROWS_RAY_HELPERS = [
    ("H1", "A", "def rs_mul_trunc(g: dict, a: dict, b: dict, nu_cap: float) -> tuple[dict, list]:",
     "truncating product of two ray series: pairs with exponent > `nu_cap` are not expanded",
     "every such pair is appended once to the returned `tail` (row H2); nothing else is dropped"),
    ("H2", "A", "tail.append((na, nb, p, iv_abs_ub(prod)))",
     "one discarded pair `v1 v2 z^nu (ln z)^p`",
     "recorded with its exponent pair, its log power and an upper bound of `|v1 v2|` over the whole interval"),
    ("H3", "A", "def ray_taylor_table(g: dict, ser: dict, th_r, max_ord: int) -> dict:",
     "Taylor table `T_ab = d_x^a d_y^b F / (a! b!)` on the ray, all `a + b <= max_ord`",
     "no truncation: exact derivative series (`ltps_dx_dy`, row S4) evaluated on the ray (`ltps_eval_ray`); "
     "only an entry that vanishes identically is left out (line `if ev:`), and `ray_taylor_eval` treats a missing entry as zero"),
    ("H4", "A", "def ray_taylor_eval(g: dict, tab: dict, dx_rs: dict, dy_rs: dict, cap: float, want_tail: bool = True,",
     "re-expansion `sum_ab T_ab dx^a dy^b` at the shifted point, final cut `cap`, intermediate cut `cap + margin`",
     "returns the exact product restricted to exponents `<= cap` and a tail that majorises every discarded piece (rows H5-H14)"),
    ("H5", "A", "assert _ab_iv(g, na_c, nb_c).a > -margin, \\",
     "guard of the intermediate cut: every table exponent is `> -margin` (interval lower bound)",
     "a piece dropped above `cap + margin` multiplied by a table coefficient stays above `cap`; with order-4 gradient tables "
     "the smallest table exponent is `nu2 - 5 = -3.36`, so the margin 3 of rounds R1/R2 stops here and the margin 4 passes"),
    ("H6", "A", ('assert _ab_iv(g, na_s, nb_s).a > 0, f"ray-shift exponent not positive: {(na_s, nb_s)}"', 1, 2),
     "guard: every exponent of the shift components is positive",
     "a piece above an intermediate cut stays above it under further multiplication by shift factors"),
    ("H7", "A", "abs_dx = rs_major(dx_rs) if want_tail else {}",
     "`want_tail=False`: the majorants of the discarded pieces are not formed",
     "used only where the tail is not part of a bound: the sweeps of the fixed-point iteration (row Y5) and the cross-checks (rows X6, X7)"),
    ("H8", "A", "nd, t_dx = rs_mul_trunc(g, dxp[-1], dx_rs, cap + margin)",
     "shift power `dx^kk = dxp[kk] + (discarded)`, cut `cap + margin`",
     "discarded pairs `t_dx` enter the majorant `mxp[kk]` (row H10)"),
    ("H9", "A", "ny, t_dy = rs_mul_trunc(g, dyp[-1], dy_rs, cap + margin)",
     "shift power `dy^kk = dyp[kk] + (discarded)`, cut `cap + margin`",
     "discarded pairs `t_dy` enter the majorant `myp[kk]` (line after row H10)"),
    ("H10", "A", "mxp.append(maj_add(maj_of_tail(t_dx), maj_mul(mxp[-1], abs_dx)))",
     "majorant of `dx^kk - dxp[kk] = [t_dx] + (dx^(kk-1) - dxp[kk-1]) dx`",
     "coefficient-wise majorants with upward rounding (`maj_add`, `maj_mul`); the same recursion for `dy` on the next line"),
    ("H11", "A", "if degrees is not None and (a + b) not in degrees:",
     "restriction of the sum to the table orders in `degrees`",
     "cross-checks only (row X7); every call that feeds a bound passes no `degrees` argument (checked in Section 4)"),
    ("H12", "A", "sp, t_sp = rs_mul_trunc(g, dxp[a], dyp[b], cap + margin)",
     "cross product `dx^a dy^b = sp + (discarded)`, cut `cap + margin`",
     "`dx^a dy^b - sp = (dx^a - dxp[a]) dy^b + dxp[a] (dy^b - dyp[b]) + [t_sp]`, majorised in `m_sp` (four lines below the next row)"),
    ("H13", "A", "tm, tl = rs_mul_trunc(g, coeff_rs, sp, cap)",
     "final product `T_ab sp = tm + (discarded)`, cut `cap`",
     "discarded pairs `tl` are added to the tail (`tail_m = maj_add(tail_m, maj_of_tail(tl))`, two lines above row H14)"),
    ("H14", "A", "tail_m = maj_add(tail_m, maj_mul(rs_major(coeff_rs), m_sp))",
     "the pieces dropped at the intermediate cuts, multiplied by the table coefficient",
     "`|T_ab| * majorant(dx^a dy^b - sp)` is added to the tail; the returned tail is `maj_to_tail(tail_m)` (two lines below)"),
    ("H15", "A", "def ltps_sup_scaled(g: dict, s: dict, R_iv, h_iv, sa: int, sb: int, c_log=None, im_th=None):",
     "supremum of a scaled series over `0 < |r| <= R`, `|theta| <= h`, `|Im theta| <= im_th`, `|ln r| <= -ln|r| + c_log`",
     "term by term with `(-ln|r| + c_log)^p`, `h^q`, `cosh(|m| im_th)`; a shifted exponent is either the exact pair (0, 0) without a "
     "logarithm or asserted positive (rows H16, H17), so no negative power of the radius is evaluated"),
    ("H16", "A", ('assert e_iv.a > 0, f"non-positive shifted exponent: {(na, nb)} + {(sa, sb)}"', 2, 2),
     "guard of the scaled supremum (series)", "every shifted exponent other than the exact zero pair is positive"),
    ("H17", "A", 'assert e_iv.a > 0, f"non-positive shifted exponent in a ray series: {(na, nb)} + {(sa, sb)}"',
     "guard of the scaled supremum (ray series, `rs_sup_scaled`)", "every shifted exponent other than the exact zero pair is positive"),
    ("H18", "A", "pair = (-(j + n + 1), n + 2)",
     "radial exponent of the Taylor remainder after order `n`: `(n + 2) nu2 - (j + n + 1)` (`j = 0`: `w`, `j = 1`: a gradient component)",
     "derived from the Taylor order, not typed in: `n = 4` gives `6 nu2 - 5` and `6 nu2 - 6`"),
    ("H19", "A", "assert (e_iv - alpha_iv).a > 0, (",
     "guard: the remainder exponent exceeds the exponent of the channel it is charged to",
     "`|z|^e <= R^(e - alpha) |z|^alpha` on `0 < |z| <= R` with `e - alpha > 0`; an order-3 gradient table (`5 nu2 - 5 < 3.50`) stops here"),
    ("H20", "A", "eta = mp.iv.mpf(2) * delta_iv + delta_iv ** 2",
     "neighbourhood of the shifted Taylor segment: `|r/z - 1| <= eta`, `|arg r - arg z| <= eta`, `|theta - th| <= kappa`",
     "`eta = 2 delta + delta^2`, `tau = delta / (1 - delta)`, `kappa = tau / (1 - tau^2)` (docstring of `ray_neighbourhood`); `delta < 1/2` asserted"),
    ("H21", "A", "pref = (one - nb[\"eta\"]) ** (-abs(_ab_iv(g, sa, sb)))",
     "supremum over the neighbourhood: radius `(1 + eta) R_disk`, angle `h_th + kappa`, `|Im theta| <= kappa`, log shift `c_arg + eta`",
     "`|z|^s <= (1 - eta)^(-|s|) |r|^s` for either sign of `s`; the series is then bounded by row H15"),
    ("H22", "A", "s2 = [ray_nbhd_sup(g, der[(a_d, o2 - a_d)], o2, -1, R_disk, h_th, c_arg, nb) for a_d in range(o2 + 1)]",
     "suprema of all seven sixth derivatives `d_x^a d_y^(6-a) w_lo` over the neighbourhood (previous line: the six fifth derivatives)",
     "scaled by `|z|^(6 - nu2)` (resp. `|z|^(5 - nu2)`); inputs of the remainder coefficients (rows H23-H25)"),
    ("H23", "A", "rw += s1[a_d] * mono              # d_x^a d_y^b w",
     "Taylor remainder `R_5 w`: `sum_{a+b=5} sup|d_x^a d_y^b w| dxm^a dym^b / (a! b!)`",
     "integral form of the remainder on the whole segment; coefficient of `|z|^(6 nu2 - 5)`"),
    ("H24", "A", "rgx += s2[a_d + 1] * mono         # d_x^a d_y^b (d_x w) = d_x^{a+1} d_y^b w",
     "Taylor remainder `R_5 d_x w` from sixth derivatives", "coefficient of `|z|^(6 nu2 - 6)`"),
    ("H25", "A", "rgy += s2[a_d] * mono             # d_x^a d_y^b (d_y w) = d_x^a d_y^{b+1} w",
     "Taylor remainder `R_5 d_y w` from sixth derivatives", "coefficient of `|z|^(6 nu2 - 6)`"),
    ("H26", "A", 'lip = (one - s_max) ** mp.iv.mpf("-0.5") + num * P_iv * ((one - s_max) ** mp.iv.mpf("-1.5"))',
     "Lipschitz constant of the normal map `N_m(p)` on the complex polydisk `|p_x|, |p_y| <= P`",
     "bound of `|d N_m / d p_x|`, `|d N_m / d p_y|` (docstring of `ray_normal_map_constants`); `2 P^2 < 1` asserted"),
    ("H27", "A", "return (mp.iv.mpf(5) / mp.iv.mpf(16)) / (mp.iv.mpf(1) - S_iv)",
     "cubic remainder constant of `(1 + s)^(-1/2)`: `|R_3(s)| <= (5/16) |s|^3 / (1 - S)` for complex `|s| <= S < 1`",
     "binomial series with decreasing coefficient moduli"),
    ("H28", "A", 'assert lhs_iv.b <= rhs_iv.a, f"ray premise failed: {name}: {lhs_iv} <= {rhs_iv} ({note})"',
     "executable premise `lhs <= rhs` of the ray path",
     "upper end of the left side against the lower end of the right side at 169 bits; recorded with a certified margin (Section 3.2)"),
]

ROWS_RAY_XCHECK = [
    ("X1", "A", "def ray_direct_contraction(g: dict, ser: dict, th_r, dx_rs: dict, dy_rs: dict, n: int, cap: float,",
     "degree-4 Taylor term by direct contraction `(1/4!) sum binom(4, a) [d_y^b d_x^a F](ray) dx^a dy^b`",
     "shares no intermediate object with the table path: un-normalised derivatives, x first, binomial multiplicities, shift factors one at a time"),
    ("X2", "A", 'assert _ab_iv(g, na_c, nb_c).a > -margin, f"derivative exponent <= -{margin}: {(na_c, nb_c)}"',
     "guard of the intermediate cut of the direct path", "every derivative exponent is `> -7`"),
    ("X3", "A", "cur, _t = rs_mul_trunc(g, cur, dx_rs, cap + margin)",
     "partial product with one factor `dx`, cut `cap + 7`; the tail `_t` is not used",
     "comparison value only (enters no bound); nothing with exponent `<= cap` is lost (rows X2 and H6, second occurrence)"),
    ("X4", "A", "cur, _t = rs_mul_trunc(g, cur, dy_rs, cap + margin)",
     "partial product with one factor `dy`, cut `cap + 7`; the tail `_t` is not used", "as row X3"),
    ("X5", "A", "cur, _t = rs_mul_trunc(g, cur, {(0, 0, 0): mult}, cap)",
     "multiplicity `binom(4, a) / 4!` and restriction to exponents `<= cap`; the tail `_t` is not used",
     "the part above `cap` is outside the compared range"),
    ("X6", "A", 'kept_hi, _ = ray_taylor_eval(g, tab, it["dx"], it["dy"], cap, want_tail=False, margin=RAY_XCHECK_CUT_MARGIN)',
     "kept series recomputed with the higher intermediate cut `cap + 7`; tail not formed",
     "compared coefficient by coefficient with the certified kept series (next line): the kept series does not depend on the intermediate cut"),
    ("X7", "A", 'iso, _ = ray_taylor_eval(g, tab, it["dx"], it["dy"], cap, want_tail=False, degrees={n})',
     "isolated degree-4 part of the kept series; tail not formed", "compared with the direct contraction (row X8)"),
    ("X8", "A", 'direct = ray_direct_contraction(g, it["ser"], it["th"], it["dx"], it["dy"], n, cap)',
     "direct contraction of the fifth derivatives (gradient components) resp. fourth derivatives (`w`) with four shifts",
     "`ray_series_compare(iso, direct, ...)` on the next line: every coefficient, every sheet, `w` and both gradient components"),
    ("X9", "A", "assert set(full) == set(tab), f\"Taylor table incomplete at {it['label']}: {sorted(set(full) ^ set(tab))}\"",
     "completeness of the Taylor table used by the certifier", "equal to a freshly built table of order 4; an order-3 table stops here"),
    ("X10", "A", 'ld = ray_leading_contraction(g, it["w_ser"], it["comp"], it["th"], it["dx"], it["dy"], n)',
     "leading degree-4 coefficient: leading derivatives contracted with four leading shift coefficients, divided by 4!",
     "no truncation (single leading terms; uniqueness of the leading exponents asserted); tensor form and, for a harmonic leading mode, closed form"),
    ("X11", "A", "assert key not in iso and key not in it[\"kept\"], f\"above-cap leading key retained: {it['label']} {key}\"",
     "leading degree-4 exponent above the cap", "then the kept series must not contain that key (the term is in the tail, rows H13-H14)"),
    ("X12", "A", 'assert va.a <= vb.b and vb.a <= va.b, f"ray cross-check mismatch ({what}) at {key}: {va} vs {vb}"',
     "comparison rule of the cross-checks", "the two enclosures must overlap and differ by less than `1e-40` (relative to `max(1, |value|)`); "
     "a missing key counts as the exact zero, and a value whose enclosure contains zero is compared like any other"),
]

ROWS_RAY_BLOCK = [
    ("Y1", "A", "wt_tab.append(ray_taylor_table(g, w_lo[f], th_r, RAY_TAYLOR_ORDER))",
     "order-4 Taylor table of `w_lo` on every incident sheet", "orders `>= 5` are the remainder `R_5 w` (row Y27)"),
    ("Y2", "A", "wxt_tab.append(ray_taylor_table(g, wx_lo[f], th_r, RAY_TAYLOR_ORDER))",
     "order-4 Taylor table of `d_x w_lo` (rounds R1/R2: order 3)", "orders `>= 5` are the remainder `R_5 d_x w` (row Y29); degree 4 is kept (rows Y7, Y19)"),
    ("Y3", "A", "wyt_tab.append(ray_taylor_table(g, wy_lo[f], th_r, RAY_TAYLOR_ORDER))",
     "order-4 Taylor table of `d_y w_lo` (rounds R1/R2: order 3)", "as row Y2"),
    ("Y4", "A", 'assert min(nu_lo_k) + 5.0 * (min(nu_lo_k) - 1.0) > NU_CUT + 1e-6, "ray-shift iteration not stationary after 7 sweeps"',
     "the 7-sweep iteration of the truncated shift map `T_c`",
     "`D_(n+1) - D_n` has exponents `>= nu_min + n (nu_min - 1) > 4.55` for `n >= 5`: the iterate is the exact fixed point of `T_c`"),
    ("Y5", "A", "wf, _ = ray_taylor_eval(g, wt_tab[idx], dx_r, dy_r, NU_CUT, want_tail=False)",
     "sweep evaluation of `w_lo` at the shifted point; the tail is not formed",
     "by row Y4 the sweeps only produce `D_trunc`; the defect `T(D_trunc) - D_trunc` is the tail of the final evaluation (row Y6) plus the "
     "remainder and high-mode terms, all charged in `Mh_inc_tail` (rows Y17, Y24, Y27) and propagated to the true curve (row Y31)"),
    ("Y6", "A", "wf, t_wf = ray_taylor_eval(g, wt_tab[idx], dx_r, dy_r, NU_CUT)",
     "`w_lo` at the shifted point: kept series `wf` + tail `t_wf`, cap 4.55", "`t_wf` -> `inc_tails`, charged with weight 1 (row Y17)"),
    ("Y7", "A", "wxr, t_wx = ray_taylor_eval(g, wxt_tab[idx], dx_r, dy_r, ANG_CUT)",
     "`d_x w_lo` at the shifted point: kept series + tail `t_wx`, cap 3.55", "`t_wx` -> `grad_tails`, charged with weight `LIP_N` (row Y21)"),
    ("Y8", "A", "wyr, t_wy = ray_taylor_eval(g, wyt_tab[idx], dx_r, dy_r, ANG_CUT)",
     "`d_y w_lo` at the shifted point: kept series + tail `t_wy`, cap 3.55", "`t_wy` -> `grad_tails`, charged with weight `LIP_N` (row Y21)"),
    ("Y9", "A", "wx2, t_wx2 = rs_mul_trunc(g, wxr, wxr, ANG_CUT)",
     "`wxr^2 = wx2 + tau`, cap 3.55", "`t_wx2` -> `g2_tails`, weight `RAY_G2_FAC` (row Y21, premise `g2_tail_weight`)"),
    ("Y10", "A", "wy2, t_wy2 = rs_mul_trunc(g, wyr, wyr, ANG_CUT)",
     "`wyr^2 = wy2 + tau`, cap 3.55", "`t_wy2` -> `g2_tails`, weight `RAY_G2_FAC` (row Y21)"),
    ("Y11", "A", "g2r_sq, t_g2sq = rs_mul_trunc(g, g2r, g2r, ANG_CUT)",
     "`g2r^2 = g2r_sq + tau`, `g2r = wx2 + wy2`, cap 3.55", "`t_g2sq` -> `g2sq_tails`, weight `RAY_G2SQ_FAC` (row Y21, premise `g2sq_tail_weight`)"),
    ("Y12", "A", "isq = rs_add(rs_add(one_rs, g2r, mp.iv.mpf(-0.5)), g2r_sq, mp.iv.mpf(0.375))",
     "`(1 + s)^(-1/2)` replaced by `1 - s/2 + 3 s^2 / 8` at `s = g2r`",
     "the cubic remainder is charged in row Y28 (premises `cubic_remainder_constant`, `cubic_remainder_charge`); the difference between "
     "the exact square of the kept gradient and `g2r`, `g2r_sq` is rows Y9-Y11"),
    ("Y13", "A", "nf_m, t_nf = rs_mul_trunc(g, num_m, isq, ANG_CUT)",
     "`(n_m - wxr b_m - wyr w_m) isq = nf_m + tau`, cap 3.55, for each Cartesian component `m`", "`t_nf` -> `ang_tails`, weight 1 (row Y21)"),
    ("Y14", "A", 'assert v.a <= 0 <= v.b, f"Sub-threshold INC on {orb} ray {k} excludes 0: {(na,nb,p)}={v}"',
     "kept incidence coefficients with exponent `<= 2.75`",
     "identically zero for the exact basis (Gate G3): zero containment here, magnitude `< 1e-44` on the next line; none is skipped unchecked"),
    ("Y15", "A", 'assert v.a <= 0 <= v.b, f"Sub-threshold ANG on {orb} ray {k} excludes 0: {(na,nb,p)}={v}"',
     "kept angle coefficients with exponent `<= 1.75`", "as row Y14"),
    ("Y16", "A", "xchk = ray_fourth_order_crosscheck(g, xitems)",
     "fourth-order cross-checks on every incident sheet, for `w`, `d_x w`, `d_y w` (rows X6-X12)", "the certifier stops on any disagreement"),
    ("Y17", "A", "Mh_inc_tail += mp.iv.mpf(absv_f) * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_INC, p, c_arg)",
     "discarded part of `w_lo` at the shifted point (`inc_tails`)",
     "weight 1 per sheet, channel `|z|^4.50`; every tail exponent is asserted `> 4.50` on the previous line"),
    ("Y18", "A", "Mh_inc_sub += absv * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_INC_SUB, p, c_arg)",
     "kept incidence coefficients with exponent in (2.75, 4.50)",
     "kept and charged in the channel `|z|^2.90`; those with exponent `>= 4.50` in the channel `|z|^4.50` (previous branch)"),
    ("Y19", "A", "Mh_ang_sub += absv * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_ANG_SUB, p, c_arg)",
     "kept angle coefficients with exponent in (1.75, 3.50), among them the degree-4 gradient term at `5 nu2 - 5 = 3.22`",
     "kept and charged in the channel `|z|^1.90` by the largest absolute value of the interval of the three-sheet sum: no cancellation "
     "between the sheets is assumed and no coefficient is dropped because its interval contains zero"),
    ("Y20", "A", "Mh_ang += absv * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_ANG, p, c_arg)",
     "kept angle coefficients with exponent `>= 3.50`", "channel `|z|^3.50`"),
    ("Y21", "A", 'for t_name, t_list, t_fac in (("num_times_isq_tail", ang_tails, mp.iv.mpf(1)), ("gradient_tail", grad_tails, LIP_N),',
     "the four tail lists of the angle sum and their weights",
     "`ang_tails` 1, `grad_tails` `LIP_N = 1.002`, `g2_tails` `0.52`, `g2sq_tails` `0.38` (premises `lipschitz_constant_of_normal_map`, "
     "`g2_tail_weight`, `g2sq_tail_weight`); every tail exponent is asserted `> 3.50` on the line before row Y22"),
    ("Y22", "A", "part += t_fac * mp.iv.mpf(absv_f) * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_ANG, p, c_arg)",
     "charge of one discarded pair of the angle sum", "channel `|z|^3.50`, complex disk; the real constant on the next line"),
    ("Y23", "A", "w_ray_max = iv_sup(w_ray_max, ltps_sup_bound_on_disk(g, w_full[f], R_disk, h_th, -nu2, c_arg))",
     "maximum over the incident sheets of the scaled suprema",
     "`iv_sup` takes the largest upper endpoint; rounds R1/R2 used the builtin `max`, which keeps its first argument when two intervals overlap"),
    ("Y24", "A", "Mh_inc_tail += w_hi_fac * ang_cx_fac * mp.iv.mpf(iv_abs_ub(v)) * (h_th ** q) * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_INC, p, c_arg)",
     "high-order part `w_hi` (exponent > 4.55) at the shifted point", "weight `RAY_W_HI = 3` per term (premise `high_mode_weight`), channel `|z|^4.50`"),
    ("Y25", "A", "hi_part += w_hi_fac * ang_cx_fac * mp.iv.mpf(iv_abs_ub(v)) * (h_th ** q) * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_ANG, p, c_arg)",
     "gradient of the high-order part at the shifted point (both components, every sheet)",
     "weight `RAY_W_HI = 3 >= LIP_N * F_hi` per term (premise `high_mode_weight`), channel `|z|^3.50`"),
    ("Y26", "A", "assert pw_inc_pair == (-5, 6) and pw_ang_pair == (-6, 6)",
     "radial powers of the order-5 remainders", "`6 nu2 - 5` (`w`) and `6 nu2 - 6` (gradient), from `ray_remainder_power` (rows H18, H19)"),
    ("Y27", "A", "rem_inc_cx = rem_inc_charged * (R_disk ** (pw_inc - ALPHA_INC))",
     "order-5 remainder of `w_lo`, summed over the incident sheets",
     "charged `3 * 1.01 * (2 w_ray_max)^5 * (10 w_ray_max) |z|^(6 nu2 - 5)`; required coefficient `sum_f R_5 w_f` (premise `taylor5_w_remainder_charge`)"),
    ("Y28", "A", "rem_cub_cx = cub_charged * (R_disk ** (pw_ang - ALPHA_ANG))",
     "cubic remainder of `(1 + s)^(-1/2)` times the numerator, summed over the incident sheets",
     "charged `3 * 1.01 * 0.5 * g_ray_max^6 |z|^(6 nu2 - 6)` (premises `numerator_bound`, `cubic_remainder_constant`, `cubic_remainder_charge`)"),
    ("Y29", "A", "rem_grad_cx = LIP_N * rem_g_req * (R_disk ** (pw_ang - ALPHA_ANG))",
     "order-5 remainder of the gradient: both components, every incident sheet",
     "`LIP_N * sum_f (R_5 d_x w_f + R_5 d_y w_f) |z|^(6 nu2 - 6)` with the sixth-derivative coefficients of rows H24, H25 (no legacy constant)"),
    ("Y30", "A", "premise(\"true_curve_in_neighbourhood\",",
     "Banach ball about `D_trunc` and segment to the true curve", "contained in the neighbourhood on which every supremum is taken"),
    ("Y31", "A", "inc_disp_main = mp.iv.mpf(3) * G_pt * Dl_main",
     "change of the incidence sum between the explicit and the true curve",
     "`3 G_pt |D_true - D_trunc|` (three sheets, premise `gradient_bound_on_neighbourhood`); `|D_true - D_trunc| <= K_D * defect`"),
    ("Y32", "A", "ang_disp_c = mp.iv.mpf(3) * LIP_N * mp.iv.sqrt(mp.iv.mpf(2)) * H_pt",
     "change of each angle component between the explicit and the true curve",
     "`3 LIP_N sqrt(2) sup||D^2 w_f||_F |D_true - D_trunc|` (premise `hessian_bound_on_neighbourhood`); the exponents of `R_disk` are asserted positive three lines below"),
    ("Y33", "A", "Mh_ang = (Mh_ang + ang_disp_main) * (zr_over_zs ** ALPHA_ANG)",
     "change of variable from the ray parameter `z` to the arclength `s` (and `inc_chart_fac` on the incidence channels)",
     "`|z / s| <= 1 / (1 - eps_s)` (premises `arclength_distortion`, `arclength_disk_mapping`); the same for the three other channels on the neighbouring lines"),
    ("Y34", "A", "assert f_tip in f_list, f\"tip face corner {fc} is not incident to {ray_lbl}\"",
     "coverage: the face disks that cut the edge tip belong to sectors incident to this ray", "table `RAY_TIP_FACE_CORNERS`, compared with the edge runs of `main` by the expansion-identity script"),
    ("Y35", "A", 'assert src, f"sheet {f} at {ray_lbl} is neither active, planar nor a listed symmetric image"',
     "coverage: every incident sheet is an active sector, planar, or an exact site-symmetric image", "site symmetry asserted exactly in `a1_assert_site_symmetry`"),
    ("Y36", "A", "inc_chart_fac = mp.iv.mpf(1) / den_inc",
     "chart factor from the K4 sector incidence residual to the F2 graph height `g_inc = h_2 - h_{2,t}` on `e48`",
     "`den_inc = |n_c . N_{2,0}| - sin_n G_pt > 0` (premises `inc_chart_contraction`, `implicit_segment_in_neighbourhood`); multiplies `Mh_inc`, `Mh_inc_sub`, `C_inc_real`, `C_inc_sub_real`"),
    ("Y37", "A", 'premise("e8_inc_chart_factor_le_one", e8_req_fac, inc_chart_fac,',
     "chart factor on `e8` (`C_3` axis): `inc = 3 sigma_0 w_0` while `g_e8 = h_2(0, v)`",
     "`1 / (3 (|n_c . N_{2,0}| - sin_n G_pt)) <= 1` (and premise `implicit_segment_in_neighbourhood`), so `|g_e8| <= |inc|` with factor 1"),
    ("Y38", "A", 'premise("mirror_angle_projection_factor_le_one", mirror_ang_req_fac, mp.iv.mpf(1),',
     "projection factor on `e12`, `e24` (mirror rays): `g = +-(1/2) V . e_P`",
     "`|g| <= (1/2) ||V||_2 <= (sqrt(3) / 2) max_m |V_m| <= max_m |V_m|`"),
    ("Y39", "A", 'off_slack = iv_sup(so3_tip["a_norm"] * inc_k4_tip_ub, sin_n * g_inc_tip_ub)',
     "off-sheet height slack in the tip sector radius `z_tip_ub` on F2 tip sectors of `e48` and `e8`",
     "accounts for `X_true` lying off F2 by `inc` / `g_inc` before checking premise `cap_arclength_range`"),
    ("Y40", "A", "ang_disp_main += foot_main",
     "e48 F2 normal at the graph point over X, main channel, both real and complex tips",
     "Y36 gives the chart factor. Add LIP_N sqrt(2) H_pt sin_n inc_chart_fac Mh_inc_k4_z R_disk^(nu2-1) before Y33, K7-K8, K11 and K15"),
    ("Y41", "A", "ang_disp_sub += foot_sub",
     "same F2 displacement on the lower channel",
     "use Mh_inc_sub_k4_z and the positive power 2.90 + nu2 - 2 - 1.90 = nu2 - 1 on the same implicit segment"),
    ("Y42", "A", "cg = (C0 * hi ** p + D) / den",
     "Step 3, both e48 wedges through 1.5e-4, F2 height over the F1 intersection",
     "full series including lower powers, positive denominator and angular and radial containment of the entire chart ball"),
    ("Y43", "A", "cgp = (G * (1 + Dp * t) + Dp) / den",
     "implicit derivative of the F2 height",
     "foot derivative differs from the ray by at most (Dp + sin_n cgp) r^(p-1), while the tangent is unit(X')"),
    ("Y44", "A", "eta_p = (H * speed + Dpp) / cross_lo",
     "F2 conormal and derivative for q and dq/ds",
     "normalize N(Y) cross unit(X') with a positive lower bound. The graph point moves with Y' and the intersection with X'"),
    ("Y45", "A", "ekp = r3f * r_lo_fac ** (nu3_iv - 3) + shift_p_f2",
     "Step 3 conormal curvature and differentiated curvature",
     "ek and ekp use the shifted Hessian and its derivative. Their contributions to q and dq/ds carry 1/sqrt(3) on the other sheets"),
    ("Y46", "A", "eta_i = eta_f2 if fi == f2_sec else C_eta",
     "geodesic curvature on F2",
     "X'' dotted with the normalized conormal, divided by speed squared. Only the conormal uses the F2 offset"),
    ("Y47", "B", "ek_sh_l[j] = shift_f2 + lr",
     "Gate 20A-2B directional wedge in certify_sharp_corner_edge_diffs_iv",
     "repeat Y42-Y44 on the narrower wedge for q and geodesic curvature. The F1 pair alone determines D, D' and D''"),
]

ROWS_RAY_CONSUMERS = [
    ("K1", "A", 'I_inc = int_r_alpha_ln_p(R_sec, mp.iv.mpf(2) * ALPHA_INC - mp.iv.mpf("6.5"), 0)',
     "weighted integral of the incidence channel over the tip, `int_0^R_sec s^(2 alpha - 6.5) ds`",
     "exponent `2 * 4.50 - 6.5 > -1` (and `2 * 2.90 - 6.5 > -1` on the next line): convergent at zero"),
    ("K2", "A", 'I_ang = int_r_alpha_ln_p(R_sec, mp.iv.mpf(2) * ALPHA_ANG - mp.iv.mpf("4.5"), 0)',
     "weighted integral of the angle channel", "exponent `2 * 3.50 - 4.5 > -1` (and `2 * 1.90 - 4.5 > -1` on the next line)"),
    ("K3", "A", "tot += mp.iv.mpf(math.comb(j_ord, m) * math.factorial(m)) * fall / (rho_iv ** m)",
     "Leibniz-Cauchy constant of `s^j d^j/ds^j [s^alpha h(s)]` on the disk `D(s, rho_s s)`",
     "`sum_m binom(j, m) |(alpha)_(j-m)| m! / rho_s^m`; `h` is bounded on the disk family by the channel constant"),
    ("K4", "A", 'arc_w = (mp.iv.mpf(1) + eps_s_ub) ** mp.iv.mpf("6.5")',
     "the edge weight is a power of the distance `r` to the vertex, the integrals are taken in the arclength `s`",
     "`z <= r <= s <= (1 + eps_s) z`, so `r^p <= (1 + eps_s)^6.5 s^p` for every exponent `|p| <= 6.5` that occurs (rounds R1/R2 used `s` for `r`)"),
    ("K5", "A", 'pref_w = mp.iv.mpf(4) * (R0_iv ** mp.iv.mpf("5.5")) * arc_w',
     "prefactor of the cap energies", "`R0^5.5` from the weight, 2 for the two channels, 2 for the half-integer norm (legacy combined bounds)"),
    ("K6", "A", "inc_ord = [half_w * ((Mh_inc ** 2) * I_inc * (l_inc[j] ** 2) + (Mh_inc_sub ** 2) * I_inc_s * (l_inc_s[j] ** 2))",
     "per-order cap energies of the incidence channel, `j = 0..4`", "inputs of the whole-edge interpolation (rows K12, K13)"),
    ("K7", "A", "ang_ord = [half_w * ((Mh_ang ** 2) * I_ang * (l_ang[j] ** 2) + (Mh_ang_sub ** 2) * I_ang_s * (l_ang_s[j] ** 2))",
     "per-order cap energies of the angle channel, `j = 0..3`", "inputs of the whole-edge interpolation (rows K12, K13)"),
    ("K8", "A", 'cap_bnd_ord_sq["ang48"] = [cap_bnd_ord_sq["ang48"][j] + mp.iv.mpf(3) * ang_ord[j] for j in range(4)]',
     "accumulation on `e48`: the three Cartesian components of the angle sum", "multiplicity 3; the incidence term has multiplicity 1 (previous line)"),
    ("K9", "A", 'cap_bnd_ord_sq["e8"] = [cap_bnd_ord_sq["e8"][j] + inc_ord[j] for j in range(5)]',
     "accumulation on `e8` (incidence channel only)", "multiplicity 1"),
    ("K10", "A", "cap_bnd_ord_sq[ename] = [cap_bnd_ord_sq[ename][j] + ang_ord[j] for j in range(4)]",
     "accumulation on `e12`, `e24` (one angle component)", "multiplicity 1"),
    ("K11", "A", 'cap_bnd_linf["ang48"] = iv_sup(cap_bnd_linf["ang48"], ang_linf_fac * (C_ang_real * (R_sec ** ALPHA_ANG) + C_ang_sub_real * (R_sec ** ALPHA_ANG_SUB)))',
     "sup-norm of the residual on the tip (real constants), with SO(3) frame rotation factor `ang_linf_fac = sqrt(3)` on `ang48`",
     "`max_m |V_{global,m}| <= ||V||_2 <= sqrt(3) max_m |V_{K4,m}|`; maximum over the rays by upper endpoints (`iv_sup`); the other channels on the neighbouring lines"),
    ("K12", "A", "tot_ord = [ord_sq[j] + cap_ord[j] for j in range(len(cap_ord))]",
     "whole-edge per-order energies: C99 edge runs + cap tips (`main`, Part 5)", "the two pieces are disjoint parts of the same edge"),
    ("K13", "A", "e_y3_sq[ch] = w2 * edge_sobolev_sq_ub(tot_ord, kb_ch, 3)",
     "half-integer edge norm by interpolation of the integer norms of the whole edge (and `Y_0^(4)` on the next line)",
     "`2 sqrt(S_s S_(s+1))`; rounds R1/R2 added the cap bound to the interpolated value of the edge runs, which does not dominate "
     "the interpolation of the sums in general; that value is kept as a diagnostic"),
    ("K14", "D", 'e8_sq = [edge_out["e8"]["by_ord_sq"][j] + f_inc[j] * cap_info["cap_bnd_y3_sq"]["e8"] for j in range(4)] + [',
     "consumer in the smooth-frame supplement (Gate 20A-2A supplement): per-order energies from the combined cap bounds",
     "`e_j(cap) <= max(l_m[j]^2 / sum_m, l_s[j]^2 / sum_s) * cap_bnd_y3_sq`, top order `cap_bnd_y4_sq - cap_bnd_y3_sq`; added per order to the "
     "edge runs (the same for `inc48`, `e12`, `e24`, `ang48` on the following lines)"),
    ("K15", "B", 'cap_e5_inc48_sq = rat_inc5 * _cap_top_diff(cap_info_k5["cap_bnd_y4_sq"]["inc48"], cap_info_k5["cap_bnd_y3_sq"]["inc48"])',
     "consumer in Gate 20A-2B (`certify_stage2_c43_k5_inputs_iv`): fifth-order cap energy of the incidence channel on `e48`",
     "evaluated at `R_TINY = 1.8e-7` via row K20 (zero sliver gap with the C99 `K = 5` edge runs); ratio of Leibniz-Cauchy constants times the top-order cap energy (and the fourth-order angle energies on the following lines)"),
    ("K16", "A", "cap_info = certify_corner_caps_mpiv(surr_data, ltps_data, r_tiny=R_TINY)",
     "entry of the cap routine in Gate 20A-2A (`main`), tip radius `R_TINY = 1e-7`",
     "the run whose ray certificate is stored (`ray_enclosure_cert`, Section 3); all rows H, X, Y, K1-K11 are executed here"),
    ("K17", "D", "cap_info = G20A.certify_corner_caps_mpiv(surr_data, ltps_data, r_tiny=R_TINY_EDGE)",
     "entry of the cap routine in the smooth-frame supplement, tip radius `R_TINY_EDGE = 1.8e-7`",
     "the same routine with a larger tip: every premise, guard and cross-check of the rows H, X, Y is executed again with that "
     "radius and stops the supplement if it fails; the per-ray numbers of that run are not stored in a certificate"),
    ("K18", "B", "cap_fast = G20A.certify_corner_caps_mpiv(surr_data, ltps_data, r_tiny=G20A.R_TINY)",
     "entry of the cap routine in the helper `build_surrogate_state_fast` of Gate 20A-2B, tip radius `R_TINY = 1e-7`",
     "the same computation as row K16, repeated whenever the helper runs in Gate 20A-2B and Gate 20B (row K19); downstream consumers read only `r_tiny`-independent corner algebra and SO(3) frames from `state['cap_info']`"),
    ("K19", "F", "state = G20B_HELPER.build_surrogate_state_fast(surr_data, ltps_data)",
     "Gate 20B calls the helper of row K18, so the cap routine runs once more in that stage",
     "every premise, guard and cross-check of the rows H, X, Y is executed again and stops Gate 20B if it fails; Gate 20B reads "
     "from the result only the exact leading coefficients (`orbits_exact_iv`) and the corner frames (`corners_so3`): no ray "
     "bound is consumed there"),
    ("K20", "B", "cap_info_k5 = G20A.certify_corner_caps_mpiv(surr_data, ltps_data, r_tiny=R_TINY)",
     "entry of the cap routine in `certify_stage2_c43_k5_inputs_iv` of Gate 20A-2B, tip radius `R_TINY = 1.8e-7`",
     "`cap_info_k5['r_tiny'] >= R_TINY` asserted on the next line and recorded as `cap_r_tiny_k5`; feeds row K15 so the cap tips cover `(0, 1.8e-7]` matching the C99 `K = 5` edge cutoff"),
]

# ----------------------------------------------------------------------------------------------
# Round R3: neighbouring-line statements of the ray tables, coverage of call sites by rows
# ----------------------------------------------------------------------------------------------
NEIGHBOURS_RAY = [
    ("A", "mxp.append(maj_add(maj_of_tail(t_dx), maj_mul(mxp[-1], abs_dx)))", +1, "myp.append(maj_add(maj_of_tail(t_dy), maj_mul(myp[-1], abs_dy)))"),
    ("A", "tm, tl = rs_mul_trunc(g, coeff_rs, sp, cap)", +4, "m_sp = maj_of_tail(t_sp)"),
    ("A", "tail_m = maj_add(tail_m, maj_mul(rs_major(coeff_rs), m_sp))", -2, "tail_m = maj_add(tail_m, maj_of_tail(tl))"),
    ("A", "tail_m = maj_add(tail_m, maj_mul(rs_major(coeff_rs), m_sp))", +2, "tail_all = maj_to_tail(tail_m)"),
    ("A", "s2 = [ray_nbhd_sup(g, der[(a_d, o2 - a_d)], o2, -1, R_disk, h_th, c_arg, nb) for a_d in range(o2 + 1)]", -1,
     "s1 = [ray_nbhd_sup(g, der[(a_d, o1 - a_d)], o1, -1, R_disk, h_th, c_arg, nb) for a_d in range(o1 + 1)]"),
    ("A", 'kept_hi, _ = ray_taylor_eval(g, tab, it["dx"], it["dy"], cap, want_tail=False, margin=RAY_XCHECK_CUT_MARGIN)', +1,
     'ray_series_compare(it["kept"], kept_hi,'),
    ("A", 'direct = ray_direct_contraction(g, it["ser"], it["th"], it["dx"], it["dy"], n, cap)', +1, "ray_series_compare(iso, direct,"),
    ("A", 'assert v.a <= 0 <= v.b, f"Sub-threshold INC on {orb} ray {k} excludes 0: {(na,nb,p)}={v}"', +1, "assert ev < A1_SUB_RES_TOL"),
    ("A", 'assert v.a <= 0 <= v.b, f"Sub-threshold ANG on {orb} ray {k} excludes 0: {(na,nb,p)}={v}"', +1, "assert ev < A1_SUB_RES_TOL"),
    ("A", "Mh_inc_tail += mp.iv.mpf(absv_f) * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_INC, p, c_arg)", -1,
     'assert nu_iv.a > 4.50, f"Incidence tail term at exponent <= 4.50: {(na, nb, p)}"'),
    ("A", "part += t_fac * mp.iv.mpf(absv_f) * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_ANG, p, c_arg)", -1,
     'assert nu_iv.a > 3.50, f"Angle tail term at exponent <= 3.50: {(na, nb, p)}"'),
    ("A", "part += t_fac * mp.iv.mpf(absv_f) * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_ANG, p, c_arg)", +1,
     "C_ang_real += t_fac * mp.iv.mpf(absv_f) * sup_r_delta_log_p(R_sec, nu_iv - ALPHA_ANG, p)"),
    ("A", 'for t_name, t_list, t_fac in (("num_times_isq_tail", ang_tails, mp.iv.mpf(1)), ("gradient_tail", grad_tails, LIP_N),', +1,
     '("g2_tail", g2_tails, G2_FAC), ("g2sq_tail", g2sq_tails, G2SQ_FAC)):'),
    ("A", "ang_disp_c = mp.iv.mpf(3) * LIP_N * mp.iv.sqrt(mp.iv.mpf(2)) * H_pt", +3, "assert ex_disp_main.a > 0 and ex_disp_sub.a > 0"),
    ("A", 'I_inc = int_r_alpha_ln_p(R_sec, mp.iv.mpf(2) * ALPHA_INC - mp.iv.mpf("6.5"), 0)', +1,
     'I_inc_s = int_r_alpha_ln_p(R_sec, mp.iv.mpf(2) * ALPHA_INC_SUB - mp.iv.mpf("6.5"), 0)'),
    ("A", 'I_ang = int_r_alpha_ln_p(R_sec, mp.iv.mpf(2) * ALPHA_ANG - mp.iv.mpf("4.5"), 0)', +1,
     'I_ang_s = int_r_alpha_ln_p(R_sec, mp.iv.mpf(2) * ALPHA_ANG_SUB - mp.iv.mpf("4.5"), 0)'),
    ("A", 'cap_bnd_ord_sq["ang48"] = [cap_bnd_ord_sq["ang48"][j] + mp.iv.mpf(3) * ang_ord[j] for j in range(4)]', -1,
     'cap_bnd_ord_sq["inc48"] = [cap_bnd_ord_sq["inc48"][j] + inc_ord[j] for j in range(5)]'),
    ("A", "e_y3_sq[ch] = w2 * edge_sobolev_sq_ub(tot_ord, kb_ch, 3)", +1, "e_y4_sq[ch] = w2 * edge_sobolev_sq_ub(tot_ord, kb_ch, 4)"),
    ("A", "wf, t_wf = ray_taylor_eval(g, wt_tab[idx], dx_r, dy_r, NU_CUT)", +2, "inc_tails.extend(t_wf)"),
    ("A", "wyr, t_wy = ray_taylor_eval(g, wyt_tab[idx], dx_r, dy_r, ANG_CUT)", +1, "grad_tails.extend(t_wx); grad_tails.extend(t_wy)"),
    ("A", "wy2, t_wy2 = rs_mul_trunc(g, wyr, wyr, ANG_CUT)", +1, "g2_tails.extend(t_wx2); g2_tails.extend(t_wy2)"),
    ("A", "g2r_sq, t_g2sq = rs_mul_trunc(g, g2r, g2r, ANG_CUT)", +1, "g2sq_tails.extend(t_g2sq)"),
    ("A", "nf_m, t_nf = rs_mul_trunc(g, num_m, isq, ANG_CUT)", +1, "ang_tails.extend(t_nf)"),
]

# Call sites that a row covers in addition to the line of its own fragment: {row id: [(file key, fragment), ...]}.
ALSO_COVERS = {
    "S4": [("A", "wx1, t1 = ltps_mul_trunc(g, wr, cos1, 99.0)"), ("A", "wx2, t2 = ltps_mul_trunc(g, wt, sin1, 99.0)"),
           ("A", "wy1, t3 = ltps_mul_trunc(g, wr, sin1, 99.0)"), ("A", "wy2, t4 = ltps_mul_trunc(g, wt, cos1, 99.0)")],
    "S34": [("A", "j_T1 = ltps_tail_jets(g, p_wy, wxx, PDE_CUT, h_f)"), ("A", "j_T2 = ltps_tail_jets(g, wxwy, wxy, PDE_CUT, h_f)"),
            ("A", "j_T3 = ltps_tail_jets(g, p_wx, wyy, PDE_CUT, h_f)"), ("A", "j_TG = ltps_tail_jets(g, g2, g2, PDE_CUT, h_f)"),
            ("A", "j_txx = ltps_tail_jets(g, wx, wx, PDE_CUT + 1.0, h_f)"), ("A", "j_tyy = ltps_tail_jets(g, wy, wy, PDE_CUT + 1.0, h_f)"),
            ("A", "j_txy = ltps_tail_jets(g, wx, wy, PDE_CUT + 1.0, h_f)")],
    "K18": [("B", "state = build_surrogate_state_fast(surr_data, ltps_data)")],
}

# Routines that truncate a series product or re-expansion, or that enumerate the discarded pairs.
TRUNCATING_ROUTINES = ("ltps_mul_trunc", "rs_mul_trunc", "ray_taylor_eval", "ray_direct_contraction", "ltps_tail_jets",
                       "cap_pde_numerator_enclosure", "ray_fourth_order_crosscheck", "certify_corner_caps_mpiv",
                       "build_surrogate_state_fast")
# Shipped scripts of the certification chain that are scanned for call sites (file key or path).
SCAN_FILES = [
    "experiments/scripts/s20v2_gate20a2a_certify_surrogate.py",
    "experiments/scripts/s20v4_gate20a2a_supplement.py",
    "experiments/scripts/s20v4_diffeo_frame_iv.py",
    "experiments/scripts/s21_gate20a2b_certify_inverse.py",
    "experiments/scripts/s21_gate20a2c_certify_contraction.py",
    "experiments/scripts/s21_gate20b_certify_stability.py",
    "experiments/scripts/s21_stage0_verify.py",
    "experiments/scripts/s22_stage1_verify.py",
    "experiments/scripts/s23_stage2_3_verify.py",
]
# The verification scripts call the same routines in tests; their calls feed no certified bound and are only counted.
VERIFICATION_FILES = [
    "experiments/scripts/s20v2_a1_exact_expansion_identity.py",
    "experiments/scripts/s20v2_a1_subthreshold_witness.py",
]
# Rows whose call deliberately leaves the returned tail unused (the reason is stated in the row).
UNUSED_TAIL_ROWS = ("X3", "X4", "X5", "X6", "X7", "Y5")


def call_sites(rel: str) -> list:
    """(line, routine) of every call of a truncating routine in a source file, found on the token
    stream (comments and string literals cannot produce a hit; definitions are excluded)."""
    import io
    import tokenize
    toks = list(tokenize.generate_tokens(io.StringIO((ROOT / rel).read_text(encoding="utf-8")).readline))
    out = []
    for i, t in enumerate(toks):
        if t.type == tokenize.NAME and t.string in TRUNCATING_ROUTINES and i + 1 < len(toks) and toks[i + 1].string == "(":
            if i > 0 and toks[i - 1].type == tokenize.NAME and toks[i - 1].string == "def":
                continue
            out.append((t.start[0], t.string))
    return out


def frag_line(src: dict, key: str, frag) -> int:
    if isinstance(frag, tuple):
        return src[key].find(frag[0], frag[1], frag[2])
    return src[key].find(frag)


def frag_text(frag) -> str:
    return frag[0] if isinstance(frag, tuple) else frag


def completeness(src: dict, all_rows: list) -> tuple:
    """Every call site of a truncating routine in the scanned chain scripts must be the location of a
    G8 row (or be listed in ALSO_COVERS). Returns (table lines, statistics)."""
    covered: dict = {}
    for rid, key, frag, _what, _acc in all_rows:
        covered.setdefault((src[key].rel, frag_line(src, key, frag)), rid)
    for rid, extra in ALSO_COVERS.items():
        assert any(r[0] == rid for r in all_rows), f"ALSO_COVERS names an unknown row {rid}"
        for key, frag in extra:
            loc = (src[key].rel, src[key].find(frag))
            assert loc not in covered, f"call site {loc} covered twice"
            covered[loc] = rid
    lines = ["| call site | routine called | row |", "| :-- | :-- | :-- |"]
    n_sites = 0
    per_file = {}
    for rel in SCAN_FILES:
        sites = call_sites(rel)
        per_file[rel] = len(sites)
        for ln, name in sites:
            rid = covered.get((rel, ln))
            if rid is None:
                raise RuntimeError(f"{rel}:{ln}: call of {name} is not covered by a G8 row")
            lines.append(f"| `{Path(rel).name}:{ln}` | `{name}` | {rid} |")
            n_sites += 1
    # tails bound to a throw-away name, `want_tail=False` and `degrees=` must be exactly the declared rows
    a_lines = src["A"].lines
    unused_decl = {frag_line(src, r[1], r[2]) for r in all_rows if r[0] in UNUSED_TAIL_ROWS}
    assert len(unused_decl) == len(UNUSED_TAIL_ROWS)
    unused_found = set()
    pat = re.compile(r"^\s*(\w+), (\w+) = (?:ltps_mul_trunc|rs_mul_trunc|ray_taylor_eval)\(")
    for i, ln in enumerate(a_lines, start=1):
        m = pat.match(ln)
        if m is None:
            continue
        tail_name = m.group(2)
        if tail_name.startswith("_") or "want_tail=False" in ln:
            unused_found.add(i)
        else:
            # code of the lines that follow (comments removed), up to the next top-level definition
            later = []
            for nxt in a_lines[i:]:
                if nxt.startswith(("def ", "class ")):
                    break
                later.append(re.sub(r"#.*$", "", nxt))
            assert re.search(r"\b" + re.escape(tail_name) + r"\b", "\n".join(later)), \
                f"{src['A'].rel}:{i}: tail `{tail_name}` is never used after the call"
    for i, ln in enumerate(a_lines, start=1):
        if ("want_tail=False" in ln or "degrees={" in ln) and not ln.lstrip().startswith("#"):
            unused_found.add(i)
    assert unused_found == unused_decl, \
        f"calls with an unused tail differ from the declared rows: {sorted(unused_found ^ unused_decl)}"
    n_verif = {rel: len(call_sites(rel)) for rel in VERIFICATION_FILES}
    return lines, {"n_sites": n_sites, "per_file": per_file, "n_unused_tail_calls": len(unused_found), "verification": n_verif}


# Literals of the manuscript that are not SSOT macros and changed in round R2, round R3, or the R3 domain-coverage update (R3_cov):
# (location, R1 text, R2 text, R3 text, R3_cov text). `None` in the R1 column: the R2 text was already the R1 text;
# `None` in R3 or R3_cov: unchanged in that update (the preceding non-None text is carried forward). The current text
# must occur in paper3/main.tex and no superseded text may occur there.
MANUSCRIPT_LITERALS: list = [
    ("Table of the eight $D_{4h}$ blocks, row $(+++;+)$: tested $\\lambda_h$ and minimum Gershgorin gap / maximum row radius",
     None, r"0.999999986 / 1.35\times 10^{-8}", r"2.199859$ & $0$ & $0.999999986 / 1.37\times 10^{-8}", r"2.199889$ & $0$ & $0.999999986 / 1.33\times 10^{-8}"),
    ("same table, row $(+++;-)$",
     None, r"2.199859$ & $0$ & $0.999999985 / 1.40\times 10^{-8}", None, r"2.199889$ & $0$ & $0.999999986 / 1.37\times 10^{-8}"),
    ("same table, row $(++{-};-)$",
     None, r"2.105704$ & $0$ & $0.999999977 / 2.13\times 10^{-8}", None, r"2.105735$ & $0$ & $0.999999985 / 1.41\times 10^{-8}"),
    ("same table, row $(--+;+)$",
     r"0.999999999 / 9.24\times 10^{-10}", r"0.999999998 / 9.38\times 10^{-10}", r"0.999999999 / 9.02\times 10^{-10}", r"0.999999999 / 7.96\times 10^{-10}"),
    ("same table, row $(--+;-)$",
     r"0.999999998 / 1.21\times 10^{-9}", r"0.999999998 / 1.22\times 10^{-9}", r"0.999999998 / 1.16\times 10^{-9}", r"0.999999999 / 9.55\times 10^{-10}"),
    ("same table, row $(---;+)$",
     r"0.999999999 / 3.30\times 10^{-10}", r"0.999999999 / 3.29\times 10^{-10}", r"0.999999999 / 3.27\times 10^{-10}", r"0.999999999 / 3.52\times 10^{-10}"),
    ("same table, row $(---;-)$",
     r"0.999999999 / 3.04\times 10^{-10}", r"0.999999999 / 3.01\times 10^{-10}", r"0.999999999 / 3.07\times 10^{-10}", r"0.999999999 / 3.01\times 10^{-10}"),
    ("Fig. 2 caption and App. A.5(2): maximum off-diagonal Gershgorin row radius across all blocks (and the three volume-active blocks)",
     None, r"\le 2.13\times 10^{-8}", None, r"\le 1.41\times 10^{-8}"),
    ("coercivity proof, step 3: unrounded value of $c_0$ behind `PubConstCZeroLo`",
     r"0.028683451216\dots", r"0.028683445436\dots", r"0.028683433162\dots", r"0.028657988734\dots"),
    ("App. A.1, Proposition and Step 5(c): frozen inverse norm $\\|L_0^{-1}\\|_{\\mathcal{Y}_3 \\to \\mathcal{X}_{3,W}}$ (two places)",
     None, r"17{,}394.70", None, r"18{,}896.68"),
    ("App. A.1, Step 1: quotient-lift and volume-bump constants $(\\Lambda_{\\mathrm{lift},3}, \\Lambda_{\\mathrm{lift},4})$",
     None, r"\Lambda_{\mathrm{lift},3} \le 1.8484$, $\Lambda_{\mathrm{lift},4} \le 818.89", None, r"\Lambda_{\mathrm{lift},3} \le 1.9531$, $\Lambda_{\mathrm{lift},4} \le 827.89"),
    ("App. A.1, Steps 1--2: volume-bump pairing $\\beta_{\\mathrm{vol}}$ and inf-sup quotient $\\beta_{\\mathrm{vol}}/\\|\\phi_0\\|_{H^1}$",
     None, r"\frac{0.35005}{2.8481}", None, r"\frac{0.35004}{2.8482}"),
    ("App. A.1, Step 2: $A_{1g}$ corner Hardy gradient fraction and congruence--Gershgorin row radius",
     None, r"\max_c\eta_{\mathrm{grad},c} \le 0.1297 < 1", None, r"\max_c\eta_{\mathrm{grad},c} \le 0.1302 < 1"),
    ("App. A.1, Step 2: $A_{1g}$ congruence--Gershgorin maximum row radius",
     None, r"row radius $\le 4.03\times 10^{-9}$", None, r"row radius $\le 4.04\times 10^{-9}$"),
    ("App. A.1, Step 5(b): Reilly--Grisvard corner Hardy fraction $\\eta_{\\mathrm{corner,rg}}$ and $H^2$ bound $M_{2,\\mathrm{dim}}$",
     None, r"\eta_{\mathrm{corner,rg}} \le 0.3251 < 1$, yielding $M_{2,\mathrm{dim}} \le 115.81", None, r"\eta_{\mathrm{corner,rg}} \le 0.3255 < 1$, yielding $M_{2,\mathrm{dim}} \le 121.49"),
    ("App. A.1, Step 5(b): Fermi-collar bulk recovery constants $(C_{\\mathrm{bulk},3}, C_{\\mathrm{bulk},4})$",
     None, r"C_{\mathrm{bulk},3} \le 2.2613$ ($C_{\mathrm{bulk},4} \le 3.5774$", None, r"C_{\mathrm{bulk},3} \le 2.2710$ ($C_{\mathrm{bulk},4} \le 3.5927$"),
    ("App. A.1, Step 5(c): smooth-frame perturbation norm $e_3$",
     None, r"e_3 \le 2.4005\times 10^{-3}", None, r"e_3 \le 2.5324\times 10^{-3}"),
    ("App. A.1, bound on $\\theta_{\\mathrm{res},3}$ (two places)",
     r"3.4411\times 10^{-5}", r"3.4416\times 10^{-5}", None, r"3.7425\times 10^{-5}"),
    ("App. A.1, Step 5(c) and Subsection 5: graded homogeneous inverse triple $(K_{3,\\mathrm{hom},0}, K_{3,\\mathrm{hom},1}, K_{3,\\mathrm{hom,top}})$",
     None, r"(9{,}467.05,\allowbreak 249.91,\allowbreak 12.65)", None, r"(9{,}746.55,\allowbreak 250.19,\allowbreak 12.59)"),
    ("App. A.1, residual enclosure of the smooth-frame conjugacy in $\\mathcal{X}_{3,W} \\to \\mathcal{Y}_3$",
     r"1.9735\times 10^{-9}", r"1.9738\times 10^{-9}", None, r"1.9755\times 10^{-9}"),
    ("Remark on the tested threshold (title in rounds R1/R2: remark on exact rational threshold tuning): direct `binary64` "
     "evaluation of $\\mu_{\\mathrm{cert},B} - 2$ at the logged numbers (a diagnostic of the rounded output, see below)",
     r"these evaluate to $+4.44\times 10^{-16}$ on all eight blocks",
     r"returns $0$ on six blocks and $-2.22\times 10^{-16}$ on the two blocks $(+++;\pm)$",
     r"returns $+4.44\times 10^{-16}$ on seven blocks and $-2.22\times 10^{-16}$ on the block $(++{-};-)$",
     r"returns $0$ on the two blocks $(+++;\pm)$ and $+4.44\times 10^{-16}$ on the remaining six blocks"),
    ("same remark: exact evaluation at the decimal literals of the JSON text (lower bound over the eight blocks; a diagnostic)",
     r"\ge 1.01\times 10^{-16}", r"\ge 5.62\times 10^{-17}", r"\ge 3.63\times 10^{-17}", r"\ge -1.71\times 10^{-17}"),
    ("App. A.1, Step 4: certified lower bound on the minimum nonzero singular value of $M(\\nu_3)$",
     None,
     r"minimum nonzero singular value of $M(\nu_3)$ at least $2.0$",
     r"minimum nonzero singular value of $M(\nu_3)$ at least $1.999999999999999$",
     None),
    ("Fig. 2 caption, App. A.2 remark, and App. A.5(1): algebraic congruence--Gershgorin separation ratio in $(++{-};+)$ (three places)",
     None,
     r"> 1.05\times 10^8",
     r"> 1.06\times 10^8",
     r"> 6.22\times 10^8"),
    ("App. A.2 remark and App. A.5(2): minimum congruence--Gershgorin separation ratio across all eight blocks (two places)",
     None, r"> 4.7\times 10^7\times", None, r"> 7.1\times 10^7\times"),
    ("App. A.5(1): non-certifying midpoint-pencil rigid-translation eigenvalue in $(++{-};+)$",
     None, r"-7.220\times 10^{-4}", None, r"-6.559\times 10^{-4}"),
    ("reproduction run order: leaf count of `S20v2_A1_exact_expansion_identity.json`", "1225/1225", "1689/1689", "2576/2576", "2594/2594"),
    ("reproduction run order: leaf count of `S22_stage1_certificate.json`", None, "494/494", "499/499", None),
    ("reproduction run order: leaf count of `S21_gate20a2b_inverse_certificate.json` (the R1 manuscript still "
     "carried the pre-R1 count; the R1 certificate had 695 leaves)", "659/659", "1333/1333", "1352/1352", "1408/1408"),
    ("reproduction run order: leaf count of `S20v4_gate20a2a_supplement_certificate.json`", None, "139/139", "167/167", None),
    ("reproduction run order: leaf count of `S20v2_gate20a2a_surrogate_certificate.json` (the R1 manuscript still "
     "carried the pre-R1 count; the R1 certificate had 509 leaves)", "268/268", "1195/1195", "3407/3407", "3614/3614"),
]

# Passages of the manuscript changed in round R3 that are not single literals (text of Section 3.4).
MANUSCRIPT_PASSAGES_R3: list = [
    "App. A.1, new item \"Shifted-ray enclosures: fourth Taylor order of $w_f$ and of both gradient components; "
    "remainders of order five\" (the accounting of `" + DOC_RAY_REL + "`), and the reference to it in the item "
    "\"No discarded term\", which in round R2 said that the constants of the Taylor remainders were verified against "
    "bounds of the fifth derivatives. The numbers in the new item are fixed constants of the method (cut-offs, channel "
    "exponents, the constants 1.002, 1.01, 0.52, 0.38, 1/2, 3, the radii 0.72 and 0.74, the exponent 6.5) and four "
    "macros added in round R3 (`PubConstRayEnclPremisePerRayCount`, `PubConstRayEnclPremiseCount`, "
    "`PubConstRayEnclExactItemCount`, `PubConstRayEnclRemRatioHi`).",
    "App. A.1, closing sentence of the same block: `ray_enclosure_cert` and `edge_cap_combination` added to the list "
    "of certificate fields.",
    "Appendix on the Crouzeix-Raviart lower bound, remark on the tested threshold (rewritten). The R2 text said that "
    "the evaluation of the formula for $\\mu_{\\mathrm{cert},B}$ in exact rational arithmetic on the logged `binary64` "
    "values confirms strictly positive slack on every block and that monotonicity guarantees $\\mu_{\\mathrm{cert},B} > 2$ "
    "strictly. That inference is withdrawn: the logged numbers are upper enclosures of the tested shift and of the "
    "constants, so a positive value at the logged numbers does not bound the slack at the tested shift from below. The "
    "R3 text derives the non-strict inequality $\\mu_{\\mathrm{cert},B} \\ge 2$ directly from the interval quotient whose "
    "upper endpoint is the tested shift (positive denominator asserted), states that no strict inequality is claimed or "
    "used, and labels the values computed from the logged numbers (the three macros `PubConstMuCertSlack*` and the two "
    "evaluations in the table above) as diagnostics of the rounded output. The current text gives the "
    "$> 6.22\\times 10^8\\times$ Gershgorin separation ratio for $(++{-};+)$, with $> 7.1\\times 10^7\\times$ across all "
    "eight blocks, matching Figure 2(b). The description of the thin block "
    "in the appendix on the interval cores refers to this remark instead of quoting the rational slack.",
    "App. A.1, Step 4 (linearized slaved-jet compatibility): the minimum nonzero singular value of $M(\\nu_3)$ is quoted "
    "at its validated 169-bit interval congruence-Gershgorin lower bound $\\ge 1.999999999999999$ on $M(\\nu_3)M(\\nu_3)^\\top$ "
    "(tested shift $4 - 10^{-40}$, Sylvester inertia $(9, 3, 0)$) instead of the midpoint eigenvalue $2.0$, and in `R3_cov` "
    "explicitly notes that this inertia certificate combines with the exact rank $9$ established in the surrogate's exact "
    "algebraic layer.",
    "App. A.1, item \"True curve\" (`R3_cov`): the statement of the true-curve displacement bound appends the second-channel "
    "bound (at most $1.5 \\times 10^{-51}\\,r^{2.90}$ on the two $e_{48}$ rays), matching `curve_displacement_coeff_r2p9_ub` "
    "in `ray_shift_cert`.",
    "App. A.2, remark on the tested threshold (`R3_cov`): line references to `s21_gate20b_certify_stability.py` are updated "
    "(`1841--2066`, `2008`, `2020`, `2061`) after the exact contiguous sub-segment `[q_lo, q_hi]` Robin weight refinement "
    "on non-corner curved boundary segments.",
    "App. A.1, true curve and edge asymptotics: the F2 graph foot includes the incidence offset. The two tip "
    "charges and the differentiated pure-edge bounds through $1.5\\times10^{-4}$ are recorded separately.",
    "App. A.2 distinguishes exact binary64 inputs from printed decimal literals. The latter give a negative "
    "diagnostic on both rank-two blocks. Neither diagnostic enters the interval proof.",
    "App. A.5(2) now uses directed radius sums at each rank-one update in all five penalty runs. The earlier "
    "estimate of a deficit from nearest rounding is retired.",
    "Section 2 (existence proof summary and Table 1 caption), Section 6 (Lemma 6.4 proof), and Section 9.2 (TCB item 1): "
    "the independent curved BCC Kelvin Weierstrass-Enneper comparison (`s19a_kelvin_exact_weierstrass_cert.py`) is "
    "disclosed at its actual 103-bit `mpmath.iv` working precision (`iv.dps = 30`, raised to 402-bit / `iv.dps = 120` "
    "for the hypergeometric series coefficients, with 86-bit / `iv.dps = 25` in `s19b_kelvin_certified_stability_ldlt.py`), "
    "and the 8-cell adjacency Fiedler eigenvalue ($\\lambda_2 = 12$) cites its exact rational Laplacian spectrum "
    "$\\{0, 12, 16^{(6)}\\}$ certified in `s22_stage1_verify.py` (Table of concordance) instead of Table 1.",
]
# Fragments that must (resp. must not) occur in paper3/main.tex after round R3.
MANUSCRIPT_NEEDLES_R3: list = [
    r"\emph{Shifted-ray enclosures: fourth Taylor order of $w_f$ and of both gradient components; remainders of order five.}",
    r"\noindent\textbf{Remark on the tested threshold.}",
    r"This inequality is not strict, and no strict inequality $\mu_{\mathrm{cert},B} > 2$ is claimed or used",
    r"\code{ray\_enclosure\_cert}, \code{edge\_cap\_combination}",
    r"plus at most $1.5 \times 10^{-51}\,r^{2.90}$ on the two $e_{48}$ rays (second channel).",
    r"combined with the exact rank $9$ established in the surrogate's exact algebraic layer",
]
MANUSCRIPT_ABSENT_R3: list = [
    "confirms strictly positive slack on every block",
    r"guarantees $\mu_{\mathrm{cert},B} > 2$ strictly",
    "whose constants are verified against rigorous bounds of the fifth derivatives of the series",
]


def esc(text: str) -> str:
    """Escape vertical bars for a Markdown table cell."""
    return text.replace("|", "\\|")


def g8_table(rows: list, src: dict) -> list:
    out = ["| row | location | code | what is truncated or bounded | accounting |", "| :-- | :-- | :-- | :-- | :-- |"]
    for rid, key, frag, what, acc in rows:
        s = src[key]
        out.append(f"| {rid} | `{Path(s.rel).name}:{frag_line(src, key, frag)}` | `{esc(frag_text(frag))}` | {esc(what)} | {esc(acc)} |")
    return out


def macro_generations():
    raw = json.loads((ROOT / HISTORY_REL).read_text(encoding="utf-8"))
    generations = {k: v for k, v in raw.items() if isinstance(v, dict) and "macros" in v}
    assert sum(v["status"] == "current" for v in generations.values()) == 1
    assert all(v["status"] in {"historical", "current"} and v["n_macros"] == len(v["macros"])
               for v in generations.values())
    return generations


def build() -> str:
    src = {"A": Source(SRC_A), "B": Source(SRC_B)}
    cert_a = json.loads((ROOT / CERT_A).read_text())
    cert_b = json.loads((ROOT / CERT_B).read_text())
    cert_id = json.loads((ROOT / CERT_ID).read_text())
    real = cert_a["corner_cap_proof_mpiv"]["interior_tail_cert"]["sectors"]
    cx = cert_b["stage2_c43_remediation_cert"]["cap_polydisk_interior_tail_cert"]["sectors"]
    tail = cert_id["interior_tail_path_check"]
    macros = load_macros((ROOT / MACROS_REL).read_text(encoding="utf-8"))
    hist = macro_generations()
    pre, r1, r2, r3 = hist["pre_R1"]["macros"], hist["R1"]["macros"], hist["R2"]["macros"], hist["R3"]["macros"]
    assert all(hist[k]["status"] == "historical" and hist[k]["n_macros"] == len(hist[k]["macros"]) for k in ("pre_R1", "R1", "R2", "R3"))
    assert ("R3_cov" in hist and hist["R3_cov"]["status"] == "current" and hist["R3_cov"]["n_macros"] == len(macros)
            and hist["R3_cov"]["macros"] == macros and hist["R3_cov"]["macro_file_sha256"] == sha256_file(ROOT / MACROS_REL))

    for key, frag, off, frag2 in NEIGHBOURS:
        ln = src[key].find(frag) + off
        assert frag2 in src[key].lines[ln - 1], f"{src[key].rel}:{ln}: expected {frag2!r}"
    ids = [r[0] for r in ROWS_SHARED + ROWS_REAL + ROWS_COMPLEX]
    assert ids == [f"S{i}" for i in range(1, len(ROWS_SHARED) + 1)] + [f"R{i}" for i in range(1, len(ROWS_REAL) + 1)] \
        + [f"C{i}" for i in range(1, len(ROWS_COMPLEX) + 1)], "row identifiers are not consecutive"

    # ---- cross-checks against the expansion-identity certificate ----
    assert tail["consistent"] and tail["negative_controls"]["all_detected"]
    for name, rec in tail["charge_lines"].items():
        ln = src["A"].find(rec["text"])
        assert ln == rec["source_line"], f"charge line {name}: {ln} != {rec['source_line']}"
    assert tail["tail_paths"]["real sector"]["call_line"] == src["A"].find(ROWS_REAL[3][2])
    assert tail["tail_paths"]["complex polydisk"]["call_line"] == src["B"].find(ROWS_COMPLEX[5][2])
    assert sorted(real) and sorted(cx) and len(real) == 6 and len(cx) == 6

    L: list = []
    add = L.append
    add("# Amendment A1: interior residual accounting (Gate G8, round R2) and SSOT macro changes through round R3 (Gate G9)")
    add("")
    add("This document belongs to the companion verification supplement of Paper 3 (`paper3/supplement/REPRODUCIBILITY.md`).")
    add("It is generated by `paper3/scripts/a1_r2_accounting.py` from the shipped source files, certificates and macro")
    add("files, and the same script, run without arguments, regenerates it and compares it byte for byte. Line numbers")
    add("refer to the shipped files. Upper bounds are rounded up and lower bounds are rounded down.")
    add("")
    add("Round R2 of `docs/specs/S20v2_A1_amendment_log.md` re-examines the bound of the interior residual on the")
    add("innermost corner caps. Nothing in the method, the norm, the hypotheses or the acceptance thresholds was changed.")
    add("Round R3 (`docs/specs/S20v2_A1_R3_shifted_ray_enclosures.md`) re-examines the ray path; its Gate G8 table and the")
    add(f"completeness check of the tables of both documents against the source are in `{DOC_RAY_REL}`. The interior")
    add("routine is the one of round R2; the numbers below are those of the shipped (round R3) certificates.")
    add("The results listed here are the output of the shipped verifiers; they have not been independently reviewed.")
    add("")
    add("## 1. Setting")
    add("")
    add("On a corner sector write `w = w_lo + w_hi` (split at exponent 4.55), `d` for the pressure coefficient and")
    add("")
    add("    N(w) = (1 + w_y^2) w_xx - 2 w_x w_y w_xy + (1 + w_x^2) w_yy + d (1 + w_x^2 + w_y^2)^{3/2}.")
    add("")
    add("The products of the series of `w_lo` are truncated (kept part | discarded tail):")
    add("")
    add("    w_x^2 = wx2 + tau_xx,  w_y^2 = wy2 + tau_yy,  w_x w_y = wxwy + tau_xy          (cap 3.55)")
    add("    G := wx2 + wy2,  E := tau_xx + tau_yy,  G^2 = g2_sq + T_G,")
    add("    (1 + wy2) w_xx = p1 + T_1,  wxwy w_xy = p2 + T_2,  (1 + wx2) w_yy = p3 + T_3   (cap 2.55)")
    add("")
    add("With `R_3(s) = (1 + s)^{3/2} - 1 - (3/2) s - (3/8) s^2` the following identity is exact:")
    add("")
    add("    N(w) =  p1 - 2 p2 + p3 + d (1 + (3/2) G + (3/8) g2_sq)        [A  retained series]")
    add("          + T_1 - 2 T_2 + T_3                                     [B  second-product tails]")
    add("          + (3/8) d T_G                                           [C  squared-energy tail]")
    add("          + tau_yy w_xx - 2 tau_xy w_xy + tau_xx w_yy             [D  Hessian part of the first-product tails]")
    add("          + d ((3/2 + (3/4) G) E + (3/8) E^2)                     [E  pressure part of the first-product tails]")
    add("          + d R_3(G + E)                                          [F  cubic remainder]")
    add("          + N(w) - N(w_lo)                                        [G  high-order part]")
    add("")
    add("One routine, `cap_pde_numerator_enclosure`, bounds every piece. It is called by both tail paths:")
    add("")
    add("- **real sector** (Gate 20A-2A, `certify_corner_caps_mpiv`): `0 < r <= R_sec`, `|theta| <= h_ext`;")
    add("- **complex polydisk** (Gate 20A-2B, `certify_cap_pde_d3_polydisk_iv`): `|r| <= R_cx_max`, `|arg r| <= c_arg`,")
    add("  `|theta| <= h_th_cx`, `|Im theta| <= im_theta`.")
    add("")
    add("## 2. Gate G8 table")
    add("")
    add(f"### 2.1 Shared routine (both tail paths), `{SRC_A}`")
    add("")
    L.extend(g8_table(ROWS_SHARED, src))
    add("")
    add(f"### 2.2 Real sector, `{SRC_A}`")
    add("")
    L.extend(g8_table(ROWS_REAL, src))
    add("")
    add(f"### 2.3 Complex polydisk, `{SRC_B}`")
    add("")
    L.extend(g8_table(ROWS_COMPLEX, src))
    add("")
    add("### 2.4 Charged weights")
    add("")
    add("| weight | charged | required | checked by |")
    add("| :-- | :-- | :-- | :-- |")
    w0 = next(iter(real.values()))["weights"]
    for sec in list(real.values()) + list(cx.values()):
        ww = dict(sec["weights"]); ww.pop("cubic_remainder_denominator")
        w_ref = dict(w0); w_ref.pop("cubic_remainder_denominator")
        assert ww == w_ref, "weights differ between sectors or paths"
    assert all(s["weights"]["cubic_remainder_denominator"] == 16 for s in real.values())
    assert all(s["weights"]["cubic_remainder_denominator"] == 12 for s in cx.values())
    add(f"| `T_1`, `T_2` (mixed), `T_3` | {w0['T1']}, {w0['T2_mixed']}, {w0['T3']} | 1, 2, 1 | guard, row S17 |")
    add(f"| `T_G` | {w0['TG']} | `3 \\|d\\| / 8` | premise `W_TG_ge_3d_over_8` |")
    add(f"| Hessian part of the first-product tails | {w0['hessian_first_tails']} | 1 | assertion next to row S23 |")
    add(f"| pressure part of the first-product tails | {w0['pressure_first_tails']} `\\|d\\|` | `(3/2 + (3/4) sup\\|G\\| + (3/8) sup\\|E\\|) \\|d\\|` | premise `W_PRESS_ge_poly_difference_factor` |")
    add("| cubic remainder | `1/16` (real), `1/12` (complex) | Lagrange remainder (real), binomial tail for `\\|s\\| <= 1/4` (complex) | premise `complex_gradient_energy_le_quarter` |")
    add(f"| second derivatives of `w_hi` | {2 * w0['hi_D2']} | `1 + sup\\|grad w\\|^2` | premise `hi_D2_weight` |")
    add(f"| first derivatives of `w_hi` (Hessian term) | {w0['hi_D1_hessian']} | `2 sqrt(2) R_dom^(nu2 - 1)` | premise `hi_D1_hessian_weight` |")
    add(f"| first derivatives of `w_hi` (pressure term) | {w0['hi_D1_pressure']} | `3 sqrt(1 + sup\\|s\\|) g_sc R_dom` | premise `hi_D1_pressure_weight` |")
    add("")

    def sector_tables(title: str, secs: dict, cert_rel: str, leaf: str) -> None:
        add(f"### {title}")
        add("")
        add(f"Source: `{cert_rel}`, `{leaf}`. Columns A-G are the contributions to `C_pde` (upper bounds).")
        add("")
        add("| sector | `\\|d\\|` | A | B1 | B2 | B3 | C | D | E | F | G | `C_pde` | `C_sub` |")
        add("| :-- | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: |")
        for name in sorted(secs):
            s = secs[name]
            con = s["contributions_to_C_pde_ub"]
            assert s["pressure_part_is_zero"] == (s["abs_pressure_coefficient_ub"] == 0.0)
            if s["pressure_part_is_zero"]:
                assert con["E_pressure_of_first_tails"] == 0.0 and con["F_cubic_remainder"] == 0.0
            cells = [sci(con[k], "up") for k, _ in PIECES]
            add(f"| `{name}` | {sci(s['abs_pressure_coefficient_ub'], 'up', 6)} | " + " | ".join(cells)
                + f" | {sci(s['C_pde_ub'], 'up')} | {sci(s['C_sub_ub'], 'up')} |")
        add("")
        add("Discarded pairs per truncating call (rows S7-S13):")
        add("")
        add("| sector | `t_wx2` | `t_wy2` | `t_wxwy` | `t_g2sq` | `tp1` | `tp2` | `tp3` |")
        add("| :-- | --: | --: | --: | --: | --: | --: | --: |")
        for name in sorted(secs):
            n = secs[name]["n_tail_entries"]
            add(f"| `{name}` | {n['t_wx2']} | {n['t_wy2']} | {n['t_wxwy']} | {n['t_g2sq']} | {n['tp1']} | {n['tp2']} | {n['tp3']} |")
        add("")
        add("Executable premises `lhs <= rhs`. The verifier compares the upper end of the left side with the lower end")
        add("of the right side at 169 bits and stops if the comparison fails. The table lists, for each premise, the sector")
        add("with the smallest certified margin. `lhs` and `rhs` are the outward binary64 roundings stored in the certificate")
        add("(left side rounded up, right side rounded down); `margin` is the certified lower bound of `rhs - lhs`, computed")
        add("on the 169-bit endpoints in interval arithmetic and rounded down. Where the two sides agree to binary64")
        add("precision the stored roundings can cross in the last digit; the margin is the evidence of the comparison.")
        add("")
        names = list(next(iter(secs.values()))["premises"])
        add("| premise | inequality | `lhs` | `rhs` | margin | sector |")
        add("| :-- | :-- | --: | --: | --: | :-- |")
        for pn in names:
            assert all(pn in s["premises"] and s["premises"][pn]["holds"] is True and s["premises"][pn]["margin_lb"] >= 0.0
                       for s in secs.values()), f"premise {pn} not recorded as holding with a non-negative margin"
            worst = min(sorted(secs), key=lambda nm: secs[nm]["premises"][pn]["margin_lb"])
            rec = secs[worst]["premises"][pn]
            if rec["lhs_ub"] > rec["rhs_lb"]:
                assert rec["lhs_ub"] - rec["rhs_lb"] <= 4.5e-16 * abs(rec["rhs_lb"]), f"premise {pn}: stored roundings cross by more than rounding"
            add(f"| `{pn}` | {esc(rec['inequality'])} | {sci(rec['lhs_ub'], 'up', 17)} | {sci(rec['rhs_lb'], 'dn', 17)} | "
                f"{sci(rec['margin_lb'], 'dn', 4)} | `{worst}` |")
        add("")

    sector_tables("2.5 Per-sector accounting, real sector", real, CERT_A, "corner_cap_proof_mpiv.interior_tail_cert.sectors")
    add("Derivative and chart constants on the real sector (row R6). `K_j` required is the smallest constant for which")
    add("the asserted inequality holds with the certified majorants; the charged constants are `K_j = (1, 30, 900)` and")
    add("the area factor 2.5.")
    add("")
    add("| sector | `K_0` req. | `K_1` req. (main / sub) | `K_2` req. (main / sub) | `kappa_hi` | `rho_inv` | `beta` | `jdet` | edge deviation | cap part of `Y_0^(3)` squared | of `Y_0^(4)` squared |")
    add("| :-- | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: |")
    for name in sorted(real):
        s = real[name]
        ch, rq = s["chart_and_weights"], s["chart_and_weights"]["required_constants_ub"]
        assert ch["all_inequalities_hold"] and ch["K_j_charged"] == [1, 30, 900] and ch["area_factor_charged"] == 2.5
        assert max(rq["K0_required_main_ub"], rq["K0_required_sub_ub"]) <= 1.0
        assert max(rq["K1_required_main_ub"], rq["K1_required_sub_ub"]) <= 30.0
        assert max(rq["K2_required_main_ub"], rq["K2_required_sub_ub"]) <= 900.0
        dom = s["domain_real_sector"]
        assert dom["edge_deviation_ub"] < float(dom["angular_margin_TH_EXT"])
        add(f"| `{name}` | {sci(max(rq['K0_required_main_ub'], rq['K0_required_sub_ub']), 'up')} | "
            f"{sci(rq['K1_required_main_ub'], 'up')} / {sci(rq['K1_required_sub_ub'], 'up')} | "
            f"{sci(rq['K2_required_main_ub'], 'up')} / {sci(rq['K2_required_sub_ub'], 'up')} | "
            f"{sci(ch['kappa_hi_ub'], 'up', 6)} | {sci(ch['rho_inv_ub'], 'up', 6)} | {sci(ch['beta_ub'], 'up', 6)} | "
            f"{sci(ch['jdet_ub'], 'up', 6)} | {sci(dom['edge_deviation_ub'], 'up')} | "
            f"{sci(s['Y3_sq_contribution_ub'], 'up')} | {sci(s['Y4_sq_contribution_ub'], 'up')} |")
    add("")
    sector_tables("2.6 Per-sector accounting, complex polydisk", cx, CERT_B,
                  "stage2_c43_remediation_cert.cap_polydisk_interior_tail_cert.sectors")
    add("Domain constants on the complex polydisk (rows C2-C9).")
    add("")
    add("| sector | `rho_z` | image radius | `im_theta` | `\\|theta - theta0\\|` | `h_th_cx` | `c_arg` | `cosh(16 im_theta)` | largest frequency (term / discarded product) | face opening | contribution to the squared `j = 3` norm |")
    add("| :-- | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: |")
    for name in sorted(cx):
        s = cx[name]
        dom = s["domain_complex_polydisk"]
        mm = s["max_angular_frequency"]
        assert dom["polydisk_image_radius_ub"] <= dom["rho_z_ub"] and dom["face_chart_opening_ub"] <= 3.141592653589793
        add(f"| `{name}` | {sci(dom['rho_z_ub'], 'up')} | {sci(dom['polydisk_image_radius_ub'], 'up')} | "
            f"{sci(dom['im_theta_ub'], 'up')} | {sci(dom['re_theta_excursion_ub'], 'up')} | {sci(dom['theta_modulus_h_th_cx_ub'], 'up')} | "
            f"{sci(dom['arg_r_c_arg_ub'], 'up')} | {sci(dom['uniform_angular_factor_cosh_16_im_theta_ub'], 'up')} | "
            f"{sci(mm['single_term'], 'up')} / {sci(mm['discarded_product'], 'up')} | {sci(dom['face_chart_opening_ub'], 'up')} | "
            f"{sci(s['R_int_j3_sq_contribution_ub'], 'up')} |")
    add("")
    add("### 2.7 Tests of the accounting in the expansion-identity verification")
    add("")
    add(f"Source: `{CERT_ID}`, `interior_tail_path_check` (script `s20v2_a1_exact_expansion_identity.py`).")
    add("The signed pieces A-G are evaluated with 50 digits at sample points of a real-sector domain and of a complex")
    add("domain, from the routine's own source block; their sum is compared with `N(w)` evaluated directly, and the")
    add("modulus of each piece with the constant charged for it.")
    add("")
    add("| test series and domain | sample points | largest defect of the identity (relative) | largest `2 \\|T_2\\|` / charge | largest `\\|E piece\\|` / charge | largest `\\|N\\|` / envelope |")
    add("| :-- | --: | --: | --: | --: | --: |")
    for name, r in tail["positive_tests"].items():
        mr = r["max_ratio_piece_over_charge"]
        assert r["all_pieces_within_their_charges"] and r["premises_hold"]
        assert all(v <= 1.0 for v in mr.values()), f"ratio above 1 in {name}"
        add(f"| {name.replace(' | ', ', ')} | {r['n_sample_points']} | {sci(r['signed_identity_max_relative_defect'], 'up', 3)} | "
            f"{sci(mr['B2_mixed_tail_2_T2'], 'up', 4)} | {sci(mr['E_pressure_of_first_tails'], 'up', 4)} | {sci(mr['total'], 'up', 4)} |")
    add("")
    add("Every ratio is at most 1 (checked by the script and again by this generator); an entry printed as")
    add("`1.000e+0` is the upward rounding of a value below 1. On the real-sector domain and on the complex domain")
    add("with per-term angular factors the largest ratio `2 |T_2|` / charge of the series `mixed_tail` is "
        + ", ".join(f"{sci(v, 'dn', 4)} ({k})" for k, v in tail["mixed_tail_sharpness_max_ratio_2T2_over_charge"].items()) + ":")
    add("a charge with weight 1 instead of 2 would be violated there.")
    add("")
    add("Negative controls (each must be detected):")
    add("")
    assert all(v > 0.5 for v in tail["mixed_tail_sharpness_max_ratio_2T2_over_charge"].values())
    add("| control | detected |")
    add("| :-- | :-- |")
    for name, r in tail["negative_controls"]["controls"].items():
        assert r["detected"]
        add(f"| {name.replace(' | ', ', ')} | yes |")
    add("")
    add("The controls `mixed_tail_charged_once` are run on the real-sector domain and on the complex domain with")
    add("per-term angular factors: with the uniform factor `cosh(16 im_theta)` the complex envelope exceeds the test")
    add("series by more than a factor ten, so that a sampled value cannot violate it; the uniform factor only enlarges")
    add("every charge. The guard of row S17 stops the routine on both domains.")
    add("")

    # ---- Gate G9 ----
    add("## 3. Gate G9: changes of the SSOT macros")
    add("")
    add(f"`paper3/generated/pub_macros.tex` is generated from the certificates. The table compares {len(hist)} generations.")
    add("")
    add("| generation | status | macros | SHA-256 of the macro file |")
    add("| :-- | :-- | --: | :-- |")
    for name, rec in hist.items():
        status = "current (shipped)" if rec["status"] == "current" else "historical"
        add(f"| {name.replace('pre_R1', 'pre-R1')} | {status} | {rec['n_macros']} | `{rec['macro_file_sha256']}` |")
    add("")
    n_old = sum(rec["status"] == "historical" for rec in hist.values())
    add(f"The values of the {n_old} historical generations and the current R3_cov generation are recorded in `{HISTORY_REL}`.")
    add("`R3_cov` updates the bulk/corner-envelope edge-segment and cell-radius domain-coverage split (`r_3D >= 0.02` bulk,")
    add("`r_3D <= 0.022` corner envelope, `r_ub >= 0.02` / `0.14` cell thresholds, and exact contiguous sub-segment Robin")
    add("enclosures across LTPS knots). The current generation includes the F2 corrections in the ray accounting document, the weighted inverse norm bounds, directed penalty sums and interval quadrature updates.")
    add("A value labelled *historical* is superseded; where it differs from the current value it is not a bound claimed")
    add("by the shipped manuscript or certificates. Comment lines of the macro file are not compared.")
    add("")

    def transition(tag: str, old: dict, new: dict, old_label: str, new_label: str, extra_current: dict | None) -> None:
        changed = [k for k in old if k in new and old[k] != new[k]]
        added = [k for k in new if k not in old]
        removed = [k for k in old if k not in new]
        add(f"### {tag}")
        add("")
        add(f"{len(old)} macros before, {len(new)} after: {len(changed)} changed, {len(added)} added, {len(removed)} removed, "
            f"{len(old) - len(changed) - len(removed)} unchanged.")
        add("")
        if changed:
            head = f"| macro | {old_label} | {new_label} |"
            if extra_current is not None:
                head += " still the current value |"
            add(head)
            add("| :-- | :-- | :-- |" + (" :-- |" if extra_current is not None else ""))
            for k in changed:
                row = f"| `{k}` | `{old[k]}` | `{new[k]}` |"
                if extra_current is not None:
                    row += (" yes |" if extra_current.get(k) == new[k] else " no |")
                add(row)
            add("")
        add("Added: " + ("none." if not added else ""))
        if added:
            add("")
            add(f"| macro | {new_label} |")
            add("| :-- | :-- |")
            for k in added:
                add(f"| `{k}` | `{new[k]}` |")
        add("")
        add("Removed: " + ("none." if not removed else ""))
        if removed:
            add("")
            add(f"| macro | {old_label} |")
            add("| :-- | :-- |")
            for k in removed:
                add(f"| `{k}` | `{old[k]}` |")
        add("")

    transition("3.1 Pre-R1 to R1", pre, r1, "pre-R1 value (historical)", "R1 value (historical)", macros)
    transition("3.2 R1 to R2", r1, r2, "R1 value (historical)", "R2 value (historical)", macros)
    transition("3.3 R2 to R3", r2, r3, "R2 value (historical)", "R3 value (historical)", macros)
    transition("3.4 R3 to R3_cov", r3, macros, "R3 value (historical)", "R3_cov value (current)", None)

    add("### 3.5 Manuscript literals that are not macros")
    add("")
    # The manuscript source ships in the LaTeX source archive, not in the verification archive: the
    # table is checked against main.tex wherever main.tex is present, and is static text otherwise.
    tex_path = PAPER3 / "main.tex"
    tex = tex_path.read_text(encoding="utf-8") if tex_path.is_file() else None
    add("Numbers written directly in `paper3/main.tex` (shipped in the LaTeX source archive) that follow the "
        "certificates and changed in round R2, round R3, or the `R3_cov` domain-coverage update. A dash in the R1 "
        "column means that the R2 text was already the R1 text; a dash in the R3 or `R3_cov` column means that update "
        "did not change the text, so that the preceding text is carried forward. Where `paper3/main.tex` is present, "
        "the checker confirms that each current text occurs in it and that no superseded text does.")
    add("")
    add("| location | R1 text (historical) | R2 text | R3 text | R3_cov text | current |")
    add("| :-- | :-- | :-- | :-- | :-- | :-- |")
    n_r3 = 0
    n_r3c = 0
    for loc, r1_t, r2_t, r3_t, r3c_t in MANUSCRIPT_LITERALS:
        after_r3 = r2_t if r3_t is None else r3_t
        cur = after_r3 if r3c_t is None else r3c_t
        assert (r3_t is None or r3_t != r2_t) and (r3c_t is None or r3c_t != after_r3), f"void literal row: {loc!r}"
        assert cur != r1_t, f"current equals R1 in row: {loc!r}"
        n_r3 += r3_t is not None
        n_r3c += r3c_t is not None
        if tex is not None:
            assert cur in tex, f"current manuscript literal not found: {cur!r}"
            for old_t in (r1_t, r2_t, r3_t):
                assert old_t is None or old_t == cur or old_t not in tex, f"superseded manuscript literal still present: {old_t!r}"
        cur_lbl = "R3_cov" if r3c_t is not None else ("R3" if r3_t is not None else "R2")
        r2_cell = f"`{esc(r2_t)}`" + (" (historical)" if (r3_t is not None or r3c_t is not None) else "")
        r3_cell = "-" if r3_t is None else (f"`{esc(r3_t)}`" + (" (historical)" if r3c_t is not None else ""))
        r3c_cell = "-" if r3c_t is None else f"`{esc(r3c_t)}`"
        add(f"| {esc(loc)} | " + ("-" if r1_t is None else f"`{esc(r1_t)}`")
            + f" | {r2_cell} | {r3_cell} | {r3c_cell} | {cur_lbl} text |")
    add("")
    add("Round R2 also added one item to App. A.1 of the manuscript (\"Interior residual: one routine for both "
        "domains; every tail charged with its multiplicity\") and the sentences that refer to it. That item "
        "states the accounting of Section 1 of this document; the numbers in it are fixed constants of the "
        "method (the weights, the factor 1.51, the derivative constants (1, 30, 900), the area factor 2.5, the "
        "exponent thresholds), and it quotes no certified output value.")
    add("")
    add("Round R3 and `R3_cov` changed the following passages of the manuscript in addition to the literals above "
        f"({n_r3} rows changed in R3, {n_r3c} rows changed in `R3_cov`).")
    add("")
    for item in MANUSCRIPT_PASSAGES_R3:
        add(f"- {item}")
    if tex is not None:
        assert "Interior residual: one routine for both domains; every tail charged with its multiplicity." in tex
        for needle in MANUSCRIPT_NEEDLES_R3:
            assert needle in tex, f"R3 manuscript passage not found: {needle!r}"
        for needle in MANUSCRIPT_ABSENT_R3:
            assert needle not in tex, f"superseded R2 manuscript wording still present: {needle!r}"
    add("")
    return "\n".join(L) + "\n"


def build_ray() -> str:
    """Round R3 document: Gate G8 accounting of the shifted-ray path and completeness of both documents."""
    src = {"A": Source(SRC_A), "B": Source(SRC_B), "D": Source(SRC_D), "F": Source(SRC_F)}
    cert_a = json.loads((ROOT / CERT_A).read_text())
    cert_id = json.loads((ROOT / CERT_ID).read_text())
    cap = cert_a["corner_cap_proof_mpiv"]
    enc = cap["ray_enclosure_cert"]
    rays = enc["rays"]
    shift = cap["ray_shift_cert"]["rays"]
    comb = cap["edge_cap_combination"]["channels"]
    rchk = cert_id["ray_fourth_order_check"]
    ray_rows = ROWS_RAY_HELPERS + ROWS_RAY_XCHECK + ROWS_RAY_BLOCK + ROWS_RAY_CONSUMERS
    all_rows = ROWS_SHARED + ROWS_REAL + ROWS_COMPLEX + ray_rows

    for prefix, rows in (("H", ROWS_RAY_HELPERS), ("X", ROWS_RAY_XCHECK), ("Y", ROWS_RAY_BLOCK), ("K", ROWS_RAY_CONSUMERS)):
        assert [r[0] for r in rows] == [f"{prefix}{i}" for i in range(1, len(rows) + 1)], "row identifiers are not consecutive"
    for key, frag, off, frag2 in NEIGHBOURS_RAY:
        ln = src[key].find(frag) + off
        assert frag2 in src[key].lines[ln - 1], f"{src[key].rel}:{ln}: expected {frag2!r}"

    # ---- cross-checks between the certificates and the source ----
    labels = sorted(rays)
    assert labels == sorted(shift) == sorted(enc["active_rays"]) and len(labels) == enc["n_rays"] == 6
    common_prems = {
        "actual_shift_below_legacy_bound", "arclength_disk_mapping", "arclength_distortion",
        "cap_arclength_range", "cubic_remainder_charge", "cubic_remainder_constant",
        "g2_tail_weight", "g2sq_tail_weight", "gradient_bound_on_neighbourhood",
        "hessian_bound_on_neighbourhood", "high_mode_weight", "kept_gradient_in_polydisk",
        "lipschitz_constant_of_normal_map", "neighbourhood_ratio_small", "numerator_bound",
        "taylor5_w_remainder_charge", "true_curve_in_neighbourhood", "two_sheet_contraction_constant",
    }
    edge_extra_prems = {
        "e48": {"inc_chart_contraction", "implicit_segment_in_neighbourhood"},
        "e8": {"e8_inc_chart_factor_le_one", "implicit_segment_in_neighbourhood"},
        "e12": {"mirror_angle_projection_factor_le_one"},
        "e24": {"mirror_angle_projection_factor_le_one"},
    }
    for lb in labels:
        assert set(rays[lb]["premises"]) == common_prems | edge_extra_prems[rays[lb]["edge"]], \
            f"unexpected premise set on {lb}: {list(rays[lb]['premises'])}"
    assert enc["n_premises_per_ray"] == {lb: len(rays[lb]["premises"]) for lb in labels}
    assert enc["n_premises"] == sum(len(rays[lb]["premises"]) for lb in labels)
    prem_names = []
    for lb in labels:
        for pn in rays[lb]["premises"]:
            if pn not in prem_names:
                prem_names.append(pn)
    const = enc["constants"]
    assert const["RAY_TAYLOR_ORDER"] == 4 and const["RAY_CUT_MARGIN"] >= 4.0 and const["RAY_XCHECK_CUT_MARGIN"] > const["RAY_CUT_MARGIN"]
    assert const["NU_CUT"] == 4.55 and const["ANG_CUT"] == 3.55
    assert rchk["consistent"] and rchk["negative_controls"]["all_detected"]
    assert rchk["taylor_order_w_and_both_gradient_components"] == 4
    for text, ln in rchk["source"]["remainder_charge_lines"].items():
        hits = [i + 1 for i, s in enumerate(src["A"].lines) if re.sub(r"\s+#.*$", "", s.strip()) == text]
        assert hits == [ln], f"remainder charge line {text!r}: {hits} != {ln}"
    for text, ln in rchk["source"]["chart_and_rounding_lines"].items():
        hits = [i + 1 for i, s in enumerate(src["A"].lines) if re.sub(r"\s+#.*$", "", s.strip()) == text]
        assert hits == [ln], f"chart/rounding line {text!r}: {hits} != {ln}"
    assert rchk["source"]["stage4_k5_cap_call_line"] == frag_line(src, "B", ROWS_RAY_CONSUMERS[-1][2])
    for expr, rec in rchk["source"]["powers_of_the_outer_radius"].items():
        for ln in rec["lines"]:
            assert expr in src["A"].lines[ln - 1], f"power of the outer radius {expr!r} not on line {ln}"

    L: list = []
    add = L.append
    add("# Amendment A1, round R3: shifted-ray enclosures, accounting of the ray path (Gate G8)")
    add("")
    add("This document belongs to the companion verification supplement of Paper 3 (`paper3/supplement/REPRODUCIBILITY.md`).")
    add("It is generated by `paper3/scripts/a1_r2_accounting.py` from the shipped source files and certificates, and the")
    add("same script, run without arguments, regenerates it and compares it byte for byte. Line numbers refer to the")
    add("shipped files. Upper bounds are rounded up and lower bounds are rounded down.")
    add("")
    add("Round R3 (`docs/specs/S20v2_A1_R3_shifted_ray_enclosures.md`) re-examines the enclosures of the incidence and")
    add("angle residuals on the innermost tips of the triple curves (the ray path of `certify_corner_caps_mpiv`, Gate")
    add("20A-2A). Nothing in the method, the norm, the hypotheses or the acceptance thresholds was changed. The interior")
    add(f"path is documented in `{DOC_REL}`; Section 4 below checks the completeness of the tables of both documents")
    add("against the source. The results listed here are the output of the shipped verifiers; they have not been")
    add("independently reviewed.")
    add("")
    add("## 1. Setting")
    add("")
    add("On an active ray `k` of a corner the triple curve is `X(z) = z r_k + D(z)`, `D` orthogonal to `r_k`. For an")
    add("incident sheet `f` (graph of `w_f = w_lo,f + w_hi,f`, split at exponent 4.55, over its sector plane) the foot")
    add("point is `(x, y) = z (cos th_f, sin th_f) + (dx_f, dy_f)` with the shift components `dx_f = D . b_f`,")
    add("`dy_f = D . w_f`. The two boundary residuals are")
    add("")
    add("    inc(z)   = sum_f sigma_f w_f(x, y),")
    add("    ang_m(z) = sum_f sigma_f N_m(grad w_f(x, y)),   N_m(p) = (n_m - p_x b_m - p_y w_m) (1 + p_x^2 + p_y^2)^(-1/2).")
    add("")
    add("For `F` in `{w_lo, d_x w_lo, d_y w_lo}` the certifier expands in the shift about the ray point,")
    add("")
    add("    F(x, y) = sum_{a + b <= 4} T_ab(z) dx^a dy^b + R_5,      T_ab = d_x^a d_y^b F / (a! b!) on the ray,")
    add("    |R_5| <= sum_{a + b = 5} sup |d_x^a d_y^b F| / (a! b!) |dx|^a |dy|^b      (supremum over the Taylor segment).")
    add("")
    add("With `u = nu2` (1.644 < u < 1.645) every exponent of `w_lo` and of the shift is at least `u`. A term of degree")
    add("`n` in the shift has radial exponent at least `(u - j - n) + n u`, `j = 0` for `w` and `j = 1` for a gradient")
    add("component:")
    add("")
    add("    degree 4 of a gradient component:              5 u - 5 = 3.22 < 3.50    kept explicitly (rounds R1/R2 stopped at degree 3")
    add("                                                                            and charged this term with the power 5 u - 4)")
    add("    remainder R_5 of a gradient component (D^6 w): 6 u - 6 = 3.87 > 3.50")
    add("    remainder R_5 of w (D^5 w):                    6 u - 5 = 4.87 > 4.50")
    add("")
    add("The kept series are truncated at 4.55 (`w`, incidence, shift) and 3.55 (gradient, angle sum); shift powers and")
    add("cross products are truncated at the final cut + 4. The residual on the tip is bounded in two channels,")
    add("`|z|^4.50` and `|z|^2.90` (incidence), `|z|^3.50` and `|z|^1.90` (angle), on the complex disk family")
    add("`|z| <= R_disk`, `|arg z| <= c_arg`, and enters the weighted edge norms through the Leibniz-Cauchy estimate.")
    add("")
    add("## 2. Gate G8 table of the ray path")
    add("")
    add(f"### 2.1 Truncating routines, suprema and remainder helpers, `{SRC_A}`")
    add("")
    L.extend(g8_table(ROWS_RAY_HELPERS, src))
    add("")
    add(f"### 2.2 Fourth-order cross-checks, `{SRC_A}`")
    add("")
    L.extend(g8_table(ROWS_RAY_XCHECK, src))
    add("")
    add(f"### 2.3 Ray block of `certify_corner_caps_mpiv`, `{SRC_A}`")
    add("")
    L.extend(g8_table(ROWS_RAY_BLOCK, src))
    add("")
    add("### 2.4 Consumers of the ray bounds")
    add("")
    add(f"File of each row: `{SRC_A}` (rows K1-K13, K16), `{SRC_D}` (rows K14, K17), `{SRC_B}` (rows K15, K18, K20), `{SRC_F}` (row K19).")
    add("")
    L.extend(g8_table(ROWS_RAY_CONSUMERS, src))
    add("")

    # ---- certified numbers ----
    add("## 3. Certified numbers")
    add("")
    add(f"Source: `{CERT_A}`, `corner_cap_proof_mpiv.ray_enclosure_cert`, `.ray_shift_cert`, `.edge_cap_combination`.")
    add("")
    add("### 3.1 Constants")
    add("")
    cc = rays[labels[0]]["charged_constants"]
    assert all(rays[lb]["charged_constants"] == cc for lb in labels)
    add("| constant | value | role |")
    add("| :-- | :-- | :-- |")
    add(f"| `RAY_TAYLOR_ORDER` | {const['RAY_TAYLOR_ORDER']} | Taylor order of the tables of `w`, `d_x w`, `d_y w` |")
    add(f"| `RAY_CUT_MARGIN` | {const['RAY_CUT_MARGIN']} | intermediate cut = final cut + margin |")
    add(f"| `RAY_XCHECK_CUT_MARGIN` | {const['RAY_XCHECK_CUT_MARGIN']} | higher intermediate cut of the cross-checks |")
    add(f"| `RAY_XCHECK_TOL` | {const['RAY_XCHECK_TOL']} | tolerance of the cross-checks |")
    add(f"| `NU_CUT`, `ANG_CUT` | {const['NU_CUT']}, {const['ANG_CUT']} | final cuts |")
    add(f"| `RAY_NBHD_FACTOR`, `RAY_NBHD_PAD`, `RAY_NBHD_MAX` | {const['RAY_NBHD_FACTOR']}, {const['RAY_NBHD_PAD']}, {const['RAY_NBHD_MAX']} "
        "| neighbourhood ratio `delta_nb = 2 delta_shift + 1e-12`, asserted `<= 1e-3` |")
    roles = {"RAY_NUM_FAC": "bound of the numerator `n_m - p_x b_m - p_y w_m` (premise `numerator_bound`)",
             "RAY_CX_MARGIN": "margin of the Hessian bound on the neighbourhood (premise `hessian_bound_on_neighbourhood`) and of the legacy dominations",
             "RAY_LIP_N": "Lipschitz constant of the normal map (premise `lipschitz_constant_of_normal_map`)",
             "RAY_G2_FAC": "weight of the discarded part of `w_x^2 + w_y^2` (premise `g2_tail_weight`)",
             "RAY_G2SQ_FAC": "weight of the discarded part of its square (premise `g2sq_tail_weight`)",
             "RAY_CUBIC_FAC": "cubic remainder constant (premise `cubic_remainder_constant`)",
             "RAY_W_HI": "weight of every high-order term at the shifted point (premise `high_mode_weight`)"}
    assert set(roles) == set(cc)
    for name in cc:
        add(f"| `{name}` | {cc[name]} | {roles[name]} |")
    add("")
    add("The charged constants are those of rounds R1 and R2. In those rounds they were justified in comments; each is")
    add("now the right-hand side of an executable premise.")
    add("")
    add("### 3.2 Executable premises")
    add("")
    add("Each premise `lhs <= rhs` is checked on every active ray to which it applies (18 common premises on all 6 rays, plus")
    add("the edge-specific chart/projection premises on `e48`, `e8`, and `e12`/`e24`): the verifier compares the upper end of")
    add("the left side with the lower end of the right side at 169 bits and stops if the comparison fails. The table lists, for")
    add("each premise, the number of active rays carrying it and the ray with the smallest certified margin. `lhs` and `rhs` are")
    add("the outward binary64 roundings stored in the certificate; `margin` is the certified lower bound of `rhs - lhs`, rounded down.")
    add("")
    pcounts = sorted({len(rays[lb]["premises"]) for lb in labels})
    pcount_str = str(pcounts[0]) if len(pcounts) == 1 else f"{pcounts[0]}--{pcounts[-1]}"
    per_ray_detail = ", ".join(f"`{lb}`: {len(rays[lb]['premises'])}" for lb in labels)
    add(f"{pcount_str} premises per ray ({per_ray_detail}), "
        f"{enc['n_premises']} in total; smallest margin {sci(enc['min_premise_margin_lb'], 'dn', 4)}.")
    add("")
    add("| premise | rays | inequality | `lhs` | `rhs` | margin | ray |")
    add("| :-- | --: | :-- | --: | --: | --: | :-- |")
    min_margin = None
    for pn in prem_names:
        holders = [lb for lb in labels if pn in rays[lb]["premises"]]
        assert holders and all(rays[lb]["premises"][pn]["holds"] is True and rays[lb]["premises"][pn]["margin_lb"] >= 0.0 for lb in holders), \
            f"ray premise {pn} not recorded as holding with a non-negative margin"
        assert len({rays[lb]["premises"][pn]["inequality"] for lb in holders}) == 1
        worst = min(holders, key=lambda lb: rays[lb]["premises"][pn]["margin_lb"])
        rec = rays[worst]["premises"][pn]
        if rec["lhs_ub"] > rec["rhs_lb"]:
            assert rec["lhs_ub"] - rec["rhs_lb"] <= 4.5e-16 * abs(rec["rhs_lb"]), f"ray premise {pn}: stored roundings cross by more than rounding"
        min_margin = rec["margin_lb"] if min_margin is None else min(min_margin, rec["margin_lb"])
        add(f"| `{pn}` | {len(holders)} | {esc(rec['inequality'])} | {sci(rec['lhs_ub'], 'up', 17)} | {sci(rec['rhs_lb'], 'dn', 17)} | "
            f"{sci(rec['margin_lb'], 'dn', 4)} | `{worst}` |")
    assert min_margin == enc["min_premise_margin_lb"]
    lb_min = min(labels, key=lambda lb: min(rec["margin_lb"] for rec in rays[lb]["premises"].values()))
    assert rays[lb_min]["edge"] == "e8" and shift[lb_min]["true_curve"].startswith("exact fixed point")
    add("")
    add(f"The smallest margin belongs to the ray on the three-fold axis (`{lb_min}`), where the shift vanishes by symmetry")
    add("and both sides of the comparisons that involve the shift are themselves tiny.")
    add("")
    add("### 3.3 Rays, incident sheets, coverage and term counts")
    add("")
    add("| ray | true curve | incident sheets | tip sectors | `z_tip` | kept inc. (zero by G3 / sub / main) | kept angle (zero by G3 / sub / main) | discarded pairs (inc / grad / ang / g2 / g2sq) |")
    add("| :-- | :-- | :-- | :-- | --: | :-- | :-- | :-- |")
    for lb in labels:
        r, s = rays[lb], shift[lb]
        assert r["taylor_order_w_and_both_gradient_components"] == 4 and r["intermediate_cut_margin"] == const["RAY_CUT_MARGIN"]
        assert all(max(v, default=0) <= 4 for v in r["table_orders_present"].values())
        kc, nt = r["kept_coefficients"], s["n_tail_terms"]
        sheets = "; ".join(f"{k}: {v}" for k, v in r["incident_sheets"].items())
        add(f"| `{lb}` | {s['true_curve']} | {sheets} | {', '.join(str(t) for t in r['tip_sectors'])} | {sci(r['z_tip_ub'], 'up')} | "
            f"{kc['inc_zero_G3']} / {kc['inc_sub']} / {kc['inc_main']} | {kc['ang_zero_G3']} / {kc['ang_sub']} / {kc['ang_main']} | "
            f"{nt['inc']} / {nt['grad']} / {nt['ang']} / {nt['g2']} / {nt['g2sq']} |")
    add("")
    add("### 3.4 Neighbourhood and channel constants")
    add("")
    add("| ray | `eps_s` | `delta_shift` | `delta_nb` | `eta` | `kappa` | `R_disk` | inc. `\\|z\\|^4.50` | inc. `\\|z\\|^2.90` | angle `\\|z\\|^3.50` | angle `\\|z\\|^1.90` |")
    add("| :-- | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: |")
    for lb in labels:
        r, s = rays[lb], shift[lb]
        nbh, ch = r["neighbourhood"], r["channels"]
        add(f"| `{lb}` | {sci(s['eps_s_ub'], 'up')} | {sci(nbh['delta_shift_ub'], 'up')} | {sci(nbh['delta_nb_ub'], 'up')} | "
            f"{sci(nbh['eta_ub'], 'up')} | {sci(nbh['kappa_ub'], 'up')} | {sci(nbh['R_disk_ub'], 'up')} | {sci(ch['Mh_inc_main_ub'], 'up')} | "
            f"{sci(ch['Mh_inc_sub_ub'], 'up')} | {sci(ch['Mh_ang_main_ub'], 'up')} | {sci(ch['Mh_ang_sub_ub'], 'up')} |")
    add("")
    add("The channel constants are the final ones (after the displacement to the true curve and the change of variable")
    add("to the arclength). The sub-channels include kept coefficients below the main exponents and the associated displacement terms.")
    add("")
    add("#### F2 evaluation on e48 (Y40–Y47)")
    add("")
    add("C99 keeps the face coordinates of X and changes its height by g_inc. The F2 foot is pi_c(X-p) + g_inc pi_c(N20).")
    add("The normal increment is split using the common integrated chart denominator and normal differential along the implicit segment.")
    add("These upper bounds precede arclength and frame conversion for both real suprema and complex disks.")
    add("")
    add("| ray | tip cutoff | main charge | sub charge | consumer |")
    add("| :-- | --: | --: | --: | :-- |")
    inv = json.loads((ROOT / CERT_B).read_text())
    k5 = inv["stage2_c43_remediation_cert"]["f2_foot_offset_k5"]
    assert set(k5) == {lb for lb in labels if rays[lb]["edge"] == "e48"}
    for lb in sorted(k5):
        for cut, charge, use in (("1e-7", rays[lb]["chart_and_frame_factors"]["f2_foot_offset"], "Y3, Y4, sup"),
                                 ("1.8e-7", k5[lb], "K=5")):
            assert min(charge["main_ub"], charge["sub_ub"], charge["main_excess_lb"], charge["sub_excess_lb"]) > 0
            add(f"| `{lb}` | {cut} | {sci(charge['main_ub'], 'up')} | {sci(charge['sub_ub'], 'up')} | {use} |")
    add("")
    add("Step 3 uses full series on 0 < r <= 1.5e-4 independently of these tips. Here r is the axial parameter,")
    add("p = nu2 at 24k and 2 at 16i. Offset and derivative coefficients multiply r^p and r^(p-1).")
    add("The last columns bound the shifted conormal curvature error and its radial derivative after factoring")
    add("r^(nu3-2) and r^(nu3-3). Only the surrogate uses the derivative. Geodesic curvature uses X'' and the normalized conormal.")
    add("")
    add("| ray | wedge | offset | derivative | chart denominator lower | cross norm lower | curvature | derivative |")
    add("| :-- | :-- | --: | --: | --: | --: | --: | --: |")
    for name, table in (("surrogate", cap["ray_shift_cert"]["edge_asymptotics_e48_two_sheet"]["F2_chart_bounds"]),
                        ("inverse", inv["sharp_corner_edge_diffs_r_le_0p065"]["F2_chart_bounds"])):
        assert set(table) == {"e48@24k", "e48@16i"}
        for lb, v in sorted(table.items()):
            assert v["den_lb"] > 0 and v["cross_norm_lb"] > 0 and v["chart_lipschitz_ub"] < 1
            assert v["foot_relative_deviation_ub"] < v["sin_wedge_lb"]
            derivative = sci(v["kappa_prime_shift_coeff_ub"], "up") if name == "surrogate" else "unused"
            add(f"| `{lb}` | {name} | {sci(v['offset_coeff_ub'], 'up')} | {sci(v['offset_prime_coeff_ub'], 'up')} | "
                f"{sci(v['den_lb'], 'dn', 7)} | {sci(v['cross_norm_lb'], 'dn', 8)} | {sci(v['kappa_shift_coeff_ub'], 'up')} | {derivative} |")
    add("")
    add("### 3.5 Order-5 remainders")
    add("")
    add("| ray | exponent of `R_5 w` (lower bound) | of `R_5 grad w` | `sum_f R_5 w_f` required | charged | `sum_f (R_5 d_x w_f + R_5 d_y w_f)` required | charged (`LIP_N` times required) | cubic remainder charged |")
    add("| :-- | --: | --: | --: | --: | --: | --: | --: |")
    for lb in labels:
        r = rays[lb]
        pw, rc = r["remainder_radial_powers"], r["remainder_coefficients_ub"]
        assert pw["w"]["exponent_pair_na_nb"] == [-5, 6] and pw["gradient"]["exponent_pair_na_nb"] == [-6, 6]
        assert pw["w"]["channel"] == "4.50" and pw["gradient"]["channel"] == "3.50"
        assert pw["w"]["excess_over_channel_lb"] > 0 and pw["gradient"]["excess_over_channel_lb"] > 0
        assert rc["taylor5_w_required_sum"] <= rc["taylor5_w_charged"]
        assert rc["taylor5_gradient_required_sum_both_components"] <= rc["taylor5_gradient_charged_LIP_N_times_required"] or \
            rc["taylor5_gradient_required_sum_both_components"] == 0.0
        add(f"| `{lb}` | {sci(pw['w']['exponent_lb'], 'dn', 6)} | {sci(pw['gradient']['exponent_lb'], 'dn', 6)} | "
            f"{sci(rc['taylor5_w_required_sum'], 'up')} | {sci(rc['taylor5_w_charged'], 'up')} | "
            f"{sci(rc['taylor5_gradient_required_sum_both_components'], 'up')} | {sci(rc['taylor5_gradient_charged_LIP_N_times_required'], 'up')} | "
            f"{sci(rc['cubic_charged'], 'up')} |")
    add("")
    add("Per sheet, the suprema of the fifth and sixth derivatives over the neighbourhood and the shift bounds are")
    add("recorded in the certificate (`rays.*.per_sheet`). The exponents are those of `6 nu2 - 5` and `6 nu2 - 6`;")
    add("both exceed their channels (4.50 and 3.50), so the remainders carry positive powers of `R_disk` only.")
    add("")
    add("### 3.6 Parts of the angle constant before the displacement (coefficient of `|z|^3.50`)")
    add("")
    parts = list(shift[labels[0]]["Mh_ang_parts_ub"])
    assert all(list(shift[lb]["Mh_ang_parts_ub"]) == parts for lb in labels)
    add("| ray | " + " | ".join(f"`{p}`" for p in parts) + " | total |")
    add("| :-- |" + " --: |" * (len(parts) + 1))
    for lb in labels:
        s = shift[lb]
        vals = [s["Mh_ang_parts_ub"][p] for p in parts]
        assert s["Mh_ang_before_displacement_ub"] <= sum(vals) * (1 + 1e-12) + 1e-300
        add(f"| `{lb}` | " + " | ".join(sci(v, "up") for v in vals) + f" | {sci(s['Mh_ang_before_displacement_ub'], 'up')} |")
    add("")
    add("### 3.7 High-order terms at the shifted point")
    add("")
    add("| ray | terms (`w_hi` and its gradient) | largest exponent | largest frequency | largest log power | largest `theta` power | `F_hi` | weight charged |")
    add("| :-- | --: | --: | --: | --: | --: | --: | --: |")
    for lb in labels:
        h = rays[lb]["high_modes"]
        assert h["weight_charged"] == cc["RAY_W_HI"] and h["F_hi_ub"] * float(cc["RAY_LIP_N"]) <= h["weight_charged"]
        add(f"| `{lb}` | {h['n_terms_w_and_gradients']} | {sci(h['nu_max_ub'], 'up')} | {sci(h['m_max_ub'], 'up')} | {h['p_max']} | "
            f"{h['q_max']} | {sci(h['F_hi_ub'], 'up', 8)} | {h['weight_charged']} |")
    add("")
    add("### 3.8 Fourth-order cross-checks in the certifier (rows X6-X12)")
    add("")
    add("Per ray: three incident sheets times `w`, `d_x w`, `d_y w`.")
    add("")
    add("| ray | items | nonzero degree-4 coefficients | leading coefficients nonzero and retained | leading enclosures containing zero | items without series or shift | "
        "higher cut: coefficients compared / largest relative difference | direct contraction: compared / largest difference | leading coefficient: compared / largest difference |")
    add("| :-- | --: | --: | --: | --: | --: | :-- | :-- | :-- |")
    tot_nz = 0
    for lb in labels:
        x = rays[lb]["fourth_order_crosscheck"]
        assert x["all_agree"] is True and x["n_items"] == 9 and x["taylor_order"] == 4

        def cmp_cell(c: dict) -> str:
            if not c.get("n_coefficients_compared"):
                return "0 / -"
            assert c["max_rel_diff_ub"] < const["RAY_XCHECK_TOL"]
            return f"{c['n_coefficients_compared']} / {sci(c['max_rel_diff_ub'], 'up', 3)}"

        tot_nz += x["n_degree4_coefficients_nonzero"]
        add(f"| `{lb}` | {x['n_items']} | {x['n_degree4_coefficients_nonzero']} | {x['n_leading_nonzero_retained']} | "
            f"{x['n_leading_enclosing_zero']} | {x['n_items_without_series_or_shift']} | {cmp_cell(x['higher_cut_comparison'])} | "
            f"{cmp_cell(x['direct_contraction_comparison'])} | {cmp_cell(x['leading_coefficient_comparison'])} |")
    assert tot_nz > 0
    n_rays_nz = sum(1 for lb in labels if rays[lb]["fourth_order_crosscheck"]["n_degree4_coefficients_nonzero"] > 0)
    add("")
    add("A leading contraction whose enclosure contains zero (a shift that vanishes by symmetry, or a planar sheet) is")
    add("compared like every other value; it is never assumed to vanish. Degree-4 coefficients below the final cut that")
    add(f"are nonzero on an individual sheet occur on {n_rays_nz} of the {len(labels)} rays ({tot_nz} coefficients); the three-sheet sums")
    add("are kept in the angle series and charged by absolute value in the channel `|z|^1.90` (row Y19).")
    add("")
    add("### 3.9 Consumers")
    add("")
    add("Per-order cap energies of each ray (inputs of rows K8-K10; `j` is the derivative order):")
    add("")
    add("| ray | cap bound keys | multiplicity (inc / angle) | `(1 + eps_s)^6.5` | incidence `j = 0..4` | angle `j = 0..3` |")
    add("| :-- | :-- | :-- | --: | :-- | :-- |")
    agg: dict = {}
    for lb in labels:
        c = rays[lb]["consumer"]
        mi, ma = c["multiplicity_of_inc_term"], c["multiplicity_of_ang_term"]
        add(f"| `{lb}` | {', '.join('`' + k + '`' for k in c['cap_bnd_keys'])} | {mi} / {ma} | {sci(c['arclength_weight_factor_ub'], 'up', 8)} | "
            + ", ".join(sci(v, "up", 3) for v in c["inc_per_order_energy_ub"]) + " | "
            + ", ".join(sci(v, "up", 3) for v in c["ang_per_order_energy_ub"]) + " |")
        edge = rays[lb]["edge"]
        if edge == "e48":
            targets = (("inc48", c["inc_per_order_energy_ub"], mi), ("ang48", c["ang_per_order_energy_ub"], ma))
        elif edge == "e8":
            targets = (("e8", c["inc_per_order_energy_ub"], mi),)
        else:
            targets = ((edge, c["ang_per_order_energy_ub"], ma),)
        for key, vals, mult in targets:
            acc = agg.setdefault(key, [0.0] * len(vals))
            for j, v in enumerate(vals):
                acc[j] += mult * v
    add("")
    add("Whole-edge combination in `main` (rows K12, K13). `S_t` is the sum over the orders `j <= t` of the energies of")
    add("the C99 edge runs and of the cap tips; the squared edge terms of `Y_0^(3)` and `Y_0^(4)` are")
    add("`w_b^2 * 2 sqrt(S_s S_(s+1))`. The legacy value (interpolated edge runs plus cap bound, rounds R1/R2) is a diagnostic.")
    add("")
    add("| channel | `k_b` | weight | cap energies `j = 0..` | `Y_0^(3)` term squared | legacy diagnostic | `Y_0^(4)` term squared | legacy diagnostic |")
    add("| :-- | --: | --: | :-- | --: | --: | --: | --: |")
    assert sorted(comb) == sorted(agg)
    for chn in sorted(comb):
        c = comb[chn]
        capj = c["cap_per_order_energy_ub"]
        assert len(capj) == len(agg[chn]) == 5 - c["k_b"]
        for j, v in enumerate(capj):
            # the certificate value is the upward rounding of the interval sum over the rays
            assert abs(agg[chn][j] - v) <= 1e-12 * v + 1e-300, f"cap energy of {chn}, order {j}, is not the sum over the rays"
        add(f"| `{chn}` | {c['k_b']} | {c['weight']} | " + ", ".join(sci(v, "up", 3) for v in capj)
            + f" | {sci(c['Y3_sq_whole_edge_interpolation_ub'], 'up')} | {sci(c['Y3_sq_legacy_split_diagnostic'], 'up')} | "
            f"{sci(c['Y4_sq_whole_edge_interpolation_ub'], 'up')} | {sci(c['Y4_sq_legacy_split_diagnostic'], 'up')} |")
    add("")
    add("### 3.10 Tests in the expansion-identity verification")
    add("")
    add(f"Source: `{CERT_ID}`, `ray_fourth_order_check` (script `s20v2_a1_exact_expansion_identity.py`).")
    add("")
    es = rchk["exact"]["statistics"]
    iv_c = rchk["interval_and_source"]["comparisons"]
    rs = rchk["remainder_sample_tests"]
    assert es["n_items"] == 108 and es["n_table_checks"] == 108
    assert es["n_kept_series_identical_at_higher_intermediate_cut"] == 108 and es["n_degree4_direct_contraction_identical"] == 108
    assert es["n_leading_nonzero_retained"] > 0
    add("Exact part (identities in the coefficient ring `R = K(t)_S[c2, c3, dp]`, formal jet symbols; three orbits, four")
    add("rays, three sheets, `w`, `d_x w`, `d_y w`):")
    add("")
    add("| quantity | count |")
    add("| :-- | --: |")
    add(f"| items | {es['n_items']} |")
    add(f"| Taylor tables complete to order 4 | {es['n_table_checks']} |")
    add(f"| kept series identical at the higher intermediate cut | {es['n_kept_series_identical_at_higher_intermediate_cut']} |")
    add(f"| isolated degree-4 part identical to the direct contraction | {es['n_degree4_direct_contraction_identical']} |")
    add(f"| degree-4 coefficients nonzero in `R` | {es['n_degree4_coefficients_nonzero_in_R']} |")
    add(f"| leading coefficients compared (tensor form) | {es['n_leading_compared']} |")
    add(f"| of these: nonzero and retained below the cap | {es['n_leading_nonzero_retained']} |")
    add(f"| of these: zero in `R` | {es['n_leading_zero_in_R']} |")
    add(f"| of these: exponent above the cap (key absent from the kept series) | {es['n_leading_above_cap']} |")
    add(f"| closed form compared (harmonic leading mode) | {es['n_closed_form_compared']} |")
    add(f"| items without a series or without a shift (degree-4 part empty, checked) | {es['n_items_without_series_or_shift']} |")
    add("")
    add("Interval part (the certifier's own ray block and helpers at rational test values, against the exact port):")
    add("")
    add("| comparison | series | coefficients | largest absolute difference |")
    add("| :-- | --: | --: | --: |")
    for name in ("shift", "kept", "degree4_isolated", "degree4_direct_contraction"):
        c = iv_c[name]
        assert c["max_abs_diff_ub"] < rchk["interval_and_source"]["all_intervals_overlap_and_abs_diff_below"]
        add(f"| {name.replace('_', ' ')} | {c['n_series_compared']} | {c['n_coefficients_compared']} | {sci(c['max_abs_diff_ub'], 'up', 3)} |")
    add("")
    add("Remainder sample tests: " + rs["evaluation"] + ".")
    add("")
    add("| function | radial power | largest ratio remainder / bound |")
    add("| :-- | :-- | --: |")
    for name, v in rs["max_ratio_remainder_over_bound"].items():
        assert 0 < v <= 1.0
        add(f"| `{name}` | `{rs['radial_powers'][name]}` | {sci(v, 'up', 4)} |")
    add("")
    add(f"{rs['n_point_evaluations']} evaluations; {rs['noise_floor_counts']['n_evaluations_above_noise_floor']} above the "
        f"rounding-noise floor, {rs['noise_floor_counts']['n_evaluations_at_noise_floor']} at the floor.")
    add("")
    add("Source checks: every power of the outer radius in the ray block is one of")
    add("")
    for expr, rec in sorted(rchk["source"]["powers_of_the_outer_radius"].items()):
        add(f"- `{expr}` (lines {', '.join(str(x) for x in rec['lines'])}): {rec['positive_because']};")
    add("")
    add("no division by a power of the outer radius occurs there. The remainder charge lines are unique and carry the")
    add("derived powers (rows Y26-Y29); the three Taylor tables are built to `RAY_TAYLOR_ORDER`; the tip table")
    add("`RAY_TIP_FACE_CORNERS` agrees with the edge runs of `main`.")
    add("")
    add("Negative controls (each must be detected):")
    add("")
    add("| control | detected |")
    add("| :-- | :-- |")
    groups = set()
    for name, r in rchk["negative_controls"]["controls"].items():
        assert r["detected"]
        groups.add(name.split(" | ")[0])
        add(f"| {esc(name.replace(' | ', ': '))} | yes |")
    assert groups == {
        "omitted_fourth_gradient_order", "insufficient_intermediate_cut",
        "invalid_radial_remainder_power", "omitted_inc_chart_or_frame_factor", "omitted_f2_foot_offset"}
    add("")

    # ---- completeness ----
    table, stats = completeness(src, all_rows)
    add("## 4. Completeness of the Gate G8 tables against the source")
    add("")
    add("The routines that truncate a product or a re-expansion of series, that enumerate the discarded pairs, or that")
    add("contain such calls and are entered from other places (the cross-check routine, the cap routine itself and the")
    add("helper of Gate 20A-2B that calls the cap routine), are")
    add(", ".join(f"`{n}`" for n in TRUNCATING_ROUTINES) + ".")
    add("The generator reads the token stream of every script of the certification chain (comments and string literals")
    add("cannot produce a hit) and requires that every call of one of these routines is the location of a row of")
    add(f"this document (H, X, Y, K) or of `{DOC_REL}` (S, R, C). A call without a row is an error.")
    add("")
    add("| script | calls |")
    add("| :-- | --: |")
    for rel, n in stats["per_file"].items():
        add(f"| `{rel}` | {n} |")
    add("")
    L.extend(table)
    add("")
    add(f"{stats['n_sites']} call sites, all covered. Rows S4, S34 and K18 cover several call sites each (the four products")
    add("inside the Cartesian differentiation, asserted to discard nothing; the seven differentiated tails; the call of the")
    add("cap routine inside the helper and the call of that helper in `main` of Gate 20A-2B).")
    add("")
    add(f"A call whose returned tail is not used ({stats['n_unused_tail_calls']} calls: a tail bound to a name that starts")
    add("with an underscore, `want_tail=False`, or a `degrees` restriction) must be one of the rows "
        + ", ".join(UNUSED_TAIL_ROWS) + ";")
    add("each of these rows states why the tail is not part of a bound. For every other call the generator checks that the")
    add("returned tail is used in the lines that follow. Table entries of the Taylor tables that vanish identically are")
    add("left out (row H3); no other term is omitted without a charge or an assertion: the sub-threshold coefficients")
    add("are asserted to be zero enclosures below `1e-44` (rows S15, Y14, Y15), the Taylor orders above 4 are the")
    add("remainders (rows Y27, Y29), the powers of `g2` above 2 are the cubic remainder (row Y28), and the terms of `w`")
    add("above 4.55 are the high-order part (rows S31, Y24, Y25).")
    add("")
    add("The verification scripts call the same routines in tests; these calls feed no certified bound:")
    add("")
    for rel, n in stats["verification"].items():
        add(f"- `{rel}`: {n} calls.")
    add("")
    return "\n".join(L) + "\n"


def main() -> int:
    write = "--write" in sys.argv[1:]
    unknown = [a for a in sys.argv[1:] if a != "--write"]
    if unknown:
        raise SystemExit(f"unknown argument(s): {unknown}")
    docs = ((DOC_REL, build()), (DOC_RAY_REL, build_ray()))
    if write:
        for rel, text in docs:
            (ROOT / rel).write_text(text, encoding="utf-8")
            print(f"[A1-G8G9] wrote {rel} ({len(text.splitlines())} lines, sha256 {hashlib.sha256(text.encode('utf-8')).hexdigest()})")
        return 0
    rc = 0
    for rel, text in docs:
        doc = ROOT / rel
        if not doc.exists() or doc.read_text(encoding="utf-8") != text:
            print(f"[A1-G8G9] FAIL: {rel} differs from the document regenerated from the shipped files")
            rc = 1
    if rc == 0:
        n_int = len(ROWS_SHARED) + len(ROWS_REAL) + len(ROWS_COMPLEX)
        n_ray = len(ROWS_RAY_HELPERS) + len(ROWS_RAY_XCHECK) + len(ROWS_RAY_BLOCK) + len(ROWS_RAY_CONSUMERS)
        print(f"[A1-G8G9] OK: {DOC_REL} and {DOC_RAY_REL} equal the documents regenerated from the shipped files "
              f"(G8: {n_int} located rows on the interior paths with 12 sectors, {n_ray} located rows on the ray path with 6 rays, "
              f"every call site of a truncating routine covered; G9: {len(macro_generations())} macro generations)")
    return rc


if __name__ == "__main__":
    sys.exit(main())
