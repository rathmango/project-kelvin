#!/usr/bin/env python3
"""
Spec S23 — Stage 2-3 Computational & 169-Bit Interval Verification Harness (`Gate S23-G`).

Strictly read-only against all frozen `S20*`, `S21*`, and `S22*` artifacts (SHA-256 pinned and verified),
zero leftover `*.so` build artifacts (all C99 kernels compiled exclusively inside `tempfile.TemporaryDirectory`),
deterministic across cold runs, using 169-bit working significand (`mpmath.iv.dps = 50`) and explicit 27-shift
periodic torus distance verification `(sx, sy, sz) in {-1, 0, 1}^3` (`2 * {-1, 0, 1}^3` on `(R / 2Z)^3`):

  - SHA-256 Chain & TCB Pinning:
      Verifies exact SHA-256 digests of all 5 frozen Stage 0 (`Spec S21`) artifacts, all 4 upstream
      `S20v2` / `S20v4` inputs, both frozen Stage 1 (`Spec S22`) deliverables
      (`S22_stage1_certificate.json` and `S22_stage1_nonlinear_local_minimality_proof.md`), AND all 4
      runtime-compiled C99 interval-arithmetic TCB sources (`dd_iv_core.h`, `s20v2_t2d_tm.h`,
      `s20v2_gate20a2a_iv_core.c`, `s20v2_coons_fem_iv.c`), compiled portably with `-O3 -ffp-contract=off`
      (zero `-march=native`) and recording compiler/platform/runtime TCB metadata in the output JSON.

  - Check G1 (169-Bit True-Sigma* Chamber Star-Shapedness & Radius Enclosure):
      Covers 100% of both `Pm-3n` chamber orbits `Z12` (`z_12* = (0, 0, 0)`, 12 `F1` faces) and
      `Z14` (`z_14* = (1/2, 0, 1)`, 14 faces = `2 F3 + 4 F1 + 8 F2`), including BOTH `F2+` (`v >= 0`)
      and `C_2'`-antisymmetric `F2-` (`v <= 0`, `h_2(u, -v) = -h_2(u, v)`), propagating full `S20v4`/`S21`
      Theorem 20A true-vs-surrogate position (`Delta X_true`) and normal (`Delta nu_true`) error bounds:
        * Certifies `sigma_star_cert = inf_{b in {Z12, Z14}} inf_{y in dC_b*} (y - z_b*) . nu_{dC_b*}(y) > 0`.
        * Certifies `0 < R_min_cert <= |y - z_b*|_2 <= R_max_cert < 1.0` (strictly below torus half-period 1).
        * Programmatically stamps all 54 faces across the 48-element `Pm-3n` space group on `T^3 = (R/2Z)^3`
          and verifies exact face incidences and lifted radius bounds across all 8 chambers `{0..7}`.
      KILL RULE: Exits non-zero immediately if `sigma_star_cert <= 0` or `R_max_cert >= 1.0`.

  - Check G2 (169-Bit Dual Disjoint Spanning-Tree Almgren Volume-Fixing Families B^(1), B^(2) on True Sigma*):
      Certifies two edge-disjoint 7-face spanning trees `T1` and `T2` of the 8-chamber adjacency graph on `T^3`
      with 14 balls `B_{rho_vol}(x_l^(a))` (`rho_vol = 1/20`, `r_vf = 1/10`, `a in {1, 2}`, `l in {1..7}`)
      centered on `Sigma_reg*`:
        * Both `T1` and `T2` span all 8 chambers `{0..7}` with `rank = 7`, `|det B_red| = 1`, and exact integer
          inverse `B_red^{-1} in Z^{7x7}` certified via exact integer Bareiss / `fractions.Fraction` elimination
          (`T1 cap T2 = empty`; float64 SVD singular values recorded solely as `[N]` diagnostics).
        * Strictly positive 169-bit `mpmath.iv` 3D clearance of every ball from `Sigma_Y* U Sigma_T*`
          (all 92 curved edges x 128 sub-boxes + all 46 vertices, checked across ALL 27 periodic shifts,
          plus exhaustive brute-force C99 106-bit `ddiv` cross-check).
        * Strictly positive 169-bit `mpmath.iv` 3D clearance of every ball from all 53 non-incident closed
          faces `overline{g*}` (`g != f_{l,a}`, all 30,720 face boxes across ALL 27 periodic shifts and all
          26 non-zero periodic self-shifts in pure `mpmath.iv`, plus exhaustive brute-force C99 106-bit `ddiv`
          cross-check), and single-sheet graph structure on `f_{l,a}*`.
        * Pairwise intra-family ball disjointness and cross-family ball separation `> 4 * rho_vol = 1/5 > 0`
          across ALL 27 periodic shifts (guaranteeing every ball `B_r(x)` of radius `r <= 2 * rho_vol = 1/10`
          leaves at least one full 7-ball family completely untouched).

  - Check G3 (`[N]` Non-Certifying Float64 Diagnostic Corroboration of Lemma L1 1-Skeleton Calibration Traces):
      Non-certifying float64 diagnostic check (tolerance `1e-13`) on synthetic interpolated 1-skeleton frames
      across all 46 `K_4` vertices and 92 `Y`-edges on `T^3` corroborating `Lemma L1`'s purely analytic 8-field
      vertex/edge calibration construction (zero monodromy, endpoint trace continuity, normal jump, and 28-pair
      norm bound; `Lemma L1`'s `<= 1` bound in the proof is 100% analytic and does not rely on Check G3).
"""
from __future__ import annotations

import ctypes
import decimal
import fractions
import hashlib
import itertools
import json
import math
import platform
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 55
mp.iv.dps = 50

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[1]
sys.path.insert(0, str(SCRIPT_DIR))

import s20v2_gate20a2a_certify_surrogate as G20A  # noqa: E402
import s20v4_diffeo_frame_iv as DF  # noqa: E402
import s21_gate20a2b_certify_inverse as G2B  # noqa: E402
import s21_gate20b_certify_stability as G20B  # noqa: E402

# =============================================================================
# 1. Pinned Upstream & Frozen S20 / S21 / S22 Artifact SHA-256 Chain
# =============================================================================

PINNED_ARTIFACTS = {
    "surrogate_json": (
        ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_surrogate.json",
        "939d10af763d04fef49ff9c1b53ee2f033e8602c091069dff6e02dd1dc6375b4",
    ),
    "ltps_json": (
        ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_ltps.json",
        "125e3d00f9d538130d64cc82c8c6e0a91c853b086877540d34088dddf31aa2ee",
    ),
    "s20v2_gate20a2a_certificate": (
        ROOT / "experiments" / "results" / "S20v2_gate20a2a_surrogate_certificate.json",
        "681ac5e6bad58eac8e661856a5c62cb0e225b812190798714a24d6882c8044c8",
    ),
    "s20v4_gate20a2a_supplement_certificate": (
        ROOT / "experiments" / "results" / "S20v4_gate20a2a_supplement_certificate.json",
        "439556aed39f7e3cd3c329b7091d7957bfc557da56eea8d5f14807eca78cb5e9",
    ),
    "s21_gate20a2b_certificate": (
        ROOT / "experiments" / "results" / "S21_gate20a2b_inverse_certificate.json",
        "6a0ab989cbfb2502195b46599680c7bfb6b05feda18a84c434996892e575794e",
    ),
    "s21_gate20a2c_certificate": (
        ROOT / "experiments" / "results" / "S21_gate20a2c_theorem20a_certificate.json",
        "6534451118eaaffa5b25e36e89b63006903733ba2e9d5af2593ac82ff217e6c0",
    ),
    "s21_gate20b_certificate": (
        ROOT / "experiments" / "results" / "S21_gate20b_theorem20b_certificate.json",
        "1c975d9262763d9d2d1de270c01fcaa8fdd95b25a7e08a82c2202a312cc02023",
    ),
    "s21_stage0_certificate": (
        ROOT / "experiments" / "results" / "S21_stage0_certificate.json",
        "1409efbc1c5c2696d1d90757fea3cccf4f5b8cee9536498fd9d5adfe4883fd57",
    ),
    "s21_analytic_proof_md": (
        ROOT / "docs" / "proofs" / "S21_analytic_S1_S3_S8_and_LM2017_gap.md",
        "15d7c59f9c84c2df27e6e110ef478f9a6440120dd9b0465ddbc82facebf3caa7",
    ),
    "s22_stage1_certificate": (
        ROOT / "experiments" / "results" / "S22_stage1_certificate.json",
        "d076742c7666a9bf73374f9755df0d897e997af14e569a79781afd3ad6343125",
    ),
    "s22_stage1_proof_md": (
        ROOT / "docs" / "proofs" / "S22_stage1_nonlinear_local_minimality_proof.md",
        "ee1cf83feaa569940dd5e47eaaacc010823d7f3becc71cf26fcb80f8fa31cfd5",
    ),
    "c99_dd_iv_core_h": (
        SCRIPT_DIR / "dd_iv_core.h",
        "ec7e9a51650e6d16da1320946e7b4322f5b2b3431bc20e12d0199962a566c241",
    ),
    "c99_s20v2_t2d_tm_h": (
        SCRIPT_DIR / "s20v2_t2d_tm.h",
        "b0e37bac1eca801e874eb2cfa60c731c7caa0a9b0c8557d0679d1ca8bb58e991",
    ),
    "c99_s20v2_gate20a2a_iv_core_c": (
        SCRIPT_DIR / "s20v2_gate20a2a_iv_core.c",
        "537957fbd81351545b92d355f032619621c33d9c10c1d9ef1d9507e2d33ff475",
    ),
    "c99_s20v2_coons_fem_iv_c": (
        SCRIPT_DIR / "s20v2_coons_fem_iv.c",
        "b14b719b53c45178a080e310c5c29d685e66da51aa9555baaa625ba23db42f8b",
    ),
}

OUT_JSON = ROOT / "experiments" / "results" / "S23_stage2_3_certificate.json"

f64_dn = G20A.f64_dn
f64_up = G20A.f64_up
iv_abs_ub = G20A.iv_abs_ub
iv_acos = G20A.iv_acos
iv_hull = G20A.iv_hull
iv_min_lo = G2B.iv_min_lo
iv_max_hi = G2B.iv_max_hi
ddiv3_to_iv = G20A.ddiv3_to_iv
iv_to_ddiv3 = G20A.iv_to_ddiv3

# All 27 periodic lattice shifts 2 * {-1, 0, 1}^3 on T^3 = (R / 2Z)^3:
SHIFTS_27_INT = list(itertools.product((-1, 0, 1), repeat=3))
SHIFTS_27_IV = [
    (mp.iv.mpf(2 * sx), mp.iv.mpf(2 * sy), mp.iv.mpf(2 * sz))
    for sx, sy, sz in SHIFTS_27_INT
]
assert len(SHIFTS_27_IV) == 27


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def iv_abs_lb(x) -> mp.mpf:
    """Exact non-negative lower bound min_{t in x} |t| for an mpmath.iv interval x."""
    a, b = x.a, x.b
    if a <= 0 <= b:
        return a * 0
    return min(abs(a), abs(b))


def fmt_dn(x, ndigits: int = 8) -> str:
    """Strictly downward-rounded fixed-point decimal string (exact floor at 10^-ndigits)."""
    val_f = f64_dn(x) if not isinstance(x, float) else x
    q = decimal.Decimal(10) ** (-ndigits)
    return str(decimal.Decimal.from_float(val_f).quantize(q, rounding=decimal.ROUND_FLOOR))


def fmt_up(x, ndigits: int = 8) -> str:
    """Strictly upward-rounded fixed-point decimal string (exact ceiling at 10^-ndigits)."""
    val_f = f64_up(x) if not isinstance(x, float) else x
    q = decimal.Decimal(10) ** (-ndigits)
    return str(decimal.Decimal.from_float(val_f).quantize(q, rounding=decimal.ROUND_CEILING))


def fmt_sci_up(x_f: float, sig_after_dot: int = 2) -> str:
    """Strictly upward-rounded scientific notation string for non-negative diagnostic bounds."""
    assert x_f >= 0.0
    if x_f == 0.0:
        return f"0.{'0' * sig_after_dot}e+00"
    d = decimal.Decimal.from_float(x_f)
    exp10 = d.adjusted()
    q = decimal.Decimal(10) ** (-sig_after_dot)
    mant = (d.scaleb(-exp10)).quantize(q, rounding=decimal.ROUND_CEILING)
    if mant >= decimal.Decimal(10):
        mant = (mant / decimal.Decimal(10)).quantize(q, rounding=decimal.ROUND_CEILING)
        exp10 += 1
    return f"{mant}e{exp10:+03d}"


def exact_spanning_tree_matrix_cert(b_inc_int: list[list[int]]) -> tuple[int, int, list[list[int]]]:
    """
    Certify exact rank over Q of the 8x7 incidence matrix B_inc, exact integer determinant of the
    7x7 reduced incidence matrix B_red = B_inc[1:, :] via fraction-free Bareiss elimination, and
    the exact integer inverse B_red^{-1} in Z^{7x7} via fractions.Fraction Gauss-Jordan elimination.
    """
    # 1. Exact rank of 8x7 B_inc over Q via fractions.Fraction row echelon reduction:
    m_rows = len(b_inc_int)
    n_cols = len(b_inc_int[0])
    assert (m_rows, n_cols) == (8, 7)
    rref = [[fractions.Fraction(int(v), 1) for v in row] for row in b_inc_int]
    rank_q = 0
    for col in range(n_cols):
        piv_r = next((r for r in range(rank_q, m_rows) if rref[r][col] != 0), None)
        if piv_r is None:
            continue
        rref[rank_q], rref[piv_r] = rref[piv_r], rref[rank_q]
        piv_val = rref[rank_q][col]
        for j in range(col, n_cols):
            rref[rank_q][j] /= piv_val
        for r in range(m_rows):
            if r != rank_q and rref[r][col] != 0:
                fac = rref[r][col]
                for j in range(col, n_cols):
                    rref[r][j] -= fac * rref[rank_q][j]
        rank_q += 1

    # 2. Exact integer Bareiss determinant of 7x7 B_red = B_inc[1:, :]:
    b_red = [[int(v) for v in row] for row in b_inc_int[1:]]
    n = 7
    work = [row[:] for row in b_red]
    sign = 1
    prev_piv = 1
    det_zero = False
    for k in range(n):
        if work[k][k] == 0:
            swap_r = next((r for r in range(k + 1, n) if work[r][k] != 0), None)
            if swap_r is None:
                det_zero = True
                break
            work[k], work[swap_r] = work[swap_r], work[k]
            sign = -sign
        piv = work[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = work[i][j] * piv - work[i][k] * work[k][j]
                assert num % prev_piv == 0, "Bareiss exact division invariant violated!"
                work[i][j] = num // prev_piv
            work[i][k] = 0
        prev_piv = piv
    det_exact = 0 if det_zero else sign * work[n - 1][n - 1]
    assert rank_q == 7 and abs(det_exact) == 1, f"Expected rank=7 and |det|=1, got rank={rank_q}, det={det_exact}"

    # 3. Exact Q-Gauss-Jordan inverse of B_red and exact integer multiplication check B_red @ B_inv == I_7:
    aug = [
        [fractions.Fraction(b_red[i][j], 1) for j in range(n)]
        + [fractions.Fraction(1 if i == j else 0, 1) for j in range(n)]
        for i in range(n)
    ]
    for col in range(n):
        piv_r = next(r for r in range(col, n) if aug[r][col] != 0)
        aug[col], aug[piv_r] = aug[piv_r], aug[col]
        piv_v = aug[col][col]
        for j in range(2 * n):
            aug[col][j] /= piv_v
        for r in range(n):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                for j in range(2 * n):
                    aug[r][j] -= fac * aug[col][j]
    b_inv_int = []
    for i in range(n):
        row_inv = []
        for j in range(n):
            entry = aug[i][n + j]
            assert entry.denominator == 1, f"Non-integer entry in unimodular inverse: {entry}"
            row_inv.append(int(entry.numerator))
        b_inv_int.append(row_inv)
    for i in range(n):
        for j in range(n):
            prod_ij = sum(b_red[i][k] * b_inv_int[k][j] for k in range(n))
            assert prod_ij == (1 if i == j else 0), "Exact integer inverse check B_red @ B_inv == I_7 failed!"
    return rank_q, det_exact, b_inv_int


def box3_dist_27_iv(box_a, box_b) -> tuple:
    """
    Outward-rounded 169-bit mpmath.iv minimum Euclidean distance on T^3 = (R / 2Z)^3 between
    two 3D interval boxes box_a = (xa, ya, za) and box_b = (xb, yb, zb), explicitly
    evaluating ALL 27 periodic shifts (2*sx, 2*sy, 2*sz), (sx, sy, sz) in {-1, 0, 1}^3,
    using pure mp.iv.mpf interval arithmetic throughout.
    Returns (min_dist_iv, best_shift_int_triple).
    """
    best_iv = mp.iv.mpf("1e9")
    best_s = (0, 0, 0)
    for (sx_i, sy_i, sz_i), (sx, sy, sz) in zip(SHIFTS_27_INT, SHIFTS_27_IV):
        d2_iv = mp.iv.mpf(0)
        for m, sh in ((0, sx), (1, sy), (2, sz)):
            diff = (box_a[m] - box_b[m]) + sh
            lo_m = iv_abs_lb(diff)
            hi_m = iv_abs_ub(diff)
            d2_iv = d2_iv + (mp.iv.mpf([lo_m, hi_m]) ** 2)
        d_iv = mp.iv.sqrt(d2_iv)
        if d_iv.a < best_iv.a:
            best_iv = iv_min_lo(best_iv, d_iv)
            best_s = (sx_i, sy_i, sz_i)
        else:
            best_iv = iv_min_lo(best_iv, d_iv)
    return best_iv, best_s


# =============================================================================
# 2. Temporary C99 106-Bit Outward-Rounded Kernel (Zero .so Footprint in Repo)
# =============================================================================

C99_S23_WRAPPER = r"""
#include "s20v2_coons_fem_iv.c"

typedef struct {
    const g20a2a_ctx_t *ctx;
    int face_id, P, Ns, Nt, n_sub;
    const double *s_knots, *t_knots;
    const double *bot_4tm, *top_4tm, *left_4tm, *right_4tm;
    ddiv P00[2], P10[2], P01[2], P11[2];
    const int *cell_mask;
    double *out_18;
    int tid, n_threads;
    int n_fail;
} s23_coons_job_t;

static inline ddiv ddiv_div_pos_lo(double num_lo_pos, double den_hi_pos) {
    return ddiv_mul(ddiv_from_d(num_lo_pos), ddiv_inv(ddiv_from_d(den_hi_pos)));
}

static void *s23_coons_worker(void *arg) {
    s23_coons_job_t *j = (s23_coons_job_t *)arg;
    int P = j->P;
    int st1 = 3 * (P + 1) + 1;
    int st4 = 4 * st1;
    int total = j->Ns * j->Nt;
    j->n_fail = 0;

    ddiv half_s5 = ddiv_ldexp(ddiv_sqrt(ddiv_from_d(5.0)), -1);
    ddiv qtr_s2  = ddiv_ldexp(ddiv_sqrt(ddiv_from_d(2.0)), -2);
    ddiv qtr_s6  = ddiv_ldexp(ddiv_sqrt(ddiv_from_d(6.0)), -2);

    for (int idx = j->tid; idx < total; idx += j->n_threads) {
        if (j->cell_mask[idx] == 0) continue;
        int is = idx % j->Ns;
        int it = idx / j->Ns;

        ddiv sa = ddiv_from_d(j->s_knots[is]), sb = ddiv_from_d(j->s_knots[is + 1]);
        ddiv ta = ddiv_from_d(j->t_knots[it]), tb = ddiv_from_d(j->t_knots[it + 1]);
        ddiv ds_cell = ddiv_sub(sb, sa), dt_cell = ddiv_sub(tb, ta);
        ddiv inv_hs = ddiv_inv(ddiv_ldexp(ds_cell, -1));
        ddiv inv_ht = ddiv_inv(ddiv_ldexp(dt_cell, -1));

        const double *bp = j->bot_4tm   + (size_t)is * st4;
        const double *tp = j->top_4tm   + (size_t)is * st4;
        const double *lp = j->left_4tm  + (size_t)it * st4;
        const double *rp = j->right_4tm + (size_t)it * st4;

        tm1d b_1d[2], db_1d[2], t_1d[2], dt_1d[2], l_1d[2], dl_1d[2], r_1d[2], dr_1d[2];
        for (int m = 0; m < 2; m++) {
            unpack_tm1d(bp + (size_t)m * st1, P, &b_1d[m]);
            unpack_tm1d(bp + (size_t)(m + 2) * st1, P, &db_1d[m]);
            unpack_tm1d(tp + (size_t)m * st1, P, &t_1d[m]);
            unpack_tm1d(tp + (size_t)(m + 2) * st1, P, &dt_1d[m]);
            unpack_tm1d(lp + (size_t)m * st1, P, &l_1d[m]);
            unpack_tm1d(lp + (size_t)(m + 2) * st1, P, &dl_1d[m]);
            unpack_tm1d(rp + (size_t)m * st1, P, &r_1d[m]);
            unpack_tm1d(rp + (size_t)(m + 2) * st1, P, &dr_1d[m]);
        }

        double u_lo = 1e30, u_hi = -1e30, v_lo = 1e30, v_hi = -1e30;
        double h_lo = 1e30, h_hi = -1e30, hu_lo = 1e30, hu_hi = -1e30, hv_lo = 1e30, hv_hi = -1e30;
        double st1_lo = 1e30, st2_lo = 1e30;
        double r1_lo = 1e30, r1_hi = -1e30, r2_lo = 1e30, r2_hi = -1e30;
        double det_lo = 1e30, sqg_hi = 0.0;

        typedef struct {
            ddiv u0, u1, v0, v1, s0, s1, t0, t1;
            int depth;
        } sub_t;
        sub_t stk[512];
        int sp = 0;
        int ns = j->n_sub;
        ddiv inv_ns = ddiv_inv(ddiv_from_d((double)ns));
        for (int a_sub = 0; a_sub < ns; a_sub++) {
            ddiv u_l = ddiv_sub(ddiv_mul_d(inv_ns, 2.0 * (double)a_sub), ddiv_one());
            ddiv u_h = ddiv_sub(ddiv_mul_d(inv_ns, 2.0 * (double)(a_sub + 1)), ddiv_one());
            ddiv s_a = ddiv_add(sa, ddiv_mul(ds_cell, ddiv_mul_d(inv_ns, (double)a_sub)));
            ddiv s_b = ddiv_add(sa, ddiv_mul(ds_cell, ddiv_mul_d(inv_ns, (double)(a_sub + 1))));
            for (int b_sub = 0; b_sub < ns; b_sub++) {
                ddiv v_l = ddiv_sub(ddiv_mul_d(inv_ns, 2.0 * (double)b_sub), ddiv_one());
                ddiv v_h = ddiv_sub(ddiv_mul_d(inv_ns, 2.0 * (double)(b_sub + 1)), ddiv_one());
                ddiv t_a = ddiv_add(ta, ddiv_mul(dt_cell, ddiv_mul_d(inv_ns, (double)b_sub)));
                ddiv t_b = ddiv_add(ta, ddiv_mul(dt_cell, ddiv_mul_d(inv_ns, (double)(b_sub + 1))));
                stk[sp++] = (sub_t){u_l, u_h, v_l, v_h, s_a, s_b, t_a, t_b, 0};
            }
        }

        int cell_ok = 1;
        while (sp > 0 && cell_ok) {
            sub_t bx = stk[--sp];
            ddiv xi0 = ddiv_ldexp(ddiv_add(bx.u0, bx.u1), -1);
            ddiv hxi = ddiv_ldexp(ddiv_sub(bx.u1, bx.u0), -1);
            ddiv et0 = ddiv_ldexp(ddiv_add(bx.v0, bx.v1), -1);
            ddiv het = ddiv_ldexp(ddiv_sub(bx.v1, bx.v0), -1);
            ddiv s0 = ddiv_ldexp(ddiv_add(bx.s0, bx.s1), -1);
            ddiv hs = ddiv_ldexp(ddiv_sub(bx.s1, bx.s0), -1);
            ddiv t0 = ddiv_ldexp(ddiv_add(bx.t0, bx.t1), -1);
            ddiv ht = ddiv_ldexp(ddiv_sub(bx.t1, bx.t0), -1);

            tm2d s, oms, t, omt;
            tm2d_var_xi(&s, s0, hs, P);
            tm2d_neg(&s, &oms); oms.c[0] = ddiv_add(oms.c[0], ddiv_one());
            tm2d_var_eta(&t, t0, ht, P);
            tm2d_neg(&t, &omt); omt.c[0] = ddiv_add(omt.c[0], ddiv_one());

            tm2d phi[2], phi_s[2], phi_t[2];
            for (int m = 0; m < 2; m++) {
                tm2d bm, dbm, tm_v, dtm, lm, dlm, rm, drm;
                tm1d_subinterval_to_tm2d(&b_1d[m],  xi0, hxi, 0, &bm);
                tm1d_subinterval_to_tm2d(&db_1d[m], xi0, hxi, 0, &dbm);
                tm1d_subinterval_to_tm2d(&t_1d[m],  xi0, hxi, 0, &tm_v);
                tm1d_subinterval_to_tm2d(&dt_1d[m], xi0, hxi, 0, &dtm);
                tm1d_subinterval_to_tm2d(&l_1d[m],  et0, het, 1, &lm);
                tm1d_subinterval_to_tm2d(&dl_1d[m], et0, het, 1, &dlm);
                tm1d_subinterval_to_tm2d(&r_1d[m],  et0, het, 1, &rm);
                tm1d_subinterval_to_tm2d(&dr_1d[m], et0, het, 1, &drm);

                tm2d_scale(&dbm, inv_hs, &dbm); tm2d_scale(&dtm, inv_hs, &dtm);
                tm2d_scale(&dlm, inv_ht, &dlm); tm2d_scale(&drm, inv_ht, &drm);

                tm2d p1, p2, p3, p4, bil, bil_s, bil_t, sum1, sum2;
                tm2d_mul(&omt, &bm, &p1); tm2d_mul(&t, &tm_v, &p2); tm2d_add(&p1, &p2, &sum1);
                tm2d_mul(&oms, &lm, &p3); tm2d_mul(&s, &rm,   &p4); tm2d_add(&p3, &p4, &sum2);
                tm2d_add(&sum1, &sum2, &phi[m]);

                tm2d oms_omt, s_omt, oms_t, s_t;
                tm2d_mul(&oms, &omt, &oms_omt); tm2d_mul(&s, &omt, &s_omt);
                tm2d_mul(&oms, &t,   &oms_t);   tm2d_mul(&s, &t,   &s_t);
                tm2d_zero(&bil, P);
                tm2d_axpy(&bil, &oms_omt, j->P00[m]); tm2d_axpy(&bil, &s_omt, j->P10[m]);
                tm2d_axpy(&bil, &oms_t,   j->P01[m]); tm2d_axpy(&bil, &s_t,   j->P11[m]);
                tm2d_sub(&phi[m], &bil, &phi[m]);

                tm2d_mul(&omt, &dbm, &p1); tm2d_mul(&t, &dtm, &p2); tm2d_add(&p1, &p2, &sum1);
                tm2d_sub(&rm, &lm, &sum2); tm2d_add(&sum1, &sum2, &phi_s[m]);
                tm2d_zero(&bil_s, P);
                tm2d_axpy(&bil_s, &omt, ddiv_sub(j->P10[m], j->P00[m]));
                tm2d_axpy(&bil_s, &t,   ddiv_sub(j->P11[m], j->P01[m]));
                tm2d_sub(&phi_s[m], &bil_s, &phi_s[m]);

                tm2d_sub(&tm_v, &bm, &sum1);
                tm2d_mul(&oms, &dlm, &p3); tm2d_mul(&s, &drm, &p4); tm2d_add(&p3, &p4, &sum2);
                tm2d_add(&sum1, &sum2, &phi_t[m]);
                tm2d_zero(&bil_t, P);
                tm2d_axpy(&bil_t, &oms, ddiv_sub(j->P01[m], j->P00[m]));
                tm2d_axpy(&bil_t, &s,   ddiv_sub(j->P11[m], j->P10[m]));
                tm2d_sub(&phi_t[m], &bil_t, &phi_t[m]);
            }

            tm2d d1, d2, det_phi;
            tm2d_mul(&phi_s[0], &phi_t[1], &d1);
            tm2d_mul(&phi_s[1], &phi_t[0], &d2);
            tm2d_sub(&d1, &d2, &det_phi);
            ddiv det_r = tm2d_range(&det_phi);
            int sub_ok = (ddiv_lo_d(det_r) > 0.0);

            t2d_tm h;
            ddiv ru = ddiv_zero(), rv = ddiv_zero(), rh = ddiv_zero(), rhu = ddiv_zero(), rhv = ddiv_zero();
            if (sub_ok) {
                ru = tm2d_range(&phi[0]);
                rv = tm2d_range(&phi[1]);
                if (phi[0].rem > 1.0e-10 || phi[1].rem > 1.0e-10) {
                    double u_l = ddiv_lo_d(ru), u_h = ddiv_hi_d(ru);
                    double v_l = ddiv_lo_d(rv), v_h = ddiv_hi_d(rv);
                    double u_m = 0.5 * (u_l + u_h), v_m = 0.5 * (v_l + v_h);
                    double u_r = maxd(ddiv_up_add(u_h, -u_m), ddiv_up_add(u_m, -u_l));
                    double v_r = maxd(ddiv_up_add(v_h, -v_m), ddiv_up_add(v_m, -v_l));
                    if (u_r <= 0.0) u_r = 1e-300;
                    if (v_r <= 0.0) v_r = 1e-300;
                    tm2d ub, vb;
                    tm2d_var_xi(&ub, ddiv_from_d(u_m), ddiv_from_d(u_r), P);
                    tm2d_var_eta(&vb, ddiv_from_d(v_m), ddiv_from_d(v_r), P);
                    if (!eval_h_face_t2d_tm(j->ctx, j->face_id, &ub, &vb, 1, &h)) sub_ok = 0;
                } else {
                    if (!eval_h_face_t2d_tm(j->ctx, j->face_id, &phi[0], &phi[1], 1, &h)) sub_ok = 0;
                }
            }

            double st1_sub = 0.0, st2_sub = 0.0, r1_lo_s = 0.0, r1_hi_s = 0.0, r2_lo_s = 0.0, r2_hi_s = 0.0, sqg_hi_s = 0.0;
            if (sub_ok) {
                rh = tm2d_range(&h.c[0]);
                rhu = tm2d_range(&h.c[1]);
                rhv = tm2d_range(&h.c[2]);
                if (bx.depth < 3 && fabs(ddiv_hi_d(rh) - ddiv_lo_d(rh)) > 0.015) {
                    sub_ok = 0;
                } else if (fabs(ddiv_hi_d(rh) - ddiv_lo_d(rh)) > 0.08) {
                    sub_ok = 0;
                }
            }
            if (sub_ok) {
                ddiv hu_ub_d = ddiv_from_d(ddiv_abs_ub(rhu));
                ddiv hv_ub_d = ddiv_from_d(ddiv_abs_ub(rhv));
                ddiv sqg_ub_d = ddiv_sqrt(ddiv_add(ddiv_one(), ddiv_add(ddiv_sqr(hu_ub_d), ddiv_sqr(hv_ub_d))));
                sqg_hi_s = ddiv_hi_d(sqg_ub_d);

                if (j->face_id == 0) {
                    ddiv phi1 = ddiv_sub(rh, ddiv_add(ddiv_mul(ru, rhu), ddiv_mul(rv, rhv)));
                    ddiv num2 = ddiv_sub(half_s5, phi1);
                    double n1_lo = ddiv_lo_d(phi1), n2_lo = ddiv_lo_d(num2);
                    if (n1_lo <= 0.0 || n2_lo <= 0.0) {
                        sub_ok = 0;
                    } else {
                        st1_sub = ddiv_lo_d(ddiv_div_pos_lo(n1_lo, sqg_hi_s));
                        st2_sub = ddiv_lo_d(ddiv_div_pos_lo(n2_lo, sqg_hi_s));
                        if (st1_sub < 0.35 || st2_sub < 0.35) sub_ok = 0;
                        else if (bx.depth < 1 && (st1_sub < 0.505 || st2_sub < 0.505)) sub_ok = 0;
                    }
                    if (sub_ok) {
                        ddiv u_lb = ddiv_from_d(ddiv_abs_lb(ru)), u_ub = ddiv_from_d(ddiv_abs_ub(ru));
                        ddiv v_lb = ddiv_from_d(ddiv_abs_lb(rv)), v_ub = ddiv_from_d(ddiv_abs_ub(rv));
                        ddiv h1_lb = ddiv_from_d(ddiv_abs_lb(rh)), h1_ub = ddiv_from_d(ddiv_abs_ub(rh));
                        ddiv h_sh = ddiv_sub(rh, half_s5);
                        ddiv h2_lb = ddiv_from_d(ddiv_abs_lb(h_sh)), h2_ub = ddiv_from_d(ddiv_abs_ub(h_sh));
                        ddiv uv_lb2 = ddiv_add(ddiv_sqr(u_lb), ddiv_sqr(v_lb));
                        ddiv uv_ub2 = ddiv_add(ddiv_sqr(u_ub), ddiv_sqr(v_ub));
                        r1_lo_s = ddiv_lo_d(ddiv_sqrt(ddiv_add(uv_lb2, ddiv_sqr(h1_lb))));
                        r1_hi_s = ddiv_hi_d(ddiv_sqrt(ddiv_add(uv_ub2, ddiv_sqr(h1_ub))));
                        r2_lo_s = ddiv_lo_d(ddiv_sqrt(ddiv_add(uv_lb2, ddiv_sqr(h2_lb))));
                        r2_hi_s = ddiv_hi_d(ddiv_sqrt(ddiv_add(uv_ub2, ddiv_sqr(h2_ub))));
                    }
                } else {
                    ddiv u_sh = ddiv_sub(ru, qtr_s2);
                    ddiv phi2 = ddiv_sub(rh, ddiv_add(ddiv_mul(u_sh, rhu), ddiv_mul(rv, rhv)));
                    ddiv num1 = ddiv_add(qtr_s6, phi2);
                    ddiv num2 = ddiv_sub(qtr_s6, phi2);
                    double n1_lo = ddiv_lo_d(num1), n2_lo = ddiv_lo_d(num2);
                    if (n1_lo <= 0.0 || n2_lo <= 0.0) {
                        sub_ok = 0;
                    } else {
                        st1_sub = ddiv_lo_d(ddiv_div_pos_lo(n1_lo, sqg_hi_s));
                        st2_sub = ddiv_lo_d(ddiv_div_pos_lo(n2_lo, sqg_hi_s));
                        if (st1_sub < 0.35 || st2_sub < 0.35) sub_ok = 0;
                        else if (bx.depth < 1 && (st1_sub < 0.505 || st2_sub < 0.505)) sub_ok = 0;
                    }
                    if (sub_ok) {
                        ddiv u_lb = ddiv_from_d(ddiv_abs_lb(u_sh)), u_ub = ddiv_from_d(ddiv_abs_ub(u_sh));
                        ddiv v_lb = ddiv_from_d(ddiv_abs_lb(rv)), v_ub = ddiv_from_d(ddiv_abs_ub(rv));
                        ddiv hp = ddiv_add(qtr_s6, rh), hm = ddiv_sub(qtr_s6, rh);
                        ddiv hp_lb = ddiv_from_d(ddiv_abs_lb(hp)), hp_ub = ddiv_from_d(ddiv_abs_ub(hp));
                        ddiv hm_lb = ddiv_from_d(ddiv_abs_lb(hm)), hm_ub = ddiv_from_d(ddiv_abs_ub(hm));
                        ddiv uv_lb2 = ddiv_add(ddiv_sqr(u_lb), ddiv_sqr(v_lb));
                        ddiv uv_ub2 = ddiv_add(ddiv_sqr(u_ub), ddiv_sqr(v_ub));
                        r1_lo_s = ddiv_lo_d(ddiv_sqrt(ddiv_add(uv_lb2, ddiv_sqr(hp_lb))));
                        r1_hi_s = ddiv_hi_d(ddiv_sqrt(ddiv_add(uv_ub2, ddiv_sqr(hp_ub))));
                        r2_lo_s = ddiv_lo_d(ddiv_sqrt(ddiv_add(uv_lb2, ddiv_sqr(hm_lb))));
                        r2_hi_s = ddiv_hi_d(ddiv_sqrt(ddiv_add(uv_ub2, ddiv_sqr(hm_ub))));
                    }
                }
            }

            if (!sub_ok) {
                if (bx.depth >= 7 || sp + 4 > 512) { cell_ok = 0; break; }
                ddiv um = ddiv_make(xi0.hi, xi0.lo, 0.0), vm = ddiv_make(et0.hi, et0.lo, 0.0);
                ddiv sm = ddiv_make(s0.hi, s0.lo, 0.0),   tm_c = ddiv_make(t0.hi, t0.lo, 0.0);
                int nd = bx.depth + 1;
                stk[sp++] = (sub_t){bx.u0, um, bx.v0, vm, bx.s0, sm, bx.t0, tm_c, nd};
                stk[sp++] = (sub_t){um, bx.u1, bx.v0, vm, sm, bx.s1, bx.t0, tm_c, nd};
                stk[sp++] = (sub_t){bx.u0, um, vm, bx.v1, bx.s0, sm, tm_c, bx.t1, nd};
                stk[sp++] = (sub_t){um, bx.u1, vm, bx.v1, sm, bx.s1, tm_c, bx.t1, nd};
                continue;
            }

            u_lo = mind(u_lo, ddiv_lo_d(ru)); u_hi = maxd(u_hi, ddiv_hi_d(ru));
            v_lo = mind(v_lo, ddiv_lo_d(rv)); v_hi = maxd(v_hi, ddiv_hi_d(rv));
            h_lo = mind(h_lo, ddiv_lo_d(rh)); h_hi = maxd(h_hi, ddiv_hi_d(rh));
            hu_lo = mind(hu_lo, ddiv_lo_d(rhu)); hu_hi = maxd(hu_hi, ddiv_hi_d(rhu));
            hv_lo = mind(hv_lo, ddiv_lo_d(rhv)); hv_hi = maxd(hv_hi, ddiv_hi_d(rhv));
            st1_lo = mind(st1_lo, st1_sub);
            st2_lo = mind(st2_lo, st2_sub);
            r1_lo = mind(r1_lo, r1_lo_s); r1_hi = maxd(r1_hi, r1_hi_s);
            r2_lo = mind(r2_lo, r2_lo_s); r2_hi = maxd(r2_hi, r2_hi_s);
            det_lo = mind(det_lo, ddiv_lo_d(det_r));
            sqg_hi = maxd(sqg_hi, sqg_hi_s);
        }

        if (!cell_ok) { j->n_fail++; continue; }
        double *dst = j->out_18 + (size_t)idx * 18;
        dst[0] = u_lo;  dst[1] = u_hi;  dst[2] = v_lo;   dst[3] = v_hi;
        dst[4] = h_lo;  dst[5] = h_hi;  dst[6] = hu_lo;  dst[7] = hu_hi;
        dst[8] = hv_lo; dst[9] = hv_hi; dst[10] = st1_lo; dst[11] = st2_lo;
        dst[12] = r1_lo; dst[13] = r1_hi; dst[14] = r2_lo; dst[15] = r2_hi;
        dst[16] = det_lo; dst[17] = sqg_hi;
    }
    return NULL;
}

int s23_eval_coons_star_and_boxes(const void *p, int face_id, int P, int Ns, int Nt,
                                  const double *s_knots, const double *t_knots,
                                  const double *bot_4tm, const double *top_4tm,
                                  const double *left_4tm, const double *right_4tm,
                                  const double *corners_ddiv24, const int *cell_mask,
                                  int n_sub, int n_threads, double *out_18) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    int total = Ns * Nt;
    if (n_threads < 1) n_threads = 1;
    if (n_threads > total) n_threads = (total > 0) ? total : 1;
    ddiv P00[2] = {ddiv_make(corners_ddiv24[0],  corners_ddiv24[1],  corners_ddiv24[2]),
                   ddiv_make(corners_ddiv24[3],  corners_ddiv24[4],  corners_ddiv24[5])};
    ddiv P10[2] = {ddiv_make(corners_ddiv24[6],  corners_ddiv24[7],  corners_ddiv24[8]),
                   ddiv_make(corners_ddiv24[9],  corners_ddiv24[10], corners_ddiv24[11])};
    ddiv P01[2] = {ddiv_make(corners_ddiv24[12], corners_ddiv24[13], corners_ddiv24[14]),
                   ddiv_make(corners_ddiv24[15], corners_ddiv24[16], corners_ddiv24[17])};
    ddiv P11[2] = {ddiv_make(corners_ddiv24[18], corners_ddiv24[19], corners_ddiv24[20]),
                   ddiv_make(corners_ddiv24[21], corners_ddiv24[22], corners_ddiv24[23])};
    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 16 * 1024 * 1024);
    pthread_t ths[16];
    s23_coons_job_t jobs[16];
    for (int t = 0; t < n_threads; t++) {
        jobs[t] = (s23_coons_job_t){
            ctx, face_id, P, Ns, Nt, n_sub, s_knots, t_knots,
            bot_4tm, top_4tm, left_4tm, right_4tm,
            {P00[0], P00[1]}, {P10[0], P10[1]}, {P01[0], P01[1]}, {P11[0], P11[1]},
            cell_mask, out_18, t, n_threads, 0
        };
        pthread_create(&ths[t], &attr, s23_coons_worker, &jobs[t]);
    }
    pthread_attr_destroy(&attr);
    int nf = 0;
    for (int t = 0; t < n_threads; t++) {
        pthread_join(ths[t], NULL);
        nf += jobs[t].n_fail;
    }
    return nf;
}

int s23_eval_single_point_ddiv(const void *p, int face_id, const double *u_ddiv3, const double *v_ddiv3, double *out_h_ddiv3) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    tm2d u, v;
    tm2d_const(&u, ddiv_make(u_ddiv3[0], u_ddiv3[1], u_ddiv3[2]), 0);
    tm2d_const(&v, ddiv_make(v_ddiv3[0], v_ddiv3[1], v_ddiv3[2]), 0);
    t2d_tm h;
    if (!eval_h_face_t2d_tm(ctx, face_id, &u, &v, 0, &h)) return 0;
    ddiv r = tm2d_range(&h.c[0]);
    out_h_ddiv3[0] = r.hi; out_h_ddiv3[1] = r.lo; out_h_ddiv3[2] = r.rad;
    return 1;
}

/* Exhaustive brute-force 106-bit ddiv 27-shift 3D box-distance cross-check (zero pruning):
 * boxes_a: n_a * 6 doubles [x_lo, x_hi, y_lo, y_hi, z_lo, z_hi]
 * boxes_b: n_b * 6 doubles + owner_b[n_b] (skip when owner_b[j] == skip_owner_a[i])
 * out_min_lo: n_a doubles (outward-rounded lower bound across all non-skipped j and all 27 shifts in {-2, 0, 2}^3). */
void s23_bruteforce_27shift_box_dist_lo(int n_a, const double *boxes_a, const int *skip_owner_a,
                                        int n_b, const double *boxes_b, const int *owner_b,
                                        double *out_min_lo) {
    static const double sh[3] = {-2.0, 0.0, 2.0};
    for (int i = 0; i < n_a; i++) {
        const double *a = boxes_a + (size_t)i * 6;
        ddiv ax = ddiv_hull(ddiv_from_d(a[0]), ddiv_from_d(a[1]));
        ddiv ay = ddiv_hull(ddiv_from_d(a[2]), ddiv_from_d(a[3]));
        ddiv az = ddiv_hull(ddiv_from_d(a[4]), ddiv_from_d(a[5]));
        int sk = skip_owner_a ? skip_owner_a[i] : -1;
        double best_d2_lo = 1e30;
        for (int j = 0; j < n_b; j++) {
            int same_own = (owner_b && owner_b[j] == sk);
            const double *b = boxes_b + (size_t)j * 6;
            ddiv dfx0 = ddiv_sub(ax, ddiv_hull(ddiv_from_d(b[0]), ddiv_from_d(b[1])));
            ddiv dfy0 = ddiv_sub(ay, ddiv_hull(ddiv_from_d(b[2]), ddiv_from_d(b[3])));
            ddiv dfz0 = ddiv_sub(az, ddiv_hull(ddiv_from_d(b[4]), ddiv_from_d(b[5])));
            for (int ix = 0; ix < 3; ix++) {
                double dx = ddiv_abs_lb(ddiv_add(dfx0, ddiv_from_d(sh[ix])));
                ddiv dx2_d = ddiv_sqr(ddiv_from_d(dx));
                double dx2_lo = maxd(0.0, ddiv_lo_d(dx2_d));
                if (dx2_lo >= best_d2_lo) continue;
                for (int iy = 0; iy < 3; iy++) {
                    double dy = ddiv_abs_lb(ddiv_add(dfy0, ddiv_from_d(sh[iy])));
                    ddiv dxy_d = ddiv_add(dx2_d, ddiv_sqr(ddiv_from_d(dy)));
                    double dxy_lo = maxd(0.0, ddiv_lo_d(dxy_d));
                    if (dxy_lo >= best_d2_lo) continue;
                    for (int iz = 0; iz < 3; iz++) {
                        if (same_own && ix == 1 && iy == 1 && iz == 1) continue;
                        double dz = ddiv_abs_lb(ddiv_add(dfz0, ddiv_from_d(sh[iz])));
                        ddiv dxyz_d = ddiv_add(dxy_d, ddiv_sqr(ddiv_from_d(dz)));
                        double d2_lo = maxd(0.0, ddiv_lo_d(dxyz_d));
                        if (d2_lo < best_d2_lo) best_d2_lo = d2_lo;
                    }
                }
            }
        }
        out_min_lo[i] = ddiv_lo_d(ddiv_sqrt(ddiv_from_d(best_d2_lo)));
    }
}
"""


C99_PORTABLE_FLAGS = ["-O3", "-ffp-contract=off", "-shared", "-fPIC"]
C99_LINK_FLAGS = ["-lm", "-lpthread"]


def compile_temp_s23_lib(tmpdir: Path) -> tuple[ctypes.CDLL, dict]:
    c_file = tmpdir / "s23_stage2_3_wrap.c"
    so_file = tmpdir / "libs23_stage2_3_wrap.so"
    c_file.write_text(C99_S23_WRAPPER)
    ver_proc = subprocess.run(["clang", "--version"], check=True, capture_output=True, text=True)
    clang_ver_lines = [ln.strip() for ln in ver_proc.stdout.strip().splitlines() if ln.strip()]
    cmd = [
        "clang", *C99_PORTABLE_FLAGS,
        f"-I{SCRIPT_DIR}", str(c_file), "-o", str(so_file), *C99_LINK_FLAGS,
    ]
    subprocess.run(cmd, check=True)
    lib = ctypes.CDLL(str(so_file))
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    vp = ctypes.c_void_p

    lib.g20a2a_selftest.argtypes = []
    lib.g20a2a_selftest.restype = ctypes.c_int
    assert lib.g20a2a_selftest() == 1, "FATAL: s20v2_coons_fem_iv selftest failed!"

    lib.g20a2a_ctx_create.argtypes = [dp]
    lib.g20a2a_ctx_create.restype = vp
    lib.g20a2a_ctx_destroy.argtypes = [vp]
    lib.g20a2a_ctx_destroy.restype = None
    lib.g20a2a_ctx_set_ltps.argtypes = [
        vp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ip, ip, ip, ip, ip, ip, ip, dp,
    ]
    lib.g20a2a_ctx_set_ltps.restype = None
    lib.g20a2a_ctx_set_face_spec.argtypes = [
        vp, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ip, ip,
        ctypes.c_double, dp, dp, dp,
        ip, ip, ctypes.c_int, ip, ip,
        ctypes.c_int, dp,
    ]
    lib.g20a2a_ctx_set_face_spec.restype = None
    lib.g20a2a_get_corner_uv.argtypes = [vp, ctypes.c_int, ctypes.c_int, dp]
    lib.g20a2a_get_corner_uv.restype = None
    lib.g20a2a_certify_edges_ddiv_batch.argtypes = [
        vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ctypes.c_int, dp, dp,
    ]
    lib.g20a2a_certify_edges_ddiv_batch.restype = ctypes.c_int
    lib.g20a2a_certify_edges_ddiv_batch_ex.argtypes = [
        vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ctypes.c_int, dp, dp, dp,
    ]
    lib.g20a2a_certify_edges_ddiv_batch_ex.restype = ctypes.c_int
    lib.g20a2a_certify_edges_ddiv_batch_asymp.argtypes = [
        vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ctypes.c_int, dp, dp,
    ]
    lib.g20a2a_certify_edges_ddiv_batch_asymp.restype = ctypes.c_int
    lib.g20_fem_certify_edges_k2_batch.argtypes = [
        vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ctypes.c_int, dp, dp, ip,
    ]
    lib.g20_fem_certify_edges_k2_batch.restype = ctypes.c_int
    lib.g20a2a_build_line_side_4tm.argtypes = [ctypes.c_int, ctypes.c_int, dp, dp, dp, dp]
    lib.g20a2a_build_line_side_4tm.restype = None
    lib.s23_eval_coons_star_and_boxes.argtypes = [
        vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        dp, dp, dp, dp, dp, dp, dp, ip, ctypes.c_int, ctypes.c_int, dp,
    ]
    lib.s23_eval_coons_star_and_boxes.restype = ctypes.c_int
    lib.s23_eval_single_point_ddiv.argtypes = [vp, ctypes.c_int, dp, dp, dp]
    lib.s23_eval_single_point_ddiv.restype = ctypes.c_int
    lib.s23_bruteforce_27shift_box_dist_lo.argtypes = [
        ctypes.c_int, dp, ip, ctypes.c_int, dp, ip, dp,
    ]
    lib.s23_bruteforce_27shift_box_dist_lo.restype = None
    tcb_meta = {
        "clang_version": clang_ver_lines[0] if clang_ver_lines else "unknown",
        "clang_version_full": clang_ver_lines,
        "c99_compiler_flags": C99_PORTABLE_FLAGS + C99_LINK_FLAGS,
        "host_dependent_march_native_used": False,
        "c99_inline_wrapper_sha256": hashlib.sha256(C99_S23_WRAPPER.encode("utf-8")).hexdigest(),
        "ieee754_rounding_mode_verified": "FE_TONEAREST (verified at runtime by g20a2a_selftest / ddiv_self_test)",
        "platform": platform.platform(),
        "system": platform.system(),
        "machine": platform.machine(),
        "python_version": sys.version.split()[0],
        "python_version_full": sys.version.replace("\n", " "),
        "mpmath_version": mp.__version__,
        "numpy_version": np.__version__,
        "numpy_role": "array marshaling to C99 and non-certifying float64 diagnostics only",
    }
    return lib, tcb_meta


def build_curved_sides_multi_offset(
    lib, ctx, edge_id: int, P: int, tau_knots: np.ndarray,
    t_has_corner_0: bool, t_has_corner_1: bool,
    specs: list[tuple[int, tuple, tuple, float, bool]],
) -> list[np.ndarray]:
    """
    Certify edge_id ONCE across all N segments in 106/169-bit intervals and extract all requested
    4-tm1d side slices (so all 3 face branches of e48 are certified in one single C99 pass).
    """
    N = len(tau_knots) - 1
    st1 = 3 * (P + 1) + 1
    nc = 12 if edge_id == 3 else 4
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    n_sp = len(specs)
    raw_all = [np.zeros((N, 4, st1), dtype=np.float64) for _ in range(n_sp)]
    t_tiny_f = 1.0e-7
    p_sub = min(P, 6)
    st1_sub = 3 * (p_sub + 1) + 1
    deg_fit = min(P, 6)
    binom_tab = [[math.comb(n, m) for m in range(n + 1)] for n in range(deg_fit + 1)]

    for k in range(N):
        ta_f, tb_f = float(tau_knots[k]), float(tau_knots[k + 1])
        ta_iv, tb_iv = mp.iv.mpf(ta_f), mp.iv.mpf(tb_f)
        dt_iv = tb_iv - ta_iv
        ht_iv = dt_iv / mp.iv.mpf(2)
        touches_0 = (k == 0 and t_has_corner_0)
        touches_1 = (k == N - 1 and t_has_corner_1)

        if not touches_0 and not touches_1:
            seg6 = np.ascontiguousarray(list(iv_to_ddiv3(ta_iv)) + list(iv_to_ddiv3(tb_iv)), dtype=np.float64)
            out_q6 = np.zeros(6, dtype=np.float64)
            curves = np.zeros(nc * st1, dtype=np.float64)
            ok_1 = np.zeros(1, dtype=np.int32)
            nf = lib.g20_fem_certify_edges_k2_batch(
                ctx, edge_id, P, 1, seg6.ctypes.data_as(dp), 1,
                out_q6.ctypes.data_as(dp), curves.ctypes.data_as(dp), ok_1.ctypes.data_as(ip),
            )
            if nf == 0:
                for idx_sp, (offset_4, *_rest) in enumerate(specs):
                    raw_all[idx_sp][k] = G20A.extract_4tm_slice(curves, P, nc, offset_4, reverse=False).reshape(4, st1)
                continue

        if touches_0:
            sub_ts = [ta_iv] + [mp.iv.mpf(x) for x in np.geomspace(t_tiny_f, tb_f, 22)]
            sub_ts[-1] = tb_iv
            eval_start = 1
        elif touches_1:
            ds = np.geomspace(t_tiny_f, 1.0 - ta_f, 22)[::-1]
            sub_ts = [ta_iv] + [mp.iv.mpf(1.0) - mp.iv.mpf(x) for x in ds[1:]] + [tb_iv]
            eval_start = 0
        else:
            sub_ts = [ta_iv + (tb_iv - ta_iv) * mp.iv.mpf(j) / mp.iv.mpf(16) for j in range(17)]
            eval_start = 0

        eval_end = len(sub_ts) - 1 if not touches_1 else len(sub_ts) - 2
        active_segs = [(sub_ts[j], sub_ts[j + 1]) for j in range(eval_start, eval_end)]
        certified_subs = []
        for _pass in range(22):
            if not active_segs:
                break
            n_act = len(active_segs)
            seg6 = np.ascontiguousarray(
                [x for a_i, b_i in active_segs for x in list(iv_to_ddiv3(a_i)) + list(iv_to_ddiv3(b_i))],
                dtype=np.float64,
            )
            out_q6 = np.zeros(6, dtype=np.float64)
            curves = np.zeros(n_act * nc * st1_sub, dtype=np.float64)
            ok_arr = np.zeros(n_act, dtype=np.int32)
            lib.g20_fem_certify_edges_k2_batch(
                ctx, edge_id, p_sub, n_act, seg6.ctypes.data_as(dp), 16,
                out_q6.ctypes.data_as(dp), curves.ctypes.data_as(dp), ok_arr.ctypes.data_as(ip),
            )
            nxt_active = []
            for idx_s, (a_i, b_i) in enumerate(active_segs):
                if ok_arr[idx_s] == 1:
                    c_slice = curves[idx_s * nc * st1_sub:(idx_s + 1) * nc * st1_sub].copy()
                    certified_subs.append((a_i, b_i, c_slice, p_sub))
                else:
                    mid = (a_i + b_i) / mp.iv.mpf(2)
                    assert float((b_i - a_i).b) > 1e-13, f"Edge {edge_id} stuck at [{a_i}, {b_i}]"
                    nxt_active.append((a_i, mid))
                    nxt_active.append((mid, b_i))
            active_segs = nxt_active
        assert not active_segs, f"Edge {edge_id} seg {k} adaptive subdivision failed!"
        certified_subs.sort(key=lambda item: float(item[0].a))

        for idx_sp, (offset_4, corner_start_uv, corner_end_uv, M036_ub, _rev) in enumerate(specs):
            if touches_0 or touches_1:
                du_dt_hull = dv_dt_hull = None
                for a_i, b_i, c_slice, p_s in certified_subs:
                    sl = G20A.extract_4tm_slice(c_slice, p_s, nc, offset_4, reverse=False).reshape(4, 3 * (p_s + 1) + 1)
                    ht_sub = (b_i - a_i) / mp.iv.mpf(2)
                    du_r = G2B.tm1d_packed_range_iv(sl[2], p_s) / ht_sub
                    dv_r = G2B.tm1d_packed_range_iv(sl[3], p_s) / ht_sub
                    du_dt_hull = du_r if du_dt_hull is None else iv_hull(du_dt_hull, du_r)
                    dv_dt_hull = dv_r if dv_dt_hull is None else iv_hull(dv_dt_hull, dv_r)
                pad_tip = (mp.iv.mpf(M036_ub) / mp.iv.mpf("0.64")) * ((mp.iv.mpf(2) * mp.iv.mpf(t_tiny_f)) ** mp.iv.mpf("0.64")) * mp.iv.mpf(8)
                du_dt_hull = mp.iv.mpf([du_dt_hull.a - pad_tip.b, du_dt_hull.b + pad_tip.b])
                dv_dt_hull = mp.iv.mpf([dv_dt_hull.a - pad_tip.b, dv_dt_hull.b + pad_tip.b])
                if touches_0:
                    Pa = corner_start_uv
                    sl_end = G20A.extract_4tm_slice(certified_subs[-1][2], certified_subs[-1][3], nc, offset_4, False)
                    st_e = 3 * (certified_subs[-1][3] + 1) + 1
                    Pb = (
                        ddiv3_to_iv(*G20A.eval_tm1d_packed_at(sl_end[0:st_e], certified_subs[-1][3], +1.0)),
                        ddiv3_to_iv(*G20A.eval_tm1d_packed_at(sl_end[st_e:2 * st_e], certified_subs[-1][3], +1.0)),
                    )
                else:
                    sl_st = G20A.extract_4tm_slice(certified_subs[0][2], certified_subs[0][3], nc, offset_4, False)
                    st_s = 3 * (certified_subs[0][3] + 1) + 1
                    Pa = (
                        ddiv3_to_iv(*G20A.eval_tm1d_packed_at(sl_st[0:st_s], certified_subs[0][3], -1.0)),
                        ddiv3_to_iv(*G20A.eval_tm1d_packed_at(sl_st[st_s:2 * st_s], certified_subs[0][3], -1.0)),
                    )
                    Pb = corner_end_uv
                u_mid = (Pa[0] + Pb[0]) / mp.iv.mpf(2)
                v_mid = (Pa[1] + Pb[1]) / mp.iv.mpf(2)
                du_lin = (Pb[0] - Pa[0]) / mp.iv.mpf(2)
                dv_lin = (Pb[1] - Pa[1]) / mp.iv.mpf(2)
                rem_du = iv_abs_ub(du_dt_hull * ht_iv - du_lin)
                rem_dv = iv_abs_ub(dv_dt_hull * ht_iv - dv_lin)
                ep_rad_u = max(f64_up(mp.iv.mpf(Pa[0].b - Pa[0].a)), f64_up(mp.iv.mpf(Pb[0].b - Pb[0].a)))
                ep_rad_v = max(f64_up(mp.iv.mpf(Pa[1].b - Pa[1].a)), f64_up(mp.iv.mpf(Pb[1].b - Pb[1].a)))
                raw_all[idx_sp][k, 0] = G2B.pack_deg1_tm1d(P, u_mid, du_lin, f64_up(mp.iv.mpf(ep_rad_u) + mp.iv.mpf(rem_du)))
                raw_all[idx_sp][k, 1] = G2B.pack_deg1_tm1d(P, v_mid, dv_lin, f64_up(mp.iv.mpf(ep_rad_v) + mp.iv.mpf(rem_dv)))
                raw_all[idx_sp][k, 2] = G2B.pack_deg1_tm1d(P, du_lin, mp.iv.mpf(0), rem_du)
                raw_all[idx_sp][k, 3] = G2B.pack_deg1_tm1d(P, dv_lin, mp.iv.mpf(0), rem_dv)
            else:
                sub_data = []
                for a_i, b_i, c_slice, p_s in certified_subs:
                    sl = G20A.extract_4tm_slice(c_slice, p_s, nc, offset_4, reverse=False).reshape(4, 3 * (p_s + 1) + 1)
                    xi0_s = (a_i + b_i - ta_iv - tb_iv) / dt_iv
                    hxi_s = (b_i - a_i) / dt_iv
                    sub_data.append((sl, p_s, xi0_s, hxi_s))
                for comp in range(4):
                    xs_fit, ys_fit = [], []
                    for sl, p_s, xi0_s, hxi_s in sub_data:
                        ih_f = float((mp.iv.mpf(1) / hxi_s).mid) if comp >= 2 else 1.0
                        x0_f, hx_f = float(xi0_s.mid), float(hxi_s.mid)
                        for z_pt in (-1.0, 0.0, 1.0):
                            v3 = G20A.eval_tm1d_packed_at(sl[comp], p_s, z_pt)
                            xs_fit.append(x0_f + hx_f * z_pt)
                            ys_fit.append(v3[0] * ih_f)
                    c_fit = np.polyfit(np.array(xs_fit), np.array(ys_fit), deg_fit)[::-1]
                    c_fit_iv = [mp.iv.mpf(float(v)) for v in c_fit]
                    rem_max = 0.0
                    for sl, p_s, xi0_s, hxi_s in sub_data:
                        scale_iv = (mp.iv.mpf(1) / hxi_s) if comp >= 2 else mp.iv.mpf(1)
                        max_m = max(deg_fit, p_s)
                        p_zeta = [mp.iv.mpf(0)] * (max_m + 1)
                        xi0_pw, hxi_pw = [mp.iv.mpf(1)], [mp.iv.mpf(1)]
                        for _ in range(1, deg_fit + 1):
                            xi0_pw.append(xi0_pw[-1] * xi0_s)
                            hxi_pw.append(hxi_pw[-1] * hxi_s)
                        for j_c in range(deg_fit + 1):
                            cj = c_fit_iv[j_c]
                            for m_c in range(j_c + 1):
                                p_zeta[m_c] += cj * mp.iv.mpf(binom_tab[j_c][m_c]) * xi0_pw[j_c - m_c] * hxi_pw[m_c]
                        err_iv = mp.iv.mpf(float(sl[comp, 3 * (p_s + 1)])) * mp.iv.mpf(iv_abs_ub(scale_iv))
                        for m_c in range(max_m + 1):
                            fm = (
                                ddiv3_to_iv(float(sl[comp, 3 * m_c]), float(sl[comp, 3 * m_c + 1]), float(sl[comp, 3 * m_c + 2])) * scale_iv
                                if m_c <= p_s else mp.iv.mpf(0)
                            )
                            err_iv += mp.iv.mpf(iv_abs_ub(fm - p_zeta[m_c]))
                        rem_max = max(rem_max, f64_up(err_iv))
                    packed_c = np.zeros(st1, dtype=np.float64)
                    for j_c in range(deg_fit + 1):
                        d3 = iv_to_ddiv3(c_fit_iv[j_c])
                        packed_c[3 * j_c], packed_c[3 * j_c + 1], packed_c[3 * j_c + 2] = d3
                    packed_c[3 * (P + 1)] = rem_max
                    raw_all[idx_sp][k, comp] = packed_c

    outs = []
    for idx_sp, (*_r, reverse) in enumerate(specs):
        raw_4tm = raw_all[idx_sp]
        if not reverse:
            outs.append(np.ascontiguousarray(raw_4tm.reshape(-1), dtype=np.float64))
        else:
            rev_4tm = raw_4tm[::-1].copy()
            for m in range(P + 1):
                if m % 2 == 1:
                    rev_4tm[:, 0:2, 3 * m:3 * m + 2] *= -1.0
                else:
                    rev_4tm[:, 2:4, 3 * m:3 * m + 2] *= -1.0
            outs.append(np.ascontiguousarray(rev_4tm.reshape(-1), dtype=np.float64))
    return outs


# =============================================================================
# 3. 169-Bit Near-Corner FTC Star-Shapedness, Radius & 3D Box Certifier
# =============================================================================

def certify_near_corner_cell_star_ftc_mpiv(
    fid: int, bot_s, top_s, lft_s, rgt_s, P00_i, P10_i, P01_i, P11_i,
    tau_knots: np.ndarray, ii: int, jj: int, P_FEM: int,
    uc_iv, vc_iv, h0_iv, gu_iv, gv_iv, M036_c_iv, max_grad_iv,
) -> dict:
    """
    100% outward-rounded 169-bit mpmath.iv Coons + domain-contained proportional-angle FTC enclosure
    on a near-corner cell (ii, jj) inside a 2x2 Hardy corner block (4x4 sub-cell centered mean-value union):
      - Certifies det(DPhi) > 0 and r_max < 0.065 on every sub-box.
      - Uses the exact proportional-angle trajectory gamma_z(rho) = z_c + rho*(cos theta(rho), sin theta(rho))
        inside overline{Omega_f} cap B_{r_max}(z_c) with certified path-speed factor
        kappa_path = 1 / cos(2 * Delta_theta_2D(r_max)) (Delta_theta_2D = (K_2D / 0.64) * r_max^{0.64}),
        guaranteeing 100% containment inside Gate 20A-2A's certified M036_c domain without convexity assumptions.
      - Encloses h_f(u, v) = h0 + gu*(u - u_c) + gv*(v - v_c) +- kappa_path^2 * M036_c / (0.64 * 1.64) * r_max^{1.64}
        and grad h_f(u, v) = (gu, gv) +- kappa_path * (M036_c / 0.64) * r_max^{0.64} (intersected with +-max_grad_iv).
      - Encloses outward support functions star1, star2 and Euclidean radii r1, r2 for F1+ (Z12, Z14)
        and F2+/- (BOTH F2+ and C_2'-antisymmetric F2- for Z14!).
    """
    st1 = 3 * (P_FEM + 1) + 1
    half_s5 = mp.iv.sqrt(mp.iv.mpf(5)) / mp.iv.mpf(2)
    qtr_s2 = mp.iv.sqrt(mp.iv.mpf(2)) / mp.iv.mpf(4)
    qtr_s6 = mp.iv.sqrt(mp.iv.mpf(6)) / mp.iv.mpf(4)
    K2d_c = mp.iv.sqrt(mp.iv.mpf(2)) * (mp.iv.mpf(1) + max_grad_iv ** 2) * M036_c_iv

    def side_eval_pt(side_arr, seg_idx, xi_val_f):
        base = seg_idx * 4 * st1
        u_pt = ddiv3_to_iv(*G20A.eval_tm1d_packed_at(side_arr[base:base + st1], P_FEM, xi_val_f))
        v_pt = ddiv3_to_iv(*G20A.eval_tm1d_packed_at(side_arr[base + st1:base + 2 * st1], P_FEM, xi_val_f))
        return u_pt, v_pt

    def side_sub_ranges(side_arr, seg_idx, xi_box):
        base = seg_idx * 4 * st1
        u_r = G2B.tm1d_packed_subrange_iv(side_arr[base:base + st1], P_FEM, xi_box)
        v_r = G2B.tm1d_packed_subrange_iv(side_arr[base + st1:base + 2 * st1], P_FEM, xi_box)
        du_r = G2B.tm1d_packed_subrange_iv(side_arr[base + 2 * st1:base + 3 * st1], P_FEM, xi_box)
        dv_r = G2B.tm1d_packed_subrange_iv(side_arr[base + 3 * st1:base + 4 * st1], P_FEM, xi_box)
        return (u_r, v_r), (du_r, dv_r)

    sa_i, sb_i = mp.iv.mpf(tau_knots[ii]), mp.iv.mpf(tau_knots[ii + 1])
    ta_i, tb_i = mp.iv.mpf(tau_knots[jj]), mp.iv.mpf(tau_knots[jj + 1])
    inv_hs = mp.iv.mpf(2) / (sb_i - sa_i)
    inv_ht = mp.iv.mpf(2) / (tb_i - ta_i)

    n_sub = 4
    ds_sub = (sb_i - sa_i) / mp.iv.mpf(n_sub)
    dt_sub = (tb_i - ta_i) / mp.iv.mpf(n_sub)
    dxi_sub = mp.iv.mpf(2) / mp.iv.mpf(n_sub)

    u_hull = v_hull = h_hull = None
    st1_lo = mp.iv.mpf("1e9")
    st2_lo = mp.iv.mpf("1e9")
    r1_lo = mp.iv.mpf("1e9")
    r1_hi = mp.iv.mpf(0)
    r2_lo = mp.iv.mpf("1e9")
    r2_hi = mp.iv.mpf(0)
    det_lo = mp.iv.mpf("1e9")
    rmax_cell = mp.iv.mpf(0)

    for a_s in range(n_sub):
        s_a = sa_i + mp.iv.mpf(a_s) * ds_sub
        s_b = s_a + ds_sub
        s_box = mp.iv.mpf([s_a.a, s_b.b])
        s_m = (s_a + s_b) / mp.iv.mpf(2)
        xi_a = mp.iv.mpf(-1) + mp.iv.mpf(a_s) * dxi_sub
        xi_b = xi_a + dxi_sub
        xi_box = mp.iv.mpf([xi_a.a, xi_b.b])
        xi_m_f = -1.0 + (2.0 * a_s + 1.0) / n_sub
        b_p, b_d = side_sub_ranges(bot_s, ii, xi_box)
        t_p, t_d = side_sub_ranges(top_s, ii, xi_box)
        bm_pt = side_eval_pt(bot_s, ii, xi_m_f)
        tm_pt = side_eval_pt(top_s, ii, xi_m_f)
        for b_s in range(n_sub):
            t_a = ta_i + mp.iv.mpf(b_s) * dt_sub
            t_b = t_a + dt_sub
            t_box = mp.iv.mpf([t_a.a, t_b.b])
            t_m = (t_a + t_b) / mp.iv.mpf(2)
            et_a = mp.iv.mpf(-1) + mp.iv.mpf(b_s) * dxi_sub
            et_b = et_a + dxi_sub
            et_box = mp.iv.mpf([et_a.a, et_b.b])
            et_m_f = -1.0 + (2.0 * b_s + 1.0) / n_sub
            l_p, l_d = side_sub_ranges(lft_s, jj, et_box)
            r_p, r_d = side_sub_ranges(rgt_s, jj, et_box)
            lm_pt = side_eval_pt(lft_s, jj, et_m_f)
            rm_pt = side_eval_pt(rgt_s, jj, et_m_f)

            ps_sub, pt_sub, uv_sub = [], [], []
            for m in range(2):
                db, dt_, dl, dr = b_d[m] * inv_hs, t_d[m] * inv_hs, l_d[m] * inv_ht, r_d[m] * inv_ht
                ps = ((mp.iv.mpf(1) - t_box) * db + t_box * dt_ + (r_p[m] - l_p[m])
                      - ((mp.iv.mpf(1) - t_box) * (P10_i[m] - P00_i[m]) + t_box * (P11_i[m] - P01_i[m])))
                pt = ((t_p[m] - b_p[m]) + (mp.iv.mpf(1) - s_box) * dl + s_box * dr
                      - ((mp.iv.mpf(1) - s_box) * (P01_i[m] - P00_i[m]) + s_box * (P11_i[m] - P10_i[m])))
                p_mid = ((mp.iv.mpf(1) - t_m) * bm_pt[m] + t_m * tm_pt[m]
                         + (mp.iv.mpf(1) - s_m) * lm_pt[m] + s_m * rm_pt[m]
                         - ((mp.iv.mpf(1) - s_m) * (mp.iv.mpf(1) - t_m) * P00_i[m]
                            + s_m * (mp.iv.mpf(1) - t_m) * P10_i[m]
                            + (mp.iv.mpf(1) - s_m) * t_m * P01_i[m]
                            + s_m * t_m * P11_i[m]))
                rad_m = (mp.iv.mpf(iv_abs_ub(ps)) * ds_sub + mp.iv.mpf(iv_abs_ub(pt)) * dt_sub) / mp.iv.mpf(2)
                pm = mp.iv.mpf([p_mid.a - rad_m.b, p_mid.b + rad_m.b])
                ps_sub.append(ps)
                pt_sub.append(pt)
                uv_sub.append(pm)

            det_s = ps_sub[0] * pt_sub[1] - ps_sub[1] * pt_sub[0]
            assert det_s.a > 0, f"det(DPhi) <= 0 on corner cell (fid={fid}, {ii}, {jj})"
            det_lo = iv_min_lo(det_lo, det_s)

            u_s, v_s = uv_sub
            du_s = u_s - uc_iv
            dv_s = v_s - vc_iv
            rmax_s = mp.iv.sqrt(mp.iv.mpf(iv_abs_ub(du_s)) ** 2 + mp.iv.mpf(iv_abs_ub(dv_s)) ** 2)
            assert rmax_s.b < (mp.iv.mpf(65) / mp.iv.mpf(1000)).a, f"Corner FTC cell escaped r <= 0.065: {rmax_s}"
            rmax_cell = iv_max_hi(rmax_cell, rmax_s)

            dth_2d = (K2d_c / mp.iv.mpf("0.64")) * (rmax_s ** mp.iv.mpf("0.64"))
            assert (mp.iv.mpf(2) * dth_2d).b < (mp.iv.mpf(1) / mp.iv.mpf(4)).a, f"2D boundary angular drift too wide: {dth_2d}"
            kap_path = mp.iv.mpf(1) / mp.iv.cos(mp.iv.mpf(2) * dth_2d)

            dgrad = kap_path * (M036_c_iv / mp.iv.mpf("0.64")) * (rmax_s ** mp.iv.mpf("0.64"))
            dh_rem = (kap_path ** 2) * (M036_c_iv / (mp.iv.mpf("0.64") * mp.iv.mpf("1.64"))) * (rmax_s ** mp.iv.mpf("1.64"))
            h_s = h0_iv + gu_iv * du_s + gv_iv * dv_s + mp.iv.mpf([-dh_rem.b, dh_rem.b])
            hu_raw = gu_iv + mp.iv.mpf([-dgrad.b, dgrad.b])
            hv_raw = gv_iv + mp.iv.mpf([-dgrad.b, dgrad.b])
            hu_lo = max(hu_raw.a, -max_grad_iv.b)
            hu_hi = min(hu_raw.b, max_grad_iv.b)
            hv_lo = max(hv_raw.a, -max_grad_iv.b)
            hv_hi = min(hv_raw.b, max_grad_iv.b)
            assert hu_lo <= hu_hi and hv_lo <= hv_hi
            hu_s = mp.iv.mpf([hu_lo, hu_hi])
            hv_s = mp.iv.mpf([hv_lo, hv_hi])

            u_hull = u_s if u_hull is None else iv_hull(u_hull, u_s)
            v_hull = v_s if v_hull is None else iv_hull(v_hull, v_s)
            h_hull = h_s if h_hull is None else iv_hull(h_hull, h_s)

            sqg_ub = mp.iv.sqrt(
                mp.iv.mpf(1) + mp.iv.mpf(iv_abs_ub(hu_s)) ** 2 + mp.iv.mpf(iv_abs_ub(hv_s)) ** 2
            )
            if fid == 0:
                phi1 = h_s - u_s * hu_s - v_s * hv_s
                num2 = half_s5 - phi1
                assert phi1.a > 0 and num2.a > 0
                st1_lo = iv_min_lo(st1_lo, mp.iv.mpf(phi1.a) / mp.iv.mpf(sqg_ub.b))
                st2_lo = iv_min_lo(st2_lo, mp.iv.mpf(num2.a) / mp.iv.mpf(sqg_ub.b))

                uv_lb2 = mp.iv.mpf(iv_abs_lb(u_s)) ** 2 + mp.iv.mpf(iv_abs_lb(v_s)) ** 2
                uv_ub2 = mp.iv.mpf(iv_abs_ub(u_s)) ** 2 + mp.iv.mpf(iv_abs_ub(v_s)) ** 2
                h_sh = h_s - half_s5
                r1_lo = iv_min_lo(r1_lo, mp.iv.sqrt(uv_lb2 + mp.iv.mpf(iv_abs_lb(h_s)) ** 2))
                r1_hi = iv_max_hi(r1_hi, mp.iv.sqrt(uv_ub2 + mp.iv.mpf(iv_abs_ub(h_s)) ** 2))
                r2_lo = iv_min_lo(r2_lo, mp.iv.sqrt(uv_lb2 + mp.iv.mpf(iv_abs_lb(h_sh)) ** 2))
                r2_hi = iv_max_hi(r2_hi, mp.iv.sqrt(uv_ub2 + mp.iv.mpf(iv_abs_ub(h_sh)) ** 2))
            else:
                u_sh = u_s - qtr_s2
                phi2 = h_s - u_sh * hu_s - v_s * hv_s
                num1 = qtr_s6 + phi2
                num2 = qtr_s6 - phi2
                assert num1.a > 0 and num2.a > 0
                st1_lo = iv_min_lo(st1_lo, mp.iv.mpf(num1.a) / mp.iv.mpf(sqg_ub.b))
                st2_lo = iv_min_lo(st2_lo, mp.iv.mpf(num2.a) / mp.iv.mpf(sqg_ub.b))

                uv_lb2 = mp.iv.mpf(iv_abs_lb(u_sh)) ** 2 + mp.iv.mpf(iv_abs_lb(v_s)) ** 2
                uv_ub2 = mp.iv.mpf(iv_abs_ub(u_sh)) ** 2 + mp.iv.mpf(iv_abs_ub(v_s)) ** 2
                hp = qtr_s6 + h_s
                hm = qtr_s6 - h_s
                r1_lo = iv_min_lo(r1_lo, mp.iv.sqrt(uv_lb2 + mp.iv.mpf(iv_abs_lb(hp)) ** 2))
                r1_hi = iv_max_hi(r1_hi, mp.iv.sqrt(uv_ub2 + mp.iv.mpf(iv_abs_ub(hp)) ** 2))
                r2_lo = iv_min_lo(r2_lo, mp.iv.sqrt(uv_lb2 + mp.iv.mpf(iv_abs_lb(hm)) ** 2))
                r2_hi = iv_max_hi(r2_hi, mp.iv.sqrt(uv_ub2 + mp.iv.mpf(iv_abs_ub(hm)) ** 2))

    return {
        "u_b": u_hull, "v_b": v_hull, "h_b": h_hull,
        "st1_lo": st1_lo, "st2_lo": st2_lo,
        "r1_lo": r1_lo, "r1_hi": r1_hi,
        "r2_lo": r2_lo, "r2_hi": r2_hi,
        "det_lo": det_lo, "rmax": rmax_cell,
    }


# =============================================================================
# 4. Main Gate S23-G Execution
# =============================================================================

def run_gate_s23_g() -> dict:
    t0 = time.time()
    print("=" * 82)
    print("  SPEC S23 — GATE S23-G (169-BIT CHAMBER STAR-SHAPEDNESS & DUAL VOLUME-FIXING)")
    print("=" * 82, flush=True)

    # -------------------------------------------------------------------------
    # Step 0: Verify exact SHA-256 chain of all 11 pinned upstream artifacts!
    # -------------------------------------------------------------------------
    verified_shas = {}
    for key, (path, expected_sha) in PINNED_ARTIFACTS.items():
        assert path.exists(), f"Missing pinned frozen artifact {key}: {path}"
        actual_sha = sha256_file(path)
        assert actual_sha == expected_sha, (
            f"SHA-256 mismatch on frozen artifact {key}: got {actual_sha}, expected {expected_sha}"
        )
        verified_shas[key] = actual_sha

    surr_data = json.loads(PINNED_ARTIFACTS["surrogate_json"][0].read_text())
    ltps_data = json.loads(PINNED_ARTIFACTS["ltps_json"][0].read_text())
    c2a = json.loads(PINNED_ARTIFACTS["s20v2_gate20a2a_certificate"][0].read_text())
    c2b = json.loads(PINNED_ARTIFACTS["s21_gate20a2b_certificate"][0].read_text())
    c2c = json.loads(PINNED_ARTIFACTS["s21_gate20a2c_certificate"][0].read_text())
    c20b = json.loads(PINNED_ARTIFACTS["s21_gate20b_certificate"][0].read_text())
    cs0 = json.loads(PINNED_ARTIFACTS["s21_stage0_certificate"][0].read_text())
    cs22 = json.loads(PINNED_ARTIFACTS["s22_stage1_certificate"][0].read_text())

    for tag_c, obj_c in (("20A-2A", c2a), ("20A-2B", c2b), ("20A-2C", c2c), ("20B", c20b), ("S21", cs0), ("S22", cs22)):
        assert obj_c["status"] == "PASS", f"Upstream certificate {tag_c} status != PASS!"
    assert cs22["frozen_s21_sha256_verified"]["s21_gate20a2c_certificate"] == verified_shas["s21_gate20a2c_certificate"]
    assert cs22["frozen_s21_sha256_verified"]["s21_gate20b_certificate"] == verified_shas["s21_gate20b_certificate"]
    print(f"  [SHA-256] Verified all {len(verified_shas)} frozen S20/S21/S22 & C99 TCB artifacts ({time.time() - t0:.2f}s).", flush=True)

    # -------------------------------------------------------------------------
    # Step 1: Extract certified S20v4/S21 Theorem 20A true-vs-surrogate bounds
    # -------------------------------------------------------------------------
    obs = c2c["theorem_20a_observables"]
    br = obs["surrogate_bridge_tolerances"]
    tn = c2c["two_norm_contraction_closure"]
    ds_grp = tn["delta_s_groups_ub"]
    df_b = c2c["diffeo_frame_bounds"]
    emb_b = c2c["explicit_nonlinear_constants"]["embeddings"]

    eps_h0p = mp.iv.mpf(br["eps_h0p_ub"])
    dgrad_tot = mp.iv.mpf(br["dgrad_tot_ub"])
    r3_ub = mp.iv.mpf(tn["r3_ub"])
    ds_pos = mp.iv.mpf(ds_grp["pos"])
    ds_rot = mp.iv.mpf(ds_grp["rot"])
    ds_dp = mp.iv.mpf(ds_grp["dp"])
    dc_nu2 = mp.iv.mpf(ds_grp["nu2"])
    dc_nu3 = mp.iv.mpf(ds_grp["nu3"])

    M_grad_f1_surr = mp.iv.mpf(c2a["geometry_bounds"]["F1"]["max_grad_all_ub"])
    M_grad_f2_surr = mp.iv.mpf(c2a["geometry_bounds"]["F2"]["max_grad_all_ub"])
    M_grad_surr = iv_max_hi(M_grad_f1_surr, M_grad_f2_surr)

    th0_iv = iv_acos(mp.iv.mpf(-1) / mp.iv.mpf(3))
    h_th_iv = th0_iv / mp.iv.mpf(2)
    nu2_iv = mp.iv.pi / th0_iv
    nu3_iv = mp.iv.mpf(2) * nu2_iv - mp.iv.mpf(1)

    # Full 3D position displacement |X* - X_0|_2 <= dX_true_ub across w, Hanzawa psi_0, Phi_{s_pos, s_rot}, and corner jet:
    R_jet_max_iv = mp.iv.mpf("0.245")  # strictly above max(R_jet_24k=0.24, R_jet_6d=0.17, R_jet_16i=0.155)
    dh_jet_0_ub = (
        mp.iv.mpf("0.25") * (R_jet_max_iv ** 2) * ds_dp
        + mp.iv.sqrt(mp.iv.mpf(2)) * (R_jet_max_iv ** nu2_iv) * dc_nu2
        + mp.iv.sqrt(mp.iv.mpf(2)) * (R_jet_max_iv ** nu3_iv) * dc_nu3
    )
    dX_true_ub = (
        mp.iv.mpf(emb_b["C_inf_w_ub"]) * r3_ub
        + mp.iv.mpf(emb_b["C_psi0_inf_ub"]) * r3_ub * (mp.iv.mpf(1) + M_grad_surr)
        + mp.iv.mpf(df_b["M_phi0_pos_ub"]) * ds_pos
        + mp.iv.mpf(df_b["M_phi0_rot_ub"]) * ds_rot
        + dh_jet_0_ub
    )
    eps_Phi = iv_max_hi(
        mp.iv.mpf(df_b["dDPhi_linf_ub"]),
        mp.iv.mpf(df_b["M_phi1_pos_ub"]) * ds_pos + mp.iv.mpf(df_b["M_phi1_rot_ub"]) * ds_rot,
    )
    assert eps_Phi.b < 1.0e-3 and eps_h0p.b < 1.0e-3
    # Full 3D unit-normal displacement |nu*(X*) - nu_0(X_0)|_2 <= dnu_true_ub (enclosing both graph+Phi and DPsi_f bounds):
    dnu_true_ub = iv_max_hi(
        dgrad_tot + (mp.iv.mpf(2) * eps_Phi) / (mp.iv.mpf(1) - eps_Phi),
        (mp.iv.mpf(2) * eps_h0p) / (mp.iv.mpf(1) - eps_h0p),
    )
    dX_pad = mp.iv.mpf([-dX_true_ub.b, dX_true_ub.b])

    # -------------------------------------------------------------------------
    # Step 2: Build 169-bit surrogate frames, SO(3) corner jets, and C99 context
    # -------------------------------------------------------------------------
    jet_iv = [G20A.qd4_hex_to_iv(row) for row in surr_data["jet_qd4_hex"]]
    ak_iv, bk_iv, si_iv, om24_iv, om16_iv, dp_iv = jet_iv[:6]
    df_geom = DF.certify_pm3n_frame_geometry_iv(ak_iv, bk_iv, si_iv)
    assert max(df_geom["R_jet_24k"], df_geom["R_jet_6d"], df_geom["R_jet_16i"]) < float(R_jet_max_iv.a)

    is2 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(2))
    is3 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(3))
    is5 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(5))
    is6 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(6))
    s2_iv = mp.iv.sqrt(mp.iv.mpf(2))
    s3_iv = mp.iv.sqrt(mp.iv.mpf(3))
    s5_iv = mp.iv.sqrt(mp.iv.mpf(5))
    s23 = mp.iv.sqrt(mp.iv.mpf(2) / mp.iv.mpf(3))

    E1_U = [mp.iv.mpf(-2) * is5, mp.iv.mpf(0), is5]
    E1_V = [mp.iv.mpf(0), mp.iv.mpf(1), mp.iv.mpf(0)]
    N1_0 = [is5, mp.iv.mpf(0), mp.iv.mpf(2) * is5]
    O1 = [mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0)]

    E2_U = [-is2, mp.iv.mpf(0), is2]
    E2_V = [-is3, -is3, -is3]
    N2_0 = [-is6, mp.iv.mpf(2) * is6, -is6]
    O2 = [mp.iv.mpf("0.5"), mp.iv.mpf("0.5"), mp.iv.mpf("0.5")]

    def build_sec(rays, i, j):
        b = G20A._iv_vec_unit([rays[i][m] + rays[j][m] for m in range(3)])
        w = G20A._iv_vec_unit([rays[j][m] - rays[i][m] for m in range(3)])
        n = G20A._iv_vec_unit(G20A._iv_vec_cross(b, w))
        return b, w, n

    def make_corner_so3_light(pt, b, w, n, Eu, Ev, N0, Of):
        D = [pt[m] - Of[m] for m in range(3)]
        u0 = G20A._iv_vec_dot(D, Eu)
        v0 = G20A._iv_vec_dot(D, Ev)
        h0 = G20A._iv_vec_dot(D, N0)
        c0 = G20A._iv_vec_dot(n, N0)
        inv_c0 = mp.iv.mpf(1) / c0
        au, av = G20A._iv_vec_dot(n, Eu), G20A._iv_vec_dot(n, Ev)
        return {"u0": u0, "v0": v0, "h0": h0, "gu": -au * inv_c0, "gv": -av * inv_c0}

    rays_24 = [
        [mp.iv.mpf(0), mp.iv.cos(om24_iv), mp.iv.sin(om24_iv)],
        [mp.iv.mpf(0), mp.iv.cos(om24_iv - th0_iv), mp.iv.sin(om24_iv - th0_iv)],
        [s23, -is3 * mp.iv.cos(om24_iv - h_th_iv), -is3 * mp.iv.sin(om24_iv - h_th_iv)],
        [-s23, -is3 * mp.iv.cos(om24_iv - h_th_iv), -is3 * mp.iv.sin(om24_iv - h_th_iv)],
    ]
    ea = [-is2, mp.iv.mpf(0), is2]
    eb = [-is6, mp.iv.mpf(2) * is6, -is6]
    m13 = mp.iv.mpf(-1) / mp.iv.mpf(3)
    k28 = mp.iv.sqrt(mp.iv.mpf(8)) / mp.iv.mpf(3)
    r16_0 = [is3, is3, is3]
    r16_1 = [m13 * r16_0[m] + k28 * (mp.iv.cos(om16_iv) * ea[m] + mp.iv.sin(om16_iv) * eb[m]) for m in range(3)]
    r16_2 = [r16_1[1], r16_1[2], r16_1[0]]
    r16_3 = [r16_2[1], r16_2[2], r16_2[0]]
    rays_16 = [r16_0, r16_1, r16_2, r16_3]
    rays_6d = [
        [mp.iv.mpf(0), -is3, -s23],
        [mp.iv.mpf(0), -is3, s23],
        [s23, is3, mp.iv.mpf(0)],
        [-s23, is3, mp.iv.mpf(0)],
    ]
    cyc = lambda v: [v[2], v[0], v[1]]

    p24 = [mp.iv.mpf(0), bk_iv, ak_iv]
    p10 = [ak_iv, mp.iv.mpf(0), bk_iv]
    p16 = [si_iv, si_iv, si_iv]
    p6d = [mp.iv.mpf(0), mp.iv.mpf("0.5"), mp.iv.mpf(1)]

    b, w, n = build_sec(rays_24, 2, 3)
    c_f1_0 = make_corner_so3_light(p10, cyc(b), cyc(w), cyc(n), E1_U, E1_V, N1_0, O1)
    b, w, n = build_sec(rays_16, 1, 3)
    c_f1_1 = make_corner_so3_light(p16, b, w, n, E1_U, E1_V, N1_0, O1)
    b, w, n = build_sec(rays_24, 0, 2)
    c_f1_2 = make_corner_so3_light(p24, b, w, n, E1_U, E1_V, N1_0, O1)

    b, w, n = build_sec(rays_6d, 0, 2)
    c_f2_0 = make_corner_so3_light(p6d, b, w, n, E2_U, E2_V, N2_0, O2)
    b, w, n = build_sec(rays_24, 1, 2)
    c_f2_1 = make_corner_so3_light(p24, b, w, n, E2_U, E2_V, N2_0, O2)
    b, w, n = build_sec(rays_16, 0, 1)
    c_f2_2 = make_corner_so3_light(p16, b, w, n, E2_U, E2_V, N2_0, O2)
    corners_so3 = [[c_f1_0, c_f1_1, c_f1_2], [c_f2_0, c_f2_1, c_f2_2]]

    dp_orbits = {
        "w24": [mp.iv.mpf(0), dp_iv, -dp_iv, mp.iv.mpf(0), mp.iv.mpf(0), dp_iv],
        "w16": [mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), -dp_iv, dp_iv, -dp_iv],
        "w6d": [mp.iv.mpf(0)] * 6,
    }
    # Spec S20v2 Amendment A1: exact algebraic sub-threshold corner basis (nu <= 2.75) -- every
    # Python mp.iv and C99 dd_iv evaluator below encloses the EXACT surrogate; no raw ltps.json
    # coefficient with nu <= 2.75 is used (each coefficient reaches C with its outward radius).
    orbits_exact_iv, _a1_diag = G20A.build_exact_ltps_iv(surr_data, ltps_data)
    cap_info_fast = {"jet_iv": jet_iv, "orbits_exact_iv": orbits_exact_iv}

    with tempfile.TemporaryDirectory(prefix="s23_gate_g_") as tmp:
        tmpdir = Path(tmp)
        lib, tcb_meta = compile_temp_s23_lib(tmpdir)
        dp = ctypes.POINTER(ctypes.c_double)
        ip = ctypes.POINTER(ctypes.c_int)
        ctx, face_specs = G20A.create_c99_ctx(lib, surr_data, cap_info_fast)

        try:
            tau_knots = np.array(c20b["mesh_and_hardy"]["tau_knots"], dtype=np.float64)
            N = len(tau_knots) - 1
            P_FEM = 6
            st1 = 3 * (P_FEM + 1) + 1
            c_uv = [[None] * 3 for _ in range(2)]
            for fid in range(2):
                for cidx in range(3):
                    buf = np.zeros(6, dtype=np.float64)
                    lib.g20a2a_get_corner_uv(ctx, fid, cidx, buf.ctypes.data_as(dp))
                    c_uv[fid][cidx] = (tuple(buf[0:3]), tuple(buf[3:6]))

            seg_a1 = np.ascontiguousarray(
                list(iv_to_ddiv3(mp.iv.mpf(0))) + list(iv_to_ddiv3(mp.iv.mpf("0.02"))), dtype=np.float64
            )
            out25_a1 = np.zeros(25, dtype=np.float64)
            curv_a1 = np.zeros(4 * st1, dtype=np.float64)
            assert lib.g20a2a_certify_edges_ddiv_batch(
                ctx, 0, P_FEM, 1, seg_a1.ctypes.data_as(dp), 1,
                out25_a1.ctypes.data_as(dp), curv_a1.ctypes.data_as(dp),
            ) == 0
            A1_uv = (G20A.eval_tm1d_packed_at(curv_a1[0:st1], P_FEM, -1.0), (0.0, 0.0, 0.0))
            B0_uv = ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0))
            V10, V11, V12 = c_uv[0][0], c_uv[0][1], c_uv[0][2]
            V20, V21, V22 = c_uv[1][0], c_uv[1][1], c_uv[1][2]
            to_iv2 = lambda p: (ddiv3_to_iv(*p[0]), ddiv3_to_iv(*p[1]))

            M1_f = float(c2a["geometry_bounds"]["F1"]["max_r_pow_0p36_D2_all_ub"])
            M2_f = float(c2a["geometry_bounds"]["F2"]["max_r_pow_0p36_D2_all_ub"])
            f1_bot = G2B.build_line_side_for_fem(lib, P_FEM, tau_knots, V10, A1_uv)
            f2_bot = G2B.build_line_side_for_fem(lib, P_FEM, tau_knots, B0_uv, V20)
            f2_lft = G2B.build_line_side_for_fem(lib, P_FEM, tau_knots, B0_uv, V22)
            f1_rgt = build_curved_sides_multi_offset(
                lib, ctx, 0, P_FEM, tau_knots, False, True,
                [(0, to_iv2(A1_uv), to_iv2(V12), M1_f, False)],
            )[0]
            f2_rgt = build_curved_sides_multi_offset(
                lib, ctx, 1, P_FEM, tau_knots, True, True,
                [(0, to_iv2(V20), to_iv2(V21), M2_f, False)],
            )[0]
            f1_lft, f1_top, f2_top = build_curved_sides_multi_offset(
                lib, ctx, 3, P_FEM, tau_knots, True, True,
                [
                    (4, to_iv2(V10), to_iv2(V11), M1_f, False),
                    (0, to_iv2(V12), to_iv2(V11), M1_f, True),
                    (8, to_iv2(V21), to_iv2(V22), M2_f, True),
                ],
            )
            print(f"  [EDGES] Certified all curved Coons boundary sides ({time.time() - t0:.2f}s).", flush=True)

            # -----------------------------------------------------------------
            # Check G1: 169-Bit Chamber Star-Shapedness & Radius Bounds
            # -----------------------------------------------------------------
            corner_blocks = [
                (0, 0, range(0, 2), range(0, 2)),
                (0, 1, range(0, 2), range(N - 2, N)),
                (0, 2, range(N - 2, N), range(N - 2, N)),
                (1, 0, range(N - 2, N), range(0, 2)),
                (1, 1, range(N - 2, N), range(N - 2, N)),
                (1, 2, range(0, 2), range(N - 2, N)),
            ]
            ftc_map = {
                (fid, ii, jj): cidx
                for fid, cidx, ir, jr in corner_blocks
                for ii in ir for jj in jr
            }
            sides_12 = [
                (f1_bot, f1_top, f1_lft, f1_rgt, (V10, A1_uv, V11, V12)),
                (f2_bot, f2_top, f2_lft, f2_rgt, (B0_uv, V20, V22, V21)),
            ]
            M036_corner_surr = [
                [mp.iv.mpf(x) for x in c2a["geometry_bounds"]["F1"]["per_corner_max_r_pow_0p36_D2_r_le_0p065_ub"]],
                [mp.iv.mpf(x) for x in c2a["geometry_bounds"]["F2"]["per_corner_max_r_pow_0p36_D2_r_le_0p065_ub"]],
            ]
            mg_surr_list = [M_grad_f1_surr, M_grad_f2_surr]

            # Surrogate accumulators per (chamber_orbit, face_orbit_branch):
            #   F1 -> b1 = Z12, b2 = Z14
            #   F2 -> b1 = Z14 on F2+ (v >= 0), b2 = Z14 on F2- (v <= 0, C_2'-antisymmetric!)
            face_surr_stats = {}
            patch_uvh_boxes = [[], []]  # 256 (u_iv, v_iv, h_iv) boxes for F1+ and F2+

            for fid, fname in ((0, "F1"), (1, "F2")):
                bot_s, top_s, lft_s, rgt_s, (P00, P10, P01, P11) = sides_12[fid]
                mask = np.ones(N * N, dtype=np.int32)
                for ii in range(N):
                    for jj in range(N):
                        if (fid, ii, jj) in ftc_map:
                            mask[jj * N + ii] = 0
                c24 = np.ascontiguousarray(
                    list(P00[0]) + list(P00[1]) + list(P10[0]) + list(P10[1])
                    + list(P01[0]) + list(P01[1]) + list(P11[0]) + list(P11[1]),
                    dtype=np.float64,
                )
                out18 = np.zeros(N * N * 18, dtype=np.float64)
                nf = lib.s23_eval_coons_star_and_boxes(
                    ctx, fid, P_FEM, N, N,
                    tau_knots.ctypes.data_as(dp), tau_knots.ctypes.data_as(dp),
                    bot_s.ctypes.data_as(dp), top_s.ctypes.data_as(dp),
                    lft_s.ctypes.data_as(dp), rgt_s.ctypes.data_as(dp),
                    c24.ctypes.data_as(dp), mask.ctypes.data_as(ip),
                    3, 16, out18.ctypes.data_as(dp),
                )
                assert nf == 0, f"C99 Coons star/box certifier failed on {fname} ({nf} cells)!"
                arr18 = out18.reshape(N, N, 18)  # indexed [jj, ii, 18]

                P00_i, P10_i, P01_i, P11_i = to_iv2(P00), to_iv2(P10), to_iv2(P01), to_iv2(P11)
                sp_f = face_specs[fid]

                st1_min = mp.iv.mpf("1e9")
                st2_min = mp.iv.mpf("1e9")
                r1_min = mp.iv.mpf("1e9")
                r1_max = mp.iv.mpf(0)
                r2_min = mp.iv.mpf("1e9")
                r2_max = mp.iv.mpf(0)
                det_min = mp.iv.mpf("1e9")

                for jj in range(N):
                    for ii in range(N):
                        if (fid, ii, jj) in ftc_map:
                            cidx = ftc_map[(fid, ii, jj)]
                            uc_iv, vc_iv = to_iv2(c_uv[fid][cidx])
                            so3 = corners_so3[fid][cidx]
                            assert iv_abs_ub(uc_iv - so3["u0"]) < 1e-30 and iv_abs_ub(vc_iv - so3["v0"]) < 1e-30
                            ftc_res = certify_near_corner_cell_star_ftc_mpiv(
                                fid, bot_s, top_s, lft_s, rgt_s, P00_i, P10_i, P01_i, P11_i,
                                tau_knots, ii, jj, P_FEM,
                                so3["u0"], so3["v0"], so3["h0"], so3["gu"], so3["gv"],
                                M036_corner_surr[fid][cidx], mg_surr_list[fid],
                            )
                            u_b, v_b, h_b = ftc_res["u_b"], ftc_res["v_b"], ftc_res["h_b"]
                            st1_min = iv_min_lo(st1_min, ftc_res["st1_lo"])
                            st2_min = iv_min_lo(st2_min, ftc_res["st2_lo"])
                            r1_min = iv_min_lo(r1_min, ftc_res["r1_lo"])
                            r1_max = iv_max_hi(r1_max, ftc_res["r1_hi"])
                            r2_min = iv_min_lo(r2_min, ftc_res["r2_lo"])
                            r2_max = iv_max_hi(r2_max, ftc_res["r2_hi"])
                            det_min = iv_min_lo(det_min, ftc_res["det_lo"])
                        else:
                            row = arr18[jj, ii]
                            assert row[16] > 0.0, f"det(DPhi) <= 0 on {fname} cell ({ii},{jj})"
                            u_b = mp.iv.mpf([row[0], row[1]])
                            v_b = mp.iv.mpf([row[2], row[3]])
                            h_b = mp.iv.mpf([row[4], row[5]])
                            st1_min = iv_min_lo(st1_min, mp.iv.mpf(row[10]))
                            st2_min = iv_min_lo(st2_min, mp.iv.mpf(row[11]))
                            r1_min = iv_min_lo(r1_min, mp.iv.mpf(row[12]))
                            r1_max = iv_max_hi(r1_max, mp.iv.mpf(row[13]))
                            r2_min = iv_min_lo(r2_min, mp.iv.mpf(row[14]))
                            r2_max = iv_max_hi(r2_max, mp.iv.mpf(row[15]))
                            det_min = iv_min_lo(det_min, mp.iv.mpf(row[16]))
                        patch_uvh_boxes[fid].append((u_b, v_b, h_b))

                assert len(patch_uvh_boxes[fid]) == N * N
                face_surr_stats[fname] = {
                    "st1_lo": st1_min, "st2_lo": st2_min,
                    "r1_lo": r1_min, "r1_hi": r1_max,
                    "r2_lo": r2_min, "r2_hi": r2_max,
                    "det_lo": det_min,
                }
                print(
                    f"  [G1 {fname}] 256/256 cells certified ({time.time() - t0:.2f}s): "
                    f"star1>={fmt_dn(st1_min, 6)}, star2>={fmt_dn(st2_min, 6)}, "
                    f"r1 in [{fmt_dn(r1_min, 6)}, {fmt_up(r1_max, 6)}], "
                    f"r2 in [{fmt_dn(r2_min, 6)}, {fmt_up(r2_max, 6)}]",
                    flush=True,
                )

            # Enclose planar quarter-hexagon F3_q (x = 0, y >= 0, w = 1 - z >= 0) across all 16x16x16 sub-boxes in 169-bit mp.iv:
            uA1_iv = to_iv2(A1_uv)[0]
            F3_P00 = (mp.iv.mpf(0), mp.iv.mpf(0))
            F3_P10 = (mp.iv.mpf("0.5"), mp.iv.mpf(0))
            F3_P11 = (bk_iv, mp.iv.mpf(1) - ak_iv)
            F3_P01 = (mp.iv.mpf(0), mp.iv.mpf(1) - s5_iv * uA1_iv)

            n_sub_f3 = 4
            f3_top_sub = []
            f3_rgt_sub = []
            for k in range(N):
                dt_k = mp.iv.mpf(tau_knots[k + 1]) - mp.iv.mpf(tau_knots[k])
                inv_hk = mp.iv.mpf(2) / dt_k
                base_k = k * 4 * st1
                sub_t, sub_r = [], []
                for sb in range(n_sub_f3):
                    xa = mp.iv.mpf(-1) + mp.iv.mpf(2 * sb) / mp.iv.mpf(n_sub_f3)
                    xb = mp.iv.mpf(-1) + mp.iv.mpf(2 * (sb + 1)) / mp.iv.mpf(n_sub_f3)
                    xi_b = mp.iv.mpf([xa.a, xb.b])
                    u1_s = G2B.tm1d_packed_subrange_iv(f1_rgt[base_k:base_k + st1], P_FEM, xi_b)
                    v1_s = G2B.tm1d_packed_subrange_iv(f1_rgt[base_k + st1:base_k + 2 * st1], P_FEM, xi_b)
                    du1_s = G2B.tm1d_packed_subrange_iv(f1_rgt[base_k + 2 * st1:base_k + 3 * st1], P_FEM, xi_b)
                    dv1_s = G2B.tm1d_packed_subrange_iv(f1_rgt[base_k + 3 * st1:base_k + 4 * st1], P_FEM, xi_b)
                    sub_t.append(((v1_s, mp.iv.mpf(1) - s5_iv * u1_s), (dv1_s * inv_hk, -s5_iv * du1_s * inv_hk)))

                    u2_s = G2B.tm1d_packed_subrange_iv(f2_rgt[base_k:base_k + st1], P_FEM, xi_b)
                    v2_s = G2B.tm1d_packed_subrange_iv(f2_rgt[base_k + st1:base_k + 2 * st1], P_FEM, xi_b)
                    du2_s = G2B.tm1d_packed_subrange_iv(f2_rgt[base_k + 2 * st1:base_k + 3 * st1], P_FEM, xi_b)
                    dv2_s = G2B.tm1d_packed_subrange_iv(f2_rgt[base_k + 3 * st1:base_k + 4 * st1], P_FEM, xi_b)
                    sub_r.append((
                        (mp.iv.mpf("1.5") - s2_iv * u2_s - s3_iv * v2_s, mp.iv.mpf(1) - s2_iv * u2_s),
                        ((-s2_iv * du2_s - s3_iv * dv2_s) * inv_hk, (-s2_iv * du2_s) * inv_hk),
                    ))
                f3_top_sub.append(sub_t)
                f3_rgt_sub.append(sub_r)

            f3_yw_boxes = []
            r_f3_surr_min = mp.iv.mpf("1e9")
            r_f3_surr_max = mp.iv.mpf(0)
            det_f3_min = mp.iv.mpf("1e9")
            for jj in range(N):
                ta_i, tb_i = mp.iv.mpf(tau_knots[jj]), mp.iv.mpf(tau_knots[jj + 1])
                for ii in range(N):
                    sa_i, sb_i = mp.iv.mpf(tau_knots[ii]), mp.iv.mpf(tau_knots[ii + 1])
                    y_cell = w_cell = None
                    for a_s in range(n_sub_f3):
                        s0_s = sa_i + (sb_i - sa_i) * mp.iv.mpf(a_s) / mp.iv.mpf(n_sub_f3)
                        s1_s = sa_i + (sb_i - sa_i) * mp.iv.mpf(a_s + 1) / mp.iv.mpf(n_sub_f3)
                        sb_sub = mp.iv.mpf([s0_s.a, s1_s.b])
                        om_s = mp.iv.mpf(1) - sb_sub
                        bp_s = (F3_P10[0] * sb_sub, mp.iv.mpf(0))
                        bd_s = (F3_P10[0], mp.iv.mpf(0))
                        tp_s, td_s = f3_top_sub[ii][a_s]
                        for b_t in range(n_sub_f3):
                            t0_s = ta_i + (tb_i - ta_i) * mp.iv.mpf(b_t) / mp.iv.mpf(n_sub_f3)
                            t1_s = ta_i + (tb_i - ta_i) * mp.iv.mpf(b_t + 1) / mp.iv.mpf(n_sub_f3)
                            tb_sub = mp.iv.mpf([t0_s.a, t1_s.b])
                            om_t = mp.iv.mpf(1) - tb_sub
                            lp_s = (mp.iv.mpf(0), F3_P01[1] * tb_sub)
                            ld_s = (mp.iv.mpf(0), F3_P01[1])
                            rp_s, rd_s = f3_rgt_sub[jj][b_t]

                            yw_s, ps_s, pt_s = [], [], []
                            for m in range(2):
                                c_s0 = F3_P10[m] - F3_P00[m]
                                c_s1 = F3_P11[m] - F3_P01[m]
                                c_t0 = F3_P01[m] - F3_P00[m]
                                c_t1 = F3_P11[m] - F3_P10[m]
                                ps_v = bd_s[m] - c_s0 + tb_sub * (td_s[m] - bd_s[m] - (c_s1 - c_s0)) + (rp_s[m] - lp_s[m])
                                pt_v = ld_s[m] - c_t0 + sb_sub * (rd_s[m] - ld_s[m] - (c_t1 - c_t0)) + (tp_s[m] - bp_s[m])
                                yw_v = (
                                    om_t * bp_s[m] + tb_sub * tp_s[m] + om_s * lp_s[m] + sb_sub * rp_s[m]
                                    - (om_s * om_t * F3_P00[m] + sb_sub * om_t * F3_P10[m]
                                       + om_s * tb_sub * F3_P01[m] + sb_sub * tb_sub * F3_P11[m])
                                )
                                ps_s.append(ps_v)
                                pt_s.append(pt_v)
                                yw_s.append(yw_v)

                            det_3 = ps_s[0] * pt_s[1] - ps_s[1] * pt_s[0]
                            assert det_3.a > 0, f"F3_q det <= 0 at ({ii},{jj})"
                            det_f3_min = iv_min_lo(det_f3_min, det_3)
                            y_s, w_s = yw_s
                            y_cell = y_s if y_cell is None else iv_hull(y_cell, y_s)
                            w_cell = w_s if w_cell is None else iv_hull(w_cell, w_s)
                            # Distance from z_14* = (0.5, 0, 1) to (0, y, 1 - w) is sqrt(0.25 + y^2 + w^2):
                            r_lo_3 = mp.iv.sqrt(
                                mp.iv.mpf("0.25") + mp.iv.mpf(iv_abs_lb(y_s)) ** 2 + mp.iv.mpf(iv_abs_lb(w_s)) ** 2
                            )
                            r_hi_3 = mp.iv.sqrt(
                                mp.iv.mpf("0.25") + mp.iv.mpf(iv_abs_ub(y_s)) ** 2 + mp.iv.mpf(iv_abs_ub(w_s)) ** 2
                            )
                            r_f3_surr_min = iv_min_lo(r_f3_surr_min, r_lo_3)
                            r_f3_surr_max = iv_max_hi(r_f3_surr_max, r_hi_3)
                    f3_yw_boxes.append((y_cell, w_cell))

            # Evaluate canonical interior ball centers on F1 ((0,0)), F2 ((sqrt(2)/4, 0)), F3 ((0,0,1)) in 106/169-bit intervals:
            u0_d = np.ascontiguousarray(iv_to_ddiv3(mp.iv.mpf(0)), dtype=np.float64)
            v0_d = np.ascontiguousarray(iv_to_ddiv3(mp.iv.mpf(0)), dtype=np.float64)
            h1_c_buf = np.zeros(3, dtype=np.float64)
            assert lib.s23_eval_single_point_ddiv(ctx, 0, u0_d.ctypes.data_as(dp), v0_d.ctypes.data_as(dp), h1_c_buf.ctypes.data_as(dp)) == 1
            h1_ctr_iv = ddiv3_to_iv(*h1_c_buf)

            u2_ctr_iv = s2_iv / mp.iv.mpf(4)
            u2_d = np.ascontiguousarray(iv_to_ddiv3(u2_ctr_iv), dtype=np.float64)
            h2_c_buf = np.zeros(3, dtype=np.float64)
            assert lib.s23_eval_single_point_ddiv(ctx, 1, u2_d.ctypes.data_as(dp), v0_d.ctypes.data_as(dp), h2_c_buf.ctypes.data_as(dp)) == 1
            h2_ctr_iv = ddiv3_to_iv(*h2_c_buf)
            assert iv_abs_ub(h2_ctr_iv) < 1e-29, f"Expected h2(sqrt(2)/4, 0) == 0 on C_2' axis, got {h2_ctr_iv}"

        finally:
            lib.g20a2a_ctx_destroy(ctx)

        # Transfer surrogate star-shapedness and radius bounds to TRUE Sigma*:
        f1s = face_surr_stats["F1"]
        f2s = face_surr_stats["F2"]

        star_z12_f1_true = f1s["st1_lo"] - dX_true_ub - f1s["r1_hi"] * dnu_true_ub
        r_z12_f1_min_true = f1s["r1_lo"] - dX_true_ub
        r_z12_f1_max_true = f1s["r1_hi"] + dX_true_ub

        star_z14_f1_true = f1s["st2_lo"] - dX_true_ub - f1s["r2_hi"] * dnu_true_ub
        r_z14_f1_min_true = f1s["r2_lo"] - dX_true_ub
        r_z14_f1_max_true = f1s["r2_hi"] + dX_true_ub

        star_z14_f2p_true = f2s["st1_lo"] - dX_true_ub - f2s["r1_hi"] * dnu_true_ub
        r_z14_f2p_min_true = f2s["r1_lo"] - dX_true_ub
        r_z14_f2p_max_true = f2s["r1_hi"] + dX_true_ub

        star_z14_f2m_true = f2s["st2_lo"] - dX_true_ub - f2s["r2_hi"] * dnu_true_ub
        r_z14_f2m_min_true = f2s["r2_lo"] - dX_true_ub
        r_z14_f2m_max_true = f2s["r2_hi"] + dX_true_ub

        # On true Pm-3n-equivariant Sigma*, F3* lies identically in the mirror planes x = 0 and x = 1,
        # so (y - z_14*) . nu_out*(y) === 0.5 identically; we also record the generic non-symmetric lower bound!
        star_z14_f3_exact_mirror = mp.iv.mpf("0.5")
        star_z14_f3_generic_pert = mp.iv.mpf("0.5") - dX_true_ub - r_f3_surr_max * dnu_true_ub
        r_z14_f3_min_true = r_f3_surr_min - dX_true_ub
        r_z14_f3_max_true = r_f3_surr_max + dX_true_ub

        sigma_star_z12_iv = star_z12_f1_true
        sigma_star_z14_exact_mirror_iv = iv_min_lo(
            iv_min_lo(star_z14_f1_true, star_z14_f3_exact_mirror),
            iv_min_lo(star_z14_f2p_true, star_z14_f2m_true),
        )
        sigma_star_z14_conservative_iv = iv_min_lo(
            iv_min_lo(star_z14_f1_true, star_z14_f3_generic_pert),
            iv_min_lo(star_z14_f2p_true, star_z14_f2m_true),
        )
        # Use the most conservative lower bound as sigma_star_cert so it holds even without invoking F3 mirror flatness:
        sigma_star_cert_iv = iv_min_lo(sigma_star_z12_iv, sigma_star_z14_conservative_iv)
        sigma_star_exact_mirror_iv = iv_min_lo(sigma_star_z12_iv, sigma_star_z14_exact_mirror_iv)

        R_min_z12_iv = r_z12_f1_min_true
        R_max_z12_iv = r_z12_f1_max_true
        R_min_z14_iv = iv_min_lo(
            iv_min_lo(r_z14_f1_min_true, r_z14_f3_min_true),
            iv_min_lo(r_z14_f2p_min_true, r_z14_f2m_min_true),
        )
        R_max_z14_iv = iv_max_hi(
            iv_max_hi(r_z14_f1_max_true, r_z14_f3_max_true),
            iv_max_hi(r_z14_f2p_max_true, r_z14_f2m_max_true),
        )
        R_min_cert_iv = iv_min_lo(R_min_z12_iv, R_min_z14_iv)
        R_max_cert_iv = iv_max_hi(R_max_z12_iv, R_max_z14_iv)

        sigma_star_cert_lb = f64_dn(sigma_star_cert_iv)
        R_min_cert_lb = f64_dn(R_min_cert_iv)
        R_max_cert_ub = f64_up(R_max_cert_iv)

        # KILL RULE ENFORCEMENT:
        if not (sigma_star_cert_lb > 0.0 and R_min_cert_lb > 0.0 and R_max_cert_ub < 1.0):
            print(
                f"FATAL KILL RULE TRIGGERED IN GATE S23-G: sigma_star_cert={sigma_star_cert_lb}, "
                f"R_min_cert={R_min_cert_lb}, R_max_cert={R_max_cert_ub}"
            )
            sys.exit(1)

        # ---------------------------------------------------------------------
        # Build full 3D 169-bit mp.iv box covers of reference F1, F2, F3 and
        # stamp ALL 54 faces across the 48-element Pm-3n group on T^3!
        # ---------------------------------------------------------------------
        ref_full_face_boxes = [[], [], []]
        # Full F1_0 = F1+ (v >= 0) U mirror_y(F1+) (v <= 0): 512 boxes
        for u_b, v_b, h_b in patch_uvh_boxes[0]:
            for v_use in (v_b, -v_b):
                xb = [O1[m] + u_b * E1_U[m] + v_use * E1_V[m] + h_b * N1_0[m] + dX_pad for m in range(3)]
                ref_full_face_boxes[0].append(tuple(xb))
        # Full F2_0 = F2+ (v >= 0) U R_{C_2'}(F2+) (v <= 0, h -> -h): 512 boxes
        for u_b, v_b, h_b in patch_uvh_boxes[1]:
            for sgn_c2 in (mp.iv.mpf(1), mp.iv.mpf(-1)):
                v_use = sgn_c2 * v_b
                h_use = sgn_c2 * h_b
                xb = [O2[m] + u_b * E2_U[m] + v_use * E2_V[m] + h_use * N2_0[m] + dX_pad for m in range(3)]
                ref_full_face_boxes[1].append(tuple(xb))
        # Full F3_0 = 4 quadrants (0, +-y, 1 +- w): 1024 boxes
        for y_b, w_b in f3_yw_boxes:
            for sy in (mp.iv.mpf(1), mp.iv.mpf(-1)):
                for sw in (mp.iv.mpf(1), mp.iv.mpf(-1)):
                    xb = [
                        mp.iv.mpf(0) + dX_pad,
                        sy * y_b + dX_pad,
                        mp.iv.mpf(1) - sw * w_b + dX_pad,
                    ]
                    ref_full_face_boxes[2].append(tuple(xb))

        # Reference canonical ball centers on TRUE Sigma* (enclosed in 169-bit mp.iv with +-dX_true_ub):
        ref_ball_centers_iv = [
            tuple(O1[m] + h1_ctr_iv * N1_0[m] + dX_pad for m in range(3)),
            tuple(O2[m] + u2_ctr_iv * E2_U[m] + h2_ctr_iv * N2_0[m] + dX_pad for m in range(3)),
            (mp.iv.mpf(0) + dX_pad, mp.iv.mpf(0) + dX_pad, mp.iv.mpf(1) + dX_pad),
        ]

        oh48, _ = G20B.build_group_oh_48()
        patch_refs = [
            (0, np.array([0.25, 0.0, 0.50]), (0, 2), np.array([1.0, 0.0, 2.0]) / np.sqrt(5.0)),
            (1, np.array([0.25, 0.50, 0.75]), (2, 6), np.array([-1.0, 2.0, -1.0]) / np.sqrt(6.0)),
            (2, np.array([0.0, 0.0, 1.0]), (3, 2), np.array([1.0, 0.0, 0.0])),
        ]
        face_adj_map = {}
        for fid_orb, fctr_ref, (c0_r, c1_r), n_ref in patch_refs:
            for R_op, t_op in oh48:
                fctr_img = (R_op @ fctr_ref + t_op) % 2.0
                fk = (fid_orb, G20B.mod2_key(fctr_img, 1e4))
                if fk not in face_adj_map:
                    c_out = G20B.CELL_KEY_MAP[G20B.mod2_key(R_op @ G20B.CELL_CENTERS[c0_r] + t_op, 1e4)]
                    c_in = G20B.CELL_KEY_MAP[G20B.mod2_key(R_op @ G20B.CELL_CENTERS[c1_r] + t_op, 1e4)]
                    c_lo, c_hi = min(c_out, c_in), max(c_out, c_in)
                    sgn = 1.0 if c_out == c_lo else -1.0
                    face_adj_map[fk] = {
                        "fid": len(face_adj_map),
                        "orb": fid_orb,
                        "c_out": c_lo,
                        "c_in": c_hi,
                        "fctr_approx": fctr_img,
                        "n_plane": sgn * (R_op @ n_ref),
                        "R_int": np.rint(R_op).astype(int),
                        "t_half_int": np.rint(2.0 * t_op).astype(int),
                    }
        faces = sorted(face_adj_map.values(), key=lambda d: d["fid"])
        assert len(faces) == 54

        def apply_rt_box_iv(R_int: np.ndarray, t_half_int: np.ndarray, shift_2int: tuple[int, int, int], box3):
            out = []
            for m in range(3):
                acc = mp.iv.mpf(int(t_half_int[m]) + 4 * int(shift_2int[m])) / mp.iv.mpf(2)
                for n_ax in range(3):
                    r_mn = int(R_int[m, n_ax])
                    if r_mn == 1:
                        acc = acc + box3[n_ax]
                    elif r_mn == -1:
                        acc = acc - box3[n_ax]
                out.append(acc)
            return tuple(out)

        # Stamp all 54 faces in canonical fundamental-representative coordinates + outer hull per face:
        all_face_subboxes_iv = []  # list of 54 lists of 3D mp.iv boxes
        all_face_outer_iv = []     # list of 54 outer 3D mp.iv boxes
        all_face_ball_ctr_iv = []  # list of 54 canonical ball center boxes on true Sigma*
        flat_face_boxes_f64 = []
        flat_face_owners_i32 = []

        for f in faces:
            orb = f["orb"]
            R_int, t_hi = f["R_int"], f["t_half_int"]
            # Pick integer lattice shift in 2*Z^3 placing the canonical center inside [0, 2)^3:
            ctr_raw = apply_rt_box_iv(R_int, t_hi, (0, 0, 0), ref_ball_centers_iv[orb])
            sh_c = tuple(-int(math.floor(float(ctr_raw[m].mid) / 2.0)) for m in range(3))
            ctr_box = apply_rt_box_iv(R_int, t_hi, sh_c, ref_ball_centers_iv[orb])
            all_face_ball_ctr_iv.append(ctr_box)

            f_boxes = []
            hx = hy = hz = None
            for r_bx in ref_full_face_boxes[orb]:
                bx = apply_rt_box_iv(R_int, t_hi, sh_c, r_bx)
                f_boxes.append(bx)
                hx = bx[0] if hx is None else iv_hull(hx, bx[0])
                hy = bx[1] if hy is None else iv_hull(hy, bx[1])
                hz = bx[2] if hz is None else iv_hull(hz, bx[2])
                flat_face_boxes_f64.extend([
                    f64_dn(bx[0]), f64_up(bx[0]),
                    f64_dn(bx[1]), f64_up(bx[1]),
                    f64_dn(bx[2]), f64_up(bx[2]),
                ])
                flat_face_owners_i32.append(f["fid"])
            all_face_subboxes_iv.append(f_boxes)
            all_face_outer_iv.append((hx, hy, hz))

        assert len(flat_face_owners_i32) == 30720

        # Direct 8-chamber incidence & lifted-box radius verification across ALL 8 chambers b in {0..7}:
        chamber_audit = {}
        for b_id in range(8):
            zb_np = G20B.CELL_CENTERS[b_id]
            zb_iv = tuple(mp.iv.mpf(int(round(2.0 * zb_np[m]))) / mp.iv.mpf(2) for m in range(3))
            inc_faces = [f for f in faces if b_id in (f["c_out"], f["c_in"])]
            cnt_by_orb = {
                "F1": sum(1 for f in inc_faces if f["orb"] == 0),
                "F2": sum(1 for f in inc_faces if f["orb"] == 1),
                "F3": sum(1 for f in inc_faces if f["orb"] == 2),
            }
            if b_id in (0, 1):
                assert len(inc_faces) == 12 and cnt_by_orb == {"F1": 12, "F2": 0, "F3": 0}, (
                    f"Z12 chamber {b_id} bad face counts: {cnt_by_orb}"
                )
            else:
                assert len(inc_faces) == 14 and cnt_by_orb == {"F1": 4, "F2": 8, "F3": 2}, (
                    f"Z14 chamber {b_id} bad face counts: {cnt_by_orb}"
                )

            r_box_lo = mp.iv.mpf("1e9")
            r_box_hi = mp.iv.mpf(0)
            for f in inc_faces:
                fid_i = f["fid"]
                ctr_f = all_face_ball_ctr_iv[fid_i]
                # Unique periodic lift of face f adjacent to chamber center zb_iv (within distance < 0.85 < 1.0):
                best_sh = min(
                    SHIFTS_27_INT,
                    key=lambda s: sum((float(ctr_f[m].mid) + 2.0 * s[m] - float(zb_iv[m].mid)) ** 2 for m in range(3)),
                )
                sh_iv = (mp.iv.mpf(2 * best_sh[0]), mp.iv.mpf(2 * best_sh[1]), mp.iv.mpf(2 * best_sh[2]))
                for bx in all_face_subboxes_iv[fid_i]:
                    d0 = bx[0] + sh_iv[0] - zb_iv[0]
                    d1 = bx[1] + sh_iv[1] - zb_iv[1]
                    d2 = bx[2] + sh_iv[2] - zb_iv[2]
                    rl = mp.iv.sqrt(
                        mp.iv.mpf(iv_abs_lb(d0)) ** 2 + mp.iv.mpf(iv_abs_lb(d1)) ** 2 + mp.iv.mpf(iv_abs_lb(d2)) ** 2
                    )
                    rh = mp.iv.sqrt(
                        mp.iv.mpf(iv_abs_ub(d0)) ** 2 + mp.iv.mpf(iv_abs_ub(d1)) ** 2 + mp.iv.mpf(iv_abs_ub(d2)) ** 2
                    )
                    r_box_lo = iv_min_lo(r_box_lo, rl)
                    r_box_hi = iv_max_hi(r_box_hi, rh)
            assert r_box_lo.a > 0.0 and r_box_hi.b < 1.0, f"Chamber {b_id} lifted radius escaped (0, 1): [{r_box_lo}, {r_box_hi}]"
            chamber_audit[str(b_id)] = {
                "orbit": "Z12" if b_id in (0, 1) else "Z14",
                "center": [float(x) for x in zb_np],
                "total_faces": len(inc_faces),
                "face_counts_by_orbit": cnt_by_orb,
                "lifted_box_radius_lo": f64_dn(r_box_lo),
                "lifted_box_radius_hi": f64_up(r_box_hi),
            }

        print(
            f"  [G1 PASS] All 8 lifted chambers stamped & verified ({time.time() - t0:.2f}s): "
            f"sigma_star_cert >= {fmt_dn(sigma_star_cert_iv, 8)} (exact-mirror F3: >= {fmt_dn(sigma_star_exact_mirror_iv, 8)}), "
            f"R in [{fmt_dn(R_min_cert_iv, 8)}, {fmt_up(R_max_cert_iv, 8)}] subset (0, 1).",
            flush=True,
        )

        # ---------------------------------------------------------------------
        # Check G2: Dual Disjoint 7-Edge Spanning-Tree Almgren Volume-Fixing
        #           Families B^(1), B^(2) on True Sigma* (All 27 Shifts!)
        # ---------------------------------------------------------------------
        # Build 169-bit mp.iv 3D sub-boxes covering ALL 92 edges of Sigma_Y* U Sigma_T*:
        #   - e12 (12 edges): from f1_rgt (full segment mirrored in v -> +-v => 2 * 64 = 128 sub-boxes)
        #   - e24 (24 edges): from f2_rgt (16 * 8 = 128 sub-boxes)
        #   - e48 (48 edges): from f1_lft & unreversed f1_top exact algebraic 3D recovery (16 * 8 = 128 sub-boxes)
        #   - e8  ( 8 edges): exact C_3 line segment (si, si, si) -> (1 - si, 1 - si, 1 - si) (128 sub-boxes)
        f1_top_unrev = build_curved_sides_multi_offset(
            lib, ctx if False else None, 0, 0, np.zeros(2), False, False, []
        ) if False else None  # unreverse f1_top algebraically from f1_top!
        # Bit-exact un-reversal of f1_top (which was reversed with segment order + xi -> -xi):
        f1_top_3d = f1_top.reshape(N, 4, st1)[::-1].copy()
        for m_deg in range(P_FEM + 1):
            if m_deg % 2 == 1:
                f1_top_3d[:, 0:2, 3 * m_deg:3 * m_deg + 2] *= -1.0
            else:
                f1_top_3d[:, 2:4, 3 * m_deg:3 * m_deg + 2] *= -1.0
        f1_top_nr = f1_top_3d.reshape(-1)

        def sub_uv_edge(arr, k_seg, xi_box):
            b = k_seg * 4 * st1
            u_s = G2B.tm1d_packed_subrange_iv(arr[b:b + st1], P_FEM, xi_box)
            v_s = G2B.tm1d_packed_subrange_iv(arr[b + st1:b + 2 * st1], P_FEM, xi_box)
            return u_s, v_s

        ref_edge_subboxes = {"e12": [], "e24": [], "e48": [], "e8": []}
        for k_seg in range(N):
            for sb in range(4):
                xa = mp.iv.mpf(-1) + mp.iv.mpf(2 * sb) / mp.iv.mpf(4)
                xb = mp.iv.mpf(-1) + mp.iv.mpf(2 * (sb + 1)) / mp.iv.mpf(4)
                xib = mp.iv.mpf([xa.a, xb.b])
                u1, v1 = sub_uv_edge(f1_rgt, k_seg, xib)
                for sgn_v in (mp.iv.mpf(1), mp.iv.mpf(-1)):
                    ref_edge_subboxes["e12"].append((mp.iv.mpf(0) + dX_pad, sgn_v * v1 + dX_pad, s5_iv * u1 + dX_pad))
            for sb in range(8):
                xa = mp.iv.mpf(-1) + mp.iv.mpf(2 * sb) / mp.iv.mpf(8)
                xb = mp.iv.mpf(-1) + mp.iv.mpf(2 * (sb + 1)) / mp.iv.mpf(8)
                xib = mp.iv.mpf([xa.a, xb.b])
                u2, v2 = sub_uv_edge(f2_rgt, k_seg, xib)
                ref_edge_subboxes["e24"].append((
                    mp.iv.mpf(0) + dX_pad,
                    mp.iv.mpf("1.5") - s2_iv * u2 - s3_iv * v2 + dX_pad,
                    s2_iv * u2 + dX_pad,
                ))
                # Closed-form 3D recovery of reference e48 edge X = (x, y, z) from edge_id=3 slices:
                # Reference e48 lies on F1 (O1 = (0,0,0), E1_U = (-2,0,1)/sqrt(5), E1_V = (0,1,0)) and its
                # cyclic C_3 partner (X_c3 = (z, x, y)). Slice f1_top_nr (offset 0) stores
                # (u1b, v1b) = (X . E1_U, X . E1_V) = ((-2x + z)/sqrt(5), y), while slice f1_lft (offset 4)
                # stores (u1a, v1a) = (X_c3 . E1_U, X_c3 . E1_V) = ((-2z + y)/sqrt(5), x).
                # Hence x = v1a, y = v1b, and z = sqrt(5)*u1b + 2*x = sqrt(5)*u1b + 2*v1a identically.
                u1a, v1a = sub_uv_edge(f1_lft, k_seg, xib)
                u1b, v1b = sub_uv_edge(f1_top_nr, k_seg, xib)
                ref_edge_subboxes["e48"].append((
                    v1a + dX_pad,
                    v1b + dX_pad,
                    s5_iv * u1b + mp.iv.mpf(2) * v1a + dX_pad,
                ))
        for sb in range(128):
            ta = mp.iv.mpf(sb) / mp.iv.mpf(128)
            tb = mp.iv.mpf(sb + 1) / mp.iv.mpf(128)
            tbx = mp.iv.mpf([ta.a, tb.b])
            coord_e8 = si_iv + tbx * (mp.iv.mpf(1) - mp.iv.mpf(2) * si_iv) + dX_pad
            ref_edge_subboxes["e8"].append((coord_e8, coord_e8, coord_e8))

        ak_f, bk_f, si_f = float(ak_iv.mid), float(bk_iv.mid), float(si_iv.mid)
        edge_orbit_refs = [
            ("e12", 12, 0.5 * (np.array([0.0, -bk_f, ak_f]) + np.array([0.0, bk_f, ak_f]))),
            ("e24", 24, 0.5 * (np.array([0.0, 0.5, 1.0]) + np.array([0.0, bk_f, ak_f]))),
            ("e48", 48, 0.5 * (np.array([0.0, bk_f, ak_f]) + np.array([si_f, si_f, si_f]))),
            ("e8",   8, 0.5 * (np.array([si_f, si_f, si_f]) + np.array([1.0 - si_f] * 3))),
        ]
        all_edge_subboxes_iv = []
        all_edge_outer_iv = []
        flat_edge_boxes_f64 = []
        for ename, expected_cnt, mid_ref in edge_orbit_refs:
            seen_e = {}
            for R_op, t_op in oh48:
                m_img = (R_op @ mid_ref + t_op) % 2.0
                ek = G20B.mod2_key(m_img, 1e4)
                if ek not in seen_e:
                    R_int = np.rint(R_op).astype(int)
                    t_hi = np.rint(2.0 * t_op).astype(int)
                    raw_mid = R_op @ mid_ref + t_op
                    sh_e = tuple(-int(math.floor(float(raw_mid[m]) / 2.0)) for m in range(3))
                    seen_e[ek] = (R_int, t_hi, sh_e)
            assert len(seen_e) == expected_cnt, f"Edge orbit {ename} count {len(seen_e)} != {expected_cnt}"
            for R_int, t_hi, sh_e in seen_e.values():
                e_boxes = []
                hx = hy = hz = None
                for r_bx in ref_edge_subboxes[ename]:
                    bx = apply_rt_box_iv(R_int, t_hi, sh_e, r_bx)
                    e_boxes.append(bx)
                    hx = bx[0] if hx is None else iv_hull(hx, bx[0])
                    hy = bx[1] if hy is None else iv_hull(hy, bx[1])
                    hz = bx[2] if hz is None else iv_hull(hz, bx[2])
                    flat_edge_boxes_f64.extend([
                        f64_dn(bx[0]), f64_up(bx[0]),
                        f64_dn(bx[1]), f64_up(bx[1]),
                        f64_dn(bx[2]), f64_up(bx[2]),
                    ])
                all_edge_subboxes_iv.append(e_boxes)
                all_edge_outer_iv.append((hx, hy, hz))

        assert len(all_edge_subboxes_iv) == 92 and len(flat_edge_boxes_f64) == 92 * 128 * 6

        # Also stamp all 46 true K_4 vertices explicitly (24k + 16i + 6d) and verify inclusion / clearance:
        vert_orbit_refs = [
            ("24k", 24, np.array([0.0, bk_f, ak_f]), (mp.iv.mpf(0), bk_iv, ak_iv)),
            ("16i", 16, np.array([si_f, si_f, si_f]), (si_iv, si_iv, si_iv)),
            ("6d",   6, np.array([0.0, 0.5, 1.0]), (mp.iv.mpf(0), mp.iv.mpf("0.5"), mp.iv.mpf(1))),
        ]
        all_vertices_iv = []
        for vname, expected_vcnt, v_ref_np, v_ref_iv in vert_orbit_refs:
            seen_v = {}
            for R_op, t_op in oh48:
                v_img = (R_op @ v_ref_np + t_op) % 2.0
                vk = G20B.mod2_key(v_img, 1e4)
                if vk not in seen_v:
                    R_int = np.rint(R_op).astype(int)
                    t_hi = np.rint(2.0 * t_op).astype(int)
                    raw_v = R_op @ v_ref_np + t_op
                    sh_v = tuple(-int(math.floor(float(raw_v[m]) / 2.0)) for m in range(3))
                    v_box = tuple(
                        c + dX_pad for c in apply_rt_box_iv(R_int, t_hi, sh_v, v_ref_iv)
                    )
                    seen_v[vk] = (v_img, v_box)
            assert len(seen_v) == expected_vcnt
            for v_np, v_bx in seen_v.values():
                all_vertices_iv.append({"orbit": vname, "pos_approx": v_np, "box_iv": v_bx})
        assert len(all_vertices_iv) == 46

        # Verify the two disjoint 7-face spanning trees T1 and T2:
        T1_FACE_IDS = [5, 10, 23, 34, 38, 45, 49]
        T2_FACE_IDS = [4, 7, 9, 13, 27, 37, 41]
        assert len(T1_FACE_IDS) == 7 and len(T2_FACE_IDS) == 7
        assert set(T1_FACE_IDS).isdisjoint(set(T2_FACE_IDS)), "T1 and T2 share a face!"

        def audit_spanning_tree(tree_fids: list[int]) -> dict:
            parent = list(range(8))
            def find(x):
                while parent[x] != x:
                    parent[x] = parent[parent[x]]
                    x = parent[x]
                return x
            B_inc = np.zeros((8, 7), dtype=np.int64)
            edges_desc = []
            for col, fid_t in enumerate(tree_fids):
                u, v = faces[fid_t]["c_out"], faces[fid_t]["c_in"]
                ru, rv = find(u), find(v)
                assert ru != rv, f"Cycle detected in spanning tree {tree_fids}"
                parent[ru] = rv
                B_inc[u, col] = -1
                B_inc[v, col] = +1
                edges_desc.append({
                    "face_id": fid_t,
                    "face_orbit": ["F1", "F2", "F3"][faces[fid_t]["orb"]],
                    "chambers": [int(u), int(v)],
                    "center_mid": [float(all_face_ball_ctr_iv[fid_t][m].mid) for m in range(3)],
                })
            roots = {find(c) for c in range(8)}
            assert len(roots) == 1, "Tree does not span all 8 chambers!"
            b_inc_list = [[int(B_inc[r, c]) for c in range(7)] for r in range(8)]
            rank_exact, det_exact, b_inv_int = exact_spanning_tree_matrix_cert(b_inc_list)
            inv_frob_sq_exact = sum(v * v for row in b_inv_int for v in row)
            sigma_min_cert_lb = f64_dn(mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(inv_frob_sq_exact)))
            B_red = B_inc[1:, :]  # 7x7 reduced incidence matrix
            svals = np.linalg.svd(B_red.astype(np.float64), compute_uv=False)
            return {
                "face_ids": tree_fids,
                "rank_exact_int": rank_exact,
                "det_reduced_7x7_exact_int": det_exact,
                "abs_det_reduced_7x7_exact_int": abs(det_exact),
                "inv_frobenius_norm_sq_exact_int": inv_frob_sq_exact,
                "sigma_min_certified_from_exact_inv_lb": sigma_min_cert_lb,
                "sigma_min_reduced_7x7_f64_diagnostic": float(np.min(svals)),
                "sigma_max_reduced_7x7_f64_diagnostic": float(np.max(svals)),
                "svd_note": "[N] rank=7, |det B_red|=1, and B_red^{-1} in Z^{7x7} are certified in exact integer Bareiss/Fraction arithmetic; float64 SVD singular values are non-certifying diagnostics.",
                "edges": edges_desc,
            }

        t1_meta = audit_spanning_tree(T1_FACE_IDS)
        t2_meta = audit_spanning_tree(T2_FACE_IDS)

        rho_vol_iv = mp.iv.mpf(1) / mp.iv.mpf(20)
        r_vf_iv = mp.iv.mpf(1) / mp.iv.mpf(10)
        all_14_fids = T1_FACE_IDS + T2_FACE_IDS

        # 1) 169-bit mp.iv exact 27-shift branch-and-bound clearances from Sigma_Y* U Sigma_T* AND all 53 non-incident faces:
        min_dist_sing_iv = mp.iv.mpf("1e9")
        min_dist_vert_iv = mp.iv.mpf("1e9")
        min_dist_noninc_iv = mp.iv.mpf("1e9")
        per_ball_clearances = []

        for idx_14, fid_b in enumerate(all_14_fids):
            fam_id = 1 if idx_14 < 7 else 2
            c_box = all_face_ball_ctr_iv[fid_b]

            # Distance to all 46 vertices (all 27 shifts):
            d_vert_b = mp.iv.mpf("1e9")
            for v_ent in all_vertices_iv:
                dv, _ = box3_dist_27_iv(c_box, v_ent["box_iv"])
                d_vert_b = iv_min_lo(d_vert_b, dv)
            min_dist_vert_iv = iv_min_lo(min_dist_vert_iv, d_vert_b)

            # Distance to all 92 curved edges (outer hull across all 27 shifts -> exact 128 sub-boxes whenever outer lb < best):
            d_sing_b = d_vert_b
            edge_candidates = []
            for e_idx, e_out in enumerate(all_edge_outer_iv):
                d_out, _ = box3_dist_27_iv(c_box, e_out)
                edge_candidates.append((float(d_out.a), e_idx, d_out))
            edge_candidates.sort(key=lambda t: t[0])
            for _, e_idx, d_out in edge_candidates:
                if d_out.a >= d_sing_b.b:
                    continue
                for sub_bx in all_edge_subboxes_iv[e_idx]:
                    ds, _ = box3_dist_27_iv(c_box, sub_bx)
                    d_sing_b = iv_min_lo(d_sing_b, ds)
            min_dist_sing_iv = iv_min_lo(min_dist_sing_iv, d_sing_b)

            # Distance to all 53 non-incident closed faces g != fid_b (outer hull across all 27 shifts -> exact sub-boxes):
            d_noninc_b = mp.iv.mpf("1e9")
            face_candidates = []
            for g_id in range(54):
                if g_id == fid_b:
                    continue
                d_out, _ = box3_dist_27_iv(c_box, all_face_outer_iv[g_id])
                face_candidates.append((float(d_out.a), g_id, d_out))
            face_candidates.sort(key=lambda t: t[0])
            for _, g_id, d_out in face_candidates:
                if d_out.a >= d_noninc_b.b:
                    continue
                for sub_bx in all_face_subboxes_iv[g_id]:
                    df_sub, _ = box3_dist_27_iv(c_box, sub_bx)
                    d_noninc_b = iv_min_lo(d_noninc_b, df_sub)
            min_dist_noninc_iv = iv_min_lo(min_dist_noninc_iv, d_noninc_b)

            # Also check all 26 non-trivial self-periodic images (sx, sy, sz) != (0, 0, 0) of fid_b across sub-boxes in pure mp.iv.mpf!
            for (sx_i, sy_i, sz_i), (sx, sy, sz) in zip(SHIFTS_27_INT, SHIFTS_27_IV):
                if (sx_i, sy_i, sz_i) == (0, 0, 0):
                    continue
                sh_vec = (sx, sy, sz)
                d2_out_iv = mp.iv.mpf(0)
                for m in range(3):
                    df_out_m = (c_box[m] - all_face_outer_iv[fid_b][m]) + sh_vec[m]
                    d2_out_iv = d2_out_iv + (mp.iv.mpf([iv_abs_lb(df_out_m), iv_abs_ub(df_out_m)]) ** 2)
                if mp.iv.sqrt(d2_out_iv).a >= d_noninc_b.b:
                    continue
                for sub_bx in all_face_subboxes_iv[fid_b]:
                    d2_s_iv = mp.iv.mpf(0)
                    for m in range(3):
                        df_m = (c_box[m] - sub_bx[m]) + sh_vec[m]
                        d2_s_iv = d2_s_iv + (mp.iv.mpf([iv_abs_lb(df_m), iv_abs_ub(df_m)]) ** 2)
                    d_self_s = mp.iv.sqrt(d2_s_iv)
                    d_noninc_b = iv_min_lo(d_noninc_b, d_self_s)
                    min_dist_noninc_iv = iv_min_lo(min_dist_noninc_iv, d_self_s)

            per_ball_clearances.append({
                "family": fam_id,
                "face_id": fid_b,
                "face_orbit": ["F1", "F2", "F3"][faces[fid_b]["orb"]],
                "chambers": [int(faces[fid_b]["c_out"]), int(faces[fid_b]["c_in"])],
                "dist_to_singular_strata_lb": f64_dn(d_sing_b),
                "ball_clearance_to_singular_strata_lb": f64_dn(d_sing_b - rho_vol_iv),
                "dist_to_nonincident_faces_lb": f64_dn(d_noninc_b),
                "ball_clearance_to_nonincident_faces_lb": f64_dn(d_noninc_b - rho_vol_iv),
            })

        # Exhaustive brute-force C99 106-bit ddiv cross-check across ALL 14 x 30,720 x 27 and 14 x 11,776 x 27 pairs:
        balls_f64 = np.ascontiguousarray([
            coord
            for fid_b in all_14_fids
            for m in range(3)
            for coord in (f64_dn(all_face_ball_ctr_iv[fid_b][m]), f64_up(all_face_ball_ctr_iv[fid_b][m]))
        ], dtype=np.float64)
        skip_a = np.ascontiguousarray(all_14_fids, dtype=np.int32)
        f_boxes_arr = np.ascontiguousarray(flat_face_boxes_f64, dtype=np.float64)
        f_own_arr = np.ascontiguousarray(flat_face_owners_i32, dtype=np.int32)
        e_boxes_arr = np.ascontiguousarray(flat_edge_boxes_f64, dtype=np.float64)
        out_noninc_c = np.zeros(14, dtype=np.float64)
        out_sing_c = np.zeros(14, dtype=np.float64)
        lib.s23_bruteforce_27shift_box_dist_lo(
            14, balls_f64.ctypes.data_as(dp), skip_a.ctypes.data_as(ip),
            len(flat_face_owners_i32), f_boxes_arr.ctypes.data_as(dp), f_own_arr.ctypes.data_as(ip),
            out_noninc_c.ctypes.data_as(dp),
        )
        lib.s23_bruteforce_27shift_box_dist_lo(
            14, balls_f64.ctypes.data_as(dp), None,
            92 * 128, e_boxes_arr.ctypes.data_as(dp), None,
            out_sing_c.ctypes.data_as(dp),
        )
        for i_chk in range(14):
            assert abs(out_noninc_c[i_chk] - per_ball_clearances[i_chk]["dist_to_nonincident_faces_lb"]) < 1e-12, (
                f"Non-incident face distance mismatch on ball {i_chk}: C={out_noninc_c[i_chk]} vs iv={per_ball_clearances[i_chk]['dist_to_nonincident_faces_lb']}"
            )
            assert abs(out_sing_c[i_chk] - per_ball_clearances[i_chk]["dist_to_singular_strata_lb"]) < 1e-12, (
                f"Singular distance mismatch on ball {i_chk}: C={out_sing_c[i_chk]} vs iv={per_ball_clearances[i_chk]['dist_to_singular_strata_lb']}"
            )

        # 2) Intra-family & Cross-family 27-shift ball separations in 169-bit mpmath.iv:
        min_intra_ctr_dist_iv = mp.iv.mpf("1e9")
        for fam_fids in (T1_FACE_IDS, T2_FACE_IDS):
            for i_a in range(7):
                for j_a in range(i_a + 1, 7):
                    d_ij, _ = box3_dist_27_iv(all_face_ball_ctr_iv[fam_fids[i_a]], all_face_ball_ctr_iv[fam_fids[j_a]])
                    min_intra_ctr_dist_iv = iv_min_lo(min_intra_ctr_dist_iv, d_ij)

        min_cross_ctr_dist_iv = mp.iv.mpf("1e9")
        for f1_id in T1_FACE_IDS:
            for f2_id in T2_FACE_IDS:
                d_12, _ = box3_dist_27_iv(all_face_ball_ctr_iv[f1_id], all_face_ball_ctr_iv[f2_id])
                min_cross_ctr_dist_iv = iv_min_lo(min_cross_ctr_dist_iv, d_12)

        sing_clearance_iv = min_dist_sing_iv - rho_vol_iv
        noninc_clearance_iv = min_dist_noninc_iv - rho_vol_iv
        intra_ball_gap_iv = min_intra_ctr_dist_iv - mp.iv.mpf(2) * rho_vol_iv
        cross_ball_sep_iv = min_cross_ctr_dist_iv - mp.iv.mpf(2) * rho_vol_iv
        four_rho_iv = mp.iv.mpf(1) / mp.iv.mpf(5)

        assert sing_clearance_iv.a > 0.0, f"Singular clearance <= 0: {sing_clearance_iv}"
        assert noninc_clearance_iv.a > 0.0, f"Non-incident face clearance <= 0: {noninc_clearance_iv}"
        assert intra_ball_gap_iv.a > 0.0, f"Intra-family ball gap <= 0: {intra_ball_gap_iv}"
        assert cross_ball_sep_iv.a > four_rho_iv.b, (
            f"Cross-family ball separation {cross_ball_sep_iv} <= 4*rho_vol={four_rho_iv}!"
        )

        print(
            f"  [G2 PASS] Dual 7-ball spanning-tree families certified across ALL 27 shifts ({time.time() - t0:.2f}s):\n"
            f"    rho_vol = 1/20 (0.05), r_vf = 1/10 (0.10), 4*rho_vol = 1/5 (0.20); "
            f"exact integer |det B_red| = ({abs(t1_meta['det_reduced_7x7_exact_int'])}, {abs(t2_meta['det_reduced_7x7_exact_int'])})\n"
            f"    clearance to Sigma_Y* U Sigma_T* >= {fmt_dn(sing_clearance_iv, 8)} > 0\n"
            f"    clearance to 53 non-incident faces >= {fmt_dn(noninc_clearance_iv, 8)} > 0\n"
            f"    intra-family ball-to-ball gap      >= {fmt_dn(intra_ball_gap_iv, 8)} > 0\n"
            f"    cross-family ball-to-ball sep      >= {fmt_dn(cross_ball_sep_iv, 8)} > 1/5 (0.20)",
            flush=True,
        )

    # Assert zero leftover .so files anywhere in experiments/scripts/:
    leftover_so = list(SCRIPT_DIR.glob("*.so"))
    assert not leftover_so, f"Leftover .so artifacts found in {SCRIPT_DIR}: {leftover_so}"

    # -------------------------------------------------------------------------
    # Check G3 ([N] Non-Certifying Float64 Diagnostic Corroboration of Lemma L1
    #           8-Field Calibration Traces Across All 46 Vertices & 92 Edges)
    # -------------------------------------------------------------------------
    g3_res = verify_lemma_l1_1skeleton_calibration_traces(faces, all_vertices_iv, oh48, ak_f, bk_f, si_f, float(om24_iv.mid), float(om16_iv.mid))
    print(
        f"  [G3 DIAG [N]] Non-certifying float64 diagnostic corroboration of Lemma L1 1-skeleton ({time.time() - t0:.2f}s): "
        f"max_endpoint_jump <= {fmt_sci_up(g3_res['max_endpoint_trace_discrepancy'], 2)}, "
        f"max_normal_err <= {fmt_sci_up(g3_res['max_interface_normal_residual'], 2)}, "
        f"max_28pair_norm <= {fmt_up(g3_res['max_28_pairwise_norm_across_vertices_and_edges'], 12)} "
        f"(float64 tol 1e-13; Lemma L1 <= 1 bound is purely analytic).",
        flush=True,
    )

    wall_s = round(time.time() - t0, 2)
    cert_out = {
        "schema": "spec_s23_stage2_3_l1_local_minimality_certificate_v2",
        "spec": "docs/specs/S23_stage2_3_l1_local_minimality.md",
        "gate": "Gate S23-G",
        "status": "PASS",
        "evidence_tag": "[L-PROBE] Audit V13 P2/N surgical closure pass",
        "wall_seconds": wall_s,
        "working_precision": {
            "mpmath_mp_dps": 55,
            "mpmath_iv_dps": 50,
            "significand_bits": int(mp.iv.prec),  # 169 for mp.iv.dps = 50 (erratum E1 of the S20v2 A1 amendment log)
            "periodic_torus_shifts_checked": 27,
            "torus_lattice": "(R / 2Z)^3",
        },
        "trusted_computing_base": tcb_meta,
        "pinned_sha256_verified": verified_shas,
        "true_vs_surrogate_bridge_bounds": {
            "dX_true_3d_ub": f64_up(dX_true_ub),
            "dh_jet_0_ub": f64_up(dh_jet_0_ub),
            "eps_Phi_op_ub": f64_up(eps_Phi),
            "eps_h0p_ub": f64_up(eps_h0p),
            "dgrad_tot_ub": f64_up(dgrad_tot),
            "dnu_true_3d_ub": f64_up(dnu_true_ub),
        },
        "check_g1_chamber_star_shapedness_and_radius": {
            "pass": True,
            "kill_rule_triggered": False,
            "sigma_star_cert_lb": sigma_star_cert_lb,
            "sigma_star_exact_mirror_F3_lb": f64_dn(sigma_star_exact_mirror_iv),
            "R_min_cert_lb": R_min_cert_lb,
            "R_max_cert_ub": R_max_cert_ub,
            "strictly_below_torus_half_period_1": bool(R_max_cert_ub < 1.0),
            "radius_enclosure_note": (
                "Lemma L1 Step 4 uses the certified pointwise Euclidean radius bound R_max_cert_ub <= 0.72504414 < 1.0; "
                "all_8_lifted_chambers_stamped separately records coarser 3D axis-aligned Cartesian sub-box hull bounds "
                "lifted_box_radius_hi <= 0.72819 < 1.0."
            ),
            "per_orbit_true_bounds": {
                "Z12": {
                    "center_ref": [0.0, 0.0, 0.0],
                    "face_composition": {"F1": 12, "F2": 0, "F3": 0},
                    "sigma_star_lb": f64_dn(sigma_star_z12_iv),
                    "R_min_lb": f64_dn(R_min_z12_iv),
                    "R_max_ub": f64_up(R_max_z12_iv),
                },
                "Z14": {
                    "center_ref": [0.5, 0.0, 1.0],
                    "face_composition": {"F1": 4, "F2": 8, "F3": 2},
                    "sigma_star_conservative_lb": f64_dn(sigma_star_z14_conservative_iv),
                    "sigma_star_exact_mirror_F3_lb": f64_dn(sigma_star_z14_exact_mirror_iv),
                    "R_min_lb": f64_dn(R_min_z14_iv),
                    "R_max_ub": f64_up(R_max_z14_iv),
                    "per_face_branch": {
                        "F3_planar_mirror_2faces": {
                            "sigma_exact_mirror": 0.5,
                            "sigma_generic_pert_lb": f64_dn(star_z14_f3_generic_pert),
                            "R_min_lb": f64_dn(r_z14_f3_min_true),
                            "R_max_ub": f64_up(r_z14_f3_max_true),
                        },
                        "F1_4faces": {
                            "sigma_lb": f64_dn(star_z14_f1_true),
                            "R_min_lb": f64_dn(r_z14_f1_min_true),
                            "R_max_ub": f64_up(r_z14_f1_max_true),
                        },
                        "F2_plus_half_8faces": {
                            "sigma_lb": f64_dn(star_z14_f2p_true),
                            "R_min_lb": f64_dn(r_z14_f2p_min_true),
                            "R_max_ub": f64_up(r_z14_f2p_max_true),
                        },
                        "F2_minus_C2_antisymmetric_half_8faces": {
                            "sigma_lb": f64_dn(star_z14_f2m_true),
                            "R_min_lb": f64_dn(r_z14_f2m_min_true),
                            "R_max_ub": f64_up(r_z14_f2m_max_true),
                        },
                    },
                },
            },
            "surrogate_cross_check_vs_gate20a2a": {
                "F1_star1_surr_lb": f64_dn(f1s["st1_lo"]),
                "F1_star2_surr_lb": f64_dn(f1s["st2_lo"]),
                "F2_star1_surr_lb": f64_dn(f2s["st1_lo"]),
                "F2_star2_surr_lb": f64_dn(f2s["st2_lo"]),
                "F1_min_det_DPhi_lb": f64_dn(f1s["det_lo"]),
                "F2_min_det_DPhi_lb": f64_dn(f2s["det_lo"]),
                "F3_min_det_DPhi_lb": f64_dn(det_f3_min),
            },
            "all_8_lifted_chambers_stamped": chamber_audit,
        },
        "check_g2_dual_spanning_tree_volume_fixing_families": {
            "pass": True,
            "rho_vol_exact_rational": "1/20",
            "r_vf_exact_rational": "1/10",
            "four_rho_vol_exact_rational": "1/5",
            "rho_vol_iv_lb": f64_dn(rho_vol_iv),
            "rho_vol_iv_ub": f64_up(rho_vol_iv),
            "r_vf_max_untouched_ball_radius_iv_ub": f64_up(r_vf_iv),
            "four_rho_vol_threshold_iv_ub": f64_up(four_rho_iv),
            "periodic_shifts_verified": 27,
            "bruteforce_c99_ddiv_crosscheck_matched": True,
            "family_1_spanning_tree": t1_meta,
            "family_2_spanning_tree": t2_meta,
            "min_center_dist_to_vertices_lb": f64_dn(min_dist_vert_iv),
            "min_center_dist_to_singular_strata_lb": f64_dn(min_dist_sing_iv),
            "min_ball_clearance_to_singular_strata_lb": f64_dn(sing_clearance_iv),
            "min_center_dist_to_nonincident_faces_lb": f64_dn(min_dist_noninc_iv),
            "min_ball_clearance_to_nonincident_faces_lb": f64_dn(noninc_clearance_iv),
            "min_intra_family_center_dist_lb": f64_dn(min_intra_ctr_dist_iv),
            "min_intra_family_ball_gap_lb": f64_dn(intra_ball_gap_iv),
            "min_cross_family_center_dist_lb": f64_dn(min_cross_ctr_dist_iv),
            "min_cross_family_ball_separation_lb": f64_dn(cross_ball_sep_iv),
            "cross_family_separation_exceeds_4_rho_vol": bool(cross_ball_sep_iv.a > four_rho_iv.b),
            "per_ball_clearances": per_ball_clearances,
        },
        "check_g3_lemma_l1_1skeleton_calibration_diagnostic": g3_res,
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(cert_out, indent=2) + "\n")
    print("=" * 82)
    print(f"  GATE S23-G OVERALL VERDICT: PASS ({wall_s:.2f}s) -> {OUT_JSON.relative_to(ROOT)}")
    print("=" * 82, flush=True)
    return cert_out


def verify_lemma_l1_1skeleton_calibration_traces(
    faces: list[dict], all_vertices_iv: list[dict], oh48,
    ak_f: float, bk_f: float, si_f: float, om24_f: float, om16_f: float,
) -> dict:
    """
    Non-certifying float64 diagnostic corroboration (`[N]`, tolerance 1e-13) of Lemma L1's purely
    analytic intrinsic 8-field calibration trace construction bar_xi_0, ..., bar_xi_7 on synthetic
    interpolated frames across all 46 K_4 vertices and 92 Y-edges of T^3 = (R / 2Z)^3:
      - At each K_4 vertex v* with 4 incident chambers C(v*),
          bar_xi_c(v*) = (1/4) sum_{d in C(v*) \\ {c}} nu_{cd}*(v*)   for c in C(v*),
          bar_xi_p(v*) = 0                                            for p notin C(v*).
      - Along each Y-edge e* connecting v_-* -> v_+* with unit tangent tau_{e*}(x), 3 incident
        chambers {i_1, i_2, i_3} = C(v_-*) cap C(v_+*), endpoint-only chambers i_- in C(v_-*) \\ {i_1,i_2,i_3}
        and i_+ in C(v_+*) \\ {i_1,i_2,i_3}, and disjoint smooth cutoffs psi_-, psi_+ in [0, 1]:
          w_{i_a}(x) = (1/3) sum_{b in {1,2,3} \\ {a}} nu_{i_a i_b}*(x),
          s(x)       = -(1/4)*sqrt(2/3)*(psi_-(x) - psi_+(x)) * tau_{e*}(x),
          bar_xi_{i_a}(x) = w_{i_a}(x) + s(x),
          bar_xi_{i_-}(x) = +(3/4)*sqrt(2/3)*psi_-(x)*tau_{e*}(x)  (merged with -(3/4)*sqrt(2/3)*psi_+*tau_{e*} if i_- == i_+),
          bar_xi_{i_+}(x) = -(3/4)*sqrt(2/3)*psi_+(x)*tau_{e*}(x)  (when i_+ != i_-),
          bar_xi_p(x)     = 0                                      for p notin {i_1, i_2, i_3, i_-, i_+}.
    """
    th0 = math.acos(-1.0 / 3.0)
    s23 = math.sqrt(2.0 / 3.0)
    is2 = 1.0 / math.sqrt(2.0)
    is3 = 1.0 / math.sqrt(3.0)
    is6 = 1.0 / math.sqrt(6.0)

    rays_24 = np.array([
        [0.0, math.cos(om24_f), math.sin(om24_f)],
        [0.0, math.cos(om24_f - th0), math.sin(om24_f - th0)],
        [s23, -is3 * math.cos(om24_f - 0.5 * th0), -is3 * math.sin(om24_f - 0.5 * th0)],
        [-s23, -is3 * math.cos(om24_f - 0.5 * th0), -is3 * math.sin(om24_f - 0.5 * th0)],
    ])
    ea = np.array([-is2, 0.0, is2])
    eb = np.array([-is6, 2.0 * is6, -is6])
    r0 = np.array([is3, is3, is3])
    r1 = (-1.0 / 3.0) * r0 + (math.sqrt(8.0) / 3.0) * (math.cos(om16_f) * ea + math.sin(om16_f) * eb)
    r2 = np.array([r1[1], r1[2], r1[0]])
    r3 = np.array([r2[1], r2[2], r2[0]])
    rays_16 = np.array([r0, r1, r2, r3])
    rays_6d = np.array([
        [0.0, -is3, -s23],
        [0.0, -is3, s23],
        [s23, is3, 0.0],
        [-s23, is3, 0.0],
    ])

    v_Templates = [
        ("24k", np.array([0.0, bk_f, ak_f]), rays_24),
        ("16i", np.array([si_f, si_f, si_f]), rays_16),
        ("6d",  np.array([0.0, 0.5, 1.0]), rays_6d),
    ]
    shifts27 = np.array(list(itertools.product((-2.0, 0.0, 2.0), repeat=3)))

    def nearest_chamber(pt_3d: np.ndarray) -> int:
        # Closest Voronoi/A15 chamber center on T^3 (at tiny distance eps = 0.03 along chamber barycenter direction):
        best_c, best_d = -1, 1e9
        for c_id in range(8):
            diffs = (pt_3d[None, :] - G20B.CELL_CENTERS[c_id][None, :]) + shifts27
            d = float(np.min(np.linalg.norm(diffs, axis=1)))
            if d < best_d:
                best_d = d
                best_c = c_id
        return best_c

    vertices = []
    v_key_map = {}
    for orb_name, v_ref, rays_ref in v_Templates:
        for R_op, t_op in oh48:
            v_pos = (R_op @ v_ref + t_op) % 2.0
            vk = G20B.mod2_key(v_pos, 1e4)
            if vk not in v_key_map:
                rays_v = (R_op @ rays_ref.T).T  # 4 x 3 unit edge tangents out of v*
                # Chamber c_m opposite ray m lies in direction -rays_v[m]!
                opp_chambers = [nearest_chamber(v_pos - 0.05 * rays_v[m]) for m in range(4)]
                assert len(set(opp_chambers)) == 4, f"Vertex {orb_name} at {v_pos} failed 4-chamber incidence: {opp_chambers}"
                # Exact K_4 unit normal nu_{c_a, c_b}*(v*) pointing from chamber c_a (dir -ray_a) into chamber c_b (dir -ray_b):
                # Since p_m = -sqrt(3/8) * ray_m has |p_b - p_a| = 1, nu_{c_a, c_b}* = p_b - p_a = sqrt(3/8)*(ray_a - ray_b)!
                nu_v = {}
                fac_k4 = math.sqrt(3.0 / 8.0)
                for a in range(4):
                    for b in range(4):
                        if a != b:
                            n_ab = fac_k4 * (rays_v[a] - rays_v[b])
                            assert abs(np.linalg.norm(n_ab) - 1.0) < 1e-13
                            nu_v[(opp_chambers[a], opp_chambers[b])] = n_ab
                xi_v = np.zeros((8, 3), dtype=np.float64)
                for c_a in opp_chambers:
                    xi_v[c_a] = 0.25 * sum(nu_v[(c_a, c_b)] for c_b in opp_chambers if c_b != c_a)
                v_idx = len(vertices)
                v_key_map[vk] = v_idx
                vertices.append({
                    "vid": v_idx, "orbit": orb_name, "pos": v_pos,
                    "rays": rays_v, "opp_chambers": opp_chambers,
                    "nu": nu_v, "xi": xi_v,
                })
    assert len(vertices) == 46

    # Match all 92 edges by pairing the 4*46 = 184 half-edges via their exact A15 partner vertices:
    e_refs = [
        (np.array([0.0, -bk_f, ak_f]), np.array([0.0, bk_f, ak_f])),
        (np.array([0.0, 0.5, 1.0]), np.array([0.0, bk_f, ak_f])),
        (np.array([0.0, bk_f, ak_f]), np.array([si_f, si_f, si_f])),
        (np.array([si_f, si_f, si_f]), np.array([1.0 - si_f, 1.0 - si_f, 1.0 - si_f])),
    ]
    edge_set = {}
    for pa_r, pb_r in e_refs:
        mid_r = 0.5 * (pa_r + pb_r)
        for R_op, t_op in oh48:
            mid_p = (R_op @ mid_r + t_op) % 2.0
            ek = G20B.mod2_key(mid_p, 1e4)
            if ek not in edge_set:
                va_p = R_op @ pa_r + t_op
                vb_p = R_op @ pb_r + t_op
                va_id = v_key_map[G20B.mod2_key(va_p % 2.0, 1e4)]
                vb_id = v_key_map[G20B.mod2_key(vb_p % 2.0, 1e4)]
                chord = vb_p - va_p
                u_chord = chord / np.linalg.norm(chord)
                edge_set[ek] = (va_id, vb_id, u_chord)
    assert len(edge_set) == 92

    max_ep_err = 0.0
    max_norm_err = 0.0
    max_pair_norm = 0.0
    same_i_minus_i_plus_count = 0

    for v in vertices:
        xi_v = v["xi"]
        for (ca, cb), n_ab in v["nu"].items():
            max_norm_err = max(max_norm_err, float(np.linalg.norm((xi_v[ca] - xi_v[cb]) - n_ab)))
        for p in range(8):
            for q in range(p + 1, 8):
                max_pair_norm = max(max_pair_norm, float(np.linalg.norm(xi_v[p] - xi_v[q])))

    for va_id, vb_id, u_chord in edge_set.values():
        va, vb = vertices[va_id], vertices[vb_id]
        # Identify which ray of va points into this edge (dot with +u_chord > 0.9) and which ray of vb points into it (dot with -u_chord > 0.9):
        ma = int(np.argmax(va["rays"] @ u_chord))
        mb = int(np.argmax(vb["rays"] @ (-u_chord)))
        assert float(va["rays"][ma] @ u_chord) > 0.90 and float(vb["rays"][mb] @ (-u_chord)) > 0.90
        i_minus = va["opp_chambers"][ma]
        i_plus = vb["opp_chambers"][mb]
        inc_a = [c for idx_c, c in enumerate(va["opp_chambers"]) if idx_c != ma]
        inc_b = [c for idx_c, c in enumerate(vb["opp_chambers"]) if idx_c != mb]
        assert set(inc_a) == set(inc_b) and len(inc_a) == 3
        inc3 = sorted(inc_a)
        if i_minus == i_plus:
            same_i_minus_i_plus_count += 1

        tau_a = va["rays"][ma]          # tau_{e*}(v_-*)
        tau_b = -vb["rays"][mb]         # tau_{e*}(v_+*), pointing from v_-* toward v_+*!

        # Smooth rotation of the 120-deg normal frame from tau_a to tau_b along s_param in [0, 1]:
        for s_param in np.linspace(0.0, 1.0, 21):
            psi_m = max(0.0, 1.0 - 3.0 * s_param) ** 2 * (1.0 + 2.0 * min(1.0, 3.0 * s_param)) if s_param < 1.0 / 3.0 else 0.0
            psi_p = max(0.0, 3.0 * s_param - 2.0) ** 2 * (1.0 + 2.0 * min(1.0, 3.0 * (1.0 - s_param))) if s_param > 2.0 / 3.0 else 0.0
            if s_param == 0.0:
                psi_m, psi_p = 1.0, 0.0
            elif s_param == 1.0:
                psi_m, psi_p = 0.0, 1.0
            assert psi_m * psi_p == 0.0

            tau_x = (1.0 - s_param) * tau_a + s_param * tau_b
            tau_x = tau_x / np.linalg.norm(tau_x)
            # Build exact 120-degree unit normals nu_{c1, c2}(s_param) in tau_x^perp interpolating va -> vb:
            w_a_0 = 0.3333333333333333 * sum(va["nu"][(inc3[0], c_o)] for c_o in inc3[1:])
            w_b_0 = 0.3333333333333333 * sum(vb["nu"][(inc3[0], c_o)] for c_o in inc3[1:])
            w0_raw = (1.0 - s_param) * w_a_0 + s_param * w_b_0
            w0_perp = w0_raw - float(w0_raw @ tau_x) * tau_x
            e_w1 = w0_perp / np.linalg.norm(w0_perp)
            # Determine cyclic sign from va["nu"][(inc3[0], inc3[1])]:
            w_a_1 = 0.3333333333333333 * sum(va["nu"][(inc3[1], c_o)] for c_o in (inc3[0], inc3[2]))
            cyc_sgn = 1.0 if float(np.cross(tau_a, e_w1 if s_param == 0 else (w_a_0 / np.linalg.norm(w_a_0))) @ w_a_1) > 0 else -1.0
            e_w2 = cyc_sgn * np.cross(tau_x, e_w1)

            w_vecs = {
                inc3[0]: is3 * e_w1,
                inc3[1]: is3 * (-0.5 * e_w1 + 0.5 * math.sqrt(3.0) * e_w2),
                inc3[2]: is3 * (-0.5 * e_w1 - 0.5 * math.sqrt(3.0) * e_w2),
            }
            shift_s = -0.25 * s23 * (psi_m - psi_p) * tau_x
            xi_x = np.zeros((8, 3), dtype=np.float64)
            for c_i in inc3:
                xi_x[c_i] = w_vecs[c_i] + shift_s
            if i_minus == i_plus:
                xi_x[i_minus] = 0.75 * s23 * (psi_m - psi_p) * tau_x
            else:
                xi_x[i_minus] = +0.75 * s23 * psi_m * tau_x
                xi_x[i_plus] = -0.75 * s23 * psi_p * tau_x

            if s_param == 0.0:
                max_ep_err = max(max_ep_err, float(np.max(np.linalg.norm(xi_x - va["xi"], axis=1))))
            elif s_param == 1.0:
                max_ep_err = max(max_ep_err, float(np.max(np.linalg.norm(xi_x - vb["xi"], axis=1))))

            for idx_1 in range(3):
                for idx_2 in range(idx_1 + 1, 3):
                    c1, c2 = inc3[idx_1], inc3[idx_2]
                    nu_12 = w_vecs[c1] - w_vecs[c2]
                    assert abs(np.linalg.norm(nu_12) - 1.0) < 1e-13
                    max_norm_err = max(max_norm_err, float(np.linalg.norm((xi_x[c1] - xi_x[c2]) - nu_12)))

            for p in range(8):
                for q in range(p + 1, 8):
                    max_pair_norm = max(max_pair_norm, float(np.linalg.norm(xi_x[p] - xi_x[q])))

    assert max_ep_err < 1e-13, f"Lemma L1 1-skeleton endpoint trace jump: {max_ep_err}"
    assert max_norm_err < 1e-13, f"Lemma L1 1-skeleton normal jump residual: {max_norm_err}"
    assert max_pair_norm <= 1.0 + 1e-13, f"Lemma L1 28-pair bound violated: {max_pair_norm}"

    return {
        "pass": True,
        "diagnostic_only_non_certifying": True,
        "evidence_tag": "[N] non-certifying float64 diagnostic corroboration (tolerance 1e-13); Lemma L1 <= 1 bound is purely analytic",
        "float64_tolerance": 1.0e-13,
        "vertices_checked": 46,
        "edges_checked": 92,
        "edges_with_i_minus_eq_i_plus": same_i_minus_i_plus_count,
        "max_endpoint_trace_discrepancy": max_ep_err,
        "max_interface_normal_residual": max_norm_err,
        "max_28_pairwise_norm_across_vertices_and_edges": max_pair_norm,
    }


if __name__ == "__main__":
    run_gate_s23_g()
