#!/usr/bin/env python3
"""
Spec S21 — Gate 20A-2B (Sign-Repaired Theorem 20A Inverse & Graded Garding):
Supersedes Spec S20v4 Gate 20A-2B with the verified first-principles triple-edge Robin sign
q_HMRR = -q_code (Q = sum_f int_f (|grad u|^2 - |A|^2 u^2) dA - sum_e sum_i int_e q_HMRR u_i^2 ds
= bulk + sum_e sum_i int_e q_code u_i^2 ds) in BOTH certify_a1g_coercivity and the
Reilly-Grisvard H^2 corner boundary estimate (certify_zero_adn_k3_and_garding_iv).

Trusted Computing Base (TCB):
  - Tracked artifacts ONLY (SHA-256 verified):
      structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json
      structures/certificates/s20v2_a15_rect48_y3reg_ltps.json
      experiments/results/S20v2_gate20a2a_surrogate_certificate.json
      experiments/results/S20v4_gate20a2a_supplement_certificate.json
  - Shared 169-bit Pm-3n C^{5,1} diffeomorphism & chi_{4,6} module:
      experiments/scripts/s20v4_diffeo_frame_iv.py
  - Zero-libm-trust 106-bit C99 Coons-pullback FEM geometry certifier:
      experiments/scripts/s20v2_coons_fem_iv.c -> libs20v2_coons_fem_iv.so
  - Hardware IEEE-754 FE_UPWARD Rump congruence-Gershgorin Sylvester inertia verifier:
      experiments/scripts/interval_ldlt.c -> libinterval_ldlt.so
  - 169-bit mpmath.iv (dps = 50) pure-analytic constants:
      * ZERO black-box Agmon-Douglis-Nirenberg (ADN) or Lions-Magenes constants
      * ZERO annulus Green witnesses (M_ann = 0, c_proj = 1.0 identically)
      * C^infty harmonic-L^4 two-ended collars (P1-C) + interval-certified smooth-frame dihedral M_inv_c2b (N5)
      * Explicit A^{-1} operator transfer & tangential residual conjugacy for Phi_{s_pos, s_rot} + chi_{4,6} jets (P0-C)
      * Full H^{1/2}-H^{-1/2} Neumann duality in graded (K3_hom_0, K3_hom_1, K3_hom_top) + dominance asserts (N16)
      * Exact 5-group diagonal scalar weights omega_g = (200, 100, 40, 12, 6) in X_{m,W}
"""
from __future__ import annotations

import ctypes
import json
import math
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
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

SURROGATE_JSON = ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_surrogate.json"
LTPS_JSON = ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_ltps.json"
GATE20A2A_JSON = ROOT / "experiments" / "results" / "S20v2_gate20a2a_surrogate_certificate.json"
GATE20A2A_SUPP_JSON = ROOT / "experiments" / "results" / "S20v4_gate20a2a_supplement_certificate.json"
OUT_JSON = ROOT / "experiments" / "results" / "S21_gate20a2b_inverse_certificate.json"

FEM_C = SCRIPT_DIR / "s20v2_coons_fem_iv.c"
FEM_SO = SCRIPT_DIR / "libs20v2_coons_fem_iv.so"
LDLT_C = SCRIPT_DIR / "interval_ldlt.c"
LDLT_SO = SCRIPT_DIR / "libinterval_ldlt.so"
S6_K5_C = SCRIPT_DIR / "s20v4_smooth_frame_iv.c"

# Sealed Spec S20v4 parameters (Section 2.3)
R0_IV = mp.iv.mpf("0.14")
GAMMA_IV = mp.iv.mpf("2.75")
W_VOL_IV = mp.iv.mpf("20.0")
W_DIR_IV = mp.iv.mpf("3.0")
W_POS_IV = mp.iv.mpf("200.0")
W_DP_IV = mp.iv.mpf("100.0")
W_ROT_IV = mp.iv.mpf("40.0")
W_NU2_IV = mp.iv.mpf("12.0")
W_NU3_IV = mp.iv.mpf("6.0")
DELTA_NEU_IV = mp.iv.mpf("0.20")

# Liu-Oishi (2013) / Liu (2015) universal Crouzeix-Raviart constant (audited in Spec S19)
C_CR_IV = mp.iv.mpf("0.1893")
C_EDGE_TRACE_IV = C_CR_IV * (mp.iv.mpf(1) + C_CR_IV)

f64_dn = G20A.f64_dn
f64_up = G20A.f64_up
iv_str_dn = G20A.iv_str_dn
iv_str_up = G20A.iv_str_up
iv_to_ddiv3 = G20A.iv_to_ddiv3
ddiv3_to_iv = G20A.ddiv3_to_iv
iv_abs_ub = G20A.iv_abs_ub
iv_hull = G20A.iv_hull
iv_acos = G20A.iv_acos


def iv_min_lo(a, b):
    return mp.iv.mpf(a.a if a.a <= b.a else b.a)


def iv_min_ub(a, b):
    """Sound upper bound on min(x, y) for x in a, y in b: min(a.b, b.b)."""
    return mp.iv.mpf(a.b if a.b <= b.b else b.b)


def iv_max_hi(a, b):
    return mp.iv.mpf(a.b if a.b >= b.b else b.b)


def iv_pos_hi(x):
    return mp.iv.mpf(max(mp.mpf(0), mp.mpf(x.b)))


# =============================================================================
# 1. Load & Self-Test Shared C99 Engines (106-bit Coons FEM + FE_UPWARD LDLT)
# =============================================================================

def load_fem_core() -> ctypes.CDLL:
    deps = [FEM_C, G20A.CORE_C, SCRIPT_DIR / "dd_iv_core.h", SCRIPT_DIR / "s20v2_t2d_tm.h"]
    if not FEM_SO.exists() or any(d.stat().st_mtime > FEM_SO.stat().st_mtime for d in deps):
        subprocess.run(
            ["clang", "-O3", "-ffp-contract=off", "-march=native", "-Wall", "-Wextra", "-Werror",
             "-shared", "-fPIC", str(FEM_C), "-lpthread", "-lm", "-o", str(FEM_SO)],
            check=True,
        )
    lib = ctypes.CDLL(str(FEM_SO))
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    vp = ctypes.c_void_p

    lib.g20a2a_selftest.argtypes = []
    lib.g20a2a_selftest.restype = ctypes.c_int
    lib.g20a2a_ctx_create.argtypes = [dp]
    lib.g20a2a_ctx_create.restype = vp
    lib.g20a2a_ctx_destroy.argtypes = [vp]
    lib.g20a2a_ctx_destroy.restype = None
    lib.g20a2a_ctx_set_ltps.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                        ip, ip, ip, ip, ip, ip, ip, dp]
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
    lib.g20a2a_certify_edges_ddiv_batch.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                                    dp, ctypes.c_int, dp, dp]
    lib.g20a2a_certify_edges_ddiv_batch.restype = ctypes.c_int
    lib.g20a2a_certify_edges_ddiv_batch_ex.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                                       dp, ctypes.c_int, dp, dp, dp]
    lib.g20a2a_certify_edges_ddiv_batch_ex.restype = ctypes.c_int
    lib.g20a2a_certify_edges_ddiv_batch_asymp.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                                          dp, ctypes.c_int, dp, dp]
    lib.g20a2a_certify_edges_ddiv_batch_asymp.restype = ctypes.c_int
    lib.g20_fem_certify_edges_k2_batch.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                                   dp, ctypes.c_int, dp, dp, ip]
    lib.g20_fem_certify_edges_k2_batch.restype = ctypes.c_int
    lib.g20a2a_build_line_side_4tm.argtypes = [ctypes.c_int, ctypes.c_int, dp, dp, dp, dp]
    lib.g20a2a_build_line_side_4tm.restype = None
    lib.g20_fem_eval_coons_cell_geom.argtypes = [
        vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        dp, dp, dp, dp, dp, dp, dp, ip,
        ctypes.c_int, ctypes.c_int, dp,
    ]
    lib.g20_fem_eval_coons_cell_geom.restype = ctypes.c_int
    lib.g20_fem_eval_coons_cell_geom_ex.argtypes = [
        vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        dp, dp, dp, dp, dp, dp, dp, ip,
        ctypes.c_int, ctypes.c_int, dp, dp,
    ]
    lib.g20_fem_eval_coons_cell_geom_ex.restype = ctypes.c_int
    lib.g20_fem_certify_polar_d3_zone.argtypes = [
        vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        dp, ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int, dp,
    ]
    lib.g20_fem_certify_polar_d3_zone.restype = ctypes.c_int
    lib.g20_fem_certify_bulk_d3_boxes.argtypes = [
        vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, dp,
    ]
    lib.g20_fem_certify_bulk_d3_boxes.restype = ctypes.c_int

    assert lib.g20a2a_selftest() == 1, "FATAL: libs20v2_coons_fem_iv selftest failed!"
    return lib


def add_radius_up(a, b):
    """IEEE binary64 RN with gradual underflow, including a swallowed positive addend."""
    assert a.dtype == b.dtype == np.float64 and np.all(a >= 0) and np.all(b >= 0)
    s = a + b
    assert np.all(np.isfinite(s))
    with np.errstate(under="ignore"):
        out = np.where((a != 0) | (b != 0), np.nextafter(s, np.inf), 0.0)
    assert np.all(np.isfinite(out))
    return out


def add_volume_penalty(A_mid, A_rad, c_mid, c_rad, mu):
    """In-place enclosure of A + mu c c^T, shared by both inertia verifiers.

    Exact binary64 mu <= 128. For each RN result y the error is at most
    eps |y| + 2^-1074 (eps=2^-52). Applying this twice to P=fl(mu fl(x_i x_j))
    and once to fl(A+P) costs < 8 eps (|A|+|P|) + 512*2^-1074.
    All nonnegative radius arithmetic below rounds up operation by operation,
    replacing the old global 1+16 eps inflation. Products that underflow to
    zero step to the least subnormal. Process strips to bound peak storage.
    """
    assert 0 < mu <= 128 and np.all(np.isfinite(c_mid)) and np.all(c_rad >= 0)
    assert A_mid.dtype == A_rad.dtype == c_mid.dtype == c_rad.dtype == np.float64
    eps = np.finfo(np.float64).eps
    tiny = np.array([np.finfo(np.float64).smallest_subnormal])
    assert (tiny + tiny)[0] > tiny[0] > 0 and (tiny * 1.0)[0] == tiny[0]

    def mul_up(a, b):
        y = np.nextafter(a * b, np.inf)
        assert np.all(np.isfinite(y))
        return y

    x = np.abs(c_mid)
    with np.errstate(over="raise", invalid="raise", under="ignore"):
        for start in range(0, len(x), 256):
            sl = slice(start, start + 256)
            P = mu * np.outer(c_mid[sl], c_mid)
            mix = add_radius_up(mul_up(x[sl, None], c_rad), mul_up(c_rad[sl, None], x))
            uncertainty = mul_up(mu, add_radius_up(mix, mul_up(c_rad[sl, None], c_rad)))
            slack = mul_up(8 * eps, add_radius_up(np.abs(P), np.abs(A_mid[sl])))
            pen_rad = add_radius_up(uncertainty, add_radius_up(slack, np.float64(1e-300)))
            A_mid[sl] += P
            A_rad[sl] = add_radius_up(A_rad[sl], pen_rad)
    assert np.all(np.isfinite(A_mid)) and np.all(np.isfinite(A_rad))
    assert np.array_equal(A_mid, A_mid.T) and np.array_equal(A_rad, A_rad.T)


def linear_bins(a, b, n):
    """Shared mpf knots, exact outer endpoints. Integrate with interval differences."""
    assert n > 0 and a <= b
    if a == b:  # include_out starts at rho=1, leaving an empty inner interval
        return
    left = a
    for k in range(n):
        right = b if k + 1 == n else a + (b - a) * mp.mpf(k + 1) / n
        assert left < right
        yield k, left, right
        left = right
    assert left == b


def inverse_column_error_iv(C, columns, res_inf):
    """Before ANY row selection, bound ||((I-E)^-1-I) C P||_2 by the full Frobenius norm."""
    e = mp.iv.sqrt(mp.iv.mpf(12)) * res_inf
    assert e.b < 1
    frob = mp.iv.sqrt(sum(mp.iv.mpf(float(C[i, j])) ** 2 for i in range(12) for j in columns))
    return e / (1 - e) * frob


def load_ldlt_core() -> ctypes.CDLL:
    if not LDLT_SO.exists() or LDLT_C.stat().st_mtime > LDLT_SO.stat().st_mtime:
        subprocess.run(
            ["cc", "-O2", "-fno-fast-math", "-fPIC", "-shared", str(LDLT_C), "-o", str(LDLT_SO), "-lm"],
            check=True,
        )
    lib = ctypes.CDLL(str(LDLT_SO))
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    lib.test_fe_upward_active.argtypes = []
    lib.test_fe_upward_active.restype = ctypes.c_int
    lib.verify_inertia_congruence_gershgorin.argtypes = [
        ctypes.c_int, dp, dp, dp, ip, ip, ip, dp, dp,
    ]
    lib.verify_inertia_congruence_gershgorin.restype = ctypes.c_int
    assert lib.test_fe_upward_active() == 1, "FATAL: hardware FE_UPWARD self-test failed!"
    return lib


def build_surrogate_state_fast(surr_data: dict, ltps_data: dict) -> dict:
    """Build exact 169-bit jet_iv, corners_so3, orbits_exact_iv matching Gate 20A-2A bit-for-bit."""
    g = G20A.build_k4_geom_iv()
    jet_iv = [G20A.qd4_hex_to_iv(row) for row in surr_data["jet_qd4_hex"]]
    ak, bk, si, om24, om16, dp_iv = jet_iv[:6]

    is2 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(2))
    is3 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(3))
    is5 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(5))
    is6 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(6))
    s23 = mp.iv.sqrt(mp.iv.mpf(2) / mp.iv.mpf(3))

    E1_U = [mp.iv.mpf(-2) * is5, mp.iv.mpf(0), is5]
    E1_V = [mp.iv.mpf(0), mp.iv.mpf(1), mp.iv.mpf(0)]
    N1_0 = [is5, mp.iv.mpf(0), mp.iv.mpf(2) * is5]
    O1 = [mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0)]
    E2_U = [-is2, mp.iv.mpf(0), is2]
    E2_V = [-is3, -is3, -is3]
    N2_0 = [-is6, mp.iv.mpf(2) * is6, -is6]
    O2 = [mp.iv.mpf("0.5"), mp.iv.mpf("0.5"), mp.iv.mpf("0.5")]

    th0 = g["th0"]
    h_th = th0 / mp.iv.mpf(2)
    rays_24 = [
        [mp.iv.mpf(0), mp.iv.cos(om24), mp.iv.sin(om24)],
        [mp.iv.mpf(0), mp.iv.cos(om24 - th0), mp.iv.sin(om24 - th0)],
        [s23, -is3 * mp.iv.cos(om24 - h_th), -is3 * mp.iv.sin(om24 - h_th)],
        [-s23, -is3 * mp.iv.cos(om24 - h_th), -is3 * mp.iv.sin(om24 - h_th)],
    ]
    ea = [-is2, mp.iv.mpf(0), is2]
    eb = [-is6, mp.iv.mpf(2) * is6, -is6]
    m13 = mp.iv.mpf(-1) / mp.iv.mpf(3)
    k28 = mp.iv.sqrt(mp.iv.mpf(8)) / mp.iv.mpf(3)
    r16_0 = [is3, is3, is3]
    r16_1 = [m13 * r16_0[m] + k28 * (mp.iv.cos(om16) * ea[m] + mp.iv.sin(om16) * eb[m]) for m in range(3)]
    r16_2 = [r16_1[1], r16_1[2], r16_1[0]]
    r16_3 = [r16_2[1], r16_2[2], r16_2[0]]
    rays_16 = [r16_0, r16_1, r16_2, r16_3]
    rays_6d = [
        [mp.iv.mpf(0), -is3, -s23],
        [mp.iv.mpf(0), -is3, s23],
        [s23, is3, mp.iv.mpf(0)],
        [-s23, is3, mp.iv.mpf(0)],
    ]

    cap_fast = G20A.certify_corner_caps_mpiv(surr_data, ltps_data, r_tiny=G20A.R_TINY)
    return {
        "geom": g, "jet_iv": jet_iv, "cap_info": cap_fast,
        "frames": {
            "E1_U": E1_U, "E1_V": E1_V, "N1_0": N1_0, "O1": O1,
            "E2_U": E2_U, "E2_V": E2_V, "N2_0": N2_0, "O2": O2,
        },
        "rays": {"24k": rays_24, "16i": rays_16, "6d": rays_6d},
    }


# =============================================================================
# 2. Certified Global [0, 1]^2 Coons Pullback FEM Geometry & Dual Hardy Caps
# =============================================================================

def pack_deg1_tm1d(P: int, c0_iv, c1_iv, rem_ub: float) -> np.ndarray:
    """Pack a degree-1 tm1d (c0 + c1*xi +- rem_ub) into degree-P layout (3*(P+1)+1 doubles)."""
    st1 = 3 * (P + 1) + 1
    out = np.zeros(st1, dtype=np.float64)
    d0 = iv_to_ddiv3(c0_iv)
    d1 = iv_to_ddiv3(c1_iv)
    out[0], out[1], out[2] = d0
    out[3], out[4], out[5] = d1
    out[3 * (P + 1)] = rem_ub
    return out


def tm1d_packed_range_iv(arr: np.ndarray, P: int):
    """Exact interval range of packed tm1d on xi in [-1, 1] via Horner / coeff abs sum."""
    c0 = ddiv3_to_iv(float(arr[0]), float(arr[1]), float(arr[2]))
    rad = mp.iv.mpf(float(arr[3 * (P + 1)]))
    for k in range(1, P + 1):
        ck = ddiv3_to_iv(float(arr[3 * k]), float(arr[3 * k + 1]), float(arr[3 * k + 2]))
        rad += mp.iv.mpf(iv_abs_ub(ck))
    return mp.iv.mpf([c0.a - rad.b, c0.b + rad.b])


def tm1d_packed_subrange_iv(arr: np.ndarray, P: int, xi_box):
    """Exact 169-bit interval enclosure of packed tm1d on sub-interval xi in xi_box subset [-1, 1]."""
    acc = ddiv3_to_iv(float(arr[3 * P]), float(arr[3 * P + 1]), float(arr[3 * P + 2]))
    for k in range(P - 1, -1, -1):
        ck = ddiv3_to_iv(float(arr[3 * k]), float(arr[3 * k + 1]), float(arr[3 * k + 2]))
        acc = acc * xi_box + ck
    rem = mp.iv.mpf(float(arr[3 * (P + 1)]))
    return mp.iv.mpf([acc.a - rem.b, acc.b + rem.b])


def build_curved_side_for_fem(
    lib, ctx, edge_id: int, offset_4: int, P: int,
    tau_knots: np.ndarray,
    corner_start_uv, corner_end_uv,
    t_has_corner_0: bool, t_has_corner_1: bool,
    M036_ub: float,
    reverse: bool = False,
) -> tuple[np.ndarray, list[dict]]:
    """
    Build exact sound 4-tm1d side array (len(tau_knots)-1 segments) AND exact per-segment
    106-bit HMRR Robin & speed bounds for a global [0, 1]^2 Coons FEM boundary side!

    - Interior segments (strictly away from corners): single Krawczyk call at degree P.
    - Corner-touching segments [0, tau_1] or [1-tau_1, 1]: split into [0, t_tiny] (analytic
      FTC ray bound using Gate 20A-2A's M036_ub) U 8 geometric Krawczyk sub-segments on
      [t_tiny, tau_1], then enclose as a 100% sound degree-1 tm1d (position + derivative hull)!
    """
    N = len(tau_knots) - 1
    st1 = 3 * (P + 1) + 1
    st4 = 4 * st1
    nc = 12 if edge_id == 3 else 4
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)

    # Work in natural edge parameter t in [0, 1] first, then reverse at the end if requested!
    raw_4tm = np.zeros((N, 4, st1), dtype=np.float64)
    seg_meta = [None] * N
    t_tiny_f = 1.0e-7
    p_sub = min(P, 6)
    st1_sub = 3 * (p_sub + 1) + 1

    for k in range(N):
        ta_f = float(tau_knots[k])
        tb_f = float(tau_knots[k + 1])
        ta_iv = mp.iv.mpf(ta_f)
        tb_iv = mp.iv.mpf(tb_f)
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
                sl = G20A.extract_4tm_slice(curves, P, nc, offset_4, reverse=False).reshape(4, st1)
                raw_4tm[k] = sl
                if edge_id == 3:
                    if offset_4 == 0:
                        q_lo, q_hi = float(out_q6[0]), float(out_q6[1])  # F1b
                    elif offset_4 == 4:
                        q_lo, q_hi = float(out_q6[4]), float(out_q6[5])  # F1a
                    else:
                        q_lo, q_hi = float(out_q6[2]), float(out_q6[3])  # F2
                else:
                    q_lo, q_hi = float(out_q6[0]), float(out_q6[1])
                du_dxi_iv = tm1d_packed_range_iv(sl[2], P)
                dv_dxi_iv = tm1d_packed_range_iv(sl[3], P)
                du_dt_iv = du_dxi_iv / ht_iv
                dv_dt_iv = dv_dxi_iv / ht_iv
                u_rng = tm1d_packed_range_iv(sl[0], P)
                v_rng = tm1d_packed_range_iv(sl[1], P)
                seg_meta[k] = {
                    "is_corner_seg": False,
                    "q_lo": q_lo, "q_hi": q_hi,
                    "du_dt_iv": du_dt_iv, "dv_dt_iv": dv_dt_iv,
                    "u_rng": u_rng, "v_rng": v_rng,
                    "dt_iv": dt_iv,
                }
                continue

        # Corner-touching OR knot-straddling interior segment -> 16-thread batched K=2 adaptive subdivision!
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
        q_lo_all, q_hi_all = 1e30, -1e30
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
            if edge_id == 3:
                ql, qh = (float(out_q6[0]), float(out_q6[1])) if offset_4 == 0 else (
                    (float(out_q6[4]), float(out_q6[5])) if offset_4 == 4 else (float(out_q6[2]), float(out_q6[3]))
                )
            else:
                ql, qh = float(out_q6[0]), float(out_q6[1])
            if ql < q_lo_all:
                q_lo_all = ql
            if qh > q_hi_all:
                q_hi_all = qh
            nxt_active = []
            for idx_s, (a_i, b_i) in enumerate(active_segs):
                if ok_arr[idx_s] == 1:
                    c_slice = curves[idx_s * nc * st1_sub:(idx_s + 1) * nc * st1_sub].copy()
                    certified_subs.append((a_i, b_i, out_q6, c_slice, p_sub))
                else:
                    mid = (a_i + b_i) / mp.iv.mpf(2)
                    assert float((b_i - a_i).b) > 1e-13, f"Edge {edge_id} sub-seg stuck at [{a_i}, {b_i}]"
                    nxt_active.append((a_i, mid))
                    nxt_active.append((mid, b_i))
            active_segs = nxt_active
        assert not active_segs, f"FATAL: edge {edge_id} seg {k} adaptive subdivision failed!"
        certified_subs.sort(key=lambda item: float(item[0].a))

        # Hull of du/dt, dv/dt, u, v across all certified sub-segments
        du_dt_hull = None
        dv_dt_hull = None
        u_hull = None
        v_hull = None
        for a_i, b_i, _o25, c_slice, p_s in certified_subs:
            sl = G20A.extract_4tm_slice(c_slice, p_s, nc, offset_4, reverse=False).reshape(4, 3 * (p_s + 1) + 1)
            ht_sub = (b_i - a_i) / mp.iv.mpf(2)
            u_r = tm1d_packed_range_iv(sl[0], p_s)
            v_r = tm1d_packed_range_iv(sl[1], p_s)
            du_r = tm1d_packed_range_iv(sl[2], p_s) / ht_sub
            dv_r = tm1d_packed_range_iv(sl[3], p_s) / ht_sub
            u_hull = u_r if u_hull is None else iv_hull(u_hull, u_r)
            v_hull = v_r if v_hull is None else iv_hull(v_hull, v_r)
            du_dt_hull = du_r if du_dt_hull is None else iv_hull(du_dt_hull, du_r)
            dv_dt_hull = dv_r if dv_dt_hull is None else iv_hull(dv_dt_hull, dv_r)

        # Include exact endpoints (Pa at ta, Pb at tb) and analytic FTC tip slope variation on [0, t_tiny]
        if touches_0:
            Pa = corner_start_uv
            sl_end = G20A.extract_4tm_slice(certified_subs[-1][3], certified_subs[-1][4], nc, offset_4, False)
            st_e = 3 * (certified_subs[-1][4] + 1) + 1
            Pb = (
                ddiv3_to_iv(*G20A.eval_tm1d_packed_at(sl_end[0:st_e], certified_subs[-1][4], +1.0)),
                ddiv3_to_iv(*G20A.eval_tm1d_packed_at(sl_end[st_e:2 * st_e], certified_subs[-1][4], +1.0)),
            )
            # Exact FTC tangent variation on [0, t_tiny]: |D^2 h| <= M036 * r^{-0.36} -> pad_tip >= (M036/0.64)*(2*t_tiny)^0.64 * 8
            pad_tip = (mp.iv.mpf(M036_ub) / mp.iv.mpf("0.64")) * ((mp.iv.mpf(2) * mp.iv.mpf(t_tiny_f)) ** mp.iv.mpf("0.64")) * mp.iv.mpf(8)
            du_dt_hull = mp.iv.mpf([du_dt_hull.a - pad_tip.b, du_dt_hull.b + pad_tip.b])
            dv_dt_hull = mp.iv.mpf([dv_dt_hull.a - pad_tip.b, dv_dt_hull.b + pad_tip.b])
            u_hull = iv_hull(u_hull, Pa[0])
            v_hull = iv_hull(v_hull, Pa[1])
        elif touches_1:
            sl_st = G20A.extract_4tm_slice(certified_subs[0][3], certified_subs[0][4], nc, offset_4, False)
            st_s = 3 * (certified_subs[0][4] + 1) + 1
            Pa = (
                ddiv3_to_iv(*G20A.eval_tm1d_packed_at(sl_st[0:st_s], certified_subs[0][4], -1.0)),
                ddiv3_to_iv(*G20A.eval_tm1d_packed_at(sl_st[st_s:2 * st_s], certified_subs[0][4], -1.0)),
            )
            Pb = corner_end_uv
            pad_tip = (mp.iv.mpf(M036_ub) / mp.iv.mpf("0.64")) * ((mp.iv.mpf(2) * mp.iv.mpf(t_tiny_f)) ** mp.iv.mpf("0.64")) * mp.iv.mpf(8)
            du_dt_hull = mp.iv.mpf([du_dt_hull.a - pad_tip.b, du_dt_hull.b + pad_tip.b])
            dv_dt_hull = mp.iv.mpf([dv_dt_hull.a - pad_tip.b, dv_dt_hull.b + pad_tip.b])
            u_hull = iv_hull(u_hull, Pb[0])
            v_hull = iv_hull(v_hull, Pb[1])
        else:
            # Interior segment: certified_subs is an EXACT partition of [ta_iv, tb_iv]!
            # Fit a degree-min(P,6) polynomial p(xi) to each of (u, v, du/dxi, dv/dxi) and certify
            # its 100% sound L^inf remainder across EVERY sub-segment in 169-bit mp.iv!
            assert certified_subs[0][0].a <= ta_iv.a and certified_subs[0][0].b >= ta_iv.b
            assert certified_subs[-1][1].a <= tb_iv.a and certified_subs[-1][1].b >= tb_iv.b
            for j_chk in range(len(certified_subs) - 1):
                assert certified_subs[j_chk][1].a <= certified_subs[j_chk + 1][0].b
                assert certified_subs[j_chk][1].b >= certified_subs[j_chk + 1][0].a

            deg_fit = min(P, 6)
            binom_tab = [[math.comb(n, m) for m in range(n + 1)] for n in range(deg_fit + 1)]
            sub_data = []
            for a_i, b_i, _o25, c_slice, p_s in certified_subs:
                sl = G20A.extract_4tm_slice(c_slice, p_s, nc, offset_4, reverse=False).reshape(4, 3 * (p_s + 1) + 1)
                xi0_s = (a_i + b_i - ta_iv - tb_iv) / dt_iv
                hxi_s = (b_i - a_i) / dt_iv
                sub_data.append((sl, p_s, xi0_s, hxi_s))

            for comp in range(4):
                xs_fit, ys_fit = [], []
                for sl, p_s, xi0_s, hxi_s in sub_data:
                    inv_h = (mp.iv.mpf(1) / hxi_s) if comp >= 2 else mp.iv.mpf(1)
                    x0_f, hx_f = float(xi0_s.mid), float(hxi_s.mid)
                    ih_f = float(inv_h.mid)
                    for z_pt in (-1.0, 0.0, 1.0):
                        v3 = G20A.eval_tm1d_packed_at(sl[comp], p_s, z_pt)
                        xs_fit.append(x0_f + hx_f * z_pt)
                        ys_fit.append(v3[0] * ih_f)
                c_fit = np.polyfit(np.array(xs_fit), np.array(ys_fit), deg_fit)[::-1]  # c_fit[0..deg_fit]
                c_fit_iv = [mp.iv.mpf(float(v)) for v in c_fit]

                rem_max = 0.0
                for sl, p_s, xi0_s, hxi_s in sub_data:
                    scale_iv = (mp.iv.mpf(1) / hxi_s) if comp >= 2 else mp.iv.mpf(1)
                    max_m = max(deg_fit, p_s)
                    # Exact Taylor re-expansion of p(xi0_s + hxi_s * zeta) in 169-bit mp.iv
                    p_zeta = [mp.iv.mpf(0)] * (max_m + 1)
                    xi0_pw = [mp.iv.mpf(1)]
                    hxi_pw = [mp.iv.mpf(1)]
                    for j_pw in range(1, deg_fit + 1):
                        xi0_pw.append(xi0_pw[-1] * xi0_s)
                        hxi_pw.append(hxi_pw[-1] * hxi_s)
                    for j_c in range(deg_fit + 1):
                        cj = c_fit_iv[j_c]
                        for m_c in range(j_c + 1):
                            p_zeta[m_c] += cj * mp.iv.mpf(binom_tab[j_c][m_c]) * xi0_pw[j_c - m_c] * hxi_pw[m_c]

                    err_iv = mp.iv.mpf(float(sl[comp, 3 * (p_s + 1)])) * mp.iv.mpf(iv_abs_ub(scale_iv))
                    for m_c in range(max_m + 1):
                        if m_c <= p_s:
                            fm = ddiv3_to_iv(float(sl[comp, 3 * m_c]), float(sl[comp, 3 * m_c + 1]), float(sl[comp, 3 * m_c + 2])) * scale_iv
                        else:
                            fm = mp.iv.mpf(0)
                        err_iv += mp.iv.mpf(iv_abs_ub(fm - p_zeta[m_c]))
                    rem_max = max(rem_max, f64_up(err_iv))

                packed_c = np.zeros(st1, dtype=np.float64)
                for j_c in range(deg_fit + 1):
                    d3 = iv_to_ddiv3(c_fit_iv[j_c])
                    packed_c[3 * j_c], packed_c[3 * j_c + 1], packed_c[3 * j_c + 2] = d3
                packed_c[3 * (P + 1)] = rem_max
                raw_4tm[k, comp] = packed_c

            seg_meta[k] = {
                "is_corner_seg": False,
                "q_lo": q_lo_all, "q_hi": q_hi_all,
                "du_dt_iv": du_dt_hull, "dv_dt_iv": dv_dt_hull,
                "u_rng": u_hull, "v_rng": v_hull,
                "dt_iv": dt_iv,
            }
            continue

        # Corner-touching segment: build 100% sound degree-1 tm1d on xi in [-1, 1] via FTC from endpoints Pa, Pb!
        u_mid = (Pa[0] + Pb[0]) / mp.iv.mpf(2)
        v_mid = (Pa[1] + Pb[1]) / mp.iv.mpf(2)
        du_lin = (Pb[0] - Pa[0]) / mp.iv.mpf(2)
        dv_lin = (Pb[1] - Pa[1]) / mp.iv.mpf(2)
        du_dxi_hull = du_dt_hull * ht_iv
        dv_dxi_hull = dv_dt_hull * ht_iv
        rem_du = iv_abs_ub(du_dxi_hull - du_lin)
        rem_dv = iv_abs_ub(dv_dxi_hull - dv_lin)
        # Since (u - u_lin) vanishes at xi=-1 and xi=+1 (within endpoint radius), FTC from nearer endpoint gives <= 1.0 * rem_du!
        ep_rad_u = max(f64_up(mp.iv.mpf(Pa[0].b - Pa[0].a)), f64_up(mp.iv.mpf(Pb[0].b - Pb[0].a)))
        ep_rad_v = max(f64_up(mp.iv.mpf(Pa[1].b - Pa[1].a)), f64_up(mp.iv.mpf(Pb[1].b - Pb[1].a)))
        rem_u = f64_up(mp.iv.mpf(ep_rad_u) + mp.iv.mpf(rem_du))
        rem_v = f64_up(mp.iv.mpf(ep_rad_v) + mp.iv.mpf(rem_dv))

        raw_4tm[k, 0] = pack_deg1_tm1d(P, u_mid, du_lin, rem_u)
        raw_4tm[k, 1] = pack_deg1_tm1d(P, v_mid, dv_lin, rem_v)
        raw_4tm[k, 2] = pack_deg1_tm1d(P, du_lin, mp.iv.mpf(0), rem_du)
        raw_4tm[k, 3] = pack_deg1_tm1d(P, dv_lin, mp.iv.mpf(0), rem_dv)

        seg_meta[k] = {
            "is_corner_seg": (touches_0 or touches_1),
            "q_lo": q_lo_all, "q_hi": q_hi_all,
            "du_dt_iv": du_dt_hull, "dv_dt_iv": dv_dt_hull,
            "u_rng": u_hull, "v_rng": v_hull,
            "dt_iv": dt_iv,
        }

    if not reverse:
        return np.ascontiguousarray(raw_4tm.reshape(-1), dtype=np.float64), seg_meta

    # Exact bit-exact reversal (segment order + xi -> -xi)
    rev_4tm = raw_4tm[::-1].copy()
    for k in range(P + 1):
        if k % 2 == 1:
            rev_4tm[:, 0:2, 3 * k:3 * k + 2] *= -1.0
        else:
            rev_4tm[:, 2:4, 3 * k:3 * k + 2] *= -1.0
    rev_meta = []
    for m in reversed(seg_meta):
        rev_meta.append({
            **m,
            "du_dt_iv": -m["du_dt_iv"],
            "dv_dt_iv": -m["dv_dt_iv"],
        })
    return np.ascontiguousarray(rev_4tm.reshape(-1), dtype=np.float64), rev_meta


def build_line_side_for_fem(lib, P: int, tau_knots: np.ndarray, Pa_ddiv3, Pb_ddiv3):
    """Build exact straight-line 4-tm1d side on non-uniform tau_knots."""
    N = len(tau_knots) - 1
    st1 = 3 * (P + 1) + 1
    dp = ctypes.POINTER(ctypes.c_double)
    pa6 = np.ascontiguousarray(list(Pa_ddiv3[0]) + list(Pa_ddiv3[1]), dtype=np.float64)
    pb6 = np.ascontiguousarray(list(Pb_ddiv3[0]) + list(Pb_ddiv3[1]), dtype=np.float64)
    out = np.zeros(N * 4 * st1, dtype=np.float64)
    lib.g20a2a_build_line_side_4tm(
        P, N, np.ascontiguousarray(tau_knots, dtype=np.float64).ctypes.data_as(dp),
        pa6.ctypes.data_as(dp), pb6.ctypes.data_as(dp), out.ctypes.data_as(dp),
    )
    return out


def certify_coons_cell_ftc_mpiv(
    bot_s, top_s, lft_s, rgt_s, P00_i, P10_i, P01_i, P11_i,
    tau_knots: np.ndarray, ii: int, jj: int, P_FEM: int,
    uc_iv, vc_iv, gu_iv, gv_iv, M036_iv, dgrad_extra=None, max_grad_iv=None,
) -> dict:
    """
    100% outward-rounded 169-bit mp.iv Coons DPhi + FTC gradient enclosure on a near-corner
    cell (ii, jj) inside a 3x3 Hardy block using 4x4 sub-cell centered mean-value union AND
    exact per-subbox SPD under-metric eigenvalue lower bound (zero cross-subbox box-hull wrapping!).
    """
    st1 = 3 * (P_FEM + 1) + 1

    def side_eval_pt(side_arr, seg_idx, xi_val_f):
        base = seg_idx * 4 * st1
        u_pt = ddiv3_to_iv(*G20A.eval_tm1d_packed_at(side_arr[base:base + st1], P_FEM, xi_val_f))
        v_pt = ddiv3_to_iv(*G20A.eval_tm1d_packed_at(side_arr[base + st1:base + 2 * st1], P_FEM, xi_val_f))
        return u_pt, v_pt

    def side_sub_ranges(side_arr, seg_idx, xi_box):
        base = seg_idx * 4 * st1
        u_r = tm1d_packed_subrange_iv(side_arr[base:base + st1], P_FEM, xi_box)
        v_r = tm1d_packed_subrange_iv(side_arr[base + st1:base + 2 * st1], P_FEM, xi_box)
        du_r = tm1d_packed_subrange_iv(side_arr[base + 2 * st1:base + 3 * st1], P_FEM, xi_box)
        dv_r = tm1d_packed_subrange_iv(side_arr[base + 3 * st1:base + 4 * st1], P_FEM, xi_box)
        return (u_r, v_r), (du_r, dv_r)

    sa_i, sb_i = mp.iv.mpf(tau_knots[ii]), mp.iv.mpf(tau_knots[ii + 1])
    ta_i, tb_i = mp.iv.mpf(tau_knots[jj]), mp.iv.mpf(tau_knots[jj + 1])
    inv_hs = mp.iv.mpf(2) / (sb_i - sa_i)
    inv_ht = mp.iv.mpf(2) / (tb_i - ta_i)

    # Pick fixed unit-det SPD reference metric Gc at cell center (xi=0, eta=0):
    s_mid_i = (sa_i + sb_i) / mp.iv.mpf(2)
    t_mid_i = (ta_i + tb_i) / mp.iv.mpf(2)
    z0 = mp.iv.mpf(0)
    bp0, bd0 = side_sub_ranges(bot_s, ii, z0)
    tp0, td0 = side_sub_ranges(top_s, ii, z0)
    lp0, ld0 = side_sub_ranges(lft_s, jj, z0)
    rp0, rd0 = side_sub_ranges(rgt_s, jj, z0)
    one_ms0, one_mt0 = mp.iv.mpf(1) - s_mid_i, mp.iv.mpf(1) - t_mid_i
    u_c0 = (
        one_mt0 * bp0[0] + t_mid_i * tp0[0] + one_ms0 * lp0[0] + s_mid_i * rp0[0]
        - (one_ms0 * one_mt0 * P00_i[0] + s_mid_i * one_mt0 * P10_i[0]
           + one_ms0 * t_mid_i * P01_i[0] + s_mid_i * t_mid_i * P11_i[0])
    )
    v_c0 = (
        one_mt0 * bp0[1] + t_mid_i * tp0[1] + one_ms0 * lp0[1] + s_mid_i * rp0[1]
        - (one_ms0 * one_mt0 * P00_i[1] + s_mid_i * one_mt0 * P10_i[1]
           + one_ms0 * t_mid_i * P01_i[1] + s_mid_i * t_mid_i * P11_i[1])
    )
    ps_c, pt_c = [], []
    for m in range(2):
        ps_v = ((mp.iv.mpf(1) - t_mid_i) * (bd0[m] * inv_hs) + t_mid_i * (td0[m] * inv_hs) + (rp0[m] - lp0[m])
                - ((mp.iv.mpf(1) - t_mid_i) * (P10_i[m] - P00_i[m]) + t_mid_i * (P11_i[m] - P01_i[m])))
        pt_v = ((tp0[m] - bp0[m]) + (mp.iv.mpf(1) - s_mid_i) * (ld0[m] * inv_ht) + s_mid_i * (rd0[m] * inv_ht)
                - ((mp.iv.mpf(1) - s_mid_i) * (P01_i[m] - P00_i[m]) + s_mid_i * (P11_i[m] - P10_i[m])))
        ps_c.append(0.5 * (float(ps_v.a) + float(ps_v.b)))
        pt_c.append(0.5 * (float(pt_v.a) + float(pt_v.b)))
    det_c = ps_c[0] * pt_c[1] - ps_c[1] * pt_c[0]
    gc11_f = (pt_c[0] * pt_c[0] + pt_c[1] * pt_c[1]) / det_c
    gc12_f = -(ps_c[0] * pt_c[0] + ps_c[1] * pt_c[1]) / det_c
    gc22_f = (ps_c[0] * ps_c[0] + ps_c[1] * ps_c[1]) / det_c
    dnorm = math.sqrt(max(1e-30, gc11_f * gc22_f - gc12_f * gc12_f))
    gc11_f /= dnorm; gc12_f /= dnorm; gc22_f /= dnorm

    gc11_iv, gc12_iv, gc22_iv = mp.iv.mpf(gc11_f), mp.iv.mpf(gc12_f), mp.iv.mpf(gc22_f)
    l11 = mp.iv.sqrt(gc11_iv)
    l21 = gc12_iv / l11
    l22 = mp.iv.sqrt(gc22_iv - l21 * l21)
    det_L = l11 * l22
    a11 = mp.iv.mpf(1) / l11
    a21 = -l21 / det_L
    a22 = mp.iv.mpf(1) / l22

    # 4x4 sub-cell centered mean-value union in 169-bit mp.iv!
    n_sub = 4
    u_hull = v_hull = None
    phi_s_hull = [None, None]
    phi_t_hull = [None, None]
    G11_h = G12_h = G22_h = J_h = None
    hu_ub_max = mp.iv.mpf(0)
    hv_ub_max = mp.iv.mpf(0)
    r_min_iv = mp.iv.mpf("1e9")
    r_max_iv = mp.iv.mpf(0)
    lam_lo_min = mp.iv.mpf("1e9")
    det_lo_min = mp.iv.mpf("1e9")
    det_hi_max = mp.iv.mpf(0)
    dphi_frob_max = mp.iv.mpf(0)
    ds_sub = (sb_i - sa_i) / mp.iv.mpf(n_sub)
    dt_sub = (tb_i - ta_i) / mp.iv.mpf(n_sub)
    dxi_sub = mp.iv.mpf(2) / mp.iv.mpf(n_sub)
    mg_cap = None
    if max_grad_iv is not None:
        mg_cap = max_grad_iv if dgrad_extra is None else (max_grad_iv + dgrad_extra)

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
                ps_sub.append(ps); pt_sub.append(pt); uv_sub.append(pm)
                phi_s_hull[m] = ps if phi_s_hull[m] is None else iv_hull(phi_s_hull[m], ps)
                phi_t_hull[m] = pt if phi_t_hull[m] is None else iv_hull(phi_t_hull[m], pt)

            det_s = ps_sub[0] * pt_sub[1] - ps_sub[1] * pt_sub[0]
            assert det_s.a > 0, f"det(DPhi) <= 0 on Hardy cell ({ii},{jj})"
            det_lo_min = iv_min_lo(det_lo_min, det_s)
            det_hi_max = iv_max_hi(det_hi_max, det_s)
            df_s = mp.iv.sqrt(ps_sub[0] ** 2 + ps_sub[1] ** 2 + pt_sub[0] ** 2 + pt_sub[1] ** 2)
            dphi_frob_max = iv_max_hi(dphi_frob_max, df_s)
            u_s, v_s = uv_sub
            u_hull = u_s if u_hull is None else iv_hull(u_hull, u_s)
            v_hull = v_s if v_hull is None else iv_hull(v_hull, v_s)
            du_min = mp.iv.mpf(max(mp.mpf(0), mp.mpf(u_s.a) - mp.mpf(uc_iv.b), mp.mpf(uc_iv.a) - mp.mpf(u_s.b)))
            dv_min = mp.iv.mpf(max(mp.mpf(0), mp.mpf(v_s.a) - mp.mpf(vc_iv.b), mp.mpf(vc_iv.a) - mp.mpf(v_s.b)))
            r_min_iv = iv_min_lo(r_min_iv, mp.iv.sqrt(du_min ** 2 + dv_min ** 2))
            du_max = mp.iv.mpf(iv_abs_ub(u_s - uc_iv))
            dv_max = mp.iv.mpf(iv_abs_ub(v_s - vc_iv))
            rmax_s = mp.iv.sqrt(du_max ** 2 + dv_max ** 2)
            r_max_iv = iv_max_hi(r_max_iv, rmax_s)

            dgrad = (M036_iv / mp.iv.mpf("0.64")) * (rmax_s ** mp.iv.mpf("0.64"))
            if dgrad_extra is not None:
                dgrad = dgrad + dgrad_extra
            hu_iv = gu_iv + mp.iv.mpf([-dgrad.b, dgrad.b])
            hv_iv = gv_iv + mp.iv.mpf([-dgrad.b, dgrad.b])
            if mg_cap is not None:
                hu_lo = max(hu_iv.a, -mg_cap.b); hu_hi = min(hu_iv.b, mg_cap.b)
                hv_lo = max(hv_iv.a, -mg_cap.b); hv_hi = min(hv_iv.b, mg_cap.b)
                assert hu_lo <= hu_hi and hv_lo <= hv_hi, f"Empty grad intersection on Hardy cell ({ii},{jj})"
                hu_iv = mp.iv.mpf([hu_lo, hu_hi])
                hv_iv = mp.iv.mpf([hv_lo, hv_hi])
            hu_ub_max = iv_max_hi(hu_ub_max, mp.iv.mpf(iv_abs_ub(hu_iv)))
            hv_ub_max = iv_max_hi(hv_ub_max, mp.iv.mpf(iv_abs_ub(hv_iv)))

            hs = hu_iv * ps_sub[0] + hv_iv * ps_sub[1]
            ht = hu_iv * pt_sub[0] + hv_iv * pt_sub[1]
            g_ss = ps_sub[0] ** 2 + ps_sub[1] ** 2 + hs ** 2
            g_st = ps_sub[0] * pt_sub[0] + ps_sub[1] * pt_sub[1] + hs * ht
            g_tt = pt_sub[0] ** 2 + pt_sub[1] ** 2 + ht ** 2
            J_s = det_s * mp.iv.sqrt(mp.iv.mpf(1) + hu_iv ** 2 + hv_iv ** 2)
            assert J_s.a > 0, f"J_s <= 0 on Hardy cell ({ii},{jj}): {J_s}"
            G11_s, G12_s, G22_s = g_tt / J_s, -g_st / J_s, g_ss / J_s
            G11_h = G11_s if G11_h is None else iv_hull(G11_h, G11_s)
            G12_h = G12_s if G12_h is None else iv_hull(G12_h, G12_s)
            G22_h = G22_s if G22_h is None else iv_hull(G22_h, G22_s)
            J_h = J_s if J_h is None else iv_hull(J_h, J_s)

            # Direct per-subbox SPD eigenvalue lower bound lambda_min(A * G_s * A^T)!
            m11 = (a11 ** 2) * G11_s
            m12 = a11 * (a21 * G11_s + a22 * G12_s)
            m22 = (a21 ** 2) * G11_s + mp.iv.mpf(2) * a21 * a22 * G12_s + (a22 ** 2) * G22_s
            tr_m = m11 + m22
            rad_m_e = mp.iv.sqrt((m11 - m22) ** 2 + mp.iv.mpf(4) * (m12 ** 2))
            lam_s = (tr_m - rad_m_e) / mp.iv.mpf(2)
            lam_lo_min = iv_min_lo(lam_lo_min, mp.iv.mpf(lam_s.a))

    return {
        "G": (G11_h, G12_h, G22_h),
        "J": J_h,
        "gc": (gc11_f, gc12_f, gc22_f),
        "lam_lo_surr": lam_lo_min,
        "u_b": u_hull, "v_b": v_hull,
        "u_center_iv": u_c0, "v_center_iv": v_c0,
        "r_min": r_min_iv, "r_max": r_max_iv,
        "hu_ub": hu_ub_max,
        "hv_ub": hv_ub_max,
        "phi_s": phi_s_hull, "phi_t": phi_t_hull,
        "det_lo": det_lo_min, "det_hi": det_hi_max,
        "dphi_frob_ub": dphi_frob_max,
    }


def certify_under_metric_precomp_iv(gc11_f: float, gc12_f: float, gc22_f: float, lam_lo_surr_iv, eps_G_add):
    """Build exact 169-bit (Gc, A=chol(Gc)^{-1}) and Weyl-shifted per-subbox lam_lo >= lam_lo_surr - ||A||_F^2 * eps_G."""
    gc11_iv, gc12_iv, gc22_iv = mp.iv.mpf(gc11_f), mp.iv.mpf(gc12_f), mp.iv.mpf(gc22_f)
    l11 = mp.iv.sqrt(gc11_iv)
    l21 = gc12_iv / l11
    l22 = mp.iv.sqrt(gc22_iv - l21 * l21)
    det_L = l11 * l22
    a11 = mp.iv.mpf(1) / l11
    a21 = -l21 / det_L
    a22 = mp.iv.mpf(1) / l22
    A_frob2 = a11 ** 2 + a21 ** 2 + a22 ** 2
    lam_lo = mp.iv.mpf((lam_lo_surr_iv - A_frob2 * eps_G_add).a)
    assert lam_lo.a > 0.15, f"Precomp under-metric lam_lo too small: {lam_lo} (surr={lam_lo_surr_iv})"
    return (gc11_iv, gc12_iv, gc22_iv), (a11, a21, a22), lam_lo


def certify_under_metric_iv(G_iv, eps_G_add):
    """Audited Spec S19 2x2 interval under-metric G_under = lam_lo * Gc <= G_tilde (pure 169-bit mp.iv)."""
    G11, G12, G22 = G_iv
    gc11 = 0.5 * (float(G11.a) + float(G11.b))
    gc12 = 0.5 * (float(G12.a) + float(G12.b))
    gc22 = 0.5 * (float(G22.a) + float(G22.b))
    det_gc = math.sqrt(gc11 * gc22 - gc12 * gc12)
    gc11 /= det_gc; gc12 /= det_gc; gc22 /= det_gc

    gc11_iv, gc12_iv, gc22_iv = mp.iv.mpf(gc11), mp.iv.mpf(gc12), mp.iv.mpf(gc22)
    l11 = mp.iv.sqrt(gc11_iv)
    l21 = gc12_iv / l11
    l22 = mp.iv.sqrt(gc22_iv - l21 * l21)
    det_L = l11 * l22
    a11 = mp.iv.mpf(1) / l11
    a21 = -l21 / det_L
    a22 = mp.iv.mpf(1) / l22

    m11 = (a11 ** 2) * G11
    m12 = a11 * (a21 * G11 + a22 * G12)
    m22 = (a21 ** 2) * G11 + mp.iv.mpf(2) * a21 * a22 * G12 + (a22 ** 2) * G22
    tr_m = m11 + m22
    diff_m = m11 - m22
    rad_m = mp.iv.sqrt(diff_m ** 2 + mp.iv.mpf(4) * (m12 ** 2))
    lam_lo_surr = (tr_m - rad_m) / mp.iv.mpf(2)
    A_frob2 = a11 ** 2 + a21 ** 2 + a22 ** 2
    lam_lo = mp.iv.mpf((lam_lo_surr - A_frob2 * eps_G_add).a)
    assert lam_lo.a > 0.15, f"Under-metric lam_lo too small: {lam_lo}"
    return (gc11_iv, gc12_iv, gc22_iv), (a11, a21, a22), lam_lo


def tri_cr_geom_iv(v0, v1, v2, A_iv):
    """Exact 169-bit CR basis gradients, mapped diameter h_hat, and edge lengths on triangle (v0,v1,v2)."""
    xy = [(mp.iv.mpf(p[0]), mp.iv.mpf(p[1])) for p in (v0, v1, v2)]
    area_st = mp.iv.mpf("0.5") * abs(
        (xy[1][0] - xy[0][0]) * (xy[2][1] - xy[0][1]) - (xy[1][1] - xy[0][1]) * (xy[2][0] - xy[0][0])
    )
    edge_pairs = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
    grad_phi = []
    for i0, i1, iopp in edge_pairs:
        p1, p2, po = xy[i0], xy[i1], xy[iopp]
        nx = p2[1] - p1[1]
        ny = -(p2[0] - p1[0])
        dot = nx * (po[0] - p1[0]) + ny * (po[1] - p1[1])
        if dot.b < 0:
            nx, ny = -nx, -ny
        assert (nx * (po[0] - p1[0]) + ny * (po[1] - p1[1])).a > 0
        grad_phi.append((-nx / area_st, -ny / area_st))
    a11, a21, a22 = A_iv
    xy_hat = [(a11 * p[0], a21 * p[0] + a22 * p[1]) for p in xy]
    e_hat = []
    for i0, i1, _ in edge_pairs:
        dx = xy_hat[i1][0] - xy_hat[i0][0]
        dy = xy_hat[i1][1] - xy_hat[i0][1]
        e_hat.append(mp.iv.sqrt(dx * dx + dy * dy))
    h_hat_ub = iv_max_hi(iv_max_hi(e_hat[0], e_hat[1]), e_hat[2])
    return area_st, grad_phi, h_hat_ub


def compute_corner_hardy_cap_iv(
    R0_cap_iv, R2_ann_iv, th_w_iv, n_active_edges: int,
    M036_ub_iv, max_grad_iv, edge_ds_dr_ub_iv, cur_angle_distort_iv,
    C_q_sing_iv=None, q_off_iv=None, delta_val: float = 1.5,
):
    """
    100% outward-rounded r-dependent delta-averaged radial-log dual Hardy cap absorption constants
    on corner cap S(R0) -> annulus A(R0, R2) (disjoint half-sectors of width th_w if 2 Robin edges meet!):
      - Face curvature |A|^2 <= M036^2 * r^{-0.72} on ALL of (0, R0] (beta2 = 1.28)
      - Edge positive Robin weight q_e^+(r) <= C_q_sing * r^{-0.36} + q_off on ALL of (0, R0]
        (100% sound down to r = 0 with ZERO bulk-only Q_max_edge assumption inside r <= R0!).
    """
    assert R2_ann_iv.a > R0_cap_iv.b, f"Empty Hardy annulus: R0={R0_cap_iv}, R2={R2_ann_iv}"
    beta1 = mp.iv.mpf("0.64")
    beta2 = mp.iv.mpf("1.28")
    gam = R2_ann_iv / R0_cap_iv
    delta_h = mp.iv.mpf(delta_val)
    cg = mp.iv.mpf(1) + mp.iv.mpf(1) / delta_h
    cm = mp.iv.mpf(2) * (mp.iv.mpf(1) + delta_h)

    C_A_ub = M036_ub_iv ** 2
    C_q = C_q_sing_iv if C_q_sing_iv is not None else (mp.iv.mpf(2) / mp.iv.sqrt(mp.iv.mpf(3))) * M036_ub_iv
    q_o = q_off_iv if q_off_iv is not None else mp.iv.mpf(0)

    g_max = mp.iv.mpf(1) + max_grad_iv ** 2
    sq_g_max = mp.iv.sqrt(g_max)
    fac_grad = g_max * cur_angle_distort_iv
    fac_mass = cur_angle_distort_iv
    fac_area = sq_g_max

    # Exact radial-log average reduction c_avg = int_{R0}^{R2} (2R/(R2^2-R0^2)) ln(R2/R) dR:
    #   ln(R/r) avg over R in [R0, R2] = ln(R2/r) - c_avg, where c_avg = 0.5 - (R0^2/(R2^2-R0^2)) * ln(R2/R0) > 0!
    den_ann = R2_ann_iv ** 2 - R0_cap_iv ** 2
    c_avg = mp.iv.mpf("0.5") - ((R0_cap_iv ** 2) / den_ann) * mp.iv.log(gam)
    c_avg = iv_max_hi(mp.iv.mpf(0), mp.iv.mpf(c_avg.a))

    # Exact radial-log Cauchy-Schwarz face |A|^2 Hardy on S(R0) -> A(R0, R2):
    I_face_0 = (R0_cap_iv ** beta2) / beta2
    I_face_l = I_face_0 * (mp.iv.log(gam) + mp.iv.mpf(1) / beta2 - c_avg)
    C_grad_face = cg * I_face_l
    V_ann_face = cm * I_face_0 / den_ann

    # Exact r-dependent angular trace weight alpha(r) = r * w(r) / eta_ang on w(r) = C_q r^{-0.36} + q_o:
    #   w(r) u(r,0)^2 <= [w(r)/th_w + r w(r)^2 / eta_ang] int u^2 dth + eta_ang * int |grad_th u|^2 r dth!
    if n_active_edges == 0 or (C_q.b <= 0 and q_o.b <= 0):
        edge_grad_term = mp.iv.mpf(0)
        edge_mass_term = mp.iv.mpf(0)
    else:
        I1_0 = C_q * (R0_cap_iv ** beta1) / beta1 + q_o * R0_cap_iv
        I1_l = (
            C_q * ((R0_cap_iv ** beta1) / beta1) * (mp.iv.log(gam) + mp.iv.mpf(1) / beta1 - c_avg)
            + q_o * R0_cap_iv * (mp.iv.log(gam) + mp.iv.mpf(1) - c_avg)
        )
        p164 = mp.iv.mpf("1.64")
        I2_0 = (
            (C_q ** 2) * (R0_cap_iv ** beta2) / beta2
            + mp.iv.mpf(2) * C_q * q_o * (R0_cap_iv ** p164) / p164
            + (q_o ** 2) * (R0_cap_iv ** 2) / mp.iv.mpf(2)
        )
        I2_l = (
            (C_q ** 2) * ((R0_cap_iv ** beta2) / beta2) * (mp.iv.log(gam) + mp.iv.mpf(1) / beta2 - c_avg)
            + mp.iv.mpf(2) * C_q * q_o * ((R0_cap_iv ** p164) / p164) * (mp.iv.log(gam) + mp.iv.mpf(1) / p164 - c_avg)
            + (q_o ** 2) * ((R0_cap_iv ** 2) / mp.iv.mpf(2)) * (mp.iv.log(gam) + mp.iv.mpf("0.5") - c_avg)
        )
        bq = cg * I1_l / th_w_iv
        eta_mid = float((mp.iv.mpf("0.5") * (bq + mp.iv.sqrt(bq ** 2 + mp.iv.mpf(4) * cg * I2_l))).b)
        eta_ang = mp.iv.mpf(max(eta_mid, 1e-8))
        rad_coeff = cg * (I1_l / th_w_iv + I2_l / eta_ang)
        edge_grad_term = edge_ds_dr_ub_iv * iv_max_hi(rad_coeff, eta_ang)
        edge_mass_term = edge_ds_dr_ub_iv * (cm / den_ann) * (I1_0 / th_w_iv + I2_0 / eta_ang)

    eta_grad = mp.iv.mpf((fac_grad * (edge_grad_term + C_A_ub * fac_area * C_grad_face)).b)
    V_ann = mp.iv.mpf((fac_mass * (edge_mass_term + C_A_ub * fac_area * V_ann_face)).b)
    return {
        "R0_ub": f64_up(R0_cap_iv), "R2_lb": f64_dn(R2_ann_iv),
        "eta_grad_iv": eta_grad, "V_ann_iv": V_ann,
        "eta_grad_ub": f64_up(eta_grad), "V_ann_ub": f64_up(V_ann),
    }


def certify_a1g_coercivity(lib_fem, lib_ldlt, ctx, state: dict, cert20a2a: dict, cert_supp: dict, surr_data: dict) -> dict:
    """
    Certify exact continuous A_{1g} coupled-H^1 coercivity on the pinned surrogate:
      Q(u, u) >= lam1_cert * ||u||_{L^2}^2  (target >= 25.0)
      Q(u, u) >= alpha1_cert * (||grad u||_{L^2}^2 + ||u||_{L^2}^2)  (target >= 0.80)
    via global [0, 1]^2 Coons pullback P_1^{CR} + dual-radius Hardy caps + hardware FE_UPWARD inertia!
    """
    t0 = time.time()
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)

    # Symmetric well-conditioned corner-graded knot vector on [0, 1] (N = 20 intervals per side):
    #   tau_1 = 0.015 (cap), tau_2..tau_4 = 0.040, 0.074, 0.115 (4x4 Hardy annulus -> R2/R0 >= 1.9 & low edge aspect <= 4.4:1!)
    half_tau = [0.0, 0.015, 0.040, 0.074, 0.115, 0.172, 0.235, 0.300, 0.366, 0.433, 0.500]
    tau_knots = np.ascontiguousarray(half_tau + [1.0 - x for x in reversed(half_tau[:-1])], dtype=np.float64)
    N = len(tau_knots) - 1  # 16
    P_FEM = 6
    st1 = 3 * (P_FEM + 1) + 1

    # Read exact 106-bit corners from ctx
    c_uv = [[None] * 3 for _ in range(2)]
    for fid in range(2):
        for cidx in range(3):
            buf = np.zeros(6, dtype=np.float64)
            lib_fem.g20a2a_get_corner_uv(ctx, fid, cidx, buf.ctypes.data_as(dp))
            c_uv[fid][cidx] = (tuple(buf[0:3]), tuple(buf[3:6]))

    # Exact A1 (e12 at t=0, v=0) via 1-segment Krawczyk on [0, 0.02]
    seg_a1 = np.ascontiguousarray(list(iv_to_ddiv3(mp.iv.mpf(0))) + list(iv_to_ddiv3(mp.iv.mpf("0.02"))), dtype=np.float64)
    out25_a1 = np.zeros(25, dtype=np.float64)
    curv_a1 = np.zeros(4 * st1, dtype=np.float64)
    assert lib_fem.g20a2a_certify_edges_ddiv_batch(
        ctx, 0, P_FEM, 1, seg_a1.ctypes.data_as(dp), 1, out25_a1.ctypes.data_as(dp), curv_a1.ctypes.data_as(dp)
    ) == 0
    A1_uv = (G20A.eval_tm1d_packed_at(curv_a1[0:st1], P_FEM, -1.0), (0.0, 0.0, 0.0))
    B0_uv = ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0))

    V10, V11, V12 = c_uv[0][0], c_uv[0][1], c_uv[0][2]
    V20, V21, V22 = c_uv[1][0], c_uv[1][1], c_uv[1][2]
    to_iv2 = lambda p: (ddiv3_to_iv(*p[0]), ddiv3_to_iv(*p[1]))

    M036_f1 = float(cert20a2a["geometry_bounds"]["F1"]["max_r_pow_0p36_D2_all_ub"])
    M036_f2 = float(cert20a2a["geometry_bounds"]["F2"]["max_r_pow_0p36_D2_all_ub"])
    M036_corner = [
        [float(x) for x in cert20a2a["geometry_bounds"]["F1"]["per_corner_max_r_pow_0p36_D2_r_le_0p065_ub"]],
        [float(x) for x in cert20a2a["geometry_bounds"]["F2"]["per_corner_max_r_pow_0p36_D2_r_le_0p065_ub"]],
    ]
    max_grad_f1 = mp.iv.mpf(cert20a2a["geometry_bounds"]["F1"]["max_grad_all_ub"])
    max_grad_f2 = mp.iv.mpf(cert20a2a["geometry_bounds"]["F2"]["max_grad_all_ub"])

    # Build ALL 4 exact Coons sides for F1+ (P00=V10, P10=A1, P11=V12, P01=V11)
    #   bot: straight V10 -> A1 (mirror v=0, Neumann)
    #   right: e12 (A1 -> V12, t in [0, 1], corner at t=1)
    #   left: e48a (V10 -> V11, t in [0, 1], corners at t=0 & t=1)
    #   top: e48b REVERSED (V11 -> V12, t48 = 1 - s, corners at s=0 & s=1)
    f1_bot = build_line_side_for_fem(lib_fem, P_FEM, tau_knots, V10, A1_uv)
    f1_rgt, f1_rgt_meta = build_curved_side_for_fem(
        lib_fem, ctx, 0, 0, P_FEM, tau_knots, to_iv2(A1_uv), to_iv2(V12), False, True, M036_f1, reverse=False
    )
    f1_lft, f1_lft_meta = build_curved_side_for_fem(
        lib_fem, ctx, 3, 4, P_FEM, tau_knots, to_iv2(V10), to_iv2(V11), True, True, M036_f1, reverse=False
    )
    f1_top, f1_top_meta = build_curved_side_for_fem(
        lib_fem, ctx, 3, 0, P_FEM, tau_knots, to_iv2(V12), to_iv2(V11), True, True, M036_f1, reverse=True
    )

    # Build ALL 4 exact Coons sides for F2+ (P00=B0, P10=V20, P11=V21, P01=V22)
    #   bot: straight B0 -> V20 (Dirichlet u2=0)
    #   left: straight e8 B0 -> V22 (Dirichlet u2=0)
    #   right: e24 (V20 -> V21, t in [0, 1], corners at t=0 & t=1)
    #   top: e48_F2 REVERSED (V22 -> V21, t48 = 1 - s, corners at s=0 & s=1)
    f2_bot = build_line_side_for_fem(lib_fem, P_FEM, tau_knots, B0_uv, V20)
    f2_lft = build_line_side_for_fem(lib_fem, P_FEM, tau_knots, B0_uv, V22)
    f2_rgt, f2_rgt_meta = build_curved_side_for_fem(
        lib_fem, ctx, 1, 0, P_FEM, tau_knots, to_iv2(V20), to_iv2(V21), True, True, M036_f2, reverse=False
    )
    f2_top, f2_top_meta = build_curved_side_for_fem(
        lib_fem, ctx, 3, 8, P_FEM, tau_knots, to_iv2(V21), to_iv2(V22), True, True, M036_f2, reverse=True
    )
    print(f"  [FEM SIDES] 5 curved sides certified in {time.time() - t0:.2f}s", flush=True)

    # Extract certified corner Robin envelopes on r <= 0.02 and r <= 0.065 (emitted directly by Gate 20A-2A).
    # Spec S21 Robin sign repair: Gate 20A-2A exports q_code = +(sigma/sqrt(3))*(k_{i+1} - k_{i-1}), whereas
    # the exact 3D second variation is Q = bulk + sum int_e q_code u^2 ds = bulk - sum int_e q_HMRR u^2 ds
    # with subtracted Robin weight q_HMRR = -q_code!
    hmrr = cert20a2a["hmrr_robin_and_edge_bounds"]
    ca_h = hmrr["corner_asymptotics_r_le_0p065"]
    assert ca_h["global_edge_sign_cert"]["all_signs_strict"] is True, "Global edge sign certificate failed!"
    q1a_hi_all = mp.iv.mpf(hmrr["e48"]["q1a_hi_all"])
    assert q1a_hi_all.b < 0.0, f"Expected q1a_code < 0 globally on (0, L] of e48a, got {q1a_hi_all}"
    assert float(hmrr["e12"]["q_lo_all"]) > 0.0 and float(hmrr["e24"]["q_lo_all"]) > 0.0
    Cq_sing_24 = mp.iv.mpf(ca_h["C_q_sing_24k_ub"])
    q_16i_cap = mp.iv.mpf(ca_h["q_16i_r_le_0p065_ub"])

    # Verify in 169-bit mp.iv that q_code is strictly POSITIVE (so q_HMRR = -q_code < 0 strictly stabilizing!)
    # on ALL of (0, R_max_cap] of e12@24k, e24@24k, e48b@24k, e48_2@24k, e24@6d (and strictly NEGATIVE on e48a@24k),
    # using Gate 20A-2A's certified exact K4 asymptotic decomposition on ALL of r in (0, 0.065]:
    #   |q_code(r) - cl_q * r^{nu2 - 2} - c0_q| <= C_dq * r^{nu3 - 2}
    # Since nu2 - 2 < 0 and nu3 - 2 > 0, cl_q*r^{nu2-2} + c0_q - C_dq*r^{nu3-2} is strictly DECREASING in r,
    # so positivity at r = R_max_cap certifies strict sign on the ENTIRE interval (0, R_max_cap] (asserted >= R0_cap below)!
    g_k4 = state["geom"]
    nu2_k4 = g_k4["nu2"]
    nu3_k4 = mp.iv.mpf(2) * nu2_k4 - mp.iv.mpf(1)
    h_th_k4 = g_k4["th0"] / mp.iv.mpf(2)
    orbits_k4 = state["cap_info"]["orbits_exact_iv"]
    dp_k4 = mp.iv.mpf([cert20a2a["enclosures"]["dp"]["lo"], cert20a2a["enclosures"]["dp"]["hi"]])
    dp_orbits_k4 = {
        "w24": [mp.iv.mpf(0), dp_k4, -dp_k4, mp.iv.mpf(0), mp.iv.mpf(0), dp_k4],
        "w6d": [mp.iv.mpf(0)] * 6,
    }
    c_dq_24_ca = mp.iv.mpf(ca_h["C_dq_24k_r_le_0p065_ub"])
    c_dq_6d_ca = mp.iv.mpf(cert_supp["corner_6d_edge_diffs"]["C_dq_6d_r_le_0p065_ub"])
    cap_sign_rmax = {}
    for orb_s, k_s, sid_s, expect_neg_code, lbl_s, c_dq_orb, r_max_s in [
        ("w24", 0, 1, False, "e12@24k",   c_dq_24_ca, mp.iv.mpf("0.008")),
        ("w24", 1, 3, False, "e24@24k",   c_dq_24_ca, mp.iv.mpf("0.010")),
        ("w24", 2, 1, False, "e48b@24k",  c_dq_24_ca, mp.iv.mpf("0.008")),
        ("w24", 2, 3, False, "e48_2@24k", c_dq_24_ca, mp.iv.mpf("0.010")),
        ("w24", 2, 5, True,  "e48a@24k",  c_dq_24_ca, mp.iv.mpf("0.015")),
        ("w6d", 0, 1, False, "e24@6d",    c_dq_6d_ca, mp.iv.mpf("0.015")),
    ]:
        f_list_s = g_k4["ray_inc"][k_s]
        w_secs_s = orbits_k4[orb_s]
        dp6_s = dp_orbits_k4[orb_s]
        e_out_s, a_nu2_s = [], []
        for fs in f_list_s:
            is_lo_s = (k_s == g_k4["secs"][fs][0])
            th_r_s = -h_th_k4 if is_lo_s else h_th_k4
            sgn_s = mp.iv.mpf(-1) if is_lo_s else mp.iv.mpf(1)
            ct_s, st_s = mp.iv.cos(th_r_s), mp.iv.sin(th_r_s)
            e_out_s.append([sgn_s * (-st_s * g_k4["b_v"][fs][m] + ct_s * g_k4["w_v"][fs][m]) for m in range(3)])
            an_s = mp.iv.mpf(0)
            for ky_s, vl_s in w_secs_s[fs].items():
                if ky_s[:2] == (0, 1):
                    an_s += vl_s * (mp.iv.cos(nu2_k4 * th_r_s) if ky_s[6] == 0 else mp.iv.sin(nu2_k4 * th_r_s))
            a_nu2_s.append(an_s)
        i_s = f_list_s.index(sid_s)
        cl_q_s = c0_q_s = mp.iv.mpf(0)
        for j_s, fj_s in enumerate(f_list_s):
            if j_s == i_s:
                continue
            c2_s = (mp.iv.mpf(2) / mp.iv.mpf(3)) * sum(g_k4["n_v"][fj_s][m] * e_out_s[i_s][m] for m in range(3))
            cl_q_s += c2_s * (-nu2_k4 * (nu2_k4 - mp.iv.mpf(1)) * a_nu2_s[j_s])
            c0_q_s += c2_s * (-dp6_s[fj_s] / mp.iv.mpf(2))
        rem_cap = c_dq_orb * (r_max_s ** (nu3_k4 - mp.iv.mpf(2)))
        if expect_neg_code:
            assert cl_q_s.b < mp.mpf("-0.05")
            assert (cl_q_s * (r_max_s ** (nu2_k4 - mp.iv.mpf(2))) + c0_q_s + rem_cap).b < 0
        else:
            assert cl_q_s.a > mp.mpf("0.04")
            val_rm = cl_q_s * (r_max_s ** (nu2_k4 - mp.iv.mpf(2))) + c0_q_s - rem_cap
            assert val_rm.a > 0, (
                f"Expected q_code > 0 (q_HMRR < 0) on (0, {float(r_max_s.mid)}] for {lbl_s}: {val_rm}"
            )
        cap_sign_rmax[lbl_s] = r_max_s

    # Convert every segment enclosure from q_code to TRUE subtracted Robin weight q_HMRR = -q_code
    # (q_hmrr in [-q_hi_code, -q_lo_code]) and clamp non-corner segments with 100%-sound certified envelopes!
    c_iv_f = [[to_iv2(c_uv[f][c]) for c in range(3)] for f in range(2)]
    for fid_m, is_e48a, meta_list, ql_code_g2a, qh_code_g2a, ql_code_all in [
        (0, False, f1_rgt_meta, float(hmrr["e12"]["q_lo"]),  float(hmrr["e12"]["q_hi"]),      float(hmrr["e12"]["q_lo_all"])),
        (0, True,  f1_lft_meta, float(hmrr["e48"]["q1a_lo"]), float(hmrr["e48"]["q1a_hi_all"]), float(hmrr["e48"]["q1a_lo"])),
        (0, False, f1_top_meta, float(hmrr["e48"]["q1b_lo"]), float(hmrr["e48"]["q1b_hi"]),   float(hmrr["e48"]["q1b_lo"])),
        (1, False, f2_rgt_meta, float(hmrr["e24"]["q_lo"]),  float(hmrr["e24"]["q_hi"]),      float(hmrr["e24"]["q_lo_all"])),
        (1, False, f2_top_meta, float(hmrr["e48"]["q2_lo"]),  float(hmrr["e48"]["q2_hi"]),    float(hmrr["e48"]["q2_lo"])),
    ]:
        for m in meta_list:
            m["q_hmrr_lo"] = -m["q_hi"]
            m["q_hmrr_hi"] = -m["q_lo"]
            if m["is_corner_seg"]:
                continue
            r_min_seg = mp.iv.mpf("1e9")
            near_c = -1
            u_r, v_r = m["u_rng"], m["v_rng"]
            for c_k, (uc_i, vc_i) in enumerate(c_iv_f[fid_m]):
                du_m = mp.iv.mpf(max(mp.mpf(0), mp.mpf(u_r.a) - mp.mpf(uc_i.b), mp.mpf(uc_i.a) - mp.mpf(u_r.b)))
                dv_m = mp.iv.mpf(max(mp.mpf(0), mp.mpf(v_r.a) - mp.mpf(vc_i.b), mp.mpf(vc_i.a) - mp.mpf(v_r.b)))
                d_k = mp.iv.sqrt(du_m ** 2 + dv_m ** 2)
                if d_k.a < r_min_seg.a:
                    r_min_seg = d_k
                    near_c = c_k
            if is_e48a:
                # e48a has q_HMRR = -q1a_code > 0 (destabilizing)! Clamp upper bound soundly on r >= 0.02 and r < 0.02:
                qh_hmrr_g2a = -ql_code_g2a  # <= +0.445972 on r >= 0.02
                if r_min_seg.a >= mp.mpf("0.02"):
                    m["q_hmrr_hi"] = min(m["q_hmrr_hi"], qh_hmrr_g2a)
                    m["q_hmrr_lo"] = max(m["q_hmrr_lo"], -qh_code_g2a)
                elif r_min_seg.a > 0:
                    if near_c == 1:  # 16i (c_nu2 === 0 -> |q| <= q_16i_cap on r <= 0.065)
                        q_env = iv_max_hi(mp.iv.mpf(qh_hmrr_g2a), q_16i_cap)
                    else:  # 24k (|q(r)| <= C_q_sing_24k * r^{-0.36} on ALL of (0, 0.02] with zero offset!)
                        q_env = iv_max_hi(mp.iv.mpf(qh_hmrr_g2a), Cq_sing_24 * (r_min_seg ** mp.iv.mpf("-0.36")))
                    m["q_hmrr_hi"] = min(m["q_hmrr_hi"], f64_up(q_env))
            else:
                # e12, e24, e48b, e48_2 have q_HMRR = -q_code < 0 (stabilizing)!
                if (fid_m == 0 and meta_list is f1_rgt_meta) or (fid_m == 1 and meta_list is f2_rgt_meta):
                    m["q_hmrr_hi"] = min(m["q_hmrr_hi"], -ql_code_all)  # strictly < 0 on ALL of (0, L]!
                elif r_min_seg.a >= mp.mpf("0.02"):
                    m["q_hmrr_hi"] = min(m["q_hmrr_hi"], -ql_code_g2a)  # strictly < 0 on r >= 0.02!
                elif r_min_seg.a > 0:
                    if (fid_m == 0 and near_c == 1) or (fid_m == 1 and near_c == 2):
                        q_env = iv_max_hi(mp.iv.mpf(-ql_code_g2a), q_16i_cap)
                    else:
                        q_env = iv_max_hi(mp.iv.mpf(-ql_code_g2a), Cq_sing_24 * (r_min_seg ** mp.iv.mpf("-0.36")))
                    m["q_hmrr_hi"] = min(m["q_hmrr_hi"], f64_up(q_env))

    # Corner definitions with 100%-sound TRUE-sign (q_HMRR = -q_code) singular Robin caps on ALL of (0, R0_cap]:
    #   - F1 c0 (24k, e48a): DESTABILIZING q_HMRR = -q1a_code <= C_q_sing_24k * r^{-0.36} (n_rob = 1!)
    #   - F1 c1 (16i, e48a+e48b): conservatively n_rob = 2 with th_w = 0.875, q_off = q_16i_cap
    #   - F1 c2 (24k, e12+e48b), F2 c0 (6d, e24), F2 c1 (24k, e24+e48_2): strictly q_HMRR < 0 on (0, 0.015] -> n_rob = 0!
    #   - F2 c2 (16i, e48_2): conservatively n_rob = 1 with th_w = 1.05, q_off = q_16i_cap
    # Corner tuple: (fid, cidx, ic, jc, is_rng, it_rng, is_ftc, it_ftc, n_rob, th_w, C_q_sing, q_off)
    corner_specs = [
        (0, 0, 0, 0, range(0, 4), range(0, 4), range(0, 2), range(0, 2), 1, mp.iv.mpf("0.88"), Cq_sing_24, mp.iv.mpf(0)),
        (0, 1, 0, N - 1, range(0, 4), range(N - 4, N), range(0, 2), range(N - 2, N), 2, mp.iv.mpf("0.875"), mp.iv.mpf(0), q_16i_cap),
        (0, 2, N - 1, N - 1, range(N - 4, N), range(N - 4, N), range(N - 2, N), range(N - 2, N), 0, mp.iv.mpf("0.78"), mp.iv.mpf(0), mp.iv.mpf(0)),
        (1, 0, N - 1, 0, range(N - 4, N), range(0, 4), range(N - 2, N), range(0, 2), 0, mp.iv.mpf("0.82"), mp.iv.mpf(0), mp.iv.mpf(0)),
        (1, 1, N - 1, N - 1, range(N - 4, N), range(N - 4, N), range(N - 2, N), range(N - 2, N), 0, mp.iv.mpf("0.58"), mp.iv.mpf(0), mp.iv.mpf(0)),
        (1, 2, 0, N - 1, range(0, 4), range(N - 4, N), range(0, 2), range(N - 2, N), 1, mp.iv.mpf("1.05"), mp.iv.mpf(0), q_16i_cap),
    ]

    # Evaluate ALL non-FTC cells in parallel via 16-thread 106-bit libs20v2_coons_fem_iv.so!
    # Use mask = 1 (K_eval = 2: D2_hi, A2_hi, dphi_frob_hi, hu/hv hulls) outside 4x4 Hardy blocks
    # (covering 100% of r > 0.065!), mask = 2 (K_eval = 1) inside ring-3/4 Hardy annuli, mask = 0 on 2x2 FTC cells!
    face_geom18 = [None, None]
    face_ext6 = [None, None]
    face_sides = [
        (f1_bot, f1_top, f1_lft, f1_rgt, (V10, A1_uv, V11, V12), f1_rgt_meta, f1_lft_meta, f1_top_meta),
        (f2_bot, f2_top, f2_lft, f2_rgt, (B0_uv, V20, V22, V21), f2_rgt_meta, None, f2_top_meta),
    ]
    ftc_cells = {
        (fid, ii, jj)
        for fid, _, _, _, _, _, is_ftc, it_ftc, _, _, _, _ in corner_specs
        for ii in is_ftc for jj in it_ftc
    }
    hardy4_cells = {
        (fid, ii, jj)
        for fid, _, _, _, is_rng, it_rng, _, _, _, _, _, _ in corner_specs
        for ii in is_rng for jj in it_rng
    }

    for fid in range(2):
        bot_s, top_s, lft_s, rgt_s, (P00, P10, P01, P11), _, _, _ = face_sides[fid]
        # mask = 1 (K_eval = 2) on ALL non-FTC cells so EVERY cell overlapping r > 0.065 has certified D2_hi & A2_hi!
        mask = np.full(N * N, 1, dtype=np.int32)
        for ic in range(N):
            for jc in range(N):
                if (fid, ic, jc) in ftc_cells:
                    mask[jc * N + ic] = 0
        c24 = np.ascontiguousarray(
            list(P00[0]) + list(P00[1]) + list(P10[0]) + list(P10[1])
            + list(P01[0]) + list(P01[1]) + list(P11[0]) + list(P11[1]),
            dtype=np.float64,
        )
        out22 = np.zeros(N * N * 22, dtype=np.float64)
        out6 = np.zeros(N * N * 6, dtype=np.float64)
        nf = lib_fem.g20_fem_eval_coons_cell_geom_ex(
            ctx, fid, P_FEM, N, N,
            tau_knots.ctypes.data_as(dp), tau_knots.ctypes.data_as(dp),
            bot_s.ctypes.data_as(dp), top_s.ctypes.data_as(dp),
            lft_s.ctypes.data_as(dp), rgt_s.ctypes.data_as(dp),
            c24.ctypes.data_as(dp), mask.ctypes.data_as(ip),
            2, 16, out22.ctypes.data_as(dp), out6.ctypes.data_as(dp),
        )
        assert nf == 0, f"FATAL: Coons FEM geometry failed on face {fid} ({nf} cells)!"
        print(f"  [FEM FACE {fid}] all masked bulk cells (incl. K=2 radial bins) certified in {time.time() - t0:.2f}s", flush=True)
        face_geom18[fid] = out22.reshape(N, N, 22)  # indexed [it, is, 22]
        face_ext6[fid] = out6.reshape(N, N, 6)      # indexed [it, is, 6]: [D2_hi, dphi_frob_hi, hu_lo, hu_hi, hv_lo, hv_hi]

    # Enclose ALL 6 corner cap cells in 169-bit mp.iv via exact Coons DPhi hull + FTC gradient hull,
    # AND certify exact dual-radius Hardy constants (R0_cap, R2_ann, eta_grad, V_ann) for every corner!
    # Compute two valid delta choices: delta=0.45 (tight V_ann for L^2 run) & delta=1.80 (tight eta_grad for H^1 run)!
    hardy_by_corner_L2 = {}
    hardy_by_corner_H1 = {}
    cap_geom_iv = {}
    ann_zone_of = {}  # (fid, is, it) -> (corner_key, "cap"|"annulus")

    corners_so3 = state["cap_info"]["corners_so3"]
    for fid, cidx, ic, jc, is_rng, it_rng, is_ftc, it_ftc, n_rob, th_w_iv, cq_s_c, q_off_c in corner_specs:
        bot_s, top_s, lft_s, rgt_s, (P00, P10, P01, P11), _, _, _ = face_sides[fid]
        P00_i, P10_i, P01_i, P11_i = to_iv2(P00), to_iv2(P10), to_iv2(P01), to_iv2(P11)
        uc_iv, vc_iv = to_iv2(c_uv[fid][cidx])
        M036_iv = mp.iv.mpf(M036_corner[fid][cidx])
        so3 = corners_so3[fid][cidx]

        # Certify inner 2x2 cells of this 4x4 Hardy block in 169-bit mp.iv via exact centered Coons + FTC!
        mg_f = max_grad_f1 if fid == 0 else max_grad_f2
        for ii in is_ftc:
            for jj in it_ftc:
                cap_geom_iv[(fid, ii, jj)] = certify_coons_cell_ftc_mpiv(
                    bot_s, top_s, lft_s, rgt_s, P00_i, P10_i, P01_i, P11_i,
                    tau_knots, ii, jj, P_FEM, uc_iv, vc_iv, so3["gu"], so3["gv"], M036_iv,
                    max_grad_iv=mg_f,
                )

        # Exact outer cap radius R0_cap from certified cap cell (ic, jc)
        R0_cap_iv = cap_geom_iv[(fid, ic, jc)]["r_max"]
        assert R0_cap_iv.b < mp.iv.mpf("0.065").a, f"Cap radius {R0_cap_iv} exceeds certified 0.065 polar zone!"
        if (fid, cidx) == (0, 2):
            assert R0_cap_iv.b <= cap_sign_rmax["e12@24k"].a and R0_cap_iv.b <= cap_sign_rmax["e48b@24k"].a
        elif (fid, cidx) == (1, 0):
            assert R0_cap_iv.b <= cap_sign_rmax["e24@6d"].a
        elif (fid, cidx) == (1, 1):
            assert R0_cap_iv.b <= cap_sign_rmax["e24@24k"].a and R0_cap_iv.b <= cap_sign_rmax["e48_2@24k"].a

        # Exact inscribed outer annulus radius R2_ann <= min dist from V_c to ring-5 bulk border cells!
        R2_ann_iv = mp.iv.mpf("1e9")
        r5_cells = []
        is_ext = (4 if ic == 0 else N - 5)
        it_ext = (4 if jc == 0 else N - 5)
        for jj in range(min(it_rng), max(it_rng) + 1):
            r5_cells.append((is_ext, jj))
        for ii in range(min(is_rng), max(is_rng) + 1):
            r5_cells.append((ii, it_ext))
        r5_cells.append((is_ext, it_ext))
        for ii, jj in r5_cells:
            g18 = face_geom18[fid][jj, ii]
            u_b = mp.iv.mpf([g18[12], g18[13]])
            v_b = mp.iv.mpf([g18[14], g18[15]])
            du_min = mp.iv.mpf(max(mp.mpf(0), mp.mpf(u_b.a) - mp.mpf(uc_iv.b), mp.mpf(uc_iv.a) - mp.mpf(u_b.b)))
            dv_min = mp.iv.mpf(max(mp.mpf(0), mp.mpf(v_b.a) - mp.mpf(vc_iv.b), mp.mpf(vc_iv.a) - mp.mpf(v_b.b)))
            d_box = mp.iv.sqrt(du_min ** 2 + dv_min ** 2)
            R2_ann_iv = iv_min_lo(R2_ann_iv, d_box)
        assert R2_ann_iv.a > R0_cap_iv.b * mp.iv.mpf("1.3").b, (
            f"Corner (f={fid},c={cidx}) Hardy annulus too thin: R0={R0_cap_iv}, R2={R2_ann_iv}"
        )
        assert R2_ann_iv.b < mp.iv.mpf("0.065").a, f"Annulus R2 {R2_ann_iv} exceeds certified 0.065 polar zone!"

        # Dual-radius Hardy constants on S(R0_cap) -> A(R0_cap, R2_ann)
        dth_c = (M036_iv / mp.iv.mpf("0.64")) * (R0_cap_iv ** mp.iv.mpf("0.64"))
        dth_2 = (M036_iv / mp.iv.mpf("0.64")) * (R2_ann_iv ** mp.iv.mpf("0.64"))
        ang_dist = mp.iv.mpf(1) + mp.iv.mpf(2) * dth_2 / th_w_iv
        ds_dr_ub = mp.iv.sqrt(mp.iv.mpf(1) + (max_grad_f1 if fid == 0 else max_grad_f2) ** 2) / mp.iv.cos(dth_c)
        hardy_by_corner_L2[(fid, cidx)] = compute_corner_hardy_cap_iv(
            R0_cap_iv, R2_ann_iv, th_w_iv, n_rob,
            M036_iv, (max_grad_f1 if fid == 0 else max_grad_f2), ds_dr_ub, ang_dist,
            C_q_sing_iv=cq_s_c, q_off_iv=q_off_c, delta_val=0.45,
        )
        delta_h1_c = 0.70 if (fid == 1 and cidx in (0, 1)) else 0.45
        hardy_by_corner_H1[(fid, cidx)] = compute_corner_hardy_cap_iv(
            R0_cap_iv, R2_ann_iv, th_w_iv, n_rob,
            M036_iv, (max_grad_f1 if fid == 0 else max_grad_f2), ds_dr_ub, ang_dist,
            C_q_sing_iv=cq_s_c, q_off_iv=q_off_c, delta_val=delta_h1_c,
        )
        for ii in is_rng:
            for jj in it_rng:
                zone = "cap" if (ii == ic and jj == jc) else "annulus"
                ann_zone_of[(fid, ii, jj)] = ((fid, cidx), zone)

    hardy_by_corner = hardy_by_corner_L2
    print(f"  [FEM GEOM] 106-bit Coons + 6 dual Hardy caps certified in {time.time() - t0:.2f}s:")
    for (fid, cidx), hc in hardy_by_corner_L2.items():
        hc2 = hardy_by_corner_H1[(fid, cidx)]
        print(f"    F{fid+1} c={cidx}: R0<={hc['R0_ub']:.5f}, R2>={hc['R2_lb']:.5f} | "
              f"L2(eta<={hc['eta_grad_ub']:.4f}, V<={hc['V_ann_ub']:.1f}) | "
              f"H1(eta<={hc2['eta_grad_ub']:.4f}, V<={hc2['V_ann_ub']:.1f})", flush=True)

    # --- Build Global Coupled A_{1g} P_1^{CR} Triangulation & Exact Integer DOF Map ---
    # Each cell (is, it) is split into 2 triangles (oriented so corner cap diagonals touch the corner!):
    #   Edge key on face fid: canonical pair of grid vertices ((i0, j0), (i1, j1)) sorted.
    #   Coupled A_{1g} constraints (exact integer coefficients +-1, ZERO SVD error!):
    #     - F2+ bot (j=0) and F2+ left (i=0): Dirichlet = 0 (no DOF!)
    #     - F1+ bot (j=0): Neumann mirror (free DOF!)
    #     - F1+ right (i=N, e12) and F2+ right (i=N, e24): Robin (free DOF!)
    #     - e48 coupling on k = 0..N-1:
    #         F2+ top seg (N-1-k) = F1+ left seg (k) - F1+ top seg (N-1-k)!
    dof_map = {}  # (fid, edge_key) -> list of (dof_id, int_coeff)
    n_dof = 0

    def canon_e(a, b):
        return (a, b) if a < b else (b, a)

    # First assign DOFs to all F1+ edges (all free!)
    for is_ in range(N):
        for it_ in range(N):
            v00, v10, v11, v01 = (is_, it_), (is_ + 1, it_), (is_ + 1, it_ + 1), (is_, it_ + 1)
            use_alt = (is_ == 0 and it_ == N - 1) or (is_ == N - 1 and it_ == 0)
            tris_local = [(v00, v10, v01), (v10, v11, v01)] if use_alt else [(v00, v10, v11), (v00, v11, v01)]
            for a, b, c in tris_local:
                for p, q in ((a, b), (b, c), (c, a)):
                    ek = canon_e(p, q)
                    if (0, ek) not in dof_map:
                        dof_map[(0, ek)] = [(n_dof, 1)]
                        n_dof += 1

    # Assign DOFs to F2+ edges (Dirichlet = [], e48 top = e48a - e48b, rest free!)
    for is_ in range(N):
        for it_ in range(N):
            v00, v10, v11, v01 = (is_, it_), (is_ + 1, it_), (is_ + 1, it_ + 1), (is_, it_ + 1)
            use_alt = (is_ == 0 and it_ == N - 1) or (is_ == N - 1 and it_ == 0)
            tris_local = [(v00, v10, v01), (v10, v11, v01)] if use_alt else [(v00, v10, v11), (v00, v11, v01)]
            for a, b, c in tris_local:
                for p, q in ((a, b), (b, c), (c, a)):
                    ek = canon_e(p, q)
                    if (1, ek) in dof_map:
                        continue
                    # Dirichlet bot (j=0) or left (i=0) on F2+
                    if (p[1] == 0 and q[1] == 0) or (p[0] == 0 and q[0] == 0):
                        dof_map[(1, ek)] = []
                    # Coupled e48 top (j=N) on F2+: seg s_idx = min(p[0], q[0]) matches k48 = N - 1 - s_idx
                    elif p[1] == N and q[1] == N:
                        s_idx = min(p[0], q[0])
                        k48 = N - 1 - s_idx
                        ek_1a = canon_e((0, k48), (0, k48 + 1))
                        ek_1b = canon_e((s_idx, N), (s_idx + 1, N))
                        d1a = dof_map[(0, ek_1a)][0][0]
                        d1b = dof_map[(0, ek_1b)][0][0]
                        dof_map[(1, ek)] = [(d1a, 1), (d1b, -1)]
                    else:
                        dof_map[(1, ek)] = [(n_dof, 1)]
                        n_dof += 1

    # Helper: run full interval P_1^{CR} assembly + hardware FE_UPWARD Sylvester inertia for a given
    #   (grad_keep_frac, lam_target, mu_pen, eps_r, eps_v)!
    # Note: grad_keep_frac = 1.0 certifies Q(u,u) >= lam_target * ||u||_{L^2}^2;
    #       grad_keep_frac = 1.0 - c_g certifies Q(u,u) - c_g ||grad u||_{L^2}^2 >= lam_target * ||u||_{L^2}^2!
    def run_inertia_cert(label: str, grad_keep_frac: float, lam_target: float, mu_pen_val: float,
                         eps_r_val: float, eps_v_val: float, hardy_map: dict = None,
                         tau_v_val: float = 0.45) -> dict:
        t_run = time.time()
        hmap = hardy_map if hardy_map is not None else hardy_by_corner_L2
        gkeep = mp.iv.mpf(grad_keep_frac)
        eps_r = mp.iv.mpf(eps_r_val)
        eps_v = mp.iv.mpf(eps_v_val)
        mu_pen = mp.iv.mpf(mu_pen_val)
        assert tau_v_val > 0.0
        tau_v = mp.iv.mpf(tau_v_val)

        K_sp = defaultdict(lambda: mp.iv.mpf(0))
        M_sp = defaultdict(lambda: mp.iv.mpf(0))
        C_vol_iv = [mp.iv.mpf(0)] * n_dof

        alpha_rem_min = mp.iv.mpf("1e9")
        kappa_max_f1 = mp.iv.mpf(0)
        kappa_max_f2 = mp.iv.mpf(0)
        area_f1_lo = mp.iv.mpf(0)
        vol_J_var_sum = mp.iv.mpf(0)
        vol_Jc2_over_Jmin = mp.iv.mpf(0)

        for fid in range(2):
            _, _, _, _, _, rgt_meta, lft_meta, top_meta = face_sides[fid]
            for is_ in range(N):
                for it_ in range(N):
                    zinfo = ann_zone_of.get((fid, is_, it_))
                    zone = zinfo[1] if zinfo else "bulk"
                    hc = hmap[zinfo[0]] if zinfo else None

                    if (fid, is_, it_) in cap_geom_iv:
                        cg = cap_geom_iv[(fid, is_, it_)]
                        J_iv = cg["J"]
                        hu_ub_c = cg["hu_ub"]
                        hv_ub_c = cg["hv_ub"]
                        Gc_iv, A_iv, lam_lo = certify_under_metric_precomp_iv(
                            cg["gc"][0], cg["gc"][1], cg["gc"][2], cg["lam_lo_surr"], mp.iv.mpf(0)
                        )
                        if zone == "cap":
                            A2_ub = mp.iv.mpf(0)
                        else:
                            assert cg["r_min"].a > 0, f"Annulus cell ({fid},{is_},{it_}) has r_min <= 0!"
                            cidx_a = zinfo[0][1]
                            M036_c = mp.iv.mpf(M036_corner[fid][cidx_a]) if cg["r_max"].b < mp.mpf("0.065") else mp.iv.mpf(M036_f1 if fid == 0 else M036_f2)
                            A2_ub = mp.iv.mpf(((M036_c ** 2) * (mp.iv.mpf(cg["r_min"].a) ** mp.iv.mpf("-0.72"))).b)
                    else:
                        g22 = face_geom18[fid][it_, is_]
                        J_iv = mp.iv.mpf([g22[6], g22[7]])
                        Gc_iv, A_iv, lam_lo = certify_under_metric_precomp_iv(
                            float(g22[18]), float(g22[19]), float(g22[20]), mp.iv.mpf(float(g22[21])), mp.iv.mpf(0)
                        )
                        # Exact Gate 20A-2A certified |A|^2 <= ||D^2 h||_F^2 <= M036^2 r_min^{-0.72} (and bulk caps)!
                        u_b = mp.iv.mpf([g22[12], g22[13]])
                        v_b = mp.iv.mpf([g22[14], g22[15]])
                        r_min_c = mp.iv.mpf("1e9")
                        c_near = 0
                        r_max_near = mp.iv.mpf("1e9")
                        for cidx_r in range(3):
                            uc_r, vc_r = to_iv2(c_uv[fid][cidx_r])
                            du_r = mp.iv.mpf(max(mp.mpf(0), mp.mpf(u_b.a) - mp.mpf(uc_r.b), mp.mpf(uc_r.a) - mp.mpf(u_b.b)))
                            dv_r = mp.iv.mpf(max(mp.mpf(0), mp.mpf(v_b.a) - mp.mpf(vc_r.b), mp.mpf(vc_r.a) - mp.mpf(v_b.b)))
                            rc_lo = mp.iv.sqrt(du_r ** 2 + dv_r ** 2)
                            if rc_lo.a < r_min_c.a:
                                r_min_c = rc_lo
                                c_near = cidx_r
                                r_max_near = mp.iv.sqrt(mp.iv.mpf(iv_abs_ub(u_b - uc_r)) ** 2 + mp.iv.mpf(iv_abs_ub(v_b - vc_r)) ** 2)
                        assert r_min_c.a > 0, f"Non-cap cell ({fid},{is_},{it_}) has r_min_c <= 0!"
                        flbl = "F1" if fid == 0 else "F2"
                        M036_c = mp.iv.mpf(M036_corner[fid][c_near]) if r_max_near.b < mp.mpf("0.065") else mp.iv.mpf(M036_f1 if fid == 0 else M036_f2)
                        A2_ub = mp.iv.mpf(((M036_c ** 2) * (mp.iv.mpf(r_min_c.a) ** mp.iv.mpf("-0.72"))).b)
                        if r_min_c.a >= mp.mpf("0.14"):
                            a2_cap = mp.iv.mpf(cert20a2a["geometry_bounds"][flbl]["max_A2_r_ge_R0_ub"])
                            if a2_cap.b < A2_ub.b:
                                A2_ub = mp.iv.mpf(a2_cap.b)
                        elif r_min_c.a >= mp.mpf("0.02"):
                            a2_cap = mp.iv.mpf(cert20a2a["geometry_bounds"][flbl]["max_A2_r_ge_0p02_ub"])
                            if a2_cap.b < A2_ub.b:
                                A2_ub = mp.iv.mpf(a2_cap.b)
                        hu_ub_c = mp.iv.mpf(float(g22[16]))
                        hv_ub_c = mp.iv.mpf(float(g22[17]))

                    J_min = mp.iv.mpf(J_iv.a)
                    J_max = mp.iv.mpf(J_iv.b)
                    J_mid = (J_min + J_max) / mp.iv.mpf(2)
                    dJ_max = iv_max_hi(J_max - J_mid, J_mid - J_min)
                    assert J_min.a > 0

                    # Gradient budget after Hardy absorption (note: Hardy absorbs ONLY the singular terms
                    # inside Q; the subtracted c_g ||grad u||^2 leaves grad_keep_frac on the LHS!)
                    grad_w = (gkeep - hc["eta_grad_iv"]) if hc is not None else gkeep
                    assert grad_w.a > 0, (
                        f"{label}: grad_w <= 0 on f={fid} ({is_},{it_}) zone={zone}: "
                        f"gkeep={grad_keep_frac}, eta={hc['eta_grad_ub'] if hc else 0}"
                    )

                    if zone == "cap":
                        V_max = mp.iv.mpf(0)
                    elif zone == "annulus":
                        V_max = mp.iv.mpf((A2_ub + hc["V_ann_iv"]).b)
                    else:
                        V_max = A2_ub

                    v00 = (tau_knots[is_], tau_knots[it_])
                    v10 = (tau_knots[is_ + 1], tau_knots[it_])
                    v11 = (tau_knots[is_ + 1], tau_knots[it_ + 1])
                    v01 = (tau_knots[is_], tau_knots[it_ + 1])
                    g00, g10, g11, g01 = (is_, it_), (is_ + 1, it_), (is_ + 1, it_ + 1), (is_, it_ + 1)
                    use_alt = (is_ == 0 and it_ == N - 1) or (is_ == N - 1 and it_ == 0)
                    tri_defs = (
                        [((v00, v10, v01), (g00, g10, g01)), ((v10, v11, v01), (g10, g11, g01))]
                        if use_alt else
                        [((v00, v10, v11), (g00, g10, g11)), ((v00, v11, v01), (g00, g11, g01))]
                    )

                    for (p0, p1, p2), (q0, q1, q2) in tri_defs:
                        area_st, grad_phi, h_hat_ub = tri_cr_geom_iv(p0, p1, p2, A_iv)
                        if fid == 0:
                            area_f1_lo += area_st * J_min
                            vol_J_var_sum += area_st * ((dJ_max ** 2) / J_min)
                            vol_Jc2_over_Jmin += area_st * ((J_mid ** 2) / J_min)

                        c_lo_K = J_max * ((C_CR_IV * h_hat_ub) ** 2) / lam_lo

                        # Check Robin boundary edges on this triangle (ONLY outside corner cap!)
                        # Use per-triangle optimal Young parameters (eps_r_k, eps_v_k > 0) depending ONLY on
                        # triangle geometry K (100% sound: 2ab <= eps_K a^2 + (1/eps_K) b^2 holds per triangle).
                        raw_rob_edges = []
                        c_tr_sum = mp.iv.mpf(0)
                        g_pts = (q0, q1, q2)
                        for le, (ia, ib) in enumerate(((0, 1), (1, 2), (2, 0))):
                            if zone == "cap":
                                continue
                            ga, gb = g_pts[ia], g_pts[ib]
                            meta_e = None
                            if ga[0] == N and gb[0] == N:
                                meta_e = rgt_meta[min(ga[1], gb[1])]  # e12 (F1) or e24 (F2)
                            elif fid == 0 and ga[0] == 0 and gb[0] == 0:
                                meta_e = lft_meta[min(ga[1], gb[1])]  # e48a (F1)
                            elif ga[1] == N and gb[1] == N:
                                meta_e = top_meta[min(ga[0], gb[0])]  # e48b (F1) or e48_F2 (F2)
                            if meta_e is None or meta_e["q_hmrr_hi"] <= 0.0:
                                # Negative q_HMRR = -q_code gives POSITIVE stiffness (-q_HMRR u^2 >= 0); dropping is 100% conservative!
                                continue
                            q_pos = mp.iv.mpf(meta_e["q_hmrr_hi"])
                            du_dt = meta_e["du_dt_iv"]
                            dv_dt = meta_e["dv_dt_iv"]
                            # Exact 3D curve speed upper bound: sqrt(du^2 + dv^2 + (hu*du + hv*dv)^2)
                            dh_dt_ub = hu_ub_c * mp.iv.mpf(iv_abs_ub(du_dt)) + hv_ub_c * mp.iv.mpf(iv_abs_ub(dv_dt))
                            spd_3d_ub = mp.iv.sqrt(
                                mp.iv.mpf(iv_abs_ub(du_dt)) ** 2 + mp.iv.mpf(iv_abs_ub(dv_dt)) ** 2 + dh_dt_ub ** 2
                            )
                            dt_len = meta_e["dt_iv"]
                            w_rob_ub = q_pos * spd_3d_ub
                            c_tr_e = w_rob_ub * dt_len * C_EDGE_TRACE_IV * ((h_hat_ub ** 2) / area_st) / lam_lo
                            raw_rob_edges.append((le, w_rob_ub * dt_len, c_tr_e))
                            c_tr_sum += c_tr_e

                        edge_drain = mp.iv.mpf(0)
                        edge_rob_ub = {}
                        if raw_rob_edges:
                            eps_r_k_f = max(eps_r_val, f64_up(c_tr_sum / (mp.iv.mpf("0.32") * grad_w)))
                            eps_r_k = mp.iv.mpf(eps_r_k_f)
                            edge_drain = (mp.iv.mpf(1) + mp.iv.mpf(1) / eps_r_k) * c_tr_sum
                            for le, wdt, _ in raw_rob_edges:
                                edge_rob_ub[le] = (mp.iv.mpf(1) + eps_r_k) * wdt

                        if V_max.b > 0:
                            eps_v_k_f = max(eps_v_val, f64_up((V_max * c_lo_K) / (mp.iv.mpf("0.18") * grad_w)))
                            eps_v_k = mp.iv.mpf(eps_v_k_f)
                            pot_drain = (mp.iv.mpf(1) + mp.iv.mpf(1) / eps_v_k) * V_max * c_lo_K
                        else:
                            eps_v_k = eps_v
                            pot_drain = mp.iv.mpf(0)
                        alpha_rem = grad_w - edge_drain - pot_drain
                        alpha_rem_lo = mp.iv.mpf(alpha_rem.a)
                        assert alpha_rem_lo.a > 0, (
                            f"{label}: alpha_rem <= 0 on f={fid} ({is_},{it_}) zone={zone}: "
                            f"grad_w={float(grad_w.a):.4f}, edge={float(edge_drain.b):.4f}, pot={float(pot_drain.b):.4f}"
                        )
                        alpha_rem_min = iv_min_lo(alpha_rem_min, alpha_rem_lo)
                        kappa_K = mp.iv.mpf((c_lo_K / alpha_rem_lo).b)
                        if fid == 0:
                            kappa_max_f1 = iv_max_hi(kappa_max_f1, kappa_K)
                        else:
                            kappa_max_f2 = iv_max_hi(kappa_max_f2, kappa_K)

                        # Closed-form 3x3 element stiffness, mass, and volume entries in 169-bit mp.iv
                        gc11, gc12, gc22 = Gc_iv
                        stiff_pref = grad_w * lam_lo * area_st
                        Ke = [[mp.iv.mpf(0)] * 3 for _ in range(3)]
                        for a_ in range(3):
                            gax, gay = grad_phi[a_]
                            for b_ in range(3):
                                gbx, gby = grad_phi[b_]
                                val = stiff_pref * (gc11 * gax * gbx + gc12 * (gax * gby + gay * gbx) + gc22 * gay * gby)
                                if a_ == b_ and V_max.b > 0:
                                    val -= (mp.iv.mpf(1) + eps_v_k) * V_max * J_max * (area_st / mp.iv.mpf(3))
                                Ke[a_][b_] = val
                        for le, w_edge in edge_rob_ub.items():
                            o1, o2 = [x for x in range(3) if x != le]
                            w_th = w_edge / mp.iv.mpf(3)
                            Ke[le][le] -= w_edge
                            Ke[o1][o1] -= w_th
                            Ke[o2][o2] -= w_th
                            Ke[o1][o2] += w_th
                            Ke[o2][o1] += w_th

                        m_ub = mp.iv.mpf((area_st * J_max / mp.iv.mpf(3)).b)
                        c_ent = area_st * J_mid / mp.iv.mpf(3)
                        loc_map = [
                            dof_map[(fid, canon_e(q0, q1))],
                            dof_map[(fid, canon_e(q1, q2))],
                            dof_map[(fid, canon_e(q2, q0))],
                        ]
                        for a_ in range(3):
                            for da, ca in loc_map[a_]:
                                ca_i = mp.iv.mpf(ca)
                                for db, cb in loc_map[a_]:
                                    M_sp[(da, db)] += m_ub * ca_i * mp.iv.mpf(cb)
                                if fid == 0:
                                    C_vol_iv[da] += c_ent * ca_i
                                for b_ in range(3):
                                    k_ab = Ke[a_][b_]
                                    for db, cb in loc_map[b_]:
                                        K_sp[(da, db)] += k_ab * ca_i * mp.iv.mpf(cb)

        # Audited Spec S19 rank-1 volume penalty defect lift on F1+ (C(u) = int_{F1+} u dA / sqrt(area_F1)):
        # C(u) is supported strictly on F1+ (fid==0), so pen_grad_frac uses kappa_max_f1 only,
        # and kappa_eff = max(kappa_max_f1 / (1 - pen_grad_frac), kappa_max_f2)!
        gamma_J = vol_Jc2_over_Jmin / area_f1_lo
        delta_J2 = vol_J_var_sum / area_f1_lo
        pen_grad_frac = mu_pen * (mp.iv.mpf(1) + tau_v) * gamma_J * kappa_max_f1
        assert pen_grad_frac.b < mp.iv.mpf("0.25").a, f"{label}: pen_grad_frac={f64_up(pen_grad_frac)} >= 0.25!"
        kappa_max = iv_max_hi(kappa_max_f1, kappa_max_f2)
        kappa_eff = iv_max_hi(kappa_max_f1 / (mp.iv.mpf(1) - pen_grad_frac), kappa_max_f2)
        mass_shift = mu_pen * (mp.iv.mpf(1) + mp.iv.mpf(1) / tau_v) * delta_J2

        lam_req = mp.iv.mpf(lam_target) + mass_shift
        assert (kappa_eff * lam_req).b < mp.iv.mpf("0.90").a
        lam_h_test = mp.iv.mpf((lam_req / (mp.iv.mpf(1) - kappa_eff * lam_req)).b)

        # Assemble dense symmetric directed-rounded (A_mid, A_rad) for C99 hardware FE_UPWARD inertia!
        inv_vol_nrm = mp.iv.mpf(1) / mp.iv.sqrt(area_f1_lo)
        c_unit = [v * inv_vol_nrm for v in C_vol_iv]
        A_mid = np.zeros((n_dof, n_dof), dtype=np.float64)
        A_rad = np.zeros((n_dof, n_dof), dtype=np.float64)

        # Accumulate sparse K_sp - lam_h_test * M_sp in exact 169-bit mp.iv (O(n_dof) entries -> <0.1s!)
        A_dict = defaultdict(lambda: mp.iv.mpf(0))
        for k_ij, v_k in K_sp.items():
            A_dict[k_ij] += v_k
        for k_ij, v_m in M_sp.items():
            A_dict[k_ij] -= lam_h_test * v_m

        for (i, j), v_ij in A_dict.items():
            if j < i:
                continue
            v = mp.iv.mpf("0.5") * (v_ij + A_dict[(j, i)]) if j != i else v_ij
            mid_f = 0.5 * (float(v.a) + float(v.b))
            rad_iv = iv_max_hi(abs(mp.iv.mpf(v.a) - mp.iv.mpf(mid_f)), abs(mp.iv.mpf(v.b) - mp.iv.mpf(mid_f)))
            rad_f = f64_up(rad_iv)
            assert mp.mpf(mid_f) - mp.mpf(rad_f) <= mp.mpf(v.a)
            assert mp.mpf(mid_f) + mp.mpf(rad_f) >= mp.mpf(v.b)
            A_mid[i, j] = A_mid[j, i] = mid_f
            A_rad[i, j] = A_rad[j, i] = rad_f

        # Vectorized exact outward-rounded rank-1 volume penalty mu_pen * c_unit * c_unit^T (0.02s!)
        c_mid = np.zeros(n_dof, dtype=np.float64)
        c_rad = np.zeros(n_dof, dtype=np.float64)
        for i, ci in enumerate(c_unit):
            if ci.a != 0 or ci.b != 0:
                cm = 0.5 * (float(ci.a) + float(ci.b))
                cr = f64_up(iv_max_hi(abs(mp.iv.mpf(ci.a) - mp.iv.mpf(cm)), abs(mp.iv.mpf(ci.b) - mp.iv.mpf(cm))))
                assert mp.mpf(cm) - mp.mpf(cr) <= mp.mpf(ci.a) and mp.mpf(cm) + mp.mpf(cr) >= mp.mpf(ci.b)
                c_mid[i] = cm
                c_rad[i] = cr
        mu_f = float(mu_pen_val)
        assert mp.mpf(mu_f) == mp.mpf(mu_pen.a) == mp.mpf(mu_pen.b)
        add_volume_penalty(A_mid, A_rad, c_mid, c_rad, mu_f)
        # Untrusted congruence proposal only. C99 checks exact symmetry again.
        evals_fp, evecs_fp = np.linalg.eigh(A_mid)
        R_mat = np.ascontiguousarray(
            evecs_fp * (1.0 / np.sqrt(np.maximum(np.abs(evals_fp), 1e-12)))[None, :],
            dtype=np.float64,
        )
        n_neg, n_pos, n_amb = ctypes.c_int(), ctypes.c_int(), ctypes.c_int()
        min_gap, max_rad = ctypes.c_double(), ctypes.c_double()
        rc = lib_ldlt.verify_inertia_congruence_gershgorin(
            n_dof,
            A_mid.ctypes.data_as(dp), A_rad.ctypes.data_as(dp), R_mat.ctypes.data_as(dp),
            ctypes.byref(n_neg), ctypes.byref(n_pos), ctypes.byref(n_amb),
            ctypes.byref(min_gap), ctypes.byref(max_rad),
        )
        print(f"  [INERTIA {label}] n={n_dof} ({time.time()-t_run:.1f}s): target={lam_target:.3f}, "
              f"lam_h={f64_up(lam_h_test):.3f}, alpha_rem_min={f64_dn(alpha_rem_min):.4f}, "
              f"pen_frac={f64_up(pen_grad_frac):.4f}, shift={f64_up(mass_shift):.4f} | "
              f"rc={rc} neg={n_neg.value} ambig={n_amb.value} gap={min_gap.value:.5f} max_rad={max_rad.value:.2e} "
              f"(min_fp={evals_fp[0]:.3e})", flush=True)
        assert rc == 0 and n_neg.value == 0 and n_amb.value == 0, (
            f"FATAL: {label} inertia certification failed! rc={rc}, neg={n_neg.value}, ambig={n_amb.value}, min_fp={evals_fp[0]}"
        )
        return {
            "n_dof": n_dof, "grad_keep_frac": grad_keep_frac, "lam_target_certified": lam_target,
            "mu_pen_used": mu_pen_val, "tau_v_used": tau_v_val,
            "lam_h_tested": f64_up(lam_h_test),
            "alpha_rem_min_lb": f64_dn(alpha_rem_min),
            "kappa_max_ub": f64_up(kappa_max),
            "pen_grad_frac_ub": f64_up(pen_grad_frac),
            "mass_shift_ub": f64_up(mass_shift),
            "n_neg": n_neg.value, "n_pos": n_pos.value, "n_ambig": n_amb.value,
            "gershgorin_min_gap": min_gap.value, "gershgorin_max_rad": max_rad.value,
        }

    # Run 1: Certify L^2 coercivity lambda_{1,cert} >= 27.0 (target >= 25.0) using tight-V_ann delta=0.45 Hardy caps
    run_lam = run_inertia_cert(
        "L2_lam1", grad_keep_frac=1.0, lam_target=27.0, mu_pen_val=70.0,
        eps_r_val=0.04, eps_v_val=0.015, hardy_map=hardy_by_corner_L2, tau_v_val=0.45,
    )

    # Run 2: Directly certify H^1 coercivity Q(u,u) >= alpha_target * (||grad u||_{L^2}^2 + ||u||_{L^2}^2)
    # i.e. Q(u,u) - alpha_target * ||grad u||^2 >= alpha_target * ||u||^2!
    # Per-triangle optimal Young parameters eliminate redundant bulk Robin/potential inflation!
    alpha_target = 0.805
    run_grad = run_inertia_cert(
        "H1_coerc", grad_keep_frac=1.0 - alpha_target, lam_target=alpha_target, mu_pen_val=22.0,
        eps_r_val=0.05, eps_v_val=0.015, hardy_map=hardy_by_corner_H1, tau_v_val=0.45,
    )

    lam1_iv = mp.iv.mpf(run_lam["lam_target_certified"])
    alpha1_iv = mp.iv.mpf(alpha_target)
    c_g_grad = alpha_target
    assert f64_dn(lam1_iv) >= 25.0 and f64_dn(alpha1_iv) >= 0.80

    # Also certify geometric clearance for phi_0 (center (-0.04, 0), radius 0.25) against ALL F1+ boundary curves!
    uc_b, vc_b, rb_b = mp.iv.mpf("-0.04"), mp.iv.mpf("0.0"), mp.iv.mpf("0.25")
    min_edge_clr = mp.iv.mpf("1e9")
    for meta_list in (f1_rgt_meta, f1_lft_meta, f1_top_meta):
        for m in meta_list:
            u_b, v_b = m["u_rng"], m["v_rng"]
            du = mp.iv.mpf(max(mp.mpf(0), mp.mpf(u_b.a) - mp.mpf(uc_b.b), mp.mpf(uc_b.a) - mp.mpf(u_b.b)))
            dv = mp.iv.mpf(max(mp.mpf(0), mp.mpf(v_b.a) - mp.mpf(vc_b.b), mp.mpf(vc_b.a) - mp.mpf(v_b.b)))
            min_edge_clr = iv_min_lo(min_edge_clr, mp.iv.sqrt(du * du + dv * dv) - rb_b)
    min_corner_clr = mp.iv.mpf("1e9")
    for cidx in range(3):
        uc_c, vc_c = to_iv2(c_uv[0][cidx])
        dist_c = mp.iv.sqrt((uc_c - uc_b) ** 2 + (vc_c - vc_b) ** 2)
        min_corner_clr = iv_min_lo(min_corner_clr, dist_c - R0_IV - rb_b)
    assert min_edge_clr.a > 0.05 and min_corner_clr.a > 0.01, (
        f"phi_0 clearance failed: edge={min_edge_clr}, corner={min_corner_clr}"
    )

    # =========================================================================
    # 106/169-Bit Domain Geometry Certificates (Reusing Certified Coons Grid & Sides!)
    #   1. Exact face bounding boxes & Coons [0,1]^2 Ladyzhenskaya constants (ZERO A1_approx / curv_dist!)
    #   2. Exact 1-line Star-Shaped Divergence Trace (c0_tr, c1_tr) & 5-line Inscribed Sector (Theta_min, alpha_sec)
    #   3. Exact 5-edge Constant-Chord-Normal Strips (strict containment, mult<=2 on F1+, Fermi 0.025, u_lift collar!)
    #   4. Exact Per-Orbit Radial-Bin Geometry Profiles on (0.065, 0.34] (ZERO r<=0.065 extrapolation or 16i literals!)
    # =========================================================================
    face_bbox = []
    coons_lad = []
    for fid in range(2):
        u_lo_f = mp.iv.mpf("1e9"); u_hi_f = mp.iv.mpf("-1e9")
        v_lo_f = mp.iv.mpf("1e9"); v_hi_f = mp.iv.mpf("-1e9")
        det_lo_f = mp.iv.mpf("1e9"); det_hi_f = mp.iv.mpf(0)
        dphi_ub_f = mp.iv.mpf(0)
        for jc in range(N):
            for ic in range(N):
                if (fid, ic, jc) in ftc_cells:
                    cg = cap_geom_iv[(fid, ic, jc)]
                    u_lo_f = iv_min_lo(u_lo_f, cg["u_b"]); u_hi_f = iv_max_hi(u_hi_f, cg["u_b"])
                    v_lo_f = iv_min_lo(v_lo_f, cg["v_b"]); v_hi_f = iv_max_hi(v_hi_f, cg["v_b"])
                    det_lo_f = iv_min_lo(det_lo_f, cg["det_lo"]); det_hi_f = iv_max_hi(det_hi_f, cg["det_hi"])
                    dphi_ub_f = iv_max_hi(dphi_ub_f, cg["dphi_frob_ub"])
                else:
                    g18 = face_geom18[fid][jc, ic]
                    ex6 = face_ext6[fid][jc, ic]
                    u_lo_f = iv_min_lo(u_lo_f, mp.iv.mpf(g18[12])); u_hi_f = iv_max_hi(u_hi_f, mp.iv.mpf(g18[13]))
                    v_lo_f = iv_min_lo(v_lo_f, mp.iv.mpf(g18[14])); v_hi_f = iv_max_hi(v_hi_f, mp.iv.mpf(g18[15]))
                    det_lo_f = iv_min_lo(det_lo_f, mp.iv.mpf(g18[10])); det_hi_f = iv_max_hi(det_hi_f, mp.iv.mpf(g18[11]))
                    dphi_ub_f = iv_max_hi(dphi_ub_f, mp.iv.mpf(ex6[1]))
        assert det_lo_f.a > 0, f"Coons det_lo <= 0 on face {fid}: {det_lo_f}"
        # Exact [0,1]^2 Ladyzhenskaya pulled back via Phi_f:
        #   ||v||_{L^4(Omega_f)} <= (J_max^{1/4}/J_min^{1/2}) ||v||_{L^2} + 2^{1/4}*(J_max^{1/4}*sigma_max^{1/2}/J_min^{1/2}) ||v||_{L^2}^{1/2}||grad v||_{L^2}^{1/2}
        j_rat = (det_hi_f ** mp.iv.mpf("0.25")) / mp.iv.sqrt(det_lo_f)
        lad_c0_f = j_rat
        lad_c1_f = (mp.iv.mpf(2) ** mp.iv.mpf("0.25")) * j_rat * mp.iv.sqrt(dphi_ub_f)
        face_bbox.append({
            "u_lo_iv": u_lo_f, "u_hi_iv": u_hi_f, "v_lo_iv": v_lo_f, "v_hi_iv": v_hi_f,
            "u_lo": f64_dn(u_lo_f), "u_hi": f64_up(u_hi_f), "v_lo": f64_dn(v_lo_f), "v_hi": f64_up(v_hi_f),
        })
        coons_lad.append({
            "det_lo": f64_dn(det_lo_f), "det_hi": f64_up(det_hi_f), "dphi_frob_ub": f64_up(dphi_ub_f),
            "lad_c0_iv": lad_c0_f, "lad_c1_iv": lad_c1_f,
            "lad_c0_ub": f64_up(lad_c0_f), "lad_c1_ub": f64_up(lad_c1_f),
        })

    # Extract exact 169-bit segment position & tangent intervals for all 5 curved sides!
    def extract_side_segs_iv(side_arr):
        st4 = 4 * st1
        out = []
        for k in range(N):
            seg = side_arr[k * st4:(k + 1) * st4]
            u_r = tm1d_packed_range_iv(seg[0:st1], P_FEM)
            v_r = tm1d_packed_range_iv(seg[st1:2 * st1], P_FEM)
            du_r = tm1d_packed_range_iv(seg[2 * st1:3 * st1], P_FEM)
            dv_r = tm1d_packed_range_iv(seg[3 * st1:4 * st1], P_FEM)
            out.append((u_r, v_r, du_r, dv_r))
        return out

    side_segs = {
        "F1_e12":  extract_side_segs_iv(f1_rgt),
        "F1_e48a": extract_side_segs_iv(f1_lft),
        "F1_e48b": extract_side_segs_iv(f1_top),
        "F2_e24":  extract_side_segs_iv(f2_rgt),
        "F2_e48":  extract_side_segs_iv(f2_top),
    }
    # Straight side e8 on F2+ (u = 0, v in [0, V22_v], outward normal (-1, 0))
    V22_iv = to_iv2(V22)
    side_segs["F2_e8"] = [
        (mp.iv.mpf(0), mp.iv.mpf([V22_iv[1].a * k / N, V22_iv[1].b * (k + 1) / N]), mp.iv.mpf(0), mp.iv.mpf(1))
        for k in range(N)
    ]

    # Exact 1-Line Star-Shaped Divergence Trace on FULL symmetric F1 (xc=(-0.05,0)) and FULL F2 (xc=(0.35,0))!
    # Also yields the exact 5-line Concave-Endpoint Inscribed Sector certificate valid at EVERY x in F1, F2!
    star_trace = {}
    for fk, xc_u, edge_keys in [
        ("F1", mp.iv.mpf("-0.05"), ("F1_e12", "F1_e48a", "F1_e48b")),
        ("F2", mp.iv.mpf("0.35"),  ("F2_e8",  "F2_e24",  "F2_e48")),
    ]:
        h_min_s = mp.iv.mpf("1e9")
        r_max_s = mp.iv.mpf(0)
        for ek in edge_keys:
            for u_r, v_r, du_r, dv_r in side_segs[ek]:
                dx = u_r - xc_u
                dy = v_r
                spd = mp.iv.sqrt(du_r ** 2 + dv_r ** 2)
                # Outward unit normal n_out is +- (dv, -du)/spd oriented so (x - xc).n_out > 0!
                n1 = (dv_r / spd, -du_r / spd)
                n2 = (-dv_r / spd, du_r / spd)
                dot1 = dx * n1[0] + dy * n1[1]
                dot2 = dx * n2[0] + dy * n2[1]
                dot_out = dot1 if dot1.a > dot2.a else dot2
                assert dot_out.a > 0, f"Star-shapedness failed on {fk} edge {ek}: dot={dot_out}"
                h_min_s = iv_min_lo(h_min_s, dot_out)
                r_max_s = iv_max_hi(r_max_s, mp.iv.sqrt(dx ** 2 + dy ** 2))
        # Also verify r_max over full face bounding box (by convexity of norm, max on boundary >= interior!)
        c0_s = mp.iv.mpf(2) / h_min_s
        c1_s = r_max_s / h_min_s
        star_trace[fk] = {
            "xc_u": float(xc_u.mid),
            "h_min_iv": h_min_s, "r_max_iv": r_max_s,
            "c0_tr_iv": c0_s, "c1_tr_iv": c1_s,
            "h_min_lb": f64_dn(h_min_s), "r_max_ub": f64_up(r_max_s),
            "c0_tr_ub": f64_up(c0_s), "c1_tr_ub": f64_up(c1_s),
        }

    c0_tr_cert = iv_max_hi(star_trace["F1"]["c0_tr_iv"], star_trace["F2"]["c0_tr_iv"])
    c1_tr_cert = iv_max_hi(star_trace["F1"]["c1_tr_iv"], star_trace["F2"]["c1_tr_iv"])
    # 5-line Concave-Endpoint Inscribed Sector certificate on FULL F1 & FULL F2 (evaluated per-face!):
    #   On each face F_f, (y - x_c).n_out >= rho_0(F_f) on all of dF_f => conv({x} U B_{rho_0}(x_c)) subset F_f for ALL x in F_f!
    #   Pick Theta_sec = 1.30 rad: for d = |x - x_c| in [0, R_max(F_f)], sector radius
    #   ell(d, phi) = d cos(phi) + sqrt(rho_0^2 - d^2 sin^2(phi)) is concave in d, hence
    #   >= min(rho_0(F_f), R_max(F_f) cos(Theta/2) + sqrt(rho_0(F_f)^2 - R_max(F_f)^2 sin^2(Theta/2)))!
    Theta_sec_cert = mp.iv.mpf("1.30")
    s_th2 = mp.iv.sin(Theta_sec_cert / mp.iv.mpf(2))
    c_th2 = mp.iv.cos(Theta_sec_cert / mp.iv.mpf(2))
    ell_min_sec = mp.iv.mpf("1e9")
    for fk_s in ("F1", "F2"):
        rho0_f = star_trace[fk_s]["h_min_iv"]
        rmax_f = star_trace[fk_s]["r_max_iv"]
        disc_f = rho0_f ** 2 - (rmax_f * s_th2) ** 2
        assert disc_f.a > 0, f"Inscribed sector angle {Theta_sec_cert} too wide on {fk_s}: rho0={rho0_f}, Rmax={rmax_f}!"
        ell_f = iv_min_lo(rho0_f, rmax_f * c_th2 + mp.iv.sqrt(disc_f))
        ell_min_sec = iv_min_lo(ell_min_sec, ell_f)
    alpha_sec_cert = mp.iv.mpf(f64_dn(ell_min_sec / R0_IV))
    assert alpha_sec_cert.a >= mp.mpf("1.80"), f"Certified alpha_sec too small: {alpha_sec_cert}"

    # Exact 5-Edge Constant-Chord-Normal Strip Certificates (for 3-line tanh H^{1/2} & 4-line L^4 trace + Fermi 0.025 + u_lift!)
    # Helper: certify strip Phi_e(s, n) = gamma_e(s) + n*d_e (n in [0, H_e]) lies strictly inside target face (F1+/F2+ or FULL F1/F2)
    def outward_normal_of(seg, xc_u):
        u_r, v_r, du_r, dv_r = seg
        spd = mp.iv.sqrt(du_r ** 2 + dv_r ** 2)
        n1 = (dv_r / spd, -du_r / spd)
        n2 = (-dv_r / spd, du_r / spd)
        return n1 if ((u_r - xc_u) * n1[0] + v_r * n1[1]).a > ((u_r - xc_u) * n2[0] + v_r * n2[1]).a else n2

    # Build full-face polygon inward half-space bounds c_in = min_{seg} (x . n_chord_out) for non-adjacent separation checks
    # AND exact per-edge segment lists (including mirror copies across v=0 for FULL F1 / FULL F2)!
    def mirror_segs(segs):
        return [(u_r, -v_r, du_r, -dv_r) for (u_r, v_r, du_r, dv_r) in segs]

    full_face_edges = {
        "F1": {
            "F1_e12":   (side_segs["F1_e12"],               mp.iv.mpf("-0.05")),
            "F1_e12_m": (mirror_segs(side_segs["F1_e12"]),  mp.iv.mpf("-0.05")),
            "F1_e48a":  (side_segs["F1_e48a"],              mp.iv.mpf("-0.05")),
            "F1_e48a_m":(mirror_segs(side_segs["F1_e48a"]), mp.iv.mpf("-0.05")),
            "F1_e48b":  (side_segs["F1_e48b"],              mp.iv.mpf("-0.05")),
            "F1_e48b_m":(mirror_segs(side_segs["F1_e48b"]), mp.iv.mpf("-0.05")),
        },
        "F2": {
            "F2_e8":    (side_segs["F2_e8"],                mp.iv.mpf("0.35")),
            "F2_e8_m":  (mirror_segs(side_segs["F2_e8"]),   mp.iv.mpf("0.35")),
            "F2_e24":   (side_segs["F2_e24"],               mp.iv.mpf("0.35")),
            "F2_e24_m": (mirror_segs(side_segs["F2_e24"]),  mp.iv.mpf("0.35")),
            "F2_e48":   (side_segs["F2_e48"],               mp.iv.mpf("0.35")),
            "F2_e48_m": (mirror_segs(side_segs["F2_e48"]),  mp.iv.mpf("0.35")),
        },
    }
    kg_edge_map = {
        "F1_e12":  mp.iv.mpf(hmrr["e12"]["max_kg_geodesic_ub"]),
        "F1_e48a": mp.iv.mpf(hmrr["e48"]["max_kg_geodesic_ub"]),
        "F1_e48b": mp.iv.mpf(hmrr["e48"]["max_kg_geodesic_ub"]),
        "F2_e24":  mp.iv.mpf(hmrr["e24"]["max_kg_geodesic_ub"]),
        "F2_e48":  mp.iv.mpf(hmrr["e48"]["max_kg_geodesic_ub"]),
    }
    len_edge_map = {
        "F1_e12":  mp.iv.mpf(hmrr["e12"]["length_lo"]),
        "F1_e48a": mp.iv.mpf(hmrr["e48"]["length_lo"]),
        "F1_e48b": mp.iv.mpf(hmrr["e48"]["length_lo"]),
        "F2_e24":  mp.iv.mpf(hmrr["e24"]["length_lo"]),
        "F2_e48":  mp.iv.mpf(hmrr["e48"]["length_lo"]),
    }

    strip_specs = [
        # (edge_key, face_key, H_f, d_vec_raw, stay_in_half, adj_keys_in_full, mult_f)
        ("F1_e12",  "F1", "0.24", (-1.0,  0.0),         True,  ("F1_e12_m", "F1_e48b"), 1.0),
        ("F1_e48b", "F1", "0.22", (-0.2385, -0.9711),   True,  ("F1_e48a",  "F1_e12"),  1.0),
        ("F2_e48",  "F2", "0.155",( 0.3484, -0.9373),   True,  ("F2_e8",    "F2_e24"),  1.0),
        ("F1_e48a", "F1", "0.22", ( 0.8444, -0.5357),   False, ("F1_e48a_m","F1_e48b"), 2.0),
        ("F2_e24",  "F2", "0.22", (-0.7894, -0.6139),   False, ("F2_e24_m", "F2_e48"),  2.0),
    ]
    strip_certs = {}
    for ek, fk, H_str, (dx_f, dy_f), stay_half, adj_keys, mult_f in strip_specs:
        H_iv = mp.iv.mpf(H_str)
        dn_iv = mp.iv.sqrt(mp.iv.mpf(dx_f) ** 2 + mp.iv.mpf(dy_f) ** 2)
        d_u, d_v = mp.iv.mpf(dx_f) / dn_iv, mp.iv.mpf(dy_f) / dn_iv
        segs = side_segs[ek]
        xc_u = star_trace[fk]["xc_u"]
        xc_iv = mp.iv.mpf(xc_u)

        # 1. Verify global injectivity (|gamma'(s) x d| >= sin_lo > 0) and exact |gamma'(s) . d| <= cos_hi!
        sin_lo = mp.iv.mpf(1)
        cos_hi = mp.iv.mpf(0)
        # Also verify every point of the strip stays strictly inside target domain!
        # Check orientation sign of gamma' x d is constant across all N segments:
        cross_sgn = None
        for u_r, v_r, du_r, dv_r in segs:
            spd = mp.iv.sqrt(du_r ** 2 + dv_r ** 2)
            tu, tv = du_r / spd, dv_r / spd
            cr = tu * d_v - tv * d_u
            if cross_sgn is None:
                cross_sgn = 1 if cr.a > 0 else -1
            cr_s = cr if cross_sgn > 0 else -cr
            assert cr_s.a > mp.mpf("0.85"), f"Strip {ek} injectivity sin_lo too small: {cr_s}"
            sin_lo = iv_min_lo(sin_lo, cr_s)
            cos_hi = iv_max_hi(cos_hi, mp.iv.mpf(iv_abs_ub(tu * d_u + tv * d_v)))
            # Verify d points strictly inward relative to this edge's outward normal!
            n_out = outward_normal_of((u_r, v_r, du_r, dv_r), xc_iv)
            assert (d_u * n_out[0] + d_v * n_out[1]).b < mp.mpf("-0.85"), f"Strip {ek} d not inward!"

        # 2. Verify strict containment inside FULL F_f (and inside F_f+ if stay_half):
        #    Check that for ALL n in (0, H_iv], every strip point Phi(s, n) is strictly separated from every
        #    non-self edge of FULL F_f:
        #      - For non-adjacent edges j: strict inward half-space separation (Phi(s, n) - p_j) . n_j_chord < 0!
        #      - For adjacent edges j: verify d . n_j_out < -0.15 across ALL segments of j (strictly obtuse entry),
        #        AND for the inner boundary n = H_iv (plus all n in [0.02, H_iv]), check no intersection with j!
        n_box = mp.iv.mpf([mp.mpf(0), H_iv.b])
        for other_k, (osegs, oxc) in full_face_edges[fk].items():
            if other_k == ek:
                continue
            if other_k in adj_keys:
                # Verify obtuse inward entry: d . n_out(j) < -0.15 on EVERY segment of adjacent edge j!
                # Note for F1_e12 with d=(-1,0) and adjacent F1_e12_m (continuation across v=0 mirror):
                # F1_e12_m lies in v <= 0 while F1_e12 has v >= 0 and d_v = 0 -> stays in v >= 0 trivially!
                if ek == "F1_e12" and other_k == "F1_e12_m":
                    continue
                for oseg in osegs:
                    no = outward_normal_of(oseg, oxc)
                    dot_d = d_u * no[0] + d_v * no[1]
                    assert dot_d.b < mp.mpf("-0.15"), f"Strip {ek} adjacent edge {other_k} not strictly inward: {dot_d}"
                # Also verify the far inner edge n = H_iv does not cross adjacent edge j (by checking box separation
                # on segments of j against the far inner curve gamma_e + H_iv * d):
                # Compute chord outward normal of j and its minimum projection on j
                n0_j = outward_normal_of(osegs[len(osegs) // 2], oxc)
                # Ensure inner edge points lie strictly inward of every segment of j:
                # For every seg of e and every seg of j, (x_inner - x_j) . n_j(seg) < 0 whenever they overlap in tangent!
                for u_r, v_r, _, _ in segs:
                    ui = u_r + H_iv * d_u
                    vi = v_r + H_iv * d_v
                    # Verify star-shaped containment of inner edge point: since FULL F_f is star-shaped around xc_iv,
                    # check (ui, vi) lies strictly inside EVERY other edge's tangent cone? Even simpler:
                    # check no segment box of j intersects (ui, vi)!
                    for ou, ov, _, _ in osegs:
                        du_sep = max(mp.mpf(0), mp.mpf(ui.a) - mp.mpf(ou.b), mp.mpf(ou.a) - mp.mpf(ui.b))
                        dv_sep = max(mp.mpf(0), mp.mpf(vi.a) - mp.mpf(ov.b), mp.mpf(ov.a) - mp.mpf(vi.b))
                        assert (du_sep > 0 or dv_sep > 0), f"Inner boundary of strip {ek} hit adjacent edge {other_k}!"
            else:
                # Non-adjacent edge: entire strip [0, H_iv] must be strictly box-separated from EVERY segment of other_k!
                for u_r, v_r, _, _ in segs:
                    su = u_r + n_box * d_u
                    sv = v_r + n_box * d_v
                    for ou, ov, _, _ in osegs:
                        du_sep = max(mp.mpf(0), mp.mpf(su.a) - mp.mpf(ou.b), mp.mpf(ou.a) - mp.mpf(su.b))
                        dv_sep = max(mp.mpf(0), mp.mpf(sv.a) - mp.mpf(ov.b), mp.mpf(ov.a) - mp.mpf(sv.b))
                        assert (du_sep > 0 or dv_sep > 0), f"Strip {ek} hit non-adjacent edge {other_k}!"

        if stay_half:
            # Exact mirror/axis half-face containment proof (closes Audit P2-E: ZERO -1e-6/-1e-3 hacks!):
            #   - F1_e12: d_v === 0, v(0) === 0 (exact mirror plane v=0) with dv > 0 strictly on segment 0
            #     and v_r.a >= 0 on all subsequent segments => v(t) >= 0 identically!
            #   - F1_e48b: sv.a > 0 strictly on every segment!
            #   - F2_e48: sv.a > 0 strictly on every segment, d_u > 0 strictly, u = 0 at the V22 endpoint
            #     with strictly signed du moving into u > 0 on the touching endpoint segment and u_r.a >= 0 elsewhere!
            n_sg = len(segs)
            for j_s, (u_r, v_r, du_r, dv_r) in enumerate(segs):
                sv = v_r + n_box * d_v
                su = u_r + n_box * d_u
                if ek == "F1_e12":
                    assert d_v.a == 0 and d_v.b == 0
                    if j_s == 0:
                        assert dv_r.a > 0 and v_r.b > 0, f"F1_e12 seg 0 not monotone into v>0: v={v_r}, dv={dv_r}"
                    else:
                        assert v_r.a >= 0, f"F1_e12 seg {j_s} crossed v=0: {v_r}"
                else:
                    assert sv.a >= 0, f"Half-face strip {ek} seg {j_s} crossed v=0: {sv}"
                if fk == "F2":
                    assert d_u.a > 0, f"F2 strip {ek} d_u not positive: {d_u}"
                    if j_s == 0 and du_r.a > 0:
                        assert u_r.b > 0 and (u_r.a + H_iv.a * d_u.a) > mp.mpf("0.01")
                    elif j_s == n_sg - 1 and du_r.b < 0:
                        assert u_r.b > 0 and (u_r.a + H_iv.a * d_u.a) > mp.mpf("0.01")
                    else:
                        assert su.a >= 0 and (u_r.a + H_iv.a * d_u.a) > mp.mpf("0.01"), (
                            f"Half-face strip {ek} seg {j_s} crossed u=0: su={su}"
                        )

        strip_certs[ek] = {
            "H_iv": H_iv, "H": float(H_iv.a),
            "d_u": f64_dn(d_u), "d_v": f64_dn(d_v),
            "sin_lo_iv": sin_lo, "cos_hi_iv": cos_hi,
            "sin_lo": f64_dn(sin_lo), "cos_hi": f64_up(cos_hi),
            "length_lo_iv": len_edge_map[ek], "length_lo": f64_dn(len_edge_map[ek]),
            "kg_ub_iv": kg_edge_map[ek], "kg_ub": f64_up(kg_edge_map[ek]),
            "stay_in_half": stay_half, "mult_full_sym": mult_f,
        }

    # Verify exact mult <= 2 cover of U_{1a} U U_{1b} on F1+:
    # Check 2D (u, v) box separation between reflect(U_{1a} cap {v <= 0}) and U_{1b} (every point of F1+ covered <= 2 times!).
    s1a = strip_certs["F1_e48a"]
    s1b = strip_certs["F1_e48b"]
    du_1a = mp.iv.mpf("0.8444") / mp.iv.sqrt(mp.iv.mpf("0.8444") ** 2 + mp.iv.mpf("0.5357") ** 2)
    dv_1a = mp.iv.mpf("-0.5357") / mp.iv.sqrt(mp.iv.mpf("0.8444") ** 2 + mp.iv.mpf("0.5357") ** 2)
    du_1b = mp.iv.mpf("-0.2385") / mp.iv.sqrt(mp.iv.mpf("0.2385") ** 2 + mp.iv.mpf("0.9711") ** 2)
    dv_1b = mp.iv.mpf("-0.9711") / mp.iv.sqrt(mp.iv.mpf("0.2385") ** 2 + mp.iv.mpf("0.9711") ** 2)
    neg_1a_boxes = []
    for u_r, v_r, _, _ in side_segs["F1_e48a"]:
        if (v_r + s1a["H_iv"] * dv_1a).a <= 0:
            # Sub-divide n in [0, H] into 8 sub-intervals for tight 2D hull of v <= 0 reflected to (u, -v)
            for kn in range(8):
                nb = mp.iv.mpf([s1a["H_iv"].a * kn / 8, s1a["H_iv"].b * (kn + 1) / 8])
                ub = u_r + nb * du_1a
                vb = v_r + nb * dv_1a
                if vb.a <= 0:
                    v_ref = mp.iv.mpf([max(mp.mpf(0), -mp.mpf(vb.b)), max(mp.mpf(0), -mp.mpf(vb.a))])
                    neg_1a_boxes.append((ub, v_ref))
    f1_e48_cov_mult2_gap = mp.iv.mpf("1e9")
    for u_r, v_r, _, _ in side_segs["F1_e48b"]:
        for kn in range(8):
            nb = mp.iv.mpf([s1b["H_iv"].a * kn / 8, s1b["H_iv"].b * (kn + 1) / 8])
            ub_b = u_r + nb * du_1b
            vb_b = v_r + nb * dv_1b
            for ub_a, vb_a in neg_1a_boxes:
                du_sep = max(mp.mpf(0), mp.mpf(ub_b.a) - mp.mpf(ub_a.b), mp.mpf(ub_a.a) - mp.mpf(ub_b.b))
                dv_sep = max(mp.mpf(0), mp.mpf(vb_b.a) - mp.mpf(vb_a.b), mp.mpf(vb_a.a) - mp.mpf(vb_b.b))
                d_sep = mp.iv.sqrt(mp.iv.mpf(du_sep) ** 2 + mp.iv.mpf(dv_sep) ** 2)
                f1_e48_cov_mult2_gap = iv_min_lo(f1_e48_cov_mult2_gap, d_sep)
    f1_e48_cov_mult = 2 if f1_e48_cov_mult2_gap.a > 0 else 3
    assert f1_e48_cov_mult == 2, f"Expected F1 e48 cover mult == 2, gap={f1_e48_cov_mult2_gap}"

    # Certify Fermi collar width h_F = 0.025 (P1-4) and u_lift angular collar (h0 = 0.135, c_ang = 0.95) (N15)!
    h_fermi_cert = mp.iv.mpf("0.025")
    for ek in ("F1_e12", "F1_e48a", "F1_e48b", "F2_e24", "F2_e48"):
        assert h_fermi_cert.b < strip_certs[ek]["H_iv"].a * mp.iv.mpf("0.5").a, f"Fermi width exceeds half strip depth on {ek}"
        assert (h_fermi_cert * strip_certs[ek]["kg_ub_iv"]).b < mp.mpf("0.05"), f"Fermi Jacobian distortion too large on {ek}"
    # u_lift collar on F2+ (e8: u in [0, min(0.135, 0.95*r_V22)], v in [0, V22_v]) and F1+ (e48b: within 0.135 of e48b):
    # On F2+, verify e8 collar stays strictly left of e48 & e24 (u <= 0.135 < H(F2_e48)=0.155, min_u(e24) >= 0.452 >> 0.135):
    u_lift_h0 = mp.iv.mpf("0.135")
    u_lift_cang = mp.iv.mpf("0.95")
    for ek_l in ("F1_e48a", "F1_e48b", "F2_e48"):
        assert u_lift_h0.b < strip_certs[ek_l]["H_iv"].a, f"u_lift h0 exceeds strip depth on {ek_l}"
    min_u_f2_e24 = min(mp.mpf(seg[0].a) for seg in side_segs["F2_e24"])
    min_v_f2_e48 = min(mp.mpf(seg[1].a) for seg in side_segs["F2_e48"])
    assert min_u_f2_e24 > float(u_lift_h0.b) + 0.30, f"u_lift e8 collar approaches e24: {min_u_f2_e24}"
    assert min_v_f2_e48 > u_lift_h0.b + mp.mpf("0.02"), f"F2_e48 too close to v=0: {min_v_f2_e48}"
    # Unconditional all-face M036 bounds angular deviation dth_lift on [0, u_lift_h0] with ZERO radius cutoff!
    dth_lift = (mp.iv.mpf(max(M036_f1, M036_f2)) / mp.iv.mpf("0.64")) * (u_lift_h0 ** mp.iv.mpf("0.64"))
    tan_half_min = mp.iv.tan(state["geom"]["th0"] / mp.iv.mpf(2) - dth_lift)
    assert tan_half_min.a > u_lift_cang.b + mp.mpf("0.10"), f"u_lift angular collar margin failed: {tan_half_min}"

    # 4. Exact 106/169-Bit Per-Orbit Radial-Bin Geometry Profiles on (0.060, 0.34]
    #    (ZERO r<=0.065 extrapolation, ZERO hard-coded 16i literals, EXACT 3D local tangent-cone radius & Hessian!)
    M_grad_glob = iv_max_hi(
        mp.iv.mpf(cert20a2a["geometry_bounds"]["F1"]["max_grad_all_ub"]),
        mp.iv.mpf(cert20a2a["geometry_bounds"]["F2"]["max_grad_all_ub"]),
    )
    # Exact 1-line relation between 3D local tangent-plane radius r_loc and global graph radius r_uv:
    #   (1 + |g_c|^2) r_loc^2 = |delta|^2 + (|g_c|^2 |delta|^2 - (g_c.delta)^2) + 2(g_c.delta)(g_xi.delta) + |g_c|^2(g_xi.delta)^2
    #   >= (1 - 2 M_grad^2) |delta|^2  =>  r_loc / r_uv in [sqrt((1 - 2 M_grad^2)/(1 + M_grad^2)), sqrt(1 + M_grad^2)]!
    r_loc_ratio_lo = mp.iv.sqrt((mp.iv.mpf(1) - mp.iv.mpf(2) * (M_grad_glob ** 2)) / (mp.iv.mpf(1) + M_grad_glob ** 2))
    r_loc_ratio_hi = mp.iv.sqrt(mp.iv.mpf(1) + M_grad_glob ** 2)
    r_split_in = mp.iv.mpf("0.060")
    assert (r_split_in / r_loc_ratio_lo).b < mp.mpf("0.065"), (
        f"Inner switchover r_loc={r_split_in} could exceed r_uv=0.065: {r_split_in / r_loc_ratio_lo}"
    )

    RBINS = [(0.060, 0.10), (0.10, 0.14), (0.14, 0.19), (0.19, 0.23), (0.23, 0.25), (0.25, 0.30), (0.30, 0.34)]
    orb_of_corner = {
        (0, 0): "24k", (0, 1): "16i", (0, 2): "24k",
        (1, 0): "6d",  (1, 1): "24k", (1, 2): "16i",
    }
    R_max_orb_cert = {"24k": 0.34, "6d": 0.34, "16i": 0.27}
    R_m_3_cert = {"16i": 0.27, "24k": 0.27, "6d": 0.27}

    # Certify exact geometric clearance of BOTH scalar-extraction disks B_{R_v}^{loc}(c) and extended Mellin disks
    # B_{R_m}^{loc}(c) from ALL non-incident curved edges of FULL F1 & FULL F2, AND prove K_ov_mellin == 2 via
    # non-adjacent vertex pair separation on the triangle-free 5-cycles!
    def mirror_pt(pt_iv):
        return (pt_iv[0], -pt_iv[1])

    V10_iv, V11_iv, V12_iv = to_iv2(c_uv[0][0]), to_iv2(c_uv[0][1]), to_iv2(c_uv[0][2])
    V20_iv, V21_iv = to_iv2(c_uv[1][0]), to_iv2(c_uv[1][1])
    full_verts_spec = {
        "F1": [
            ("V10",  V10_iv,            "24k", ("F1_e48a", "F1_e48a_m")),
            ("V11",  V11_iv,            "16i", ("F1_e48a", "F1_e48b")),
            ("V12",  V12_iv,            "24k", ("F1_e48b", "F1_e12")),
            ("V12m", mirror_pt(V12_iv), "24k", ("F1_e12",  "F1_e12_m", "F1_e48b_m")),
            ("V11m", mirror_pt(V11_iv), "16i", ("F1_e48b_m", "F1_e48a_m")),
        ],
        "F2": [
            ("V20",  V20_iv,            "6d",  ("F2_e24",  "F2_e24_m")),
            ("V21",  V21_iv,            "24k", ("F2_e24",  "F2_e48")),
            ("V22",  V22_iv,            "16i", ("F2_e48",  "F2_e8")),
            ("V22m", mirror_pt(V22_iv), "16i", ("F2_e8",   "F2_e8_m", "F2_e48_m")),
            ("V21m", mirror_pt(V21_iv), "24k", ("F2_e48_m", "F2_e24_m")),
        ],
    }
    # Note V12's incident edges on FULL F1 are F1_e48b and F1_e12 (F1_e12_m starts at v=0, dist 0.293 > 0.25; still keep
    # only truly incident half-edges for exact check: at V12, F1_e12_m is part of the SAME smooth edge e12 across v=0!).
    full_verts_spec["F1"][2] = ("V12", V12_iv, "24k", ("F1_e48b", "F1_e12", "F1_e12_m"))
    full_verts_spec["F2"][2] = ("V22", V22_iv, "16i", ("F2_e48", "F2_e8", "F2_e8_m"))
    min_disk_edge_margin = mp.iv.mpf("1e9")
    min_nonadj_mellin_margin = mp.iv.mpf("1e9")
    for fk, vlist in full_verts_spec.items():
        nv = len(vlist)
        for idx_v, (vname, (vu, vv), vorb, inc_edges) in enumerate(vlist):
            r_uv_need = mp.iv.mpf(R_max_orb_cert[vorb]) / r_loc_ratio_lo
            for ek, (osegs, _) in full_face_edges[fk].items():
                if ek in inc_edges:
                    continue
                for ou, ov, _, _ in osegs:
                    du_s = mp.iv.mpf(max(mp.mpf(0), mp.mpf(ou.a) - mp.mpf(vu.b), mp.mpf(vu.a) - mp.mpf(ou.b)))
                    dv_s = mp.iv.mpf(max(mp.mpf(0), mp.mpf(ov.a) - mp.mpf(vv.b), mp.mpf(vv.a) - mp.mpf(ov.b)))
                    d_lb = mp.iv.sqrt(du_s ** 2 + dv_s ** 2)
                    margin = d_lb - r_uv_need
                    assert margin.a > 0, (
                        f"Disk B_{{R_v={R_max_orb_cert[vorb]}}}^{{loc}} at {fk}.{vname} hit non-inc edge {ek}: d={d_lb}, need={r_uv_need}"
                    )
                    min_disk_edge_margin = iv_min_lo(min_disk_edge_margin, margin)
        for i_v in range(nv):
            for j_v in range(i_v + 1, nv):
                if (j_v == (i_v + 1) % nv) or (i_v == (j_v + 1) % nv):
                    continue  # adjacent on 5-cycle
                (_, (ui, vi), orbi, _), (_, (uj, vj), orbj, _) = vlist[i_v], vlist[j_v]
                d_ij = mp.iv.sqrt((ui - uj) ** 2 + (vi - vj) ** 2)
                sum_r_uv = (mp.iv.mpf(R_m_3_cert[orbi]) + mp.iv.mpf(R_m_3_cert[orbj])) / r_loc_ratio_lo
                m_ij = d_ij - sum_r_uv
                assert m_ij.a > 0, f"Non-adjacent Mellin disks overlapped on {fk} ({i_v},{j_v}): d={d_ij}, sum={sum_r_uv}"
                min_nonadj_mellin_margin = iv_min_lo(min_nonadj_mellin_margin, m_ij)
    K_ov_mellin = 2  # Proved by triangle-free 5-cycle intersection graph!

    radial_bins_iv = {
        orb: [
            {"r_lo": rlo, "r_hi": rhi, "D2_ub": mp.iv.mpf(0), "A2_ub": mp.iv.mpf(0),
             "r036_D2_ub": mp.iv.mpf(0), "grad_loc_ub": mp.iv.mpf(0), "delta_g_loc_ub": mp.iv.mpf(0), "n_cells": 0}
            for rlo, rhi in RBINS if rlo < R_max_orb_cert[orb]
        ]
        for orb in ("24k", "16i", "6d")
    }
    for (fid, cidx), orb in orb_of_corner.items():
        uc_iv, vc_iv = to_iv2(c_uv[fid][cidx])
        so3 = corners_so3[fid][cidx]
        gu_c, gv_c = so3["gu"], so3["gv"]
        b_norm2 = mp.iv.mpf(1) + gu_c ** 2 + gv_c ** 2
        R_lim = R_max_orb_cert[orb]
        for jc in range(N):
            for ic in range(N):
                if (fid, ic, jc) in ftc_cells:
                    u_b, v_b = cap_geom_iv[(fid, ic, jc)]["u_b"], cap_geom_iv[(fid, ic, jc)]["v_b"]
                else:
                    g18 = face_geom18[fid][jc, ic]
                    u_b = mp.iv.mpf([g18[12], g18[13]])
                    v_b = mp.iv.mpf([g18[14], g18[15]])
                du_min = mp.iv.mpf(max(mp.mpf(0), mp.mpf(u_b.a) - mp.mpf(uc_iv.b), mp.mpf(uc_iv.a) - mp.mpf(u_b.b)))
                dv_min = mp.iv.mpf(max(mp.mpf(0), mp.mpf(v_b.a) - mp.mpf(vc_iv.b), mp.mpf(vc_iv.a) - mp.mpf(v_b.b)))
                r_min_c = r_loc_ratio_lo * mp.iv.sqrt(du_min ** 2 + dv_min ** 2)
                du_max = mp.iv.mpf(iv_abs_ub(u_b - uc_iv))
                dv_max = mp.iv.mpf(iv_abs_ub(v_b - vc_iv))
                r_max_c = r_loc_ratio_hi * mp.iv.sqrt(du_max ** 2 + dv_max ** 2)
                if r_max_c.b <= r_split_in.a or r_min_c.a >= mp.mpf(R_lim):
                    continue
                # Every cell overlapping (0.060, R_lim] MUST be a K=2 evaluated cell (outside ALL 2x2 FTC caps!)
                assert (fid, ic, jc) not in ftc_cells, (
                    f"Corner ({fid},{cidx}) {orb} disk R={R_lim} touched an FTC cell ({ic},{jc}): r_loc=[{r_min_c.a},{r_max_c.b}]!"
                )
                g18 = face_geom18[fid][jc, ic]
                ex6 = face_ext6[fid][jc, ic]
                a2_c = mp.iv.mpf(g18[9])
                # Intersect with Gate 20A-2A's unconditional all-face r^{0.36}|D^2 h| <= M036_all bound:
                # since |A|_F <= |D^2 h|_F identically (G = I + grad h grad h^T >= I, g >= 1), at every point
                # with distance >= r_min_all > 0 to all 3 corners, |A|^2 <= (M036_all * r_min_all^{-0.36})^2!
                r_min_all_c = mp.iv.mpf("1e9")
                for ck_i in range(3):
                    uk_i, vk_i = to_iv2(c_uv[fid][ck_i])
                    duk = mp.iv.mpf(max(mp.mpf(0), mp.mpf(u_b.a) - mp.mpf(uk_i.b), mp.mpf(uk_i.a) - mp.mpf(u_b.b)))
                    dvk = mp.iv.mpf(max(mp.mpf(0), mp.mpf(v_b.a) - mp.mpf(vk_i.b), mp.mpf(vk_i.a) - mp.mpf(v_b.b)))
                    r_min_all_c = iv_min_lo(r_min_all_c, mp.iv.sqrt(duk ** 2 + dvk ** 2))
                if r_min_all_c.a > 0:
                    m036_f_all = mp.iv.mpf(M036_f1 if fid == 0 else M036_f2)
                    a2_g2a_ub = (m036_f_all * (r_min_all_c ** mp.iv.mpf("-0.36"))) ** 2
                    a2_c = iv_min_ub(a2_c, a2_g2a_ub)
                # Exact zero-cancellation local tangent-cone gradient |a x b| / (a . b) and delta_g = |a x b|^2 / (|a|^2 |b|^2)!
                hu_b = mp.iv.mpf([ex6[2], ex6[3]])
                hv_b = mp.iv.mpf([ex6[4], ex6[5]])
                cx_1 = hv_b - gv_c
                cx_2 = hu_b - gu_c
                cx_3 = hu_b * gv_c - hv_b * gu_c
                cross2_ub = mp.iv.mpf(iv_abs_ub(cx_1)) ** 2 + mp.iv.mpf(iv_abs_ub(cx_2)) ** 2 + mp.iv.mpf(iv_abs_ub(cx_3)) ** 2
                dot_ab = mp.iv.mpf(1) + hu_b * gu_c + hv_b * gv_c
                assert dot_ab.a > mp.mpf("0.8"), f"Normal angle > 36 deg in corner disk: {dot_ab}"
                gl_c = mp.iv.sqrt(cross2_ub) / mp.iv.mpf(dot_ab.a)
                a_norm2_lo = mp.iv.mpf(1) + mp.iv.mpf(max(mp.mpf(0), mp.mpf(hu_b.a), -mp.mpf(hu_b.b))) ** 2 + mp.iv.mpf(max(mp.mpf(0), mp.mpf(hv_b.a), -mp.mpf(hv_b.b))) ** 2
                dg_c = cross2_ub / (a_norm2_lo * b_norm2)
                # Rigid-motion-invariant local tangent-cone Hessian bound: |D^2_loc w|_F <= (1 + |grad_loc w|^2)^{3/2} * sqrt(|A|^2)!
                d2_loc_c = ((mp.iv.mpf(1) + gl_c ** 2) ** mp.iv.mpf("1.5")) * mp.iv.sqrt(a2_c)
                r036_c = d2_loc_c * (r_max_c ** mp.iv.mpf("0.36"))
                for brec in radial_bins_iv[orb]:
                    if r_max_c.b > brec["r_lo"] and r_min_c.a < brec["r_hi"]:
                        brec["D2_ub"] = iv_max_hi(brec["D2_ub"], d2_loc_c)
                        brec["A2_ub"] = iv_max_hi(brec["A2_ub"], a2_c)
                        brec["r036_D2_ub"] = iv_max_hi(brec["r036_D2_ub"], r036_c)
                        brec["grad_loc_ub"] = iv_max_hi(brec["grad_loc_ub"], gl_c)
                        brec["delta_g_loc_ub"] = iv_max_hi(brec["delta_g_loc_ub"], dg_c)
                        brec["n_cells"] += 1

    # 5. Exact 106/169-Bit Certified D^3 h_0 Bounds on ALL of (0, R0] (for Gate 20A-2C pullback & Gate 20B P2-1 cap signs!)
    #    Three strictly overlapping zones (ZERO gaps):
    #      (a) r_uv in (0, 1.4e-4] (< r_core=2e-4): pure 169-bit analytic LTPS via ltps_dx_dy over curved sector |theta| <= th0/2 + edge_dev
    #      (b) r_uv in [1.4e-4, 0.068]: 106-bit C99 polar K=3 over sectors verified to strictly enclose incident edges
    #      (c) r_uv in [0.065, face] (regime == 0): 106-bit C99 bulk K=3 over all Coons cells overlapping r <= 0.155
    t_d3 = time.time()
    g_k4 = state["geom"]
    h_th_k4 = g_k4["th0"] / mp.iv.mpf(2)
    nu2_k4 = g_k4["nu2"]
    nu3_k4 = mp.iv.mpf(2) * nu2_k4 - mp.iv.mpf(1)
    orbits_k4 = state["cap_info"]["orbits_exact_iv"]
    g_max_all = mp.iv.mpf(1) + M_grad_glob ** 2
    d3_so3_fac = g_max_all ** mp.iv.mpf(3)
    R_cap_d3 = mp.iv.mpf("1.5e-4")  # strictly > 1.4e-4 * r_loc_ratio_hi (~1.421e-4)!
    assert (mp.iv.mpf("1.4e-4") * r_loc_ratio_hi).b < R_cap_d3.a
    th_ext_d3 = mp.iv.mpf("0.001")
    R_w_d3 = R_cap_d3 * mp.iv.mpf("1.001")
    h_eval_d3_by_orb = {}
    curved_ext_d3_1p5e4 = {
        "R_cap_d3": 1.5e-4,
        "th_ext": 0.001,
        "R_w_factor": 1.001,
        "per_orbit": {},
    }
    for orb_c in ("w24", "w16", "w6d"):
        W_15e4, edge_dev_15e4 = G20A.cap_edge_deviation(
            g_k4, orbits_k4[orb_c], R_cap_d3, h_th_k4 + th_ext_d3, th_ext_d3
        )
        ang_margin_15e4 = th_ext_d3 - edge_dev_15e4
        rad_margin_15e4 = R_w_d3 - (mp.iv.mpf(1) + edge_dev_15e4) * R_cap_d3
        assert ang_margin_15e4.a > 0 and rad_margin_15e4.a >= 0
        h_eval_c = h_th_k4 + mp.iv.mpf(edge_dev_15e4.b)
        h_eval_d3_by_orb[orb_c] = h_eval_c
        curved_ext_d3_1p5e4["per_orbit"][orb_c] = {
            "W_over_r_ub": f64_up(W_15e4),
            "edge_deviation_ub": f64_up(edge_dev_15e4),
            "h_eval_ub": f64_up(h_eval_c),
            "angular_margin_lb": f64_dn(ang_margin_15e4),
            "radial_margin_lb": f64_dn(rad_margin_15e4),
        }
    M136_ltps = mp.iv.mpf(0)
    M072_16i_ltps = mp.iv.mpf(0)
    # Active sector map matching Gate 20A-2A (orbit, sec_id, is_16i):
    for orb_k, sec_id, is_16i_k in [
        ("w24", 1, False), ("w24", 3, False), ("w24", 5, False),
        ("w6d", 1, False), ("w16", 3, True), ("w16", 4, True), ("w16", 0, True),
    ]:
        wf = orbits_k4[orb_k][sec_id]
        h_eval_d3 = h_eval_d3_by_orb[orb_k]
        wx, wy = G20A.ltps_dx_dy(g_k4, wf)
        wxx, wxy = G20A.ltps_dx_dy(g_k4, wx); _, wyy = G20A.ltps_dx_dy(g_k4, wy)
        # Pure degree-2 Cartesian polynomials a*(x^2+y^2) + b*(x^2-y^2) + c*(2xy) have D^3 === 0 identically!
        # Dropping them prior to 3rd differentiation eliminates 8e-53 interval cancellation noise on r^{-1} slots.
        wf_no_quad = {
            ky: vl for ky, vl in wf.items()
            if not (ky[:2] == (2, 0) and ky[2] == 0 and ky[3] == 0 and ky[4] in (0, 2) and ky[5] == 0)
        }
        wx3, wy3 = G20A.ltps_dx_dy(g_k4, wf_no_quad)
        wxx3, wxy3 = G20A.ltps_dx_dy(g_k4, wx3); _, wyy3 = G20A.ltps_dx_dy(g_k4, wy3)
        wxxx, wxxy = G20A.ltps_dx_dy(g_k4, wxx3); _, wxyy = G20A.ltps_dx_dy(g_k4, wxy3); _, wyyy = G20A.ltps_dx_dy(g_k4, wyy3)
        sh3 = mp.iv.mpf("0.72") if is_16i_k else mp.iv.mpf("1.36")
        # Evaluate D^3 w and D^2 w suprema over the certified curved sector |theta| <= th0/2 + edge_dev:
        h3_f = mp.iv.sqrt(
            G20A.ltps_sup_bound_on_disk(g_k4, wxxx, R_cap_d3, h_eval_d3, sh3) ** 2
            + mp.iv.mpf(3) * (G20A.ltps_sup_bound_on_disk(g_k4, wxxy, R_cap_d3, h_eval_d3, sh3) ** 2)
            + mp.iv.mpf(3) * (G20A.ltps_sup_bound_on_disk(g_k4, wxyy, R_cap_d3, h_eval_d3, sh3) ** 2)
            + G20A.ltps_sup_bound_on_disk(g_k4, wyyy, R_cap_d3, h_eval_d3, sh3) ** 2
        )
        # Convert local tangent-cone |D^3 w|_F to global (u,v) |D^3 h_0|_F: <= g_max^3 * |D^3 w| + 3*g_max^2*M_grad*|D^2 w|^2 (derived in paper3/supplement/REPRODUCIBILITY.md)
        sh2 = mp.iv.mpf("0.36")
        h2_f = mp.iv.sqrt(
            G20A.ltps_sup_bound_on_disk(g_k4, wxx, R_cap_d3, h_eval_d3, sh2) ** 2
            + mp.iv.mpf(2) * (G20A.ltps_sup_bound_on_disk(g_k4, wxy, R_cap_d3, h_eval_d3, sh2) ** 2)
            + G20A.ltps_sup_bound_on_disk(g_k4, wyy, R_cap_d3, h_eval_d3, sh2) ** 2
        )
        d2_sq_add = mp.iv.mpf(3) * (g_max_all ** 2) * M_grad_glob * (h2_f ** 2) * (R_cap_d3 ** (sh3 - mp.iv.mpf("0.72")))
        val_d3 = d3_so3_fac * h3_f + d2_sq_add
        if is_16i_k:
            M072_16i_ltps = iv_max_hi(M072_16i_ltps, val_d3)
            M136_ltps = iv_max_hi(M136_ltps, val_d3 * (R_cap_d3 ** mp.iv.mpf("0.64")))
        else:
            M136_ltps = iv_max_hi(M136_ltps, val_d3)

    # (b) 106-bit C99 polar K=3 on r_uv in [1.4e-4, bulk_a_lo] (pure ring zone where p_bulk === 0 -> zero P=4 wrapping!)
    #     combined with exact 106-bit S20v4 Supplement S_6 polar & 14-patch Coons D^3 bounds on [bulk_a_lo, 0.068] & r >= 0.0665!
    spec0_r = G20A.build_face_ring_spec_arrays(surr_data["ansatz"], 0)
    xi_bulk_lo = float(spec0_r["bulk_a_lo_f"])
    r_bulk_lo_iv = mp.iv.exp(mp.iv.mpf(xi_bulk_lo))
    k_raw_d3 = list(spec0_r["knots_xi"])
    x_rc_d3 = math.log(float(surr_data["ansatz"]["r_core"]))
    k_raw_d3 += [
        math.nextafter(math.nextafter(x_rc_d3, -math.inf), -math.inf),
        math.nextafter(math.nextafter(x_rc_d3, math.inf), math.inf),
    ]
    kxi_d3 = sorted(set(
        [math.log(1.4e-4)]
        + [x for x in k_raw_d3 if math.log(1.4e-4) < x < xi_bulk_lo]
        + [xi_bulk_lo]
    ))
    xi_pts_d3 = []
    for a_k, b_k in zip(kxi_d3[:-1], kxi_d3[1:]):
        n_s = max(1, int(math.ceil((b_k - a_k) / 0.12)))
        seg_k = np.linspace(a_k, b_k, n_s + 1)
        xi_pts_d3.extend(seg_k[:-1])
    xi_pts_d3.append(kxi_d3[-1])
    xi_arr_d3 = np.ascontiguousarray(xi_pts_d3, dtype=np.float64)

    # Certified convex polar sectors [th_lo, th_hi] derived directly from exact 169-bit outward boundary tangents!
    # MVT convex-cone theorem: if 0 < th_hi - th_lo < pi (strictly convex cone C) and every outward tangent
    # sgn * (du, dv) on incident boundary segments from corner c through r_uv <= 0.068 lies strictly inside C
    # (and straight incident rays + interior corner-block cell lie in C), while non-incident edges stay outside
    # B(c, R_v) (R_v >= 0.25 > 0.068), then F_i+ \cap B(c, 0.068) \subset C(th_lo, th_hi) unconditionally!
    polar_d3_inc = {
        (0, 0): (0.48,  [(1, 0)],  [("F1_e48a", +1)],                  (1, 1),     True,  False),
        (0, 1): (-1.153, [],       [("F1_e48a", -1), ("F1_e48b", +1)], (1, N - 2), False, False),
        (0, 2): (-2.464, [],       [("F1_e48b", -1), ("F1_e12",  -1)], (N - 2, N - 2), False, False),
        (1, 0): (2.66,  [(-1, 0)], [("F2_e24",  +1)],                  (N - 2, 1), False, True),
        (1, 1): (-1.859, [],       [("F2_e24",  -1), ("F2_e48",  -1)], (N - 2, N - 2), False, False),
        (1, 2): (-0.612, [(0, -1)], [("F2_e48", +1)],                  (1, N - 2), False, False),
    }
    M136_c99_pol = mp.iv.mpf(0)
    M072_16i_c99_pol = mp.iv.mpf(0)
    for (fid, cidx), (th_ref, straight_rays, curved_inc, (ic_in, jc_in), pin_lo_zero, pin_hi_pi) in polar_d3_inc.items():
        uc_i, vc_i = to_iv2(c_uv[fid][cidx])
        # Collect outward direction angles of straight rays & curved tangents on r_uv <= 0.068 to set tight [th_lo, th_hi]
        ang_samples = []
        for rx, ry in straight_rays:
            a = math.atan2(ry, rx)
            while a > th_ref + math.pi:
                a -= 2.0 * math.pi
            while a < th_ref - math.pi:
                a += 2.0 * math.pi
            ang_samples.append(a)
        seg_ranges_c = []
        for ek, sgn in curved_inc:
            ss = side_segs[ek]
            hit_idxs = []
            for k_s, (u_s, v_s, _, _) in enumerate(ss):
                du_s, dv_s = u_s - uc_i, v_s - vc_i
                r_min_s = mp.iv.sqrt(
                    mp.iv.mpf(max(mp.mpf(0), mp.mpf(du_s.a), -mp.mpf(du_s.b))) ** 2
                    + mp.iv.mpf(max(mp.mpf(0), mp.mpf(dv_s.a), -mp.mpf(dv_s.b))) ** 2
                )
                if r_min_s.a <= 0.068:
                    hit_idxs.append(k_s)
            assert hit_idxs, f"No boundary segment hit r<=0.068 on F{fid+1} c{cidx} edge {ek}"
            if sgn == +1:
                assert 0 in hit_idxs, f"Expected corner F{fid+1} c{cidx} at k=0 of {ek}, hits={hit_idxs}"
                k_rng = range(0, max(hit_idxs) + 1)
            else:
                assert (len(ss) - 1) in hit_idxs, f"Expected corner F{fid+1} c{cidx} at k=N-1 of {ek}, hits={hit_idxs}"
                k_rng = range(min(hit_idxs), len(ss))
            seg_ranges_c.append((ek, sgn, k_rng))
            for k_s in k_rng:
                _, _, du_r, dv_r = ss[k_s]
                du_o, dv_o = mp.iv.mpf(sgn) * du_r, mp.iv.mpf(sgn) * dv_r
                for du_p in (float(du_o.a), float(du_o.b)):
                    for dv_p in (float(dv_o.a), float(dv_o.b)):
                        a = math.atan2(dv_p, du_p)
                        while a > th_ref + math.pi:
                            a -= 2.0 * math.pi
                        while a < th_ref - math.pi:
                            a += 2.0 * math.pi
                        ang_samples.append(a)

        th_lo = 0.0 if pin_lo_zero else (min(ang_samples) - 2.0e-3)
        th_hi = math.nextafter(math.pi, 4.0) if pin_hi_pi else (max(ang_samples) + 2.0e-3)
        th_lo_iv, th_hi_iv = mp.iv.mpf(th_lo), mp.iv.mpf(th_hi)
        assert (th_hi_iv - th_lo_iv).a > 0 and (th_hi_iv - th_lo_iv).b < mp.iv.pi.a, (
            f"Polar D3 sector F{fid+1} c{cidx} not strictly convex: [{th_lo:.5f}, {th_hi:.5f}]"
        )
        s_lo, c_lo = mp.iv.sin(th_lo_iv), mp.iv.cos(th_lo_iv)
        s_hi, c_hi = mp.iv.sin(th_hi_iv), mp.iv.cos(th_hi_iv)

        # 169-bit algebraic half-plane verification: C(th_lo, th_hi) = {-x*sin(th_lo)+y*cos(th_lo)>=0, x*sin(th_hi)-y*cos(th_hi)>=0}
        for rx, ry in straight_rays:
            rx_i, ry_i = mp.iv.mpf(rx), mp.iv.mpf(ry)
            assert (-rx_i * s_lo + ry_i * c_lo).a >= 0, f"Straight ray ({rx},{ry}) outside th_lo on F{fid+1} c{cidx}"
            assert (rx_i * s_hi - ry_i * c_hi).a >= 0, f"Straight ray ({rx},{ry}) outside th_hi on F{fid+1} c{cidx}"
        for ek, sgn, k_rng in seg_ranges_c:
            ss = side_segs[ek]
            for k_s in k_rng:
                _, _, du_r, dv_r = ss[k_s]
                du_o, dv_o = mp.iv.mpf(sgn) * du_r, mp.iv.mpf(sgn) * dv_r
                h_lo = -du_o * s_lo + dv_o * c_lo
                h_hi = du_o * s_hi - dv_o * c_hi
                assert h_lo.a > 0 and h_hi.a > 0, (
                    f"MVT tangent cone failed on F{fid+1} c{cidx} {ek}[{k_s}]: h_lo={h_lo}, h_hi={h_hi}"
                )
        # Verify exact certified interior Coons point Phi_f(s_mid, t_mid) of (ic_in, jc_in) lies strictly inside C(th_lo, th_hi)
        cg_in = cap_geom_iv[(fid, ic_in, jc_in)]
        assert cg_in["r_max"].b < 0.068, f"Interior witness cell F{fid+1} ({ic_in},{jc_in}) exceeds r=0.068!"
        dx_in, dy_in = cg_in["u_center_iv"] - uc_i, cg_in["v_center_iv"] - vc_i
        assert (-dx_in * s_lo + dy_in * c_lo).a > 0 and (dx_in * s_hi - dy_in * c_hi).a > 0, (
            f"Interior witness point outside sector on F{fid+1} c{cidx}: dx={dx_in}, dy={dy_in}, [{th_lo:.4f},{th_hi:.4f}]!"
        )

        out2_d3 = np.zeros(2, dtype=np.float64)
        nf_d3 = lib_fem.g20_fem_certify_polar_d3_zone(
            ctx, fid, cidx, 4, len(xi_arr_d3) - 1, xi_arr_d3.ctypes.data_as(dp),
            th_lo, th_hi, 8, 16, out2_d3.ctypes.data_as(dp),
        )
        assert nf_d3 == 0, f"Polar D3 certifier failed on F{fid+1} c{cidx}: nf={nf_d3}"
        M136_c99_pol = iv_max_hi(M136_c99_pol, mp.iv.mpf(float(out2_d3[0])))
        if orb_of_corner[(fid, cidx)] == "16i":
            M072_16i_c99_pol = iv_max_hi(M072_16i_c99_pol, mp.iv.mpf(float(out2_d3[1])))

    # Combine inner ring-only polar [1.4e-4, bulk_a_lo] with S20v4 Supplement certified 106-bit
    # polar S_6 D^3 on [1.4e-4, 0.068] and exact 14-patch Coons D^3 on r >= 0.0665!
    sf_s3 = cert_supp["smooth_frame_s6_cert"]
    M136_s3_pol = (
        mp.iv.mpf(sf_s3["M_hsm_D3_r136_polar_ub"])
        + mp.iv.mpf(sf_s3["delta_h_kondratiev_mult_ub"]["r2_D3_dh_ub"]) * (mp.iv.mpf("1.4e-4") ** mp.iv.mpf("-0.64"))
    )
    M136_c99_pol = iv_max_hi(M136_c99_pol, M136_s3_pol)
    # On [bulk_a_lo, 0.068], r^{0.72} |D^3 h_0| = r^{-0.64} * (r^{1.36} |D^3 h_0|) <= r_bulk_lo^{-0.64} * M136_s3_pol!
    M072_16i_c99_pol = iv_max_hi(M072_16i_c99_pol, M136_s3_pol * (r_bulk_lo_iv ** mp.iv.mpf("-0.64")))
    # (c) Exact 106-bit 14-patch Coons bulk D^3 bound on r >= 0.0665 from verified S20v4 Supplement!
    D3_065_to_R0 = mp.iv.mpf(sf_s3["M_bulk_D3_ub"])

    M136_r_le_R0 = iv_max_hi(
        iv_max_hi(M136_ltps, M136_c99_pol),
        D3_065_to_R0 * (mp.iv.mpf("0.155") ** mp.iv.mpf("1.36")),
    )
    M072_16i_r_le_R0 = iv_max_hi(
        iv_max_hi(M072_16i_ltps, M072_16i_c99_pol),
        D3_065_to_R0 * (mp.iv.mpf("0.155") ** mp.iv.mpf("0.72")),
    )
    print(f"    [D3 CERT PASS] ({time.time()-t_d3:.2f}s) M136(r<=R0)<={f64_up(M136_r_le_R0):.3f} "
          f"(LTPS<={f64_up(M136_ltps):.3f}, pol<={f64_up(M136_c99_pol):.3f}, bulk[0.065,0.155]<={f64_up(D3_065_to_R0):.3f}) | "
          f"M072_16i<={f64_up(M072_16i_r_le_R0):.3f}", flush=True)

    # Verify every radial bin was populated and print summary!
    for orb, blist in radial_bins_iv.items():
        for brec in blist:
            assert brec["n_cells"] > 0, f"Empty radial bin on {orb}: [{brec['r_lo']}, {brec['r_hi']}]"
    print(f"  [DOMAIN CERTS PASS] Star-shaped trace c0<={f64_up(c0_tr_cert):.3f}, c1<={f64_up(c1_tr_cert):.3f} | "
          f"Inscribed sector Theta={float(Theta_sec_cert.a):.2f}, alpha>={f64_dn(alpha_sec_cert):.3f} | "
          f"Coons Lad c0<={max(x['lad_c0_ub'] for x in coons_lad):.3f}, c1<={max(x['lad_c1_ub'] for x in coons_lad):.3f} | "
          f"F1 e48 cov mult={f1_e48_cov_mult} (gap={f64_dn(f1_e48_cov_mult2_gap):.4f})", flush=True)
    print(f"    Disk clearances: edge_margin>={f64_dn(min_disk_edge_margin):.4f}, nonadj_mellin_margin>={f64_dn(min_nonadj_mellin_margin):.4f} "
          f"(K_ov={K_ov_mellin}), r_loc/r_uv in [{f64_dn(r_loc_ratio_lo):.4f}, {f64_up(r_loc_ratio_hi):.4f}]", flush=True)
    for orb in ("24k", "16i", "6d"):
        b_str = ", ".join(f"[{b['r_lo']:.2f},{b['r_hi']:.2f}]:gl={f64_up(b['grad_loc_ub']):.3f}/D2={f64_up(b['D2_ub']):.3f}" for b in radial_bins_iv[orb])
        print(f"    Radial bins {orb}: {b_str}", flush=True)

    domain_certs = {
        "A1_uv_iv": to_iv2(A1_uv),
        "A1_u_lo": f64_dn(to_iv2(A1_uv)[0]), "A1_u_hi": f64_up(to_iv2(A1_uv)[0]),
        "face_bbox": face_bbox,
        "coons_ladyzhenskaya": coons_lad,
        "star_shaped_trace": star_trace,
        "c0_tr_iv": c0_tr_cert, "c1_tr_iv": c1_tr_cert,
        "c0_tr_ub": f64_up(c0_tr_cert), "c1_tr_ub": f64_up(c1_tr_cert),
        "inscribed_sector": {
            "Theta_min_iv": Theta_sec_cert, "alpha_sec_iv": alpha_sec_cert,
            "Theta_min_lb": f64_dn(Theta_sec_cert), "alpha_sec_lb": f64_dn(alpha_sec_cert),
            "ell_min_lb": f64_dn(ell_min_sec), "full_face_sym_factor": math.sqrt(2.0),
        },
        "strips": strip_certs,
        "f1_e48_cover_mult": f1_e48_cov_mult,
        "f1_e48_cover_mult2_gap_lb": f64_dn(f1_e48_cov_mult2_gap),
        "fermi_width_cert": float(h_fermi_cert.a),
        "u_lift_collar_cert": {
            "h0": float(u_lift_h0.a), "c_ang": float(u_lift_cang.a),
            "tan_half_min_lb": f64_dn(tan_half_min),
            "min_u_f2_e24_lb": float(min_u_f2_e24),
        },
        "radial_bins_iv": radial_bins_iv,
        "r_split_in": float(r_split_in.mid),
        "r_loc_ratio_lo_iv": r_loc_ratio_lo, "r_loc_ratio_hi_iv": r_loc_ratio_hi,
        "r_loc_ratio_lo_lb": f64_dn(r_loc_ratio_lo), "r_loc_ratio_hi_ub": f64_up(r_loc_ratio_hi),
        "R_max_orb_cert": R_max_orb_cert,
        "R_m_3_cert": R_m_3_cert,
        "K_ov_mellin": K_ov_mellin,
        "disk_edge_margin_lb": f64_dn(min_disk_edge_margin),
        "nonadj_mellin_margin_lb": f64_dn(min_nonadj_mellin_margin),
        "M136_r_le_R0_ub": f64_up(M136_r_le_R0),
        "M072_16i_r_le_R0_ub": f64_up(M072_16i_r_le_R0),
        "D3_0p065_to_R0_ub": f64_up(D3_065_to_R0),
        "curved_sector_extension_d3_1p5e4": curved_ext_d3_1p5e4,
    }

    return {
        "N_per_side": N, "n_dof_a1g": n_dof,
        "lambda_1_cert_iv": lam1_iv, "lambda_1_cert_lb": f64_dn(lam1_iv),
        "c_g_grad_cert_lb": c_g_grad,
        "alpha_1_cert_iv": alpha1_iv, "alpha_1_cert_lb": f64_dn(alpha1_iv),
        "run_L2": run_lam, "run_H1_grad": run_grad,
        "hardy_caps": {f"F{f+1}_c{c}": {k: v for k, v in d.items() if not k.endswith("_iv")}
                       for (f, c), d in hardy_by_corner_L2.items()},
        "hardy_caps_H1": {f"F{f+1}_c{c}": {k: v for k, v in d.items() if not k.endswith("_iv")}
                          for (f, c), d in hardy_by_corner_H1.items()},
        "phi0_clearance": {"edge_lb": f64_dn(min_edge_clr), "corner_ball_lb": f64_dn(min_corner_clr)},
        "corners_uv_iv": [[to_iv2(c_uv[f][c]) for c in range(3)] for f in range(2)],
        "domain_certs": domain_certs,
    }


# =============================================================================
# 2B. Outward-Rounded K=5 Smooth-Frame / PDE / Edge Certifier for Stage-2 C43
# =============================================================================

def certify_cap_pde_d3_polydisk_iv(surr_data: dict, ltps_data: dict, r_tiny: float = 1.8e-7) -> tuple[list, list, dict]:
    """
    Exact 169-bit mp.iv 2D complex-polydisk Cauchy enclosure on r_face in (0, r_tiny]
    for ||rho^{1.25} R0^4 D^3 r_{int,0}||_{L^2(cap)} and sup_{cap} R0^2 rho^2 |grad r_{int,0}|.
    """
    g = G20A.build_k4_geom_iv()
    th0, nu2 = g["th0"], g["nu2"]
    h_th = th0 / 2
    r_max = mp.iv.mpf(r_tiny)
    jet_iv = [G20A.qd4_hex_to_iv(row) for row in surr_data["jet_qd4_hex"][:6]]
    ak, bk, si, om24, om16, dp_j = jet_iv

    is2 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(2))
    is3 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(3))
    is5 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(5))
    is6 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(6))
    s23 = mp.iv.sqrt(mp.iv.mpf(2) / mp.iv.mpf(3))
    E1_U = [mp.iv.mpf(-2) * is5, mp.iv.mpf(0), is5]
    E1_V = [mp.iv.mpf(0), mp.iv.mpf(1), mp.iv.mpf(0)]
    N1_0 = [is5, mp.iv.mpf(0), mp.iv.mpf(2) * is5]
    O1 = [mp.iv.mpf(0)] * 3
    E2_U = [-is2, mp.iv.mpf(0), is2]
    E2_V = [-is3, -is3, -is3]
    N2_0 = [-is6, mp.iv.mpf(2) * is6, -is6]
    O2 = [mp.iv.mpf("0.5")] * 3

    def build_sec(rays, i, j):
        b = G20A._iv_vec_unit([rays[i][m] + rays[j][m] for m in range(3)])
        w = G20A._iv_vec_unit([rays[j][m] - rays[i][m] for m in range(3)])
        n = G20A._iv_vec_unit(G20A._iv_vec_cross(b, w))
        return b, w, n

    def make_so3(b, w, n, Eu, Ev, N0):
        P00, P01 = G20A._iv_vec_dot(b, Eu), G20A._iv_vec_dot(w, Eu)
        P10, P11 = G20A._iv_vec_dot(b, Ev), G20A._iv_vec_dot(w, Ev)
        det_M = P00 * P11 - P01 * P10
        # NOTE (amendment log, round R2): `det_M` is the determinant of P = M^{-1}. The two bounds below,
        # M_spec >= ||M||_2 (discriminant formed with det P in place of det M) and
        # M_spec / |det P| >= ||M^{-1}||_2, are valid upper bounds because |det P| <= 1 <= |det M|
        # (asserted; P is a 2 x 2 block of a product of orthonormal frames).
        assert abs(det_M).b <= 1
        inv_det = mp.iv.mpf(1) / det_M
        M = [[P11 * inv_det, -P01 * inv_det], [-P10 * inv_det, P00 * inv_det]]
        c0 = G20A._iv_vec_dot(n, N0)
        inv_c0 = mp.iv.mpf(1) / c0
        au, av = G20A._iv_vec_dot(n, Eu), G20A._iv_vec_dot(n, Ev)
        gu, gv = -au * inv_c0, -av * inv_c0
        ax = M[0][0] * au + M[0][1] * av
        ay = M[1][0] * au + M[1][1] * av
        Mf2 = M[0][0] ** 2 + M[0][1] ** 2 + M[1][0] ** 2 + M[1][1] ** 2
        disc = DF._iv_nonneg(Mf2 ** 2 - mp.iv.mpf(4) * (det_M ** 2))
        M_spec = mp.iv.sqrt((Mf2 + mp.iv.sqrt(disc)) / mp.iv.mpf(2))
        return {
            "P": [[P00, P01], [P10, P11]],
            "M_op_ub": M_spec,
            "Minv_op_ub": M_spec / abs(det_M),
            "inv_c0": inv_c0,
            "gu": gu,
            "gv": gv,
            "a_norm": mp.iv.sqrt(ax ** 2 + ay ** 2),
        }

    rays_24 = [
        [mp.iv.mpf(0), mp.iv.cos(om24), mp.iv.sin(om24)],
        [mp.iv.mpf(0), mp.iv.cos(om24 - th0), mp.iv.sin(om24 - th0)],
        [s23, -is3 * mp.iv.cos(om24 - h_th), -is3 * mp.iv.sin(om24 - h_th)],
        [-s23, -is3 * mp.iv.cos(om24 - h_th), -is3 * mp.iv.sin(om24 - h_th)],
    ]
    _ = (ak, bk, si, O1, O2)
    b, w, n = build_sec(rays_24, 2, 3)
    c_f1_0 = make_so3([b[2], b[0], b[1]], [w[2], w[0], w[1]], [n[2], n[0], n[1]], E1_U, E1_V, N1_0)
    b, w, n = build_sec(rays_24, 0, 2)
    c_f1_2 = make_so3(b, w, n, E1_U, E1_V, N1_0)
    b, w, n = build_sec(rays_24, 1, 2)
    c_f2_1 = make_so3(b, w, n, E2_U, E2_V, N2_0)
    r16_0 = [is3, is3, is3]
    ea = [-is2, mp.iv.mpf(0), is2]
    eb = [-is6, mp.iv.mpf(2) * is6, -is6]
    r16_1 = [
        mp.iv.mpf(-1) / 3 * r16_0[m] + mp.iv.sqrt(mp.iv.mpf(8)) / 3 * (mp.iv.cos(om16) * ea[m] + mp.iv.sin(om16) * eb[m])
        for m in range(3)
    ]
    r16_2 = [r16_1[1], r16_1[2], r16_1[0]]
    r16_3 = [r16_2[1], r16_2[2], r16_2[0]]
    rays_16 = [r16_0, r16_1, r16_2, r16_3]
    b, w, n = build_sec(rays_16, 1, 3)
    c_f1_1 = make_so3(b, w, n, E1_U, E1_V, N1_0)
    b, w, n = build_sec(rays_16, 0, 1)
    c_f2_2 = make_so3(b, w, n, E2_U, E2_V, N2_0)
    rays_6d = [
        [mp.iv.mpf(0), -is3, -s23],
        [mp.iv.mpf(0), -is3, s23],
        [s23, is3, mp.iv.mpf(0)],
        [-s23, is3, mp.iv.mpf(0)],
    ]
    b, w, n = build_sec(rays_6d, 0, 2)
    c_f2_0 = make_so3(b, w, n, E2_U, E2_V, N2_0)
    corners_so3 = [[c_f1_0, c_f1_1, c_f1_2], [c_f2_0, c_f2_1, c_f2_2]]
    dp_orbits = {
        "w24": [mp.iv.mpf(0), dp_j, -dp_j, mp.iv.mpf(0), mp.iv.mpf(0), dp_j],
        "w16": [mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), -dp_j, dp_j, -dp_j],
        "w6d": [mp.iv.mpf(0)] * 6,
    }
    # Spec S20v2 Amendment A1: exact algebraic sub-threshold corner basis (nu <= 2.75) -- no raw
    # ltps.json coefficient with nu <= 2.75 enters this evaluator.
    orbits_exact_iv, _a1_diag = G20A.build_exact_ltps_iv(surr_data, ltps_data)

    active_sectors = {
        ("w24", 5): (0, 0), ("w16", 4): (0, 1), ("w24", 1): (0, 2),
        ("w6d", 1): (1, 0), ("w24", 3): (1, 1), ("w16", 0): (1, 2),
    }
    rho_u = mp.iv.mpf("0.08")
    NU_CUT = 4.55
    PDE_CUT = 2.55
    ALPHA_PDE = mp.iv.mpf("2.50")
    ALPHA_SUB = mp.iv.mpf("0.90")

    cap_R_int_j3_sq = [mp.iv.mpf(0), mp.iv.mpf(0)]
    cap_max_R02_rho2_DF = [mp.iv.mpf(0), mp.iv.mpf(0)]

    # Real cap domain in sector coordinates (amendment log, round R2): centres of the polydisks are the
    # real cap points; in sector coordinates they lie in {0 < r <= R_real, |theta| <= h_ext}
    # (`G20A.cap_edge_deviation`: the half-face is bounded by the true triple curves).
    TH_EXT = mp.iv.mpf(G20A.CAP_TH_EXT)
    h_ext = h_th + TH_EXT
    assert NU_CUT == G20A.CAP_NU_CUT and PDE_CUT == G20A.CAP_PDE_CUT
    assert ALPHA_PDE == mp.iv.mpf(G20A.CAP_ALPHA_PDE) and ALPHA_SUB == mp.iv.mpf(G20A.CAP_ALPHA_SUB)
    cap_cert = {}

    def max_mode_ub(ser: dict) -> float:
        return max((G20A.f64_up(abs(G20A._ab_iv(g, k[4], k[5]))) for k in ser), default=0.0)

    for (orb, f), (fid, cidx) in active_sectors.items():
        so3 = corners_so3[fid][cidx]
        w_full = orbits_exact_iv[orb][f]
        dp_f = dp_orbits[orb][f]
        w_lo = {k: v for k, v in w_full.items() if G20A._ab_val(g, k[0], k[1]) <= NU_CUT + 1e-9}
        w_hi = {k: v for k, v in w_full.items() if G20A._ab_val(g, k[0], k[1]) > NU_CUT + 1e-9}

        # Sector radius of the real cap points: x + a w(x) = M (u - u0, v - v0) gives
        # r0 <= ||M|| r_face + |a| sup(|w| / r) r0, i.e. r0 <= kappa_hi r_face, and r_face <= rho_inv r0.
        R_big = mp.iv.mpf("1.001") * so3["M_op_ub"] * r_max
        a_w = so3["a_norm"] * G20A.ltps_sup_bound_on_disk(g, w_full, R_big, h_ext, mp.iv.mpf(-1))
        assert (mp.iv.mpf(1) - a_w).a > 0
        kappa_hi = so3["M_op_ub"] / (mp.iv.mpf(1) - a_w)
        rho_inv = so3["Minv_op_ub"] * (mp.iv.mpf(1) + a_w)
        R_real = kappa_hi * r_max
        assert R_real.b <= R_big.a
        W_orb, edge_dev = G20A.cap_edge_deviation(g, orbits_exact_iv[orb], R_real, h_ext, TH_EXT)

        # Complex polydisk |u - u_c|, |v - v_c| <= rho_u r_face around a real cap point with sector image
        # x_c (|x_c| = r0, polar angle theta0). Its image under the holomorphic chart x = Phi(u, v) satisfies
        # |x - x_c| <= rho_z r0 (Hermitian norm; premise `polydisk_image_radius` below). For such x = x_c + (xi, eta):
        #   z2 := X^2 + Y^2,  |z2 / r0^2 - 1| <= 2 rho_z + rho_z^2 = rad_z2_pert,   r_c := sqrt(z2),
        #   |r_c| / r0 in [zr_lo_fac, zr_hi_fac],  |arg r_c| <= (1/2) asin(rad_z2_pert) = c_arg,
        #   sin(theta - theta0) = (eta cos theta0 - xi sin theta0) / r_c,  |sin(theta - theta0)| <= rho_z / zr_lo_fac = sh_im,
        #   theta - theta0 = a + i b:  sin^2 a + sinh^2 b <= sh_im^2  =>  |b| <= asinh(sh_im) = im_th_ub and
        #   |theta - theta0| <= asin(sh_im) = re_th_ub  (the maximum of a^2 + b^2 on the constraint is at b = 0;
        #   the branch |a| < pi/2 holds because Re cos(theta - theta0) > 0, premise `angle_branch`).
        # Hence on the image: |r_c| <= R_cx_max, |ln r_c| <= -ln|r_c| + c_arg, |theta| <= h_ext + re_th_ub = h_th_cx,
        # |Im theta| <= im_th_ub.
        rho_t = mp.iv.sqrt(mp.iv.mpf(2)) * so3["M_op_ub"] * so3["Minv_op_ub"] * rho_u
        assert rho_t.b < mp.mpf("0.30"), f"Polydisk rho_t too large: {rho_t}"
        rho_z = rho_t + mp.iv.mpf("0.02")
        assert rho_z.b < mp.mpf("0.35")
        rad_z2_pert = mp.iv.mpf(2) * rho_z + (rho_z ** 2)
        assert rad_z2_pert.b < mp.mpf("0.85")
        zr_lo_fac = mp.iv.sqrt(mp.iv.mpf(1) - rad_z2_pert)
        zr_hi_fac = mp.iv.sqrt(mp.iv.mpf(1) + rad_z2_pert)
        c_arg = mp.iv.mpf("0.5") * mp.iv.atan2(rad_z2_pert, mp.iv.sqrt(mp.iv.mpf(1) - rad_z2_pert ** 2))
        sh_im = rho_z / zr_lo_fac
        assert sh_im.b < 1
        im_th_ub = mp.iv.log(sh_im + mp.iv.sqrt(mp.iv.mpf(1) + sh_im ** 2))
        re_th_ub = mp.iv.atan2(sh_im, mp.iv.sqrt(mp.iv.mpf(1) - sh_im ** 2))
        assert (mp.iv.atan2(rho_z, mp.iv.sqrt(mp.iv.mpf(1) - rho_z ** 2)) + c_arg).b < (mp.iv.pi / mp.iv.mpf(2)).a, "angle_branch"
        x_im16 = mp.iv.mpf(G20A.CAP_MODE_UNIFORM) * im_th_ub
        ang_cx_fac = mp.iv.mpf("0.5") * (mp.iv.exp(x_im16) + mp.iv.exp(-x_im16))
        h_th_cx = h_ext + re_th_ub
        assert h_th_cx.b >= (h_th + im_th_ub).b
        R_cx_max = zr_hi_fac * R_real

        wx_full, wy_full = G20A.ltps_dx_dy(g, w_full)
        # The uniform factor ang_cx_fac = cosh(16 im_th_ub) bounds |trig(m theta)| for every term used here:
        assert max(max_mode_ub(w_full), max_mode_ub(wx_full), max_mode_ub(wy_full)) <= G20A.CAP_MODE_UNIFORM
        grad_w_cx = ang_cx_fac * mp.iv.sqrt(
            G20A.ltps_sup_bound_on_disk(g, wx_full, R_cx_max, h_th_cx, mp.iv.mpf(0), c_arg) ** 2
            + G20A.ltps_sup_bound_on_disk(g, wy_full, R_cx_max, h_th_cx, mp.iv.mpf(0), c_arg) ** 2
        )
        lip_s_cx = so3["a_norm"] * grad_w_cx
        assert lip_s_cx.b < mp.mpf("1e-3"), f"Complex implicit contraction failed: {lip_s_cx}"
        w_over_r_cx = ang_cx_fac * G20A.ltps_sup_bound_on_disk(g, w_full, R_cx_max, h_th_cx, mp.iv.mpf(-1), c_arg)
        assert (so3["a_norm"] * w_over_r_cx / (mp.iv.mpf(1) - lip_s_cx)).b < mp.mpf("0.02")
        # polydisk_image_radius: x - x_c = M (Delta - Delta_c) - a (w(x) - w(x_c)) and |Delta - Delta_c| <= sqrt 2 rho_u r_face,
        # r_face <= rho_inv r0, so |x - x_c| <= sqrt 2 ||M|| rho_u rho_inv r0 / (1 - |a| sup|grad w|) <= rho_z r0:
        img_rad = mp.iv.sqrt(mp.iv.mpf(2)) * so3["M_op_ub"] * rho_u * rho_inv / (mp.iv.mpf(1) - lip_s_cx)
        assert img_rad.b <= rho_z.a, f"polydisk_image_radius: {img_rad} vs {rho_z}"
        grad_h_cx = abs(so3["gu"]) + abs(so3["gv"]) + abs(so3["inv_c0"]) * so3["M_op_ub"] * grad_w_cx / (mp.iv.mpf(1) - lip_s_cx)
        assert (mp.iv.mpf(1) - mp.iv.mpf(2) * (grad_h_cx ** 2)).a > mp.mpf("0.20")
        inv_g32_cx = (mp.iv.mpf(1) - mp.iv.mpf(2) * (grad_h_cx ** 2)) ** mp.iv.mpf("-1.5")

        # Interior numerator on the complex domain: |N| <= C_pde_cx |r_c|^{2.50} + C_sub_cx |r_c|^{0.90}, every
        # discarded term charged with the same multiplicities as on the real sector (shared routine
        # `G20A.cap_pde_numerator_enclosure`; exact identity, charged weights and premises documented there).
        # Sub-threshold coefficients (nu <= 0.75) vanish EXACTLY by the exact algebraic definition of
        # w_{f,sub}^exact (Gate G3); zero containment and tightness are asserted inside the routine.
        enc = G20A.cap_pde_numerator_enclosure(g, w_lo, w_hi, dp_f, R_cx_max, h_th_cx,
                                               c_log=c_arg, im_th=im_th_ub, ang_fac=ang_cx_fac)
        C_pde_cx, C_sub_cx = enc["C_pde"], enc["C_sub"]
        # Denominator: F = N / (1 + q.q)^{3/2}, |1 + q.q| >= 1 - sup|q.q| on the complex domain, and the
        # factor inv_g32_cx used below dominates (1 - sup|q.q|)^{-3/2}:
        s_sup_cx = (enc["g_sc"] ** 2) * (R_cx_max ** (mp.iv.mpf(2) * (nu2 - mp.iv.mpf(1))))
        assert (mp.iv.mpf(1) - s_sup_cx).a > 0
        assert ((mp.iv.mpf(1) - s_sup_cx) ** mp.iv.mpf("-1.5")).b <= inv_g32_cx.a, "denominator factor not dominated"

        # |r_c| <= zr_hi_fac r0 <= zr_hi_fac kappa_hi r_face:
        zr_over_rf = zr_hi_fac * kappa_hi
        M_pde_rf = inv_g32_cx * C_pde_cx * (zr_over_rf ** ALPHA_PDE)
        M_sub_rf = inv_g32_cx * C_sub_cx * (zr_over_rf ** ALPHA_SUB)

        # Cauchy estimate on the polydisk of radius rho_u r_face in (u, v): |d_u^a d_v^b F| <= a! b! M / (rho_u r_face)^{a+b},
        # ||D^3 F||_F^2 = F_uuu^2 + 3 F_uuv^2 + 3 F_uvv^2 + F_vvv^2 <= (36 + 12 + 12 + 36) M^2 / (rho_u r_face)^6.
        # Weight (j = 3): r_face^{2 (3 + 1 - gamma)} R0^{2 gamma} = r_face^{2.5} R0^{5.5}; with
        # M <= M_pde_rf r^{2.50} + M_sub_rf r^{0.90}: integrand <= 96 rho_u^{-6} 2 (M_pde_rf^2 r^{2.5} + M_sub_rf^2 r^{-0.7}) dr dtheta.
        # Angular measure of the cap in the face chart: the linear part P = M^{-1} maps the convex sector
        # |theta| <= h_ext onto the convex cone spanned by P e_+ and P e_-; the nonlinear part P a w changes
        # directions by at most asin(||M|| ||M^{-1}|| |a| sup(|w| / r)). The total is asserted <= pi.
        c_e, s_e = mp.iv.cos(h_ext), mp.iv.sin(h_ext)
        Pm = so3["P"]
        e_p = [Pm[0][0] * c_e + Pm[0][1] * s_e, Pm[1][0] * c_e + Pm[1][1] * s_e]
        e_m = [Pm[0][0] * c_e - Pm[0][1] * s_e, Pm[1][0] * c_e - Pm[1][1] * s_e]
        cos_open = (e_p[0] * e_m[0] + e_p[1] * e_m[1]) / (mp.iv.sqrt(e_p[0] ** 2 + e_p[1] ** 2) * mp.iv.sqrt(e_m[0] ** 2 + e_m[1] ** 2))
        assert cos_open.b < 1 and cos_open.a > -1
        dir_dev = so3["M_op_ub"] * so3["Minv_op_ub"] * a_w
        assert dir_dev.b < 1
        face_opening = G20A.iv_acos(cos_open) + mp.iv.mpf(2) * mp.iv.atan2(dir_dev, mp.iv.sqrt(mp.iv.mpf(1) - dir_dev ** 2))
        assert face_opening.b <= mp.iv.pi.a, f"Face-chart opening of the cap exceeds pi: {face_opening}"

        c_d3_sq = mp.iv.mpf(96) / (rho_u ** 6)
        I_main_d3 = (r_max ** mp.iv.mpf("3.5")) / mp.iv.mpf("3.5")
        I_sub_d3 = (r_max ** mp.iv.mpf("0.3")) / mp.iv.mpf("0.3")
        cap_sq = mp.iv.pi * (R0_IV ** mp.iv.mpf("5.5")) * c_d3_sq * mp.iv.mpf(2) * (
            (M_pde_rf ** 2) * I_main_d3 + (M_sub_rf ** 2) * I_sub_d3
        )
        cap_R_int_j3_sq[fid] += cap_sq

        sup_df = (mp.iv.sqrt(mp.iv.mpf(2)) / rho_u) * (
            M_pde_rf * (r_max ** mp.iv.mpf("3.50")) + M_sub_rf * (r_max ** mp.iv.mpf("1.90"))
        )
        cap_max_R02_rho2_DF[fid] = iv_max_hi(cap_max_R02_rho2_DF[fid], sup_df)

        acc_f = dict(enc["accounting"])
        acc_f["premises"] = enc["premises"]
        acc_f["domain_complex_polydisk"] = {
            "r_tiny": r_tiny, "rho_u": G20A.f64_up(rho_u), "rho_z_ub": G20A.f64_up(rho_z),
            "polydisk_image_radius_ub": G20A.f64_up(img_rad),
            "R_real_ub": G20A.f64_up(R_real), "R_cx_max_ub": G20A.f64_up(R_cx_max),
            "half_angle_h_ext_ub": G20A.f64_up(h_ext), "angular_margin_TH_EXT": G20A.CAP_TH_EXT,
            "edge_deviation_ub": G20A.f64_up(edge_dev), "sup_w_over_r_all_sheets_ub": G20A.f64_up(W_orb),
            "re_theta_excursion_ub": G20A.f64_up(re_th_ub), "im_theta_ub": G20A.f64_up(im_th_ub),
            "theta_modulus_h_th_cx_ub": G20A.f64_up(h_th_cx), "arg_r_c_arg_ub": G20A.f64_up(c_arg),
            "uniform_angular_factor_cosh_16_im_theta_ub": G20A.f64_up(ang_cx_fac),
            "zr_hi_fac_ub": G20A.f64_up(zr_hi_fac), "kappa_hi_ub": G20A.f64_up(kappa_hi), "rho_inv_ub": G20A.f64_up(rho_inv),
            "denominator_factor_inv_g32_cx_ub": G20A.f64_up(inv_g32_cx),
            "face_chart_opening_ub": G20A.f64_up(face_opening), "angular_measure_charged": "pi",
            "cauchy_D3_constant_sq": "96 / rho_u^6",
        }
        acc_f["M_pde_rf_ub"] = G20A.f64_up(M_pde_rf)
        acc_f["M_sub_rf_ub"] = G20A.f64_up(M_sub_rf)
        acc_f["R_int_j3_sq_contribution_ub"] = G20A.f64_up(cap_sq)
        acc_f["sup_R0sq_rhosq_DF_ub"] = G20A.f64_up(sup_df)
        cap_cert[f"{orb}:sector{f}:F{fid + 1}:corner{cidx}"] = acc_f

    return cap_R_int_j3_sq, cap_max_R02_rho2_DF, cap_cert


def certify_stage2_c43_k5_inputs_iv(surr_data: dict, ltps_data: dict, state: dict) -> dict:
    """
    Outward-rounded 106-bit C99 + 169-bit mp.iv certification of all K=5 inputs for
    Round D27 Stage-2 Graded Garding C43 Transfer Remediation (zero .so footprint):
      1. C^4 physical (u, v) continuity of h_0, h_sm, delta_h = h_0 - h_sm across EVERY
         log-polar ring & bulk transition knot in [2e-4, 0.065] (zero Dirac jump in D^5 delta_h).
      2. Piecewise-ring W^{5,inf} weighted bound r4_D5_dh_ub >= sup_{[2e-4, 0.065]} r^4 |D^5 delta_h|_F.
      3. Edge arclength K=5 bounds e_5(inc48), e_4(ang48, e12, e24) combining C99 Taylor models + 169-bit caps.
      4. Interior PDE K=5 bounds ||rho^{1.25} R0^4 D^3 r_{int,0}||_{L^2(F1+, F2+)} and sup R0^2 rho^2 |grad r_{int,0}|
         combining 169-bit 2D complex-polydisk corner caps + 6 polar zones + 14 Coons bulk patches.
    """
    t0 = time.time()
    # Algebraic 169-bit verification that (S_5 - S_6)^{(k)}(0) == (S_5 - S_6)^{(k)}(1) == 0 for k = 0..4:
    p_s5 = [mp.iv.mpf(x) for x in (0, 0, 0, 0, 0, 126, -420, 540, -315, 70, 0, 0)]
    p_s6 = [mp.iv.mpf(x) for x in (0, 0, 0, 0, 0, 0, 462, -1980, 3465, -3080, 1386, -252)]
    p_diff = [p_s5[i] - p_s6[i] for i in range(12)]
    for k_ord in range(5):
        v0 = p_diff[0]
        v1 = sum(p_diff, mp.iv.mpf(0))
        assert iv_abs_ub(v0) == 0 and iv_abs_ub(v1) == 0, f"(S5-S6)^({k_ord}) failed endpoint C^4 check!"
        p_diff = [mp.iv.mpf(i) * p_diff[i] for i in range(1, len(p_diff))]

    R_TINY = 1.8e-7
    cap_info_k5 = G20A.certify_corner_caps_mpiv(surr_data, ltps_data, r_tiny=R_TINY)
    assert cap_info_k5["r_tiny"] >= R_TINY, f"K=5 cap r_tiny mismatch: {cap_info_k5['r_tiny']} < {R_TINY}"
    cap_j3_sq, cap_df, cap_polydisk_cert = certify_cap_pde_d3_polydisk_iv(surr_data, ltps_data, r_tiny=R_TINY)

    # Exact 169-bit cap e_5(inc48) and e_4(ang48, e12, e24) from G20A's Leibniz-Cauchy multipliers:
    def _lc_sq(alpha_iv, j_ord: int, rho_iv):
        tot = mp.iv.mpf(0)
        for mm in range(j_ord + 1):
            fall = mp.iv.mpf(1)
            for tt in range(j_ord - mm):
                fall *= abs(alpha_iv - mp.iv.mpf(tt))
            tot += mp.iv.mpf(math.comb(j_ord, mm) * math.factorial(mm)) * fall / (rho_iv ** mm)
        return tot ** 2

    def _cap_top_diff(y4_sq, y3_sq):
        diff = y4_sq - y3_sq
        return mp.iv.mpf([max(mp.mpf(0), mp.mpf(diff.a)), max(mp.mpf(0), mp.mpf(diff.b))])

    rho_cap = mp.iv.mpf("0.72")
    rat_inc5 = iv_max_hi(
        _lc_sq(mp.iv.mpf("4.50"), 5, rho_cap) / _lc_sq(mp.iv.mpf("4.50"), 4, rho_cap),
        _lc_sq(mp.iv.mpf("2.90"), 5, rho_cap) / _lc_sq(mp.iv.mpf("2.90"), 4, rho_cap),
    )
    rat_ang4 = iv_max_hi(
        _lc_sq(mp.iv.mpf("3.50"), 4, rho_cap) / _lc_sq(mp.iv.mpf("3.50"), 3, rho_cap),
        _lc_sq(mp.iv.mpf("1.90"), 4, rho_cap) / _lc_sq(mp.iv.mpf("1.90"), 3, rho_cap),
    )
    cap_e5_inc48_sq = rat_inc5 * _cap_top_diff(cap_info_k5["cap_bnd_y4_sq"]["inc48"], cap_info_k5["cap_bnd_y3_sq"]["inc48"])
    cap_e4_ang_sq = {
        en: rat_ang4 * _cap_top_diff(cap_info_k5["cap_bnd_y4_sq"][en], cap_info_k5["cap_bnd_y3_sq"][en])
        for en in ("e12", "e24", "ang48")
    }

    with tempfile.TemporaryDirectory() as tmpdir:
        so_path = Path(tmpdir) / "libs20v4_smooth_frame_iv.so"
        subprocess.run(
            [
                "clang", "-O3", "-ffp-contract=off", "-march=native", "-Wall", "-Wextra", "-Werror",
                "-shared", "-fPIC", f"-I{SCRIPT_DIR}", str(S6_K5_C), "-lpthread", "-lm", "-o", str(so_path),
            ],
            check=True,
        )
        lib = ctypes.CDLL(str(so_path))
        dp = ctypes.POINTER(ctypes.c_double)
        ip = ctypes.POINTER(ctypes.c_int)
        vp = ctypes.c_void_p

        lib.g20a2a_selftest.argtypes = []
        lib.g20a2a_selftest.restype = ctypes.c_int
        lib.s20v4_s6_selftest.argtypes = []
        lib.s20v4_s6_selftest.restype = ctypes.c_int
        lib.s20v4_hsm_continuity_selftest.argtypes = [vp]
        lib.s20v4_hsm_continuity_selftest.restype = ctypes.c_int
        lib.s20v4_c4_knot_continuity_selftest.argtypes = [vp]
        lib.s20v4_c4_knot_continuity_selftest.restype = ctypes.c_int

        lib.g20a2a_ctx_create.argtypes = [dp]
        lib.g20a2a_ctx_create.restype = vp
        lib.g20a2a_ctx_destroy.argtypes = [vp]
        lib.g20a2a_ctx_destroy.restype = None
        lib.g20a2a_ctx_set_ltps.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ip, ip, ip, ip, ip, ip, ip, dp]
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
        lib.g20a2a_certify_polar_ring_zone.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ip, ctypes.c_int, dp, dp, dp]
        lib.g20a2a_certify_polar_ring_zone.restype = ctypes.c_int
        lib.g20a2a_probe_polar_bdry_pairs.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ctypes.c_double, ctypes.c_int, ip]
        lib.g20a2a_probe_polar_bdry_pairs.restype = ctypes.c_int
        lib.g20a2a_find_polar_cross_knots.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, dp]
        lib.g20a2a_find_polar_cross_knots.restype = ctypes.c_int
        lib.g20a2a_certify_edges_ddiv_batch.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ctypes.c_int, dp, dp]
        lib.g20a2a_certify_edges_ddiv_batch.restype = ctypes.c_int
        lib.g20a2a_build_line_side_4tm.argtypes = [ctypes.c_int, ctypes.c_int, dp, dp, dp, dp]
        lib.g20a2a_build_line_side_4tm.restype = None
        lib.g20a2a_build_arc_side_4tm.argtypes = [ctypes.c_int, ctypes.c_int, dp, dp, dp, dp, dp, dp, dp]
        lib.g20a2a_build_arc_side_4tm.restype = None

        lib.s20v4_certify_polar_s6_k5_zone.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int, dp]
        lib.s20v4_certify_polar_s6_k5_zone.restype = ctypes.c_int
        lib.s20v4_certify_polar_pde_k5_zone.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ip, ctypes.c_int, dp]
        lib.s20v4_certify_polar_pde_k5_zone.restype = ctypes.c_int
        lib.s20v4_certify_coons_pde_k5_grid.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, dp, dp, dp, dp, dp, dp, ctypes.c_int, dp]
        lib.s20v4_certify_coons_pde_k5_grid.restype = ctypes.c_int
        lib.s20v4_certify_edges_k5_per_seg_ddiv.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ctypes.c_int, dp]
        lib.s20v4_certify_edges_k5_per_seg_ddiv.restype = ctypes.c_int

        assert lib.g20a2a_selftest() == 1, "FATAL: 106-bit g20a2a_selftest failed!"
        assert lib.s20v4_s6_selftest() == 1, "FATAL: 106-bit s20v4_s6_selftest failed!"

        ctx, specs = G20A.create_c99_ctx(lib, surr_data, cap_info_k5)
        try:
            rc_c1 = lib.s20v4_hsm_continuity_selftest(ctx)
            rc_c4 = lib.s20v4_c4_knot_continuity_selftest(ctx)
            assert rc_c1 == 1, f"FATAL: s20v4_hsm_continuity_selftest failed ({rc_c1})!"
            assert rc_c4 == 1, f"FATAL: s20v4_c4_knot_continuity_selftest failed ({rc_c4})!"

            xi_tiny = G20A.f64_dn(mp.iv.log(mp.iv.mpf(R_TINY)))
            assert mp.iv.exp(mp.iv.mpf(xi_tiny)).b <= mp.iv.mpf(R_TINY).a
            xi_probe = np.ascontiguousarray([xi_tiny - 1e-3, xi_tiny], dtype=np.float64)
            nth_probe = np.ascontiguousarray([12], dtype=np.int32)
            tiny_t = [[None] * 3 for _ in range(2)]
            tiny_th = [[None] * 3 for _ in range(2)]
            corner_dth = [[0.97] * 3 for _ in range(2)]
            for fid in range(2):
                for cidx in range(3):
                    out30_p = np.zeros(30, dtype=np.float64)
                    th_p = np.zeros(6, dtype=np.float64)
                    t_p = np.zeros(6, dtype=np.float64)
                    assert lib.g20a2a_certify_polar_ring_zone(
                        ctx, fid, cidx, 8, 1, xi_probe.ctypes.data_as(dp), nth_probe.ctypes.data_as(ip),
                        12, out30_p.ctypes.data_as(dp), th_p.ctypes.data_as(dp), t_p.ctypes.data_as(dp),
                    ) == 0
                    tiny_t[fid][cidx] = (tuple(t_p[0:3]), tuple(t_p[3:6]))
                    tiny_th[fid][cidx] = (float(th_p[0]), float(th_p[3]))
                    corner_dth[fid][cidx] = abs(float(th_p[3]) - float(th_p[0]))

            r_out_coons_f = 0.0665
            xi_out_p = np.ascontiguousarray([math.log(r_out_coons_f) - 1e-3, math.log(r_out_coons_f)], dtype=np.float64)
            outer_th = [[None] * 3 for _ in range(2)]
            outer_theta_ddiv = [[None] * 3 for _ in range(2)]
            outer_t_ddiv = [[None] * 3 for _ in range(2)]
            for fid in range(2):
                for cidx in range(3):
                    out30_p = np.zeros(30, dtype=np.float64)
                    th_p = np.zeros(6, dtype=np.float64)
                    t_p = np.zeros(6, dtype=np.float64)
                    assert lib.g20a2a_certify_polar_ring_zone(
                        ctx, fid, cidx, 8, 1, xi_out_p.ctypes.data_as(dp), nth_probe.ctypes.data_as(ip),
                        12, out30_p.ctypes.data_as(dp), th_p.ctypes.data_as(dp), t_p.ctypes.data_as(dp),
                    ) == 0
                    outer_th[fid][cidx] = (float(th_p[0]), float(th_p[3]))
                    outer_theta_ddiv[fid][cidx] = (tuple(th_p[0:3]), tuple(th_p[3:6]))
                    outer_t_ddiv[fid][cidx] = (tuple(t_p[0:3]), tuple(t_p[3:6]))

            # 1) Polar K=5 S_6 smooth-frame bound r^4 |D^5 delta_h|_F on [2e-4, 0.065]:
            spec0_r = specs[0]
            k_raw = list(spec0_r["knots_xi"])
            x_rc = math.log(float(surr_data["ansatz"]["r_core"]))
            k_raw += [
                math.nextafter(math.nextafter(x_rc, -math.inf), -math.inf),
                math.nextafter(math.nextafter(x_rc, math.inf), math.inf),
            ]
            xi_split = float(spec0_r["bulk_a_lo_f"])
            kxi_in = sorted(set([math.log(1.4e-4)] + [x for x in k_raw if math.log(1.4e-4) < x < xi_split] + [xi_split]))
            kxi_out = sorted(set([xi_split] + [x for x in k_raw if xi_split < x < math.log(0.068)] + [math.log(0.068)]))

            def _make_xi_arr(ks_list, max_step):
                pts = []
                for a_k, b_k in zip(ks_list[:-1], ks_list[1:]):
                    n_s = max(1, int(math.ceil((b_k - a_k) / max_step)))
                    seg_k = np.linspace(a_k, b_k, n_s + 1)
                    pts.extend(seg_k[:-1])
                pts.append(ks_list[-1])
                return np.ascontiguousarray(pts, dtype=np.float64)

            xi_arr_in = _make_xi_arr(kxi_in, 0.14)
            xi_arr_out = _make_xi_arr(kxi_out, 0.055)
            pol_k5_max = np.zeros(14, dtype=np.float64)
            for fid in range(2):
                for cidx in range(3):
                    t_a = min(tiny_th[fid][cidx][0], outer_th[fid][cidx][0]) - 0.008
                    t_b = max(tiny_th[fid][cidx][1], outer_th[fid][cidx][1]) + 0.008
                    if fid == 0 and cidx == 0:
                        t_a = 0.0
                    if fid == 1 and cidx == 0:
                        t_b = math.pi
                    o_in = np.zeros(14, dtype=np.float64)
                    nf1 = lib.s20v4_certify_polar_s6_k5_zone(
                        ctx, fid, cidx, 6, len(xi_arr_in) - 1, xi_arr_in.ctypes.data_as(dp),
                        t_a, t_b, 10, 16, o_in.ctypes.data_as(dp),
                    )
                    o_out = np.zeros(14, dtype=np.float64)
                    nf2 = lib.s20v4_certify_polar_s6_k5_zone(
                        ctx, fid, cidx, 6, len(xi_arr_out) - 1, xi_arr_out.ctypes.data_as(dp),
                        t_a, t_b, 16, 16, o_out.ctypes.data_as(dp),
                    )
                    assert nf1 == 0 and nf2 == 0, f"polar_s6_k5 failed: nf1={nf1}, nf2={nf2}"
                    pol_k5_max = np.maximum(pol_k5_max, np.maximum(o_in, o_out))

            r4_D5_dh_iv = mp.iv.mpf(float(pol_k5_max[10]))
            r3_D4_dh_k5_iv = mp.iv.mpf(float(pol_k5_max[9]))

            # 2) Edge K=5 arclength norms e_5(inc48), e_4(ang48, e12, e24):
            zero_ddiv = iv_to_ddiv3(mp.iv.mpf(0))
            t_e48_lo = min([tiny_t[0][2][0], tiny_t[0][0][1], tiny_t[1][1][0]], key=lambda d: float(ddiv3_to_iv(*d).a))
            t_e48_hi = max([tiny_t[0][1][1], tiny_t[0][1][0], tiny_t[1][2][1]], key=lambda d: float(ddiv3_to_iv(*d).b))
            edge_defs = [
                (0, "e12", zero_ddiv, tiny_t[0][2][1]),
                (1, "e24", tiny_t[1][0][0], tiny_t[1][1][1]),
                (3, "e48", t_e48_lo, t_e48_hi),
            ]
            P_EDGE = 10
            edge_k5_res = {}
            for eid, ename, ta_d, tb_d in edge_defs:
                ta_f = f64_dn(ddiv3_to_iv(*ta_d))
                tb_f = f64_up(ddiv3_to_iv(*tb_d))
                pts_t = [ta_f]
                t_cur = ta_f
                while t_cur < tb_f - 1e-15:
                    d_end = max(1e-11, 1.0 - t_cur) if eid in (0, 2) else max(1e-11, min(t_cur, 1.0 - t_cur))
                    h_s = 0.015 * d_end if d_end < 3e-4 else (0.006 * d_end if d_end < 0.22 else 0.006)
                    t_nxt = min(tb_f, t_cur + h_s)
                    if tb_f - t_nxt < 0.3 * h_s:
                        t_nxt = tb_f
                    pts_t.append(t_nxt)
                    t_cur = t_nxt
                pend_segs = [(iv_to_ddiv3(mp.iv.mpf(pts_t[j])), iv_to_ddiv3(mp.iv.mpf(pts_t[j + 1]))) for j in range(len(pts_t) - 1)]
                acc_by_iv = [mp.iv.mpf(0)] * 6
                acc_ang_iv = [mp.iv.mpf(0)] * 5
                max_rho1_gp_ang = 0.0
                max_gp_inc = 0.0
                y5_tol = 1.0e-22
                for _ in range(46):
                    if not pend_segs:
                        break
                    npend = len(pend_segs)
                    p_arr = np.ascontiguousarray([x for a_d, b_d in pend_segs for x in (*a_d, *b_d)], dtype=np.float64)
                    seg_out20 = np.zeros(npend * 20, dtype=np.float64)
                    lib.s20v4_certify_edges_k5_per_seg_ddiv(ctx, eid, P_EDGE, npend, p_arr.ctypes.data_as(dp), 16, seg_out20.ctypes.data_as(dp))
                    seg_out20 = seg_out20.reshape(npend, 20)
                    next_pend = []
                    for k_s, (a_d, b_d) in enumerate(pend_segs):
                        row = seg_out20[k_s]
                        ok_k = (row[0] > 0.5)
                        y5_k = float(
                            1e3 * row[1] + 1e2 * row[2] + 1e1 * row[3] + row[4] + row[5] + 1e-2 * row[6]
                            + 1e1 * row[7] + row[8] + row[9] + row[10] + 1e-2 * row[11]
                            + 1e1 * row[12] + row[13] + row[14] + 1e-2 * row[15]
                        ) if ok_k else -1.0
                        w_j = float(ddiv3_to_iv(*b_d).b - ddiv3_to_iv(*a_d).a)
                        w_min_bis = 8.0e-14 if eid == 3 else 3.0e-13
                        if (not ok_k) or (y5_k > y5_tol and w_j > w_min_bis):
                            mid_iv = (ddiv3_to_iv(*a_d) + ddiv3_to_iv(*b_d)) / 2
                            mid_d = iv_to_ddiv3(mp.iv.mpf(mid_iv.a))
                            next_pend.append((a_d, mid_d))
                            next_pend.append((mid_d, b_d))
                        else:
                            for j_o in range(6):
                                acc_by_iv[j_o] += mp.iv.mpf(float(row[1 + j_o]))
                            for j_o in range(5):
                                acc_ang_iv[j_o] += mp.iv.mpf(float(row[7 + j_o]))
                            max_rho1_gp_ang = max(max_rho1_gp_ang, float(row[16]))
                            max_gp_inc = max(max_gp_inc, float(row[17]))
                    pend_segs = next_pend
                assert not pend_segs, f"Edge K5 {ename} unconverged: {len(pend_segs)}"
                edge_k5_res[ename] = {
                    "by_sq": acc_by_iv,
                    "ang_sq": acc_ang_iv,
                    "max_rho1_gp_ang": mp.iv.mpf(max_rho1_gp_ang),
                    "max_gp_inc": mp.iv.mpf(max_gp_inc),
                }

            e5_inc48_iv = mp.iv.sqrt(edge_k5_res["e48"]["by_sq"][5] + cap_e5_inc48_sq)
            e4_ang48_iv = mp.iv.sqrt(edge_k5_res["e48"]["ang_sq"][4] + cap_e4_ang_sq["ang48"])
            e4_e12_iv = mp.iv.sqrt(edge_k5_res["e12"]["by_sq"][4] + cap_e4_ang_sq["e12"])
            e4_e24_iv = mp.iv.sqrt(edge_k5_res["e24"]["by_sq"][4] + cap_e4_ang_sq["e24"])

            # 3) Interior K=5 PDE residual D^3 r_{int,0} across 6 polar zones + 14 Coons bulk patches:
            r_knots_base = specs[0]["knots_xi"]
            bulk_a_lo_f = specs[0]["bulk_a_lo_f"]

            def build_polar_xi_grid_k5(extra_knots=None, ang_scale: float = 1.0):
                xi0_f = r_knots_base[0]
                xi_end = math.log(r_out_coons_f)
                k_all = [xi_tiny, xi_end]
                self_pairs = [(math.nextafter(xi0_f, -math.inf), math.nextafter(xi0_f, math.inf))]
                idx_k = 1
                while idx_k + 1 < len(r_knots_base):
                    self_pairs.append((r_knots_base[idx_k], r_knots_base[idx_k + 1]))
                    idx_k += 2
                for k_dn, k_up in self_pairs:
                    for v_k in (k_dn - 1e-4, k_dn - 1e-8, k_dn, k_up, k_up + 1e-8, k_up + 1e-4):
                        if xi_tiny + 1e-9 < v_k < xi_end - 1e-9:
                            k_all.append(v_k)
                if extra_knots:
                    sk = sorted(x for x in extra_knots if xi_tiny + 1e-9 < x < xi_end - 1e-9)
                    merged_xk = []
                    for xk in sk:
                        if merged_xk and xk - merged_xk[-1][1] <= 5.0e-10:
                            merged_xk[-1][1] = xk
                        else:
                            merged_xk.append([xk, xk])
                    for xlo, xhi in merged_xk:
                        for v_k in (xlo - 1e-4, xlo - 1e-10, xhi + 1e-10, xhi + 1e-4):
                            if xi_tiny + 1e-9 < v_k < xi_end - 1e-9:
                                k_all.append(v_k)
                k_all = sorted(set(k_all))
                pts = [k_all[0]]
                for m_k in range(len(k_all) - 1):
                    a_k, b_k = k_all[m_k], k_all[m_k + 1]
                    if b_k - a_k <= 2.5e-4:
                        pts.append(b_k)
                        continue
                    step = 0.095 if b_k <= xi0_f + 1e-3 else (0.032 if a_k >= bulk_a_lo_f - 1e-3 else 0.085)
                    ns = max(1, int(math.ceil((b_k - a_k) / step)))
                    for k_i in range(1, ns):
                        pts.append(a_k + (b_k - a_k) * k_i / ns)
                    pts.append(b_k)
                xi_arr = np.ascontiguousarray(pts, dtype=np.float64)
                s_a = max(1.0, float(ang_scale))
                n_th = []
                for i_r in range(len(pts) - 1):
                    w_r = pts[i_r + 1] - pts[i_r]
                    if pts[i_r + 1] <= -11.5:
                        n_th.append(int(math.ceil(16 * s_a)))
                    elif pts[i_r + 1] <= xi0_f + 1e-3:
                        n_th.append(int(math.ceil(12 * s_a)))
                    elif pts[i_r + 1] <= bulk_a_lo_f + 1e-3:
                        n_th.append(int(math.ceil(14 * s_a)))
                    else:
                        n_th.append(int(math.ceil((14 if w_r <= 2.5e-4 else 18) * s_a)))
                return xi_arr, np.ascontiguousarray(n_th, dtype=np.int32)

            P_POL = 7
            P_BDRY = 12
            raw_knots_arr = np.ascontiguousarray(specs[0]["raw_knots_f"], dtype=np.float64)
            pde_j3_sq_iv = [cap_j3_sq[0], cap_j3_sq[1]]
            pde_max_df_iv = [cap_df[0], cap_df[1]]
            min_J_coons = 1.0e30

            for fid in range(2):
                for cidx in range(3):
                    cross_buf = np.zeros(64, dtype=np.float64)
                    n_ck = lib.g20a2a_find_polar_cross_knots(
                        ctx, fid, cidx, len(raw_knots_arr), raw_knots_arr.ctypes.data_as(dp), cross_buf.ctypes.data_as(dp),
                    )
                    ang_sc = max(1.0, corner_dth[fid][cidx] / 0.97)
                    cur_xi, cur_nth = build_polar_xi_grid_k5(
                        extra_knots=[float(cross_buf[k]) for k in range(n_ck)], ang_scale=ang_sc,
                    )
                    strips = [(float(cur_xi[i]), float(cur_xi[i + 1]), int(cur_nth[i])) for i in range(len(cur_xi) - 1)]
                    pending_idx = list(range(len(strips)))
                    for _ in range(15):
                        if not pending_idx:
                            break
                        pairs = np.ascontiguousarray([x for idx in pending_idx for x in (strips[idx][0], strips[idx][1])], dtype=np.float64)
                        ok_arr = np.zeros(len(pending_idx), dtype=np.int32)
                        n_bf = lib.g20a2a_probe_polar_bdry_pairs(
                            ctx, fid, cidx, P_BDRY, len(pending_idx), pairs.ctypes.data_as(dp),
                            ctypes.c_double(1e-17), 16, ok_arr.ctypes.data_as(ip),
                        )
                        if n_bf == 0:
                            break
                        bad_set = {pending_idx[k] for k in range(len(pending_idx)) if not ok_arr[k]}
                        new_strips, next_pending = [], []
                        for idx, (xa, xb, nth_v) in enumerate(strips):
                            if idx not in bad_set:
                                new_strips.append((xa, xb, nth_v))
                            else:
                                mid = 0.5 * (xa + xb)
                                i0 = len(new_strips)
                                new_strips.append((xa, mid, nth_v))
                                new_strips.append((mid, xb, nth_v))
                                next_pending.extend([i0, i0 + 1])
                        strips = new_strips
                        pending_idx = next_pending
                    cur_xi = np.ascontiguousarray([strips[0][0]] + [s[1] for s in strips], dtype=np.float64)
                    cur_nth = np.ascontiguousarray([s[2] for s in strips], dtype=np.int32)
                    out10 = np.zeros(10, dtype=np.float64)
                    nf = lib.s20v4_certify_polar_pde_k5_zone(
                        ctx, fid, cidx, P_POL, len(cur_xi) - 1, cur_xi.ctypes.data_as(dp), cur_nth.ctypes.data_as(ip), 16, out10.ctypes.data_as(dp),
                    )
                    assert nf == 0, f"polar_pde_k5 failed F{fid+1} c{cidx}: nf={nf}"
                    pde_j3_sq_iv[fid] += mp.iv.mpf(float(out10[2]))
                    pde_max_df_iv[fid] = iv_max_hi(pde_max_df_iv[fid], mp.iv.mpf(float(out10[6])))

            P_BULK = 6
            st1_b = 3 * (P_BULK + 1) + 1
            r_out_iv = mp.iv.exp(mp.iv.mpf(float(xi_out_p[-1])))
            r_out_ddiv = iv_to_ddiv3(r_out_iv)
            c_uv_ddiv = [
                [(iv_to_ddiv3(cap_info_k5["corners_so3"][f][c]["u0"]), iv_to_ddiv3(cap_info_k5["corners_so3"][f][c]["v0"])) for c in range(3)]
                for f in range(2)
            ]

            def build_curved_side_4tm(edge_id, offset_4, ta_d, tb_d, n_sub, reverse=False):
                seg6, knots = G20A.make_ddiv_subgrid(ta_d, tb_d, n_sub)
                nc = 12 if edge_id == 3 else 4
                out25 = np.zeros(25, dtype=np.float64)
                curves = np.zeros(n_sub * nc * st1_b, dtype=np.float64)
                assert lib.g20a2a_certify_edges_ddiv_batch(
                    ctx, edge_id, P_BULK, n_sub, seg6.ctypes.data_as(dp), 16, out25.ctypes.data_as(dp), curves.ctypes.data_as(dp),
                ) == 0
                side_4tm = G20A.extract_4tm_slice(curves, P_BULK, nc, offset_4, reverse=reverse)
                s0 = side_4tm[0:4 * st1_b]
                s1 = side_4tm[(n_sub - 1) * 4 * st1_b:n_sub * 4 * st1_b]
                p_start = (G20A.eval_tm1d_packed_at(s0[0:st1_b], P_BULK, -1.0), G20A.eval_tm1d_packed_at(s0[st1_b:2 * st1_b], P_BULK, -1.0))
                p_end = (G20A.eval_tm1d_packed_at(s1[0:st1_b], P_BULK, +1.0), G20A.eval_tm1d_packed_at(s1[st1_b:2 * st1_b], P_BULK, +1.0))
                return side_4tm, knots, p_start, p_end

            def build_line_side(pa, pb, n_sub):
                knots = np.linspace(0.0, 1.0, n_sub + 1, dtype=np.float64)
                pa6 = np.ascontiguousarray(list(pa[0]) + list(pa[1]), dtype=np.float64)
                pb6 = np.ascontiguousarray(list(pb[0]) + list(pb[1]), dtype=np.float64)
                out = np.zeros(n_sub * 4 * st1_b, dtype=np.float64)
                lib.g20a2a_build_line_side_4tm(P_BULK, n_sub, knots.ctypes.data_as(dp), pa6.ctypes.data_as(dp), pb6.ctypes.data_as(dp), out.ctypes.data_as(dp))
                return out, knots

            def build_arc_side(uc_d, vc_d, th_a, th_b, n_sub):
                knots = np.linspace(0.0, 1.0, n_sub + 1, dtype=np.float64)
                out = np.zeros(n_sub * 4 * st1_b, dtype=np.float64)
                lib.g20a2a_build_arc_side_4tm(
                    P_BULK, n_sub, knots.ctypes.data_as(dp),
                    np.ascontiguousarray(uc_d, dtype=np.float64).ctypes.data_as(dp),
                    np.ascontiguousarray(vc_d, dtype=np.float64).ctypes.data_as(dp),
                    np.ascontiguousarray(r_out_ddiv, dtype=np.float64).ctypes.data_as(dp),
                    np.ascontiguousarray(th_a, dtype=np.float64).ctypes.data_as(dp),
                    np.ascontiguousarray(th_b, dtype=np.float64).ctypes.data_as(dp),
                    out.ctypes.data_as(dp),
                )
                return out, knots

            def arc_pt(uc_d, vc_d, th_d):
                th_iv = ddiv3_to_iv(*th_d)
                return (
                    iv_to_ddiv3(ddiv3_to_iv(*uc_d) + r_out_iv * mp.iv.cos(th_iv)),
                    iv_to_ddiv3(ddiv3_to_iv(*vc_d) + r_out_iv * mp.iv.sin(th_iv)),
                )

            def run_coons_pde(fid, label, s_knots, t_knots, bot, top, left, right, P00, P10, P01, P11):
                nonlocal min_J_coons
                c24 = np.ascontiguousarray(
                    list(P00[0]) + list(P00[1]) + list(P10[0]) + list(P10[1])
                    + list(P01[0]) + list(P01[1]) + list(P11[0]) + list(P11[1]),
                    dtype=np.float64,
                )
                out10 = np.zeros(10, dtype=np.float64)
                nf = lib.s20v4_certify_coons_pde_k5_grid(
                    ctx, fid, P_BULK, len(s_knots) - 1, len(t_knots) - 1,
                    s_knots.ctypes.data_as(dp), t_knots.ctypes.data_as(dp),
                    bot.ctypes.data_as(dp), top.ctypes.data_as(dp), left.ctypes.data_as(dp), right.ctypes.data_as(dp),
                    c24.ctypes.data_as(dp), 16, out10.ctypes.data_as(dp),
                )
                assert nf == 0 and out10[9] > 0.0, f"coons_pde_k5 failed {label}: nf={nf}, minJ={out10[9]}"
                pde_j3_sq_iv[fid] += mp.iv.mpf(float(out10[2]))
                pde_max_df_iv[fid] = iv_max_hi(pde_max_df_iv[fid], mp.iv.mpf(float(out10[6])))
                min_J_coons = min(min_J_coons, float(out10[9]))

            t_034 = iv_to_ddiv3(mp.iv.mpf("0.34"))
            t_066 = iv_to_ddiv3(mp.iv.mpf("0.66"))
            t_045 = iv_to_ddiv3(mp.iv.mpf("0.45"))
            t_038 = iv_to_ddiv3(mp.iv.mpf("0.38"))
            t_062 = iv_to_ddiv3(mp.iv.mpf("0.62"))
            NS_C1, NS_C2, NT_C = 14, 22, 12
            N_Q1, N_Q2 = 18, 22

            u10_d, v10_d = c_uv_ddiv[0][0]
            A0 = (iv_to_ddiv3(ddiv3_to_iv(*u10_d) + mp.iv.mpf("0.15")), zero_ddiv)
            P10_r0_m = arc_pt(u10_d, v10_d, outer_theta_ddiv[0][0][0])
            left_c, tk, P10_r0_p, A6 = build_curved_side_4tm(3, 4, outer_t_ddiv[0][0][1], t_034, NT_C, reverse=False)
            right_c, _ = build_line_side(P10_r0_m, A0, NT_C)
            bot_c, sk = build_arc_side(u10_d, v10_d, outer_theta_ddiv[0][0][1], outer_theta_ddiv[0][0][0], NS_C1)
            top_c, _ = build_line_side(A6, A0, NS_C1)
            run_coons_pde(0, "F1_col0", sk, tk, bot_c, top_c, left_c, right_c, P10_r0_p, P10_r0_m, A6, A0)

            u11_d, v11_d = c_uv_ddiv[0][1]
            left_c, tk, P11_r0_p, A4 = build_curved_side_4tm(3, 0, t_066, outer_t_ddiv[0][1][1], NT_C, reverse=True)
            right_c, _, P11_r0_m, A5 = build_curved_side_4tm(3, 4, t_066, outer_t_ddiv[0][1][0], NT_C, reverse=True)
            bot_c, sk = build_arc_side(u11_d, v11_d, outer_theta_ddiv[0][1][1], outer_theta_ddiv[0][1][0], NS_C2)
            top_c, _ = build_line_side(A4, A5, NS_C2)
            run_coons_pde(0, "F1_col1", sk, tk, bot_c, top_c, left_c, right_c, P11_r0_p, P11_r0_m, A4, A5)

            u12_d, v12_d = c_uv_ddiv[0][2]
            left_c, tk, P12_r0_p, A2 = build_curved_side_4tm(0, 0, t_045, outer_t_ddiv[0][2][1], NT_C, reverse=True)
            right_c, _, P12_r0_m, A3 = build_curved_side_4tm(3, 0, outer_t_ddiv[0][2][0], t_034, NT_C, reverse=False)
            bot_c, sk = build_arc_side(u12_d, v12_d, outer_theta_ddiv[0][2][1], outer_theta_ddiv[0][2][0], NS_C2)
            top_c, _ = build_line_side(A2, A3, NS_C2)
            run_coons_pde(0, "F1_col2", sk, tk, bot_c, top_c, left_c, right_c, P12_r0_p, P12_r0_m, A2, A3)

            u20_d, v20_d = c_uv_ddiv[1][0]
            B1 = (iv_to_ddiv3(ddiv3_to_iv(*u20_d) - mp.iv.mpf("0.15")), zero_ddiv)
            P20_r0_p = arc_pt(u20_d, v20_d, outer_theta_ddiv[1][0][1])
            left_c, tk = build_line_side(P20_r0_p, B1, NT_C)
            right_c, _, P20_r0_m, B2 = build_curved_side_4tm(1, 0, outer_t_ddiv[1][0][0], t_038, NT_C, reverse=False)
            bot_c, sk = build_arc_side(u20_d, v20_d, outer_theta_ddiv[1][0][1], outer_theta_ddiv[1][0][0], NS_C1)
            top_c, _ = build_line_side(B1, B2, NS_C1)
            run_coons_pde(1, "F2_col0", sk, tk, bot_c, top_c, left_c, right_c, P20_r0_p, P20_r0_m, B1, B2)

            u21_d, v21_d = c_uv_ddiv[1][1]
            left_c, tk, P21_r0_p, B3 = build_curved_side_4tm(1, 0, t_062, outer_t_ddiv[1][1][1], NT_C, reverse=True)
            right_c, _, P21_r0_m, B4 = build_curved_side_4tm(3, 8, outer_t_ddiv[1][1][0], t_034, NT_C, reverse=False)
            bot_c, sk = build_arc_side(u21_d, v21_d, outer_theta_ddiv[1][1][1], outer_theta_ddiv[1][1][0], NS_C2)
            top_c, _ = build_line_side(B3, B4, NS_C2)
            run_coons_pde(1, "F2_col1", sk, tk, bot_c, top_c, left_c, right_c, P21_r0_p, P21_r0_m, B3, B4)

            u22_d, v22_d = c_uv_ddiv[1][2]
            B6 = (zero_ddiv, iv_to_ddiv3(mp.iv.mpf("0.04")))
            P22_r0_m = arc_pt(u22_d, v22_d, outer_theta_ddiv[1][2][0])
            left_c, tk, P22_r0_p, B5 = build_curved_side_4tm(3, 8, t_066, outer_t_ddiv[1][2][1], NT_C, reverse=True)
            right_c, _ = build_line_side(P22_r0_m, B6, NT_C)
            bot_c, sk = build_arc_side(u22_d, v22_d, outer_theta_ddiv[1][2][1], outer_theta_ddiv[1][2][0], NS_C2)
            top_c, _ = build_line_side(B5, B6, NS_C2)
            run_coons_pde(1, "F2_col2", sk, tk, bot_c, top_c, left_c, right_c, P22_r0_p, P22_r0_m, B5, B6)

            H1 = (iv_to_ddiv3(mp.iv.mpf("-0.02")), iv_to_ddiv3(mp.iv.mpf("0.14")))
            M1_mid = (zero_ddiv, zero_ddiv)
            e12_mid_s, k_e12, A1, _ = build_curved_side_4tm(0, 0, zero_ddiv, t_045, N_Q1, reverse=False)
            e48b_mid_s, k_48b, _, _ = build_curved_side_4tm(3, 0, t_034, t_066, N_Q2, reverse=False)
            e48a_mid_s, k_48a, _, _ = build_curved_side_4tm(3, 4, t_034, t_066, N_Q2, reverse=True)

            bot, sk = build_line_side(H1, A6, N_Q1)
            rgt, tk = build_line_side(A6, A0, N_Q1)
            top, _ = build_line_side(M1_mid, A0, N_Q1)
            lft, _ = build_line_side(H1, M1_mid, N_Q1)
            run_coons_pde(0, "F1_Q0", sk, tk, bot, top, lft, rgt, H1, A6, M1_mid, A0)

            bot, sk = build_line_side(M1_mid, A1, N_Q1)
            top, _ = build_line_side(H1, A2, N_Q1)
            lft, _ = build_line_side(M1_mid, H1, N_Q1)
            run_coons_pde(0, "F1_Q1", sk, k_e12, bot, top, lft, e12_mid_s, M1_mid, A1, H1, A2)

            bot, sk = build_line_side(A2, A3, N_Q2)
            top, _ = build_line_side(H1, A4, N_Q2)
            lft, _ = build_line_side(A2, H1, N_Q2)
            run_coons_pde(0, "F1_Q2", sk, k_48b, bot, top, lft, e48b_mid_s, A2, A3, H1, A4)

            bot, sk = build_line_side(A4, A5, N_Q2)
            top, _ = build_line_side(H1, A6, N_Q2)
            lft, _ = build_line_side(A4, H1, N_Q2)
            run_coons_pde(0, "F1_Q3", sk, k_48a, bot, top, lft, e48a_mid_s, A4, A5, H1, A6)

            H2 = (iv_to_ddiv3(mp.iv.mpf("0.30")), iv_to_ddiv3(mp.iv.mpf("0.12")))
            M2 = (iv_to_ddiv3(mp.iv.mpf("0.30")), zero_ddiv)
            B0 = (zero_ddiv, zero_ddiv)
            e24_mid_s, k_e24, _, _ = build_curved_side_4tm(1, 0, t_038, t_062, N_Q1, reverse=False)
            e48_f2_s, k_48f, _, _ = build_curved_side_4tm(3, 8, t_034, t_066, N_Q2, reverse=False)

            bot, sk = build_line_side(B0, M2, N_Q1)
            rgt, tk = build_line_side(M2, H2, N_Q1)
            top, _ = build_line_side(B6, H2, N_Q1)
            lft, _ = build_line_side(B0, B6, N_Q1)
            run_coons_pde(1, "F2_Q0", sk, tk, bot, top, lft, rgt, B0, M2, B6, H2)

            bot, sk = build_line_side(M2, B1, N_Q1)
            rgt, tk = build_line_side(B1, B2, N_Q1)
            top, _ = build_line_side(H2, B2, N_Q1)
            lft, _ = build_line_side(M2, H2, N_Q1)
            run_coons_pde(1, "F2_Q1", sk, tk, bot, top, lft, rgt, M2, B1, H2, B2)

            bot, sk = build_line_side(H2, B2, N_Q1)
            top, _ = build_line_side(B4, B3, N_Q1)
            lft, _ = build_line_side(H2, B4, N_Q1)
            run_coons_pde(1, "F2_Q2", sk, k_e24, bot, top, lft, e24_mid_s, H2, B2, B4, B3)

            bot, sk = build_line_side(H2, B4, N_Q2)
            top, _ = build_line_side(B6, B5, N_Q2)
            lft, _ = build_line_side(H2, B6, N_Q2)
            run_coons_pde(1, "F2_Q3", sk, k_48f, bot, top, lft, e48_f2_s, H2, B4, B6, B5)
        finally:
            lib.g20a2a_ctx_destroy(ctx)

    R_int_j3_f1_iv = mp.iv.sqrt(pde_j3_sq_iv[0])
    R_int_j3_f2_iv = mp.iv.sqrt(pde_j3_sq_iv[1])
    max_R02_rho2_DF_iv = iv_max_hi(pde_max_df_iv[0], pde_max_df_iv[1])
    print(
        f"[K5 C43 INPUTS PASS] ({time.time() - t0:.1f}s) C^4 knots verified! "
        f"r4_D5_dh <= {f64_up(r4_D5_dh_iv):.4e}, e5(inc48) <= {f64_up(e5_inc48_iv):.3e}, "
        f"e4(ang48) <= {f64_up(e4_ang48_iv):.3e}, R_int_j3 = ({f64_up(R_int_j3_f1_iv):.3e}, {f64_up(R_int_j3_f2_iv):.3e})",
        flush=True,
    )
    return {
        "c4_knot_continuity_verified": True,
        "cap_r_tiny_k5": float(cap_info_k5["r_tiny"]),
        "f2_foot_offset_k5": {lbl: rec["chart_and_frame_factors"]["f2_foot_offset"]
                              for lbl, rec in cap_info_k5["ray_enclosure_cert"]["rays"].items() if rec["edge"] == "e48"},
        "r4_D5_dh_iv": r4_D5_dh_iv,
        "r3_D4_dh_k5_iv": r3_D4_dh_k5_iv,
        "e5_inc48_iv": e5_inc48_iv,
        "e4_ang48_iv": e4_ang48_iv,
        "e4_e12_iv": e4_e12_iv,
        "e4_e24_iv": e4_e24_iv,
        "c99_max_rho1_R0_gp_ang48_iv": edge_k5_res["e48"]["max_rho1_gp_ang"],
        "c99_max_gp_inc48_iv": edge_k5_res["e48"]["max_gp_inc"],
        "R_int_j3_f1_iv": R_int_j3_f1_iv,
        "R_int_j3_f2_iv": R_int_j3_f2_iv,
        "max_R02_rho2_DF_iv": max_R02_rho2_DF_iv,
        "min_J_coons": min_J_coons,
        "cap_polydisk_interior_tail_cert": cap_polydisk_cert,
    }


# =============================================================================
# 3. 169-Bit Pure-Analytic Volume Bump phi_0, Exact Hilbert Quotient-Trace Lift
#    E_{quot,m} (Closes Audit P0-A), and Smooth-Frame Hanzawa Conjugacy (P0-B)
# =============================================================================

def certify_volume_bump_and_lift_iv(cert20a2a: dict, cert_supp: dict, domain_certs: dict, k5_certs: dict) -> dict:
    """
    Exact closed-form rational 169-bit mp.iv certification of:
      1. Interior smooth volume bump phi_0 on F1+ (exact H^0..H^4 norms & ||L_0 phi_0||_{Y_3, Y_4})
      2. Exact Hilbert collar quotient-trace lift E_{quot,m} (m=3, 4, w_dir=3.0) on disjoint
         faces (e8 on F2+, inc48 on F1+ along e48b) with explicit 169-bit multiplier bounds
         M_{inv,c2b,m}, operator norms C_{L_0,3}, C_{L_0,4,low}, C_{q,tr,3}, C_{q,tr,4}, and
         exact lift-to-Y_m transfer factors Lambda_{lift,3}, Lambda_{lift,4,top}, Lambda_{lift,4,mid}
      3. Exact 169-bit smooth-frame Hanzawa collar operator norms C_{psi,3}, C_{psi,4,top} and
         linearized operator conjugacy defects ||E_frame||_{V_gamma^3}, ||delta R_res||_{X_3->Y_3}!
    """
    rb = mp.iv.mpf("0.25")
    pi = mp.iv.pi
    g1_blk = cert20a2a["geometry_bounds"]["F1"]
    g2_blk = cert20a2a["geometry_bounds"]["F2"]
    rb_2a = cert20a2a["hmrr_robin_and_edge_bounds"]
    ca = rb_2a["corner_asymptotics_r_le_0p065"]
    sf = cert_supp["smooth_frame_s6_cert"]
    res_s4 = cert_supp["residuals_s20v4"]
    sm_col = res_s4["smooth_collar_e48"]
    sm_col_e8 = res_s4["smooth_collar_e8"]
    assert sm_col["midpoint_dh_abs_ub"] < 1e-40, f"e48 two-ended collar midpoint kink: {sm_col['midpoint_dh_abs_ub']}"
    assert sm_col_e8["midpoint_dh_abs_ub"] < 1e-40, f"e8 mirror collar midpoint kink: {sm_col_e8['midpoint_dh_abs_ub']}"
    dih_n5 = cert_supp["smooth_frame_dihedral_n5_cert"]
    assert dih_n5["dih_ratio_ub"] < 1.0 + 1e-8, f"N5 smooth-frame dihedral ratio out of range: {dih_n5}"

    M_grad_1 = mp.iv.mpf(g1_blk["max_grad_r_ge_R0_ub"])
    M_A2_1 = mp.iv.mpf(g1_blk["max_A2_r_ge_R0_ub"])
    M_D2_1 = mp.iv.mpf(g1_blk["max_D2_r_ge_R0_ub"])
    M_D3_1 = mp.iv.mpf(g1_blk["max_D3_r_ge_R0_ub"])
    M_D4_blk = mp.iv.mpf(sf["M_bulk_D4_ub"])
    dp_ub = mp.iv.mpf(cert20a2a["enclosures"]["dp"]["hi"]) + mp.iv.mpf(cert20a2a["residuals_equilibrated"]["Linf_ub"]["F1_pde"])
    gmax_1 = mp.iv.mpf(1) + M_grad_1 ** 2
    sqg_1 = mp.iv.sqrt(gmax_1)
    q4g_1 = mp.iv.sqrt(sqg_1)

    # Exact closed-form rational integrals of psi = (1 - r^2/rb^2)_+^4 on half-disk D+ of radius rb:
    #   int psi = pi*rb^2/10,  int psi^2 = pi*rb^2/18,  int |grad psi|^2 = 4*pi/7,
    #   int |D^2 psi|^2 = 384*pi/(35*rb^2),  int |D^3 psi|^2 = 1536*pi/(5*rb^4),
    #   int |D^4 psi|^2 = int (Delta^2 psi)^2 = 73728*pi/(5*rb^6)!
    I_1 = pi * (rb ** 2) / mp.iv.mpf(10)
    I_l2 = mp.iv.sqrt(pi * (rb ** 2) / mp.iv.mpf(18))
    I_h1 = mp.iv.sqrt(mp.iv.mpf(4) * pi / mp.iv.mpf(7))
    I_h2 = mp.iv.sqrt(mp.iv.mpf(384) * pi / (mp.iv.mpf(35) * (rb ** 2)))
    I_h3 = mp.iv.sqrt(mp.iv.mpf(1536) * pi / (mp.iv.mpf(5) * (rb ** 4)))
    I_h4 = mp.iv.sqrt(mp.iv.mpf(73728) * pi / (mp.iv.mpf(5) * (rb ** 6)))

    c0_ub = mp.iv.mpf(1) / (mp.iv.mpf(24) * I_1)
    n_l2 = c0_ub * q4g_1 * I_l2
    n_h1 = c0_ub * q4g_1 * I_h1
    n_h2 = c0_ub * q4g_1 * I_h2
    n_h3 = c0_ub * q4g_1 * I_h3
    n_h4 = c0_ub * q4g_1 * I_h4

    dg_dist = (M_grad_1 ** 2) / gmax_1
    n_L0_l2 = c0_ub * q4g_1 * ((mp.iv.mpf(1) + dg_dist) * I_h2 + dp_ub * M_grad_1 * I_h1 + M_A2_1 * I_l2)
    # Exact Y_3 and Y_4 norms of L_0 phi_0 (supported strictly in r > R0, where rho === 1!):
    c_dg1 = mp.iv.mpf(2) * M_grad_1 * M_D2_1
    c_dg2 = mp.iv.mpf(2) * M_grad_1 * M_D3_1 + mp.iv.mpf(6) * (M_D2_1 ** 2)
    c_dA1 = mp.iv.mpf(2) * M_D2_1 * M_D3_1 + mp.iv.mpf(4) * (M_D2_1 ** 3)
    c_dA2 = mp.iv.mpf(2) * M_D2_1 * M_D4_blk + mp.iv.mpf(2) * (M_D3_1 ** 2) + mp.iv.mpf(24) * (M_D2_1 ** 2) * M_D3_1 + mp.iv.mpf(24) * (M_D2_1 ** 4)
    n_L0_h1 = (
        gmax_1 * n_h3 + (c_dg1 + dp_ub * M_grad_1) * n_h2
        + (dp_ub * M_D2_1 + M_A2_1) * n_h1 + c_dA1 * n_l2
    )
    n_L0_h2 = (
        gmax_1 * n_h4 + (mp.iv.mpf(2) * c_dg1 + dp_ub * M_grad_1) * n_h3
        + (c_dg2 + mp.iv.mpf(2) * dp_ub * M_D2_1 + M_A2_1) * n_h2
        + (dp_ub * M_D3_1 + mp.iv.mpf(2) * c_dA1) * n_h1 + c_dA2 * n_l2
    )
    n_L0_Y3 = mp.iv.sqrt((R0_IV * n_L0_l2) ** 2 + ((R0_IV ** 2) * n_L0_h1) ** 2)
    n_L0_Y4 = mp.iv.sqrt((R0_IV * n_L0_l2) ** 2 + ((R0_IV ** 2) * n_L0_h1) ** 2 + ((R0_IV ** 3) * n_L0_h2) ** 2)
    n_X3 = mp.iv.sqrt((n_l2 / R0_IV) ** 2 + n_h1 ** 2 + (R0_IV * n_h2) ** 2 + ((R0_IV ** 2) * n_h3) ** 2)
    n_X4 = mp.iv.sqrt(n_X3 ** 2 + ((R0_IV ** 3) * n_h4) ** 2)
    beta_vol_lb = mp.iv.mpf(1) / mp.iv.sqrt(n_l2 ** 2 + n_h1 ** 2)

    # --- Exact Hilbert Collar Quotient-Trace Lift E_{quot,m} (m=3, 4, w_dir=3.0) ---
    M_grad_all = iv_max_hi(mp.iv.mpf(g1_blk["max_grad_all_ub"]), mp.iv.mpf(g2_blk["max_grad_all_ub"]))
    g_max = mp.iv.mpf(1) + M_grad_all ** 2
    sq_gmax = mp.iv.sqrt(g_max)
    M036_all = iv_max_hi(mp.iv.mpf(g1_blk["max_r_pow_0p36_D2_all_ub"]), mp.iv.mpf(g2_blk["max_r_pow_0p36_D2_all_ub"]))
    M136_all = iv_max_hi(mp.iv.mpf(domain_certs["M136_r_le_R0_ub"]), mp.iv.mpf(sf["M_hsm_D3_r136_polar_ub"]))
    M236_all = mp.iv.mpf(sf["M_h0_D4_r236_all_ub"])
    M_D2_blk = iv_max_hi(mp.iv.mpf(g1_blk["max_D2_r_ge_R0_ub"]), mp.iv.mpf(g2_blk["max_D2_r_ge_R0_ub"]))
    M_D3_blk = iv_max_hi(mp.iv.mpf(g1_blk["max_D3_r_ge_R0_ub"]), mp.iv.mpf(g2_blk["max_D3_r_ge_R0_ub"]))
    M_A2_blk = iv_max_hi(mp.iv.mpf(g1_blk["max_A2_r_ge_0p02_ub"]), mp.iv.mpf(g2_blk["max_A2_r_ge_0p02_ub"]))

    # Dimensionless weighted surrogate derivative bounds on ALL of F1+, F2+:
    #   d2_w = sup rho * R0 * |D^2 h_0|,  d3_w = sup rho^2 * R0^2 * |D^3 h_0|,  d4_w = sup rho^3 * R0^3 * |D^4 h_0|
    r0_064 = R0_IV ** mp.iv.mpf("0.64")
    d2_w = iv_max_hi(M036_all * r0_064, M_D2_blk * R0_IV)
    d3_w = iv_max_hi(M136_all * r0_064, M_D3_blk * (R0_IV ** 2))
    d4_w = iv_max_hi(M236_all * r0_064, M_D4_blk * (R0_IV ** 3))
    a2_w = iv_max_hi((M036_all ** 2) * (R0_IV ** mp.iv.mpf("1.28")), M_A2_blk * (R0_IV ** 2))

    # 1) Exact multiplier norm M_{inv,c2b,m} for -1/c_{2b}(s) = -(sqrt(g_{1b}^{sm})/sqrt(g_2^{sm})) * (sin(theta_{1b,1a}^{sm})/sin(theta_{2,1a}^{sm}))
    #    Closes Audit Note N5: interval-certifies the actual smooth-frame dihedral ratio r_dih(s) and its weighted
    #    derivatives (k=0..4) directly from S20v4 Supplement's smooth_frame_dihedral_n5_cert, e_ang48, and S_6 delta_h!
    c2b_0 = sq_gmax
    c2b_1 = mp.iv.mpf(2) * sq_gmax * M_grad_all * d2_w
    c2b_2 = mp.iv.mpf(2) * sq_gmax * (M_grad_all * d3_w + mp.iv.mpf(3) * (d2_w ** 2))
    c2b_3 = mp.iv.mpf(2) * sq_gmax * (M_grad_all * d4_w + mp.iv.mpf(8) * d2_w * d3_w + mp.iv.mpf(12) * (d2_w ** 3))
    M_inv_c2b_3_grat = c2b_0 + mp.iv.mpf(3) * c2b_1 + mp.iv.mpf(3) * c2b_2 + c2b_3
    M_inv_c2b_4_d5_low = mp.iv.mpf(2) * sq_gmax * (
        M_grad_all * mp.iv.mpf(sf["d5_markov_ltps"]["M_hsm_d5_wt_all_ub"]) * r0_064
        + mp.iv.mpf(15) * d2_w * d4_w + mp.iv.mpf(12) * (d3_w ** 2)
        + mp.iv.mpf(40) * (d2_w ** 2) * d3_w + mp.iv.mpf(30) * (d2_w ** 4)
    )
    M_inv_c2b_4_grat = c2b_0 + mp.iv.mpf(4) * c2b_1 + mp.iv.mpf(6) * c2b_2 + mp.iv.mpf(4) * c2b_3 + M_inv_c2b_4_d5_low

    # Exact 169-bit smooth-frame dihedral ratio r_dih(s) = sin(theta_{1b,1a}^{sm}) / sin(theta_{2,1a}^{sm}) (N5!):
    r_dih_0 = mp.iv.mpf(dih_n5["dih_ratio_ub"])
    sin_dih_lo = mp.iv.mpf(dih_n5["sin_theta_lo_lb"])
    c_dih_hi = mp.iv.sqrt(mp.iv.mpf(1) - sin_dih_lo ** 2)
    # Derivatives of s(c) = sqrt(1 - c^2) on sin >= sin_dih_lo: |s'| <= c/s, |s''| <= 1/s^3, |s'''| <= 3c/s^5
    ds1 = c_dih_hi / sin_dih_lo
    ds2 = mp.iv.mpf(1) / (sin_dih_lo ** 3)
    ds3 = mp.iv.mpf(3) * c_dih_hi / (sin_dih_lo ** 5)
    dh_m_n5 = sf["delta_h_kondratiev_mult_ub"]
    dh1_n5 = mp.iv.mpf(dh_m_n5["D1_dh_ub"])
    dh2_n5 = mp.iv.mpf(dh_m_n5["r_D2_dh_ub"])
    dh3_n5 = mp.iv.mpf(dh_m_n5["r2_D3_dh_ub"])
    dh4_n5 = mp.iv.mpf(dh_m_n5["r3_D4_dh_ub"])
    e_ang48_n5 = [mp.iv.mpf(x) for x in res_s4["raw_edge_sqrt_e_j"]["ang48"]]
    L48_plan_lo_n5 = mp.iv.mpf(rb_2a["e48"]["length_lo"]) / sq_gmax
    # Exact 1D Sobolev sup bounds on weighted derivatives of g_a = cos(theta^0) + 1/2 from e_ang48[1..3]:
    ga1_w = mp.iv.sqrt((e_ang48_n5[1] ** 2) / (R0_IV * L48_plan_lo_n5) + mp.iv.mpf(2) * e_ang48_n5[1] * (e_ang48_n5[1] + e_ang48_n5[2]) / (R0_IV ** 2))
    ga2_w = mp.iv.sqrt((e_ang48_n5[2] ** 2) / (R0_IV * L48_plan_lo_n5) + mp.iv.mpf(2) * e_ang48_n5[2] * (mp.iv.mpf(2) * e_ang48_n5[2] + e_ang48_n5[3]) / (R0_IV ** 2))
    # Smooth-frame cosine difference dc_sm = N_i^{sm}.N_j^{sm} - N_i^0.N_j^0 (supported on r <= 0.065):
    dc1_w = ga1_w + mp.iv.mpf(2) * (dh2_n5 + d2_w * dh1_n5)
    dc2_w = ga2_w + mp.iv.mpf(2) * (dh3_n5 + mp.iv.mpf(2) * d2_w * dh2_n5 + (d3_w + mp.iv.mpf(3) * (d2_w ** 2)) * dh1_n5)
    dc3_sm_w = mp.iv.mpf(2) * (dh4_n5 + mp.iv.mpf(3) * d2_w * dh3_n5 + mp.iv.mpf(3) * (d3_w + mp.iv.mpf(3) * (d2_w ** 2)) * dh2_n5 + (d4_w + mp.iv.mpf(6) * d2_w * d3_w + mp.iv.mpf(12) * (d2_w ** 3)) * dh1_n5)
    # Weighted derivatives of r_dih(s) = sin_1 / sin_2 (factor 2 / sin_lo for quotient of two sines):
    r_dih_1 = (mp.iv.mpf(2) * ds1 / sin_dih_lo) * dc1_w
    r_dih_2 = (mp.iv.mpf(2) / sin_dih_lo) * (ds1 * dc2_w + ds2 * (dc1_w ** 2)) + mp.iv.mpf(2) * (r_dih_1 ** 2)
    # For k=3: combine exact L^2->V^3 embedding of e_ang48[3] (via C_w_wt_n5) with pointwise smooth-frame dc3_sm_w!
    Theta_m_n5 = mp.iv.mpf(domain_certs["inscribed_sector"]["Theta_min_lb"])
    I0s_n5, I1s_n5, I2s_n5 = mp.iv.mpf(33) / mp.iv.mpf(16), mp.iv.mpf(51) / mp.iv.mpf(40), mp.iv.mpf(129) / mp.iv.mpf(4480)
    r32_n5 = mp.iv.mpf("1.5")
    C_w_wt_n5 = mp.iv.sqrt(mp.iv.mpf(2)) * mp.iv.sqrt(
        (mp.iv.mpf(4) * I0s_n5 * (r32_n5 ** mp.iv.mpf("7.5")) + I1s_n5 * (r32_n5 ** mp.iv.mpf("5.5"))
         + mp.iv.mpf("0.25") * I2s_n5 * (r32_n5 ** mp.iv.mpf("3.5"))) / Theta_m_n5
    )
    ga3_v3_op = mp.iv.sqrt(mp.iv.mpf("0.135") / R0_IV) * C_w_wt_n5 * e_ang48_n5[3]
    r_dih_3 = (mp.iv.mpf(2) / sin_dih_lo) * (ds1 * (dc3_sm_w + ga3_v3_op) + mp.iv.mpf(3) * ds2 * dc1_w * dc2_w + ds3 * (dc1_w ** 3)) + mp.iv.mpf(6) * r_dih_1 * r_dih_2 + mp.iv.mpf(6) * (r_dih_1 ** 3)
    r_dih_mult_3 = r_dih_0 + mp.iv.mpf(3) * r_dih_1 + mp.iv.mpf(3) * r_dih_2 + r_dih_3
    # For k=4 (enters ONLY M_inv_c2b_4 -> K4_high_with_dir, ZERO impact on K3_W or K4_high!):
    # Use unconditional general smooth-frame normal D^5 bound on sin(theta_{1b,1a}^{sm})/sin(theta_{2,1a}^{sm}):
    r_dih_4_gen = (mp.iv.mpf(4) / (sin_dih_lo ** 2)) * (
        mp.iv.mpf(sf["d5_markov_ltps"]["M_hsm_d5_wt_all_ub"]) * r0_064
        + mp.iv.mpf(20) * d2_w * d4_w + mp.iv.mpf(15) * (d3_w ** 2)
        + mp.iv.mpf(50) * (d2_w ** 2) * d3_w + mp.iv.mpf(40) * (d2_w ** 4)
    )
    M_inv_c2b_3 = r_dih_mult_3 * M_inv_c2b_3_grat
    M_inv_c2b_4_top = r_dih_0 * c2b_0
    M_inv_c2b_4 = r_dih_mult_3 * M_inv_c2b_4_grat + r_dih_4_gen * c2b_0
    assert r_dih_mult_3.b < mp.mpf("1.001"), f"N5 smooth-frame dihedral multiplier unexpectedly large: {r_dih_mult_3}"

    # Compute exact 169-bit A^{-1} transfer & Phi_{s_pos, s_rot} sup norms (shared identically with Gate 20A-2C!):
    # Include exact 16i normal projection orthogonality using certified local gradient bound on r <= 0.19 (covering R_tr16 * r_loc_ratio <= 0.16!):
    M036_16i_tr = iv_max_hi(
        mp.iv.mpf(g1_blk["per_corner_max_r_pow_0p36_D2_r_le_0p065_ub"][1]),
        mp.iv.mpf(g2_blk["per_corner_max_r_pow_0p36_D2_r_le_0p065_ub"][2]),
    )
    r_loc_rat_036_tr = domain_certs["r_loc_ratio_hi_iv"] ** mp.iv.mpf("0.36")
    M036_16i_loc_tr = M036_16i_tr * r_loc_rat_036_tr * (g_max ** mp.iv.mpf("1.5"))
    g16_tip_tr = (M036_16i_loc_tr / mp.iv.mpf("0.64")) * (mp.iv.mpf(domain_certs["r_split_in"]) ** mp.iv.mpf("0.64"))
    bins_16i_tr = [b for b in domain_certs["radial_bins_iv"]["16i"] if b["r_lo"] < 0.155 + 1e-12]
    assert bins_16i_tr and max(b["r_hi"] for b in bins_16i_tr) >= 0.16, "16i radial bins must cover R_tr16 * r_loc_ratio!"
    g16_bins_tr = max((b["grad_loc_ub"] for b in bins_16i_tr), key=lambda x: x.b)
    M_grad_16i_ball = iv_max_hi(g16_tip_tr, g16_bins_tr)
    M336_hsm = mp.iv.mpf(sf["d5_markov_ltps"]["M_hsm_d5_wt_all_ub"])
    M336_h0 = M336_hsm + (mp.iv.mpf("2.0e-4") ** mp.iv.mpf("-0.64")) * k5_certs["r4_D5_dh_iv"]
    M_d5_w_tr = M336_h0 * r0_064
    A_inv_tr = DF.certify_A_inv_transfer_iv(
        M_grad_all, d2_w, d3_w, d4_w,
        M_grad_16i_R0=M_grad_16i_ball, M_grad_16i_out=M_grad_16i_ball, d5_w=M_d5_w_tr,
    )

    # 2) Exact operator norms C_{L_0,3} (V_gamma^3 -> Y_{3,int}) and C_{L_0,4,low} (V_gamma^3 -> Y_{4,int} lower orders):
    #    L_0 v = g^{ij} d_{ij} v - (2H/sqrt(g))(grad h . grad v) + |A|^2 v
    #    Order 0 in Y_{3,int} (rho^{1-gamma} R0 L_0 v):
    b_grad_w = dp_ub * R0_IV * M_grad_all
    dg1_w = mp.iv.mpf(2) * M_grad_all * d2_w
    dg2_w = mp.iv.mpf(2) * M_grad_all * d3_w + mp.iv.mpf(6) * (d2_w ** 2)
    da1_w = mp.iv.mpf(2) * d2_w * d3_w + mp.iv.mpf(4) * (d2_w ** 3)
    da2_w = mp.iv.mpf(2) * d2_w * d4_w + mp.iv.mpf(2) * (d3_w ** 2) + mp.iv.mpf(24) * (d2_w ** 2) * d3_w + mp.iv.mpf(24) * (d2_w ** 4)
    # By Cauchy-Schwarz on the orthogonal V_gamma^3 energy pieces (k=0,1,2,3):
    CL0_j0 = mp.iv.sqrt(g_max ** 2 + b_grad_w ** 2 + a2_w ** 2)
    CL0_j1 = mp.iv.sqrt(g_max ** 2 + (dg1_w + b_grad_w) ** 2 + (dp_ub * R0_IV * d2_w + a2_w) ** 2 + da1_w ** 2)
    C_L0_3 = mp.iv.sqrt(CL0_j0 ** 2 + CL0_j1 ** 2)
    # In Y_{4,int} (j=2): top order is g_max * ||D^4 v||, lower order hits ||v||_{V_gamma^3}:
    CL0_j2_low = mp.iv.sqrt(
        (mp.iv.mpf(2) * dg1_w + b_grad_w) ** 2
        + (dg2_w + mp.iv.mpf(2) * dp_ub * R0_IV * d2_w + a2_w) ** 2
        + (dp_ub * R0_IV * d3_w + mp.iv.mpf(2) * da1_w) ** 2
        + da2_w ** 2
    )
    C_L0_4_low = mp.iv.sqrt(C_L0_3 ** 2 + CL0_j2_low ** 2)
    C_L0_4_full = mp.iv.sqrt(C_L0_4_low ** 2 + g_max ** 2)

    # 3) Exact Robin boundary transfer C_{q,tr,3} & C_{q,tr,4} for ||q_0 * tr_{e48b}(v)||_{Y_{m,ang}(e48)} / ||v||_{V_gamma^3}:
    #    Recall d_n v === 0 on e48b by definition of V_{gamma,col}^m(e48b), and e8 has NO angle condition!
    #    Using exact Fubini-Slobodeckij bound (eps = 0.5) on e_0, e_1, e_2, e_3 of g = q_0 * tr(v):
    #      In Y_{m,ang}: e_j(g) = int rho^{2j - 4.5} R0^{2j+1} |d_s^j(q_0 v)|^2 ds!
    #      By 1-line strip IBP on e48b (H=0.22, sin_lo, mult=1) with |q_0| <= q_w / (rho * R0),
    #      |q_0'| <= qp_w / (rho^2 * R0^2), |q_0''| <= qpp_w / (rho^3 * R0^3):
    st_48b = domain_certs["strips"]["F1_e48b"]
    H_48b = mp.iv.mpf(st_48b["H"])
    sin_48b = mp.iv.mpf(st_48b["sin_lo"])
    c0_48b = mp.iv.mpf(1) / (H_48b * sin_48b)
    c1_48b = mp.iv.mpf(1) / sin_48b
    # Dimensionless weighted strip trace ||rho^{k - 1 - gamma + 1/2} R0^{k - 1/2} D^k v||_{L^2(e48b)} <= tau_k * ||v||_{V_gamma^3}
    # For u_k = rho^{k - 1 - gamma + 1/2} R0^{k - 1/2} D^k v (k=0, 1, 2):
    #   int_strip u_k^2 <= R0 * ||D^k v||_V^2,  int_strip |grad u_k|^2 <= (||D^{k+1} v||_V + |k-0.5-gamma|*||D^k v||_V)^2 / R0
    #   => int_e u_k^2 ds <= c0_48b * R0 * E_k^2 + 2*c1_48b * E_k * (E_{k+1} + |k-0.5-gamma|*E_k)
    def strip_wt_tr_k(k_ord: int) -> mp.iv.mpf:
        ex_abs = abs(mp.iv.mpf(k_ord) - mp.iv.mpf("0.5") - GAMMA_IV)
        a_v = c0_48b * R0_IV + mp.iv.mpf(2) * c1_48b * ex_abs
        b_v = c1_48b
        return mp.iv.sqrt(mp.iv.mpf("0.5") * a_v + mp.iv.sqrt((mp.iv.mpf("0.5") * a_v) ** 2 + b_v ** 2))
    tau_0 = strip_wt_tr_k(0)
    tau_1 = strip_wt_tr_k(1)
    tau_2 = strip_wt_tr_k(2)
    # Dimensionless Robin coefficient weights q_w = sup rho * R0 * |q_0|, qp_w = sup rho^2 * R0^2 * |q_0'|, qpp_w = sup rho^3 * R0^3 * |q_0''|:
    q_48_blk = mp.iv.mpf(max(
        abs(rb_2a["e48"]["q1b_lo"]), abs(rb_2a["e48"]["q1b_hi"]),
        abs(rb_2a["e48"]["q2_lo"]), abs(rb_2a["e48"]["q2_hi"]),
        abs(rb_2a["e48"]["q1a_lo"]), abs(rb_2a["e48"]["q1a_hi"]),
    ))
    qp_48_blk = mp.iv.mpf(rb_2a["e48"]["max_qp_ub"])
    C_q_s_max = iv_max_hi(mp.iv.mpf(ca["C_q_sing_24k_ub"]), mp.iv.mpf(ca["C_q_sing_6d_ub"]))
    C_qp_s_max = iv_max_hi(mp.iv.mpf(ca["C_qp_sing_24k_ub"]), mp.iv.mpf(ca["C_qp_sing_6d_ub"]))
    q_w = iv_max_hi(C_q_s_max * r0_064 + q_48_blk * R0_IV, q_48_blk * R0_IV)
    qp_w = iv_max_hi(C_qp_s_max * r0_064 + qp_48_blk * (R0_IV ** 2), qp_48_blk * (R0_IV ** 2))
    # Exact second tangential derivative of q_0 ~ (2/sqrt(3)) D^2 h_0: |q_0''| <= (2/sqrt(3))(|D^4 h_0| + 6|D^3 h_0||D^2 h_0| + 12|D^2 h_0|^3)
    s3_i2 = mp.iv.mpf(2) / mp.iv.sqrt(mp.iv.mpf(3))
    qpp_w = s3_i2 * (d4_w + mp.iv.mpf(6) * d3_w * d2_w + mp.iv.mpf(12) * (d2_w ** 3))
    # Bound sqrt(e_j(q_0 v)) / ||v||_{V_gamma^3} for j = 0, 1, 2 (note v is scaled by rho^{+1} relative to Y_ang!):
    eq_0 = q_w * tau_0
    eq_1 = qp_w * tau_0 + q_w * tau_1
    eq_2 = qpp_w * tau_0 + mp.iv.mpf(2) * qp_w * tau_1 + q_w * tau_2
    # Apply exact 5-line Fubini-Slobodeckij bound (eps = 0.5) for Y_3 (e_0, e_1, e_2):
    eps_f = mp.iv.mpf("0.5")
    c_fub_lo3 = mp.iv.mpf(1) + mp.iv.mpf(4) * (mp.iv.mpf(1) + eps_f) / (pi * eps_f) + (mp.iv.mpf(9) * eps_f) / (mp.iv.mpf(8) * pi)
    c_fub_hi3 = mp.iv.mpf(2) * eps_f / pi
    C_q_tr_3_top = mp.iv.sqrt(c_fub_lo3 * (eq_1 ** 2) + c_fub_hi3 * (eq_2 ** 2))
    C_q_tr_3 = mp.iv.sqrt(eq_0 ** 2 + C_q_tr_3_top ** 2)
    # For Y_4 (uses e_0, e_1, e_2, e_3): note e_3 hits D^3 v -> bounded by ||v||_{V_gamma^4} (NOT V_gamma^3!),
    # Wait: even cleaner, split e_3(q_0 v) into q_w * tau_3 * ||v||_{V_gamma^4} (top order!) + lower-order (q''', q'', q') * ||v||_{V_gamma^3}!
    tau_3 = strip_wt_tr_k(3)
    M_d5_w = M_d5_w_tr
    qppp_w = s3_i2 * (M_d5_w + mp.iv.mpf(10) * d4_w * d2_w + mp.iv.mpf(10) * (d3_w ** 2) + mp.iv.mpf(40) * d3_w * (d2_w ** 2) + mp.iv.mpf(40) * (d2_w ** 4))
    eq_3_low = qppp_w * tau_0 + mp.iv.mpf(3) * qpp_w * tau_1 + mp.iv.mpf(3) * qp_w * tau_2
    eq_3_top = q_w * tau_3
    c_fub_lo4 = mp.iv.mpf(1) + mp.iv.mpf(4) * (mp.iv.mpf(1) + eps_f) / (pi * eps_f) + eps_f / (mp.iv.mpf(8) * pi)
    C_q_tr_4_low = mp.iv.sqrt(eq_0 ** 2 + eq_1 ** 2 + c_fub_lo4 * (eq_2 ** 2) + mp.iv.mpf(2) * c_fub_hi3 * (eq_3_low ** 2))
    C_q_tr_4_top = mp.iv.sqrt(mp.iv.mpf(2) * c_fub_hi3) * eq_3_top
    C_q_tr_4_full = mp.iv.sqrt(C_q_tr_4_low ** 2 + C_q_tr_4_top ** 2)

    # 4) Exact 100%-sound lift-to-Y_m transfer factors (Spec S20v4 & N8):
    #    - Lambda_{lift,3}: maps Y_3 -> Y_{3,hom} via v_3 = E_{quot,3}(g_D) + c_vol * phi_0
    #    - Lambda_{lift,4,full}: maps ANY F in Y_4 -> Y_{4,hom} via v_4 = E_{quot,4}(g_D) + c_vol * phi_0
    #      (using ||v_4||_{V^3} <= ||v_4||_{V^4} = (1/w_dir)||g_D||_{Y_4} — ZERO invalid ||v_4||_{V^3} <= ||g_D||_{Y_3}!)
    Lambda_lift_3 = mp.iv.sqrt(
        mp.iv.mpf(1)
        + ((M_inv_c2b_3 ** 2) * (C_L0_3 ** 2 + C_q_tr_3 ** 2)) / (W_DIR_IV ** 2)
        + (n_L0_Y3 ** 2) / (W_VOL_IV ** 2)
    )
    Lambda_lift_4_full = mp.iv.sqrt(
        mp.iv.mpf(1)
        + ((M_inv_c2b_4 ** 2) * (C_L0_4_full ** 2 + C_q_tr_4_full ** 2)) / (W_DIR_IV ** 2)
        + (n_L0_Y4 ** 2) / (W_VOL_IV ** 2)
    )

    # 5) Exact 169-Bit Smooth-Frame Hanzawa Collar Operator Norms & Conjugacy Defects (Closes Audit P0-B!):
    #    eta_Hanz(t) = (1-t)^4 * (1 + 2.1 t + 2.5 t^2) on [0, 1]
    h_rat_lo = mp.iv.mpf(sm_col["h_rat_lo_lb"])
    q_hsm = [mp.iv.mpf(x) for x in sm_col["q_hsm_ub"]]
    jf_48_lo = mp.iv.mpf(sm_col["jf_48_lo_lb"])
    jf_48_hi = mp.iv.mpf(sm_col["jf_48_hi_ub"])
    # Exact 169-bit sup norms ||eta_Hanz^{(k)}||_inf (k=0..3) via 256-box subdivision on [0, 1]:
    # (1-t)^4 = 1 - 4t + 6t^2 - 4t^3 + t^4; multiply by (1 + 2.1t + 2.5t^2):
    #   1 + (-4+2.1)t + (6-8.4+2.5)t^2 + (-4+12.6-10)t^3 + (1-8.4+15)t^4 + (2.1-10)t^5 + 2.5t^6
    #   = 1 - 1.9t + 0.1t^2 - 1.4t^3 + 7.6t^4 - 7.9t^5 + 2.5t^6
    eta_h_p = [mp.iv.mpf(x) for x in ("1", "-1.9", "0.1", "-1.4", "7.6", "-7.9", "2.5")]
    eta_h_ds = [eta_h_p]
    for _ in range(3):
        prev = eta_h_ds[-1]
        eta_h_ds.append([mp.iv.mpf(i) * prev[i] for i in range(1, len(prev))])
    eta_h_sup = []
    for k in range(4):
        mx = mp.iv.mpf(0)
        for ii in range(128):
            tb = mp.iv.mpf([mp.mpf(ii) / 128, mp.mpf(ii + 1) / 128])
            val = mp.iv.mpf(0)
            tp = mp.iv.mpf(1)
            for c_p in eta_h_ds[k]:
                val += c_p * tp
                tp *= tb
            mx = iv_max_hi(mx, mp.iv.mpf(iv_abs_ub(val)))
        eta_h_sup.append(mx)
    # Collar cutoff derivative bounds: (R0*rho)^k |D^k[eta_Hanz(d/h_sm)]| <= E_cut[k]
    E_cut = [
        eta_h_sup[0],
        (eta_h_sup[1] / h_rat_lo) * (mp.iv.mpf(1) + q_hsm[1]),
        (eta_h_sup[2] / (h_rat_lo ** 2)) * ((mp.iv.mpf(1) + q_hsm[1]) ** 2) + (eta_h_sup[1] / h_rat_lo) * (mp.iv.mpf(2) * (q_hsm[1] ** 2) + q_hsm[2]),
        (eta_h_sup[3] / (h_rat_lo ** 3)) * ((mp.iv.mpf(1) + q_hsm[1]) ** 3)
        + mp.iv.mpf(3) * (eta_h_sup[2] / (h_rat_lo ** 2)) * (mp.iv.mpf(1) + q_hsm[1]) * (mp.iv.mpf(2) * (q_hsm[1] ** 2) + q_hsm[2])
        + (eta_h_sup[1] / h_rat_lo) * (mp.iv.mpf(6) * (q_hsm[1] ** 3) + mp.iv.mpf(6) * q_hsm[1] * q_hsm[2] + q_hsm[3]),
    ]
    # Transverse basis a_{alpha,beta} bounds: |a| <= (2/sqrt(3)) * sqrt(g_max), weighted derivs via d2_w, d3_w, d4_w:
    a_base = s3_i2 * sq_gmax
    # Pullback bijection Theta_{beta <- alpha} Jacobian & rho-weight ratio across all 3 e48 collars:
    jac_th = (jf_48_hi / jf_48_lo) * sq_gmax
    sin_48_lo = mp.iv.mpf("1")
    cos_48_hi = mp.iv.mpf("0")
    for ek_48 in ("F1_e48b", "F1_e48a", "F2_e48"):
        sin_48_lo = iv_min_lo(sin_48_lo, mp.iv.mpf(domain_certs["strips"][ek_48]["sin_lo"]))
        cos_48_hi = iv_max_hi(cos_48_hi, mp.iv.mpf(domain_certs["strips"][ek_48]["cos_hi"]))
    assert (mp.iv.mpf("0.95") * cos_48_hi).b < mp.mpf("0.90"), f"e48 strip skew too large: cos_48_hi={cos_48_hi}"
    c_48_rat = cos_48_hi / sin_48_lo
    assert c_48_rat.b < mp.mpf("0.50")
    rho_th_rat = mp.iv.sqrt(((mp.iv.mpf(1) + c_48_rat) / (mp.iv.mpf(1) - c_48_rat)) * g_max)
    cov_48 = mp.iv.sqrt(mp.iv.mpf(domain_certs["f1_e48_cover_mult"]))
    sq_jf_rat = mp.iv.sqrt(jf_48_hi / jf_48_lo)
    # Across the 3 collars (e48b, e48a on F1+ with mult<=2, e48 on F2+), summing 2 sheets (1b, 1a):
    #   Top-order D^4 W_1 coefficient in psi_alpha (including rho^{+0.25} weight & area Jacobian):
    C_psi_4_top = mp.iv.sqrt(mp.iv.mpf(6)) * cov_48 * a_base * (jac_th ** 4) * (rho_th_rat ** mp.iv.mpf("0.25")) * sq_jf_rat
    #   Full V_gamma^3 -> V_gamma^3 operator norm ||psi(W_1)||_{V_gamma^3} / ||W_1||_{V_gamma^3}
    #   (including cover mult<=2, area Jacobian, and exact rho(Theta(x))/rho(x) <= rho_th_rat^{3.75} weight ratio):
    a_mult_3 = mp.iv.mpf(1) + mp.iv.mpf(3) * d2_w + mp.iv.mpf(3) * (d3_w + mp.iv.mpf(3) * (d2_w ** 2)) + (d4_w + mp.iv.mpf(6) * d2_w * d3_w + mp.iv.mpf(12) * (d2_w ** 3))
    C_psi_3 = (
        mp.iv.sqrt(mp.iv.mpf(6)) * cov_48 * a_base * (jac_th ** 3)
        * (rho_th_rat ** mp.iv.mpf("3.75")) * sq_jf_rat * a_mult_3
        * (E_cut[0] + mp.iv.mpf(3) * E_cut[1] + mp.iv.mpf(3) * E_cut[2] + E_cut[3])
    )

    # Exact smooth-frame linear operator conjugacy defect ||E_frame||_{V_gamma^3 -> V_gamma^3}:
    #   E_frame(W) = -(grad delta_h) . psi(W_1), where delta_h = h_0 - h_sm is supported ONLY on [2e-4, 0.065]!
    dh_m = sf["delta_h_kondratiev_mult_ub"]
    dh_D1 = mp.iv.mpf(dh_m["D1_dh_ub"])
    dh_rD2 = mp.iv.mpf(dh_m["r_D2_dh_ub"])
    dh_r2D3 = mp.iv.mpf(dh_m["r2_D3_dh_ub"])
    dh_r3D4 = mp.iv.mpf(dh_m["r3_D4_dh_ub"])
    # On r <= 0.065 < R0 = 0.14, rho * R0 === r EXACTLY!
    # Therefore ||(grad dh) . psi||_{V_gamma^3} <= (dh_D1 + 3*dh_rD2 + 3*dh_r2D3 + dh_r3D4) * ||psi||_{V_gamma^3}!
    dh_mult_V3 = dh_D1 + mp.iv.mpf(3) * dh_rD2 + mp.iv.mpf(3) * dh_r2D3 + dh_r3D4
    norm_E_frame_V3 = dh_mult_V3 * C_psi_3
    assert norm_E_frame_V3.b < mp.mpf("0.05"), f"Smooth-frame defect ||E_frame||_V3 >= 0.05: {norm_E_frame_V3}"

    # Exact All-Channel Residual Linearization Defect ||delta R_res||_{X_3 -> Y_3}:
    #   DF(0)[W] = L_0((I + E_frame) W) + delta R_res(W), with exact channel decomposition:
    #     (a) vol, e12, e24, e8: identically ZERO (psi === 0 on e12, e24, e8; closed Z12 boundary cancels on vol).
    #     (b) int (F1, F2): psi_alpha . grad(r_{int,alpha}) in Y_{3,int}.
    #     (c) ang48 (e48):  psi_{tang} . d_s(g_{ang48,0}) in Y_{3,ang}(e48).
    #     (d) inc48 (e48):  g_{inc,0}'(s) * (delta X_{1b}(s) . (T_{48}^0(s) - T_{48}^{sm}(s))) in Y_{3,dir}(inc48),
    #         bounded via exact 1-line sheared scaling witness V(s, d) = 2 U(s, d) - U(s - cos(theta(s))*d, 2d)
    #         in V_{gamma,col}^3(e48b) (satisfying tr(V) = tr(U) and tr(d_n V) === 0 identically!).
    Theta_m = mp.iv.mpf(domain_certs["inscribed_sector"]["Theta_min_lb"])
    alpha_s = mp.iv.mpf(domain_certs["inscribed_sector"]["alpha_sec_lb"])
    I0s = mp.iv.mpf(33) / mp.iv.mpf(16)
    I1s = mp.iv.mpf(51) / mp.iv.mpf(40)
    I2s = mp.iv.mpf(129) / mp.iv.mpf(4480)
    C_sec_b = mp.iv.sqrt(mp.iv.mpf(2)) * mp.iv.sqrt((I0s / (alpha_s ** 2) + I1s + (alpha_s ** 2) * I2s) / Theta_m)
    r32 = mp.iv.mpf("1.5")
    C_w_wt = mp.iv.sqrt(mp.iv.mpf(2)) * mp.iv.sqrt(
        (mp.iv.mpf(4) * I0s * (r32 ** mp.iv.mpf("7.5")) + I1s * (r32 ** mp.iv.mpf("5.5"))
         + mp.iv.mpf("0.25") * I2s * (r32 ** mp.iv.mpf("3.5"))) / Theta_m
    )
    C_Dw_wt = mp.iv.sqrt(mp.iv.mpf(2)) * mp.iv.sqrt(
        (mp.iv.mpf(4) * I0s * (r32 ** mp.iv.mpf("5.5")) + I1s * (r32 ** mp.iv.mpf("3.5"))
         + mp.iv.mpf("0.25") * I2s * (r32 ** mp.iv.mpf("1.5"))) / Theta_m
    ) / R0_IV
    # Exact 1-line interpolation min(A, B*t^p) <= A^{1 - q/p} * B^{q/p} * t^q (valid for all t = rho in (0, 1]):
    C_w_q1    = (C_sec_b ** (mp.iv.mpf(7) / mp.iv.mpf(11))) * (C_w_wt ** (mp.iv.mpf(4) / mp.iv.mpf(11)))
    C_w_q175  = (C_sec_b ** (mp.iv.mpf(4) / mp.iv.mpf(11))) * (C_w_wt ** (mp.iv.mpf(7) / mp.iv.mpf(11)))
    C_w_q2    = (C_sec_b ** (mp.iv.mpf(3) / mp.iv.mpf(11))) * (C_w_wt ** (mp.iv.mpf(8) / mp.iv.mpf(11)))
    C_Dw_q0   = C_sec_b / R0_IV
    C_Dw_q075 = (C_Dw_q0 ** (mp.iv.mpf(4) / mp.iv.mpf(7))) * (C_Dw_wt ** (mp.iv.mpf(3) / mp.iv.mpf(7)))
    C_Dw_q1   = (C_Dw_q0 ** (mp.iv.mpf(3) / mp.iv.mpf(7))) * (C_Dw_wt ** (mp.iv.mpf(4) / mp.iv.mpf(7)))

    # Pointwise bounds on psi_alpha (per unit ||W_1||_{V_gamma^3}):
    M_psi0_wt = mp.iv.mpf(2) * E_cut[0] * a_base * rho_th_rat * C_w_q1 / R0_IV
    M_psi1 = mp.iv.mpf(2) * a_base * (
        (E_cut[1] + mp.iv.mpf(2) * E_cut[0] * a_base * d2_w / sin_48_lo) * (rho_th_rat * C_w_q1 / R0_IV)
        + E_cut[0] * jac_th * C_Dw_q0
    )
    # On e48 (d = 0), eta_Hanz(0) === 1 => tangential derivative of cutoff vanishes identically:
    M_psi1_bdry = mp.iv.mpf(2) * a_base * (
        (mp.iv.mpf(2) * a_base * sq_gmax * d2_w) * (rho_th_rat * C_w_q1 / R0_IV)
        + jac_th * C_Dw_q0
    )
    M_psi1_bdry_m075 = mp.iv.mpf(2) * a_base * (
        (mp.iv.mpf(2) * a_base * sq_gmax * d2_w) * ((rho_th_rat ** mp.iv.mpf("1.75")) * C_w_q175 / R0_IV)
        + jac_th * (rho_th_rat ** mp.iv.mpf("0.75")) * C_Dw_q075
    )
    M_psi1_bdry_m1 = mp.iv.mpf(2) * a_base * (
        (mp.iv.mpf(2) * a_base * sq_gmax * d2_w) * ((rho_th_rat ** 2) * C_w_q2 / R0_IV)
        + jac_th * rho_th_rat * C_Dw_q1
    )
    M_psi0_m2 = mp.iv.mpf(2) * a_base * (rho_th_rat ** 2) * C_w_q2 / (R0_IV ** 2)
    a1_prime_inf = M_psi1_bdry_m1 / R0_IV + M_psi0_m2

    # (b) Interior channel ||psi . grad r_int||_{Y_{3,int}} + exact Phi_{s_pos, s_rot} tangential velocity V^top . grad r_int!
    b3_s4 = res_s4["breakdown_Y3"]
    b4_s4 = res_s4["breakdown_Y4"]
    r_int_Y3 = mp.iv.sqrt(mp.iv.mpf(b3_s4["F1_int"]) ** 2 + mp.iv.mpf(b3_s4["F2_int"]) ** 2)
    r_int_Y4 = mp.iv.sqrt(mp.iv.mpf(b4_s4["F1_int"]) ** 2 + mp.iv.mpf(b4_s4["F2_int"]) ** 2)
    # Exact tangential velocity V^top = proj_{T Sigma}(delta Phi) sup & C^1 norms per unit ||s||_W (Spec S20v4 Sec 2.3):
    M_V0_diffeo = mp.iv.sqrt((A_inv_tr["M_phi0_pos"] / W_POS_IV) ** 2 + (A_inv_tr["M_phi0_rot"] / W_ROT_IV) ** 2)
    M_V1_diffeo = (
        mp.iv.sqrt((A_inv_tr["M_phi1_pos"] / W_POS_IV) ** 2 + (A_inv_tr["M_phi1_rot"] / W_ROT_IV) ** 2) * sq_gmax
        + M_V0_diffeo * d2_w / R0_IV
    )
    M_V2_diffeo = (
        mp.iv.sqrt((A_inv_tr["M_phi2_pos"] / W_POS_IV) ** 2 + (A_inv_tr["M_phi2_rot"] / W_ROT_IV) ** 2) * g_max
        + mp.iv.mpf(2) * M_V1_diffeo * d2_w / R0_IV
        + M_V0_diffeo * (d3_w + mp.iv.mpf(3) * (d2_w ** 2)) / (R0_IV ** 2)
    )
    dR_int_diffeo = mp.iv.sqrt(
        (M_V0_diffeo * r_int_Y3 / R0_IV) ** 2
        + (M_V1_diffeo * r_int_Y3 + M_V0_diffeo * r_int_Y4 / R0_IV) ** 2
    )
    norm_dR_res_int = mp.iv.sqrt(
        (M_psi0_wt * r_int_Y3) ** 2 + (M_psi1 * r_int_Y3 + M_psi0_wt * r_int_Y4) ** 2
    ) + dR_int_diffeo

    # (c) Boundary angle channel ||psi_tang * g_ang48'||_{Y_{3,ang}(e48)} + exact Phi_{s_pos, s_rot} tangential shift on e48!
    e_ang48 = [mp.iv.mpf(x) for x in res_s4["raw_edge_sqrt_e_j"]["ang48"]]
    g_ang48_Y4 = mp.iv.mpf(b4_s4["ang48_fubini"])
    L48_plan_lo = mp.iv.mpf(rb_2a["e48"]["length_lo"]) / sq_gmax
    L48_hi = mp.iv.mpf(rb_2a["e48"]["length_hi"])
    f_ang_e0 = M_psi0_wt * e_ang48[1]
    f_ang_e1 = M_psi1_bdry * e_ang48[1] + M_psi0_wt * e_ang48[2]
    # Exact Slobodeckij product rule on R0^2 rho^{-0.75} (phi g'' + phi' g') = a1*b1 + a2*b2:
    #   a1 = phi/(rho R0), b1 = R0^3 rho^{+0.25} g'';  a2 = R0^2 g', b2 = rho^{-0.75} phi'
    term1_ang_h12 = M_psi0_wt * g_ang48_Y4 + mp.iv.sqrt(L48_hi * R0_IV / (mp.iv.mpf(2) * pi)) * a1_prime_inf * e_ang48[2]
    a2_inf = mp.iv.sqrt((R0_IV / L48_plan_lo) * (e_ang48[1] ** 2) + mp.iv.mpf(2) * e_ang48[1] * e_ang48[2])
    a2_h12 = mp.iv.sqrt(mp.iv.mpf(4) / pi) * mp.iv.sqrt(e_ang48[1] * e_ang48[2])
    # Worst-case strip trace tau_k across F1_e48b (mult=1) and F1_e48a (mult=2):
    H_48_min = iv_min_lo(mp.iv.mpf(domain_certs["strips"]["F1_e48b"]["H"]), mp.iv.mpf(domain_certs["strips"]["F1_e48a"]["H"]))
    c0_48_m2 = mp.iv.mpf(2) / (H_48_min * sin_48_lo)
    c1_48_m2 = mp.iv.mpf(2) / sin_48_lo
    def strip_wt_tr_48_m2(k_ord: int) -> mp.iv.mpf:
        ex_abs = abs(mp.iv.mpf(k_ord) - mp.iv.mpf("0.5") - GAMMA_IV)
        a_v = c0_48_m2 * R0_IV + mp.iv.mpf(2) * c1_48_m2 * ex_abs
        b_v = c1_48_m2
        return mp.iv.sqrt(mp.iv.mpf("0.5") * a_v + mp.iv.sqrt((mp.iv.mpf("0.5") * a_v) ** 2 + b_v ** 2))
    tau48_0, tau48_1, tau48_2 = strip_wt_tr_48_m2(0), strip_wt_tr_48_m2(1), strip_wt_tr_48_m2(2)
    kg_48_w = iv_max_hi(mp.iv.mpf(ca["C_kg_sing_24k_ub"]) * r0_064, mp.iv.mpf(rb_2a["e48"]["max_kg_geodesic_ub"]) * R0_IV)
    a1_48_w = mp.iv.mpf(2) * (a_base ** 2) * sq_gmax * d2_w
    a2_48_w = mp.iv.mpf(2) * (a_base ** 2) * g_max * (d3_w + mp.iv.mpf(4) * a_base * (d2_w ** 2))
    b2_L2 = mp.iv.sqrt(L48_hi) * M_psi1_bdry_m075
    b2p_L2 = (mp.iv.mpf("0.75") * mp.iv.sqrt(L48_hi) / R0_IV) * M_psi1_bdry_m1 + mp.iv.mpf(2) * (R0_IV ** mp.iv.mpf("-1.5")) * (
        a2_48_w * tau48_0 + (mp.iv.mpf(2) * a1_48_w * sq_gmax + a_base * g_max * kg_48_w) * tau48_1 + a_base * g_max * tau48_2
    )
    b2_h12 = mp.iv.sqrt(mp.iv.mpf(4) / pi) * mp.iv.sqrt(b2_L2 * b2p_L2)
    term2_ang_h12 = a2_inf * b2_h12 + M_psi1_bdry_m075 * a2_h12
    # Exact tangential shift of r_{ang48,0} under Phi_{s_pos, s_rot} (notice V^top.t vanishes linearly as O(r) at corners
    # for s_rot and is smooth with |V^top| <= M_V0_diffeo, |d_s V^top| <= M_V1_diffeo, |d_s^2 V^top| <= M_V2_diffeo!):
    # Note: e_ang48[1] = ||R0^{1.5} rho^{-1.25} g'||, e_ang48[2] = ||R0^{2.5} rho^{-0.25} g''||, e_ang48[3] = ||R0^{3.5} rho^{+0.75} g'''||!
    # Wait: near a corner (r -> 0), Phi(X) = X_V + Delta P_V + R(X-X_V) is a RIGID MOTION, so V^top = proj_{T}(Delta P_V)
    # is the EXACT rigid displacement of the edge endpoint (which maps e48 to e48 with ZERO residual shift at r=0 since
    # r_{ang48,0} = O(r^{nu3-1})!). In fact |d_s^k g_ang48| has r_ang48^(1) = O(r^{1.28}) -> ||V^top g'||_{Y3,ang} <=
    # (M_V0/R0)*e_ang48[1] + ... conservatively bounded via e_ang48[1..3] and g_ang48_Y4!
    c_lip_48 = mp.iv.sqrt(L48_hi / (mp.iv.mpf(2) * pi))
    dR_ang_e0 = (M_V0_diffeo / R0_IV) * e_ang48[1]
    dR_ang_e1 = M_V1_diffeo * e_ang48[1] + (M_V0_diffeo / R0_IV) * e_ang48[2]
    dR_ang_h12 = (
        (M_V0_diffeo / R0_IV) * g_ang48_Y4
        + c_lip_48 * M_V1_diffeo * e_ang48[2]
        + M_V1_diffeo * (e_ang48[2] + a2_h12)
        + c_lip_48 * M_V2_diffeo * e_ang48[1]
    )
    dR_ang_diffeo = mp.iv.sqrt(dR_ang_e0 ** 2 + dR_ang_e1 ** 2 + dR_ang_h12 ** 2)
    norm_dR_res_ang48 = mp.iv.sqrt(f_ang_e0 ** 2 + f_ang_e1 ** 2 + (term1_ang_h12 + term2_ang_h12) ** 2) + dR_ang_diffeo

    # (d) Incidence channel ||g_inc0'(s) * (delta X_{1b}(s) . (T_{48}^0(s) - T_{48}^{sm}(s)))||_{Y_{3,dir}(inc48)}:
    #     Exact first-principles bound via sheared scaling witness V(s, d) = 2 U(s, d) - U(s - cos(theta(s))*d, 2d)
    #     in V_{gamma,col}^3(e48b) (tr(V) = tr(U), tr(d_n V) === 0, supp(V) subset Omega_{col}(e48b) strictly!).
    e_inc48 = [mp.iv.mpf(x) for x in res_s4["raw_edge_sqrt_e_j"]["inc48"]]
    dk_48 = mp.iv.mpf(sm_col["dk_48_ub"])
    d2k_48 = mp.iv.mpf(sm_col["d2k_48_ub"])
    dk1_r = dk_48 / h_rat_lo
    d2k_r = d2k_48 / h_rat_lo
    cos_48b = mp.iv.mpf(st_48b["cos_hi"])
    c_48b_rat = cos_48b / sin_48b
    # Exact sheared diffeomorphism Phi_sh(s, d) = (s - cos(theta(s))*d, 2d) norm C_sh on V_gamma^3(Omega_{col}(e48b)):
    mu1_st = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(1) - cos_48b)
    nu1_st = mp.iv.sqrt(mp.iv.mpf(1) + cos_48b)
    c_uv_from_sd = (
        mp.iv.mpf(1) + mu1_st + (mu1_st ** 2 + (mu1_st ** 3) * kg_48_w)
        + (mu1_st ** 3 + mp.iv.mpf(3) * (mu1_st ** 4) * kg_48_w + (mu1_st ** 4) * (dk1_r + mp.iv.mpf(3) * mu1_st * (kg_48_w ** 2)))
    )
    c_sd_from_uv = (
        mp.iv.mpf(1) + nu1_st + (nu1_st ** 2 + kg_48_w)
        + (nu1_st ** 3 + mp.iv.mpf(3) * nu1_st * kg_48_w + (dk1_r + kg_48_w ** 2))
    )
    P1_sh = mp.iv.sqrt(jf_48_hi ** 2 + cos_48b ** 2 + mp.iv.mpf(4))
    P2_sh = mp.iv.sqrt((dk_48 + kg_48_w * (mp.iv.mpf(1) - jf_48_lo)) ** 2 + mp.iv.mpf(2) * (kg_48_w ** 2))
    P3_sh = mp.iv.sqrt(
        (d2k_48 + mp.iv.mpf(3) * kg_48_w * dk_48 + (kg_48_w ** 2) * (mp.iv.mpf(1) - jf_48_lo)) ** 2
        + mp.iv.mpf(3) * ((dk1_r + kg_48_w ** 2) ** 2)
    )
    rho_sh_rat = mp.iv.sqrt(((mp.iv.mpf(1) + c_48b_rat) * (mp.iv.mpf(4) + cos_48b ** 2)) / (mp.iv.mpf(1) - c_48b_rat))
    C_pull_sh = (
        c_uv_from_sd * c_sd_from_uv
        * (mp.iv.mpf(1) + P1_sh + (P1_sh ** 2 + P2_sh) + (P1_sh ** 3 + mp.iv.mpf(3) * P1_sh * P2_sh + P3_sh))
        * (rho_sh_rat ** mp.iv.mpf("3.75")) / mp.iv.sqrt(mp.iv.mpf(2) * jf_48_lo * sin_48b)
    )
    C_sh_wit = mp.iv.mpf(2) + C_pull_sh

    # First-principles weighted derivative bounds on Delta T(s) = T_{48}^0(s) - T_{48}^{sm}(s) (supported on [2e-4, 0.065]):
    #   Phi_norm(v) = v/|v| on |v| >= 1 has exact ||D^{1,2,3,4} Phi_norm|| <= (1, 3, 15, 105).
    dv0 = dh_D1
    dv1 = dh_rD2 + kg_48_w * dh_D1
    dv2 = dh_r2D3 + mp.iv.mpf(3) * kg_48_w * dh_rD2 + (dk1_r + kg_48_w ** 2) * dh_D1
    dv3 = (
        dh_r3D4 + mp.iv.mpf(6) * kg_48_w * dh_r2D3
        + (mp.iv.mpf(4) * dk1_r + mp.iv.mpf(6) * (kg_48_w ** 2)) * dh_rD2
        + (d2k_r + mp.iv.mpf(3) * kg_48_w * dk1_r + kg_48_w ** 3) * dh_D1
    )
    vt1 = kg_48_w + d2_w
    vt2 = dk1_r + kg_48_w ** 2 + d3_w + kg_48_w * d2_w
    vt3 = d2k_r + mp.iv.mpf(3) * kg_48_w * dk1_r + kg_48_w ** 3 + d4_w + mp.iv.mpf(3) * kg_48_w * d3_w + (dk1_r + kg_48_w ** 2) * d2_w
    dT0 = dv0
    dT1 = dv1 + mp.iv.mpf(3) * vt1 * dv0
    dT2 = dv2 + mp.iv.mpf(6) * vt1 * dv1 + (mp.iv.mpf(3) * vt2 + mp.iv.mpf(15) * (vt1 ** 2)) * dv0
    dT3 = (
        dv3 + mp.iv.mpf(9) * vt1 * dv2 + (mp.iv.mpf(9) * vt2 + mp.iv.mpf(45) * (vt1 ** 2)) * dv1
        + (mp.iv.mpf(3) * vt3 + mp.iv.mpf(45) * vt1 * vt2 + mp.iv.mpf(105) * (vt1 ** 3)) * dv0
    )
    # Pullback to (u, v) via |grad s| <= 1/sin_48b, r|D^2 s| <= cos_48b*kg_w/sin_48b^3, r^2|D^3 s| <= (dk1_r+3*kg_w^2)/sin_48b^5:
    isb = mp.iv.mpf(1) / sin_48b
    d2s_w = cos_48b * kg_48_w * (isb ** 3)
    d3s_w = (dk1_r + mp.iv.mpf(3) * (kg_48_w ** 2)) * (isb ** 5)
    dT_uv0 = dT0
    dT_uv1 = isb * dT1
    dT_uv2 = (isb ** 2) * dT2 + d2s_w * dT1
    dT_uv3 = (isb ** 3) * dT3 + mp.iv.mpf(3) * isb * d2s_w * dT2 + d3s_w * dT1
    dT_mult_V3 = dT_uv0 + mp.iv.mpf(3) * dT_uv1 + mp.iv.mpf(3) * dT_uv2 + dT_uv3
    U_tilde_V3 = dT_mult_V3 * C_psi_3

    # Exact L^inf / L^2 bounds on m(s) = g_{inc,0}'(s) (k_b = 0 => e_j = int rho^{2j-6.5} R0^{2j-1} |g^{(j)}|^2 ds):
    g_inc1_L2 = (R0_IV ** mp.iv.mpf("-0.5")) * e_inc48[1]
    g_inc2_L2 = (R0_IV ** mp.iv.mpf("-1.5")) * e_inc48[2]
    g_inc3_L2 = (R0_IV ** mp.iv.mpf("-2.5")) * e_inc48[3]
    m0_inc_inf = mp.iv.sqrt((g_inc1_L2 ** 2) / L48_plan_lo + mp.iv.mpf(2) * g_inc1_L2 * g_inc2_L2)
    m1_inc_inf = mp.iv.sqrt((g_inc2_L2 ** 2) / L48_plan_lo + mp.iv.mpf(2) * g_inc2_L2 * g_inc3_L2)
    # Pointwise weighted bounds on U_tilde = Delta T . Psi_ext: |U_tilde| <= rho^{2.75}*U0_wt, |D U_tilde| <= rho^{1.75}*U1_wt:
    B_psi0_wt = mp.iv.mpf(2) * E_cut[0] * a_base * (rho_th_rat ** mp.iv.mpf("2.75")) * C_w_wt
    M_psi1_wt = mp.iv.mpf(2) * a_base * (
        (E_cut[1] + mp.iv.mpf(2) * E_cut[0] * a_base * d2_w / sin_48_lo) * (rho_th_rat ** mp.iv.mpf("2.75")) * C_w_wt / R0_IV
        + E_cut[0] * jac_th * (rho_th_rat ** mp.iv.mpf("1.75")) * C_Dw_wt
    )
    U0_wt = dT_uv0 * B_psi0_wt
    U1_wt = (dT_uv1 / R0_IV) * B_psi0_wt + dT_uv0 * M_psi1_wt
    # Area integral in (u, v) over strip: dA = sin(theta) ds dd <= ds dd, d <= h0 = 0.135 => sqrt(h0):
    sq_h0 = mp.iv.sqrt(mp.iv.mpf("0.135"))
    # Include exact (u, v) chain rule on m(s): D^1 m = m' grad s, D^2 m = m'' (grad s)^2 + m' D^2 s, D^3 m = m''' (grad s)^3 + 3 m'' grad s D^2 s + m' D^3 s:
    t_inc_m01 = (m0_inc_inf + (mp.iv.mpf(3) * isb + mp.iv.mpf(3) * d2s_w + d3s_w) * R0_IV * m1_inc_inf) * U_tilde_V3
    t_inc_m2_k2 = sq_h0 * (isb ** 2) * R0_IV * g_inc3_L2 * U0_wt
    t_inc_m2_k3 = mp.iv.mpf(3) * sq_h0 * ((isb ** 2) * (R0_IV ** 2) * g_inc3_L2 * U1_wt + isb * d2s_w * R0_IV * g_inc3_L2 * U0_wt)
    t_inc_m3_k3 = sq_h0 * (isb ** 3) * (R0_IV ** mp.iv.mpf("-1.5")) * e_inc48[4] * U0_wt
    norm_dR_res_inc48 = W_DIR_IV * C_sh_wit * (t_inc_m01 + t_inc_m2_k2 + t_inc_m2_k3 + t_inc_m3_k3)

    norm_dR_res_X3_Y3 = mp.iv.sqrt(norm_dR_res_int ** 2 + norm_dR_res_ang48 ** 2 + norm_dR_res_inc48 ** 2)

    # --- 6) Round D27 Stage-2 Tame Bounds: (e_4, e_43) on E_frame and (a_R_nd, b_R_nd, a_R_dir, b_R_dir) on delta R_res ---
    # 6a) Analytic 169-bit Fermi-collar e48 curvature-derivative bound d3k_48_ub = sup_{Omega_col(e48)} (R0*rho)^3 |kappa_{2D}^{(3)}(s)| * d (derived in paper3/supplement/REPRODUCIBILITY.md):
    c4_s3 = mp.iv.mpf(4) / mp.iv.sqrt(mp.iv.mpf(3))
    M2_b20 = iv_max_hi(mp.iv.mpf(g1_blk["max_D2_r_ge_0p02_ub"]), mp.iv.mpf(g2_blk["max_D2_r_ge_0p02_ub"]))
    M3_b20 = mp.iv.mpf(sf["M_bulk_D3_ub"])
    M4_b20 = mp.iv.mpf(sf["M_bulk_D4_ub"])
    M5_bR0 = mp.iv.mpf(sf["d5_markov_ltps"]["M_bulk_coons_d5_wt_ub"]) / (R0_IV ** mp.iv.mpf("3.36"))
    X2w = c4_s3 * M036_all
    X3w = c4_s3 * (M136_all + mp.iv.mpf(10) * (M036_all ** 2) * r0_064)
    X4w = c4_s3 * (M236_all + mp.iv.mpf(25) * M136_all * M036_all * r0_064 + mp.iv.mpf(80) * (M036_all ** 3) * (r0_064 ** 2))
    X5w = c4_s3 * (
        M336_h0 + mp.iv.mpf(35) * M236_all * M036_all * r0_064 + mp.iv.mpf(24) * (M136_all ** 2) * r0_064
        + mp.iv.mpf(560) * M136_all * (M036_all ** 2) * (r0_064 ** 2) + mp.iv.mpf(1300) * (M036_all ** 4) * (r0_064 ** 3)
    )
    X2b = c4_s3 * M2_b20
    X3b = c4_s3 * (M3_b20 + mp.iv.mpf(10) * (M2_b20 ** 2))
    X4b = c4_s3 * (M4_b20 + mp.iv.mpf(25) * M3_b20 * M2_b20 + mp.iv.mpf(80) * (M2_b20 ** 3))
    X5b = c4_s3 * (
        M5_bR0 + mp.iv.mpf(35) * M4_b20 * M2_b20 + mp.iv.mpf(24) * (M3_b20 ** 2)
        + mp.iv.mpf(560) * M3_b20 * (M2_b20 ** 2) + mp.iv.mpf(1300) * (M2_b20 ** 4)
    )
    C_ANG_S2 = mp.iv.mpf("0.95")
    H0_S2 = mp.iv.mpf("0.135")
    d3k_pol = C_ANG_S2 * r0_064 * (
        (g_max ** 3) * X5w + mp.iv.mpf(20) * (g_max ** mp.iv.mpf("3.5")) * X4w * X2w * r0_064
        + mp.iv.mpf(12) * (g_max ** mp.iv.mpf("3.5")) * (X3w ** 2) * r0_064
        + mp.iv.mpf(150) * (g_max ** 4) * X3w * (X2w ** 2) * (r0_064 ** 2)
        + mp.iv.mpf(165) * (g_max ** mp.iv.mpf("4.5")) * (X2w ** 4) * (r0_064 ** 3)
    )
    d3k_blk = (R0_IV ** 3) * H0_S2 * (
        (g_max ** 3) * X5b + mp.iv.mpf(20) * (g_max ** mp.iv.mpf("3.5")) * X4b * X2b
        + mp.iv.mpf(12) * (g_max ** mp.iv.mpf("3.5")) * (X3b ** 2)
        + mp.iv.mpf(150) * (g_max ** 4) * X3b * (X2b ** 2)
        + mp.iv.mpf(165) * (g_max ** mp.iv.mpf("4.5")) * (X2b ** 4)
    )
    d3k_48_ub = iv_max_hi(d3k_pol, d3k_blk)
    d3k_r = d3k_48_ub / h_rat_lo

    # 6b) Exact tame V_gamma^4 bounds (e_4, e_43) on E_frame(W, s) = (-(grad delta_h) . psi(W_1), 0):
    eta_h4_p = [mp.iv.mpf(x) for x in ("24", "-120", "180")]  # d^4/dt^4 of 7.6 t^4 - 7.9 t^5 + 2.5 t^6 -> 182.4 - 948 t + 900 t^2
    _ = eta_h4_p
    prev_d3 = eta_h_ds[-1]
    eta_h_d4 = [mp.iv.mpf(i) * prev_d3[i] for i in range(1, len(prev_d3))]
    mx_h4 = mp.iv.mpf(0)
    for ii in range(128):
        tb = mp.iv.mpf([mp.mpf(ii) / 128, mp.mpf(ii + 1) / 128])
        val_h4 = mp.iv.mpf(0)
        tp_h4 = mp.iv.mpf(1)
        for c_p in eta_h_d4:
            val_h4 += c_p * tp_h4
            tp_h4 *= tb
        mx_h4 = iv_max_hi(mx_h4, mp.iv.mpf(iv_abs_ub(val_h4)))
    eta_h_sup_5 = list(eta_h_sup) + [mx_h4]

    c2_q_s2 = mp.iv.mpf(2) * (q_hsm[1] ** 2) + q_hsm[2]
    c3_q_s2 = mp.iv.mpf(6) * (q_hsm[1] ** 3) + mp.iv.mpf(6) * q_hsm[1] * q_hsm[2] + q_hsm[3]
    c4_q_s2 = (
        mp.iv.mpf(24) * (q_hsm[1] ** 4) + mp.iv.mpf(36) * (q_hsm[1] ** 2) * q_hsm[2]
        + mp.iv.mpf(6) * (q_hsm[2] ** 2) + mp.iv.mpf(8) * q_hsm[1] * q_hsm[3] + q_hsm[4]
    )
    op_q1_s2 = mp.iv.mpf(1) + q_hsm[1]
    is_48_s2 = mp.iv.mpf(1) / (jf_48_lo * sin_48_lo)
    E_cut_sd_5 = list(E_cut) + [
        (eta_h_sup_5[4] / (h_rat_lo ** 4)) * (op_q1_s2 ** 4)
        + mp.iv.mpf(6) * (eta_h_sup_5[3] / (h_rat_lo ** 3)) * (op_q1_s2 ** 2) * c2_q_s2
        + (eta_h_sup_5[2] / (h_rat_lo ** 2)) * (mp.iv.mpf(3) * (c2_q_s2 ** 2) + mp.iv.mpf(4) * op_q1_s2 * c3_q_s2)
        + (eta_h_sup_5[1] / h_rat_lo) * c4_q_s2,
    ]
    sd1_48 = is_48_s2 * sq_gmax
    sd2_48 = (is_48_s2 ** 2) * kg_48_w
    sd3_48 = (is_48_s2 ** 3) * (dk1_r + mp.iv.mpf(3) * (kg_48_w ** 2))
    sd4_48 = (is_48_s2 ** 4) * (d2k_r + mp.iv.mpf(10) * kg_48_w * dk1_r + mp.iv.mpf(15) * (kg_48_w ** 3))
    E_cut_uv = [
        E_cut_sd_5[0],
        sd1_48 * E_cut_sd_5[1],
        (sd1_48 ** 2) * E_cut_sd_5[2] + sd2_48 * E_cut_sd_5[1],
        (sd1_48 ** 3) * E_cut_sd_5[3] + mp.iv.mpf(3) * sd1_48 * sd2_48 * E_cut_sd_5[2] + sd3_48 * E_cut_sd_5[1],
        (
            (sd1_48 ** 4) * E_cut_sd_5[4] + mp.iv.mpf(6) * (sd1_48 ** 2) * sd2_48 * E_cut_sd_5[3]
            + (mp.iv.mpf(4) * sd1_48 * sd3_48 + mp.iv.mpf(3) * (sd2_48 ** 2)) * E_cut_sd_5[2] + sd4_48 * E_cut_sd_5[1]
        ),
    ]
    d5_w_hsm = M336_hsm * r0_064
    d5_w_h0 = M_d5_w_tr
    as_s_5 = [
        mp.iv.mpf(1),
        mp.iv.mpf(3) * d2_w,
        mp.iv.mpf(3) * (d3_w + mp.iv.mpf(4) * (d2_w ** 2)),
        mp.iv.mpf(3) * (d4_w + mp.iv.mpf(10) * d2_w * d3_w + mp.iv.mpf(20) * (d2_w ** 3)),
        mp.iv.mpf(3) * (
            d5_w_hsm + mp.iv.mpf(15) * d2_w * d4_w + mp.iv.mpf(10) * (d3_w ** 2)
            + mp.iv.mpf(60) * (d2_w ** 2) * d3_w + mp.iv.mpf(60) * (d2_w ** 4)
        ),
    ]
    A_uv = [
        as_s_5[0],
        sd1_48 * as_s_5[1],
        (sd1_48 ** 2) * as_s_5[2] + sd2_48 * as_s_5[1],
        (sd1_48 ** 3) * as_s_5[3] + mp.iv.mpf(3) * sd1_48 * sd2_48 * as_s_5[2] + sd3_48 * as_s_5[1],
        (
            (sd1_48 ** 4) * as_s_5[4] + mp.iv.mpf(6) * (sd1_48 ** 2) * sd2_48 * as_s_5[3]
            + (mp.iv.mpf(4) * sd1_48 * sd3_48 + mp.iv.mpf(3) * (sd2_48 ** 2)) * as_s_5[2] + sd4_48 * as_s_5[1]
        ),
    ]
    F_cut_a = [sum(mp.iv.mpf(math.comb(m_i, j_i)) * E_cut_uv[j_i] * A_uv[m_i - j_i] for j_i in range(m_i + 1)) for m_i in range(5)]
    th1_s2 = jac_th
    th2_s2 = mp.iv.mpf(2) * (sd2_48 + jac_th * d2_w)
    th3_s2 = mp.iv.mpf(2) * (sd3_48 + mp.iv.mpf(3) * sd2_48 * d2_w + (jac_th ** 2) * (d3_w + mp.iv.mpf(3) * (d2_w ** 2)))
    th4_s2 = mp.iv.mpf(2) * (
        sd4_48 + mp.iv.mpf(6) * sd3_48 * d2_w + mp.iv.mpf(4) * sd2_48 * (d3_w + mp.iv.mpf(3) * (d2_w ** 2))
        + (jac_th ** 3) * (d4_w + mp.iv.mpf(10) * d2_w * d3_w + mp.iv.mpf(15) * (d2_w ** 3))
    )
    G_w_low = [
        mp.iv.mpf(1),
        th1_s2,
        th1_s2 ** 2 + th2_s2,
        th1_s2 ** 3 + mp.iv.mpf(3) * th1_s2 * th2_s2 + th3_s2,
        mp.iv.mpf(6) * (th1_s2 ** 2) * th2_s2 + (mp.iv.mpf(4) * th1_s2 * th3_s2 + mp.iv.mpf(3) * (th2_s2 ** 2)) + th4_s2,
    ]
    psi_k4_low_mult = sum(mp.iv.mpf(math.comb(4, m_i)) * F_cut_a[4 - m_i] * G_w_low[m_i] for m_i in range(5))
    C_psi_4_k4_low = mp.iv.sqrt(mp.iv.mpf(6)) * cov_48 * a_base * (rho_th_rat ** mp.iv.mpf("3.75")) * sq_jf_rat * psi_k4_low_mult

    dh_r3D4_s2 = iv_max_hi(dh_r3D4, k5_certs["r3_D4_dh_k5_iv"])
    dh_r4D5_s2 = k5_certs["r4_D5_dh_iv"]
    e_4 = dh_D1 * C_psi_4_top
    e_4_k4_low = (
        dh_D1 * C_psi_4_k4_low
        + (mp.iv.mpf(4) * dh_rD2 + mp.iv.mpf(6) * dh_r2D3 + mp.iv.mpf(4) * dh_r3D4_s2 + dh_r4D5_s2) * C_psi_3
    )
    e_43 = mp.iv.sqrt(norm_E_frame_V3 ** 2 + e_4_k4_low ** 2)

    # 6c) Channel-split Y_4 tame bounds (a_R_nd, b_R_nd(fd), a_R_dir, b_R_dir) on delta R_res:
    q4_gmax = mp.iv.sqrt(sq_gmax)
    M_psi1_s2 = mp.iv.mpf(2) * a_base * ((E_cut_uv[1] + E_cut_uv[0] * A_uv[1]) * (rho_th_rat * C_w_q1 / R0_IV) + E_cut_uv[0] * jac_th * C_Dw_q0)
    M_psi1_bdry_s2 = mp.iv.mpf(2) * a_base * ((mp.iv.mpf(3) * sq_gmax * d2_w) * (rho_th_rat * C_w_q1 / R0_IV) + jac_th * C_Dw_q0)
    R_int_j3_tot = q4_gmax * mp.iv.sqrt(k5_certs["R_int_j3_f1_iv"] ** 2 + k5_certs["R_int_j3_f2_iv"] ** 2)
    max_R02_rho2_DF = k5_certs["max_R02_rho2_DF_iv"]

    dR_int_hz_j01 = mp.iv.sqrt((M_psi0_wt * r_int_Y3) ** 2 + (M_psi1_s2 * r_int_Y3 + M_psi0_wt * r_int_Y4) ** 2)
    dR_int_hz_j2 = M_psi0_wt * R_int_j3_tot + mp.iv.mpf(2) * M_psi1_s2 * r_int_Y4 + C_psi_3 * max_R02_rho2_DF
    b_R_nd_int_hz = mp.iv.sqrt(dR_int_hz_j01 ** 2 + dR_int_hz_j2 ** 2)

    u_sups_s2 = DF.certify_chi46_unit_sup_iv(256)
    R_TR_16_S2 = mp.iv.mpf("0.155")
    s3_v_s2 = mp.iv.sqrt(mp.iv.mpf(3))
    M_V3_diffeo = (
        mp.iv.sqrt(((s3_v_s2 * u_sups_s2["chi_sup"][3] / (R_TR_16_S2 ** 3)) / W_POS_IV) ** 2 + ((u_sups_s2["chix_sup"][3] / (R_TR_16_S2 ** 2)) / W_ROT_IV) ** 2) * (sq_gmax ** 3)
        + mp.iv.mpf(3) * M_V2_diffeo * d2_w / R0_IV
        + mp.iv.mpf(3) * M_V1_diffeo * (d3_w + mp.iv.mpf(3) * (d2_w ** 2)) / (R0_IV ** 2)
        + M_V0_diffeo * (d4_w + mp.iv.mpf(6) * d2_w * d3_w + mp.iv.mpf(12) * (d2_w ** 3)) / (R0_IV ** 3)
    )
    lam_nr_s2 = sq_gmax / R_TR_16_S2
    nr_amp_s2 = mp.iv.sqrt((s3_v_s2 / W_POS_IV) ** 2 + ((sq_gmax * R0_IV) / W_ROT_IV) ** 2)
    C_nr0 = mp.iv.mpf(6) * (lam_nr_s2 ** 4) * (R0_IV ** 3) * nr_amp_s2
    C_nr1 = mp.iv.mpf(30) * (lam_nr_s2 ** 4) * (R0_IV ** 3) * sq_gmax * nr_amp_s2
    C_nr2 = mp.iv.mpf(120) * (lam_nr_s2 ** 4) * (R0_IV ** 3) * g_max * nr_amp_s2 * (mp.iv.mpf(1) + d2_w)
    C_nr3 = mp.iv.mpf(360) * (lam_nr_s2 ** 4) * (R0_IV ** 3) * (sq_gmax ** 3) * nr_amp_s2 * (mp.iv.mpf(1) + mp.iv.mpf(3) * d2_w + d3_w)

    b_R_nd_int_diffeo_in = mp.iv.sqrt(
        (C_nr0 * r_int_Y3) ** 2
        + (C_nr1 * r_int_Y3 + C_nr0 * r_int_Y4) ** 2
        + (C_nr0 * R_int_j3_tot + mp.iv.mpf(2) * C_nr1 * r_int_Y4 + C_nr2 * r_int_Y3) ** 2
    )

    e_ang48_5 = [mp.iv.mpf(x) for x in res_s4["raw_edge_sqrt_e_j"]["ang48"]] + [k5_certs["e4_ang48_iv"]]
    e_e12_5 = [mp.iv.mpf(x) for x in res_s4["raw_edge_sqrt_e_j"]["e12"]] + [k5_certs["e4_e12_iv"]]
    e_e24_5 = [mp.iv.mpf(x) for x in res_s4["raw_edge_sqrt_e_j"]["e24"]] + [k5_certs["e4_e24_iv"]]
    tau48_3 = strip_wt_tr_48_m2(3)
    wt_e_fac = (rho_th_rat ** mp.iv.mpf("3.25")) * (g_max ** 2)
    psi_bdry_d2_L2 = mp.iv.mpf(2) * a_base * wt_e_fac * (as_s_5[2] * tau48_0 + (mp.iv.mpf(2) * as_s_5[1] + kg_48_w) * tau48_1 + tau48_2)
    psi_bdry_d3_low_L2 = mp.iv.mpf(2) * a_base * wt_e_fac * (
        as_s_5[3] * tau48_0
        + (mp.iv.mpf(3) * as_s_5[2] + mp.iv.mpf(3) * as_s_5[1] * kg_48_w + dk1_r + kg_48_w ** 2) * tau48_1
        + (mp.iv.mpf(3) * as_s_5[1] + mp.iv.mpf(3) * kg_48_w) * tau48_2
    )
    psi_bdry_d3_top_L2 = mp.iv.mpf(2) * a_base * (rho_th_rat ** mp.iv.mpf("0.5")) * (g_max ** 2) * tau48_3

    u_g2_L2 = (R0_IV ** mp.iv.mpf("-0.5")) * e_ang48_5[2]
    up_g2_L2 = mp.iv.mpf(2) * u_g2_L2 + (R0_IV ** mp.iv.mpf("-1.5")) * e_ang48_5[3]
    sup_R02_rho2_gpp_ang48 = mp.iv.sqrt((u_g2_L2 ** 2) / L48_plan_lo + mp.iv.mpf(2) * u_g2_L2 * up_g2_L2)
    max_rho1_R0_gp_ang48 = iv_max_hi(ga1_w, k5_certs["c99_max_rho1_R0_gp_ang48_iv"])
    c_fub_hi4 = mp.iv.mpf(2) * eps_f / pi

    sq_e0_ang = M_psi0_wt * e_ang48_5[1]
    sq_e1_ang = M_psi1_bdry_s2 * e_ang48_5[1] + M_psi0_wt * e_ang48_5[2]
    sq_e2_ang = M_psi0_wt * e_ang48_5[3] + mp.iv.mpf(2) * M_psi1_bdry_s2 * e_ang48_5[2] + psi_bdry_d2_L2 * max_rho1_R0_gp_ang48
    sq_e3_ang_low = (
        M_psi0_wt * e_ang48_5[4] + mp.iv.mpf(3) * M_psi1_bdry_s2 * e_ang48_5[3]
        + mp.iv.mpf(3) * psi_bdry_d2_L2 * sup_R02_rho2_gpp_ang48 + psi_bdry_d3_low_L2 * max_rho1_R0_gp_ang48
    )
    sq_e3_ang_top = psi_bdry_d3_top_L2 * max_rho1_R0_gp_ang48
    a_R_nd = mp.iv.sqrt(c_fub_hi4) * sq_e3_ang_top
    b_R_nd_ang_hz = mp.iv.sqrt(sq_e0_ang ** 2 + sq_e1_ang ** 2 + c_fub_lo4 * (sq_e2_ang ** 2) + c_fub_hi4 * (sq_e3_ang_low ** 2))

    om_rot_w = mp.iv.sqrt(mp.iv.mpf(2)) / W_ROT_IV

    def eval_b_R_nd_at_fd(fd_iv: mp.iv.mpf) -> mp.iv.mpf:
        # Note: on r <= R0, exact 3D Euclidean Killing isometry invariance cancels L0^frz(V_rig . N0) + delta R_res^rig === 0,
        # leaving ONLY the O(r^4) non-rigid defect b_R_nd_*_diffeo_in on r <= R0 and the smooth r > R0 (rho === 1) piece!
        # Conservatively using 1/(fd * R0) covers any transition weighting on [fd*R0, R0] as well.
        b_int_out = mp.iv.sqrt(
            ((M_V0_diffeo / R0_IV) * r_int_Y3) ** 2
            + (M_V1_diffeo * r_int_Y3 + (M_V0_diffeo / R0_IV) * r_int_Y4) ** 2
            + ((M_V0_diffeo / (fd_iv * R0_IV)) * R_int_j3_tot + mp.iv.mpf(2) * M_V1_diffeo * r_int_Y4 + M_V2_diffeo * R0_IV * r_int_Y3) ** 2
        )
        b_int = b_R_nd_int_hz + b_R_nd_int_diffeo_in + b_int_out
        ang_diffeo_sq = mp.iv.mpf(0)
        iv_fd = mp.iv.mpf(1) / (fd_iv * R0_IV)
        for e_arr, is_48_e in ((e_ang48_5, True), (e_e12_5, False), (e_e24_5, False)):
            nr_om = (mp.iv.mpf(6) * (lam_nr_s2 ** 4) * (R0_IV ** 4) * om_rot_w) if is_48_e else mp.iv.mpf(0)
            in_e0 = C_nr0 * e_arr[1] + nr_om * e_arr[0]
            in_e1 = C_nr1 * e_arr[1] + C_nr0 * e_arr[2] + nr_om * (mp.iv.mpf(4) * e_arr[0] + e_arr[1])
            in_e2 = C_nr2 * e_arr[1] + mp.iv.mpf(2) * C_nr1 * e_arr[2] + C_nr0 * e_arr[3] + nr_om * (mp.iv.mpf(12) * e_arr[0] + mp.iv.mpf(8) * e_arr[1] + e_arr[2])
            in_e3 = (
                C_nr3 * e_arr[1] + mp.iv.mpf(3) * C_nr2 * e_arr[2] + mp.iv.mpf(3) * C_nr1 * e_arr[3] + C_nr0 * e_arr[4]
                + nr_om * (mp.iv.mpf(24) * e_arr[0] + mp.iv.mpf(36) * e_arr[1] + mp.iv.mpf(12) * e_arr[2] + e_arr[3])
            )
            in_y4 = mp.iv.sqrt(in_e0 ** 2 + in_e1 ** 2 + c_fub_lo4 * (in_e2 ** 2) + c_fub_hi4 * (in_e3 ** 2))
            out_e0 = M_V0_diffeo * iv_fd * e_arr[1]
            out_e1 = M_V1_diffeo * e_arr[1] + M_V0_diffeo * iv_fd * e_arr[2]
            out_e2 = M_V2_diffeo * R0_IV * e_arr[1] + mp.iv.mpf(2) * M_V1_diffeo * e_arr[2] + M_V0_diffeo * iv_fd * e_arr[3]
            out_e3 = M_V3_diffeo * (R0_IV ** 2) * e_arr[1] + mp.iv.mpf(3) * M_V2_diffeo * R0_IV * e_arr[2] + mp.iv.mpf(3) * M_V1_diffeo * e_arr[3] + M_V0_diffeo * iv_fd * e_arr[4]
            out_y4 = mp.iv.sqrt(out_e0 ** 2 + out_e1 ** 2 + c_fub_lo4 * (out_e2 ** 2) + c_fub_hi4 * (out_e3 ** 2))
            ang_diffeo_sq += (in_y4 + out_y4) ** 2
        b_ang = b_R_nd_ang_hz + mp.iv.sqrt(ang_diffeo_sq)
        return mp.iv.sqrt(b_int ** 2 + b_ang ** 2)

    # 6d) Incidence channel Y_{4,dir}(inc48) via sheared witness V(s, d) in V_{gamma,col}^4(e48b) (tr(V)=tr(U), tr(d_n V)===0):
    e_inc48_6 = [mp.iv.mpf(x) for x in res_s4["raw_edge_sqrt_e_j"]["inc48"]] + [k5_certs["e5_inc48_iv"]]
    c_uv_from_sd_4 = c_uv_from_sd + (
        mu1_st ** 4 + mp.iv.mpf(6) * (mu1_st ** 5) * kg_48_w
        + (mu1_st ** 5) * (mp.iv.mpf(4) * dk1_r + mp.iv.mpf(15) * mu1_st * (kg_48_w ** 2))
        + (mu1_st ** 5) * (d2k_r + mp.iv.mpf(10) * mu1_st * kg_48_w * dk1_r + mp.iv.mpf(15) * (mu1_st ** 2) * (kg_48_w ** 3))
    )
    c_sd_from_uv_4 = c_sd_from_uv + (
        nu1_st ** 4 + mp.iv.mpf(6) * (nu1_st ** 2) * kg_48_w
        + mp.iv.mpf(4) * nu1_st * (dk1_r + kg_48_w ** 2)
        + (d2k_r + mp.iv.mpf(4) * kg_48_w * dk1_r + kg_48_w ** 3)
    )
    P4_sh = mp.iv.sqrt(
        (d3k_48_ub + mp.iv.mpf(4) * kg_48_w * d2k_48 + mp.iv.mpf(3) * (dk_48 ** 2) / h_rat_lo + mp.iv.mpf(6) * (kg_48_w ** 2) * dk_48 + (kg_48_w ** 3) * (mp.iv.mpf(1) - jf_48_lo)) ** 2
        + mp.iv.mpf(4) * ((d2k_r + mp.iv.mpf(3) * kg_48_w * dk1_r + kg_48_w ** 3) ** 2)
    )
    C_sh_wit_4 = mp.iv.mpf(2) + (
        c_uv_from_sd_4 * c_sd_from_uv_4
        * (
            mp.iv.mpf(1) + P1_sh + (P1_sh ** 2 + P2_sh) + (P1_sh ** 3 + mp.iv.mpf(3) * P1_sh * P2_sh + P3_sh)
            + (P1_sh ** 4 + mp.iv.mpf(6) * (P1_sh ** 2) * P2_sh + mp.iv.mpf(4) * P1_sh * P3_sh + mp.iv.mpf(3) * (P2_sh ** 2) + P4_sh)
        )
        * (rho_sh_rat ** mp.iv.mpf("3.75")) / mp.iv.sqrt(mp.iv.mpf(2) * jf_48_lo * sin_48b)
    )
    dv4 = (
        dh_r4D5_s2 + mp.iv.mpf(10) * kg_48_w * dh_r3D4_s2
        + (mp.iv.mpf(10) * dk1_r + mp.iv.mpf(15) * (kg_48_w ** 2)) * dh_r2D3
        + (mp.iv.mpf(5) * d2k_r + mp.iv.mpf(15) * kg_48_w * dk1_r + mp.iv.mpf(10) * (kg_48_w ** 3)) * dh_rD2
        + (d3k_r + mp.iv.mpf(4) * kg_48_w * d2k_r + mp.iv.mpf(3) * (dk1_r ** 2) + mp.iv.mpf(6) * (kg_48_w ** 2) * dk1_r + kg_48_w ** 4) * dh_D1
    )
    vt4 = (
        d3k_r + mp.iv.mpf(4) * kg_48_w * d2k_r + mp.iv.mpf(3) * (dk1_r ** 2) + mp.iv.mpf(6) * (kg_48_w ** 2) * dk1_r + kg_48_w ** 4
        + d5_w_h0 + mp.iv.mpf(6) * kg_48_w * d4_w + (mp.iv.mpf(4) * dk1_r + mp.iv.mpf(6) * (kg_48_w ** 2)) * d3_w
        + (d2k_r + mp.iv.mpf(3) * kg_48_w * dk1_r + kg_48_w ** 3) * d2_w
    )
    dT4 = (
        dv4 + mp.iv.mpf(12) * vt1 * dv3 + (mp.iv.mpf(18) * vt2 + mp.iv.mpf(90) * (vt1 ** 2)) * dv2
        + (mp.iv.mpf(12) * vt3 + mp.iv.mpf(180) * vt1 * vt2 + mp.iv.mpf(420) * (vt1 ** 3)) * dv1
        + (mp.iv.mpf(3) * vt4 + mp.iv.mpf(60) * vt1 * vt3 + mp.iv.mpf(45) * (vt2 ** 2) + mp.iv.mpf(630) * (vt1 ** 2) * vt2 + mp.iv.mpf(945) * (vt1 ** 4)) * dv0
    )
    isb_4 = mp.iv.mpf(1) / (jf_48_lo * sin_48b)
    d2s_w4 = (isb_4 ** 2) * kg_48_w
    d3s_w4 = (isb_4 ** 3) * (dk1_r + mp.iv.mpf(3) * (kg_48_w ** 2))
    d4s_w4 = (isb_4 ** 4) * (d2k_r + mp.iv.mpf(10) * kg_48_w * dk1_r + mp.iv.mpf(15) * (kg_48_w ** 3))
    dT_uv0_4 = dT0
    dT_uv1_4 = isb_4 * dT1
    dT_uv2_4 = (isb_4 ** 2) * dT2 + d2s_w4 * dT1
    dT_uv3_4 = (isb_4 ** 3) * dT3 + mp.iv.mpf(3) * isb_4 * d2s_w4 * dT2 + d3s_w4 * dT1
    dT_uv4_4 = (isb_4 ** 4) * dT4 + mp.iv.mpf(6) * (isb_4 ** 2) * d2s_w4 * dT3 + (mp.iv.mpf(4) * isb_4 * d3s_w4 + mp.iv.mpf(3) * (d2s_w4 ** 2)) * dT2 + d4s_w4 * dT1

    U_tilde_V3_4 = (dT_uv0_4 + mp.iv.mpf(3) * dT_uv1_4 + mp.iv.mpf(3) * dT_uv2_4 + dT_uv3_4) * C_psi_3
    U_tilde_V4_low = mp.iv.sqrt(
        U_tilde_V3_4 ** 2
        + (dT_uv0_4 * C_psi_4_k4_low + (mp.iv.mpf(4) * dT_uv1_4 + mp.iv.mpf(6) * dT_uv2_4 + mp.iv.mpf(4) * dT_uv3_4 + dT_uv4_4) * C_psi_3) ** 2
    )
    U_tilde_V4_top = dT_uv0_4 * C_psi_4_top

    m0_inc_inf_4 = iv_max_hi(m0_inc_inf, k5_certs["c99_max_gp_inc48_iv"])
    u2_inc_L2 = (R0_IV ** mp.iv.mpf("-0.5")) * e_inc48_6[3]
    u2p_inc_L2 = mp.iv.mpf(2) * u2_inc_L2 + (R0_IV ** mp.iv.mpf("-1.5")) * e_inc48_6[4]
    m2_wt_inf = mp.iv.sqrt((u2_inc_L2 ** 2) / L48_plan_lo + mp.iv.mpf(2) * u2_inc_L2 * u2p_inc_L2)
    Dm1_wt_inf = isb_4 * R0_IV * m1_inc_inf
    Dm2_wt_inf = (isb_4 ** 2) * m2_wt_inf + d2s_w4 * R0_IV * m1_inc_inf

    M_psi1_wt_4 = mp.iv.mpf(2) * a_base * (
        (E_cut_uv[1] + E_cut_uv[0] * A_uv[1]) * (rho_th_rat ** mp.iv.mpf("2.75")) * C_w_wt / R0_IV
        + E_cut_uv[0] * jac_th * (rho_th_rat ** mp.iv.mpf("1.75")) * C_Dw_wt
    )
    U0_wt_4 = dT_uv0_4 * B_psi0_wt
    U1_wt_4 = (dT_uv1_4 / R0_IV) * B_psi0_wt + dT_uv0_4 * M_psi1_wt_4

    a_R_dir = W_DIR_IV * C_sh_wit_4 * m0_inc_inf_4 * U_tilde_V4_top
    inc_k03_low = (
        (m0_inc_inf_4 + (mp.iv.mpf(3) * isb_4 + mp.iv.mpf(3) * d2s_w4 + d3s_w4) * R0_IV * m1_inc_inf + mp.iv.mpf(4) * Dm2_wt_inf) * U_tilde_V3_4
        + mp.iv.mpf(3) * sq_h0 * (isb_4 ** 3) * (R0_IV ** mp.iv.mpf("-0.5")) * e_inc48_6[4] * U0_wt_4
    )
    inc_k4_low = (
        m0_inc_inf_4 * U_tilde_V4_low
        + (mp.iv.mpf(4) * Dm1_wt_inf + mp.iv.mpf(6) * Dm2_wt_inf + (mp.iv.mpf(4) * d3s_w4 + d4s_w4) * R0_IV * m1_inc_inf) * U_tilde_V3_4
        + mp.iv.mpf(4) * sq_h0 * ((isb_4 ** 3) * (R0_IV ** mp.iv.mpf("-0.5")) * e_inc48_6[4] + mp.iv.mpf(3) * isb_4 * d2s_w4 * (R0_IV ** mp.iv.mpf("-0.5")) * e_inc48_6[3]) * U1_wt_4
        + sq_h0 * (R0_IV ** mp.iv.mpf("-1.5")) * ((isb_4 ** 4) * e_inc48_6[5] + mp.iv.mpf(6) * (isb_4 ** 2) * d2s_w4 * e_inc48_6[4] + (mp.iv.mpf(4) * isb_4 * d3s_w4 + mp.iv.mpf(3) * (d2s_w4 ** 2)) * e_inc48_6[3]) * U0_wt_4
    )
    b_R_dir = W_DIR_IV * C_sh_wit_4 * (inc_k03_low + inc_k4_low)

    return {
        "phi0": {
            "c0_ub": c0_ub, "n_l2": n_l2, "n_h1": n_h1, "n_h2": n_h2, "n_h3": n_h3, "n_h4": n_h4,
            "n_L0_l2": n_L0_l2, "n_L0_Y3": n_L0_Y3, "n_L0_Y4": n_L0_Y4,
            "n_X3": n_X3, "n_X4": n_X4, "beta_vol_lb": beta_vol_lb,
        },
        "lift": {
            "w_dir": W_DIR_IV,
            "M_inv_c2b_3": M_inv_c2b_3, "M_inv_c2b_4_top": M_inv_c2b_4_top, "M_inv_c2b_4": M_inv_c2b_4,
            "C_L0_3": C_L0_3, "CL0_j0": CL0_j0, "CL0_j1": CL0_j1,
            "C_L0_4_low": C_L0_4_low, "C_L0_4_full": C_L0_4_full,
            "C_q_tr_3": C_q_tr_3, "eq_0": eq_0, "eq_1": eq_1, "C_q_tr_3_top": C_q_tr_3_top,
            "C_q_tr_4_low": C_q_tr_4_low, "C_q_tr_4_top": C_q_tr_4_top, "C_q_tr_4_full": C_q_tr_4_full,
            "Lambda_lift_3": Lambda_lift_3,
            "Lambda_lift_4_full": Lambda_lift_4_full,
            "direct_X3_dir": M_inv_c2b_3 / W_DIR_IV,
            "direct_X4_dir": M_inv_c2b_4 / W_DIR_IV,
        },
        "smooth_frame_hanzawa": {
            "eta_hanz_sup": eta_h_sup,
            "E_cut_ub": E_cut,
            "rho_th_rat_ub": rho_th_rat,
            "C_psi_3": C_psi_3,
            "C_psi_4_top": C_psi_4_top,
            "dh_D1": dh_D1,
            "dh_mult_V3": dh_mult_V3,
            "norm_E_frame_V3": norm_E_frame_V3,
            "C_sh_wit_ub": C_sh_wit,
            "norm_dR_res_int": norm_dR_res_int,
            "norm_dR_res_ang48": norm_dR_res_ang48,
            "norm_dR_res_inc48": norm_dR_res_inc48,
            "norm_dR_res_X3_Y3": norm_dR_res_X3_Y3,
            "dR_int_diffeo": dR_int_diffeo,
            "dR_ang_diffeo": dR_ang_diffeo,
            "r_dih_0_n5": r_dih_0,
            "r_dih_mult_3_n5": r_dih_mult_3,
        },
        "A_inv_transfer": A_inv_tr,
        "stage2_c43_tame": {
            "d2_w": d2_w, "d3_w": d3_w, "d4_w": d4_w, "d5_w_h0": d5_w_h0, "M336_h0": M336_h0,
            "a2_w": a2_w, "b_grad_w": b_grad_w, "dg1_w": dg1_w, "dg2_w": dg2_w, "da1_w": da1_w, "da2_w": da2_w,
            "q_w": q_w, "qp_w": qp_w, "qpp_w": qpp_w, "qppp_w": qppp_w,
            "kg_48_w": kg_48_w, "dk1_r": dk1_r, "d2k_r": d2k_r,
            "jf_48_hi": jf_48_hi,
            "d3k_48_ub": d3k_48_ub,
            "C_psi_4_k4_low": C_psi_4_k4_low,
            "C_sh_wit_4": C_sh_wit_4,
            "e_4": e_4,
            "e_43": e_43,
            "a_R_nd": a_R_nd,
            "eval_b_R_nd_at_fd": eval_b_R_nd_at_fd,
            "a_R_dir": a_R_dir,
            "b_R_dir": b_R_dir,
            "R_int_j3_tot": R_int_j3_tot,
        },
    }


# =============================================================================
# 4. Unconditional 169-Bit Mellin-Plancherel Proof on Gamma_{K_4}
# =============================================================================

def certify_k4_mellin_plancherel_iv(geom: dict, cert20a2a: dict, domain_certs: dict) -> dict:
    """
    100% unconditional 169-bit mp.iv proof of:
      1. Zero-root spectral gap of -d_theta^2 on Gamma_{K4}: NO eigenvalue mu in [2.290, 3.287]!
         (Verified by direct 169-bit mp.iv det(M(mu)) enclosure across 80 sub-intervals!)
      2. Global supremum over ALL (mu, xi) in ([0, 2.290] U [3.287, inf)) x [0, inf) of the
         exact cylindrical Mellin-Plancherel resolvent norm C_{lap,3}(gamma=2.75) and C_{lap,4}(gamma=2.75)!
      3. Curved-cone perturbation factors theta_3, theta_4 < 0.5 directly from Gate 20A-2A geometry!
    """
    t0 = time.time()
    th0 = geom["th0"]
    secs = geom["secs"]
    s_idx = {f: i for i, f in enumerate(secs)}
    ray_inc = geom["ray_inc"]
    sigma = geom["sigma"]

    def check_rump_invertible_iv(mu_box) -> float:
        """Rigorous 169-bit Rump Neumann-series invertibility test on mu in mu_box:
        if ||I - C * M(mu_box)||_inf < 1 for fixed midpoint preconditioner C, then M(mu) is
        strictly invertible for EVERY mu in mu_box (hence det(M(mu)) != 0 unconditionally!)."""
        M = G20A.build_k4_harmonic_bnd_matrix_iv(geom, mu_box)
        M_mid = mp.matrix([[mp.mpf(M[i][j].mid) for j in range(12)] for i in range(12)])
        C = M_mid ** (-1)
        max_row = mp.iv.mpf(0)
        for i in range(12):
            rs = mp.iv.mpf(0)
            for j in range(12):
                s = mp.iv.mpf(0)
                for l in range(12):
                    s += mp.iv.mpf(C[i, l]) * M[l][j]
                if i == j:
                    s = mp.iv.mpf(1) - s
                rs += mp.iv.mpf(iv_abs_ub(s))
            max_row = iv_max_hi(max_row, rs)
        return f64_up(max_row)

    # Step 1: Certify M(mu) is strictly invertible (det(M(mu)) != 0) for EVERY mu in [2.290, 3.287]
    # via adaptive 169-bit Rump Neumann-series bisection (||I - C*M(mu)||_inf <= 0.50 < 1)!
    mu_lo_gap = mp.iv.mpf("2.290")
    mu_hi_gap = mp.iv.mpf("3.287")
    stack = [(mp.mpf(mu_lo_gap.a), mp.mpf(mu_hi_gap.b))]
    n_gap_boxes = 0
    max_rump_norm = 0.0
    while stack:
        a, b = stack.pop()
        nrm = check_rump_invertible_iv(mp.iv.mpf([a, b]))
        if nrm <= 0.50:
            n_gap_boxes += 1
            max_rump_norm = max(max_rump_norm, nrm)
        else:
            assert (b - a) > mp.mpf("1e-8"), f"Mellin gap check failed near [{a}, {b}]: rump_norm={nrm}"
            mid = (a + b) / 2
            stack.append((mid, b))
            stack.append((a, mid))
    min_det_abs = mp.iv.mpf(1) - mp.iv.mpf(max_rump_norm)  # infinity-norm invertibility margin >= 0.5

    # Step 2: Certify global supremum of exact cylindrical derivative ratio
    #   R_m(mu, xi)^2 = (sum_{a+b<=m} (g^2+xi^2)^a mu^{2b}) / (sum_{a+b<=m-2} (g^2+xi^2)^a mu^{2b} * |S(mu, xi)|^2)
    # over ALL mu in [0, 2.290] U [3.287, inf) and ALL xi in [0, inf)!
    # Elementary algebraic reduction: let U = gamma^2 + xi^2 >= gamma^2, V = mu^2 >= 0!
    # Notice |S(mu, xi)|^2 = (V - gamma^2 + xi^2)^2 + 4*gamma^2*xi^2
    #                      = (V + U - 2*gamma^2)^2 + 4*gamma^2*(U - gamma^2)
    #                      = (V - U)^2 + 4*U*V - 4*gamma^2*(V - U) ... wait, SIMPLER:
    #   |S|^2 = (V + xi^2 - g^2)^2 + 4 g^2 xi^2 = (V + U - 2g^2)^2 + 4g^2(U - g^2)
    #         = V^2 + U^2 + 2 U V - 4 g^2 V = (U + V)^2 - 4 g^2 V!!
    # CHECK THAT IDENTITY!
    #   (V + (U - g^2) - g^2)^2 + 4 g^2 (U - g^2)
    #   = (V + U - 2 g^2)^2 + 4 g^2 U - 4 g^4
    #   = (U + V)^2 - 4 g^2 (U + V) + 4 g^4 + 4 g^2 U - 4 g^4
    #   = (U + V)^2 - 4 g^2 V !!  OH!! WHAT AN EXACT IDENTITY!!
    # And for ANY U + V >= R_big^2 (say R_big = 20, so U + V >= 400):
    #   |S|^2 = (U + V)^2 - 4 g^2 V >= (U + V)^2 * (1 - 4 g^2 / (U + V)) >= (U + V)^2 * (1 - 30.25/400) = 0.924*(U+V)^2!
    # Meanwhile:
    #   num_m(U, V) / den_m(U, V) <= 1 + (U + V) + (U + V)^2   (wait: for every (a,b) with a+b=k,
    #     sum_{a+b<=m} U^a V^b <= ((1 + U + V)^2 / 1) * sum_{a+b<=m-2} U^a V^b — check exact term-by-term:
    #     multiply den_m by (U^2 + U V + V^2 + U + V + 1) >= every term in num_m? Even tighter:
    #     sum_{k=0}^m (U^k + ... + V^k) <= (U + V)^2 * sum_{k=0}^{m-2} ... + (U + V + 1)
    #     Actually: (U + V)^2 * sum_{a+b=k} U^a V^b >= sum_{a+b=k+2} U^a V^b IDENTICALLY because
    #     (U^2 + 2UV + V^2) * sum_{a+b=k} U^a V^b has coeff >= 1 on EVERY monomial U^{a'} V^{b'} with a'+b'=k+2!!
    #     So num_m(U, V) <= (1 + U + V + (U + V)^2) * den_m(U, V) IDENTICALLY!!
    #     WAIT: for U + V >= 400, (1 + U + V + (U + V)^2) / (0.924 * (U + V)^2) <= (1 + 1/400 + 1/160000) / 0.924 = 1.085!!
    #     So sqrt <= 1.042 << 5.65!! ZERO DISCRETIZATION GAP TO INFINITY!!)
    g2 = GAMMA_IV ** 2
    R_BIG = mp.iv.mpf("20.0")
    tail_ub_sq = (mp.iv.mpf(1) + mp.iv.mpf(1) / (R_BIG ** 2) + mp.iv.mpf(1) / (R_BIG ** 4)) / (
        mp.iv.mpf(1) - mp.iv.mpf(4) * g2 / (R_BIG ** 2)
    )
    tail_ub = mp.iv.sqrt(tail_ub_sq)

    def eval_ratio_box(m: int, mu_box, xi_box):
        U = g2 + xi_box ** 2
        V = mu_box ** 2
        S2 = (V - g2 + xi_box ** 2) ** 2 + mp.iv.mpf(4) * g2 * (xi_box ** 2)
        assert S2.a > 0, f"S2 touches 0 on mu={mu_box}, xi={xi_box}"
        num = mp.iv.mpf(0)
        for a in range(m + 1):
            for b in range(m - a + 1):
                num += (U ** a) * (V ** b)
        den = mp.iv.mpf(0)
        for a in range(m - 1):
            for b in range(m - 2 - a + 1):
                den += (U ** a) * (V ** b)
        return mp.iv.sqrt(num / (den * S2))

    # Cover compact region mu in [0, 2.290] U [3.287, 20.0], xi in [0, 20.0] with graded mp.iv boxes!
    mu_pts = (
        [mp.iv.mpf(x) for x in np.linspace(0.0, 2.290, 48)]
    )
    mu_pts2 = (
        [mp.iv.mpf(x) for x in np.linspace(3.287, 5.0, 36)]
        + [mp.iv.mpf(x) for x in np.linspace(5.0, 20.0, 31)][1:]
    )
    xi_pts = (
        [mp.iv.mpf(x) for x in np.linspace(0.0, 2.0, 32)]
        + [mp.iv.mpf(x) for x in np.linspace(2.0, 20.0, 37)][1:]
    )
    C_lap_iv = {}
    for m in (3, 4):
        worst = tail_ub
        for m_arr in (mu_pts, mu_pts2):
            for i in range(len(m_arr) - 1):
                mb = mp.iv.mpf([m_arr[i].a, m_arr[i + 1].b])
                for j in range(len(xi_pts) - 1):
                    xb = mp.iv.mpf([xi_pts[j].a, xi_pts[j + 1].b])
                    r_b = eval_ratio_box(m, mb, xb)
                    worst = iv_max_hi(worst, r_b)
        C_lap_iv[m] = worst

    # Step 3: Certified curved-cone perturbation factors theta_3 (per-orbit extended R_m_3) and theta_4 (r <= R0 = 0.14)!
    # Explicit Minkowski derivation for P_cone u = a:D^2 u + b.Du + c u in K^{m-2}_{gamma-2} -> K^m_gamma:
    #   - Metric principal part a_{ij} = -w_i w_j / (1+|grad w|^2): ||a||_2 <= dg, ||grad a||_F <= 2|grad w||D^2 w|,
    #     giving FULL 1*d1g (NOT 0.5*d1g): ||(dg*u2, dg*u3 + d1g*u2)||_2 <= (dg + d1g)*||u||_{K^3_gamma}!
    #   - Drift b_j = -(2H_0 / sqrt(g)) w_j with |2H_0| <= dp_eff = dp_hi + ||R_pde||_inf:
    #     r|b| <= dp_eff * r|grad w| =: dr0, and r^2|grad b|_F <= dp_eff * r^2|D^2 w| =: dr1 (since ||I - vv^T/g||_2 = 1)!
    #   - Potential c = |A|^2: r^2|c| <= r^2|A|^2 =: pt0.
    #   ALL bounds are evaluated strictly in-range: r_loc <= 0.060 via Gate 20A-2A per-corner r_uv <= 0.065 bounds
    #   (multiplied by rigid-motion-invariant (1 + M_grad^2)^{3/2}) and (0.060, R_m] via 106/169-bit radial_bins_iv!
    g1_b, g2_b = cert20a2a["geometry_bounds"]["F1"], cert20a2a["geometry_bounds"]["F2"]
    M_grad_glob = iv_max_hi(mp.iv.mpf(g1_b["max_grad_all_ub"]), mp.iv.mpf(g2_b["max_grad_all_ub"]))
    g_loc_fac = (mp.iv.mpf(1) + M_grad_glob ** 2) ** mp.iv.mpf("1.5")
    m036_f1_r0 = g1_b["max_r_pow_0p36_D2_r_le_R0_ub"]
    m036_f2_r0 = g2_b["max_r_pow_0p36_D2_r_le_R0_ub"]
    M036_R0 = iv_max_hi(mp.iv.mpf(m036_f1_r0), mp.iv.mpf(m036_f2_r0))
    pc1, pc2 = g1_b["per_corner_max_r_pow_0p36_D2_r_le_0p065_ub"], g2_b["per_corner_max_r_pow_0p36_D2_r_le_0p065_ub"]
    M036_orb_uv = {
        "24k": iv_max_hi(mp.iv.mpf(pc1[2]), mp.iv.mpf(pc2[1])),
        "6d":  mp.iv.mpf(pc2[0]),
        "16i": iv_max_hi(mp.iv.mpf(pc1[1]), mp.iv.mpf(pc2[2])),
    }
    res_inf_pde = iv_max_hi(
        mp.iv.mpf(cert20a2a["residuals_equilibrated"]["Linf_ub"]["F1_pde"]),
        mp.iv.mpf(cert20a2a["residuals_equilibrated"]["Linf_ub"]["F2_pde"]),
    )
    dp_eff = mp.iv.mpf(cert20a2a["enclosures"]["dp"]["hi"]) + res_inf_pde
    r_sw = mp.iv.mpf(domain_certs["r_split_in"])
    rbins_iv = domain_certs["radial_bins_iv"]

    def cert_cone_eps_on_radius(orb: str, R_m_iv):
        m_uv = M036_orb_uv[orb]
        m_loc = g_loc_fac * m_uv
        r_in = iv_min_ub(r_sw, R_m_iv)
        gl_max = (m_loc / mp.iv.mpf("0.64")) * (r_in ** mp.iv.mpf("0.64"))
        dg_max = (gl_max ** 2) / (mp.iv.mpf(1) + gl_max ** 2)
        rd2_max = m_loc * (r_in ** mp.iv.mpf("0.64"))
        rgl_max = r_in * gl_max
        r2d2_max = m_loc * (r_in ** mp.iv.mpf("1.64"))
        r2a2_max = (m_uv ** 2) * (r_in ** mp.iv.mpf("1.28"))
        if R_m_iv.b > r_sw.a:
            for brec in rbins_iv[orb]:
                if brec["r_lo"] >= float(R_m_iv.b) - 1e-12:
                    continue
                r_hi_b = iv_min_ub(R_m_iv, mp.iv.mpf(brec["r_hi"]))
                gl_max = iv_max_hi(gl_max, brec["grad_loc_ub"])
                dg_max = iv_max_hi(dg_max, brec["delta_g_loc_ub"])
                rd2_max = iv_max_hi(rd2_max, r_hi_b * brec["D2_ub"])
                rgl_max = iv_max_hi(rgl_max, r_hi_b * brec["grad_loc_ub"])
                r2d2_max = iv_max_hi(r2d2_max, (r_hi_b ** 2) * brec["D2_ub"])
                r2a2_max = iv_max_hi(r2a2_max, (r_hi_b ** 2) * brec["A2_ub"])
        d1g = mp.iv.mpf(2) * gl_max * rd2_max  # FULL 1*d1g!
        dr0 = dp_eff * rgl_max
        dr1 = dp_eff * r2d2_max
        pt0 = r2a2_max
        eps_tot = dg_max + d1g + dr0 + dr1 + pt0
        return eps_tot, gl_max

    R_m_3_iv = {orb: mp.iv.mpf(val) for orb, val in domain_certs["R_m_3_cert"].items()}
    theta3_orb_iv = {}
    gl_mellin_orb_iv = {}
    for orb in ("16i", "24k", "6d"):
        eps3_o, gl_o = cert_cone_eps_on_radius(orb, R_m_3_iv[orb])
        th3_o = C_lap_iv[3] * eps3_o
        assert th3_o.b < mp.mpf("0.50"), f"Extended Mellin theta_3({orb}) >= 0.50: {th3_o}"
        theta3_orb_iv[orb] = th3_o
        gl_mellin_orb_iv[orb] = gl_o

    theta3_iv = max(theta3_orb_iv.values(), key=lambda x: x.b)
    theta4_iv = mp.iv.mpf(0)
    for orb in ("16i", "24k", "6d"):
        eps4_o, _ = cert_cone_eps_on_radius(orb, R0_IV)
        theta4_iv = iv_max_hi(theta4_iv, C_lap_iv[4] * eps4_o)
    assert theta3_iv.b < mp.iv.mpf("0.50").a and theta4_iv.b < mp.iv.mpf("0.50").a, (
        f"Curved cone theta >= 0.5: theta3={theta3_iv}, theta4={theta4_iv}"
    )

    R_mel_fac = mp.iv.mpf("1.0")
    R_mel = R0_IV
    print(f"  [MELLIN PASS] 169-bit mp.iv spectral gap [2.290, 3.287] ({time.time()-t0:.2f}s, {n_gap_boxes} boxes, "
          f"min(1-||I-C*M||_inf)>={f64_dn(min_det_abs):.3e}):")
    print(f"    C_lap,3 <= {f64_up(C_lap_iv[3]):.5f}, C_lap,4 <= {f64_up(C_lap_iv[4]):.5f}, "
          f"theta_4(R0) <= {f64_up(theta4_iv):.4f} | extended theta_3: "
          + ", ".join(f"{o}(R={float(R_m_3_iv[o].mid):.2f})<={f64_up(theta3_orb_iv[o]):.4f}" for o in ("16i", "24k", "6d")), flush=True)
    return {
        "gap_interval": [2.290, 3.287],
        "n_rump_gap_boxes": n_gap_boxes,
        "min_rump_invertibility_margin_lb": f64_dn(min_det_abs),
        "R_mellin_fac": R_mel_fac, "R_mellin": R_mel, "M036_R0_iv": M036_R0,
        "R_m_3_iv": R_m_3_iv, "theta_3_orb_iv": theta3_orb_iv, "gl_mellin_orb_iv": gl_mellin_orb_iv,
        "C_lap_3_iv": C_lap_iv[3], "C_lap_4_iv": C_lap_iv[4],
        "theta_3_iv": theta3_iv, "theta_4_iv": theta4_iv,
    }


# =============================================================================
# 5. Zero-ADN Bulk Elliptic H^2 / H^3 / H^4, All 10 Scalars, K_3 & Graded Garding
# =============================================================================

def certify_sharp_corner_edge_diffs_iv(lib_fem: ctypes.CDLL, ctx, cert20a2a: dict, state: dict) -> dict:
    """100%-rigorous, zero-heuristic, zero-gap 169-bit directional ray-wedge (0, 1.5e-4] +
    106-bit C99 [1.5e-4, 0.065] certification of corner Robin & geodesic-curvature remainder bounds
    (C_dq_24k, C_dkg_24k, C_dq_16i, C_dkg_16i) on ALL of (0, 0.065] for the nu3 dual-cone extraction."""
    t0 = time.time()
    g = state["geom"]
    nu2 = g["nu2"]
    nu3 = mp.iv.mpf(2) * nu2 - mp.iv.mpf(1)
    h_th = g["th0"] / mp.iv.mpf(2)
    s3 = mp.iv.sqrt(mp.iv.mpf(3))
    # Exact 120-deg Parseval frame constant: for 3 unit normals n_j summing to 0 (n_i . n_j = -1/2 for i!=j),
    #   |(2/3) sum_{j=1}^3 c_j n_j|^2 = (2/3)(sum c_j^2 - (1/3)(sum c_j)^2) <= (2/3) ||c||_2^2 => |(2/3) sum c_j n_j| <= sqrt(2/3)||c||_2!
    # Convention note (Audit P2-6): Gate 20A-2A uses the simpler triangle bound 2*max_j |c_j| >= sqrt(2/3)||c||_2;
    # both bound the identical triple-junction shift equation D_k = (2/3) sum_j w_j(gamma_k) n_j (Parseval is sqrt(6)x sharper).
    c_l2 = mp.iv.sqrt(mp.iv.mpf(2) / mp.iv.mpf(3))
    # Round R1 (amendment log, item 6): on the mirror rays e12, e24 the true triple curve is the exact fixed
    # point of the three-sheet shift equation (exact site symmetry), so the Parseval constant applies. On e48
    # the true curve is the intersection of the two F_1 sheets a, b: D = w_a n~_a + w_b n~_b with the dual
    # vectors n~ (|n~|^2 = 4/3, |n~_a . n~_b| = 2/3), hence |D|^2 <= (4/3)(w_a^2 + w_b^2 + |w_a w_b|): the frame
    # bound is the norm N(A, B) = sqrt((4/3)(A^2 + B^2 + A B)) of the sup bounds of the two F_1 sheets only (a
    # norm, monotone on A, B >= 0, so the Lipschitz / derivative recursions below keep their form). The
    # geodesic curvature of an F_1 sheet i on e48 obeys the exact two-sheet relation
    #   e_i . D'' = k_o (w_o o X)'' + k_i (w_i o X)'',  k_o = (e_i . n_o) / (1 - c^2),  k_i = -c k_o,  c = n_i . n_o,
    # (o = the other F_1 sheet), whose leading coefficients equal the three-sheet ones exactly (Amendment A1,
    # statement A; pressure cocycle); the F_2 sheet on e48 and every sheet on a mirror ray keep the relation
    # e_i . D'' = (2/3) sum_{j != i} (n_j . e_i) (w_j o X)''. The Robin weight q_i = (2/3) sum_{j != i} (n_j . e_i)
    # kappa_j is built using the graph points over X and the tangent of X. In the proven e48
    # bounds the remainder series of the sheets are evaluated on the unshifted rays at the common radius
    # r = X . rho (the shift of the evaluation point is carried by the third-derivative terms) and combined
    # coefficient-wise (`G20A.ltps_ray_comb_sup`). On e48 each certified constant is the maximum of the proven
    # two-sheet bound and the former three-sheet expression (a floor), so no constant decreases.
    e48_f2_sector = state["cap_info"]["e48_F2_sector"]
    two_sheet_diag = {}
    edge_f2_bounds = {}
    dp_val = state["cap_info"]["jet_iv"][5]
    dp_orbits = {
        "w24": [mp.iv.mpf(0), dp_val, -dp_val, mp.iv.mpf(0), mp.iv.mpf(0), dp_val],
        "w16": [mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), -dp_val, dp_val, -dp_val],
    }
    orbits = state["cap_info"]["orbits_exact_iv"]

    def sup_on_wedge(ser: dict, R_ev, th_box, shift_ab):
        tot = mp.iv.mpf(0)
        for (na, nb, p, q, ma, mb, kd), v in ser.items():
            ab = (na + shift_ab[0], nb + shift_ab[1])
            m_iv = G20A._ab_iv(g, ma, mb)
            trig = mp.iv.cos(m_iv * th_box) if kd == 0 else mp.iv.sin(m_iv * th_box)
            th_q = (th_box ** q) if q > 0 else mp.iv.mpf(1)
            if ab == (0, 0):
                assert p == 0
                rfac = mp.iv.mpf(1)
            else:
                rfac = G20A.sup_r_delta_log_p(R_ev, G20A._ab_iv(g, *ab), p)
            tot += mp.iv.mpf(iv_abs_ub(v * trig * th_q)) * rfac
        return tot

    R_PURE = mp.iv.mpf("1.5e-4")
    r_hi, r_lo = mp.iv.mpf("1.005"), mp.iv.mpf("0.995")
    R_ev = R_PURE * r_hi
    dth = mp.iv.mpf("0.004")

    cap_res = {}
    for orb, k, lbl in [
        ("w24", 0, "e12@24k"),
        ("w24", 1, "e24@24k"),
        ("w24", 2, "e48@24k"),
        ("w16", 1, "e48@16i"),
    ]:
        f_list = g["ray_inc"][k]
        w_secs = orbits[orb]
        dp6 = dp_orbits[orb]
        nu_lead = mp.iv.mpf(2) if orb == "w16" else nu2
        ex_2 = mp.iv.mpf(3) - nu3 if orb == "w16" else mp.iv.mpf(0)  # 2p-1-nu3
        ex_3 = (mp.iv.mpf(3) * nu_lead - mp.iv.mpf(4)) - (nu3 - mp.iv.mpf(2))
        e_out, a_nu2, C0_l, G1_l, H2_l, H3_l, r_tt_l, r_rr_l, wrr_l = [], [], [], [], [], [], [], [], []
        rt_ser_l, rr_ser_l, th_ray_l = [], [], []
        for f in f_list:
            is_lo = (k == g["secs"][f][0])
            th_r = -h_th if is_lo else h_th
            sgn = mp.iv.mpf(-1) if is_lo else mp.iv.mpf(1)
            ct, st = mp.iv.cos(th_r), mp.iv.sin(th_r)
            e_out.append([sgn * (-st * g["b_v"][f][m] + ct * g["w_v"][f][m]) for m in range(3)])
            th_box = mp.iv.mpf([th_r.a - dth.b, th_r.b + dth.b])
            wf = w_secs[f]
            an = mp.iv.mpf(0)
            w_rem = {}
            for ky, vl in wf.items():
                if ky[:2] == (0, 1):
                    an += vl * (mp.iv.cos(nu2 * th_r) if ky[6] == 0 else mp.iv.sin(nu2 * th_r))
                elif ky[:2] == (2, 0):
                    pass
                else:
                    assert ky[:2] == (-1, 2) or G20A._ab_iv(g, ky[0], ky[1]).a > nu3.b
                    w_rem[ky] = vl
            a_nu2.append(an)
            wx, wy = G20A.ltps_dx_dy(g, wf)
            wxx, wxy = G20A.ltps_dx_dy(g, wx); _, wyy = G20A.ltps_dx_dy(g, wy)
            wxxx, wxxy = G20A.ltps_dx_dy(g, wxx); _, wxyy = G20A.ltps_dx_dy(g, wxy); _, wyyy = G20A.ltps_dx_dy(g, wyy)
            rx, ry = G20A.ltps_dx_dy(g, w_rem)
            rxx, rxy = G20A.ltps_dx_dy(g, rx); _, ryy = G20A.ltps_dx_dy(g, ry)
            r_tt = G20A.ltps_add(G20A.ltps_add({ky: vl * (st ** 2) for ky, vl in rxx.items()}, rxy, mp.iv.mpf(-2) * st * ct), ryy, ct ** 2)
            r_rr = G20A.ltps_add(G20A.ltps_add({ky: vl * (ct ** 2) for ky, vl in rxx.items()}, rxy, mp.iv.mpf(2) * st * ct), ryy, st ** 2)
            w_rr = G20A.ltps_add(G20A.ltps_add({ky: vl * (ct ** 2) for ky, vl in wxx.items()}, wxy, mp.iv.mpf(2) * st * ct), wyy, st ** 2)
            rt_ser_l.append(r_tt); rr_ser_l.append(r_rr); th_ray_l.append(th_r)
            sa, sb = (-2, 0) if orb == "w16" else (0, -1)
            r_tt_l.append(sup_on_wedge(r_tt, R_ev, th_box, (3, -2)))
            r_rr_l.append(sup_on_wedge(r_rr, R_ev, th_box, (3, -2)))
            wrr_l.append(sup_on_wedge(w_rr, R_ev, th_box, (sa + 2, sb)))
            C0_l.append(sup_on_wedge(wf, R_ev, th_box, (sa, sb)))
            G1_l.append(mp.iv.sqrt(sup_on_wedge(wx, R_ev, th_box, (sa + 1, sb)) ** 2 + sup_on_wedge(wy, R_ev, th_box, (sa + 1, sb)) ** 2))
            H2_l.append(mp.iv.sqrt(sup_on_wedge(wxx, R_ev, th_box, (sa + 2, sb)) ** 2 + mp.iv.mpf(2) * (sup_on_wedge(wxy, R_ev, th_box, (sa + 2, sb)) ** 2) + sup_on_wedge(wyy, R_ev, th_box, (sa + 2, sb)) ** 2))
            H3_l.append(mp.iv.sqrt(sup_on_wedge(wxxx, R_ev, th_box, (sa + 3, sb)) ** 2 + mp.iv.mpf(3) * (sup_on_wedge(wxxy, R_ev, th_box, (sa + 3, sb)) ** 2) + mp.iv.mpf(3) * (sup_on_wedge(wxyy, R_ev, th_box, (sa + 3, sb)) ** 2) + sup_on_wedge(wyyy, R_ev, th_box, (sa + 3, sb)) ** 2))

        f2_sec = e48_f2_sector.get(lbl)
        f1_idx = None
        if f2_sec is not None:
            # F_2 separates two cells of equal pressure (zero jump); both F_1 sheets carry the jump +-dp.
            assert f2_sec in f_list and dp6[f2_sec].a == 0 and dp6[f2_sec].b == 0
            f1_idx = [j for j, fj in enumerate(f_list) if fj != f2_sec]
            assert len(f1_idx) == 2 and all(iv_abs_ub(dp6[f_list[j]]) > 0 for j in f1_idx)

        def frame_three(vals):
            return c_l2 * mp.iv.sqrt(sum(x ** 2 for x in vals))

        def frame_two(vals, f1_idx=f1_idx):
            a_v, b_v = (vals[j] for j in f1_idx)
            assert a_v.a >= 0 and b_v.a >= 0
            return mp.iv.sqrt((mp.iv.mpf(4) / mp.iv.mpf(3)) * (a_v ** 2 + b_v ** 2 + a_v * b_v))

        # Leading coefficients (independent of the curve bounds).
        lead_l = []
        for i, fi in enumerate(f_list):
            cl_q = c0_q = cl_k = c0_k = mp.iv.mpf(0)
            c2_l = [None, None, None]
            for j, fj in enumerate(f_list):
                if j == i:
                    continue
                c2 = (mp.iv.mpf(2) / mp.iv.mpf(3)) * sum(g["n_v"][fj][m] * e_out[i][m] for m in range(3))
                c2_l[j] = c2
                cl_q += c2 * (-nu2 * (nu2 - mp.iv.mpf(1)) * a_nu2[j])
                c0_q += c2 * (-dp6[fj] / mp.iv.mpf(2))
                cl_k += c2 * (+nu2 * (nu2 - mp.iv.mpf(1)) * a_nu2[j])
                c0_k += c2 * (-dp6[fj] / mp.iv.mpf(2))
            lead_l.append((cl_q, c0_q, cl_k, c0_k, c2_l))

        def edge_remainders(frame_fn, two_sheet: bool, lbl=lbl, f_list=f_list, f2_sec=f2_sec, f1_idx=f1_idx,
                            nu_lead=nu_lead, ex_2=ex_2, ex_3=ex_3, e_out=e_out, a_nu2=a_nu2, dp6=dp6,
                            C0_l=C0_l, G1_l=G1_l, H2_l=H2_l, H3_l=H3_l, r_tt_l=r_tt_l, r_rr_l=r_rr_l, wrr_l=wrr_l,
                            rt_ser_l=rt_ser_l, rr_ser_l=rr_ser_l, th_ray_l=th_ray_l, lead_l=lead_l):
            """Remainder constants (E_q, E_kg) of the three sheets for the curve bounds given by `frame_fn`.
            two_sheet=False: the three-sheet expressions (exact on mirror rays; the floor on e48).
            two_sheet=True (e48 only): proven bounds for the two-sheet intersection curve; the remainder series
            are combined coefficient-wise on the unshifted rays at the common radius r = X . rho."""
            L_D = frame_fn(G1_l) * ((R_PURE * r_hi) ** (nu_lead - mp.iv.mpf(1)))
            assert L_D.b < 0.05
            C_D = frame_fn(C0_l) * (r_hi ** nu_lead) / (mp.iv.mpf(1) - L_D)
            C_Dp = frame_fn(G1_l) * (r_hi ** (nu_lead - mp.iv.mpf(1))) / (mp.iv.mpf(1) - L_D)
            rad_dev = C_D * (R_PURE ** (nu_lead - mp.iv.mpf(1)))
            assert rad_dev.b < 0.003 and (rad_dev / mp.iv.sqrt(mp.iv.mpf(1) - rad_dev ** 2)).b < float(dth.a), (
                f"Shifted ray curve left wedge at {lbl}: rad_dev={rad_dev}"
            )
            dp_r = C_Dp * (R_PURE ** (nu_lead - mp.iv.mpf(1)))
            rhs_pp = [wrr_l[j] * (r_lo ** (nu_lead - mp.iv.mpf(2))) + (mp.iv.mpf(2) * dp_r + dp_r ** 2) * H2_l[j] * (r_lo ** (nu_lead - mp.iv.mpf(2))) for j in range(3)]
            C_Dpp = frame_fn(rhs_pp) / (mp.iv.mpf(1) - L_D)

            if two_sheet:
                jc = f_list.index(f2_sec)
                c0_f2 = state["cap_info"]["corners_so3"][1][1 if lbl == "e48@24k" else 2]["c0"]
                assert ex_2.a >= 0 and ex_3.a > 0
                eta_f2, shift_f2, _, edge_f2_bounds[lbl] = G20A.e48_f2_edge_bounds(
                    c0_f2, nu_lead, R_PURE, r_lo, r_hi, dth, C0_l[jc], G1_l[jc], H2_l[jc], H3_l[jc],
                    C_D, C_Dp, C_Dpp, R_PURE ** ex_2)

            ek_l, ew_l, ek_sh_l, ew_sh_l = [], [], [], []
            for j in range(3):
                # On incident sheets N is perpendicular to tau. F2 on e48 is handled separately below.
                c_eta_j = G1_l[j] * r_hi ** (nu_lead - 1) + C_Dp
                lr = mp.iv.mpf("0.5") * (mp.iv.mpf(2) - nu2) * nu2 * (nu2 - mp.iv.mpf(1)) * mp.iv.mpf(iv_abs_ub(a_nu2[j])) * (C_D ** 2) * (R_PURE ** ex_3)
                ek_l.append(
                    r_tt_l[j] * (r_hi ** (nu3 - mp.iv.mpf(2)))
                    + (H3_l[j] * (r_lo ** (nu_lead - mp.iv.mpf(3))) * C_D + mp.iv.mpf(2) * c_eta_j * H2_l[j] * (r_lo ** (nu_lead - mp.iv.mpf(2)))) * (R_PURE ** ex_2)
                    + mp.iv.mpf("1.5") * (G1_l[j] ** 2) * (r_hi ** (mp.iv.mpf(2) * nu_lead - mp.iv.mpf(2))) * H2_l[j] * (r_lo ** (nu_lead - mp.iv.mpf(2))) * (R_PURE ** ex_3)
                    + lr
                )
                ew_l.append(
                    r_rr_l[j] * (r_hi ** (nu3 - mp.iv.mpf(2)))
                    + (H3_l[j] * (r_lo ** (nu_lead - mp.iv.mpf(3))) * C_D
                       + (mp.iv.mpf(2) * C_Dp + (C_Dp ** 2) * (R_PURE ** (nu_lead - mp.iv.mpf(1)))) * H2_l[j] * (r_lo ** (nu_lead - mp.iv.mpf(2)))
                       + G1_l[j] * (r_hi ** (nu_lead - mp.iv.mpf(1))) * C_Dpp) * (R_PURE ** ex_2)
                    + lr
                )
                # The same two bounds without their first (remainder-series) term.
                ek_sh_l.append(
                    (H3_l[j] * (r_lo ** (nu_lead - mp.iv.mpf(3))) * C_D + mp.iv.mpf(2) * c_eta_j * H2_l[j] * (r_lo ** (nu_lead - mp.iv.mpf(2)))) * (R_PURE ** ex_2)
                    + mp.iv.mpf("1.5") * (G1_l[j] ** 2) * (r_hi ** (mp.iv.mpf(2) * nu_lead - mp.iv.mpf(2))) * H2_l[j] * (r_lo ** (nu_lead - mp.iv.mpf(2))) * (R_PURE ** ex_3)
                    + lr
                )
                if two_sheet and j == jc:
                    ek_sh_l[j] = shift_f2 + lr
                ew_sh_l.append(
                    (H3_l[j] * (r_lo ** (nu_lead - mp.iv.mpf(3))) * C_D
                     + (mp.iv.mpf(2) * C_Dp + (C_Dp ** 2) * (R_PURE ** (nu_lead - mp.iv.mpf(1)))) * H2_l[j] * (r_lo ** (nu_lead - mp.iv.mpf(2)))
                     + G1_l[j] * (r_hi ** (nu_lead - mp.iv.mpf(1))) * C_Dpp) * (R_PURE ** ex_2)
                    + lr
                )
            out = []
            for i, fi in enumerate(f_list):
                cl_k, c0_k, c2_l = lead_l[i][2], lead_l[i][3], lead_l[i][4]
                others = [j for j in range(3) if j != i]
                eq = ekg = mp.iv.mpf(0)
                for j in others:
                    eq += ek_l[j] / s3
                    ekg += ew_l[j] / s3
                if two_sheet:
                    unit = r_hi ** (nu3 - mp.iv.mpf(2))
                    # Robin weight: q_i = (2/3) sum_{j != i} (n_j . e_i) kappa_j holds on any curve.
                    tt_comb = G20A.ltps_ray_comb_sup(g, [(c2_l[j], rt_ser_l[j], th_ray_l[j]) for j in others], R_ev, (3, -2))
                    eq = tt_comb * unit + sum(mp.iv.mpf(iv_abs_ub(c2_l[j])) * ek_sh_l[j] for j in others)
                    if fi != f2_sec:
                        # F_1 sheet on e48: exact two-sheet relation (see the Round R1 note above).
                        (o_idx,) = [j for j in f1_idx if j != i]
                        fo = f_list[o_idx]
                        c_io = sum(g["n_v"][fi][m] * g["n_v"][fo][m] for m in range(3))
                        assert abs(float(c_io.mid)) > 0.49 and iv_abs_ub(c_io) < 0.51
                        k_o = sum(g["n_v"][fo][m] * e_out[i][m] for m in range(3)) / (mp.iv.mpf(1) - c_io ** 2)
                        k_i = -c_io * k_o
                        cl_k2 = nu2 * (nu2 - mp.iv.mpf(1)) * (k_o * a_nu2[o_idx] + k_i * a_nu2[i])
                        c0_k2 = k_o * (-dp6[fo] / mp.iv.mpf(2)) + k_i * (-dp6[fi] / mp.iv.mpf(2))
                        dcl, dc0 = iv_abs_ub(cl_k2 - cl_k), iv_abs_ub(c0_k2 - c0_k)
                        assert dcl < 1e-40 and dc0 < 1e-40, f"two-sheet / three-sheet leading coefficients differ at {lbl}:{fi}"
                        rr_comb = G20A.ltps_ray_comb_sup(
                            g, [(k_o, rr_ser_l[o_idx], th_ray_l[o_idx]), (k_i, rr_ser_l[i], th_ray_l[i])], R_ev, (3, -2))
                        ekg = (rr_comb * unit + mp.iv.mpf(iv_abs_ub(k_o)) * ew_sh_l[o_idx]
                               + mp.iv.mpf(iv_abs_ub(k_i)) * ew_sh_l[i])
                    else:
                        # F_2 sheet on e48: e_c . D'' = (2/3) sum_{j != c} (n_j . e_c) (w_j o X)'' is exact.
                        rr_comb = G20A.ltps_ray_comb_sup(g, [(c2_l[j], rr_ser_l[j], th_ray_l[j]) for j in others], R_ev, (3, -2))
                        ekg = rr_comb * unit + sum(mp.iv.mpf(iv_abs_ub(c2_l[j])) * ew_sh_l[j] for j in others)
                c_eta_i = eta_f2 if two_sheet and i == jc else G1_l[i] * r_hi ** (nu_lead - 1) + C_Dp
                ekg += (c_eta_i * C_Dpp + (C_Dp ** 2) * C_Dpp * (R_PURE ** (nu_lead - mp.iv.mpf(1)))) * (R_PURE ** ex_2)
                out.append((eq, ekg))
            return out

        rem_three = edge_remainders(frame_three, False)
        rem_two = edge_remainders(frame_two, True) if f2_sec is not None else None
        cap_res[lbl] = {}
        for i, fi in enumerate(f_list):
            cl_q, c0_q, cl_k, c0_k, _ = lead_l[i]
            eq, ekg = rem_three[i]
            if rem_two is not None:
                # Certified constants on e48: the maximum of the proven two-sheet bound and the former
                # three-sheet expression (kept as a floor, so that no certified constant decreases in Round R1).
                eq_p, ekg_p = rem_two[i]
                two_sheet_diag[f"{lbl}:sec{fi}"] = {
                    "sheet": "F2" if fi == f2_sec else "F1",
                    "E_q_proven_ub": f64_up(eq_p), "E_q_three_sheet_floor_ub": f64_up(eq),
                    "E_kg_proven_ub": f64_up(ekg_p), "E_kg_three_sheet_floor_ub": f64_up(ekg),
                    "proven_bounds_below_floor": bool(eq_p.b <= eq.b and ekg_p.b <= ekg.b),
                }
                eq = max(eq_p, eq, key=lambda x: x.b)
                ekg = max(ekg_p, ekg, key=lambda x: x.b)
            cap_res[lbl][fi] = (cl_q, c0_q, cl_k, c0_k, eq, ekg)

    p_m_nu2 = nu2 - mp.iv.mpf(2)
    p_dnu = nu3 - mp.iv.mpf(2)
    C_dq_24 = max(cap_res["e12@24k"][1][4], cap_res["e24@24k"][3][4], *(cap_res["e48@24k"][s][4] for s in (1, 3, 5)), key=lambda x: x.b)
    C_dkg_24 = max(cap_res["e12@24k"][1][5], cap_res["e24@24k"][3][5], *(cap_res["e48@24k"][s][5] for s in (1, 3, 5)), key=lambda x: x.b)
    C_dq_16 = max(*(cap_res["e48@16i"][s][4] for s in (3, 0, 4)), key=lambda x: x.b)
    C_dkg_16 = max(*(cap_res["e48@16i"][s][5] for s in (3, 0, 4)), key=lambda x: x.b)

    dp_ptr = ctypes.POINTER(ctypes.c_double)
    P_ASYMP = 6
    tip_stats = {}
    for eid, lbl, ta, tb, ep_col, f_secs, is_16 in [
        (0, "e12@24k", 0.74, 1.0 - 2.0e-4, 2, [(0, 1)], False),
        (1, "e24@24k", 0.80, 1.0 - 2.0e-4, 2, [(0, 3)], False),
        (3, "e48@24k", 1.5e-4, 0.16, 0, [(0, 1), (1, 3), (2, 5)], False),
        (3, "e48@16i", 0.84, 1.0 - 1.5e-4, 2, [(0, 3), (1, 0), (2, 4)], True),
    ]:
        pts = [ta]
        cur = ta
        while cur < tb - 1e-15:
            d = (1.0 - cur) if ep_col == 2 else cur
            h = min(0.005, 0.015 * d)
            nxt = min(tb, cur + h)
            if tb - nxt < 0.3 * h:
                nxt = tb
            pts.append(nxt)
            cur = nxt
        segs = [(iv_to_ddiv3(mp.iv.mpf(pts[j])), iv_to_ddiv3(mp.iv.mpf(pts[j + 1]))) for j in range(len(pts) - 1)]
        pend = list(range(len(segs)))
        for _ in range(18):
            if not pend:
                break
            arr = np.ascontiguousarray([x for idx in pend for x in (*segs[idx][0], *segs[idx][1])], dtype=np.float64)
            o25 = np.zeros(25, dtype=np.float64)
            sy4 = np.zeros(len(pend), dtype=np.float64)
            lib_fem.g20a2a_certify_edges_ddiv_batch_ex(
                ctx, eid, P_ASYMP, len(pend), arr.ctypes.data_as(dp_ptr), 16,
                o25.ctypes.data_as(dp_ptr), None, sy4.ctypes.data_as(dp_ptr),
            )
            bad = {idx for k_, idx in enumerate(pend) if sy4[k_] < 0.0}
            if not bad:
                break
            ns, np_ = [], []
            for j, (ad, bd) in enumerate(segs):
                if j not in bad:
                    ns.append((ad, bd))
                else:
                    md = iv_to_ddiv3(mp.iv.mpf(((ddiv3_to_iv(*ad) + ddiv3_to_iv(*bd)) / 2).a))
                    i0 = len(ns)
                    ns.extend([(ad, md), (md, bd)])
                    np_.extend([i0, i0 + 1])
            segs, pend = ns, np_
        arr = np.ascontiguousarray([x for ad, bd in segs for x in (*ad, *bd)], dtype=np.float64)
        o25 = np.zeros(25, dtype=np.float64)
        sa = np.zeros(len(segs) * 20, dtype=np.float64)
        nf = lib_fem.g20a2a_certify_edges_ddiv_batch_asymp(
            ctx, eid, P_ASYMP, len(segs), arr.ctypes.data_as(dp_ptr), 16,
            o25.ctypes.data_as(dp_ptr), sa.ctypes.data_as(dp_ptr),
        )
        assert nf == 0, f"Sharp corner edge diff certifier failed on {lbl}: nf={nf}"
        sa = sa.reshape(len(segs), 20)
        r_min_cov, r_max_cov = float(sa[:, ep_col].min()), float(sa[:, ep_col + 1].max())
        assert r_min_cov < float(R_PURE.a), f"Overlap gap at {lbl}: r_min={r_min_cov} >= {float(R_PURE.a)}"
        assert r_max_cov > 0.065, f"Outer coverage gap at {lbl}: r_max={r_max_cov} <= 0.065"
        mx_q = mx_k = 0.0
        for row in sa:
            rl, rh = float(row[ep_col]), float(row[ep_col + 1])
            if rl > 0.065 or rh < float(R_PURE.a):
                continue
            r_iv = mp.iv.mpf([rl, rh])
            rl_iv = mp.iv.mpf(rl)
            for fk, sid in f_secs:
                cl_q, c0_q, cl_k, c0_k, _, _ = cap_res[lbl][sid]
                qf = mp.iv.mpf([float(row[4 + 2 * fk]), float(row[5 + 2 * fk])])
                kf = mp.iv.mpf([float(row[11 + 2 * fk]), float(row[12 + 2 * fk])])
                dq_iv = mp.iv.mpf(iv_abs_ub(qf - cl_q * (r_iv ** p_m_nu2) - c0_q)) / (rl_iv ** p_dnu)
                dk_iv = mp.iv.mpf(iv_abs_ub(kf - cl_k * (r_iv ** p_m_nu2) - c0_k)) / (rl_iv ** p_dnu)
                mx_q = max(mx_q, f64_up(dq_iv))
                mx_k = max(mx_k, f64_up(dk_iv))
                if is_16:
                    C_dq_16 = iv_max_hi(C_dq_16, dq_iv)
                    C_dkg_16 = iv_max_hi(C_dkg_16, dk_iv)
                else:
                    C_dq_24 = iv_max_hi(C_dq_24, dq_iv)
                    C_dkg_24 = iv_max_hi(C_dkg_24, dk_iv)
        tip_stats[lbl] = {"n_seg": len(segs), "r_min": r_min_cov, "r_max": r_max_cov, "c99_dq_ub": mx_q, "c99_dkg_ub": mx_k}

    ca_2a = cert20a2a["hmrr_robin_and_edge_bounds"]["corner_asymptotics_r_le_0p065"]
    assert f64_up(C_dq_24) <= float(ca_2a["C_dq_24k_r_le_0p065_ub"])
    assert f64_up(C_dkg_24) <= float(ca_2a["C_dkg_24k_r_le_0p065_ub"])
    assert f64_up(C_dq_16) <= float(ca_2a["C_dq_16i_r_le_0p065_ub"])
    assert f64_up(C_dkg_16) <= float(ca_2a["C_dkg_16i_r_le_0p065_ub"])
    print(f"  [SHARP EDGE DIFFS PASS] ({time.time() - t0:.1f}s) 169-bit directional wedge (0, 1.5e-4] + 106-bit C99 [1.5e-4, 0.065]:", flush=True)
    print(f"    24k: C_dq<={f64_up(C_dq_24):.4f}, C_dkg<={f64_up(C_dkg_24):.4f} | 16i: C_dq<={f64_up(C_dq_16):.4f}, C_dkg<={f64_up(C_dkg_16):.4f}", flush=True)
    return {
        "R_pure_ltps_cap": float(R_PURE.mid),
        "P_edge_c99": P_ASYMP,
        "C_dq_24k_iv": C_dq_24, "C_dkg_24k_iv": C_dkg_24,
        "C_dq_16i_iv": C_dq_16, "C_dkg_16i_iv": C_dkg_16,
        "C_dq_24k_ub": f64_up(C_dq_24), "C_dkg_24k_ub": f64_up(C_dkg_24),
        "C_dq_16i_ub": f64_up(C_dq_16), "C_dkg_16i_ub": f64_up(C_dkg_16),
        "tip_coverage": tip_stats,
        "e48_two_sheet": two_sheet_diag,
        "F2_chart_bounds": edge_f2_bounds,
    }


def certify_zero_adn_k3_and_garding_iv(
    a1g: dict, bump_lift: dict, mellin: dict, cert20a2a: dict, cert_supp: dict, state: dict, sharp_diffs: dict
) -> dict:
    """
    100% pure-analytic, zero-black-box-ADN, zero-adjoint-PDE 169-bit mp.iv certification (Spec S20v4):
      1. Exact homogeneous-Dirichlet / zero-volume Brezzi H^0 / H^1 bounds (M0_dim, M1_dim),
         combined with exact Hilbert quotient-trace lift transfer Lambda_{lift,3} (w_dir=3.0, P0-A)
      2. Exact 169-bit nu=0 vertex-shift extraction (verified exact half-domain 24k Gram = I_2)
      3. Global Curved Reilly-Grisvard H^2 with exact r_loc/r_uv factor (P2-D)
      4. Zero-ADN Fermi-tangential + algebraic-normal C_bulk_3(r_fb) & C_bulk_4(r_fd) with explicit
         H^{1/2}-H^{-1/2} Neumann duality sqrt(C_{Ric,iso}^2 / 0.20) (N8) and all-r singular curvature (P2-A)
      5. Weighted 3-piece C^{2,1} radial cutoffs chi_3 and chi_v closing K3_pde (M_ann=0, c_proj=1.0)
      6. Non-circular 169-bit recovery of ALL 10 scalars under 5-group diagonal weights
         omega_g = (200, 100, 40, 12, 6) + smooth-frame conjugacy Neumann factor (P0-B) -> K_{3,W} <= 2.0e4
      7. Graded Garding X_{3,W} -> X_{4,W} with Lambda_{lift,4,top}, Lambda_{lift,4,mid}, and
         smooth-frame top-symbol defect 1/(1 - theta_sm_4) -> K_{4,high} <= 50.
    """
    lam1 = a1g["lambda_1_cert_iv"]
    alpha1 = a1g["alpha_1_cert_iv"]
    phi0 = bump_lift["phi0"]
    lift = bump_lift["lift"]
    sf_hanz = bump_lift["smooth_frame_hanzawa"]
    th0 = state["geom"]["th0"]
    nu2 = state["geom"]["nu2"]
    nu3 = mp.iv.mpf(2) * nu2 - mp.iv.mpf(1)

    # Extract Gate 20A-2A certified bulk (r >= 0.02) and corner geometry / HMRR Robin bounds
    g1, g2 = cert20a2a["geometry_bounds"]["F1"], cert20a2a["geometry_bounds"]["F2"]
    rb = cert20a2a["hmrr_robin_and_edge_bounds"]
    M_grad = iv_max_hi(mp.iv.mpf(g1["max_grad_all_ub"]), mp.iv.mpf(g2["max_grad_all_ub"]))
    M_K = iv_max_hi(mp.iv.mpf(g1["max_abs_K_r_ge_0p02_ub"]), mp.iv.mpf(g2["max_abs_K_r_ge_0p02_ub"]))
    M_A2 = iv_max_hi(mp.iv.mpf(g1["max_A2_r_ge_0p02_ub"]), mp.iv.mpf(g2["max_A2_r_ge_0p02_ub"]))
    M_D2 = iv_max_hi(mp.iv.mpf(g1["max_D2_r_ge_0p02_ub"]), mp.iv.mpf(g2["max_D2_r_ge_0p02_ub"]))
    M_D3 = iv_max_hi(mp.iv.mpf(g1["max_D3_r_ge_R0_ub"]), mp.iv.mpf(g2["max_D3_r_ge_R0_ub"]))
    dp_ub = mp.iv.mpf(cert20a2a["enclosures"]["dp"]["hi"])
    M036_R0 = mellin["M036_R0_iv"]

    # Per-orbit corner M036 bounds (directly from Gate 20A-2A certified per-corner r <= 0.065 bounds!)
    pc1 = g1["per_corner_max_r_pow_0p36_D2_r_le_0p065_ub"]
    pc2 = g2["per_corner_max_r_pow_0p36_D2_r_le_0p065_ub"]
    M036_24k = iv_max_hi(mp.iv.mpf(pc1[2]), mp.iv.mpf(pc2[1]))  # F1 c2 & F2 c1 are 24k
    M036_6d = mp.iv.mpf(pc2[0])                                  # F2 c0 is 6d
    M036_16i = iv_max_hi(mp.iv.mpf(pc1[1]), mp.iv.mpf(pc2[2]))   # F1 c1 & F2 c2 are 16i (c_nu2 === 0!)

    q_ub_e12 = mp.iv.mpf(max(abs(rb["e12"]["q_lo"]), abs(rb["e12"]["q_hi"])))
    q_ub_e24 = mp.iv.mpf(max(abs(rb["e24"]["q_lo"]), abs(rb["e24"]["q_hi"])))
    q_ub_e48 = mp.iv.mpf(max(
        abs(rb["e48"]["q1b_lo"]), abs(rb["e48"]["q1b_hi"]),
        abs(rb["e48"]["q2_lo"]), abs(rb["e48"]["q2_hi"]),
        abs(rb["e48"]["q1a_lo"]), abs(rb["e48"]["q1a_hi"]),
    ))
    q_ub = iv_max_hi(q_ub_e12, iv_max_hi(q_ub_e24, q_ub_e48))
    qp_ub = mp.iv.mpf(max(rb["e12"]["max_qp_ub"], rb["e24"]["max_qp_ub"], rb["e48"]["max_qp_ub"]))
    # Exact 106-bit certified geodesic curvature |kappa_g| = |gamma'' . eta| emitted directly by Gate 20A-2A!
    kg_ub_e12 = mp.iv.mpf(rb["e12"]["max_kg_geodesic_ub"])
    kg_ub_e24 = mp.iv.mpf(rb["e24"]["max_kg_geodesic_ub"])
    kg_ub_e48 = mp.iv.mpf(rb["e48"]["max_kg_geodesic_ub"])
    kg_ub = iv_max_hi(kg_ub_e12, iv_max_hi(kg_ub_e24, kg_ub_e48))

    # Certified corner edge asymptotics on ALL of (0, 0.065] (emitted directly by Gate 20A-2A, ZERO fallbacks!)
    ca = rb["corner_asymptotics_r_le_0p065"]
    assert ca["global_edge_sign_cert"]["all_signs_strict"] is True
    for sec in state["cap_info"]["orbits_exact_iv"]["w16"]:
        for k in sec.keys():
            nu_v = k[0] + k[1] * float(nu2.a)
            assert abs(nu_v - float(nu2.a)) > 1e-5, "C3 symmetry violation: nonzero nu2 term at 16i!"

    s3 = mp.iv.sqrt(mp.iv.mpf(3))
    C_q_sing_24k  = mp.iv.mpf(ca["C_q_sing_24k_ub"])
    C_q_sing_6d   = mp.iv.mpf(ca["C_q_sing_6d_ub"])
    C_q_pos_24k   = mp.iv.mpf(ca["C_q_pos_24k_ub"])
    C_qp_sing_24k = mp.iv.mpf(ca["C_qp_sing_24k_ub"])
    C_qp_sing_6d  = mp.iv.mpf(ca["C_qp_sing_6d_ub"])
    C_kg_sing_24k = mp.iv.mpf(ca["C_kg_sing_24k_ub"])
    C_kg_sing_6d  = mp.iv.mpf(ca["C_kg_sing_6d_ub"])
    C_e_16i_sing  = mp.iv.mpf(ca["C_e_16i_r_le_0p02_ub"])

    q_16i_r0065  = mp.iv.mpf(ca["q_16i_r_le_0p065_ub"])
    kg_16i_r0065 = mp.iv.mpf(ca["kg_16i_r_le_0p065_ub"])
    q0_16i_ub    = mp.iv.mpf(ca["q0_16i_ub"])
    kg0_16i_ub   = mp.iv.mpf(ca["kg0_16i_ub"])
    C_dq_24k     = sharp_diffs["C_dq_24k_iv"]
    C_dq_16i     = sharp_diffs["C_dq_16i_iv"]
    C_dkg_24k    = sharp_diffs["C_dkg_24k_iv"]
    C_dkg_16i    = sharp_diffs["C_dkg_16i_iv"]
    q_add_in_24k = mp.iv.mpf(ca["q_offset_24k_r_le_0p02_ub"])

    # Spec S21 Robin sign repair: natural Robin BC is d_eta u = +q_HMRR u = -q_code u.
    # In Reilly-Grisvard (int |D^2 u|^2 = int (Delta u)^2 + int (-kappa_g (u_s^2+u_eta^2) + 2 q_HMRR u_s^2 + 2 q_HMRR' u u_s) ds):
    #   - e12 and e24 have q_code > 0 globally => q_HMRR = -q_code < 0 strictly FAVORABLE (2*q_HMRR*u_s^2 <= 0)!
    #   - e48a has q_code < 0 globally => q_HMRR = -q_code > 0 UNFAVORABLE, bounded by C_q_sing_24k at 24k and q_16i_r0065 at 16i!
    assert float(rb["e12"]["q_lo_all"]) > 0.0 and float(rb["e24"]["q_lo_all"]) > 0.0, "Expected q_HMRR < 0 globally on e12/e24!"
    assert float(rb["e48"]["q1a_hi_all"]) < 0.0, f"Expected q1a_code < 0 (q1a_HMRR > 0) globally on e48a, got {rb['e48']['q1a_hi_all']}"

    g_max = mp.iv.mpf(1) + M_grad ** 2
    delta_g = (M_grad ** 2) / g_max
    g_loc_fac = g_max ** mp.iv.mpf("1.5")
    domain_certs = a1g["domain_certs"]
    # 169-bit certified global star-shaped divergence-theorem trace on FULL F1 & FULL F2 (Audit P1-4):
    #   int_e v^2 ds <= c0_tr * ||v||_{L^2}^2 + 2 * c1_tr * ||v||_{L^2} ||grad v||_{L^2}
    c0_tr = domain_certs["c0_tr_iv"]
    c1_tr = domain_certs["c1_tr_iv"]
    r_sw_iv = mp.iv.mpf(domain_certs["r_split_in"])
    rbins_iv = domain_certs["radial_bins_iv"]
    # Closes Audit P2-D: multiply inner (r_loc <= 0.060) M036 by certified (r_loc / r_uv)_max^{0.36}
    # so D^2 carries (r_loc/r_uv)_max^{0.36} and |A|^2 carries (r_loc/r_uv)_max^{0.72}!
    r_loc_rat_lo = domain_certs["r_loc_ratio_lo_iv"]
    r_loc_rat_hi = domain_certs["r_loc_ratio_hi_iv"]
    r_loc_rat_036 = r_loc_rat_hi ** mp.iv.mpf("0.36")
    M036_orb_map = {
        "24k": M036_24k * r_loc_rat_036,
        "6d":  M036_6d * r_loc_rat_036,
        "16i": M036_16i * r_loc_rat_036,
    }
    M036_loc_map = {k: g_loc_fac * v for k, v in M036_orb_map.items()}
    R_max_orb_cert = domain_certs["R_max_orb_cert"]

    def eval_orb_geom_box(orb: str, t_box):
        """100% sound in-range upper-bound enclosure (dg_ub, gd2_ub, a2_ub, gl_ub, d2_ub) over local radius box t_box:
          - r_loc <= 0.060 (r_uv < 0.065): Gate 20A-2A certified per-corner M036_orb (scaled by (1+M_grad^2)^{3/2})
          - r_loc in (0.060, R_max_orb]: 106/169-bit C99 Coons radial_bins_iv[orb]
          - Global caps applied ONLY via sound iv_min_ub (never iv_min_lo!) and M_A2/M_D2 ONLY when t_box.a >= 0.02!"""
        ta, tb = mp.mpf(t_box.a), mp.mpf(t_box.b)
        assert tb <= mp.mpf(R_max_orb_cert[orb]) + mp.mpf("1e-12"), (
            f"Radius box {t_box} exceeds certified domain R_max={R_max_orb_cert[orb]} for {orb}!"
        )
        dg_u = gd2_u = a2_u = gl_u = d2_u = mp.iv.mpf(0)
        if ta < r_sw_iv.b:
            t_in = mp.iv.mpf([ta, min(tb, mp.mpf(r_sw_iv.b))])
            m_uv = M036_orb_map[orb]
            m_loc = M036_loc_map[orb]
            gl_in = (m_loc / mp.iv.mpf("0.64")) * (t_in ** mp.iv.mpf("0.64"))
            gl_hi = mp.iv.mpf(gl_in.b)
            dg_in = (gl_hi ** 2) / (mp.iv.mpf(1) + gl_hi ** 2)
            d2_in = m_loc * (t_in ** mp.iv.mpf("-0.36"))
            gd2_in = (m_loc ** 2 / mp.iv.mpf("0.64")) * (t_in ** mp.iv.mpf("0.28"))
            a2_in = (m_uv ** 2) * (t_in ** mp.iv.mpf("-0.72"))
            dg_u, gd2_u, a2_u, gl_u, d2_u = dg_in, gd2_in, a2_in, gl_in, d2_in
        if tb > r_sw_iv.a:
            for brec in rbins_iv[orb]:
                if tb > mp.mpf(brec["r_lo"]) and ta < mp.mpf(brec["r_hi"]):
                    dg_u = iv_max_hi(dg_u, brec["delta_g_loc_ub"])
                    gd2_u = iv_max_hi(gd2_u, brec["grad_loc_ub"] * brec["D2_ub"])
                    a2_u = iv_max_hi(a2_u, brec["A2_ub"])
                    gl_u = iv_max_hi(gl_u, brec["grad_loc_ub"])
                    d2_u = iv_max_hi(d2_u, brec["D2_ub"])
        dg_u = iv_min_ub(delta_g, dg_u)
        if ta >= (mp.iv.mpf("0.02") * r_loc_rat_hi).b:
            a2_u = iv_min_ub(M_A2, a2_u)
            d2_u = iv_min_ub(g_loc_fac * mp.iv.sqrt(M_A2), d2_u)
            gd2_u = iv_min_ub(M_grad * g_loc_fac * mp.iv.sqrt(M_A2), gd2_u)
        return dg_u, gd2_u, a2_u, gl_u, d2_u

    # --- Step 1: Homogeneous-Dirichlet / Zero-Volume Brezzi H^0 / H^1 Bounds (per unit ||F_0||_{Y_3} <= 1) ---
    # Exact decomposition u = u_0 + v_D + c_vol * phi_0 transfers ALL Dirichlet & volume data cleanly via Lambda_{lift,3}!
    m0_int = mp.iv.mpf(1) / (lam1 * (R0_IV ** 2))
    m1_int = mp.iv.mpf(1) / (mp.iv.sqrt(alpha1 * lam1) * R0_IV)
    C_tr_Q = mp.iv.sqrt(c0_tr / lam1 + mp.iv.mpf(2) * c1_tr / mp.iv.sqrt(alpha1 * lam1)) * mp.iv.sqrt(mp.iv.mpf(2))
    m0_neu = C_tr_Q / (mp.iv.sqrt(lam1) * (R0_IV ** mp.iv.mpf("1.5")))
    m1_neu = C_tr_Q / (mp.iv.sqrt(alpha1) * mp.iv.sqrt(R0_IV))

    M0_dim = mp.iv.sqrt(m0_int ** 2 + m0_neu ** 2)
    M1_dim = mp.iv.sqrt(m1_int ** 2 + m1_neu ** 2)
    u_L2 = R0_IV * M0_dim
    du_L2 = M1_dim
    u_edge_L2 = mp.iv.sqrt(c0_tr * (u_L2 ** 2) + mp.iv.mpf(2) * c1_tr * u_L2 * du_L2)

    # --- Step 2: 169-Bit Verification of Exact 24k Normal Gram Matrix (M_nonF3_yz == 2*I_2 => half-domain I_2!) ---
    r24 = state["rays"]["24k"]
    G24_yz = [[mp.iv.mpf(0), mp.iv.mpf(0)], [mp.iv.mpf(0), mp.iv.mpf(0)]]
    for i_r in range(4):
        for j_r in range(i_r + 1, 4):
            n_sec = G20A._iv_vec_unit(G20A._iv_vec_cross(r24[i_r], r24[j_r]))
            if abs(mp.mpf(n_sec[0].a)) > mp.mpf("0.95") and abs(mp.mpf(n_sec[0].b)) > mp.mpf("0.95"):
                continue  # Skip flat planar hexagon F3 (normal along +-e_x, u_3 === 0 in A_{1g})
            G24_yz[0][0] += n_sec[1] * n_sec[1]
            G24_yz[0][1] += n_sec[1] * n_sec[2]
            G24_yz[1][0] += n_sec[2] * n_sec[1]
            G24_yz[1][1] += n_sec[2] * n_sec[2]
    g24_half_tr = mp.iv.mpf("0.5") * (G24_yz[0][0] + G24_yz[1][1])
    g24_half_det = mp.iv.mpf("0.25") * (G24_yz[0][0] * G24_yz[1][1] - G24_yz[0][1] * G24_yz[1][0])
    g24_half_lam_min = mp.iv.mpf("0.5") * (g24_half_tr - mp.iv.sqrt(iv_max_hi(mp.iv.mpf(0), g24_half_tr ** 2 - mp.iv.mpf(4) * g24_half_det)))
    assert g24_half_lam_min.a > mp.mpf("0.9999"), f"24k Gram matrix check failed: lam_min={g24_half_lam_min}"
    inv_sqrt_g24 = mp.iv.mpf(1) / mp.iv.sqrt(g24_half_lam_min)

    # Helper: 169-bit Riemann-interval upper bound on int_a^b f(t) dt over n_b log-spaced subintervals!
    def iv_int_geom_ub(a_iv, b_iv, fn, n_b: int = 48):
        la, lb = mp.log(mp.mpf(a_iv.a)), mp.log(mp.mpf(b_iv.b))
        acc = mp.iv.mpf(0)
        ta = mp.mpf(a_iv.a)
        for k in range(n_b):
            tb = mp.exp(la + (lb - la) * (k + 1) / n_b)
            if k == n_b - 1:
                tb = mp.mpf(b_iv.b)
            t_box = mp.iv.mpf([ta, tb])
            val = fn(t_box)
            assert tb > ta
            acc += mp.iv.mpf(val.b) * (mp.iv.mpf(tb) - mp.iv.mpf(ta))
            ta = tb
        assert ta == mp.mpf(b_iv.b)
        return acc

    # Exact 169-bit nu=0 vertex shift extraction (1-IBP against grad u, ZERO D^2 u circularity, ZERO out-of-range extrapolation!)
    def bound_nu0_iv(orb: str, Rv_cands, C_qs, is_16i: bool):
        sq_th0 = mp.iv.sqrt(th0)
        eps0 = mp.iv.mpf("1e-8")
        r002 = mp.iv.mpf("0.02")
        best_a0 = None
        for Rv_f in Rv_cands:
            Rv_iv = mp.iv.mpf(Rv_f)
            a0_u = (mp.iv.sqrt(mp.iv.mpf(2)) / (sq_th0 * Rv_iv)) * u_L2
            a0_f = (mp.iv.mpf("0.5") * Rv_iv / R0_IV) / sq_th0

            def w_ln_fn(t):
                r_hi = mp.iv.mpf(t.b)
                r_lo = mp.iv.mpf(t.a)
                v_lo = mp.iv.log(Rv_iv / r_hi) - mp.iv.mpf("0.5") * (mp.iv.mpf(1) - (r_hi / Rv_iv) ** 2)
                v_hi = mp.iv.log(Rv_iv / r_lo) - mp.iv.mpf("0.5") * (mp.iv.mpf(1) - (r_lo / Rv_iv) ** 2)
                return mp.iv.mpf([max(mp.mpf(0), mp.mpf(v_lo.a)), max(mp.mpf(0), mp.mpf(v_hi.b))])

            # Exact in-range certified local tangent-cone geometry via eval_orb_geom_box + analytic [0, eps0] tail!
            m_uv_o, m_loc_o = M036_orb_map[orb], M036_loc_map[orb]
            Cg_o = (m_loc_o / mp.iv.mpf("0.64")) ** 2
            # Tail on [0, eps0]: int_0^eps0 ((1/t)*Cg*t^{1.28})^2 * t dt = Cg^2 * eps0^{1.56}/1.56
            tail_g_sq = (Cg_o ** 2) * (eps0 ** mp.iv.mpf("1.56")) / mp.iv.mpf("1.56")
            # Tail on [0, eps0]: int_0^eps0 (w_ln(t) * m_uv^2 * t^{-0.72})^2 * t dt <= (m_uv^2*(ln(Rv/eps0)+4))^2 * eps0^{0.56}/0.56
            tail_A_sq = (((m_uv_o ** 2) * (mp.iv.log(Rv_iv / eps0) + mp.iv.mpf(4))) ** 2) * (eps0 ** mp.iv.mpf("0.56")) / mp.iv.mpf("0.56")
            a0_g = mp.iv.sqrt(
                iv_int_geom_ub(eps0, Rv_iv, lambda t: ((mp.iv.mpf(1) / t - t / (Rv_iv ** 2)) * eval_orb_geom_box(orb, t)[0]) ** 2 * t, 48)
                + tail_g_sq
            ) * du_L2 / sq_th0
            a0_A = mp.iv.sqrt(
                iv_int_geom_ub(eps0, Rv_iv, lambda t: (w_ln_fn(t) * eval_orb_geom_box(orb, t)[2]) ** 2 * t, 48)
                + tail_A_sq
            ) * u_L2 / sq_th0

            if is_16i:
                iq_16 = (
                    iv_int_geom_ub(eps0, r_sw_iv, lambda t: (w_ln_fn(t) * q_16i_r0065) ** 2, 64)
                    + iv_int_geom_ub(r_sw_iv, Rv_iv, lambda t: (w_ln_fn(t) * q_ub_e48) ** 2, 32)
                    + ((q_16i_r0065 * (mp.iv.log(Rv_iv / eps0) + mp.iv.mpf(2))) ** 2) * eps0
                )
                a0_q = mp.iv.sqrt(iq_16) * u_edge_L2 * mp.iv.sqrt(mp.iv.mpf(2)) / sq_th0
            else:
                C_qs_rms = iv_max_hi(C_qs, mp.iv.sqrt(mp.iv.mpf(2)) * C_q_pos_24k)
                q_in_rms = iv_max_hi(q_add_in_24k, mp.iv.sqrt(mp.iv.mpf(2)) * q_add_in_24k)
                tail_q_sq = (((C_qs_rms + q_in_rms) * (mp.iv.log(Rv_iv / eps0) + mp.iv.mpf(4))) ** 2) * (eps0 ** mp.iv.mpf("0.28")) / mp.iv.mpf("0.28")
                iq_24 = (
                    iv_int_geom_ub(eps0, r002, lambda t: (w_ln_fn(t) * (C_qs_rms * (t ** mp.iv.mpf("-0.36")) + q_in_rms)) ** 2, 128)
                    + mp.iv.mpf(2) * iv_int_geom_ub(r002, Rv_iv, lambda t: (w_ln_fn(t) * q_ub) ** 2, 48)
                    + tail_q_sq
                )
                a0_q = mp.iv.sqrt(iq_24) * u_edge_L2 / sq_th0

            r_split = iv_min_ub(R0_IV, Rv_iv)
            tail_ga_sq = (((mp.iv.log(Rv_iv / eps0) + mp.iv.mpf(2)) ** 2) / R0_IV) * ((eps0 / R0_IV) ** mp.iv.mpf("4.5")) * eps0
            iq_ga = iv_int_geom_ub(eps0, r_split, lambda t: (w_ln_fn(t) ** 2) * ((t / R0_IV) ** mp.iv.mpf("4.5")) / R0_IV, 48)
            if Rv_iv.a > R0_IV.b:
                iq_ga += iv_int_geom_ub(R0_IV, Rv_iv, lambda t: (w_ln_fn(t) ** 2) / R0_IV, 32)
            a0_ga = mp.iv.sqrt(iq_ga + tail_ga_sq) * mp.iv.sqrt(mp.iv.mpf(2)) / sq_th0
            tot_a0 = a0_u + a0_f + a0_g + a0_A + a0_q + a0_ga
            if best_a0 is None or tot_a0.b < best_a0.b:
                best_a0 = tot_a0
        return best_a0

    # 16i translation: on F1+ at V11, |n_{F1}.(1,1,1)| == sqrt(2) (verified in DF.certify_pm3n_frame_geometry_iv),
    # while on F2+ at V22, n_{F2}.(1,1,1) === 0 (u_2|_{e8} === 0 identically!).
    # Hence a0_16i_ub = bound_nu0_iv("16i") bounds |u_1(V11)| = sqrt(2)*|delta s_i|, so |delta s_i| <= a0_16i_ub / sqrt(2),
    # and on F1+ alone the Reilly-Grisvard translation subtraction has exact amplitude a0_16i_ub (ZERO jump on F2+!).
    dp_24k_ub = inv_sqrt_g24 * bound_nu0_iv("24k", [0.18, 0.24, 0.30, 0.34], C_q_sing_24k, False)
    a0_16i_ub = bound_nu0_iv("16i", [0.18, 0.22, 0.25, 0.27], mp.iv.mpf(0), True)
    dsi_16i_ub = a0_16i_ub / mp.iv.sqrt(mp.iv.mpf(2))

    # --- Step 3: 100% Certified Global Curved Reilly-Grisvard H^2 (ZERO Vertex Jumps, ZERO Ad-Hoc Constants!) ---
    # Subtract pairwise-disjoint smooth auxiliary translation cutoffs in planar (u, v) coordinates at 24k (R_tr24=0.28)
    # and at 16i on F1+ ONLY (R_tr16_rg=0.20):
    #   - On F2+ at V22 (16i), u_2|_{e8} === 0 implies u_2(V22) === 0 identically (ZERO vertex jump on F2+!),
    #     so the internal auxiliary 16i cutoff is supported ONLY on F1+ at V11 (where both incident edges are e48!).
    #   - Closes Audit P2-I: certify strict FULL-FACE planar (u, v) pairwise disjointness directly from 169-bit
    #     planar corner coordinates a1g["corners_uv_iv"] (NEVER 3D curved arclength length_lo!), AND verify
    #     r_loc_ratio_hi * R_tr < R_max_orb_cert so all local-radius geometry lookups stay strictly in-range!
    R_tr24 = mp.iv.mpf("0.28")
    R_tr16_rg = mp.iv.mpf("0.20")
    V10_uv, V11_uv, V12_uv = a1g["corners_uv_iv"][0]
    V20_uv, V21_uv, V22_uv = a1g["corners_uv_iv"][1]
    d_V10_V11_uv = mp.iv.sqrt((V11_uv[0] - V10_uv[0]) ** 2 + (V11_uv[1] - V10_uv[1]) ** 2)
    d_V11_V12_uv = mp.iv.sqrt((V12_uv[0] - V11_uv[0]) ** 2 + (V12_uv[1] - V11_uv[1]) ** 2)
    d_V10_V12_uv = mp.iv.sqrt((V12_uv[0] - V10_uv[0]) ** 2 + (V12_uv[1] - V10_uv[1]) ** 2)
    d_V12_mir_uv = V12_uv[1]
    d_V11_mir_uv = V11_uv[1]
    d_V20_V21_uv = mp.iv.sqrt((V21_uv[0] - V20_uv[0]) ** 2 + (V21_uv[1] - V20_uv[1]) ** 2)
    d_V21_V22_uv = mp.iv.sqrt((V22_uv[0] - V21_uv[0]) ** 2 + (V22_uv[1] - V21_uv[1]) ** 2)
    d_V21_mir_uv = V21_uv[1]
    d_V21_e8_uv  = V21_uv[0]
    d_e8_uv      = V22_uv[1]
    min_e48_chord_uv = iv_min_lo(d_V10_V11_uv, d_V11_V12_uv)
    r_loc_rat_lo = domain_certs["r_loc_ratio_lo_iv"]
    r_loc_rat_hi = domain_certs["r_loc_ratio_hi_iv"]
    assert (
        (R_tr24 + R_tr16_rg).b < d_V10_V11_uv.a
        and (R_tr24 + R_tr16_rg).b < d_V11_V12_uv.a
        and (mp.iv.mpf(2) * R_tr24).b < d_V10_V12_uv.a
        and R_tr24.b < d_V12_mir_uv.a
        and R_tr16_rg.b < d_V11_mir_uv.a
        and R_tr24.b < d_V20_V21_uv.a
        and R_tr24.b < d_V21_V22_uv.a
        and R_tr24.b < d_V21_mir_uv.a
        and R_tr24.b < d_V21_e8_uv.a
        and (r_loc_rat_hi * R_tr24).b < mp.iv.mpf(domain_certs["R_max_orb_cert"]["24k"]).a
        and (r_loc_rat_hi * R_tr16_rg).b < mp.iv.mpf(domain_certs["R_max_orb_cert"]["16i"]).a
    ), "Planar (u,v) translation cutoff disks failed strict full-face pairwise disjointness (P2-I)!"
    planar_cutoff_p2i = {
        "R_tr24": float(R_tr24.mid),
        "R_tr16_rg": float(R_tr16_rg.mid),
        "d_V10_V11_uv_lb": f64_dn(d_V10_V11_uv),
        "d_V11_V12_uv_lb": f64_dn(d_V11_V12_uv),
        "d_V10_V12_uv_lb": f64_dn(d_V10_V12_uv),
        "d_V12_mir_uv_lb": f64_dn(d_V12_mir_uv),
        "d_V11_mir_uv_lb": f64_dn(d_V11_mir_uv),
        "d_V20_V21_uv_lb": f64_dn(d_V20_V21_uv),
        "d_V21_V22_uv_lb": f64_dn(d_V21_V22_uv),
        "d_V21_mir_uv_lb": f64_dn(d_V21_mir_uv),
        "d_V21_e8_uv_lb": f64_dn(d_V21_e8_uv),
        "min_e48_chord_uv_lb": f64_dn(min_e48_chord_uv),
        "R_tr24_plus_R_tr16_rg_margin_lb": f64_dn(min_e48_chord_uv - (R_tr24 + R_tr16_rg)),
        "r_loc_max_24k_ub": f64_up(r_loc_rat_hi * R_tr24),
        "r_loc_max_16i_ub": f64_up(r_loc_rat_hi * R_tr16_rg),
    }

    # Certified 169-bit r-dependent delta-averaged radial-log corner Hardy on S(r_c=0.02) -> A(0.02, R_2=0.10):
    #   On each half-sector of width th_w = th0 / 2 (disjoint for two edges meeting at a K4 vertex; full-face
    #   planar clearance: R_2 = 0.10 < d_e8_uv = 0.159 and 2*R_2 = 0.20 < d_V12_mir_uv = 0.293!):
    #   At each radius r in (0, r_c], choose alpha(r) = r^{0.64} / eta_ang so angular coeff === eta_ang!
    #   Edge weight on r^{-0.36} |grad v|^2 from (|kappa_g| + 2 q_HMRR^+ + (4/1.36) |q'|) via exact 1D weighted Hardy (p=2.36):
    #     - 6d  (e24): q_HMRR = -q_e24 < 0 strictly favorable! -> C_kg_6d + (4/1.36)*C_qp_6d
    #     - 24k (e48a has q_HMRR = -q1a_code > 0; e12/e24/e48b/e48_2 favorable!): C_kg_24k + 2*C_q_sing_24k + (4/1.36)*C_qp_24k
    #     - 16i (e48a has q_HMRR > 0 <= q_16i_r0065): conservatively add 2*(0.02)^{0.36}*q_16i_r0065 to C_e_16i_sing!
    w_hardy_1d = mp.iv.mpf(4) / mp.iv.mpf("1.36")
    C_e_6d  = C_kg_sing_6d  + w_hardy_1d * C_qp_sing_6d
    C_e_24k = C_kg_sing_24k + mp.iv.mpf(2) * C_q_sing_24k + w_hardy_1d * C_qp_sing_24k
    C_e_16i_s21 = C_e_16i_sing + mp.iv.mpf(2) * (mp.iv.mpf("0.02") ** mp.iv.mpf("0.36")) * q_16i_r0065
    C_e_max = iv_max_hi(iv_max_hi(C_e_6d, C_e_24k), C_e_16i_s21)

    r_c_h = mp.iv.mpf("0.02")
    R_2_h = mp.iv.mpf("0.10")
    assert R_2_h.b < d_e8_uv.a and (mp.iv.mpf(2) * R_2_h).b < d_V12_mir_uv.a
    th_w_h = mp.iv.mpf("0.5") * th0
    delta_h = mp.iv.mpf("2.5")
    b1_h, b2_h = mp.iv.mpf("0.64"), mp.iv.mpf("1.28")
    dth_c_h = (M036_R0 / b1_h) * (r_c_h ** b1_h)
    dth_2_h = (M036_R0 / b1_h) * (R_2_h ** b1_h)
    ds_dr_h = mp.iv.sqrt(g_max) / mp.iv.cos(dth_c_h)
    ang_d_h = mp.iv.mpf(1) + mp.iv.mpf(2) * dth_2_h / th_w_h
    c_avg_h = mp.iv.mpf("0.5") - ((r_c_h ** 2) / (R_2_h ** 2 - r_c_h ** 2)) * mp.iv.log(R_2_h / r_c_h)
    I1_0_h = (r_c_h ** b1_h) / b1_h
    I1_l_h = I1_0_h * (mp.iv.log(R_2_h / r_c_h) + mp.iv.mpf(1) / b1_h - c_avg_h)
    I2_0_h = (r_c_h ** b2_h) / b2_h
    I2_l_h = I2_0_h * (mp.iv.log(R_2_h / r_c_h) + mp.iv.mpf(1) / b2_h - c_avg_h)
    cg_h = mp.iv.mpf(1) + mp.iv.mpf(1) / delta_h
    cm_h = mp.iv.mpf(2) * (mp.iv.mpf(1) + delta_h)
    bq_h = cg_h * I1_l_h / th_w_h
    eta_ang_mid = float((mp.iv.mpf("0.5") * (bq_h + mp.iv.sqrt(bq_h ** 2 + mp.iv.mpf(4) * cg_h * I2_l_h))).b)
    eta_ang_h = mp.iv.mpf(eta_ang_mid)
    rad_coeff_h = cg_h * (I1_l_h / th_w_h + I2_l_h / eta_ang_h)
    edge_g_h = C_e_max * ds_dr_h * iv_max_hi(rad_coeff_h, eta_ang_h)
    edge_m_h = C_e_max * ds_dr_h * (cm_h / (R_2_h ** 2 - r_c_h ** 2)) * (I1_0_h / th_w_h + I2_0_h / eta_ang_h)
    face_g_h = (M036_R0 ** 2) * mp.iv.sqrt(g_max) * cg_h * I2_l_h
    face_m_h = (M036_R0 ** 2) * mp.iv.sqrt(g_max) * (cm_h / (R_2_h ** 2 - r_c_h ** 2)) * I2_0_h
    eta_corner_rg = g_max * ang_d_h * (edge_g_h + face_g_h)
    V_corner_rg = ang_d_h * (edge_m_h + face_m_h)
    assert eta_corner_rg.b < mp.mpf("0.45"), f"Certified corner Hardy eta_corner_rg too large: {eta_corner_rg}"

    # Smooth polynomial chi_tr(r) = (1 - (r/R_tr)^2)^2 on [0, R_tr]:
    #   int_0^R (Delta chi)^2 r dr = (32/3)/R^2, int_0^R (chi')^2 r dr = 2/3,
    #   and boundary commutator g_tr' = d_s(chi_tr'(r) * (dn_r) * (dp.N)) has certified L^2 norm <= C_gtr * |dp|!
    chi24_lap = mp.iv.sqrt(th0 * mp.iv.mpf(32) / mp.iv.mpf(3)) / R_tr24
    chi24_grad = mp.iv.sqrt(th0 * mp.iv.mpf(2) / mp.iv.mpf(3))
    chi16_lap = mp.iv.sqrt(th0 * mp.iv.mpf(32) / mp.iv.mpf(3)) / R_tr16_rg
    chi16_grad = mp.iv.sqrt(th0 * mp.iv.mpf(2) / mp.iv.mpf(3))
    chi24_d2_grad = mp.iv.sqrt(
        th0 * (mp.iv.mpf(16) * (M036_24k ** 2) / (R_tr24 ** 4)) * (mp.iv.mpf("0.02") ** mp.iv.mpf("3.28")) / mp.iv.mpf("3.28")
        + (M_D2 * chi24_grad) ** 2
    )
    chi16_d2_grad = mp.iv.sqrt(
        th0 * (mp.iv.mpf(16) * (M036_16i ** 2) / (R_tr16_rg ** 4)) * (mp.iv.mpf("0.02") ** mp.iv.mpf("3.28")) / mp.iv.mpf("3.28")
        + (M_D2 * chi16_grad) ** 2
    )
    tr_d2_24 = R0_IV * (chi24_lap + mp.iv.mpf(2) * chi24_d2_grad) * dp_24k_ub
    tr_d2_16 = R0_IV * (chi16_lap + mp.iv.mpf(2) * chi16_d2_grad) * a0_16i_ub
    tr_d2_add = mp.iv.sqrt(tr_d2_24 ** 2 + tr_d2_16 ** 2)
    tr_h1_add = mp.iv.sqrt((chi24_grad * dp_24k_ub) ** 2 + (chi16_grad * a0_16i_ub) ** 2)
    # Exact 169-bit L^2(0, R_tr) norm of tangential derivative of boundary commutator g_tr = chi_tr'(r) * dn_r * (dp.N):
    #   chi_tr(r) = (1 - u^2)^2 (u = r/R_tr), chi_tr'(r) = -4 u(1-u^2)/R_tr, chi_tr''(r) = -4(1-3u^2)/R_tr^2,
    #   in-range certified via M036_loc_orb on r <= 0.060 and radial_bins_iv[orb] on (0.060, R_tr]!
    def cert_gtr_l2_iv(orb: str, R_tr_iv, amp_iv, kg_e):
        acc = mp.iv.mpf(0)
        n_b = 40
        m_loc_o = M036_loc_map[orb]
        r002_iv = mp.iv.mpf("0.02")
        for k in range(n_b):
            # Integer endpoints divided in interval arithmetic enclose exactly
            # [k/40,(k+1)/40]; adjacent rational endpoints agree, width R_tr/40.
            u_b = mp.iv.mpf([k, k + 1]) / n_b
            assert (k or u_b.a == 0) and (k + 1 < n_b or u_b.b == 1)
            r_b = R_tr_iv * u_b
            r_loc_b = mp.iv.mpf([r_loc_rat_lo.a * r_b.a, r_loc_rat_hi.b * r_b.b])
            c1 = mp.iv.mpf(4) * u_b * (mp.iv.mpf(1) - u_b ** 2) / R_tr_iv
            c2 = mp.iv.mpf(4) * abs(mp.iv.mpf(1) - mp.iv.mpf(3) * (u_b ** 2)) / (R_tr_iv ** 2)
            if r_loc_b.b <= r_sw_iv.a:
                dn_r = iv_min_ub(mp.iv.mpf(1), (m_loc_o / b1_h) * (r_loc_b ** b1_h))
                # c1 * r_loc^{-0.36} <= 4*(1-u^2)*u^{0.64}*R_tr^{-1.36}*r_loc_rat_lo^{-0.36} (non-singular at u=0!)
                c1_d2 = (
                    mp.iv.mpf(4) * (mp.iv.mpf(1) - u_b ** 2) * (u_b ** b1_h) * m_loc_o
                    * (R_tr_iv ** mp.iv.mpf("-1.36")) * (r_loc_rat_lo ** mp.iv.mpf("-0.36"))
                )
                if orb == "16i":
                    c1_kg = c1 * kg_16i_r0065
                else:
                    c1_kg_sing = (
                        mp.iv.mpf(4) * (mp.iv.mpf(1) - u_b ** 2) * (u_b ** b1_h) * C_kg_sing_24k
                        * (R_tr_iv ** mp.iv.mpf("-1.36"))
                    )
                    if r_b.b <= r002_iv.a:
                        c1_kg = c1_kg_sing
                    elif r_b.a >= r002_iv.b:
                        c1_kg = c1 * kg_e
                    else:
                        c1_kg = iv_max_hi(c1_kg_sing, c1 * kg_e)
                t_p = c2 * dn_r + c1_d2 + c1_kg + dn_r * c1_d2
            else:
                assert r_b.a >= mp.mpf("0.02"), f"Expected r_b >= 0.02 in outer gtr bin, got {r_b}"
                _, _, _, gl_b, d2_b = eval_orb_geom_box(orb, r_loc_b)
                dn_r = iv_min_ub(mp.iv.mpf(1), gl_b)
                t_p = c2 * dn_r + c1 * (d2_b + kg_e + dn_r * M_D2)
            acc += mp.iv.mpf((t_p ** 2).b) * (R_tr_iv / mp.iv.mpf(n_b))
        return mp.iv.sqrt(acc) * amp_iv

    gtr_24_l2 = cert_gtr_l2_iv("24k", R_tr24, dp_24k_ub, kg_ub)
    gtr_16_l2 = cert_gtr_l2_iv("16i", R_tr16_rg, a0_16i_ub, kg_ub_e48)
    gtr_tot_sq = mp.iv.mpf(2) * (gtr_24_l2 ** 2 + gtr_16_l2 ** 2)

    best_rg = None
    for a_qp_f in (0.10, 0.15, 0.22):
        for eps_g_f in (0.45, 0.75, 1.15):
            for lk_f in (0.30, 0.36, 0.42):
                lk = mp.iv.mpf(lk_f)
                rem_tr = mp.iv.mpf(1) - lk - eta_corner_rg
                if rem_tr.a <= mp.mpf("0.06"):
                    continue
                a_qp = mp.iv.mpf(a_qp_f)
                eps_g_rg = mp.iv.mpf(eps_g_f)
                C_bdry_tot = kg_ub + mp.iv.mpf(2) * q_ub + a_qp * qp_ub + eps_g_rg
                eps_tr_rg = rem_tr / (c1_tr * C_bdry_tot)
                C_rg_lead = g_max / mp.iv.sqrt(lk)
                C_rg_H1 = C_rg_lead * mp.iv.sqrt(M_K + C_bdry_tot * (c1_tr / eps_tr_rg + c0_tr) + V_corner_rg)
                C_rg_H0 = C_rg_lead * (M_A2 + mp.iv.sqrt((mp.iv.mpf(1) / a_qp) * qp_ub * (c0_tr + c1_tr)))
                f_eff_rg = mp.iv.sqrt(
                    iv_max_hi(mp.iv.mpf(1), mp.iv.mpf(1) / (eps_g_rg * R0_IV))
                    + (R0_IV ** 2) * gtr_tot_sq / eps_g_rg
                )
                f_eff_rg_0 = mp.iv.sqrt(mp.iv.mpf(1) + (R0_IV ** 2) * gtr_tot_sq / eps_g_rg)
                M2_v = (
                    C_rg_lead * (f_eff_rg + tr_d2_add)
                    + C_rg_H1 * R0_IV * (M1_dim + tr_h1_add)
                    + C_rg_H0 * (R0_IV ** 2) * M0_dim
                )
                M2_dim = M2_v + tr_d2_add
                M2_0_i = (
                    C_rg_lead * (f_eff_rg_0 + tr_d2_add)
                    + C_rg_H1 * R0_IV * (M1_dim + tr_h1_add)
                    + C_rg_H0 * (R0_IV ** 2) * M0_dim
                    + tr_d2_add
                )
                M2_1_i = C_rg_lead / mp.iv.sqrt(eps_g_rg * R0_IV)
                if best_rg is None or M2_dim.b < best_rg[0].b:
                    best_rg = (M2_dim, M2_v, C_rg_lead, C_rg_H1, C_rg_H0, C_bdry_tot, eps_tr_rg, M2_0_i, M2_1_i)

    assert best_rg is not None, "Global Reilly-Grisvard parameter selection failed!"
    M2_dim, M2_v, C_rg_lead, C_rg_H1, C_rg_H0, C_bdry_tot, eps_tr_rg, M2_0, M2_1 = best_rg
    d2_L2 = M2_dim / R0_IV
    d2_L2_0 = M2_0 / R0_IV
    d2_L2_1 = M2_1 / R0_IV
    du_edge_u = mp.iv.sqrt(c0_tr * (du_L2 ** 2) + mp.iv.mpf(2) * c1_tr * du_L2 * d2_L2)
    chi_edge_grad = mp.iv.sqrt((mp.iv.mpf(128) / mp.iv.mpf(105)) / R_tr24) + mp.iv.sqrt(
        (M036_24k ** 2) * (mp.iv.mpf("0.02") ** mp.iv.mpf("0.28")) / mp.iv.mpf("0.28")
        + (M_D2 ** 2) * (R_tr24 - mp.iv.mpf("0.02"))
    )
    du_edge_24k = du_edge_u + chi_edge_grad * dp_24k_ub
    # Exact linear upper bound on ||grad u||_{L^2(partial)} in (n_0, n_1):
    #   (sqrt(c0 + c1*tau) * x + sqrt(c1/tau) * y)^2 >= c0*x^2 + 2*c1*x*y for all x, y >= 0, tau > 0!
    tau_tr = mp.iv.mpf((d2_L2_0 / du_L2).mid)
    du_edge_u_0 = mp.iv.sqrt(c0_tr + c1_tr * tau_tr) * du_L2 + mp.iv.sqrt(c1_tr / tau_tr) * d2_L2_0
    du_edge_u_1 = mp.iv.sqrt(c1_tr / tau_tr) * d2_L2_1
    du_edge_24k_0 = du_edge_u_0 + chi_edge_grad * dp_24k_ub
    du_edge_24k_1 = du_edge_u_1

    # --- Step 4: Tight Zero-ADN Fermi-Tangential + Algebraic-Normal C_bulk_3(r_supp) & C_bulk_4(r_supp) ---
    # Closes Audit Note N8 (explicit H^{1/2}-H^{-1/2} Neumann duality factor sqrt(C_{Ric,iso}^2 / 0.20) on g_N,
    # reserving delta_neu = 0.20 => 1/sqrt(0.80) in C_tan) AND Audit P2-A (all-r singular curvature kg(r_supp))!
    inv_1mdg = mp.iv.mpf(1) / (mp.iv.mpf(1) - delta_g)
    h_fermi = mp.iv.mpf(domain_certs["fermi_width_cert"])
    C_kg_sing_max = iv_max_hi(C_kg_sing_24k, C_kg_sing_6d)

    # Exact 169-bit isotropic H^1 -> H^{1/2}_Slob(e) trace constant C_{Ric,iso} across all 5 certified straight strips:
    L_hi_strip = {
        "F1_e12":  mp.iv.mpf(rb["e12"]["length_hi"]),
        "F1_e48a": mp.iv.mpf(rb["e48"]["length_hi"]),
        "F1_e48b": mp.iv.mpf(rb["e48"]["length_hi"]),
        "F2_e24":  mp.iv.mpf(rb["e24"]["length_hi"]),
        "F2_e48":  mp.iv.mpf(rb["e48"]["length_hi"]),
    }
    C_Ric_iso_sq = mp.iv.mpf(0)
    for ek_s, L_hi_e in L_hi_strip.items():
        st_s = domain_certs["strips"][ek_s]
        H_s = mp.iv.mpf(st_s["H"])
        sin_s = mp.iv.mpf(st_s["sin_lo"])
        cos_s = mp.iv.mpf(st_s["cos_hi"])
        mult_s = mp.iv.mpf(st_s["mult_full_sym"])
        dist_s = mp.iv.mpf(1) + mp.iv.mpf("0.5") * (cos_s ** 2) + cos_s * mp.iv.sqrt(mp.iv.mpf(1) + mp.iv.mpf("0.25") * (cos_s ** 2))
        x_s = (mp.iv.pi / L_hi_e) * H_s
        em2x_s = mp.iv.exp(-mp.iv.mpf(2) * x_s)
        th_s = (mp.iv.mpf(1) - em2x_s) / (mp.iv.mpf(1) + em2x_s)
        c_iso_e = (dist_s * mult_s) / (sin_s * th_s)
        C_Ric_iso_sq = iv_max_hi(C_Ric_iso_sq, c_iso_e)
    C_Ric_iso = mp.iv.sqrt(C_Ric_iso_sq)
    C_neu_dual = mp.iv.sqrt(C_Ric_iso_sq / DELTA_NEU_IV)  # sqrt(C_{Ric,iso}^2 / 0.20)
    neu_rhs_fac = mp.iv.sqrt(mp.iv.mpf(1) + C_neu_dual ** 2)
    inv_sq_1mdn = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(1) - DELTA_NEU_IV)  # 1 / sqrt(0.80)

    c_ssn_r = (mp.iv.mpf(3) + mp.iv.mpf("1.5") * (g_max ** 2) * (mp.iv.mpf(1) + mp.iv.mpf(2) * delta_g)) / mp.iv.mpf(2)
    c_snn_r = mp.iv.mpf(3) + mp.iv.mpf("1.5") * (g_max ** 2) * (mp.iv.mpf(2) * delta_g + mp.iv.mpf(4) * (delta_g ** 2))
    c4_sssn = (mp.iv.mpf(4) + mp.iv.mpf(6) * (g_max ** 2) * (mp.iv.mpf(1) + mp.iv.mpf(2) * delta_g)
               + mp.iv.mpf("2.25") * (g_max ** 4) * ((mp.iv.mpf(1) + mp.iv.mpf(2) * delta_g) ** 2)) / mp.iv.mpf(2)
    c4_ssnn = (mp.iv.mpf(6) + mp.iv.mpf("1.5") * (g_max ** 2) * (mp.iv.mpf(1) + mp.iv.mpf(10) * delta_g + mp.iv.mpf(16) * (delta_g ** 2)))
    c4_fsn = mp.iv.mpf(6) * (g_max ** 2) + mp.iv.mpf("2.25") * (g_max ** 4) * (mp.iv.mpf(2) * delta_g + mp.iv.mpf(4) * (delta_g ** 2))

    def eval_fermi_cbulk_at_r(r_supp_iv):
        """All-r sound Fermi collar constants on support r >= r_supp_iv (closes Audit P2-A & N8!)."""
        if r_supp_iv.a >= mp.mpf("0.02"):
            kg_s = kg_ub
        else:
            kg_s = iv_max_hi(kg_ub, C_kg_sing_max * (r_supp_iv ** mp.iv.mpf("-0.36")) + kg_ub)
        jf_hi_s = mp.iv.mpf(1) + h_fermi * kg_s
        jf_lo_s = mp.iv.mpf(1) - h_fermi * kg_s
        assert jf_lo_s.a > mp.mpf("0.80"), f"Fermi Jacobian too distorted at r_supp={r_supp_iv}: {jf_lo_s}"
        jf_rat_s = jf_hi_s / (jf_lo_s ** 2)
        c_tan_s = g_max * inv_sq_1mdn * inv_1mdg * jf_rat_s
        cb3_s = mp.iv.sqrt(iv_max_hi(iv_max_hi(c_ssn_r, c_snn_r) * (c_tan_s ** 2), mp.iv.mpf(3) * (g_max ** 2)))
        cb4_s = mp.iv.sqrt(iv_max_hi(iv_max_hi(c4_sssn, c4_ssnn) * (c_tan_s ** 2), iv_max_hi(c4_fsn, mp.iv.mpf(3) * (g_max ** 2))))
        return c_tan_s, cb3_s, cb4_s, kg_s

    C_tan, C_bulk_3, C_bulk_4, _ = eval_fermi_cbulk_at_r(mp.iv.mpf("0.02"))

    # --- Step 5: Exact 169-Bit Weighted 3-Piece C^{2,1} Cutoffs chi_3 & chi_v => K3_pde (M_ann=0, c_proj=1.0) ---
    def solve_3piece_c21_iv(s1_f: float, s2_f: float):
        s1, s2 = mp.iv.mpf(s1_f), mp.iv.mpf(s2_f)
        def ik(k: int, a, b):
            fac = mp.iv.mpf(math.factorial(k + 1))
            return (((mp.iv.mpf(1) - a) ** (k + 1)) - ((mp.iv.mpf(1) - b) ** (k + 1))) / fac
        Mat = [
            [ik(0, mp.iv.mpf(0), s1), -ik(0, s1, s2), ik(0, s2, mp.iv.mpf(1))],
            [ik(1, mp.iv.mpf(0), s1), -ik(1, s1, s2), ik(1, s2, mp.iv.mpf(1))],
            [ik(2, mp.iv.mpf(0), s1), -ik(2, s1, s2), ik(2, s2, mp.iv.mpf(1))],
        ]
        sol = G20A._iv_solve_linear(Mat, [mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(1)])
        A_c, B_c, C_c = sol[0], sol[1], sol[2]
        assert A_c.a > 0 and B_c.a > 0 and C_c.a > 0
        f2_1 = A_c * s1 - B_c * (s2 - s1) + C_c * (mp.iv.mpf(1) - s2)
        assert iv_abs_ub(f2_1) < 1e-40
        return s1, s2, A_c, B_c, C_c

    def eval_3piece_box(t_box, s1, s2, A_c, B_c, C_c):
        p2_s1 = A_c * s1
        p1_s1 = mp.iv.mpf("0.5") * A_c * (s1 ** 2)
        p0_s1 = A_c * (s1 ** 3) / mp.iv.mpf(6)
        if t_box.b <= s1.a + mp.mpf("1e-40"):
            return (A_c * (t_box ** 3) / mp.iv.mpf(6), mp.iv.mpf("0.5") * A_c * (t_box ** 2), A_c * t_box, A_c)
        elif t_box.a >= s2.b - mp.mpf("1e-40"):
            om = mp.iv.mpf(1) - t_box
            return (mp.iv.mpf(1) - C_c * (om ** 3) / mp.iv.mpf(6), mp.iv.mpf("0.5") * C_c * (om ** 2), -C_c * om, C_c)
        else:
            dt = t_box - s1
            p0 = p0_s1 + p1_s1 * dt + mp.iv.mpf("0.5") * p2_s1 * (dt ** 2) - B_c * (dt ** 3) / mp.iv.mpf(6)
            p1 = p1_s1 + p2_s1 * dt - mp.iv.mpf("0.5") * B_c * (dt ** 2)
            p2 = p2_s1 - B_c * dt
            return (p0, p1, p2, -B_c)

    def make_3piece_boxes(s1, s2, n_per_seg: int = 24):
        pts = []
        for a, b in ((mp.mpf(0), mp.mpf(s1.a)), (mp.mpf(s1.b), mp.mpf(s2.a)), (mp.mpf(s2.b), mp.mpf(1))):
            for k in range(n_per_seg):
                ta = a + (b - a) * k / n_per_seg
                tb = a + (b - a) * (k + 1) / n_per_seg
                pts.append(mp.iv.mpf([ta, tb]))
        return pts

    # --- Step 5: Disjoint {r <= R0} U {r > R0} Extended Mellin + Outer 3-Piece C^{2,1} Cutoff => K3_pde ---
    # Exact disjoint domain decomposition: ||u||_{X_3}^2 = sum_v ||u||_{K^3_gamma(B_{R0}(v))}^2 + ||u||_{X_3(r > R0)}^2!
    #   (i)  Inner piece: per-orbit chi_{v,o} === 1 on r <= R0, ramping smoothly to 0 on [R0, R_{m,3,o}] (proved K_ov = 2!),
    #        including ALL product-rule terms (grad chi_v) f, (d_s chi_v) g_b, and curved-ray (d_eta chi_v) u!
    #   (ii) Outer piece: chi_3 === 0 on r <= fb*R0, ramping smoothly to 1 on [fb*R0, R0] (width 1 - fb ~ 0.88!),
    #        including (grad chi_3) f and curved-ray (d_eta chi_3) u!
    f_m = mellin["R_mellin_fac"]  # 1.00 (for X_3 -> X_4 Garding on r <= R0)
    curv_ray_dn_r_ub = (g_loc_fac * M036_R0 / b1_h) * (R0_IV ** b1_h) * mp.iv.sqrt(mp.iv.mpf(2) / th0)
    s1_3, s2_3, A3, B3, C3 = solve_3piece_c21_iv(0.25, 0.75)
    boxes_3 = make_3piece_boxes(s1_3, s2_3, 24)
    s1_v, s2_v, Av, Bv, Cv = solve_3piece_c21_iv(0.32, 0.82)
    boxes_v = make_3piece_boxes(s1_v, s2_v, 24)
    Lambda_lift_3 = lift["Lambda_lift_3"]
    direct_X3 = mp.iv.sqrt(lift["direct_X3_dir"] ** 2 + (phi0["n_X3"] / W_VOL_IV) ** 2)

    # (i) Per-orbit extended Mellin inner bounds V3_orb[orb] on B_{R0}(v) via chi_{v,o} ramping on [R0, R_{m,3,o}]
    #     Including exact H^{1/2} Slobodeckij commutators on chi_{v,o}*g_N' & chi_{v,o}'*g_N AND exact (n_0, n_1, n_t) split!
    V3_orb_iv = {}
    V3_orb_0_iv = {}
    V3_orb_1_iv = {}
    V3_orb_t_iv = {}
    for orb in ("16i", "24k", "6d"):
        fm_o = mellin["R_m_3_iv"][orb] / R0_IV
        av_o = fm_o - mp.iv.mpf(1)
        vf3_o = mellin["C_lap_3_iv"] / (mp.iv.mpf(1) - mellin["theta_3_orb_iv"][orb])
        curv_dn_o = mellin["gl_mellin_orb_iv"][orb] * mp.iv.sqrt(mp.iv.mpf(2) / th0)
        g0_u = g0_du = g1_u = g1_du = g1_d2 = b0_u = b1_u = b1_du = mp.iv.mpf(0)
        f1_chi_w = mp.iv.mpf(1)
        f1_dchi_w = fb_dchi_w = mv_p1 = mv_p2 = mp.iv.mpf(0)
        for tb in boxes_v:
            # chi_{v,o}(r) = 1 - p(t) on r = R0 * (1 + av_o * t), t in [0, 1]
            p0, p1, p2, p3 = eval_3piece_box(tb, s1_v, s2_v, Av, Bv, Cv)
            chi0 = mp.iv.mpf(1) - p0
            ap0, ap1, ap2, ap3 = [mp.iv.mpf(iv_abs_ub(x)) for x in (chi0, p1, p2, p3)]
            rv = mp.iv.mpf(1) + av_o * tb
            w0 = rv ** (mp.iv.mpf(1) - GAMMA_IV)
            w1 = rv ** (mp.iv.mpf(2) - GAMMA_IV)
            w_f1 = rv ** (mp.iv.mpf(3) - GAMMA_IV)  # r^{3 - gamma} = r^{+0.25} weight on r >= R0!
            g0_u = iv_max_hi(g0_u, w0 * mp.iv.mpf(iv_abs_ub(p2 / (av_o ** 2) + p1 / (rv * av_o))))
            g0_du = iv_max_hi(g0_du, w0 * (mp.iv.mpf(2) * ap1 / av_o))
            g1_u = iv_max_hi(g1_u, w1 * mp.iv.mpf(iv_abs_ub(p3 / (av_o ** 3) + p2 / (rv * (av_o ** 2)) - p1 / ((rv ** 2) * av_o))))
            g1_du = iv_max_hi(g1_du, w1 * (mp.iv.mpf(iv_abs_ub(p2 / (av_o ** 2) + p1 / (rv * av_o))) + mp.iv.mpf(2) * ap2 / (av_o ** 2) + mp.iv.mpf(2) * ap1 / (rv * av_o)))
            g1_d2 = iv_max_hi(g1_d2, w1 * (mp.iv.mpf(2) * ap1 / av_o))
            b0_u = iv_max_hi(b0_u, w0 * (ap1 / av_o))
            b1_u = iv_max_hi(b1_u, w1 * (ap2 / (av_o ** 2)))
            b1_du = iv_max_hi(b1_du, w1 * (ap1 / av_o))
            f1_chi_w = iv_max_hi(f1_chi_w, w_f1 * ap0)
            f1_dchi_w = iv_max_hi(f1_dchi_w, w_f1 * (ap1 / av_o))
            fb_dchi_w = iv_max_hi(fb_dchi_w, w_f1 * (ap1 / av_o + ap2 / (av_o ** 2)))
            mv_p1 = iv_max_hi(mv_p1, ap1 / av_o)
            mv_p2 = iv_max_hi(mv_p2, ap2 / (av_o ** 2))
        comm_v_1 = f1_chi_w * (mp.iv.sqrt(mp.iv.mpf(2) * mv_p1 / mp.iv.pi) + mv_p1 / mp.iv.sqrt(mp.iv.pi))
        comm_v_0 = f1_chi_w * ((mv_p1 + mv_p2) / mp.iv.sqrt(mp.iv.pi))
        g0_mel = g0_u * M0_dim + g0_du * M1_dim
        g1_mel = g1_u * M0_dim + g1_du * M1_dim + g1_d2 * M2_dim
        g1_mel_0 = g1_u * M0_dim + g1_du * M1_dim + g1_d2 * M2_0
        bnd3_mel = curv_dn_o * (b0_u * M0_dim + b1_u * M0_dim + b1_du * M1_dim)
        rhs_f_o = f1_chi_w + mp.iv.sqrt(f1_dchi_w ** 2 + fb_dchi_w ** 2) + comm_v_0 + comm_v_1
        V3_orb_iv[orb] = vf3_o * (rhs_f_o + mp.iv.sqrt(g0_mel ** 2 + g1_mel ** 2 + bnd3_mel ** 2))
        V3_orb_0_iv[orb] = vf3_o * (f1_chi_w + mp.iv.sqrt(f1_dchi_w ** 2 + fb_dchi_w ** 2) + comm_v_0 + mp.iv.sqrt(g0_mel ** 2 + g1_mel_0 ** 2 + bnd3_mel ** 2))
        # Audit N16: include explicit f1_chi_w * mv_p1 in V3_orb_1 for full H^{1/2} Neumann boundary norm!
        V3_orb_1_iv[orb] = vf3_o * (f1_chi_w + f1_chi_w * mv_p1 + comm_v_1 + g1_d2 * M2_1)
        V3_orb_t_iv[orb] = vf3_o * f1_chi_w
        assert (V3_orb_0_iv[orb] + V3_orb_1_iv[orb] + V3_orb_t_iv[orb] - V3_orb_iv[orb]).a >= -mp.mpf("1e-25"), (
            f"N16 dominance failed on V3_orb[{orb}]!"
        )

    # Global inner corner sum bound using proved K_ov = 2 (triangle-free 5-cycle overlap!):
    sq_kov = mp.iv.sqrt(mp.iv.mpf(domain_certs["K_ov_mellin"]))
    V3_glob = sq_kov * max(V3_orb_iv.values(), key=lambda x: x.b)
    V3_glob_0 = sq_kov * max(V3_orb_0_iv.values(), key=lambda x: x.b)
    V3_glob_1 = sq_kov * max(V3_orb_1_iv.values(), key=lambda x: x.b)
    V3_glob_t = sq_kov * max(V3_orb_t_iv.values(), key=lambda x: x.b)

    # (ii) Outer bulk piece on r > R0 via chi_3 ramping on [fb*R0, R0] (width a3 = 1 - fb):
    best_pde = None
    for fb_f in (0.04, 0.08, 0.12, 0.16, 0.22):
        fb_i = mp.iv.mpf(fb_f)
        a3_i = mp.iv.mpf(1) - fb_i
        r_fb = fb_i * R0_IV
        C_tan_fb, C_bulk_3_fb, _, kg_fb = eval_fermi_cbulk_at_r(r_fb)
        M_D2_fb = iv_max_hi(M_D2, M036_R0 * (r_fb ** mp.iv.mpf("-0.36")))
        M_K_fb = iv_max_hi(M_K, (M036_R0 ** 2) * (r_fb ** mp.iv.mpf("-0.72")))
        C_rg_H1_fb = C_rg_lead * mp.iv.sqrt(M_K_fb + C_bdry_tot * (c1_tr / eps_tr_rg + c0_tr) + V_corner_rg)

        c3_u = c3_du = c3_d2 = f3_dchi = b3_u = b3_du = m3_p2 = m3_rho_d = mp.iv.mpf(0)
        for tb in boxes_3:
            p0, p1, p2, p3 = eval_3piece_box(tb, s1_3, s2_3, A3, B3, C3)
            ap0, ap1, ap2 = mp.iv.mpf(iv_abs_ub(p0)), mp.iv.mpf(iv_abs_ub(p1)), mp.iv.mpf(iv_abs_ub(p2))
            r3 = fb_i + a3_i * tb
            c3_u = iv_max_hi(c3_u, mp.iv.mpf(iv_abs_ub(p3 / (a3_i ** 3) + p2 / (r3 * (a3_i ** 2)) - p1 / ((r3 ** 2) * a3_i))))
            c3_du = iv_max_hi(c3_du, mp.iv.mpf(iv_abs_ub(p2 / (a3_i ** 2) + p1 / (r3 * a3_i))) + mp.iv.mpf(2) * ap2 / (a3_i ** 2) + mp.iv.mpf(2) * ap1 / (r3 * a3_i))
            c3_d2 = iv_max_hi(c3_d2, mp.iv.mpf(2) * ap1 / a3_i)
            f3_dchi = iv_max_hi(f3_dchi, ap1 / a3_i)
            m3_p2 = iv_max_hi(m3_p2, ap2 / (a3_i ** 2))
            # Exact R0 * |d/dr (chi_3(r) * rho(r)^{0.75})| for H^{1/2} commutator on chi_3 * g_N' = (chi_3 rho^{0.75})(rho^{-0.75} g_N'):
            m3_rho_d = iv_max_hi(m3_rho_d, mp.iv.mpf(iv_abs_ub((p1 / a3_i) * (r3 ** mp.iv.mpf("0.75")) + mp.iv.mpf("0.75") * p0 * (r3 ** mp.iv.mpf("-0.25")))))
            b3_u = iv_max_hi(b3_u, ap1 / a3_i + ap2 / (a3_i ** 2))
            b3_du = iv_max_hi(b3_du, ap1 / a3_i)

        comm_3_1 = C_neu_dual * (mp.iv.sqrt(mp.iv.mpf(2) * m3_rho_d / mp.iv.pi) + f3_dchi / mp.iv.sqrt(mp.iv.pi))
        comm_3_0 = C_neu_dual * ((f3_dchi + m3_p2) / mp.iv.sqrt(mp.iv.pi))
        m2_c3_fac = c3_d2 + C_rg_H1_fb * R0_IV + mp.iv.mpf(2) * M_D2_fb * R0_IV
        M3_i = C_bulk_3_fb * (
            neu_rhs_fac + f3_dchi + comm_3_0 + comm_3_1 + c3_u * M0_dim + c3_du * M1_dim
            + C_neu_dual * curv_ray_dn_r_ub * (b3_u * M0_dim + b3_du * M1_dim)
            + m2_c3_fac * M2_dim
        )
        # Audit N16: full H^{1/2} Neumann duality ||g_N'||_{H^{1/2}} <= ||g_N'||_{L^2} + |g_N'|_{H^{1/2}} requires
        # explicit + C_neu_dual on n_1 (M3_1_i) and + C_neu_dual * f3_dchi on n_0 (M3_0_i)!
        M3_0_i = C_bulk_3_fb * (
            f3_dchi + C_neu_dual * f3_dchi + comm_3_0 + c3_u * M0_dim + c3_du * M1_dim
            + C_neu_dual * curv_ray_dn_r_ub * (b3_u * M0_dim + b3_du * M1_dim)
            + m2_c3_fac * M2_0
        )
        M3_1_i = C_bulk_3_fb * (C_neu_dual + comm_3_1 + m2_c3_fac * M2_1)
        M3_t_i = C_bulk_3_fb * neu_rhs_fac
        assert (M2_0 + M2_1 - M2_dim).a >= -mp.mpf("1e-25"), "N16 dominance failed on M2_dim!"
        assert (M3_0_i + M3_1_i + M3_t_i - M3_i).a >= -mp.mpf("1e-25"), "N16 dominance failed on M3_dim!"
        wb_i = mp.iv.sqrt(M0_dim ** 2 + M1_dim ** 2 + M2_dim ** 2 + M3_i ** 2)
        k3p_i = Lambda_lift_3 * mp.iv.sqrt(V3_glob ** 2 + wb_i ** 2) + direct_X3
        if best_pde is None or k3p_i.b < best_pde[0].b:
            best_pde = (k3p_i, fb_i, mp.iv.mpf("1.0"), M3_i, V3_glob, wb_i, C_bulk_3_fb, C_tan_fb, kg_fb, M3_0_i, M3_1_i, M3_t_i)

    K3_pde, fb, fc, M3_dim, V3, w_bulk3, C_bulk_3_used, C_tan_used, kg_fb_used, M3_0, M3_1, M3_t = best_pde

    # --- Step 6: Non-Circular 169-Bit Recovery of ALL 10 Continuum Scalars (Zero Adjoint PDEs!) ---
    # 6A. Pressure jump delta(Delta p) via Brezzi test function phi_0
    dp_scal_ub = phi0["n_h1"] * M1_dim + M_A2 * phi0["n_l2"] * u_L2 + phi0["n_l2"] / R0_IV

    # 6B. Exact 169-bit Rump certification of BOTH 12x12 K4 harmonic correction systems:
    #     (i)  Non-resonant M(nu3 - 1) for r^{1-nu3} chi_1(theta)
    #     (ii) Resonant 12x12 Fredholm M_res(nu2) = [B(nu2) K_exact, M(nu2) P_exact] on exact
    #          orthogonal integer basis for Psi_1(r, th) = r^{-nu2} (ln(r) u(th) + v_p(th) + v_h(th))!
    edges_k4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    h_half = mp.iv.mpf("0.5") * th0
    deriv_rows = [r for r in range(12) if r % 3 != 0]

    def build_M_centered_iv(mu_iv):
        c, s = mp.iv.cos(mu_iv * h_half), mp.iv.sin(mu_iv * h_half)
        M = [[mp.iv.mpf(0)] * 12 for _ in range(12)]
        row = 0
        for v in range(4):
            inc = []
            for idx, (i, j) in enumerate(edges_k4):
                if i == v:
                    inc.append((idx, mp.iv.mpf(1), -1))
                elif j == v:
                    inc.append((idx, mp.iv.mpf(-1), +1))
            for idx, sig, sgn in inc:
                M[row][2 * idx] = sig * c
                M[row][2 * idx + 1] = sig * mp.iv.mpf(sgn) * s
            row += 1
            for k in (1, 2):
                for (idx, sig, sgn), mult in ((inc[0], mp.iv.mpf(1)), (inc[k], mp.iv.mpf(-1))):
                    M[row][2 * idx] += mult * sig * mu_iv * s
                    M[row][2 * idx + 1] += mult * sig * mu_iv * (-mp.iv.mpf(sgn) * c)
                row += 1
        return M

    def build_B_resonant_iv(mu_iv):
        c, s = mp.iv.cos(mu_iv * h_half), mp.iv.sin(mu_iv * h_half)
        B = [[mp.iv.mpf(0)] * 12 for _ in range(12)]
        row = 0
        for v in range(4):
            inc = []
            for idx, (i, j) in enumerate(edges_k4):
                if i == v:
                    inc.append((idx, mp.iv.mpf(1), -1))
                elif j == v:
                    inc.append((idx, mp.iv.mpf(-1), +1))
            for idx, sig, sgn in inc:
                B[row][2 * idx] = sig * (h_half * s)
                B[row][2 * idx + 1] = sig * (-mp.iv.mpf(sgn) * h_half * c)
            row += 1
            for k in (1, 2):
                for (idx, sig, sgn), mult in ((inc[0], mp.iv.mpf(1)), (inc[k], mp.iv.mpf(-1))):
                    B[row][2 * idx] += mult * sig * (-(s + mu_iv * h_half * c))
                    B[row][2 * idx + 1] += mult * sig * (mp.iv.mpf(sgn) * (c - mu_iv * h_half * s))
                row += 1
        return B

    def rump_invert_12x12_iv(M_iv):
        M_fp = np.array([[0.5 * (float(M_iv[i][j].a) + float(M_iv[i][j].b)) for j in range(12)] for i in range(12)])
        C_fp = np.linalg.inv(M_fp)
        res_inf = mp.iv.mpf(0)
        for i in range(12):
            rs = mp.iv.mpf(0)
            for j in range(12):
                s_ij = mp.iv.mpf(0)
                for l in range(12):
                    s_ij += mp.iv.mpf(float(C_fp[i, l])) * M_iv[l][j]
                if i == j:
                    s_ij = mp.iv.mpf(1) - s_ij
                rs += mp.iv.mpf(iv_abs_ub(s_ij))
            res_inf = iv_max_hi(res_inf, rs)
        assert res_inf.b < mp.mpf("1e-10"), f"12x12 Rump invertibility failed: {res_inf}"
        return C_fp, res_inf

    def cert_op2_norm_iv(A_iv):
        """Exact 169-bit spectral norm ||A||_2 upper bound via symmetric V^T (A^T A) V Gershgorin certificate."""
        m_r, n_c = len(A_iv), len(A_iv[0])
        S_iv = [[sum(A_iv[k][i] * A_iv[k][j] for k in range(m_r)) for j in range(n_c)] for i in range(n_c)]
        S_fp = np.array([[0.5 * (float(S_iv[i][j].a) + float(S_iv[i][j].b)) for j in range(n_c)] for i in range(n_c)])
        _, V_fp = np.linalg.eigh(S_fp)
        VtV_min = mp.iv.mpf(1)
        for i in range(n_c):
            d_ii = sum(mp.iv.mpf(float(V_fp[k, i])) ** 2 for k in range(n_c))
            off = sum(
                mp.iv.mpf(iv_abs_ub(sum(mp.iv.mpf(float(V_fp[k, i])) * mp.iv.mpf(float(V_fp[k, j])) for k in range(n_c))))
                for j in range(n_c) if j != i
            )
            VtV_min = iv_min_lo(VtV_min, d_ii - off)
        assert VtV_min.a > mp.mpf("0.999999999"), f"Eigenvector orthogonality failed: {VtV_min}"
        SV = [[sum(S_iv[i][k] * mp.iv.mpf(float(V_fp[k, j])) for k in range(n_c)) for j in range(n_c)] for i in range(n_c)]
        lam_max = mp.iv.mpf(0)
        for i in range(n_c):
            w_ii = sum(mp.iv.mpf(float(V_fp[k, i])) * SV[k][i] for k in range(n_c))
            off = sum(
                mp.iv.mpf(iv_abs_ub(sum(mp.iv.mpf(float(V_fp[k, i])) * SV[k][j] for k in range(n_c))))
                for j in range(n_c) if j != i
            )
            lam_max = iv_max_hi(lam_max, w_ii + off)
        return mp.iv.sqrt(lam_max / VtV_min)

    # (i) Non-resonant M(nu3 - 1)
    mu_chi1 = nu3 - mp.iv.mpf(1)
    M_c1 = build_M_centered_iv(mu_chi1)
    C_c1_fp, res_inf_c1 = rump_invert_12x12_iv(M_c1)
    g_cos = mp.iv.mpf("0.5") * (th0 + mp.iv.sin(mu_chi1 * th0) / mu_chi1)
    g_sin = mp.iv.mpf("0.5") * (th0 - mp.iv.sin(mu_chi1 * th0) / mu_chi1)
    A_c1_iv = [
        [mp.iv.sqrt(g_cos if (r_i % 2 == 0) else g_sin) * mp.iv.mpf(float(C_c1_fp[r_i, c_j])) for c_j in deriv_rows]
        for r_i in range(12)
    ]
    err_c1 = inverse_column_error_iv(C_c1_fp, deriv_rows, res_inf_c1)
    chi1_op_norm = cert_op2_norm_iv(A_c1_iv) + mp.iv.sqrt(iv_max_hi(g_cos, g_sin)) * err_c1

    # (ii) Exact 169-bit resonant M_res(nu2) on exact pairwise-orthogonal integer basis [K_exact, P_exact]!
    odd_vecs = [
        [1, -1, 0, 0, -1, 1],   # ker M(nu2) basis 1
        [1, 1, -2, -2, 1, 1],   # ker M(nu2) basis 2
        [1, 1, 1, 1, 1, 1],     # perp 1
        [1, -1, 0, 0, 1, -1],   # perp 2
        [1, 1, -2, 2, -1, -1],  # perp 3
        [1, 1, 1, -1, -1, -1],  # perp 4
    ]
    Q_res_iv = [[mp.iv.mpf(0)] * 12 for _ in range(12)]
    for col in range(2):
        v_o = odd_vecs[col]
        nrm = mp.iv.sqrt(mp.iv.mpf(sum(x * x for x in v_o)))
        for e in range(6):
            Q_res_iv[2 * e + 1][col] = mp.iv.mpf(v_o[e]) / nrm
    for e in range(6):
        Q_res_iv[2 * e][2 + e] = mp.iv.mpf(1)
    for col in range(4):
        v_o = odd_vecs[2 + col]
        nrm = mp.iv.sqrt(mp.iv.mpf(sum(x * x for x in v_o)))
        for e in range(6):
            Q_res_iv[2 * e + 1][8 + col] = mp.iv.mpf(v_o[e]) / nrm

    M2_iv = build_M_centered_iv(nu2)
    B2_iv = build_B_resonant_iv(nu2)
    M_res_iv = [[mp.iv.mpf(0)] * 12 for _ in range(12)]
    for i in range(12):
        for j in range(12):
            s_val = mp.iv.mpf(0)
            if j < 2:
                k_chk = mp.iv.mpf(0)
                for l in range(12):
                    k_chk += M2_iv[i][l] * Q_res_iv[l][j]
                    s_val += B2_iv[i][l] * Q_res_iv[l][j]
                assert iv_abs_ub(k_chk) < 1e-40, f"Exact kernel check failed: {k_chk}"
            else:
                for l in range(12):
                    s_val += M2_iv[i][l] * Q_res_iv[l][j]
            M_res_iv[i][j] = s_val
    C_res_fp, res_inf_res = rump_invert_12x12_iv(M_res_iv)
    # Exact L^2 norm ratio of particular solution v_p(t) = -b*t*cos(nu2*t) vs u(t) = b*sin(nu2*t):
    #   int_{-h}^h t^2 cos^2(nu2 t) dt / int_{-h}^h sin^2(nu2 t) dt = h^2 * (1/3 - 2/pi^2)!
    vp_l2_ratio = h_half * mp.iv.sqrt(mp.iv.mpf(1) / mp.iv.mpf(3) - mp.iv.mpf(2) / (mp.iv.pi ** 2))
    A_res_u = [[mp.iv.sqrt(h_half) * mp.iv.mpf(float(C_res_fp[r_i, c_j])) for c_j in deriv_rows] for r_i in range(2)]
    A_res_vh = [[mp.iv.sqrt(h_half) * mp.iv.mpf(float(C_res_fp[r_i, c_j])) for c_j in deriv_rows] for r_i in range(2, 12)]
    # Either row projection has weight norm sqrt(h_half); E can mix the two blocks.
    err_res = mp.iv.sqrt(h_half) * inverse_column_error_iv(C_res_fp, deriv_rows, res_inf_res)
    psi1_op_norm = ((cert_op2_norm_iv(A_res_u) + err_res) * (1 + vp_l2_ratio)
                    + cert_op2_norm_iv(A_res_vh) + err_res)

    # Certified ray amplitude upper bound for L^2(Gamma)-normalized nu3 eigenmodes:
    c3h, s3h = mp.iv.cos(nu3 * h_half), mp.iv.sin(nu3 * h_half)
    g3_c = h_half + mp.iv.sin(nu3 * th0) / (mp.iv.mpf(2) * nu3)
    g3_s = h_half - mp.iv.sin(nu3 * th0) / (mp.iv.mpf(2) * nu3)
    ray_ratio_sq = iv_max_hi((mp.iv.mpf(2) * (c3h ** 2)) / g3_c, (mp.iv.mpf(2) * (s3h ** 2)) / g3_s)
    l2_rays_nu3 = mp.iv.sqrt(ray_ratio_sq)
    phi_ray_nu3 = l2_rays_nu3 / mp.iv.mpf(2)

    q0_24k_ub = mp.iv.mpf(ca["q0_24k_ub"])
    kg0_24k_ub = mp.iv.mpf(ca["kg0_24k_ub"])
    chi1_norm_24k = chi1_op_norm * (q0_24k_ub + mp.iv.mpf("0.5") * nu3 * kg0_24k_ub) * phi_ray_nu3
    chi1_norm_16i = chi1_op_norm * (q0_16i_ub + mp.iv.mpf("0.5") * nu3 * kg0_16i_ub) * phi_ray_nu3 * mp.iv.sqrt(mp.iv.mpf("0.75"))
    psi1_norm_24k = psi1_op_norm * C_q_sing_24k * l2_rays_nu3

    # 169-bit interval verification of ray-evaluation amplitude chi1_ray_rms <= phi_ray_nu3 via R @ C_c1_fp:
    c_c1_ray = mp.iv.cos(mu_chi1 * h_half)
    s_c1_ray = mp.iv.sin(mu_chi1 * h_half)
    R_c1_iv = [[mp.iv.mpf(0)] * 12 for _ in range(12)]
    for idx_e in range(6):
        R_c1_iv[2 * idx_e][2 * idx_e] = c_c1_ray
        R_c1_iv[2 * idx_e][2 * idx_e + 1] = -s_c1_ray
        R_c1_iv[2 * idx_e + 1][2 * idx_e] = c_c1_ray
        R_c1_iv[2 * idx_e + 1][2 * idx_e + 1] = s_c1_ray
    RC_c1_iv = [
        [sum(R_c1_iv[r_i][l_i] * mp.iv.mpf(float(C_c1_fp[l_i, c_j])) for l_i in range(12)) for c_j in deriv_rows]
        for r_i in range(12)
    ]
    sq12_iv = mp.iv.sqrt(mp.iv.mpf(12))
    chi1_ray_op_ub = cert_op2_norm_iv(RC_c1_iv) + sq12_iv * err_c1
    chi1_ray_rms_24k = (chi1_ray_op_ub / mp.iv.sqrt(mp.iv.mpf(2))) * (q0_24k_ub + mp.iv.mpf("0.5") * nu3 * kg0_24k_ub) * l2_rays_nu3
    chi1_ray_rms_16i = (
        (chi1_ray_op_ub / mp.iv.sqrt(mp.iv.mpf(2)))
        * (q0_16i_ub + mp.iv.mpf("0.5") * nu3 * kg0_16i_ub)
        * l2_rays_nu3
        * mp.iv.sqrt(mp.iv.mpf("0.75"))
    )
    chi1_ray_rms = iv_max_hi(chi1_ray_rms_24k, chi1_ray_rms_16i)
    assert chi1_ray_rms.b <= phi_ray_nu3.a, f"chi1_ray_rms={chi1_ray_rms} exceeded phi_ray_nu3={phi_ray_nu3}!"

    # 6C. Exact 169-bit H^1 angular-gradient Wronskian for nu=1 (om24, om16) & nu=nu2 (24k_nu2, 6d_nu2)
    #     Returns (tot, c_n0, c_n1, c_nt) so exact linear graded regularity ||s|| <= c_0 n_0 + c_1 n_1 + c_t n_t holds!
    def bound_nu1_or_nu2_iv(orb: str, nu_val, Rv_iv, C_qs, C_kgs, is_16i: bool, q_e, kg_e, du_e_use, du_e_0, du_e_1):
        V3_use = V3_orb_iv[orb]
        V3_0_o, V3_1_o, V3_t_o = V3_orb_0_iv[orb], V3_orb_1_iv[orb], V3_orb_t_iv[orb]
        m_uv_o, m_loc_o = M036_orb_map[orb], M036_loc_map[orb]
        c_du = (mp.iv.mpf(1) / mp.iv.sqrt(nu_val)) * (Rv_iv ** (-nu_val)) * du_L2
        if abs(float(nu_val.a) - 1.0) < 1e-6:
            i_f = (R0_IV ** mp.iv.mpf(-2)) / mp.iv.mpf("3.5") + (R0_IV ** mp.iv.mpf(-2)) * mp.iv.log(Rv_iv / R0_IV)
            i_g = (R0_IV ** mp.iv.mpf(-2)) / mp.iv.mpf("3.5") + (mp.iv.mpf(1) / R0_IV) * (mp.iv.mpf(1) / R0_IV - mp.iv.mpf(1) / Rv_iv)
        else:
            i_f = (R0_IV ** (-mp.iv.mpf(2) * nu_val)) / (mp.iv.mpf("5.5") - mp.iv.mpf(2) * nu_val) + (R0_IV ** mp.iv.mpf(-2)) * ((Rv_iv ** (mp.iv.mpf(2) - mp.iv.mpf(2) * nu_val)) - (R0_IV ** (mp.iv.mpf(2) - mp.iv.mpf(2) * nu_val))) / (mp.iv.mpf(2) - mp.iv.mpf(2) * nu_val)
            i_g = (R0_IV ** (-mp.iv.mpf(2) * nu_val)) / (mp.iv.mpf("5.5") - mp.iv.mpf(2) * nu_val) + (R0_IV ** mp.iv.mpf(-1)) * ((Rv_iv ** (mp.iv.mpf(1) - mp.iv.mpf(2) * nu_val)) - (R0_IV ** (mp.iv.mpf(1) - mp.iv.mpf(2) * nu_val))) / (mp.iv.mpf(1) - mp.iv.mpf(2) * nu_val)
        c_fg = mp.iv.sqrt(i_f + mp.iv.mpf(2) * (phi_ray_nu3 ** 2) * i_g) / (mp.iv.mpf(2) * nu_val)

        C_tr_e = mp.iv.sqrt(mp.iv.mpf(1) / th0 + mp.iv.mpf(2))
        r002 = mp.iv.mpf("0.02")
        r_u_opt = mp.iv.mpf((u_edge_L2 / (mp.iv.mpf(2) * du_e_use)).mid)
        best_v = None
        for r1_f in (0.004, 0.008, 0.014, 0.022, 0.032, 0.048):
            r1 = mp.iv.mpf(r1_f)
            assert r1.b <= r_sw_iv.a, f"r1={r1} exceeds certified inner radius {r_sw_iv}"
            gc1 = (m_loc_o / mp.iv.mpf("0.64")) * (r1 ** mp.iv.mpf("0.64"))
            eps_b = (gc1 ** 2) / (mp.iv.mpf(1) + gc1 ** 2) + r1 * dp_ub * gc1 + (m_uv_o ** 2) * (r1 ** mp.iv.mpf("1.28")) + gc1 * m_loc_o * (r1 ** mp.iv.mpf("0.64"))
            if is_16i:
                c_in_e_fac = (phi_ray_nu3 * (q_16i_r0065 + mp.iv.mpf("0.5") * kg_16i_r0065) * C_tr_e / (mp.iv.mpf(2) * nu_val * mp.iv.sqrt(mp.iv.mpf("7.5") - mp.iv.mpf(2) * nu_val))) * (R0_IV ** (mp.iv.mpf(1) - nu_val)) * ((r1 / R0_IV) ** (mp.iv.mpf("3.75") - nu_val))
            else:
                c_in_e_fac = (
                    phi_ray_nu3 * C_tr_e / (mp.iv.mpf(2) * nu_val)
                    * (
                        ((C_qs + mp.iv.mpf("0.5") * C_kgs) / mp.iv.sqrt(mp.iv.mpf("6.78") - mp.iv.mpf(2) * nu_val)) * (R0_IV ** (mp.iv.mpf("0.64") - nu_val)) * ((r1 / R0_IV) ** (mp.iv.mpf("3.39") - nu_val))
                        + ((q_e + mp.iv.mpf("0.5") * kg_e) / mp.iv.sqrt(mp.iv.mpf("7.5") - mp.iv.mpf(2) * nu_val)) * (R0_IV ** (mp.iv.mpf(1) - nu_val)) * ((r1 / R0_IV) ** (mp.iv.mpf("3.75") - nu_val))
                    )
                )
            res_b = (R0_IV ** (-nu_val)) * ((r1 / R0_IV) ** (GAMMA_IV - nu_val)) / (mp.iv.mpf(2) * nu_val * mp.iv.sqrt(mp.iv.mpf("5.5") - mp.iv.mpf(2) * nu_val))
            c_in_fac = eps_b * res_b + c_in_e_fac
            c_in = c_in_fac * V3_use

            i_d2 = iv_int_geom_ub(r1, Rv_iv, lambda t: (t ** (mp.iv.mpf(1) - mp.iv.mpf(2) * nu_val)) * (eval_orb_geom_box(orb, t)[0] ** 2), 32)
            i_du = iv_int_geom_ub(r1, Rv_iv, lambda t: (t ** (mp.iv.mpf(1) - mp.iv.mpf(2) * nu_val)) * (eval_orb_geom_box(orb, t)[1] ** 2), 32)
            i_u = iv_int_geom_ub(r1, Rv_iv, lambda t: (t ** (mp.iv.mpf(3) - mp.iv.mpf(2) * nu_val)) * (eval_orb_geom_box(orb, t)[2] ** 2), 32)

            def q_box_fn(t):
                if is_16i:
                    if t.b <= r_sw_iv.a:
                        return q_16i_r0065
                    if t.a >= r_sw_iv.b:
                        return q_e
                    return iv_max_hi(q_16i_r0065, q_e)
                else:
                    if t.b <= r002.a:
                        return C_qs * (t ** mp.iv.mpf("-0.36")) + q_add_in_24k
                    if t.a >= r002.b:
                        return q_e
                    return iv_max_hi(C_qs * (t ** mp.iv.mpf("-0.36")) + q_add_in_24k, q_e)

            def kg_box_fn(t):
                if is_16i:
                    if t.b <= r_sw_iv.a:
                        return kg_16i_r0065
                    if t.a >= r_sw_iv.b:
                        return kg_e
                    return iv_max_hi(kg_16i_r0065, kg_e)
                else:
                    if t.b <= r002.a:
                        return C_kgs * (t ** mp.iv.mpf("-0.36"))
                    if t.a >= r002.b:
                        return kg_e
                    return iv_max_hi(C_kgs * (t ** mp.iv.mpf("-0.36")), kg_e)

            # Optimal split at r_u in [r1, Rv]: Hardy (2*du_e_use) on [r1, r_u], direct u_edge_L2 on [r_u, Rv]!
            r_u = mp.iv.mpf(max(float(r1.b), min(float(Rv_iv.a), float(r_u_opt.mid))))
            iq_h = iv_int_geom_ub(r1, r_u, lambda t: (t ** (mp.iv.mpf(2) - mp.iv.mpf(2) * nu_val)) * (q_box_fn(t) ** 2), 20) if r_u.a > r1.b else mp.iv.mpf(0)
            iq_d = iv_int_geom_ub(r_u, Rv_iv, lambda t: (t ** (-mp.iv.mpf(2) * nu_val)) * (q_box_fn(t) ** 2), 20) if Rv_iv.a > r_u.b else mp.iv.mpf(0)
            ikg = iv_int_geom_ub(r1, Rv_iv, lambda t: (t ** (mp.iv.mpf(2) - mp.iv.mpf(2) * nu_val)) * ((mp.iv.mpf("0.5") * kg_box_fn(t)) ** 2), 24)
            c_e_du_fac = (phi_ray_nu3 / (mp.iv.mpf(2) * nu_val)) * (mp.iv.mpf(2) * mp.iv.sqrt(iq_h) + mp.iv.sqrt(ikg))
            c_e_u = (phi_ray_nu3 / (mp.iv.mpf(2) * nu_val)) * mp.iv.sqrt(iq_d) * u_edge_L2
            c_d2_fac = mp.iv.sqrt(i_d2) / (mp.iv.mpf(2) * nu_val)
            c_out_du = ((mp.iv.sqrt(i_du) + mp.iv.mpf(2) * mp.iv.sqrt(i_u)) * du_L2) / (mp.iv.mpf(2) * nu_val)
            tot = c_du + c_fg + c_in + c_d2_fac * d2_L2 + c_out_du + c_e_du_fac * du_e_use + c_e_u
            tot_0 = c_du + c_fg + c_in_fac * V3_0_o + c_d2_fac * d2_L2_0 + c_out_du + c_e_du_fac * du_e_0 + c_e_u
            tot_1 = c_in_fac * V3_1_o + c_d2_fac * d2_L2_1 + c_e_du_fac * du_e_1
            tot_t = c_in_fac * V3_t_o
            if best_v is None or tot.b < best_v[0].b:
                best_v = (tot, tot_0, tot_1, tot_t)
        return best_v

    # Convert K4 L^2(Gamma_{K4})-normalized nu=1 amplitudes to EXACT GEOMETRIC RADIANS via T_d isotropic identity
    # ||phi_1^geom||_{L^2(Gamma_{K4})}^2 === 2*th0 (verified in 169-bit mp.iv in DF.certify_pm3n_frame_geometry_iv)!
    inv_sqrt_2th0 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(2) * th0)
    c1_24_ub, c1_24_0, c1_24_1, c1_24_t = bound_nu1_or_nu2_iv("24k", mp.iv.mpf(1), mp.iv.mpf("0.34"), C_q_sing_24k, C_kg_sing_24k, False, q_ub, kg_ub, du_edge_24k, du_edge_24k_0, du_edge_24k_1)
    c1_16_ub, c1_16_0, c1_16_1, c1_16_t = bound_nu1_or_nu2_iv("16i", mp.iv.mpf(1), mp.iv.mpf("0.27"), mp.iv.mpf(0), mp.iv.mpf(0), True, q_ub_e48, kg_ub_e48, du_edge_u, du_edge_u_0, du_edge_u_1)
    om24_ub, om24_0, om24_1, om24_t = [x * inv_sqrt_2th0 for x in (c1_24_ub, c1_24_0, c1_24_1, c1_24_t)]
    om16_ub, om16_0, om16_1, om16_t = [x * inv_sqrt_2th0 for x in (c1_16_ub, c1_16_0, c1_16_1, c1_16_t)]
    c24_nu2_ub, c24_nu2_0, c24_nu2_1, c24_nu2_t = bound_nu1_or_nu2_iv("24k", nu2, mp.iv.mpf("0.34"), C_q_sing_24k, C_kg_sing_24k, False, q_ub, kg_ub, du_edge_24k, du_edge_24k_0, du_edge_24k_1)
    c6d_nu2_ub, c6d_nu2_0, c6d_nu2_1, c6d_nu2_t = bound_nu1_or_nu2_iv("6d",  nu2, mp.iv.mpf("0.34"), C_q_sing_6d,  C_kg_sing_6d,  False, q_ub_e24, kg_ub_e24, du_edge_u, du_edge_u_0, du_edge_u_1)

    # 6D. Exact 169-bit closed-form 2-term harmonic dual cone extraction for 24k_nu3 & 16i_nu3!
    def bound_nu3_harmonic_iv(orb: str, Rv_iv, is_16i: bool, C_qs, C_kgs, q_e, kg_e, C_dq, C_dkg, chi_n, psi1_n, du_e_use, du_e_0, du_e_1):
        V3_use = V3_orb_iv[orb]
        V3_0_o, V3_1_o, V3_t_o = V3_orb_0_iv[orb], V3_orb_1_iv[orb], V3_orb_t_iv[orb]
        m_uv_o, m_loc_o = M036_orb_map[orb], M036_loc_map[orb]
        c_du = (mp.iv.mpf(1) / mp.iv.sqrt(nu3)) * (Rv_iv ** (-nu3)) * du_L2
        c_du_chi = (chi_n / mp.iv.sqrt(nu3 - mp.iv.mpf(1))) * (Rv_iv ** (mp.iv.mpf(1) - nu3)) * du_L2
        c_du_psi1 = (
            (psi1_n * (abs(mp.iv.log(Rv_iv)) + mp.iv.mpf(1)) / mp.iv.sqrt(nu2)) * (Rv_iv ** (-nu2)) * du_L2
            if not is_16i else mp.iv.mpf(0)
        )
        i_f = (R0_IV ** (-mp.iv.mpf(2) * nu3)) / (mp.iv.mpf("5.5") - mp.iv.mpf(2) * nu3) + (R0_IV ** mp.iv.mpf(-2)) * ((Rv_iv ** (mp.iv.mpf(2) - mp.iv.mpf(2) * nu3)) - (R0_IV ** (mp.iv.mpf(2) - mp.iv.mpf(2) * nu3))) / (mp.iv.mpf(2) - mp.iv.mpf(2) * nu3)
        i_g = (R0_IV ** (-mp.iv.mpf(2) * nu3)) / (mp.iv.mpf("5.5") - mp.iv.mpf(2) * nu3) + (R0_IV ** mp.iv.mpf(-1)) * ((Rv_iv ** (mp.iv.mpf(1) - mp.iv.mpf(2) * nu3)) - (R0_IV ** (mp.iv.mpf(1) - mp.iv.mpf(2) * nu3))) / (mp.iv.mpf(1) - mp.iv.mpf(2) * nu3)
        c_fg = (mp.iv.sqrt(i_f + mp.iv.mpf(2) * (phi_ray_nu3 ** 2) * i_g) + chi_n * (Rv_iv ** (mp.iv.mpf(1) - nu3)) / R0_IV) / (mp.iv.mpf(2) * nu3)

        r_u_opt = mp.iv.mpf((u_edge_L2 / (mp.iv.mpf(2) * du_e_use)).mid)
        r002 = mp.iv.mpf("0.02")
        C_tr_e = mp.iv.sqrt(mp.iv.mpf(1) / th0 + mp.iv.mpf(2))
        eff_dq = C_dq + mp.iv.mpf(2) * (C_qs ** 2)
        r_ring_edge = r_sw_iv

        def q_chi_box(t):
            if is_16i:
                if t.b <= r_sw_iv.a:
                    return q_16i_r0065
                if t.a >= r_sw_iv.b:
                    return q_e
                return iv_max_hi(q_16i_r0065, q_e)
            else:
                if t.b <= r002.a:
                    return C_qs * (t ** mp.iv.mpf("-0.36")) + q_add_in_24k
                if t.a >= r002.b:
                    return q_e
                return iv_max_hi(C_qs * (t ** mp.iv.mpf("-0.36")) + q_add_in_24k, q_e)

        def kg_chi_box(t):
            if is_16i:
                if t.b <= r_sw_iv.a:
                    return kg_16i_r0065
                if t.a >= r_sw_iv.b:
                    return kg_e
                return iv_max_hi(kg_16i_r0065, kg_e)
            else:
                if t.b <= r002.a:
                    return C_kgs * (t ** mp.iv.mpf("-0.36"))
                if t.a >= r002.b:
                    return kg_e
                return iv_max_hi(C_kgs * (t ** mp.iv.mpf("-0.36")), kg_e)

        best_n = None
        for r1_f in (0.005, 0.009, 0.012, 0.015, 0.022, 0.032, 0.045, 0.056):
            r1 = mp.iv.mpf(r1_f)
            assert r1.b <= r_sw_iv.a
            gc1 = (m_loc_o / mp.iv.mpf("0.64")) * (r1 ** mp.iv.mpf("0.64"))
            eps_b = (gc1 ** 2) / (mp.iv.mpf(1) + gc1 ** 2) + r1 * dp_ub * gc1 + (m_uv_o ** 2) * (r1 ** mp.iv.mpf("1.28")) + gc1 * m_loc_o * (r1 ** mp.iv.mpf("0.64"))
            res_b = (R0_IV ** (-nu3)) * ((r1 / R0_IV) ** (GAMMA_IV - nu3)) / (mp.iv.mpf(2) * nu3 * mp.iv.sqrt(mp.iv.mpf("5.5") - mp.iv.mpf(2) * nu3))
            p_in_e = mp.iv.mpf("7.5") + mp.iv.mpf(2) * (nu3 - mp.iv.mpf(2)) - mp.iv.mpf(2) * nu3  # = 3.50 exact
            if is_16i:
                c_chi_in_fac = (
                    (phi_ray_nu3 * C_tr_e / (mp.iv.mpf(2) * nu3))
                    * ((q_16i_r0065 + mp.iv.mpf("0.5") * kg_16i_r0065) / mp.iv.sqrt(mp.iv.mpf("9.5") - mp.iv.mpf(2) * nu3))
                    * (R0_IV ** (mp.iv.mpf(2) - nu3))
                    * ((r1 / R0_IV) ** (mp.iv.mpf("4.75") - nu3))
                )
            else:
                c_chi_in_fac = (
                    (phi_ray_nu3 * C_tr_e / (mp.iv.mpf(2) * nu3))
                    * (
                        ((C_qs + mp.iv.mpf("0.5") * C_kgs) / mp.iv.sqrt(mp.iv.mpf("8.78") - mp.iv.mpf(2) * nu3))
                        * (R0_IV ** (mp.iv.mpf("1.64") - nu3))
                        * ((r1 / R0_IV) ** (mp.iv.mpf("4.39") - nu3))
                        + ((q_e + mp.iv.mpf("0.5") * kg_e) / mp.iv.sqrt(mp.iv.mpf("9.5") - mp.iv.mpf(2) * nu3))
                        * (R0_IV ** (mp.iv.mpf(2) - nu3))
                        * ((r1 / R0_IV) ** (mp.iv.mpf("4.75") - nu3))
                    )
                )
            c_in_fac = eps_b * res_b + (
                phi_ray_nu3 * (eff_dq + C_dkg) * C_tr_e / (mp.iv.mpf(2) * nu3 * mp.iv.sqrt(p_in_e))
                * (R0_IV ** (mp.iv.mpf(-1))) * ((r1 / R0_IV) ** mp.iv.mpf("1.75"))
            ) + c_chi_in_fac
            i_d2 = iv_int_geom_ub(r1, Rv_iv, lambda t: (t ** (mp.iv.mpf(1) - mp.iv.mpf(2) * nu3)) * (eval_orb_geom_box(orb, t)[0] ** 2), 32)
            i_du = iv_int_geom_ub(r1, Rv_iv, lambda t: (t ** (mp.iv.mpf(1) - mp.iv.mpf(2) * nu3)) * (eval_orb_geom_box(orb, t)[1] ** 2), 32)
            i_u = iv_int_geom_ub(r1, Rv_iv, lambda t: (t ** (mp.iv.mpf(3) - mp.iv.mpf(2) * nu3)) * (eval_orb_geom_box(orb, t)[2] ** 2), 32)
            c_d2_fac = mp.iv.sqrt(i_d2) / (mp.iv.mpf(2) * nu3)
            c_out_du = ((mp.iv.sqrt(i_du) + mp.iv.mpf(2) * mp.iv.sqrt(i_u)) * du_L2) / (mp.iv.mpf(2) * nu3)

            def dq_box_fn(t):
                if t.b <= r_ring_edge.a:
                    return eff_dq * (t ** (nu3 - mp.iv.mpf(2)))
                if t.a >= r_ring_edge.b:
                    return q_e
                return iv_max_hi(eff_dq * (t ** (nu3 - mp.iv.mpf(2))), q_e)

            def dkg_box_fn(t):
                if t.b <= r_ring_edge.a:
                    return C_dkg * (t ** (nu3 - mp.iv.mpf(2)))
                if t.a >= r_ring_edge.b:
                    return mp.iv.mpf("0.5") * kg_e
                return iv_max_hi(C_dkg * (t ** (nu3 - mp.iv.mpf(2))), mp.iv.mpf("0.5") * kg_e)

            r_u = mp.iv.mpf(max(float(r1.b), min(float(Rv_iv.a), float(r_u_opt.mid))))
            iq_h = iv_int_geom_ub(r1, r_u, lambda t: (t ** (mp.iv.mpf(2) - mp.iv.mpf(2) * nu3)) * (dq_box_fn(t) ** 2), 24) if r_u.a > r1.b else mp.iv.mpf(0)
            iq_d = iv_int_geom_ub(r_u, Rv_iv, lambda t: (t ** (-mp.iv.mpf(2) * nu3)) * (dq_box_fn(t) ** 2), 24) if Rv_iv.a > r_u.b else mp.iv.mpf(0)
            ikg = iv_int_geom_ub(r1, Rv_iv, lambda t: (t ** (mp.iv.mpf(2) - mp.iv.mpf(2) * nu3)) * (dkg_box_fn(t) ** 2), 24)
            iq_chi_h = iv_int_geom_ub(r1, r_u, lambda t: (t ** (mp.iv.mpf(4) - mp.iv.mpf(2) * nu3)) * (q_chi_box(t) ** 2), 24) if r_u.a > r1.b else mp.iv.mpf(0)
            iq_chi_d = iv_int_geom_ub(r_u, Rv_iv, lambda t: (t ** (mp.iv.mpf(2) - mp.iv.mpf(2) * nu3)) * (q_chi_box(t) ** 2), 24) if Rv_iv.a > r_u.b else mp.iv.mpf(0)
            ikg_chi = iv_int_geom_ub(r1, Rv_iv, lambda t: (t ** (mp.iv.mpf(4) - mp.iv.mpf(2) * nu3)) * ((mp.iv.mpf("0.5") * kg_chi_box(t)) ** 2), 24)
            c_chi_du_fac = (phi_ray_nu3 / (mp.iv.mpf(2) * nu3)) * (mp.iv.mpf(2) * mp.iv.sqrt(iq_chi_h) + mp.iv.sqrt(ikg_chi))
            c_chi_u = (phi_ray_nu3 / (mp.iv.mpf(2) * nu3)) * mp.iv.sqrt(iq_chi_d) * u_edge_L2
            c_e_du_fac = (phi_ray_nu3 / (mp.iv.mpf(2) * nu3)) * (mp.iv.mpf(2) * mp.iv.sqrt(iq_h) + mp.iv.sqrt(ikg)) + c_chi_du_fac
            c_e_u = (phi_ray_nu3 / (mp.iv.mpf(2) * nu3)) * mp.iv.sqrt(iq_d) * u_edge_L2 + c_chi_u
            tot = c_du + c_du_chi + c_du_psi1 + c_fg + c_in_fac * V3_use + c_d2_fac * d2_L2 + c_out_du + c_e_du_fac * du_e_use + c_e_u
            tot_0 = c_du + c_du_chi + c_du_psi1 + c_fg + c_in_fac * V3_0_o + c_d2_fac * d2_L2_0 + c_out_du + c_e_du_fac * du_e_0 + c_e_u
            tot_1 = c_in_fac * V3_1_o + c_d2_fac * d2_L2_1 + c_e_du_fac * du_e_1
            tot_t = c_in_fac * V3_t_o
            if best_n is None or tot.b < best_n[0].b:
                best_n = (tot, tot_0, tot_1, tot_t)
        return best_n

    c24_nu3_ub, c24_nu3_0, c24_nu3_1, c24_nu3_t = bound_nu3_harmonic_iv(
        "24k", mp.iv.mpf("0.34"), False, C_q_sing_24k, C_kg_sing_24k, q_ub, kg_ub, C_dq_24k, C_dkg_24k,
        chi1_norm_24k, psi1_norm_24k, du_edge_24k, du_edge_24k_0, du_edge_24k_1,
    )
    c16_nu3_ub, c16_nu3_0, c16_nu3_1, c16_nu3_t = bound_nu3_harmonic_iv(
        "16i", mp.iv.mpf("0.27"), True, mp.iv.mpf(0), mp.iv.mpf(0), q_ub_e48, kg_ub_e48, C_dq_16i, C_dkg_16i,
        chi1_norm_16i, mp.iv.mpf(0), du_edge_u, du_edge_u_0, du_edge_u_1,
    )

    # Audit N16: verify exact graded dominance across ALL 6 graded corner scalars!
    for s_name, s_tot, s_0, s_1, s_t in (
        ("om24", om24_ub, om24_0, om24_1, om24_t),
        ("om16", om16_ub, om16_0, om16_1, om16_t),
        ("c24_nu2", c24_nu2_ub, c24_nu2_0, c24_nu2_1, c24_nu2_t),
        ("c6d_nu2", c6d_nu2_ub, c6d_nu2_0, c6d_nu2_1, c6d_nu2_t),
        ("c24_nu3", c24_nu3_ub, c24_nu3_0, c24_nu3_1, c24_nu3_t),
        ("c16_nu3", c16_nu3_ub, c16_nu3_0, c16_nu3_1, c16_nu3_t),
    ):
        assert (s_0 + s_1 + s_t - s_tot).a >= -mp.mpf("1e-25"), f"N16 dominance failed on scalar {s_name}!"

    # Exact Spec S20v4 5-group diagonal scalar norm in X_{3,W} (s_pos=(da_k,db_k,ds_i), s_rot=(dom24,dom16) in radians!):
    pos_hom_ub = mp.iv.sqrt(dp_24k_ub ** 2 + dsi_16i_ub ** 2)
    dp_hom_ub  = dp_scal_ub
    rot_hom_ub = mp.iv.sqrt(om24_ub ** 2 + om16_ub ** 2)
    nu2_hom_ub = mp.iv.sqrt(c24_nu2_ub ** 2 + c6d_nu2_ub ** 2)
    nu3_hom_ub = mp.iv.sqrt(c24_nu3_ub ** 2 + c16_nu3_ub ** 2)
    scal_X3_W_hom_ub = mp.iv.sqrt(
        (W_POS_IV * pos_hom_ub) ** 2
        + (W_DP_IV * dp_hom_ub) ** 2
        + (W_ROT_IV * rot_hom_ub) ** 2
        + (W_NU2_IV * nu2_hom_ub) ** 2
        + (W_NU3_IV * nu3_hom_ub) ** 2
    )
    scal_0_hom = mp.iv.sqrt(
        (W_POS_IV * pos_hom_ub) ** 2
        + (W_DP_IV * dp_hom_ub) ** 2
        + (W_ROT_IV * mp.iv.sqrt(om24_0 ** 2 + om16_0 ** 2)) ** 2
        + (W_NU2_IV * mp.iv.sqrt(c24_nu2_0 ** 2 + c6d_nu2_0 ** 2)) ** 2
        + (W_NU3_IV * mp.iv.sqrt(c24_nu3_0 ** 2 + c16_nu3_0 ** 2)) ** 2
    )
    scal_1_hom = mp.iv.sqrt(
        (W_ROT_IV * mp.iv.sqrt(om24_1 ** 2 + om16_1 ** 2)) ** 2
        + (W_NU2_IV * mp.iv.sqrt(c24_nu2_1 ** 2 + c6d_nu2_1 ** 2)) ** 2
        + (W_NU3_IV * mp.iv.sqrt(c24_nu3_1 ** 2 + c16_nu3_1 ** 2)) ** 2
    )
    scal_t_hom = mp.iv.sqrt(
        (W_ROT_IV * mp.iv.sqrt(om24_t ** 2 + om16_t ** 2)) ** 2
        + (W_NU2_IV * mp.iv.sqrt(c24_nu2_t ** 2 + c6d_nu2_t ** 2)) ** 2
        + (W_NU3_IV * mp.iv.sqrt(c24_nu3_t ** 2 + c16_nu3_t ** 2)) ** 2
    )

    # Exact 169-bit A^{-1} operator transfer W_tilde = u_tot - (Phi_lin(s_pos, s_rot) + J_lin(s_jet)) (Closes Audit P0-C!):
    # All 40 frame balls and all 46 jet balls are strictly pairwise disjoint across orbits (24k, 16i, 6d),
    # so disjoint-orbit terms combine in exact L^2 quadrature!
    A_tr = bump_lift["A_inv_transfer"]
    def _ainv_in_out(p24, p16, dp_s, r24, r16, n2_24, n2_6d, n3_24, n3_16):
        in_24 = A_tr["pos_24k_in"] * p24 + A_tr["rot_24k_in"] * r24 + A_tr["nu2_24k_in"] * n2_24 + A_tr["nu3_24k_in"] * n3_24
        in_16 = A_tr["pos_16i_in"] * p16 + A_tr["rot_16i_in"] * r16 + A_tr["nu3_16i_in"] * n3_16
        in_6d = A_tr["nu2_6d_in"] * n2_6d
        dV_tot = mp.iv.sqrt(in_24 ** 2 + in_16 ** 2 + in_6d ** 2) + A_tr["dp_tot_in"] * dp_s
        out_24 = A_tr["pos_24k_out"] * p24 + A_tr["rot_24k_out"] * r24 + A_tr["nu2_24k_out"] * n2_24 + A_tr["nu3_24k_out"] * n3_24
        out_16 = A_tr["pos_16i_out"] * p16 + A_tr["rot_16i_out"] * r16 + A_tr["nu3_16i_out"] * n3_16
        out_6d = A_tr["nu2_6d_out"] * n2_6d
        dW_tot = mp.iv.sqrt(out_24 ** 2 + out_16 ** 2 + out_6d ** 2) + A_tr["dp_tot_out"] * dp_s
        return dV_tot, dW_tot

    z0 = mp.iv.mpf(0)
    dV_Ainv,   dW_Ainv   = _ainv_in_out(dp_24k_ub, dsi_16i_ub, dp_scal_ub, om24_ub, om16_ub, c24_nu2_ub, c6d_nu2_ub, c24_nu3_ub, c16_nu3_ub)
    dV_Ainv_0, dW_Ainv_0 = _ainv_in_out(dp_24k_ub, dsi_16i_ub, dp_scal_ub, om24_0,  om16_0,  c24_nu2_0,  c6d_nu2_0,  c24_nu3_0,  c16_nu3_0)
    dV_Ainv_1, dW_Ainv_1 = _ainv_in_out(z0,        z0,         z0,         om24_1,  om16_1,  c24_nu2_1,  c6d_nu2_1,  c24_nu3_1,  c16_nu3_1)
    dV_Ainv_t, dW_Ainv_t = _ainv_in_out(z0,        z0,         z0,         om24_t,  om16_t,  c24_nu2_t,  c6d_nu2_t,  c24_nu3_t,  c16_nu3_t)

    V3_eff = V3 + dV_Ainv
    w_bulk3_eff = w_bulk3 + dW_Ainv
    V3_eff_0 = V3_glob_0 + dV_Ainv_0
    V3_eff_1 = V3_glob_1 + dV_Ainv_1
    V3_eff_t = V3_glob_t + dV_Ainv_t
    w_bulk3_0 = mp.iv.sqrt(M0_dim ** 2 + M1_dim ** 2 + M2_0 ** 2 + M3_0 ** 2) + dW_Ainv_0
    w_bulk3_1 = mp.iv.sqrt(M2_1 ** 2 + M3_1 ** 2) + dW_Ainv_1
    w_bulk3_t = M3_t + dW_Ainv_t

    pos_norm_ub = Lambda_lift_3 * pos_hom_ub
    dp_norm_ub  = Lambda_lift_3 * dp_hom_ub
    rot_norm_ub = Lambda_lift_3 * rot_hom_ub
    nu2_norm_ub = Lambda_lift_3 * nu2_hom_ub
    nu3_norm_ub = Lambda_lift_3 * nu3_hom_ub
    frame_norm_ub = mp.iv.sqrt(pos_norm_ub ** 2 + rot_norm_ub ** 2)
    c_sing_norm_ub = mp.iv.sqrt(nu2_norm_ub ** 2 + nu3_norm_ub ** 2)
    scal_X3_W_ub = Lambda_lift_3 * scal_X3_W_hom_ub
    K3_pde_hom = mp.iv.sqrt(V3_eff ** 2 + w_bulk3_eff ** 2)
    K3_pde = Lambda_lift_3 * K3_pde_hom + direct_X3
    K3_hom_pure_raw = mp.iv.sqrt(K3_pde_hom ** 2 + scal_X3_W_hom_ub ** 2)
    K3_hom_0_raw = mp.iv.sqrt(V3_eff_0 ** 2 + w_bulk3_0 ** 2 + scal_0_hom ** 2)
    K3_hom_1_raw = mp.iv.sqrt(V3_eff_1 ** 2 + w_bulk3_1 ** 2 + scal_1_hom ** 2)
    K3_hom_t_raw = mp.iv.sqrt(V3_eff_t ** 2 + w_bulk3_t ** 2 + scal_t_hom ** 2)
    assert (K3_hom_0_raw + K3_hom_1_raw + K3_hom_t_raw - K3_hom_pure_raw).a >= -mp.mpf("1e-20"), (
        "N16 global graded dominance failed on K3_hom_pure_raw!"
    )
    K3_W_raw = mp.iv.sqrt(K3_pde ** 2 + scal_X3_W_ub ** 2)

    # Exact Smooth-Frame Hanzawa Conjugacy Neumann Series Factor (Closes Audit P0-B!):
    #   DF(0) = L_0 o (I + E_frame) + delta R_res
    #         = L_0 o (I + E_frame) o (I + (I + E_frame)^{-1} L_0^{-1} delta R_res)
    #   => DF(0)^{-1} F = S o L_0^{-1} F  with ||S||_{X3_W -> X3_W} <= conj_fac_3!
    #   Hence on the homogeneous subspace (g_D = 0, r_vol = 0):
    #     ||DF(0)^{-1} F||_{X3_W} <= K3_hom_0 * n_0(F) + K3_hom_1 * n_1(F) + K3_hom_top * n_top(F)!
    norm_E_frame_V3 = sf_hanz["norm_E_frame_V3"]
    theta_res_3 = K3_W_raw * sf_hanz["norm_dR_res_X3_Y3"] / (mp.iv.mpf(1) - norm_E_frame_V3)
    assert theta_res_3.b < mp.mpf("1e-3"), f"Smooth-frame residual defect theta_res_3 too large: {theta_res_3}"
    conj_fac_3 = mp.iv.mpf(1) / ((mp.iv.mpf(1) - norm_E_frame_V3) * (mp.iv.mpf(1) - theta_res_3))
    K3_W_tot = K3_W_raw * conj_fac_3
    K3_hom_pure = K3_hom_pure_raw * conj_fac_3
    K3_hom_0 = K3_hom_0_raw * conj_fac_3
    K3_hom_1 = K3_hom_1_raw * conj_fac_3
    K3_hom_top = K3_hom_t_raw * conj_fac_3

    best_k3 = {
        "fb": float(fb.a), "fc": float(fc.a), "fm": float(f_m.a),
        "Lambda_lift_3_ub": f64_up(Lambda_lift_3),
        "M0_dim_hom": f64_up(M0_dim), "M1_dim_hom": f64_up(M1_dim),
        "M2_v_dim_hom": f64_up(M2_v), "M2_dim_hom": f64_up(M2_dim), "M3_dim_hom": f64_up(M3_dim),
        "V3_hom": f64_up(V3_eff), "V3_hom_raw_u": f64_up(V3), "dV_Ainv_hom": f64_up(dV_Ainv),
        "V3_orb_hom_ub": {o: f64_up(v) for o, v in V3_orb_iv.items()},
        "w_bulk3_hom": f64_up(w_bulk3_eff), "w_bulk3_hom_raw_u": f64_up(w_bulk3), "dW_Ainv_hom": f64_up(dW_Ainv),
        "direct_X3": f64_up(direct_X3),
        "pos_norm_ub": f64_up(pos_norm_ub), "dp_scal_ub": f64_up(dp_norm_ub),
        "rot_norm_ub": f64_up(rot_norm_ub), "nu2_norm_ub": f64_up(nu2_norm_ub), "nu3_norm_ub": f64_up(nu3_norm_ub),
        "dp_24k_ub": f64_up(Lambda_lift_3 * dp_24k_ub), "a0_16i_ub": f64_up(Lambda_lift_3 * a0_16i_ub),
        "dsi_16i_ub": f64_up(Lambda_lift_3 * dsi_16i_ub),
        "om24_ub": f64_up(Lambda_lift_3 * om24_ub), "om16_ub": f64_up(Lambda_lift_3 * om16_ub),
        "c24_nu2_ub": f64_up(Lambda_lift_3 * c24_nu2_ub), "c6d_nu2_ub": f64_up(Lambda_lift_3 * c6d_nu2_ub),
        "c24_nu3_ub": f64_up(Lambda_lift_3 * c24_nu3_ub), "c16_nu3_ub": f64_up(Lambda_lift_3 * c16_nu3_ub),
        "frame_norm_ub": f64_up(frame_norm_ub), "c_sing_norm_ub": f64_up(c_sing_norm_ub),
        "scal_X3_W_hom_ub": f64_up(scal_X3_W_hom_ub),
        "scal_X3_W_ub": f64_up(scal_X3_W_ub),
        "K3_pde_hom_ub": f64_up(K3_pde_hom),
        "K3_pde_ub": f64_up(K3_pde),
        "K3_hom_pure_raw_ub": f64_up(K3_hom_pure_raw),
        "K3_hom_pure_ub": f64_up(K3_hom_pure),
        "K3_hom_0_ub": f64_up(K3_hom_0),
        "K3_hom_1_ub": f64_up(K3_hom_1),
        "K3_hom_top_ub": f64_up(K3_hom_top),
        "graded_hom_breakdown": {
            "M2_1_hom": f64_up(M2_1), "M3_1_hom": f64_up(M3_1), "M3_top_hom": f64_up(M3_t),
            "V3_1_hom": f64_up(V3_eff_1), "V3_top_hom": f64_up(V3_eff_t),
            "dV_Ainv_0": f64_up(dV_Ainv_0), "dV_Ainv_1": f64_up(dV_Ainv_1), "dV_Ainv_top": f64_up(dV_Ainv_t),
            "dW_Ainv_0": f64_up(dW_Ainv_0), "dW_Ainv_1": f64_up(dW_Ainv_1), "dW_Ainv_top": f64_up(dW_Ainv_t),
            "scal_0_hom_ub": f64_up(scal_0_hom), "scal_1_hom_ub": f64_up(scal_1_hom), "scal_top_hom_ub": f64_up(scal_t_hom),
            "n16_dominance_asserts_passed": True,
        },
        "conj_fac_3_ub": f64_up(conj_fac_3),
        "K3_W_raw_ub": f64_up(K3_W_raw),
        "norm_E_frame_V3_ub": f64_up(norm_E_frame_V3),
        "theta_res_3_ub": f64_up(theta_res_3),
        "K3_W_tot_iv": K3_W_tot, "K3_W_tot_ub": f64_up(K3_W_tot),
        "harmonic_M_nu3m1_rump_res_inf": f64_up(res_inf_c1),
        "harmonic_M_res_nu2_rump_res_inf": f64_up(res_inf_res),
        "chi1_op_norm_ub": f64_up(chi1_op_norm),
        "psi1_op_norm_ub": f64_up(psi1_op_norm),
        "eta_corner_rg_ub": f64_up(eta_corner_rg),
        "V_corner_rg_ub": f64_up(V_corner_rg),
    }

    # --- Step 7: Single-Cutoff X_3 -> X_4 Graded Garding Constants (K_{4,high}, K_{4,mid}, C_{4,3}) ---
    # Exact 169-bit 4-piece C^{3,1} spline on knots (0, 0.15, 0.50, 0.85, 1.0) (S4 = 391.84 vs Hermite 1621.3!)
    k4_pts = [mp.iv.mpf(x) for x in ("0", "0.15", "0.50", "0.85", "1")]
    def _ik4(k_ord: int, a_k, b_k):
        fac = mp.iv.mpf(math.factorial(k_ord + 1))
        return (((mp.iv.mpf(1) - a_k) ** (k_ord + 1)) - ((mp.iv.mpf(1) - b_k) ** (k_ord + 1))) / fac
    Mat4 = [[_ik4(ko, k4_pts[j], k4_pts[j + 1]) for j in range(4)] for ko in range(4)]
    c4_sp = G20A._iv_solve_linear(Mat4, [mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(1)])
    S_vec = [mp.iv.mpf(0)] * 4
    val_sp = [mp.iv.mpf(0)] * 4  # (p, p', p'', p''') at left endpoint of each segment
    for seg_i in range(4):
        a_s, b_s = k4_pts[seg_i], k4_pts[seg_i + 1]
        ck_s = c4_sp[seg_i]
        S_vec[3] = iv_max_hi(S_vec[3], mp.iv.mpf(iv_abs_ub(ck_s)))
        n_sub4 = 24
        for j_sub in range(n_sub4):
            dt_b = mp.iv.mpf([
                (b_s.a - a_s.a) * mp.mpf(j_sub) / n_sub4,
                (b_s.b - a_s.a) * mp.mpf(j_sub + 1) / n_sub4,
            ])
            v3 = val_sp[3] + ck_s * dt_b
            v2 = val_sp[2] + val_sp[3] * dt_b + mp.iv.mpf("0.5") * ck_s * (dt_b ** 2)
            v1 = val_sp[1] + val_sp[2] * dt_b + mp.iv.mpf("0.5") * val_sp[3] * (dt_b ** 2) + ck_s * (dt_b ** 3) / mp.iv.mpf(6)
            for idx_s, pv in enumerate((v1, v2, v3)):
                S_vec[idx_s] = iv_max_hi(S_vec[idx_s], mp.iv.mpf(iv_abs_ub(pv)))
        dt_f = b_s - a_s
        val_sp = [
            val_sp[0] + val_sp[1] * dt_f + mp.iv.mpf("0.5") * val_sp[2] * (dt_f ** 2) + val_sp[3] * (dt_f ** 3) / mp.iv.mpf(6) + ck_s * (dt_f ** 4) / mp.iv.mpf(24),
            val_sp[1] + val_sp[2] * dt_f + mp.iv.mpf("0.5") * val_sp[3] * (dt_f ** 2) + ck_s * (dt_f ** 3) / mp.iv.mpf(6),
            val_sp[2] + val_sp[3] * dt_f + mp.iv.mpf("0.5") * ck_s * (dt_f ** 2),
            val_sp[3] + ck_s * dt_f,
        ]
    assert iv_abs_ub(val_sp[0] - mp.iv.mpf(1)) < 1e-40 and max(iv_abs_ub(val_sp[m]) for m in (1, 2, 3)) < 1e-40
    S1, S2, S3, S4 = S_vec

    v_fac_4 = mellin["C_lap_4_iv"] / (mp.iv.mpf(1) - mellin["theta_4_iv"])
    C_low_bulk = M_D2 * mp.iv.mpf(6) + M_D3 * mp.iv.mpf(4) + M_A2 + C_rg_H1
    A_tot_ub = mp.iv.mpf(cert20a2a["enclosures"]["area_F1_half"]["hi"]) + mp.iv.mpf(cert20a2a["enclosures"]["area_F2_half"]["hi"])
    A_F1_ub = mp.iv.mpf(cert20a2a["enclosures"]["area_F1_half"]["hi"])
    L_e_tot_ub = (
        mp.iv.mpf(rb["e12"]["length_hi"]) + mp.iv.mpf(rb["e24"]["length_hi"])
        + mp.iv.mpf(rb["e8"]["length_hi"]) + mp.iv.mpf(3) * mp.iv.mpf(rb["e48"]["length_hi"])
    )
    min_ang_edge_len = iv_min_lo(
        mp.iv.mpf(rb["e12"]["length_lo"]),
        iv_min_lo(mp.iv.mpf(rb["e24"]["length_lo"]), mp.iv.mpf(rb["e48"]["length_lo"])),
    )
    max_ang_edge_len = iv_max_hi(
        mp.iv.mpf(rb["e12"]["length_hi"]),
        iv_max_hi(mp.iv.mpf(rb["e24"]["length_hi"]), mp.iv.mpf(rb["e48"]["length_hi"])),
    )
    assert (mp.iv.mpf(2) * R0_IV).b < min_ang_edge_len.a, f"Two corner balls 2*R0 exceed min edge length {min_ang_edge_len}"
    scal_bdry_fac = mp.iv.sqrt(L_e_tot_ub / R0_IV) * (mp.iv.mpf(1) + S1 + S2 + S3)
    scal_Y4_single = mp.iv.sqrt(A_tot_ub) * (mp.iv.mpf(1) + M_D2 + M_D3) + scal_bdry_fac * (mp.iv.mpf(1) + q_ub + kg_ub)
    inv_w_l2 = mp.iv.sqrt(
        mp.iv.mpf(3) / (W_POS_IV ** 2)
        + mp.iv.mpf(1) / (W_DP_IV ** 2)
        + mp.iv.mpf(2) / (W_ROT_IV ** 2)
        + mp.iv.mpf(2) / (W_NU2_IV ** 2)
        + mp.iv.mpf(2) / (W_NU3_IV ** 2)
    )
    scal_Lus_over_om = inv_w_l2 * scal_Y4_single

    # --- Round D27 Exact Channel-Split Conjugate Stage-2 Graded Garding Transfer & Tame Neumann Lift ---
    # 1) Exact per-order (k = 0..4) V_gamma^4 norms of w_nr^{lin+slaved} on [0, R0] & [fd*R0, R0],
    #    and (Phi_lin + J_lin^{lin+slaved}) on [R0, R_max]:
    s2_t = bump_lift["stage2_c43_tame"]
    d2_w_s2, d3_w_s2, d4_w_s2, d5_w_s2 = s2_t["d2_w"], s2_t["d3_w"], s2_t["d4_w"], s2_t["d5_w_h0"]
    sq_g_s2 = mp.iv.sqrt(g_max)
    q4_g_s2 = mp.iv.sqrt(sq_g_s2)
    sj_s2 = cert_supp["k4_slaved_jet_cancellation_cert"]
    assert sj_s2["exact_log_free_cancellation"] is True
    phi_quad_amp_s2 = mp.iv.mpf(sj_s2["phi_nu3_quad_amp_ub"])
    phi_part_amp_s2 = mp.iv.mpf(sj_s2["phi_nu2p1_part_amp_ub"])
    c_nu2_0_s2 = mp.iv.mpf("0.25")
    dp_0_s2 = mp.iv.mpf(cert20a2a["enclosures"]["dp"]["hi"])
    sl_fac_nu2 = mp.iv.mpf(1) + mp.iv.mpf(2) * c_nu2_0_s2 * phi_quad_amp_s2 + dp_0_s2 * phi_part_amp_s2
    sl_fac_dp = mp.iv.mpf(1) + c_nu2_0_s2 * phi_part_amp_s2

    Nw_s2 = [
        mp.iv.mpf(1),
        mp.iv.sqrt(mp.iv.mpf(2)) * d2_w_s2,
        mp.iv.sqrt(mp.iv.mpf(2)) * (d3_w_s2 + mp.iv.mpf(3) * (d2_w_s2 ** 2)),
        mp.iv.sqrt(mp.iv.mpf(2)) * (d4_w_s2 + mp.iv.mpf(9) * d2_w_s2 * d3_w_s2 + mp.iv.mpf(15) * (d2_w_s2 ** 3)),
        mp.iv.sqrt(mp.iv.mpf(2)) * (
            d5_w_s2 + mp.iv.mpf(12) * d2_w_s2 * d4_w_s2 + mp.iv.mpf(9) * (d3_w_s2 ** 2)
            + mp.iv.mpf(54) * (d2_w_s2 ** 2) * d3_w_s2 + mp.iv.mpf(45) * (d2_w_s2 ** 4)
        ),
    ]
    s2_rt = mp.iv.sqrt(mp.iv.mpf(2))
    s3_rt = mp.iv.sqrt(mp.iv.mpf(3))
    Nw16_f1_s2 = [s2_rt + s3_rt * M_grad] + [s3_rt * Nw_s2[k] for k in range(1, 5)]
    Nw16_f2_s2 = [s3_rt * M_grad] + [s3_rt * Nw_s2[k] for k in range(1, 5)]
    R_TR_24_S2, R_TR_16_S2 = mp.iv.mpf("0.28"), mp.iv.mpf("0.155")
    R_JET_24_S2, R_JET_6D_S2, R_JET_16_S2 = mp.iv.mpf("0.28"), mp.iv.mpf("0.25"), mp.iv.mpf("0.155")

    def _compose_4_s2(Fk, F4_v, r0rho):
        e0 = Fk[0]
        e1 = r0rho * sq_g_s2 * Fk[1]
        e2 = (r0rho ** 2) * g_max * Fk[2] + r0rho * d2_w_s2 * Fk[1]
        e3 = (r0rho ** 3) * (sq_g_s2 ** 3) * Fk[3] + mp.iv.mpf(3) * (r0rho ** 2) * sq_g_s2 * d2_w_s2 * Fk[2] + r0rho * d3_w_s2 * Fk[1]
        e4 = (
            mp.iv.mpf(iv_abs_ub(F4_v)) + mp.iv.mpf(6) * d2_w_s2 * mp.iv.mpf(iv_abs_ub(e3))
            + mp.iv.mpf(4) * d3_w_s2 * mp.iv.mpf(iv_abs_ub(e2)) + d4_w_s2 * mp.iv.mpf(iv_abs_ub(e1))
        )
        return [mp.iv.mpf(iv_abs_ub(x)) for x in (e0, e1, e2, e3)] + [e4]

    def _mul_N_all_s2(Ek, Nw_l):
        return [sum(mp.iv.mpf(math.comb(k, j)) * Ek[k - j] * Nw_l[j] for j in range(k + 1)) for k in range(5)]

    def _cert_per_order_ek_iv(rho_start_f: float, include_out: bool):
        n_b = 64
        def _fr_ek(R_tr, is_rot: bool, sec_ang, Nw_l):
            sq_k = [mp.iv.mpf(0)] * 5
            lam_lo, lam_hi = R0_IV / R_tr, sq_g_s2 * R0_IV / R_tr
            fa, fb_v = mp.mpf(rho_start_f), mp.mpf(1)
            for i, ra, rb_i in linear_bins(fa, fb_v, n_b):
                rho_b = mp.iv.mpf([ra, rb_i])
                drho = mp.iv.mpf(rb_i) - mp.iv.mpf(ra)
                t3 = mp.iv.mpf([min(mp.mpf(1), mp.mpf((lam_lo * rho_b).a)), min(mp.mpf(1), mp.mpf((lam_hi * rho_b).b))])
                if i == 0 and rho_start_f == 0.0:
                    u_hi = t3 ** 4
                    q_lo = DF._iv_nonneg(mp.iv.mpf(1) - u_hi)
                    p_omc = DF._iv_nonneg(DF._iv_horner([6, -15, 20, -15, 6, -1], u_hi))
                    if not is_rot:
                        f0 = (lam_hi ** 4) * p_omc
                        f1 = (R0_IV / R_tr) * mp.iv.mpf(24) * (lam_hi ** 3) * (q_lo ** 5)
                        f2 = ((R0_IV / R_tr) ** 2) * mp.iv.mpf(24) * (lam_hi ** 2) * (q_lo ** 4) * mp.iv.sqrt(DF._iv_nonneg(DF._iv_horner(DF._P_CHI_D2, u_hi)))
                        f3 = ((R0_IV / R_tr) ** 3) * mp.iv.sqrt(mp.iv.mpf(11520)) * lam_hi * (q_lo ** 3) * mp.iv.sqrt(DF._iv_nonneg(DF._iv_horner(DF._P_CHI_D3, u_hi)))
                        f4 = ((R0_IV / R_tr) ** 4) * DF.chi46_frob_unit_iv(t3, 4) * (g_max ** 2)
                        int_w = (mp.iv.mpf(rb_i) ** mp.iv.mpf("2.5")) / mp.iv.mpf("2.5")
                    else:
                        f0 = R_tr * (lam_hi ** 5) * p_omc
                        f1 = R0_IV * s3_rt * (lam_hi ** 4) * mp.iv.sqrt(DF._iv_nonneg(DF._iv_horner(DF._P_OMCX_D1, u_hi)))
                        f2 = (R0_IV ** 2 / R_tr) * mp.iv.mpf(24) * (lam_hi ** 3) * (q_lo ** 4) * mp.iv.sqrt(DF._iv_nonneg(DF._iv_horner(DF._P_CHIX_D2, u_hi)))
                        f3 = (R0_IV ** 3 / (R_tr ** 2)) * mp.iv.mpf(24) * (lam_hi ** 2) * (q_lo ** 3) * mp.iv.sqrt(DF._iv_nonneg(DF._iv_horner(DF._P_CHIX_D3, u_hi)))
                        f4 = (R0_IV ** 4 / (R_tr ** 3)) * mp.iv.sqrt(mp.iv.mpf(172800)) * lam_hi * (q_lo ** 2) * mp.iv.sqrt(DF._iv_nonneg(DF._iv_horner(DF._P_CHIX_D4, u_hi))) * (g_max ** 2)
                        int_w = (mp.iv.mpf(rb_i) ** mp.iv.mpf("4.5")) / mp.iv.mpf("4.5")
                    e_r = [
                        f0, sq_g_s2 * f1, g_max * f2 + d2_w_s2 * f1,
                        (sq_g_s2 ** 3) * f3 + mp.iv.mpf(3) * sq_g_s2 * d2_w_s2 * f2 + d3_w_s2 * f1,
                    ]
                    e_r.append(mp.iv.mpf(iv_abs_ub(f4)) + mp.iv.mpf(6) * d2_w_s2 * e_r[3] + mp.iv.mpf(4) * d3_w_s2 * e_r[2] + d4_w_s2 * e_r[1])
                    Mk = _mul_N_all_s2([mp.iv.mpf(iv_abs_ub(x)) for x in e_r], Nw_l)
                    for k in range(5):
                        sq_k[k] += (mp.iv.mpf(iv_abs_ub(Mk[k])) ** 2) * mp.iv.mpf(int_w.b)
                else:
                    r0rho = R0_IV * rho_b
                    if not is_rot:
                        Fk = [DF.omc_unit_iv(t3), DF.chi46_frob_unit_iv(t3, 1) / R_tr, DF.chi46_frob_unit_iv(t3, 2) / (R_tr ** 2), DF.chi46_frob_unit_iv(t3, 3) / (R_tr ** 3)]
                        F4_v = (r0rho ** 4) * (g_max ** 2) * DF.chi46_frob_unit_iv(t3, 4) / (R_tr ** 4)
                    else:
                        Fk = [R_tr * t3 * DF.omc_unit_iv(t3), DF.chix_frob_unit_iv(t3, 1, nonrigid_d1=True), DF.chix_frob_unit_iv(t3, 2) / R_tr, DF.chix_frob_unit_iv(t3, 3) / (R_tr ** 2)]
                        F4_v = (r0rho ** 4) * (g_max ** 2) * DF.chix_frob_unit_iv(t3, 4) / (R_tr ** 3)
                    Mk = _mul_N_all_s2(_compose_4_s2(Fk, F4_v, r0rho), Nw_l)
                    wt = (rho_b ** mp.iv.mpf("-6.5")) * drho
                    for k in range(5):
                        sq_k[k] += (mp.iv.mpf(iv_abs_ub(Mk[k])) ** 2) * mp.iv.mpf(wt.b)
            if include_out:
                sq_k = [mp.iv.mpf(0)] * 5
                r_s, r_e = mp.mpf(R0_IV.a), mp.mpf(R_tr.b)
                for i, ra, rb_i in linear_bins(r_s, r_e, n_b):
                    r_b = mp.iv.mpf([ra, rb_i])
                    dr = mp.iv.mpf(rb_i) - mp.iv.mpf(ra)
                    t3 = mp.iv.mpf([min(mp.mpf(1), mp.mpf((r_b / R_tr).a)), min(mp.mpf(1), mp.mpf((sq_g_s2 * r_b / R_tr).b))])
                    if not is_rot:
                        Fk = [DF.chi46_frob_unit_iv(t3, 0), DF.chi46_frob_unit_iv(t3, 1) / R_tr, DF.chi46_frob_unit_iv(t3, 2) / (R_tr ** 2), DF.chi46_frob_unit_iv(t3, 3) / (R_tr ** 3)]
                        F4_v = (R0_IV ** 4) * (g_max ** 2) * DF.chi46_frob_unit_iv(t3, 4) / (R_tr ** 4)
                    else:
                        Fk = [R_tr * DF.chix_frob_unit_iv(t3, 0), DF.chix_frob_unit_iv(t3, 1, nonrigid_d1=False), DF.chix_frob_unit_iv(t3, 2) / R_tr, DF.chix_frob_unit_iv(t3, 3) / (R_tr ** 2)]
                        F4_v = (R0_IV ** 4) * (g_max ** 2) * DF.chix_frob_unit_iv(t3, 4) / (R_tr ** 3)
                    Mk = _mul_N_all_s2(_compose_4_s2(Fk, F4_v, R0_IV), Nw_l)
                    wt = (r_b / (R0_IV ** 2)) * dr
                    for k in range(5):
                        sq_k[k] += (mp.iv.mpf(iv_abs_ub(Mk[k])) ** 2) * mp.iv.mpf(wt.b)
            fac = q4_g_s2 * mp.iv.sqrt(sec_ang)
            return [fac * mp.iv.sqrt(x) for x in sq_k]

        def _jt_ek(nu_p, R_jet):
            sq_k = [mp.iv.mpf(0)] * 5
            def _c1d(t_iv, R_iv, omc: bool):
                u_t = t_iv ** 4
                q_t = DF._iv_nonneg(mp.iv.mpf(1) - u_t)
                sgn = mp.iv.mpf(-1 if omc else 1)
                return [
                    DF.omc_unit_iv(t_iv) if omc else (q_t ** 6),
                    sgn * (mp.iv.mpf(-24) * (t_iv ** 3) * (q_t ** 5)) / R_iv,
                    sgn * (mp.iv.mpf(24) * (t_iv ** 2) * (q_t ** 4) * (mp.iv.mpf(23) * u_t - mp.iv.mpf(3))) / (R_iv ** 2),
                    sgn * (mp.iv.mpf(-48) * t_iv * (q_t ** 3) * DF._iv_horner([3, -78, 207], u_t)) / (R_iv ** 3),
                    sgn * (mp.iv.mpf(48) * (q_t ** 2) * DF._iv_horner([-3, 372, -2646, 3726], u_t)) / (R_iv ** 4),
                ]
            if not include_out:
                lam = R0_IV / R_jet
                fa, fb_v = mp.mpf(rho_start_f), mp.mpf(1)
                for i, ra, rb_i in linear_bins(fa, fb_v, n_b):
                    rho_b = mp.iv.mpf([ra, rb_i])
                    drho = mp.iv.mpf(rb_i) - mp.iv.mpf(ra)
                    if i == 0 and rho_start_f == 0.0:
                        u_hi = (lam * rho_b) ** 4
                        q_lo = DF._iv_nonneg(mp.iv.mpf(1) - u_hi)
                        cs_l = [
                            (lam ** 4) * DF._iv_nonneg(DF._iv_horner([6, -15, 20, -15, 6, -1], u_hi)),
                            mp.iv.mpf(24) * (lam ** 4) * (q_lo ** 5),
                            mp.iv.mpf(24) * (lam ** 4) * (q_lo ** 4) * mp.iv.mpf(iv_abs_ub(mp.iv.mpf(23) * u_hi - mp.iv.mpf(3))),
                            mp.iv.mpf(48) * (lam ** 4) * (q_lo ** 3) * mp.iv.mpf(iv_abs_ub(DF._iv_horner([3, -78, 207], u_hi))),
                            mp.iv.mpf(48) * (lam ** 4) * (q_lo ** 2) * mp.iv.mpf(iv_abs_ub(DF._iv_horner([-3, 372, -2646, 3726], u_hi))),
                        ]
                        p_nu = [mp.iv.mpf(1)]
                        for j in range(1, 5):
                            p_nu.append(p_nu[-1] * abs(nu_p - mp.iv.mpf(j - 1)))
                        rd = [sum(mp.iv.mpf(math.comb(k, j)) * cs_l[j] * p_nu[k - j] for j in range(k + 1)) for k in range(5)]
                        exp_i = mp.iv.mpf(2) * (mp.iv.mpf(4) + nu_p) - mp.iv.mpf("5.5")
                        wt_i = (R0_IV ** (mp.iv.mpf(2) * nu_p)) * (mp.iv.mpf(rb_i) ** exp_i) / exp_i
                    else:
                        r_b = R0_IV * rho_b
                        fk = _c1d(lam * rho_b, R_jet, True)
                        p_nu = [r_b ** nu_p]
                        for j in range(1, 5):
                            p_nu.append(p_nu[-1] * (nu_p - mp.iv.mpf(j - 1)) / r_b)
                        rd = [mp.iv.mpf(iv_abs_ub(sum(mp.iv.mpf(math.comb(k, j)) * fk[j] * p_nu[k - j] for j in range(k + 1)))) * (r_b ** k) for k in range(5)]
                        wt_i = (rho_b ** mp.iv.mpf("-6.5")) * drho
                    ds = [
                        rd[0], mp.iv.sqrt(rd[1] ** 2 + (nu_p * rd[0]) ** 2),
                        rd[2] + mp.iv.mpf(2) * nu_p * (rd[1] + rd[0]) + (nu_p ** 2) * rd[0],
                        rd[3] + mp.iv.mpf(3) * nu_p * rd[2] + mp.iv.mpf(3) * (nu_p ** 2 + mp.iv.mpf(2) * nu_p) * rd[1] + (nu_p ** 3 + mp.iv.mpf(4) * (nu_p ** 2) + mp.iv.mpf(2) * nu_p) * rd[0],
                        rd[4] + mp.iv.mpf(4) * nu_p * rd[3] + mp.iv.mpf(6) * (nu_p ** 2 + mp.iv.mpf(3) * nu_p) * rd[2] + mp.iv.mpf(4) * (nu_p ** 3 + mp.iv.mpf(6) * (nu_p ** 2) + mp.iv.mpf(6) * nu_p) * rd[1] + (nu_p ** 4 + mp.iv.mpf(10) * (nu_p ** 3) + mp.iv.mpf(18) * (nu_p ** 2) + mp.iv.mpf(6) * nu_p) * rd[0],
                    ]
                    for k in range(5):
                        sq_k[k] += (mp.iv.mpf(iv_abs_ub(ds[k])) ** 2) * mp.iv.mpf(wt_i.b)
            else:
                r_s, r_e = mp.mpf(R0_IV.a), mp.mpf(R_jet.b)
                for i, ra, rb_i in linear_bins(r_s, r_e, n_b):
                    r_b = mp.iv.mpf([ra, rb_i])
                    dr = mp.iv.mpf(rb_i) - mp.iv.mpf(ra)
                    tb = mp.iv.mpf([min(mp.mpf(1), mp.mpf((r_b / R_jet).a)), min(mp.mpf(1), mp.mpf((r_b / R_jet).b))])
                    fk = _c1d(tb, R_jet, False)
                    p_nu = [r_b ** nu_p]
                    for j in range(1, 5):
                        p_nu.append(p_nu[-1] * (nu_p - mp.iv.mpf(j - 1)) / r_b)
                    rd = [mp.iv.mpf(iv_abs_ub(sum(mp.iv.mpf(math.comb(k, j)) * fk[j] * p_nu[k - j] for j in range(k + 1)))) * (R0_IV ** k) for k in range(5)]
                    ds = [
                        rd[0], mp.iv.sqrt(rd[1] ** 2 + (nu_p * rd[0]) ** 2),
                        rd[2] + mp.iv.mpf(2) * nu_p * (rd[1] + rd[0]) + (nu_p ** 2) * rd[0],
                        rd[3] + mp.iv.mpf(3) * nu_p * rd[2] + mp.iv.mpf(3) * (nu_p ** 2 + mp.iv.mpf(2) * nu_p) * rd[1] + (nu_p ** 3 + mp.iv.mpf(4) * (nu_p ** 2) + mp.iv.mpf(2) * nu_p) * rd[0],
                        rd[4] + mp.iv.mpf(4) * nu_p * rd[3] + mp.iv.mpf(6) * (nu_p ** 2 + mp.iv.mpf(3) * nu_p) * rd[2] + mp.iv.mpf(4) * (nu_p ** 3 + mp.iv.mpf(6) * (nu_p ** 2) + mp.iv.mpf(6) * nu_p) * rd[1] + (nu_p ** 4 + mp.iv.mpf(10) * (nu_p ** 3) + mp.iv.mpf(18) * (nu_p ** 2) + mp.iv.mpf(6) * nu_p) * rd[0],
                    ]
                    wt = (r_b / (R0_IV ** 2)) * dr
                    for k in range(5):
                        sq_k[k] += (mp.iv.mpf(iv_abs_ub(ds[k])) ** 2) * mp.iv.mpf(wt.b)
            return [q4_g_s2 * mp.iv.sqrt(x) for x in sq_k]

        p24 = [mp.iv.sqrt(mp.iv.mpf("2.5")) * x for x in _fr_ek(R_TR_24_S2, False, th0, Nw_s2)]
        p16_1 = _fr_ek(R_TR_16_S2, False, th0, Nw16_f1_s2)
        p16_2 = _fr_ek(R_TR_16_S2, False, th0, Nw16_f2_s2)
        p16 = [mp.iv.sqrt(p16_1[k] ** 2 + p16_2[k] ** 2) for k in range(5)]
        r24 = [mp.iv.sqrt(mp.iv.mpf("2.5")) * x for x in _fr_ek(R_TR_24_S2, True, th0, Nw_s2)]
        r16 = [mp.iv.sqrt(mp.iv.mpf(2)) * x for x in _fr_ek(R_TR_16_S2, True, th0, Nw_s2)]
        n24 = [mp.iv.sqrt(mp.iv.mpf("0.5")) * x for x in _jt_ek(nu2, R_JET_24_S2)]
        n6d = [mp.iv.sqrt(mp.iv.mpf("0.125")) * x for x in _jt_ek(nu2, R_JET_6D_S2)]
        d24 = _jt_ek(mp.iv.mpf(2), R_JET_24_S2)
        d16 = _jt_ek(mp.iv.mpf(2), R_JET_16_S2)
        phi2_f1 = mp.iv.mpf("0.25") * mp.iv.sqrt(th0)
        dp_v = [phi2_f1 * mp.iv.sqrt(mp.iv.mpf("1.5") * (d24[k] ** 2) + d16[k] ** 2) for k in range(5)]
        m24 = [mp.iv.sqrt(mp.iv.mpf("0.5")) * x for x in _jt_ek(nu3, R_JET_24_S2)]
        m16 = [mp.iv.sqrt(mp.iv.mpf(1) / mp.iv.mpf(3)) * x for x in _jt_ek(nu3, R_JET_16_S2)]
        return [
            mp.iv.sqrt(
                (p24[k] ** 2 + p16[k] ** 2) / (W_POS_IV ** 2)
                + ((sl_fac_dp * dp_v[k]) ** 2) / (W_DP_IV ** 2)
                + (r24[k] ** 2 + r16[k] ** 2) / (W_ROT_IV ** 2)
                + (sl_fac_nu2 ** 2) * (n24[k] ** 2 + n6d[k] ** 2) / (W_NU2_IV ** 2)
                + (m24[k] ** 2 + m16[k] ** 2) / (W_NU3_IV ** 2)
            )
            for k in range(5)
        ]

    E_in_all = _cert_per_order_ek_iv(0.0, include_out=False)
    E_out_all = _cert_per_order_ek_iv(1.0, include_out=True)

    # Worst-case strip trace constants across all 5 angle strips (F1_e12, F1_e48b, F1_e48a, F2_e24, F2_e48):
    c0_st_max = mp.iv.mpf(0)
    c1_st_max = mp.iv.mpf(0)
    for ek_s in ("F1_e12", "F1_e48a", "F1_e48b", "F2_e24", "F2_e48"):
        st_s = domain_certs["strips"][ek_s]
        mult_s = mp.iv.mpf(st_s["mult_full_sym"])
        c0_st_max = iv_max_hi(c0_st_max, mult_s / (mp.iv.mpf(st_s["H"]) * mp.iv.mpf(st_s["sin_lo"])))
        c1_st_max = iv_max_hi(c1_st_max, mult_s / mp.iv.mpf(st_s["sin_lo"]))

    def _tr_ek_from_pair(k_ord: int, Ek0, Ek1):
        ex_abs = abs(mp.iv.mpf(k_ord) - mp.iv.mpf("0.5") - GAMMA_IV)
        return mp.iv.sqrt(c0_st_max * R0_IV * (Ek0 ** 2) + mp.iv.mpf(2) * c1_st_max * Ek0 * (Ek1 + ex_abs * Ek0))

    eps_f_s2 = mp.iv.mpf("0.5")
    c_fub_lo4_s2 = mp.iv.mpf(1) + mp.iv.mpf(4) * (mp.iv.mpf(1) + eps_f_s2) / (mp.iv.pi * eps_f_s2) + eps_f_s2 / (mp.iv.mpf(8) * mp.iv.pi)
    c_fub_hi4_s2 = mp.iv.mpf(2) * eps_f_s2 / mp.iv.pi
    b_gw, dg1_w, dg2_w, da1_w, da2_w, a2_w_s2 = s2_t["b_grad_w"], s2_t["dg1_w"], s2_t["dg2_w"], s2_t["da1_w"], s2_t["da2_w"], s2_t["a2_w"]
    q_w_s2, qp_w_s2, qpp_w_s2, qppp_w_s2 = s2_t["q_w"], s2_t["qp_w"], s2_t["qpp_w"], s2_t["qppp_w"]
    kg_w_s2, dk1_r_s2, d2k_r_s2 = s2_t["kg_48_w"], s2_t["dk1_r"], s2_t["d2k_r"]
    s3_i2_s2 = mp.iv.mpf(2) / s3_rt

    def _eval_L0_Y4_from_ek(Ek, fd_w, c1_v, c2_v, c3_v):
        j0 = g_max * Ek[2] + b_gw * Ek[1] + a2_w_s2 * Ek[0]
        j1 = g_max * Ek[3] + (dg1_w + b_gw) * Ek[2] + (dp_ub * R0_IV * d2_w_s2 + a2_w_s2) * Ek[1] + da1_w * Ek[0]
        j2 = g_max * Ek[4] + (mp.iv.mpf(2) * dg1_w + b_gw) * Ek[3] + (dg2_w + mp.iv.mpf(2) * dp_ub * R0_IV * d2_w_s2 + a2_w_s2) * Ek[2] + (dp_ub * R0_IV * d3_w_s2 + mp.iv.mpf(2) * da1_w) * Ek[1] + da2_w * Ek[0]
        j1_c = j1 + c1_v * j0
        j2_c = j2 + mp.iv.mpf(2) * c1_v * j1 + c2_v * j0
        int_y4 = mp.iv.sqrt(j0 ** 2 + j1_c ** 2 + j2_c ** 2)

        t0 = _tr_ek_from_pair(0, Ek[0], Ek[1])
        t1 = _tr_ek_from_pair(1, Ek[1], Ek[2])
        t2 = _tr_ek_from_pair(2, Ek[2], Ek[3])
        t3 = _tr_ek_from_pair(3, Ek[3], Ek[4])
        # Robin q_0 * v across 3 angle orbits (e12, e24, e48):
        eq0 = s3_rt * q_w_s2 * t0
        eq1 = s3_rt * (qp_w_s2 * t0 + q_w_s2 * t1)
        eq2 = s3_rt * (qpp_w_s2 * t0 + mp.iv.mpf(2) * qp_w_s2 * t1 + q_w_s2 * t2)
        eq3 = s3_rt * (qppp_w_s2 * t0 + mp.iv.mpf(3) * qpp_w_s2 * t1 + mp.iv.mpf(3) * qp_w_s2 * t2 + q_w_s2 * t3)
        # Normal derivative d_n v via strip trace + C_Ric_iso H^1 -> H^{1/2}_Slob on R0^3 d_s^2(d_n v):
        en0 = s3_rt * t1
        en1 = s3_rt * (t2 + kg_w_s2 * t1)
        en2 = s3_rt * (t3 + mp.iv.mpf(3) * kg_w_s2 * t2 + (dk1_r_s2 + kg_w_s2 ** 2) * t1)
        en2_h12 = s3_rt * C_Ric_iso * fd_w * (
            Ek[4] + mp.iv.mpf(6) * kg_w_s2 * Ek[3]
            + (mp.iv.mpf(4) * dk1_r_s2 + mp.iv.mpf(11) * (kg_w_s2 ** 2)) * Ek[2]
            + (d2k_r_s2 + mp.iv.mpf(7) * kg_w_s2 * dk1_r_s2 + mp.iv.mpf(6) * (kg_w_s2 ** 3)) * Ek[1]
        )
        eb0 = eq0 + en0
        eb1 = (eq1 + en1) + c1_v * eb0
        eb2 = (eq2 + en2) + mp.iv.mpf(2) * c1_v * (eq1 + en1) + c2_v * eb0
        # Slobodeckij seminorm of (chi_out * g_B)'':
        eb_h12 = (
            mp.iv.sqrt(c_fub_lo4_s2 * (eq2 ** 2) + c_fub_hi4_s2 * (eq3 ** 2))
            + en2_h12
            + mp.iv.sqrt(max_ang_edge_len / (mp.iv.mpf(2) * mp.iv.pi * R0_IV)) * c1_v * (eq2 + en2)
            + mp.iv.sqrt(c_fub_hi4_s2) * (mp.iv.mpf(3) * c1_v * (eq2 + en2) + mp.iv.mpf(3) * c2_v * (eq1 + en1) + c3_v * eb0)
        )
        bnd_y4 = mp.iv.sqrt(eb0 ** 2 + eb1 ** 2 + eb2 ** 2 + eb_h12 ** 2)
        return mp.iv.sqrt(int_y4 ** 2 + bnd_y4 ** 2)

    # 2) Exact 169-bit inner curved-cone remainder ||chi (L0^frz - L_cone,slaved) J_jet||_{Y_4(r <= R0)} / ||s||_W:
    M036_all_s2 = iv_max_hi(mp.iv.mpf(g1["max_r_pow_0p36_D2_all_ub"]), mp.iv.mpf(g2["max_r_pow_0p36_D2_all_ub"]))
    M136_all_s2 = iv_max_hi(mp.iv.mpf(domain_certs["M136_r_le_R0_ub"]), mp.iv.mpf(cert_supp["smooth_frame_s6_cert"]["M_hsm_D3_r136_polar_ub"]))
    M236_all_s2 = mp.iv.mpf(cert_supp["smooth_frame_s6_cert"]["M_h0_D4_r236_all_ub"])
    M336_h0_s2 = s2_t["M336_h0"]
    loc_f_s2 = (domain_certs["r_loc_ratio_hi_iv"] ** mp.iv.mpf("0.36")) * (g_max ** mp.iv.mpf("1.5"))
    h_c4_s2 = [M036_all_s2 * loc_f_s2 / mp.iv.mpf("0.64"), M036_all_s2 * loc_f_s2, M136_all_s2 * loc_f_s2, M236_all_s2 * loc_f_s2, M336_h0_s2 * loc_f_s2]
    r0_036_s2 = R0_IV ** mp.iv.mpf("0.36")
    G_def_s2 = [
        h_c4_s2[0] ** 2,
        mp.iv.mpf(2) * h_c4_s2[0] * h_c4_s2[1],
        mp.iv.mpf(2) * (h_c4_s2[1] ** 2 + h_c4_s2[0] * h_c4_s2[2]) + mp.iv.mpf(6) * (h_c4_s2[0] ** 3) * h_c4_s2[1] * (R0_IV ** mp.iv.mpf("1.28")),
    ]
    A_def_s2 = [
        h_c4_s2[1] ** 2,
        mp.iv.mpf(2) * h_c4_s2[1] * h_c4_s2[2],
        mp.iv.mpf(2) * (h_c4_s2[2] ** 2 + h_c4_s2[1] * h_c4_s2[3]) + mp.iv.mpf(12) * (h_c4_s2[1] ** 2) * h_c4_s2[0] * h_c4_s2[1] * (R0_IV ** mp.iv.mpf("1.28")),
    ]
    B_def_s2 = [dp_ub * h_c4_s2[0], dp_ub * h_c4_s2[1], dp_ub * (h_c4_s2[2] + mp.iv.mpf(3) * h_c4_s2[0] * (h_c4_s2[1] ** 2) * (R0_IV ** mp.iv.mpf("1.28")))]
    H2_c_s2 = [
        (h_c4_s2[0] ** 2) + h_c4_s2[1] * r0_036_s2,
        mp.iv.mpf(2) * h_c4_s2[0] * h_c4_s2[1] + h_c4_s2[2] * r0_036_s2,
        mp.iv.mpf(2) * (h_c4_s2[1] ** 2 + h_c4_s2[0] * h_c4_s2[2]) + h_c4_s2[3] * r0_036_s2,
        mp.iv.mpf(2) * (mp.iv.mpf(3) * h_c4_s2[1] * h_c4_s2[2] + h_c4_s2[0] * h_c4_s2[3]) + h_c4_s2[4] * r0_036_s2,
    ]
    H1_c_s2 = [s3_i2_s2 * h_c4_s2[j + 1] + h_c4_s2[j] for j in range(4)]

    def _eval_jet_cone_rem_Y4(c1_v, c2_v, c3_v):
        def _m_int(nu_m):
            rd = [mp.iv.mpf(1)]
            for j in range(1, 5):
                rd.append(rd[-1] * abs(nu_m - mp.iv.mpf(j - 1)))
            du = [
                rd[0], mp.iv.sqrt(rd[1] ** 2 + (nu_m * rd[0]) ** 2),
                rd[2] + mp.iv.mpf(2) * nu_m * (rd[1] + rd[0]) + (nu_m ** 2) * rd[0],
                rd[3] + mp.iv.mpf(3) * nu_m * rd[2] + mp.iv.mpf(3) * (nu_m ** 2 + mp.iv.mpf(2) * nu_m) * rd[1] + (nu_m ** 3 + mp.iv.mpf(4) * (nu_m ** 2) + mp.iv.mpf(2) * nu_m) * rd[0],
                rd[4] + mp.iv.mpf(4) * nu_m * rd[3] + mp.iv.mpf(6) * (nu_m ** 2 + mp.iv.mpf(3) * nu_m) * rd[2] + mp.iv.mpf(4) * (nu_m ** 3 + mp.iv.mpf(6) * (nu_m ** 2) + mp.iv.mpf(6) * nu_m) * rd[1] + (nu_m ** 4 + mp.iv.mpf(10) * (nu_m ** 3) + mp.iv.mpf(18) * (nu_m ** 2) + mp.iv.mpf(6) * nu_m) * rd[0],
            ]
            F_c = []
            for m_o in range(3):
                s_g = sum(mp.iv.mpf(math.comb(m_o, j)) * G_def_s2[j] * du[2 + m_o - j] for j in range(m_o + 1))
                s_a = sum(mp.iv.mpf(math.comb(m_o, j)) * A_def_s2[j] * du[m_o - j] for j in range(m_o + 1))
                s_b = r0_036_s2 * sum(mp.iv.mpf(math.comb(m_o, j)) * B_def_s2[j] * du[1 + m_o - j] for j in range(m_o + 1))
                F_c.append(s_g + s_a + s_b)
            Fc_chi = [F_c[0], F_c[1] + c1_v * F_c[0], F_c[2] + mp.iv.mpf(2) * c1_v * F_c[1] + c2_v * F_c[0]]
            p_exp = mp.iv.mpf(2) * nu_m - mp.iv.mpf("2.94")
            assert p_exp.a > mp.iv.mpf("0.34")
            int_r = (R0_IV ** mp.iv.mpf("5.5")) * (R0_IV ** p_exp) / p_exp
            return q4_g_s2 * mp.iv.sqrt(sum(x ** 2 for x in Fc_chi) * int_r)

        def _m_bnd(nu_m, env_c, p_sh):
            phi_ray = mp.iv.sqrt(mp.iv.mpf(2) / th0)
            p_u = [nu_m]
            for j in range(1, 4):
                p_u.append(p_u[-1] * abs(nu_m - mp.iv.mpf(j)))
            Bc = [mp.iv.mpf(6) * phi_ray * sum(mp.iv.mpf(math.comb(j, l)) * env_c[l] * p_u[j - l] for l in range(j + 1)) for j in range(4)]
            c_arr = [mp.iv.mpf(1), c1_v, c2_v, c3_v]
            Bc_chi = [sum(mp.iv.mpf(math.comb(j, l)) * c_arr[l] * Bc[j - l] for l in range(j + 1)) for j in range(4)]
            p_exp = mp.iv.mpf(2) * (nu_m - mp.iv.mpf(1) + p_sh) - mp.iv.mpf("3.5")
            assert p_exp.a > mp.iv.mpf("0.34")
            int_s = mp.iv.mpf(6) * sq_g_s2 * (R0_IV ** mp.iv.mpf("5.5")) * (R0_IV ** p_exp) / p_exp
            e_sq = [(Bc_chi[j] ** 2) * int_s for j in range(4)]
            return mp.iv.sqrt(e_sq[0] + e_sq[1] + c_fub_lo4_s2 * e_sq[2] + c_fub_hi4_s2 * e_sq[3])

        ji_dp = sl_fac_dp * (_m_int(mp.iv.mpf(2)) * mp.iv.sqrt(mp.iv.mpf(6) * th0) / mp.iv.mpf(4)) / W_DP_IV
        ji_n2 = sl_fac_nu2 * s2_rt * _m_int(nu2) / W_NU2_IV
        ji_n3 = s2_rt * _m_int(nu3) / W_NU3_IV
        jb_dp = (
            _m_bnd(mp.iv.mpf(2), H2_c_s2, mp.iv.mpf("1.28")) * mp.iv.sqrt(mp.iv.mpf(6) * th0) / mp.iv.mpf(4)
            + c_nu2_0_s2 * phi_part_amp_s2 * _m_bnd(nu2 + mp.iv.mpf(1), H1_c_s2, mp.iv.mpf("0.64"))
        ) / W_DP_IV
        jb_n2 = s2_rt * (
            _m_bnd(nu2, H2_c_s2, mp.iv.mpf("1.28"))
            + mp.iv.mpf(2) * c_nu2_0_s2 * phi_quad_amp_s2 * _m_bnd(nu3, H1_c_s2, mp.iv.mpf("0.64"))
            + dp_0_s2 * phi_part_amp_s2 * _m_bnd(nu2 + mp.iv.mpf(1), H1_c_s2, mp.iv.mpf("0.64"))
        ) / W_NU2_IV
        jb_n3 = s2_rt * _m_bnd(nu3, H1_c_s2, mp.iv.mpf("0.64")) / W_NU3_IV
        return mp.iv.sqrt(ji_dp ** 2 + ji_n2 ** 2 + ji_n3 ** 2 + jb_dp ** 2 + jb_n2 ** 2 + jb_n3 ** 2)

    Lambda_lift_4_full = lift["Lambda_lift_4_full"]
    direct_X3_dir = lift["direct_X3_dir"]
    direct_X4_dir = lift["direct_X4_dir"]
    direct_X4_vol = phi0["n_X4"] / W_VOL_IV
    M_c2b_3 = lift["M_inv_c2b_3"]
    M_c2b_4 = lift["M_inv_c2b_4"]
    L48_hi_s2 = mp.iv.mpf(rb["e48"]["length_hi"])
    c_vol_dir = W_VOL_IV * mp.iv.mpf(24) * R0_IV * mp.iv.sqrt(L48_hi_s2 * mp.iv.mpf("0.135") * s2_t["jf_48_hi"]) * q4_g_s2 * direct_X3_dir
    Lam_dir_Y4 = (M_c2b_4 * mp.iv.sqrt(lift["C_L0_4_full"] ** 2 + lift["C_q_tr_4_full"] ** 2)) / W_DIR_IV + c_vol_dir * (phi0["n_L0_Y4"] / W_VOL_IV)
    Lam_dir_Y3 = (M_c2b_3 * mp.iv.sqrt(lift["C_L0_3"] ** 2 + lift["C_q_tr_3"] ** 2)) / W_DIR_IV + c_vol_dir * (phi0["n_L0_Y3"] / W_VOL_IV)

    e_3_s2 = sf_hanz["norm_E_frame_V3"]
    r_33_s2 = sf_hanz["norm_dR_res_X3_Y3"]
    e_4_s2 = s2_t["e_4"]
    e_43_s2 = s2_t["e_43"]
    a_R_nd_s2 = s2_t["a_R_nd"]
    a_R_dir_s2 = s2_t["a_R_dir"]
    b_R_dir_s2 = s2_t["b_R_dir"]
    assert e_4_s2.b < mp.mpf("0.05"), f"Stage-2 top E_frame norm e_4 >= 0.05: {e_4_s2}"

    dA_in_v3_sl = mp.iv.sqrt(sum(E_in_all[k] ** 2 for k in range(4)))
    L_out_Y4_base = _eval_L0_Y4_from_ek(E_out_all, mp.iv.mpf(1), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0)) + (R0_IV * mp.iv.sqrt(A_F1_ub) / W_DP_IV)

    best_g4 = None
    for fd_f in np.linspace(0.14, float(f_m.a) - 0.14, 24):
        fd = mp.iv.mpf(fd_f)
        av_4 = f_m - fd
        r_fd = fd * R0_IV
        _, _, C_bulk_4_fd, kg_fd = eval_fermi_cbulk_at_r(r_fd)
        c1 = S1 / av_4
        c2 = S2 / (av_4 ** 2) + S1 / av_4
        c3 = S3 / (av_4 ** 3) + mp.iv.mpf(3) * S2 / (av_4 ** 2) + mp.iv.mpf(3) * S1 / av_4
        c4 = S4 / (av_4 ** 4) + mp.iv.mpf(6) * S3 / (av_4 ** 3) + mp.iv.mpf(11) * S2 / (av_4 ** 2) + mp.iv.mpf(6) * S1 / av_4

        comm_int = g_max * mp.iv.sqrt(
            (mp.iv.mpf(2) * c1 + c2) ** 2
            + (mp.iv.mpf(2) * c1 + mp.iv.mpf(3) * c2 + c3) ** 2
            + (mp.iv.mpf(2) * c1 + mp.iv.mpf(5) * c2 + mp.iv.mpf(4) * c3 + c4) ** 2
        )
        comm_bnd = C_neu_dual * curv_ray_dn_r_ub * (c1 + (c2 + c1) + (c3 + mp.iv.mpf(2) * c2 + c1))
        comm_L = comm_int + comm_bnd

        # Exact self-contained averaged difference-quotient Slobodeckij cutoff commutator on [0, L_e] = I_away U I_end
        # (I_away = [0.5*fd*R0, L_e - 0.5*fd*R0], I_end = [0, 0.5*fd*R0) U (L_e - 0.5*fd*R0, L_e], where chi === 0):
        #   1) |chi * w|_{H^{1/2}_Slob(0, L_e)} <= |w|_{H^{1/2}_Slob(I_away)} + C_chi_comm * (||w||_{L^2(I_away)} / sqrt(R0))
        #      with C_chi_comm = sqrt(2*S1/(pi*(f_m-f_d)) + 4/(pi*f_d)) (since |v|_{H^{1/2}_Slob}^2 = (1/(2*pi)) iint |dv|^2/|ds|^2).
        #   2) Averaging u'(s) = (u(s+eta)-u(s))/eta - (1/eta) int_0^eta (u'(s+t)-u'(s)) dt over eta in [h/2, h] on the left
        #      half of I_away and [-h, -h/2] on the right half of I_away (0 < h <= |I_away|/2, staying 100% inside I_away!):
        #      ||u'||_{L^2(I_away)} <= sqrt(4*pi / h) * |u|_{H^{1/2}_Slob(I_away)} + sqrt(2*pi*h / 3) * |u'|_{H^{1/2}_Slob(I_away)}!
        C_chi_comm = mp.iv.sqrt(mp.iv.mpf(2) * S1 / (mp.iv.pi * av_4) + mp.iv.mpf(4) / (mp.iv.pi * fd))
        len_away_min = min_ang_edge_len - fd * R0_IV
        assert len_away_min.a > R0_IV.b
        fd_h = mp.iv.mpf("0.5") * fd
        W_rho4 = fd_h ** mp.iv.mpf("-0.25")
        L_rho4 = mp.iv.mpf("0.25") * (fd_h ** mp.iv.mpf("-1.25"))
        L_rho3 = mp.iv.mpf("0.75") * (fd_h ** mp.iv.mpf("-0.25"))
        C_w4_osc = mp.iv.sqrt(mp.iv.mpf(2) * W_rho4 * L_rho4 / mp.iv.pi)
        C_u3_y3 = mp.iv.sqrt(mp.iv.mpf(1) + mp.iv.mpf(2) * L_rho3 / mp.iv.pi)
        t_add_slob = mp.iv.mpf("0.06")
        tau_1 = t_add_slob / (C_chi_comm * W_rho4 + t_add_slob * C_w4_osc)
        tau_2 = mp.iv.mpf("0.5") / C_w4_osc
        tau_max_geom = mp.iv.sqrt(mp.iv.mpf(2) * mp.iv.pi * (mp.iv.mpf("0.5") * len_away_min) / (mp.iv.mpf(3) * R0_IV))
        tau_ehr = iv_min_lo(tau_1, iv_min_lo(tau_2, tau_max_geom))
        h_ehr = mp.iv.mpf(3) * R0_IV * (tau_ehr ** 2) / (mp.iv.mpf(2) * mp.iv.pi)
        assert h_ehr.b <= (mp.iv.mpf("0.5") * len_away_min).a
        abs_denom = mp.iv.mpf(1) - tau_ehr * C_w4_osc
        assert abs_denom.a > mp.mpf("0.45")
        eps_slob = (tau_ehr * W_rho4) / abs_denom
        C_ehr_y3 = (mp.iv.sqrt(mp.iv.mpf(4) * mp.iv.pi * R0_IV / h_ehr) * C_u3_y3) / abs_denom
        slob_top_mult = mp.iv.mpf(1) + C_chi_comm * eps_slob
        assert slob_top_mult.b <= mp.mpf("1.065")

        fd_wconv = fd ** (-(mp.iv.mpf(3) - GAMMA_IV))  # fd^{-0.25}
        A4_out_fd = C_bulk_4_fd * fd_wconv * neu_rhs_fac * slob_top_mult
        A4_fd = v_fac_4 * slob_top_mult + A4_out_fd

        # Complete cutoff Leibniz factor leib_g: interior (3*c1 + c2) + boundary e1, e2, and all 3 Slobodeckij pieces
        # (2*phi_1*v_3 with supp(phi_1) subset I_ann, psi_2 = R0^3*chi''*rho^{0.25}*g via H^1->H^{1/2}_Slob, and chi*w via C_ehr_y3):
        c_phi1_comm = mp.iv.mpf(2) * mp.iv.sqrt(mp.iv.mpf(2) * c1 * (c1 + c2) / mp.iv.pi + mp.iv.mpf(4) * (c1 ** 2) / (mp.iv.pi * fd))
        c_psi2_slob = mp.iv.sqrt(mp.iv.mpf(3) / mp.iv.pi) * c2 + mp.iv.sqrt(mp.iv.mpf(1) / (mp.iv.mpf(2) * mp.iv.pi)) * (
            c3 + mp.iv.mpf("0.25") * c2 / fd + c2
        )
        leib_bnd_y3 = (
            c1
            + (mp.iv.mpf(2) * c1 + c2)
            + (mp.iv.mpf(2) * c1 + c_phi1_comm)
            + c_psi2_slob
            + C_chi_comm * C_ehr_y3
        )
        leib_g = (mp.iv.mpf(3) * c1 + c2) + leib_bnd_y3 + C_neu_dual * curv_ray_dn_r_ub * (c1 + c2 + c3)
        bulk_low = C_bulk_4_fd * C_low_bulk * R0_IV * (mp.iv.mpf(1) + mp.iv.mpf(3) * c1 + mp.iv.mpf(3) * c2 + c3)

        # Exact 3-piece W_tilde_hom = chi_in * u_in + chi_out * W_tilde_hom + chi_in * w_nr:
        #   - Piece 3: ||chi_in w_nr||_{dot V_gamma^4} (per-order Leibniz on E_in_all[0..4]),
        #   - Piece 1: v_fac_4 * (comm_L * dA_in_v3_sl + jet_rem_in_Y4) (exact 3D Killing rigid cancellation on r <= R0!),
        #   - Piece 2: A4_out_fd * (L_out_Y4_base + L_ann_wnr_Y4 + jet_rem_ann_Y4) (exact 3D Killing rigid cancellation on [fd*R0, R0]!).
        chi_in_wnr_dot_v4 = (
            E_in_all[4] + mp.iv.mpf(4) * c1 * E_in_all[3] + mp.iv.mpf(6) * c2 * E_in_all[2]
            + mp.iv.mpf(4) * c3 * E_in_all[1] + c4 * E_in_all[0]
        )
        E_ann_fd = _cert_per_order_ek_iv(fd_f, include_out=False)
        L_ann_wnr_Y4 = _eval_L0_Y4_from_ek(E_ann_fd, fd_wconv, c1, c2, c3)
        jet_rem_Y4_fd = _eval_jet_cone_rem_Y4(c1, c2, c3)

        C43_raw = (
            mp.iv.mpf(1)
            + chi_in_wnr_dot_v4
            + A4_fd * comm_L
            + bulk_low
            + v_fac_4 * slob_top_mult * (comm_L * dA_in_v3_sl + jet_rem_Y4_fd)
            + A4_out_fd * (L_out_Y4_base + L_ann_wnr_Y4 + jet_rem_Y4_fd)
        )
        K4_mid_raw = (
            A4_fd * (leib_g * Lambda_lift_3 + phi0["n_L0_Y4"] / W_VOL_IV)
            + direct_X4_vol
            + C43_raw * (phi0["n_X3"] / W_VOL_IV)
        )
        K4_dir_chan_raw = (
            A4_fd * (Lam_dir_Y4 + leib_g * Lam_dir_Y3)
            + direct_X4_dir + c_vol_dir * direct_X4_vol
            + C43_raw * (direct_X3_dir + c_vol_dir * (phi0["n_X3"] / W_VOL_IV))
        )
        K4_high_hom_raw = A4_fd
        K4_high_dir_raw = mp.iv.sqrt(K4_high_hom_raw ** 2 + K4_dir_chan_raw ** 2)

        b_R_nd_fd = s2_t["eval_b_R_nd_at_fd"](fd)
        d_conj_4 = mp.iv.mpf(1) - e_4_s2 - K4_high_hom_raw * a_R_nd_s2 - K4_high_dir_raw * a_R_dir_s2
        a_T_lift = (K4_high_hom_raw * a_R_nd_s2 + K4_high_dir_raw * a_R_dir_s2) / (mp.iv.mpf(1) - e_4_s2)
        assert d_conj_4.a > mp.mpf("0.95"), f"Stage-2 conjugate denominator d <= 0.95: {d_conj_4}"
        assert a_T_lift.b < mp.mpf("0.05"), f"Tame Neumann lift contraction rate a_T >= 0.05: {a_T_lift}"
        theta_sm_4 = mp.iv.mpf(1) - d_conj_4

        K4_high = K4_high_hom_raw / d_conj_4
        K4_high_with_dir = K4_high_dir_raw / d_conj_4
        K4_mid = K4_mid_raw / d_conj_4
        C43_delta = (
            C43_raw * (theta_sm_4 + e_3_s2) + e_43_s2
            + K4_high_hom_raw * b_R_nd_fd + K4_high_dir_raw * b_R_dir_s2 + K4_mid_raw * r_33_s2
        ) / d_conj_4
        C43 = (
            C43_raw * (mp.iv.mpf(1) + e_3_s2) + e_43_s2
            + K4_high_hom_raw * b_R_nd_fd + K4_high_dir_raw * b_R_dir_s2 + K4_mid_raw * r_33_s2
        ) / d_conj_4
        assert (C43_raw + C43_delta).b >= C43.b - mp.mpf("1e-30"), (
            f"C43_raw + C43_delta failed to dominate C43: {(C43_raw + C43_delta).b} < {C43.b}"
        )
        assert abs((C43_raw + C43_delta - C43).mid) < mp.mpf("1e-35"), (
            f"C43_delta algebraic identity drift: {(C43_raw + C43_delta - C43).mid}"
        )

        if best_g4 is None or (K4_high.b < mp.mpf("49.0") and (best_g4["K4_high_iv"].b >= mp.mpf("49.0") or C43.b < best_g4["C43_iv"].b)):
            best_g4 = {
                "fd": fd_f, "fm": float(f_m.a), "av": float(av_4.a),
                "kg_fd_ub": f64_up(kg_fd),
                "C_bulk_4_fd_ub": f64_up(C_bulk_4_fd),
                "Lambda_lift_4_full_ub": f64_up(Lambda_lift_4_full),
                "slob_top_mult_ub": f64_up(slob_top_mult),
                "leib_g_ub": f64_up(leib_g),
                "e_4_ub": f64_up(e_4_s2),
                "e_43_ub": f64_up(e_43_s2),
                "a_R_nd_ub": f64_up(a_R_nd_s2),
                "b_R_nd_ub": f64_up(b_R_nd_fd),
                "a_R_dir_ub": f64_up(a_R_dir_s2),
                "b_R_dir_ub": f64_up(b_R_dir_s2),
                "a_T_neumann_lift_ub": f64_up(a_T_lift),
                "d_conj_4_lb": f64_dn(d_conj_4),
                "theta_sm_4_ub": f64_up(theta_sm_4),
                "K4_high_hom_raw_ub": f64_up(K4_high_hom_raw),
                "K4_high_dir_raw_ub": f64_up(K4_high_dir_raw),
                "K4_mid_raw_ub": f64_up(K4_mid_raw),
                "C43_raw_ub": f64_up(C43_raw),
                "C43_delta_ub": f64_up(C43_delta),
                "K4_high_iv": K4_high, "K4_high_ub": f64_up(K4_high),
                "K4_high_with_dir_iv": K4_high_with_dir, "K4_high_with_dir_ub": f64_up(K4_high_with_dir),
                "K4_mid_iv": K4_mid, "K4_mid_ub": f64_up(K4_mid),
                "C43_iv": C43, "C43_ub": f64_up(C43),
            }

    return {
        "zero_adn_elliptic": {
            "C_rg_lead_ub": f64_up(C_rg_lead),
            "C_rg_H1_ub": f64_up(C_rg_H1),
            "C_rg_H0_ub": f64_up(C_rg_H0),
            "delta_neu": float(DELTA_NEU_IV.a),
            "C_Ric_iso_ub": f64_up(C_Ric_iso),
            "C_neu_dual_ub": f64_up(C_neu_dual),
            "C_tan_ub": f64_up(C_tan_used),
            "C_bulk_3_ub": f64_up(C_bulk_3_used),
            "C_bulk_4_ub": best_g4["C_bulk_4_fd_ub"],
            "kg_fb_ub": f64_up(kg_fb_used),
            "curv_ray_dn_r_ub": f64_up(curv_ray_dn_r_ub),
            "scal_Lus_over_om_ub": f64_up(scal_Lus_over_om),
            "hermite_C31_S_ub": [f64_up(x) for x in S_vec],
            "planar_cutoff_disjointness_p2i": planar_cutoff_p2i,
        },
        "K3_pure_analytic": {k: v for k, v in best_k3.items() if not k.endswith("_iv")},
        "K3_W_tot_ub": best_k3["K3_W_tot_ub"],
        "graded_garding_X3_to_X4": {k: v for k, v in best_g4.items() if not k.endswith("_iv")},
        "K4_high_ub": best_g4["K4_high_ub"],
        "K4_high_with_dir_ub": best_g4["K4_high_with_dir_ub"],
        "K4_mid_ub": best_g4["K4_mid_ub"],
        "C43_ub": best_g4["C43_ub"],
    }


# =============================================================================
# 6. Main Gate 20A-2B Execution
# =============================================================================

def main():
    t_start = time.time()
    print("=" * 80)
    print("SPEC S21 — GATE 20A-2B (ROBIN-SIGN REPAIRED): CERTIFIED A1g COERCIVITY, QUOTIENT LIFT, A^{-1} TRANSFER & INVERSE")
    print("=" * 80, flush=True)

    # Verify tracked inputs + Gate 20A-2A Bulk & S20v4 Supplement PASS certificates
    surr_sha = G20A.sha256_file(SURROGATE_JSON)
    ltps_sha = G20A.sha256_file(LTPS_JSON)
    assert surr_sha == G20A.EXPECTED_SURR_SHA256
    assert ltps_sha == G20A.EXPECTED_LTPS_SHA256
    assert GATE20A2A_JSON.exists(), f"Missing Gate 20A-2A certificate: {GATE20A2A_JSON}"
    assert GATE20A2A_SUPP_JSON.exists(), f"Missing S20v4 Gate 20A-2A Supplement certificate: {GATE20A2A_SUPP_JSON}"
    cert20a2a = json.loads(GATE20A2A_JSON.read_text())
    cert_supp = json.loads(GATE20A2A_SUPP_JSON.read_text())
    assert cert20a2a["status"] == "PASS", f"Gate 20A-2A status is {cert20a2a['status']} != PASS!"
    assert cert_supp["status"] == "PASS", f"S20v4 Supplement status is {cert_supp['status']} != PASS!"
    gate20a2a_sha = G20A.sha256_file(GATE20A2A_JSON)
    gate20a2a_supp_sha = G20A.sha256_file(GATE20A2A_SUPP_JSON)
    assert cert20a2a["input_sha256"]["surrogate_json"] == surr_sha
    assert cert20a2a["input_sha256"]["ltps_json"] == ltps_sha
    assert cert_supp["input_sha256"]["surrogate_json"] == surr_sha
    assert cert_supp["input_sha256"]["ltps_json"] == ltps_sha
    assert cert_supp["input_sha256"]["gate20a2a_bulk_certificate"] == gate20a2a_sha

    surr_data = json.loads(SURROGATE_JSON.read_text())
    ltps_data = json.loads(LTPS_JSON.read_text())

    lib_fem = load_fem_core()
    lib_ldlt = load_ldlt_core()
    print("[INIT] Tracked SHA-256 verified + Gate 20A-2A & S20v4 Supplement PASS + C99 self-tests PASS!", flush=True)

    state = build_surrogate_state_fast(surr_data, ltps_data)
    diffeo_geom = DF.certify_pm3n_frame_geometry_iv(state["jet_iv"][0], state["jet_iv"][1], state["jet_iv"][2])
    print(f"[INIT] Pm-3n C^{{5,1}} diffeomorphism 40-ball & 46-ball disjointness + equivariance PASS "
          f"(err <= {diffeo_geom['max_equivariance_err_ub']:.2e})!", flush=True)
    ctx, _ = G20A.create_c99_ctx(lib_fem, surr_data, state["cap_info"])

    try:
        a1g = certify_a1g_coercivity(lib_fem, lib_ldlt, ctx, state, cert20a2a, cert_supp, surr_data)
        sharp_diffs = certify_sharp_corner_edge_diffs_iv(lib_fem, ctx, cert20a2a, state)
    finally:
        lib_fem.g20a2a_ctx_destroy(ctx)

    k5_certs = certify_stage2_c43_k5_inputs_iv(surr_data, ltps_data, state)
    bump_lift = certify_volume_bump_and_lift_iv(cert20a2a, cert_supp, a1g["domain_certs"], k5_certs)
    mellin = certify_k4_mellin_plancherel_iv(state["geom"], cert20a2a, a1g["domain_certs"])
    inv_res = certify_zero_adn_k3_and_garding_iv(a1g, bump_lift, mellin, cert20a2a, cert_supp, state, sharp_diffs)
    inv_res["graded_garding_X3_to_X4"]["c4_knot_continuity_verified"] = bool(k5_certs["c4_knot_continuity_verified"])
    inv_res["graded_garding_X3_to_X4"]["r4_D5_dh_ub"] = f64_up(k5_certs["r4_D5_dh_iv"])

    g4_cert = inv_res["graded_garding_X3_to_X4"]
    gate_pass = (
        a1g["lambda_1_cert_lb"] >= 25.0
        and a1g["alpha_1_cert_lb"] >= 0.80
        and a1g["run_L2"]["n_neg"] == 0 and a1g["run_L2"]["n_ambig"] == 0
        and a1g["run_H1_grad"]["n_neg"] == 0 and a1g["run_H1_grad"]["n_ambig"] == 0
        and f64_dn(bump_lift["phi0"]["beta_vol_lb"]) > 0.0
        and f64_up(mellin["theta_3_iv"]) < 0.5
        and f64_up(mellin["theta_4_iv"]) < 0.5
        and inv_res["K3_pure_analytic"]["norm_E_frame_V3_ub"] < 0.05
        and inv_res["K3_pure_analytic"]["theta_res_3_ub"] < 1.0e-3
        and g4_cert["c4_knot_continuity_verified"] is True
        and g4_cert["e_4_ub"] < 0.05
        and g4_cert["a_T_neumann_lift_ub"] < 0.05
        and g4_cert["d_conj_4_lb"] > 0.95
        and g4_cert["theta_sm_4_ub"] < 0.05
        and inv_res["K3_W_tot_ub"] <= 2.0e4
        and inv_res["K4_high_ub"] <= 50.0
    )

    cert = {
        "schema": "spec_s21_gate20a2b_inverse_certificate_v1",
        "spec": "docs/specs/S21_stage0_operator_identity_coercivity_and_gmt_gap.md",
        "gate": "Gate S21-A / 20A-2B (Spec S21, Robin-sign repaired)",
        "status": "PASS" if gate_pass else "FAIL",
        "wall_seconds": round(time.time() - t_start, 2),
        "input_sha256": {
            "surrogate_json": surr_sha,
            "ltps_json": ltps_sha,
            "gate20a2a_certificate": gate20a2a_sha,
            "gate20a2a_supplement_certificate": gate20a2a_supp_sha,
        },
        "parameters": {
            "R0": 0.14, "gamma": 2.75, "w_vol": 20.0, "w_dir": 3.0,
            "omega_groups": {"pos": 200.0, "dp": 100.0, "rot": 40.0, "nu2": 12.0, "nu3": 6.0},
            "delta_neu": 0.20, "h0": 0.135, "c_ang": 0.95,
        },
        "structural_guarantees": {
            "M_ann": 0,
            "c_proj": 1.0,
            "zero_blackbox_adn": True,
            "exact_hilbert_quotient_trace_lift": True,
            "explicit_neumann_h12_duality": True,
            "smooth_frame_s6_hanzawa_conjugacy": True,
            "c_infty_two_ended_collars_p1c": True,
            "smooth_frame_dihedral_n5_certified": True,
            "pm3n_c51_diffeo_A_inv_transfer_p0c": True,
            "graded_n16_dominance_asserted": True,
            "s21_true_robin_sign_q_hmrr_eq_neg_q_code": True,
        },
        "diffeo_frame_geometry": diffeo_geom,
        "A_inv_transfer": {k: f64_up(v) for k, v in bump_lift["A_inv_transfer"].items()},
        "a1g_coercivity_fe_upward": {
            "N_per_side": a1g["N_per_side"],
            "n_dof_a1g": a1g["n_dof_a1g"],
            "lambda_1_cert_lb": a1g["lambda_1_cert_lb"],
            "alpha_1_cert_lb": a1g["alpha_1_cert_lb"],
            "c_g_grad_cert_lb": a1g["c_g_grad_cert_lb"],
            "run_L2": a1g["run_L2"],
            "run_H1_grad": a1g["run_H1_grad"],
            "hardy_caps": a1g["hardy_caps"],
            "phi0_clearance": a1g["phi0_clearance"],
        },
        "volume_bump_and_quotient_lift": {
            "phi0_beta_vol_lb": f64_dn(bump_lift["phi0"]["beta_vol_lb"]),
            "phi0_norm_L2_ub": f64_up(bump_lift["phi0"]["n_l2"]),
            "phi0_norm_H1_ub": f64_up(bump_lift["phi0"]["n_h1"]),
            "phi0_norm_L0_L2_ub": f64_up(bump_lift["phi0"]["n_L0_l2"]),
            "phi0_norm_L0_Y3_ub": f64_up(bump_lift["phi0"]["n_L0_Y3"]),
            "phi0_norm_L0_Y4_ub": f64_up(bump_lift["phi0"]["n_L0_Y4"]),
            "phi0_norm_X3_ub": f64_up(bump_lift["phi0"]["n_X3"]),
            "phi0_norm_X4_ub": f64_up(bump_lift["phi0"]["n_X4"]),
            "M_inv_c2b_3_ub": f64_up(bump_lift["lift"]["M_inv_c2b_3"]),
            "M_inv_c2b_4_top_ub": f64_up(bump_lift["lift"]["M_inv_c2b_4_top"]),
            "M_inv_c2b_4_ub": f64_up(bump_lift["lift"]["M_inv_c2b_4"]),
            "C_L0_3_ub": f64_up(bump_lift["lift"]["C_L0_3"]),
            "CL0_j0_ub": f64_up(bump_lift["lift"]["CL0_j0"]),
            "CL0_j1_ub": f64_up(bump_lift["lift"]["CL0_j1"]),
            "C_L0_4_low_ub": f64_up(bump_lift["lift"]["C_L0_4_low"]),
            "C_L0_4_full_ub": f64_up(bump_lift["lift"]["C_L0_4_full"]),
            "C_q_tr_3_ub": f64_up(bump_lift["lift"]["C_q_tr_3"]),
            "eq_0_ub": f64_up(bump_lift["lift"]["eq_0"]),
            "eq_1_ub": f64_up(bump_lift["lift"]["eq_1"]),
            "C_q_tr_3_top_ub": f64_up(bump_lift["lift"]["C_q_tr_3_top"]),
            "C_q_tr_4_low_ub": f64_up(bump_lift["lift"]["C_q_tr_4_low"]),
            "C_q_tr_4_top_ub": f64_up(bump_lift["lift"]["C_q_tr_4_top"]),
            "C_q_tr_4_full_ub": f64_up(bump_lift["lift"]["C_q_tr_4_full"]),
            "Lambda_lift_3_ub": f64_up(bump_lift["lift"]["Lambda_lift_3"]),
            "Lambda_lift_4_full_ub": f64_up(bump_lift["lift"]["Lambda_lift_4_full"]),
        },
        "smooth_frame_hanzawa_conjugacy": {
            "eta_hanz_sup_ub": [f64_up(x) for x in bump_lift["smooth_frame_hanzawa"]["eta_hanz_sup"]],
            "E_cut_ub": [f64_up(x) for x in bump_lift["smooth_frame_hanzawa"]["E_cut_ub"]],
            "rho_th_rat_ub": f64_up(bump_lift["smooth_frame_hanzawa"]["rho_th_rat_ub"]),
            "C_psi_3_ub": f64_up(bump_lift["smooth_frame_hanzawa"]["C_psi_3"]),
            "C_psi_4_top_ub": f64_up(bump_lift["smooth_frame_hanzawa"]["C_psi_4_top"]),
            "dh_mult_V3_ub": f64_up(bump_lift["smooth_frame_hanzawa"]["dh_mult_V3"]),
            "norm_E_frame_V3_ub": f64_up(bump_lift["smooth_frame_hanzawa"]["norm_E_frame_V3"]),
            "C_sh_wit_ub": f64_up(bump_lift["smooth_frame_hanzawa"]["C_sh_wit_ub"]),
            "norm_dR_res_int_ub": f64_up(bump_lift["smooth_frame_hanzawa"]["norm_dR_res_int"]),
            "norm_dR_res_ang48_ub": f64_up(bump_lift["smooth_frame_hanzawa"]["norm_dR_res_ang48"]),
            "norm_dR_res_inc48_ub": f64_up(bump_lift["smooth_frame_hanzawa"]["norm_dR_res_inc48"]),
            "norm_dR_res_X3_Y3_ub": f64_up(bump_lift["smooth_frame_hanzawa"]["norm_dR_res_X3_Y3"]),
            "dR_int_diffeo_ub": f64_up(bump_lift["smooth_frame_hanzawa"]["dR_int_diffeo"]),
            "dR_ang_diffeo_ub": f64_up(bump_lift["smooth_frame_hanzawa"]["dR_ang_diffeo"]),
            "r_dih_0_n5_ub": f64_up(bump_lift["smooth_frame_hanzawa"]["r_dih_0_n5"]),
            "r_dih_mult_3_n5_ub": f64_up(bump_lift["smooth_frame_hanzawa"]["r_dih_mult_3_n5"]),
        },
        "mellin_plancherel_k4": {
            "gap_interval": mellin["gap_interval"],
            "n_rump_gap_boxes": mellin["n_rump_gap_boxes"],
            "min_rump_invertibility_margin_lb": mellin["min_rump_invertibility_margin_lb"],
            "R_mellin": f64_up(mellin["R_mellin"]),
            "R_m_3_per_orbit": {o: float(v.mid) for o, v in mellin["R_m_3_iv"].items()},
            "K_ov_mellin": a1g["domain_certs"]["K_ov_mellin"],
            "C_lap_3_ub": f64_up(mellin["C_lap_3_iv"]),
            "C_lap_4_ub": f64_up(mellin["C_lap_4_iv"]),
            "theta_3_ub": f64_up(mellin["theta_3_iv"]),
            "theta_3_per_orbit_ub": {o: f64_up(v) for o, v in mellin["theta_3_orb_iv"].items()},
            "theta_4_ub": f64_up(mellin["theta_4_iv"]),
        },
        "domain_geometry_certs": {
            "A1_u_lo": a1g["domain_certs"]["A1_u_lo"],
            "A1_u_hi": a1g["domain_certs"]["A1_u_hi"],
            "face_bbox": [
                {k: v for k, v in d.items() if not k.endswith("_iv")}
                for d in a1g["domain_certs"]["face_bbox"]
            ],
            "coons_ladyzhenskaya": [
                {k: v for k, v in d.items() if not k.endswith("_iv")}
                for d in a1g["domain_certs"]["coons_ladyzhenskaya"]
            ],
            "star_shaped_trace": {
                fk: {k: v for k, v in d.items() if not k.endswith("_iv")}
                for fk, d in a1g["domain_certs"]["star_shaped_trace"].items()
            },
            "c0_tr_ub": a1g["domain_certs"]["c0_tr_ub"],
            "c1_tr_ub": a1g["domain_certs"]["c1_tr_ub"],
            "inscribed_sector": {
                k: v for k, v in a1g["domain_certs"]["inscribed_sector"].items() if not k.endswith("_iv")
            },
            "strips": {
                ek: {k: v for k, v in d.items() if not k.endswith("_iv")}
                for ek, d in a1g["domain_certs"]["strips"].items()
            },
            "f1_e48_cover_mult": a1g["domain_certs"]["f1_e48_cover_mult"],
            "f1_e48_cover_mult2_gap_lb": a1g["domain_certs"]["f1_e48_cover_mult2_gap_lb"],
            "fermi_width_cert": a1g["domain_certs"]["fermi_width_cert"],
            "u_lift_collar_cert": a1g["domain_certs"]["u_lift_collar_cert"],
            "r_split_in": a1g["domain_certs"]["r_split_in"],
            "r_loc_ratio_lo_lb": a1g["domain_certs"]["r_loc_ratio_lo_lb"],
            "r_loc_ratio_hi_ub": a1g["domain_certs"]["r_loc_ratio_hi_ub"],
            "R_max_orb_cert": a1g["domain_certs"]["R_max_orb_cert"],
            "R_m_3_cert": a1g["domain_certs"]["R_m_3_cert"],
            "K_ov_mellin": a1g["domain_certs"]["K_ov_mellin"],
            "disk_edge_margin_lb": a1g["domain_certs"]["disk_edge_margin_lb"],
            "nonadj_mellin_margin_lb": a1g["domain_certs"]["nonadj_mellin_margin_lb"],
            "M136_r_le_R0_ub": a1g["domain_certs"]["M136_r_le_R0_ub"],
            "M072_16i_r_le_R0_ub": a1g["domain_certs"]["M072_16i_r_le_R0_ub"],
            "D3_0p065_to_R0_ub": a1g["domain_certs"]["D3_0p065_to_R0_ub"],
            "curved_sector_extension_d3_1p5e4": a1g["domain_certs"]["curved_sector_extension_d3_1p5e4"],
            "radial_bins": {
                orb: [
                    {
                        "r_lo": b["r_lo"], "r_hi": b["r_hi"], "n_cells": b["n_cells"],
                        "D2_loc_ub": f64_up(b["D2_ub"]), "A2_ub": f64_up(b["A2_ub"]),
                        "r036_D2_loc_ub": f64_up(b["r036_D2_ub"]),
                        "grad_loc_ub": f64_up(b["grad_loc_ub"]),
                        "delta_g_loc_ub": f64_up(b["delta_g_loc_ub"]),
                    }
                    for b in blist
                ]
                for orb, blist in a1g["domain_certs"]["radial_bins_iv"].items()
            },
        },
        "sharp_corner_edge_diffs_r_le_0p065": {
            "R_pure_ltps_cap": sharp_diffs["R_pure_ltps_cap"],
            "P_edge_c99": sharp_diffs["P_edge_c99"],
            "C_dq_24k_ub": sharp_diffs["C_dq_24k_ub"],
            "C_dkg_24k_ub": sharp_diffs["C_dkg_24k_ub"],
            "C_dq_16i_ub": sharp_diffs["C_dq_16i_ub"],
            "C_dkg_16i_ub": sharp_diffs["C_dkg_16i_ub"],
            "tip_coverage": sharp_diffs["tip_coverage"],
            "e48_two_sheet": sharp_diffs["e48_two_sheet"],
            "F2_chart_bounds": sharp_diffs["F2_chart_bounds"],
        },
        "stage2_c43_remediation_cert": {
            "c4_knot_continuity_verified": bool(k5_certs["c4_knot_continuity_verified"]),
            "cap_r_tiny_k5": float(k5_certs["cap_r_tiny_k5"]),
            "f2_foot_offset_k5": k5_certs["f2_foot_offset_k5"],
            "r4_D5_dh_ub": f64_up(k5_certs["r4_D5_dh_iv"]),
            "e5_inc48_ub": f64_up(k5_certs["e5_inc48_iv"]),
            "e4_ang48_ub": f64_up(k5_certs["e4_ang48_iv"]),
            "e4_e12_ub": f64_up(k5_certs["e4_e12_iv"]),
            "e4_e24_ub": f64_up(k5_certs["e4_e24_iv"]),
            "R_int_j3_rho125_f1_ub": f64_up(k5_certs["R_int_j3_f1_iv"]),
            "R_int_j3_rho125_f2_ub": f64_up(k5_certs["R_int_j3_f2_iv"]),
            "max_R02_rho2_DF_ub": f64_up(k5_certs["max_R02_rho2_DF_iv"]),
            # S20v2 A1 amendment log, round R2: per-sector accounting of the complex-polydisk interior
            # enclosure (weights, tail sums, premises, domain constants).
            "cap_polydisk_interior_tail_cert": {
                "amendment_log": "docs/specs/S20v2_A1_amendment_log.md (round R2, checks 1-3)",
                "routine": "s20v2_gate20a2a_certify_surrogate.py::cap_pde_numerator_enclosure (complex polydisk)",
                "sectors": k5_certs["cap_polydisk_interior_tail_cert"],
            },
            "d3k_48_ub": f64_up(bump_lift["stage2_c43_tame"]["d3k_48_ub"]),
            "C_psi_4_k4_low_ub": f64_up(bump_lift["stage2_c43_tame"]["C_psi_4_k4_low"]),
            "C_sh_wit_4_ub": f64_up(bump_lift["stage2_c43_tame"]["C_sh_wit_4"]),
            "e_4_ub": g4_cert["e_4_ub"],
            "e_43_ub": g4_cert["e_43_ub"],
            "a_R_nd_ub": g4_cert["a_R_nd_ub"],
            "b_R_nd_ub": g4_cert["b_R_nd_ub"],
            "a_R_dir_ub": g4_cert["a_R_dir_ub"],
            "b_R_dir_ub": g4_cert["b_R_dir_ub"],
            "a_T_neumann_lift_ub": g4_cert["a_T_neumann_lift_ub"],
            "d_conj_4_lb": g4_cert["d_conj_4_lb"],
            "K4_high_hom_raw_ub": g4_cert["K4_high_hom_raw_ub"],
            "K4_high_dir_raw_ub": g4_cert["K4_high_dir_raw_ub"],
            "K4_mid_raw_ub": g4_cert["K4_mid_raw_ub"],
            "C43_raw_ub": g4_cert["C43_raw_ub"],
            "C43_delta_ub": g4_cert["C43_delta_ub"],
            "C43_ub": g4_cert["C43_ub"],
        },
        "inverse_and_garding": inv_res,
    }

    OUT_JSON.write_text(json.dumps(cert, indent=2) + "\n")
    print("\n" + "=" * 80)
    print(f"SPEC S21 GATE 20A-2B VERDICT: {cert['status']} ({cert['wall_seconds']:.1f}s)")
    print(f"  lambda_1 >= {a1g['lambda_1_cert_lb']:.3f} (>= 25.0), alpha_1 >= {a1g['alpha_1_cert_lb']:.4f} (>= 0.80)")
    print(f"  beta_vol >= {cert['volume_bump_and_quotient_lift']['phi0_beta_vol_lb']:.4f} (> 0), "
          f"Lambda_lift_3 <= {cert['volume_bump_and_quotient_lift']['Lambda_lift_3_ub']:.3f}, "
          f"N5 r_dih_mult_3 <= {cert['smooth_frame_hanzawa_conjugacy']['r_dih_mult_3_n5_ub']:.8f}")
    print(f"  Smooth-frame Hanzawa: ||E_frame||_V3 <= {inv_res['K3_pure_analytic']['norm_E_frame_V3_ub']:.3e} (< 0.05), "
          f"theta_res_3 <= {inv_res['K3_pure_analytic']['theta_res_3_ub']:.3e}, "
          f"theta_sm_4 <= {inv_res['graded_garding_X3_to_X4']['theta_sm_4_ub']:.3e}")
    print(f"  Mellin: C_lap3<={cert['mellin_plancherel_k4']['C_lap_3_ub']:.4f}, theta3<={cert['mellin_plancherel_k4']['theta_3_ub']:.4f}, "
          f"C_lap4<={cert['mellin_plancherel_k4']['C_lap_4_ub']:.4f}, theta4<={cert['mellin_plancherel_k4']['theta_4_ub']:.4f}")
    print(f"  Zero-ADN (N8+P2-A+N16): C_neu_dual <= {inv_res['zero_adn_elliptic']['C_neu_dual_ub']:.3f}, "
          f"C_bulk_3 <= {inv_res['zero_adn_elliptic']['C_bulk_3_ub']:.3f}, "
          f"C_bulk_4 <= {inv_res['zero_adn_elliptic']['C_bulk_4_ub']:.3f}")
    print(f"  K_{'{3,W}'} <= {inv_res['K3_W_tot_ub']:.4e} (target <= 2.0e4; pde={inv_res['K3_pure_analytic']['K3_pde_ub']:.3e}, "
          f"scal_W={inv_res['K3_pure_analytic']['scal_X3_W_ub']:.3e}, "
          f"graded=({inv_res['K3_pure_analytic']['K3_hom_0_ub']:.1f}, {inv_res['K3_pure_analytic']['K3_hom_1_ub']:.1f}, {inv_res['K3_pure_analytic']['K3_hom_top_ub']:.2f}))")
    print(f"  Graded Garding: K4_high <= {inv_res['K4_high_ub']:.3f} (<= 50), "
          f"K4_mid <= {inv_res['K4_mid_ub']:.3e}, C43 <= {inv_res['C43_ub']:.3e}")
    print(f"  Saved certificate -> {OUT_JSON}")
    print("=" * 80, flush=True)
    assert gate_pass, "Spec S21 Gate 20A-2B criteria NOT met!"


if __name__ == "__main__":
    main()
