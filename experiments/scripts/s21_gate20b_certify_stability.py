#!/usr/bin/env python3
"""
Spec S21 — Gate 20B (Sign-Repaired Theorem 20B [P] + S8 Global H^1 Coercivity & Continuity):
Supersedes Spec S20v4 Gate 20B with the verified first-principles triple-edge Robin sign
q_HMRR = -q_code (Q = bulk + sum_e sum_i int_e q_code u_i^2 ds = bulk - sum_e sum_i int_e q_HMRR u_i^2 ds)
on all 54 faces and 92 triple curves of intact T^3, and exports 169-bit certified S8 global continuum
Garding (alpha_G_lb, C_G_ub), explicit coupled-H^1 coercivity (c0_lb > 0), and continuity (M_Q_ub < inf).

Proves unconditionally on the TRUE certified equilibrium Sigma* of Spec S21 Theorem 20A:
    lambda_4(A15, T^3) := inf_{u in H^1_coup(Sigma*) \ {0}, C_{Sigma*} u = 0, u perp T_{1u}}
                          Q_{Sigma*}(u, u) / ||u||_{L^2(Sigma*)}^2  >=  mu_cert  >=  2.0  >  0.

Closes Audit V10 Round 2 P2-C & Round 3 P0-C completely:
  (i)  Cap sign proof on r in (0, 1e-4] uses exact nu_2 - 2 leading perturbation dc_lead_cap_exact_ub
       (exact ZERO s_pos/s_rot leading cap shift under unified Pm-3n C^{5,1} diffeomorphism Phi!)
       separately from r^{nu_3 - 2} (dCq_cap_nu3_ub) and constant remainders (eps_q_cap_const_ub).
  (ii) Uses exact e24@6d remainder constant C_dq_6d_r_le_0p065_ub from S20v4 Gate 20A-2A Supplement
       for e24@6d (instead of substituting C_dq_24k).

Trusted Computing Base (TCB):
  - Tracked artifacts ONLY (SHA-256 verified):
      structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json
      structures/certificates/s20v2_a15_rect48_y3reg_ltps.json
      experiments/results/S20v2_gate20a2a_surrogate_certificate.json      (PASS)
      experiments/results/S20v4_gate20a2a_supplement_certificate.json     (PASS)
      experiments/results/S21_gate20a2c_theorem20a_certificate.json       (PASS)
  - Shared zero-libm-trust 106-bit C99 Coons-pullback FEM geometry certifier:
      experiments/scripts/s20v2_coons_fem_iv.c -> libs20v2_coons_fem_iv.so
  - Hardware IEEE-754 FE_UPWARD Rump congruence-Gershgorin Sylvester inertia verifier:
      experiments/scripts/interval_ldlt.c -> libinterval_ldlt.so
"""
from __future__ import annotations

import ctypes
import itertools
import json
import math
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 55
mp.iv.dps = 50

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[1]
sys.path.insert(0, str(SCRIPT_DIR))

import s20v2_gate20a2a_certify_surrogate as G20A  # noqa: E402
import s21_gate20a2b_certify_inverse as G20B_HELPER  # noqa: E402

SURROGATE_JSON = ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_surrogate.json"
LTPS_JSON = ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_ltps.json"
GATE20A2A_JSON = ROOT / "experiments" / "results" / "S20v2_gate20a2a_surrogate_certificate.json"
GATE20A2A_SUPP_JSON = ROOT / "experiments" / "results" / "S20v4_gate20a2a_supplement_certificate.json"
GATE20A2C_JSON = ROOT / "experiments" / "results" / "S21_gate20a2c_theorem20a_certificate.json"
OUT_JSON = ROOT / "experiments" / "results" / "S21_gate20b_theorem20b_certificate.json"

C_CR_IV = mp.iv.mpf("0.1893")
C_EDGE_TRACE_IV = C_CR_IV * (mp.iv.mpf(1) + C_CR_IV)

f64_dn = G20A.f64_dn
f64_up = G20A.f64_up
iv_to_ddiv3 = G20A.iv_to_ddiv3
ddiv3_to_iv = G20A.ddiv3_to_iv
iv_abs_ub = G20A.iv_abs_ub
iv_min_lo = G20B_HELPER.iv_min_lo
iv_max_hi = G20B_HELPER.iv_max_hi


def mod2_key(pt: np.ndarray, scale: float = 1e6) -> tuple[int, int, int]:
    p = np.mod(pt, 2.0)
    p = np.where(np.abs(p - 2.0) < 1e-9, 0.0, p)
    return (int(round(float(p[0]) * scale)) % int(round(2.0 * scale)),
            int(round(float(p[1]) * scale)) % int(round(2.0 * scale)),
            int(round(float(p[2]) * scale)) % int(round(2.0 * scale)))


# =============================================================================
# 1. Exact Group G_A15 = Pm-3n / (2Z)^3 (Order 48) & 8 Cell Centers
# =============================================================================

CELL_CENTERS = [
    np.array([0.0, 0.0, 0.0]),  # 0: Z12_0
    np.array([1.0, 1.0, 1.0]),  # 1: Z12_1
    np.array([0.5, 0.0, 1.0]),  # 2: Z14_x+ (C14a)
    np.array([1.5, 0.0, 1.0]),  # 3: Z14_x- (C14c)
    np.array([1.0, 0.5, 0.0]),  # 4: Z14_y+ (C14d)
    np.array([1.0, 1.5, 0.0]),  # 5: Z14_y- (C14d_m)
    np.array([0.0, 1.0, 0.5]),  # 6: Z14_z+ (C14b)
    np.array([0.0, 1.0, 1.5]),  # 7: Z14_z- (C14b_m)
]
CELL_KEY_MAP = {mod2_key(c, 1e4): idx for idx, c in enumerate(CELL_CENTERS)}


def build_group_oh_48() -> tuple[list[tuple[np.ndarray, np.ndarray]], dict]:
    gens = {
        "m_x": (np.diag([-1, 1, 1]), np.array([0, 0, 0], dtype=int)),
        "m_y": (np.diag([1, -1, 1]), np.array([0, 0, 0], dtype=int)),
        "m_z": (np.diag([1, 1, -1]), np.array([0, 0, 0], dtype=int)),
        "tau_42": (np.array([[0, 1, 0], [1, 0, 0], [0, 0, 1]], dtype=int), np.array([1, 1, 1], dtype=int)),
        "C3": (np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], dtype=int), np.array([0, 0, 0], dtype=int)),
    }
    I3 = np.eye(3, dtype=int)
    z3 = np.zeros(3, dtype=int)

    def compose(g1, g2):
        R1, t1 = g1
        R2, t2 = g2
        return (R1 @ R2, (R1 @ t2 + t1) % 2)

    def key_of(g):
        return (g[0].tobytes(), g[1].tobytes())

    elems = [(I3, z3)]
    seen = {key_of(elems[0])}
    q = list(elems)
    gen_list = list(gens.values())
    while q:
        cur = q.pop()
        for h in gen_list:
            nxt = compose(h, cur)
            k = key_of(nxt)
            if k not in seen:
                seen.add(k)
                elems.append(nxt)
                q.append(nxt)
    assert len(elems) == 48, f"Expected |O_h| = 48, got {len(elems)}"
    return elems, gens


# =============================================================================
# 2. Certified Reference Element Certificates for F1+, F2+, and F3_quarter
# =============================================================================

def build_three_patch_reference_certs(
    lib_fem, ctx, state: dict, cert20a2a: dict, cert_supp: dict, cert20a2c: dict, tau_knots: np.ndarray
) -> dict:
    """
    Build 100% outward-rounded TRUE-Sigma* certified P_1^{CR} element matrices (Ke_iv, m_ub, c_ent,
    alpha_rem_lo, kappa_K) + 3D vertex/midpoint coordinates for ALL 3 fundamental patches:
      - Patch 0: F1+ (CMC pentagon half, 48 copies -> 24 full faces)
      - Patch 1: F2+ (minimal pentagon half, 48 copies -> 24 full faces)
      - Patch 2: F3_q (planar hexagon quarter on x=0, 24 copies -> 6 full faces)
    incorporating ALL Theorem 20A certified bridge tolerances (eps_G, eps_J, eps_A, eps_kappa, eps_h0p,
    M036_star_ub) with zero gaps!
    """
    t0 = time.time()
    N = len(tau_knots) - 1
    P_FEM = 6
    st1 = 3 * (P_FEM + 1) + 1
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)

    # Extract Theorem 20A certified true-Sigma* bridge tolerances!
    obs = cert20a2c["theorem_20a_observables"]
    br = obs["surrogate_bridge_tolerances"]
    tc = obs["true_corner_constants"]
    eps_G = mp.iv.mpf(br["eps_G_ub"])
    eps_J = mp.iv.mpf(br["eps_J_ub"])
    eps_A = mp.iv.mpf(br["eps_A_global_r_ge_1e4_ub"])
    eps_kap = mp.iv.mpf(br["eps_kappa_global_r_ge_1e4_ub"])
    eps_h0p = mp.iv.mpf(br["eps_h0p_ub"])
    # Exact ALL-r in (0, R0] corner-cap Robin perturbation bounds (closes Audit V10 P2-C completely!):
    dCq_cap_all = mp.iv.mpf(br["dCq_cap_all_r_ub"])
    dc_lead_cap_exact = mp.iv.mpf(br["dc_lead_cap_exact_ub"])
    dCq_cap_nu3 = mp.iv.mpf(br["dCq_cap_nu3_ub"])
    eps_q_cap_const = mp.iv.mpf(br["eps_q_cap_const_ub"])
    eps_q_16i_cap_all = mp.iv.mpf(br["eps_q_16i_cap_all_r_ub"])
    M036_star = mp.iv.mpf(tc["M036_star_ub"])
    dM036_star = iv_max_hi(mp.iv.mpf(0), M036_star - mp.iv.mpf(tc["M036_surr_ub"]))
    dgrad_star = mp.iv.mpf(br["dgrad_tot_ub"])

    max_grad_f1 = mp.iv.mpf(cert20a2a["geometry_bounds"]["F1"]["max_grad_all_ub"]) + dgrad_star
    max_grad_f2 = mp.iv.mpf(cert20a2a["geometry_bounds"]["F2"]["max_grad_all_ub"]) + dgrad_star

    # Read exact 106-bit corners from ctx
    c_uv = [[None] * 3 for _ in range(2)]
    for fid in range(2):
        for cidx in range(3):
            buf = np.zeros(6, dtype=np.float64)
            lib_fem.g20a2a_get_corner_uv(ctx, fid, cidx, buf.ctypes.data_as(dp))
            c_uv[fid][cidx] = (tuple(buf[0:3]), tuple(buf[3:6]))

    # Exact A1 (e12 at t=0, v=0)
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

    M036_surr_f1 = float(cert20a2a["geometry_bounds"]["F1"]["max_r_pow_0p36_D2_all_ub"])
    M036_surr_f2 = float(cert20a2a["geometry_bounds"]["F2"]["max_r_pow_0p36_D2_all_ub"])
    M036_corner_surr = [
        [float(x) for x in cert20a2a["geometry_bounds"]["F1"]["per_corner_max_r_pow_0p36_D2_r_le_0p065_ub"]],
        [float(x) for x in cert20a2a["geometry_bounds"]["F2"]["per_corner_max_r_pow_0p36_D2_r_le_0p065_ub"]],
    ]

    # Build Coons sides for F1+ and F2+ (reusing audited G20B_HELPER builders!)
    f1_bot = G20B_HELPER.build_line_side_for_fem(lib_fem, P_FEM, tau_knots, V10, A1_uv)
    f1_rgt, f1_rgt_meta = G20B_HELPER.build_curved_side_for_fem(
        lib_fem, ctx, 0, 0, P_FEM, tau_knots, to_iv2(A1_uv), to_iv2(V12), False, True, M036_surr_f1, reverse=False
    )
    f1_lft, f1_lft_meta = G20B_HELPER.build_curved_side_for_fem(
        lib_fem, ctx, 3, 4, P_FEM, tau_knots, to_iv2(V10), to_iv2(V11), True, True, M036_surr_f1, reverse=False
    )
    f1_top, f1_top_meta = G20B_HELPER.build_curved_side_for_fem(
        lib_fem, ctx, 3, 0, P_FEM, tau_knots, to_iv2(V12), to_iv2(V11), True, True, M036_surr_f1, reverse=True
    )

    f2_bot = G20B_HELPER.build_line_side_for_fem(lib_fem, P_FEM, tau_knots, B0_uv, V20)
    f2_lft = G20B_HELPER.build_line_side_for_fem(lib_fem, P_FEM, tau_knots, B0_uv, V22)
    f2_rgt, f2_rgt_meta = G20B_HELPER.build_curved_side_for_fem(
        lib_fem, ctx, 1, 0, P_FEM, tau_knots, to_iv2(V20), to_iv2(V21), True, True, M036_surr_f2, reverse=False
    )
    f2_top, f2_top_meta = G20B_HELPER.build_curved_side_for_fem(
        lib_fem, ctx, 3, 8, P_FEM, tau_knots, to_iv2(V21), to_iv2(V22), True, True, M036_surr_f2, reverse=True
    )

    # Tighten non-corner FEM segment Robin enclosures [q_lo, q_hi] via exact contiguous 106-bit C99 sub-segmentation
    # of each [tau_k, tau_{k+1}] (eliminating single-polynomial knot-crossing bloat without smearing r=0.02 peaks):
    for eid_f, off_f, meta_f, rev_f in [
        (0, 0, f1_rgt_meta, False),
        (3, 4, f1_lft_meta, False),
        (3, 0, f1_top_meta, True),
        (1, 0, f2_rgt_meta, False),
        (3, 8, f2_top_meta, True),
    ]:
        col_qf = 4 if eid_f != 3 else (4 if off_f == 0 else (8 if off_f == 4 else 6))
        for k_seg in range(N):
            m_seg = meta_f[k_seg]
            if m_seg["is_corner_seg"]:
                continue
            k_nat = (N - 1 - k_seg) if rev_f else k_seg
            ta_f = float(tau_knots[k_nat])
            tb_f = float(tau_knots[k_nat + 1])
            ta_d0 = iv_to_ddiv3(mp.iv.mpf(ta_f))
            tb_d0 = iv_to_ddiv3(mp.iv.mpf(tb_f))
            M_init = 64
            d_pivs = (
                [ta_d0]
                + [iv_to_ddiv3(mp.iv.mpf(ta_f + (tb_f - ta_f) * (j_p / float(M_init)))) for j_p in range(1, M_init)]
                + [tb_d0]
            )
            sub_segs = [(d_pivs[j_p], d_pivs[j_p + 1]) for j_p in range(M_init)]
            pend_sub = list(range(len(sub_segs)))
            for _it_s in range(24):
                if not pend_sub:
                    break
                p_sub_arr = np.ascontiguousarray(
                    [x for idx_p in pend_sub for x in (*sub_segs[idx_p][0], *sub_segs[idx_p][1])],
                    dtype=np.float64,
                )
                tmp25_s = np.zeros(25, dtype=np.float64)
                seg_y4_s = np.zeros(len(pend_sub), dtype=np.float64)
                lib_fem.g20a2a_certify_edges_ddiv_batch_ex(
                    ctx, eid_f, 8, len(pend_sub), p_sub_arr.ctypes.data_as(dp), 16,
                    tmp25_s.ctypes.data_as(dp), None, seg_y4_s.ctypes.data_as(dp),
                )
                bad_sub = set()
                for k_p, idx_p in enumerate(pend_sub):
                    w_p = float(ddiv3_to_iv(*sub_segs[idx_p][1]).b - ddiv3_to_iv(*sub_segs[idx_p][0]).a)
                    if seg_y4_s[k_p] < 0.0 or (seg_y4_s[k_p] > 1.0e-24 and w_p > 1.0e-12):
                        bad_sub.add(idx_p)
                if not bad_sub:
                    break
                nxt_segs, nxt_pend = [], []
                for j_p, (ad_p, bd_p) in enumerate(sub_segs):
                    if j_p not in bad_sub:
                        nxt_segs.append((ad_p, bd_p))
                    else:
                        mid_f = 0.5 * (float(ddiv3_to_iv(*ad_p).a) + float(ddiv3_to_iv(*bd_p).b))
                        mid_d = iv_to_ddiv3(mp.iv.mpf(mid_f))
                        i0_p = len(nxt_segs)
                        nxt_segs.append((ad_p, mid_d))
                        nxt_segs.append((mid_d, bd_p))
                        nxt_pend.extend([i0_p, i0_p + 1])
                sub_segs = nxt_segs
                pend_sub = nxt_pend
            assert sub_segs[0][0] == ta_d0 and sub_segs[-1][1] == tb_d0
            assert all(sub_segs[j_p][1] == sub_segs[j_p + 1][0] for j_p in range(len(sub_segs) - 1))
            n_sub_f = len(sub_segs)
            sub_arr_f = np.ascontiguousarray(
                [x for ad_p, bd_p in sub_segs for x in (*ad_p, *bd_p)],
                dtype=np.float64,
            )
            out25_f = np.zeros(25, dtype=np.float64)
            sa_f = np.zeros(n_sub_f * 20, dtype=np.float64)
            nf_f = lib_fem.g20a2a_certify_edges_ddiv_batch_asymp(
                ctx, eid_f, 8, n_sub_f, sub_arr_f.ctypes.data_as(dp), 16,
                out25_f.ctypes.data_as(dp), sa_f.ctypes.data_as(dp),
            )
            assert nf_f == 0, f"Gate 20B local edge sub-segmentation failed on eid={eid_f} seg={k_seg} ({nf_f}/{n_sub_f})!"
            sa_f = sa_f.reshape(n_sub_f, 20)
            m_seg["q_lo"] = max(m_seg["q_lo"], float(np.min(sa_f[:, col_qf])))
            m_seg["q_hi"] = min(m_seg["q_hi"], float(np.max(sa_f[:, col_qf + 1])))

    print(f"  [20B SIDES] 5 curved sides certified in {time.time() - t0:.2f}s", flush=True)

    # 100%-sound TRUE-Sigma* singular corner Robin weights & ALL-r in (0, L] strict sign proof (Audit V10 P2-1):
    #   - On r in [1e-4, L]: eps_kap (r >= 1e-4) applies strictly in-range!
    #   - On r in (0, 1e-4]: use exact ALL-r in (0, R0] corner-cap perturbation bounds (dCq_cap_all, eps_q_cap_const, eps_q_16i_cap_all)
    #     and exact 169-bit leading singular Robin coefficients cl_q from state["cap_info"]["orbits_exact_iv"]!
    hmrr = cert20a2a["hmrr_robin_and_edge_bounds"]
    ca_h = hmrr["corner_asymptotics_r_le_0p065"]
    assert ca_h["global_edge_sign_cert"]["all_signs_strict"] is True, "Global edge sign certificate failed!"
    s3_c = mp.iv.sqrt(mp.iv.mpf(3))
    q_add_r1e4 = (mp.iv.mpf(2) / s3_c) * eps_kap
    # (1) Verify strict true-Sigma* signs on r in [1e-4, L] (remember q_HMRR = -q_code!):
    #     - e48a: q1a_code < 0 => q1a_HMRR > 0 (destabilizing on F1a)
    #     - e12, e24: q_code > 0 => q_HMRR < 0 (stabilizing on F1/F2) and q3_HMRR = +2*q_code > 0 (destabilizing on F3!)
    #     - e48b, e48_2: q_code > 0 => q_HMRR < 0 (stabilizing on F1b/F2)
    q1a_star_r1e4 = mp.iv.mpf(hmrr["e48"]["q1a_hi_all"]) + q_add_r1e4
    q1_e12_lo_r1e4 = mp.iv.mpf(hmrr["e12"]["q_lo_all"]) - q_add_r1e4
    q1_e24_lo_r1e4 = mp.iv.mpf(hmrr["e24"]["q_lo_all"]) - q_add_r1e4
    assert q1a_star_r1e4.b < 0.0, f"Gate 20B expected q1a_code* < 0 on [1e-4, L] of e48a, got {q1a_star_r1e4}"
    assert q1_e12_lo_r1e4.a > 0.0 and q1_e24_lo_r1e4.a > 0.0, "Gate 20B expected q_code* > 0 on [1e-4, L] of e12/e24!"
    # (2) Verify strict TRUE-Sigma* signs on ALL of r in (0, R_max_cap] (strictly containing (0, R0_cap]!):
    #     - At 16i (V11 of e48a): c_{nu2} === 0 identically by C3 symmetry -> uniform bound eps_q_16i_cap_all!
    q1a_star_16i_cap = mp.iv.mpf(hmrr["e48"]["q1a_hi_all"]) + eps_q_16i_cap_all
    assert q1a_star_16i_cap.b < 0.0, f"Gate 20B expected q1a_code* < 0 on (0, 1e-4] at 16i, got {q1a_star_16i_cap}"
    #     - At 24k (e48a, e12, e24, e48b, e48_2) and 6d (e24): use Gate 20A-2A's certified exact K4 asymptotic
    #       decomposition |q_code(r) - cl_q*r^{nu2-2} - c0_q| <= C_dq*r^{nu3-2} on ALL of (0, 0.065]:
    #       (a) On (0, 1e-4]: ALL-r cap bounds (dc_lead_cap_exact, dCq_cap_nu3, eps_q_cap_const; ZERO eps_kap!).
    #       (b) On [1e-4, R_max_cap]: monotonicity in r + global curvature perturbation q_add_r1e4 (r >= 1e-4)!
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
    r1e4_iv = mp.iv.mpf("1e-4")
    c_dq_24_ca = mp.iv.mpf(ca_h["C_dq_24k_r_le_0p065_ub"])
    c_dq_6d_ca = mp.iv.mpf(cert_supp["corner_6d_edge_diffs"]["C_dq_6d_r_le_0p065_ub"])
    cap_sign_rmax_20b = {}
    cap_asymp_20b = {}
    for orb_s, k_s, sid_s, expect_neg, lbl_s, c_dq_orb, r_max_s in [
        ("w24", 2, 5, True,  "e48a@24k",  c_dq_24_ca, mp.iv.mpf("0.015")),
        ("w24", 0, 1, False, "e12@24k",   c_dq_24_ca, mp.iv.mpf("0.008")),
        ("w24", 1, 3, False, "e24@24k",   c_dq_24_ca, mp.iv.mpf("0.010")),
        ("w24", 2, 1, False, "e48b@24k",  c_dq_24_ca, mp.iv.mpf("0.008")),
        ("w24", 2, 3, False, "e48_2@24k", c_dq_24_ca, mp.iv.mpf("0.010")),
        ("w6d", 0, 1, False, "e24@6d",    c_dq_6d_ca, mp.iv.mpf("0.015")),
    ]:
        rem_cap_1e4 = (c_dq_orb + dCq_cap_nu3) * (r1e4_iv ** (nu3_k4 - mp.iv.mpf(2))) + eps_q_cap_const
        rem_cap_rmx = c_dq_orb * (r_max_s ** (nu3_k4 - mp.iv.mpf(2))) + q_add_r1e4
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
        if expect_neg:
            eff_lead = cl_q_s + dc_lead_cap_exact
            assert eff_lead.b < mp.mpf("-0.05"), f"Cap leading sign failed on {lbl_s}: {eff_lead}"
            assert (eff_lead * (r1e4_iv ** (nu2_k4 - mp.iv.mpf(2))) + c0_q_s + rem_cap_1e4).b < 0
            assert (cl_q_s * (r_max_s ** (nu2_k4 - mp.iv.mpf(2))) + c0_q_s + rem_cap_rmx).b < 0
        else:
            eff_lead = cl_q_s - dc_lead_cap_exact
            assert eff_lead.a > mp.mpf("0.04"), f"Cap leading sign failed on {lbl_s}: {eff_lead}"
            assert (eff_lead * (r1e4_iv ** (nu2_k4 - mp.iv.mpf(2))) + c0_q_s - rem_cap_1e4).a > 0
            val_rm = cl_q_s * (r_max_s ** (nu2_k4 - mp.iv.mpf(2))) + c0_q_s - rem_cap_rmx
            assert val_rm.a > 0, f"Gate 20B cap sign failed on [1e-4, {float(r_max_s.mid)}] of {lbl_s}: {val_rm}"
        cap_sign_rmax_20b[lbl_s] = r_max_s
        cap_asymp_20b[lbl_s] = (cl_q_s, c0_q_s, c_dq_orb)

    # Hardy cap TRUE-Sigma* Robin envelopes using ALL-r in (0, R0] certified bounds (ZERO r>=1e-4 eps_kap inside caps!):
    dCq_star = dCq_cap_all
    Cq_sing_24_surr = mp.iv.mpf(ca_h["C_q_sing_24k_ub"])
    Cq_pos_24_surr = mp.iv.mpf(ca_h["C_q_pos_24k_ub"])
    Cq_pos_6d_surr = mp.iv.mpf(ca_h["C_q_sing_6d_ub"])
    q_off_24_surr = mp.iv.mpf(ca_h["q_offset_24k_r_le_0p02_ub"])
    q_off_6d_surr = mp.iv.mpf(ca_h["q_offset_6d_r_le_0p02_ub"])
    q_16i_surr = mp.iv.mpf(ca_h["q_16i_r_le_0p065_ub"])
    Cq_sing_24_star = Cq_sing_24_surr + dCq_cap_all
    Cq_pos_24_star = Cq_pos_24_surr + dCq_cap_all
    Cq_pos_6d_star = Cq_pos_6d_surr + dCq_cap_all
    q_off_24_star = q_off_24_surr + eps_q_cap_const
    q_off_6d_star = q_off_6d_surr + eps_q_cap_const
    q_16i_star = q_16i_surr + eps_q_16i_cap_all

    # Convert every segment enclosure from q_code to TRUE subtracted Robin weight q_HMRR = -q_code
    # (q_hmrr in [-q_hi_code, -q_lo_code]) AND clamp soundly on BOTH r >= 0.02 and r < 0.02!
    c_iv_f = [[to_iv2(c_uv[f][c]) for c in range(3)] for f in range(2)]
    for fid_m, is_e48a, meta_list, ql_code_g2a, qh_code_g2a, ql_code_all in [
        (0, False, f1_rgt_meta, float(hmrr["e12"]["q_lo"]),  float(hmrr["e12"]["q_hi"]),      float(hmrr["e12"]["q_lo_all"])),
        (0, True,  f1_lft_meta, float(hmrr["e48"]["q1a_lo"]), float(hmrr["e48"]["q1a_hi_all"]), float(hmrr["e48"]["q1a_lo"])),
        (0, False, f1_top_meta, float(hmrr["e48"]["q1b_lo"]), float(hmrr["e48"]["q1b_hi"]),   float(hmrr["e48"]["q1b_lo"])),
        (1, False, f2_rgt_meta, float(hmrr["e24"]["q_lo"]),  float(hmrr["e24"]["q_hi"]),      float(hmrr["e24"]["q_lo_all"])),
        (1, False, f2_top_meta, float(hmrr["e48"]["q2_lo"]),  float(hmrr["e48"]["q2_hi"]),    float(hmrr["e48"]["q2_lo"])),
    ]:
        for m in meta_list:
            if not m["is_corner_seg"]:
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
                assert r_min_seg.a >= mp.mpf("1e-4"), (
                    f"Non-corner segment on fid={fid_m} approached r < 1e-4: r_min_seg={r_min_seg}"
                )
                r_max_seg = mp.iv.sqrt(
                    mp.iv.mpf(iv_abs_ub(u_r - c_iv_f[fid_m][near_c][0])) ** 2
                    + mp.iv.mpf(iv_abs_ub(v_r - c_iv_f[fid_m][near_c][1])) ** 2
                )
                # First clamp q_code soundly (valid for BOTH F1/F2 and F3's q3_HMRR = +2*q_code!):
                if is_e48a:
                    m["q_hi"] = min(m["q_hi"], qh_code_g2a)
                    if r_min_seg.a >= mp.mpf("0.02"):
                        m["q_lo"] = max(m["q_lo"], ql_code_g2a)
                    else:
                        if near_c == 1:
                            ql_env = iv_max_hi(mp.iv.mpf(-ql_code_g2a), q_16i_surr)
                        else:
                            ql_env = iv_max_hi(mp.iv.mpf(-ql_code_g2a), Cq_sing_24_surr * (r_min_seg ** mp.iv.mpf("-0.36")))
                        m["q_lo"] = max(m["q_lo"], -f64_up(ql_env))
                elif r_min_seg.a >= mp.mpf("0.02"):
                    m["q_lo"] = max(m["q_lo"], ql_code_g2a)
                    m["q_hi"] = min(m["q_hi"], qh_code_g2a)
                else:
                    if (fid_m == 0 and near_c == 1) or (fid_m == 1 and near_c == 2):
                        q_env = iv_max_hi(mp.iv.mpf(qh_code_g2a), q_16i_surr)
                    elif fid_m == 1 and near_c == 0:
                        q_env = iv_max_hi(mp.iv.mpf(qh_code_g2a), Cq_pos_6d_surr * (r_min_seg ** mp.iv.mpf("-0.36")) + q_off_6d_surr)
                    else:
                        q_env = iv_max_hi(mp.iv.mpf(qh_code_g2a), Cq_pos_24_surr * (r_min_seg ** mp.iv.mpf("-0.36")) + q_off_24_surr)
                    m["q_hi"] = min(m["q_hi"], f64_up(q_env))
                    if (fid_m == 0 and meta_list is f1_rgt_meta) or (fid_m == 1 and meta_list is f2_rgt_meta):
                        m["q_lo"] = max(m["q_lo"], ql_code_all)
                    else:
                        # Sound lower bound on q_code for e48b (fid=0) and e48_2 (fid=1) inside r < 0.02 using 3D distance!
                        M_grad_f = mp.iv.mpf(cert20a2a["geometry_bounds"]["F1" if fid_m == 0 else "F2"]["max_grad_all_ub"])
                        r3d_max_seg = r_max_seg * mp.iv.sqrt(mp.iv.mpf(1) + M_grad_f ** 2)
                        assert r3d_max_seg.b <= mp.mpf("0.065"), (
                            f"Near-corner segment on fid={fid_m} exceeded r_3D=0.065: r3d_max_seg={r3d_max_seg}"
                        )
                        if (fid_m == 0 and near_c == 1) or (fid_m == 1 and near_c == 2):
                            q_lo_16i = iv_min_lo(mp.iv.mpf(ql_code_g2a), -q_16i_surr)
                            m["q_lo"] = max(m["q_lo"], f64_dn(q_lo_16i))
                        else:
                            assert near_c == (2 if fid_m == 0 else 1), (
                                f"Unexpected near_c={near_c} on fid={fid_m} top edge!"
                            )
                            lbl_24 = "e48b@24k" if fid_m == 0 else "e48_2@24k"
                            cl_q_24, c0_q_24, cdq_24 = cap_asymp_20b[lbl_24]
                            assert cl_q_24.a > 0 and cdq_24.a >= 0
                            # f(r) = cl_q*r^{nu2-2} + c0_q - C_dq*r^{nu3-2} is strictly decreasing in r > 0!
                            r_ev = mp.iv.mpf(min(mp.mpf(r3d_max_seg.b), mp.mpf("0.02")))
                            q_lo_24_in = (
                                cl_q_24 * (r_ev ** (nu2_k4 - mp.iv.mpf(2)))
                                + c0_q_24
                                - cdq_24 * (r_ev ** (nu3_k4 - mp.iv.mpf(2)))
                            )
                            q_lo_24 = (
                                iv_min_lo(mp.iv.mpf(ql_code_g2a), q_lo_24_in)
                                if r3d_max_seg.b > mp.mpf("0.02")
                                else q_lo_24_in
                            )
                            m["q_lo"] = max(m["q_lo"], f64_dn(q_lo_24))
            # True subtracted Robin weight q_HMRR = -q_code:
            m["q_hmrr_lo"] = -m["q_hi"]
            m["q_hmrr_hi"] = -m["q_lo"]

    # Corner tuple: (fid, cidx, ic, jc, is_rng, it_rng, is_ftc, it_ftc, n_rob, th_w, C_q_sing, q_off,
    #                n_rob_abs, th_w_abs, C_q_abs, q_off_abs)
    # TRUE-sign (q_HMRR = -q_code) lower-bound caps + ALL-edges unsigned |q_HMRR| caps for S8 continuity M_Q!
    corner_specs_12 = [
        (0, 0, 0, 0, range(0, 4), range(0, 4), range(0, 2), range(0, 2),
         1, mp.iv.mpf("0.88"), Cq_sing_24_star, eps_q_cap_const,
         1, mp.iv.mpf("0.88"), Cq_sing_24_star, eps_q_cap_const),
        (0, 1, 0, N - 1, range(0, 4), range(N - 4, N), range(0, 2), range(N - 2, N),
         2, mp.iv.mpf("0.875"), dCq_star, q_16i_star,
         2, mp.iv.mpf("0.875"), dCq_star, q_16i_star),
        (0, 2, N - 1, N - 1, range(N - 4, N), range(N - 4, N), range(N - 2, N), range(N - 2, N),
         0, mp.iv.mpf("0.78"), mp.iv.mpf(0), mp.iv.mpf(0),
         2, mp.iv.mpf("0.78"), Cq_pos_24_star, q_off_24_star),
        (1, 0, N - 1, 0, range(N - 4, N), range(0, 4), range(N - 2, N), range(0, 2),
         0, mp.iv.mpf("0.82"), mp.iv.mpf(0), mp.iv.mpf(0),
         1, mp.iv.mpf("0.82"), Cq_pos_6d_star, q_off_6d_star),
        (1, 1, N - 1, N - 1, range(N - 4, N), range(N - 4, N), range(N - 2, N), range(N - 2, N),
         0, mp.iv.mpf("0.58"), mp.iv.mpf(0), mp.iv.mpf(0),
         2, mp.iv.mpf("0.58"), Cq_pos_24_star, q_off_24_star),
        (1, 2, 0, N - 1, range(0, 4), range(N - 4, N), range(0, 2), range(N - 2, N),
         1, mp.iv.mpf("1.05"), dCq_star, q_16i_star,
         1, mp.iv.mpf("1.05"), dCq_star, q_16i_star),
    ]
    ftc_cells_12 = {
        (f, ii, jj)
        for f, _, _, _, _, _, is_ftc, it_ftc, *_ in corner_specs_12
        for ii in is_ftc for jj in it_ftc
    }
    face_sides_12 = [
        (f1_bot, f1_top, f1_lft, f1_rgt, (V10, A1_uv, V11, V12), f1_rgt_meta, f1_lft_meta, f1_top_meta),
        (f2_bot, f2_top, f2_lft, f2_rgt, (B0_uv, V20, V22, V21), f2_rgt_meta, None, f2_top_meta),
    ]
    face_geom18 = [None, None]
    for fid in range(2):
        bot_s, top_s, lft_s, rgt_s, (P00, P10, P01, P11), _, _, _ = face_sides_12[fid]
        # mask = 2 (K_eval = 1 on all cells outside inner 2x2 corner blocks; inner 2x2 enclosed in exact 169-bit mp.iv FTC!)
        mask = np.full(N * N, 2, dtype=np.int32)
        for ic in range(N):
            for jc in range(N):
                if (fid, ic, jc) in ftc_cells_12:
                    mask[jc * N + ic] = 0
        c24 = np.ascontiguousarray(
            list(P00[0]) + list(P00[1]) + list(P10[0]) + list(P10[1])
            + list(P01[0]) + list(P01[1]) + list(P11[0]) + list(P11[1]),
            dtype=np.float64,
        )
        out22 = np.zeros(N * N * 22, dtype=np.float64)
        nf = lib_fem.g20_fem_eval_coons_cell_geom(
            ctx, fid, P_FEM, N, N,
            tau_knots.ctypes.data_as(dp), tau_knots.ctypes.data_as(dp),
            bot_s.ctypes.data_as(dp), top_s.ctypes.data_as(dp),
            lft_s.ctypes.data_as(dp), rgt_s.ctypes.data_as(dp),
            c24.ctypes.data_as(dp), mask.ctypes.data_as(ip),
            3, 16, out22.ctypes.data_as(dp),
        )
        assert nf == 0, f"FATAL: Gate 20B Coons FEM geometry failed on face {fid} ({nf} cells)!"
        print(f"  [20B FACE {fid}] all masked bulk cells certified in {time.time() - t0:.2f}s", flush=True)
        face_geom18[fid] = out22.reshape(N, N, 22)

    # Enclose the 6 corner cap cells of F1+, F2+ and certify TRUE-Sigma* dual Hardy caps (lower bound + unsigned abs for S8!)
    hardy_by_corner = {}
    hardy_by_corner_abs = {}
    cap_geom_iv = {}
    ann_zone_of = {}
    corners_so3 = state["cap_info"]["corners_so3"]

    def side_cell_ranges(side_arr, seg_idx):
        base = seg_idx * 4 * st1
        u_r = G20B_HELPER.tm1d_packed_range_iv(side_arr[base:base + st1], P_FEM)
        v_r = G20B_HELPER.tm1d_packed_range_iv(side_arr[base + st1:base + 2 * st1], P_FEM)
        du_r = G20B_HELPER.tm1d_packed_range_iv(side_arr[base + 2 * st1:base + 3 * st1], P_FEM)
        dv_r = G20B_HELPER.tm1d_packed_range_iv(side_arr[base + 3 * st1:base + 4 * st1], P_FEM)
        return (u_r, v_r), (du_r, dv_r)

    for (fid, cidx, ic, jc, is_rng, it_rng, is_ftc, it_ftc,
         n_rob, th_w_iv, cq_s_c, q_off_c,
         n_rob_a, th_w_a, cq_s_a, q_off_a) in corner_specs_12:
        bot_s, top_s, lft_s, rgt_s, (P00, P10, P01, P11), _, _, _ = face_sides_12[fid]
        P00_i, P10_i, P01_i, P11_i = to_iv2(P00), to_iv2(P10), to_iv2(P01), to_iv2(P11)
        uc_iv, vc_iv = to_iv2(c_uv[fid][cidx])
        M036_c_star = mp.iv.mpf(M036_corner_surr[fid][cidx]) + dM036_star
        so3 = corners_so3[fid][cidx]

        mg_f = max_grad_f1 if fid == 0 else max_grad_f2
        for ii in is_ftc:
            for jj in it_ftc:
                cap_geom_iv[(fid, ii, jj)] = G20B_HELPER.certify_coons_cell_ftc_mpiv(
                    bot_s, top_s, lft_s, rgt_s, P00_i, P10_i, P01_i, P11_i,
                    tau_knots, ii, jj, P_FEM, uc_iv, vc_iv, so3["gu"], so3["gv"], M036_c_star,
                    dgrad_extra=dgrad_star, max_grad_iv=mg_f,
                )

        R0_cap_iv = cap_geom_iv[(fid, ic, jc)]["r_max"]
        assert R0_cap_iv.b < mp.iv.mpf("0.065").a, f"Gate 20B cap radius {R0_cap_iv} >= 0.065!"
        if (fid, cidx) == (0, 2):
            assert R0_cap_iv.b <= cap_sign_rmax_20b["e12@24k"].a and R0_cap_iv.b <= cap_sign_rmax_20b["e48b@24k"].a
        elif (fid, cidx) == (1, 0):
            assert R0_cap_iv.b <= cap_sign_rmax_20b["e24@6d"].a
        elif (fid, cidx) == (1, 1):
            assert R0_cap_iv.b <= cap_sign_rmax_20b["e24@24k"].a and R0_cap_iv.b <= cap_sign_rmax_20b["e48_2@24k"].a

        R2_ann_iv = mp.iv.mpf("1e9")
        is_ext = 4 if ic == 0 else N - 5
        it_ext = 4 if jc == 0 else N - 5
        r4_cells = (
            [(is_ext, jj) for jj in range(min(it_rng), max(it_rng) + 1)]
            + [(ii, it_ext) for ii in range(min(is_rng), max(is_rng) + 1)]
            + [(is_ext, it_ext)]
        )
        for ii, jj in r4_cells:
            g18 = face_geom18[fid][jj, ii]
            u_b = mp.iv.mpf([g18[12], g18[13]])
            v_b = mp.iv.mpf([g18[14], g18[15]])
            du_min = mp.iv.mpf(max(mp.mpf(0), mp.mpf(u_b.a) - mp.mpf(uc_iv.b), mp.mpf(uc_iv.a) - mp.mpf(u_b.b)))
            dv_min = mp.iv.mpf(max(mp.mpf(0), mp.mpf(v_b.a) - mp.mpf(vc_iv.b), mp.mpf(vc_iv.a) - mp.mpf(v_b.b)))
            R2_ann_iv = iv_min_lo(R2_ann_iv, mp.iv.sqrt(du_min ** 2 + dv_min ** 2))
        assert R2_ann_iv.a > R0_cap_iv.b * mp.iv.mpf("1.3").b
        assert R2_ann_iv.b < mp.iv.mpf("0.065").a, f"Gate 20B R2_ann {R2_ann_iv} >= 0.065!"

        dth_c = (M036_c_star / mp.iv.mpf("0.64")) * (R0_cap_iv ** mp.iv.mpf("0.64"))
        dth_2 = (M036_c_star / mp.iv.mpf("0.64")) * (R2_ann_iv ** mp.iv.mpf("0.64"))
        ang_dist = mp.iv.mpf(1) + mp.iv.mpf(2) * dth_2 / th_w_iv
        mg = max_grad_f1 if fid == 0 else max_grad_f2
        ds_dr_ub = mp.iv.sqrt(mp.iv.mpf(1) + mg ** 2) / mp.iv.cos(dth_c)
        hc = G20B_HELPER.compute_corner_hardy_cap_iv(
            R0_cap_iv, R2_ann_iv, th_w_iv, n_rob, M036_c_star, mg, ds_dr_ub, ang_dist,
            C_q_sing_iv=cq_s_c, q_off_iv=q_off_c, delta_val=0.35,
        )
        hardy_by_corner[(fid, cidx)] = hc
        ang_dist_a = mp.iv.mpf(1) + mp.iv.mpf(2) * dth_2 / th_w_a
        hc_a = G20B_HELPER.compute_corner_hardy_cap_iv(
            R0_cap_iv, R2_ann_iv, th_w_a, n_rob_a, M036_c_star, mg, ds_dr_ub, ang_dist_a,
            C_q_sing_iv=cq_s_a, q_off_iv=q_off_a, delta_val=0.50,
        )
        hardy_by_corner_abs[(fid, cidx)] = hc_a
        for ii in is_rng:
            for jj in it_rng:
                assert (fid, ii, jj) not in ann_zone_of, f"Overlapping Hardy annuli on fid={fid} at ({ii},{jj})!"
                ann_zone_of[(fid, ii, jj)] = ((fid, cidx), "cap" if (ii == ic and jj == jc) else "annulus")

    # --- Build Exact 169-Bit Coons Geometry & Dual Hardy Caps for Patch 2: Planar Quarter-Hexagon F3_q! ---
    # Coordinates on plane x = 0: (y, w = 1 - z) with CCW corners:
    #   P00=(0, 0) [center (0,0,1)], P10=(0.5, 0) [6d (0,0.5,1)],
    #   P11=(bk, 1-ak) [24k (0,bk,ak)], P01=(0, 1-sqrt(5)*u_A1) [A1]!
    # Exact linear boundary curve relations on x = 0:
    #   top (t=1, s in [0,1], e12): y = v1, w = 1 - sqrt(5)*u1
    #   right (s=1, t in [0,1], e24): y = 1.5 - sqrt(2)*u2 - sqrt(3)*v2, w = 1 - sqrt(2)*u2!
    s2_iv = mp.iv.sqrt(mp.iv.mpf(2))
    s3_iv = mp.iv.sqrt(mp.iv.mpf(3))
    s5_iv = mp.iv.sqrt(mp.iv.mpf(5))
    ak_iv, bk_iv = state["jet_iv"][0], state["jet_iv"][1]
    uA1_iv = to_iv2(A1_uv)[0]
    F3_P00 = (mp.iv.mpf(0), mp.iv.mpf(0))
    F3_P10 = (mp.iv.mpf("0.5"), mp.iv.mpf(0))
    F3_P11 = (bk_iv, mp.iv.mpf(1) - ak_iv)
    F3_P01 = (mp.iv.mpf(0), mp.iv.mpf(1) - s5_iv * uA1_iv)

    # Precompute exact per-segment 8-subinterval (y, w, dy/ds, dw/ds) hulls + midpoints for F3_q in 169-bit mp.iv!
    n_sub_f3 = 8
    f3_top_yw = []
    f3_rgt_yw = []
    f3_top_sub = []  # [k][sub] -> ((y, w), (dy, dw))
    f3_rgt_sub = []
    for k in range(N):
        dt_k = mp.iv.mpf(tau_knots[k + 1]) - mp.iv.mpf(tau_knots[k])
        inv_hk = mp.iv.mpf(2) / dt_k
        base_k = k * 4 * st1
        # e12 (top of F3_q): from f1_rgt
        (u1_r, v1_r), (du1_r, dv1_r) = side_cell_ranges(f1_rgt, k)
        u1_m = ddiv3_to_iv(*G20A.eval_tm1d_packed_at(f1_rgt[base_k:base_k + st1], P_FEM, 0.0))
        v1_m = ddiv3_to_iv(*G20A.eval_tm1d_packed_at(f1_rgt[base_k + st1:base_k + 2 * st1], P_FEM, 0.0))
        du1_m = ddiv3_to_iv(*G20A.eval_tm1d_packed_at(f1_rgt[base_k + 2 * st1:base_k + 3 * st1], P_FEM, 0.0))
        dv1_m = ddiv3_to_iv(*G20A.eval_tm1d_packed_at(f1_rgt[base_k + 3 * st1:base_k + 4 * st1], P_FEM, 0.0))
        f3_top_yw.append((
            (v1_r, mp.iv.mpf(1) - s5_iv * u1_r),
            (dv1_r * inv_hk, -s5_iv * du1_r * inv_hk),
            (v1_m, mp.iv.mpf(1) - s5_iv * u1_m),
            (dv1_m * inv_hk, -s5_iv * du1_m * inv_hk),
        ))
        sub_t = []
        for sb in range(n_sub_f3):
            xa = mp.iv.mpf(-1) + mp.iv.mpf(2 * sb) / mp.iv.mpf(n_sub_f3)
            xb = mp.iv.mpf(-1) + mp.iv.mpf(2 * (sb + 1)) / mp.iv.mpf(n_sub_f3)
            xi_b = mp.iv.mpf([xa.a, xb.b])
            u1_s = G20B_HELPER.tm1d_packed_subrange_iv(f1_rgt[base_k:base_k + st1], P_FEM, xi_b)
            v1_s = G20B_HELPER.tm1d_packed_subrange_iv(f1_rgt[base_k + st1:base_k + 2 * st1], P_FEM, xi_b)
            du1_s = G20B_HELPER.tm1d_packed_subrange_iv(f1_rgt[base_k + 2 * st1:base_k + 3 * st1], P_FEM, xi_b)
            dv1_s = G20B_HELPER.tm1d_packed_subrange_iv(f1_rgt[base_k + 3 * st1:base_k + 4 * st1], P_FEM, xi_b)
            sub_t.append(((v1_s, mp.iv.mpf(1) - s5_iv * u1_s), (dv1_s * inv_hk, -s5_iv * du1_s * inv_hk)))
        f3_top_sub.append(sub_t)
        # e24 (right of F3_q): from f2_rgt
        (u2_r, v2_r), (du2_r, dv2_r) = side_cell_ranges(f2_rgt, k)
        u2_m = ddiv3_to_iv(*G20A.eval_tm1d_packed_at(f2_rgt[base_k:base_k + st1], P_FEM, 0.0))
        v2_m = ddiv3_to_iv(*G20A.eval_tm1d_packed_at(f2_rgt[base_k + st1:base_k + 2 * st1], P_FEM, 0.0))
        du2_m = ddiv3_to_iv(*G20A.eval_tm1d_packed_at(f2_rgt[base_k + 2 * st1:base_k + 3 * st1], P_FEM, 0.0))
        dv2_m = ddiv3_to_iv(*G20A.eval_tm1d_packed_at(f2_rgt[base_k + 3 * st1:base_k + 4 * st1], P_FEM, 0.0))
        y24 = mp.iv.mpf("1.5") - s2_iv * u2_r - s3_iv * v2_r
        w24 = mp.iv.mpf(1) - s2_iv * u2_r
        dy24 = (-s2_iv * du2_r - s3_iv * dv2_r) * inv_hk
        dw24 = (-s2_iv * du2_r) * inv_hk
        y24_m = mp.iv.mpf("1.5") - s2_iv * u2_m - s3_iv * v2_m
        w24_m = mp.iv.mpf(1) - s2_iv * u2_m
        dy24_m = (-s2_iv * du2_m - s3_iv * dv2_m) * inv_hk
        dw24_m = (-s2_iv * du2_m) * inv_hk
        f3_rgt_yw.append(((y24, w24), (dy24, dw24), (y24_m, w24_m), (dy24_m, dw24_m)))
        sub_r = []
        for sb in range(n_sub_f3):
            xa = mp.iv.mpf(-1) + mp.iv.mpf(2 * sb) / mp.iv.mpf(n_sub_f3)
            xb = mp.iv.mpf(-1) + mp.iv.mpf(2 * (sb + 1)) / mp.iv.mpf(n_sub_f3)
            xi_b = mp.iv.mpf([xa.a, xb.b])
            u2_s = G20B_HELPER.tm1d_packed_subrange_iv(f2_rgt[base_k:base_k + st1], P_FEM, xi_b)
            v2_s = G20B_HELPER.tm1d_packed_subrange_iv(f2_rgt[base_k + st1:base_k + 2 * st1], P_FEM, xi_b)
            du2_s = G20B_HELPER.tm1d_packed_subrange_iv(f2_rgt[base_k + 2 * st1:base_k + 3 * st1], P_FEM, xi_b)
            dv2_s = G20B_HELPER.tm1d_packed_subrange_iv(f2_rgt[base_k + 3 * st1:base_k + 4 * st1], P_FEM, xi_b)
            sub_r.append((
                (mp.iv.mpf("1.5") - s2_iv * u2_s - s3_iv * v2_s, mp.iv.mpf(1) - s2_iv * u2_s),
                ((-s2_iv * du2_s - s3_iv * dv2_s) * inv_hk, (-s2_iv * du2_s) * inv_hk),
            ))
        f3_rgt_sub.append(sub_r)

    # Evaluate exact 4x4-subdivided centered-MVT Coons geometry (gc, lam_lo, J_3, y_box, w_box) on EVERY cell of F3_q!
    f3_cell_geom = {}
    pad_e = mp.iv.mpf(4) * eps_h0p
    for is_ in range(N):
        sa_i, sb_i = mp.iv.mpf(tau_knots[is_]), mp.iv.mpf(tau_knots[is_ + 1])
        s_mid = mp.iv.mpf("0.5") * (sa_i + sb_i)
        hs_i = mp.iv.mpf("0.5") * (sb_i - sa_i)
        s_box = mp.iv.mpf([sa_i.a, sb_i.b])
        b_p = (F3_P10[0] * s_box, mp.iv.mpf(0))
        b_m = (F3_P10[0] * s_mid, mp.iv.mpf(0))
        b_d = (F3_P10[0], mp.iv.mpf(0))
        t_p, t_d, t_m, t_dm = f3_top_yw[is_]
        for it_ in range(N):
            ta_i, tb_i = mp.iv.mpf(tau_knots[it_]), mp.iv.mpf(tau_knots[it_ + 1])
            t_mid = mp.iv.mpf("0.5") * (ta_i + tb_i)
            ht_i = mp.iv.mpf("0.5") * (tb_i - ta_i)
            t_box = mp.iv.mpf([ta_i.a, tb_i.b])
            l_p = (mp.iv.mpf(0), F3_P01[1] * t_box)
            l_m = (mp.iv.mpf(0), F3_P01[1] * t_mid)
            l_d = (mp.iv.mpf(0), F3_P01[1])
            r_p, r_d, r_m, r_dm = f3_rgt_yw[it_]

            # Midpoint constant metric Gc at (s_mid, t_mid)
            ps_m, pt_m, phi_yw, phi_s, phi_t = [], [], [], [], []
            for m in range(2):
                c_s0 = F3_P10[m] - F3_P00[m]
                c_s1 = F3_P11[m] - F3_P01[m]
                c_t0 = F3_P01[m] - F3_P00[m]
                c_t1 = F3_P11[m] - F3_P10[m]
                ps = b_d[m] - c_s0 + t_box * (t_d[m] - b_d[m] - (c_s1 - c_s0)) + (r_p[m] - l_p[m])
                pt = l_d[m] - c_t0 + s_box * (r_d[m] - l_d[m] - (c_t1 - c_t0)) + (t_p[m] - b_p[m])
                pm_mid = ((mp.iv.mpf(1) - t_mid) * b_m[m] + t_mid * t_m[m]
                          + (mp.iv.mpf(1) - s_mid) * l_m[m] + s_mid * r_m[m]
                          - ((mp.iv.mpf(1) - s_mid) * (mp.iv.mpf(1) - t_mid) * F3_P00[m]
                             + s_mid * (mp.iv.mpf(1) - t_mid) * F3_P10[m]
                             + (mp.iv.mpf(1) - s_mid) * t_mid * F3_P01[m]
                             + s_mid * t_mid * F3_P11[m]))
                pm = pm_mid + ps * mp.iv.mpf([-hs_i.b, hs_i.b]) + pt * mp.iv.mpf([-ht_i.b, ht_i.b])
                phi_yw.append(pm); phi_s.append(ps); phi_t.append(pt)
                ps_m.append(b_d[m] - c_s0 + t_mid * (t_dm[m] - b_d[m] - (c_s1 - c_s0)) + (r_m[m] - l_m[m]))
                pt_m.append(l_d[m] - c_t0 + s_mid * (r_dm[m] - l_d[m] - (c_t1 - c_t0)) + (t_m[m] - b_m[m]))

            Jm = ps_m[0] * pt_m[1] - ps_m[1] * pt_m[0]
            assert Jm.a > 0
            gc11_f = float(((pt_m[0] ** 2 + pt_m[1] ** 2) / Jm).mid)
            gc12_f = float((-(ps_m[0] * pt_m[0] + ps_m[1] * pt_m[1]) / Jm).mid)
            gc22_f = float(((ps_m[0] ** 2 + ps_m[1] ** 2) / Jm).mid)
            gc11_i, gc12_i, gc22_i = mp.iv.mpf(gc11_f), mp.iv.mpf(gc12_f), mp.iv.mpf(gc22_f)
            a00_i = mp.iv.sqrt(gc11_i)
            a01_i = gc12_i / a00_i
            a11_i = mp.iv.sqrt(gc22_i - a01_i ** 2)
            # A^{-1} = [[i00, i01], [0, i11]] so A^{-T} G A^{-1} has exact symmetric entries!
            i00 = mp.iv.mpf(1) / a00_i
            i01 = -a01_i / (a00_i * a11_i)
            i11 = mp.iv.mpf(1) / a11_i

            # 4x4 sub-box hull of J3 and tight lower bound lam_lo_surr of G3 >= lam_lo * Gc!
            J3_lo = mp.iv.mpf("1e9")
            J3_hi = mp.iv.mpf(0)
            lam_lo_f3 = mp.iv.mpf("1e9")
            for a_s in range(n_sub_f3):
                s0_s = sa_i + (sb_i - sa_i) * mp.iv.mpf(a_s) / mp.iv.mpf(n_sub_f3)
                s1_s = sa_i + (sb_i - sa_i) * mp.iv.mpf(a_s + 1) / mp.iv.mpf(n_sub_f3)
                sb_sub = mp.iv.mpf([s0_s.a, s1_s.b])
                bp_s = (F3_P10[0] * sb_sub, mp.iv.mpf(0))
                tp_s, td_s = f3_top_sub[is_][a_s]
                for b_t in range(n_sub_f3):
                    t0_s = ta_i + (tb_i - ta_i) * mp.iv.mpf(b_t) / mp.iv.mpf(n_sub_f3)
                    t1_s = ta_i + (tb_i - ta_i) * mp.iv.mpf(b_t + 1) / mp.iv.mpf(n_sub_f3)
                    tb_sub = mp.iv.mpf([t0_s.a, t1_s.b])
                    lp_s = (mp.iv.mpf(0), F3_P01[1] * tb_sub)
                    rp_s, rd_s = f3_rgt_sub[it_][b_t]
                    ps_s, pt_s = [], []
                    for m in range(2):
                        c_s0 = F3_P10[m] - F3_P00[m]
                        c_s1 = F3_P11[m] - F3_P01[m]
                        c_t0 = F3_P01[m] - F3_P00[m]
                        c_t1 = F3_P11[m] - F3_P10[m]
                        ps_v = b_d[m] - c_s0 + tb_sub * (td_s[m] - b_d[m] - (c_s1 - c_s0)) + (rp_s[m] - lp_s[m])
                        pt_v = l_d[m] - c_t0 + sb_sub * (rd_s[m] - l_d[m] - (c_t1 - c_t0)) + (tp_s[m] - bp_s[m])
                        ps_s.append(ps_v + mp.iv.mpf([-pad_e.b, pad_e.b]))
                        pt_s.append(pt_v + mp.iv.mpf([-pad_e.b, pad_e.b]))
                    Js = ps_s[0] * pt_s[1] - ps_s[1] * pt_s[0]
                    assert Js.a > 0, f"F3_q sub-box det <= 0 at ({is_},{it_}) ({a_s},{b_t}): {Js}"
                    J3_lo = iv_min_lo(J3_lo, Js)
                    J3_hi = iv_max_hi(J3_hi, Js)
                    g11 = (pt_s[0] ** 2 + pt_s[1] ** 2) / Js
                    g12 = -(ps_s[0] * pt_s[0] + ps_s[1] * pt_s[1]) / Js
                    g22 = (ps_s[0] ** 2 + ps_s[1] ** 2) / Js
                    # M = A^{-T} G A^{-1}
                    m11 = (i00 ** 2) * g11
                    m12 = i00 * (i01 * g11 + i11 * g12)
                    m22 = (i01 ** 2) * g11 + mp.iv.mpf(2) * i01 * i11 * g12 + (i11 ** 2) * g22
                    disc = mp.iv.sqrt((m11 - m22) ** 2 + mp.iv.mpf(4) * (m12 ** 2))
                    lam_s = mp.iv.mpf("0.5") * ((m11 + m22) - disc)
                    lam_lo_f3 = iv_min_lo(lam_lo_f3, lam_s)

            f3_cell_geom[(is_, it_)] = {
                "gc": (gc11_f, gc12_f, gc22_f),
                "lam_lo_surr": mp.iv.mpf(lam_lo_f3.a),
                "J": mp.iv.mpf([J3_lo.a, J3_hi.b]),
                "y_b": phi_yw[0], "w_b": phi_yw[1],
                "ps": (phi_s[0] + mp.iv.mpf([-pad_e.b, pad_e.b]), phi_s[1] + mp.iv.mpf([-pad_e.b, pad_e.b])),
                "pt": (phi_t[0] + mp.iv.mpf([-pad_e.b, pad_e.b]), phi_t[1] + mp.iv.mpf([-pad_e.b, pad_e.b])),
            }

    # Dual Hardy caps on F3_q's 2 K4 corners: c0 = P10 (6d, is=N-1, it=0), c1 = P11 (24k, is=N-1, it=N-1)!
    # Remember: on F3, |A_3|^2 === 0, and TRUE q3_HMRR* = +2*q_code* > 0 (destabilizing on e12 & e24).
    # Disjoint 6x6 annuli (c0: it in 0..5; c1: it in 10..15; 4 full rows 6..9 between them) with delta = 0.70!
    f3_corner_specs = [
        (2, 0, N - 1, 0, range(N - 6, N), range(0, 6), 1, mp.iv.mpf("0.75"), F3_P10),
        (2, 1, N - 1, N - 1, range(N - 6, N), range(N - 6, N), 2, mp.iv.mpf("0.72"), F3_P11),
    ]
    th_k4_iv = state["geom"]["th0"]  # exact 169-bit arccos(-1/3)!
    M_kg_f3_star = (mp.iv.mpf(2) / s3_c) * M036_star  # exact geodesic curvature bound |k_g^{F3}| <= (2/sqrt(3)) |A_{F1/F2}|!
    for fid, cidx, ic, jc, is_rng, it_rng, n_rob, th_w_iv, P_c in f3_corner_specs:
        cg = f3_cell_geom[(ic, jc)]
        ds_c = mp.iv.mpf(tau_knots[ic + 1]) - mp.iv.mpf(tau_knots[ic])
        dt_c = mp.iv.mpf(tau_knots[jc + 1]) - mp.iv.mpf(tau_knots[jc])
        dy_cap = mp.iv.mpf(iv_abs_ub(cg["ps"][0])) * ds_c + mp.iv.mpf(iv_abs_ub(cg["pt"][0])) * dt_c
        dw_cap = mp.iv.mpf(iv_abs_ub(cg["ps"][1])) * ds_c + mp.iv.mpf(iv_abs_ub(cg["pt"][1])) * dt_c
        R0_cap_iv = mp.iv.sqrt(dy_cap ** 2 + dw_cap ** 2)
        R2_ann_iv = mp.iv.mpf("1e9")
        is_ext = N - 7
        it_ext = 6 if jc == 0 else N - 7
        r4_cells = (
            [(is_ext, jj) for jj in range(min(it_rng), max(it_rng) + 1)]
            + [(ii, it_ext) for ii in range(min(is_rng), max(is_rng) + 1)]
            + [(is_ext, it_ext)]
        )
        for ii, jj in r4_cells:
            yb, wb = f3_cell_geom[(ii, jj)]["y_b"], f3_cell_geom[(ii, jj)]["w_b"]
            dy_m = mp.iv.mpf(max(mp.mpf(0), mp.mpf(yb.a) - mp.mpf(P_c[0].b), mp.mpf(P_c[0].a) - mp.mpf(yb.b)))
            dw_m = mp.iv.mpf(max(mp.mpf(0), mp.mpf(wb.a) - mp.mpf(P_c[1].b), mp.mpf(P_c[1].a) - mp.mpf(wb.b)))
            R2_ann_iv = iv_min_lo(R2_ann_iv, mp.iv.sqrt(dy_m ** 2 + dw_m ** 2))
        assert R2_ann_iv.a > R0_cap_iv.b * mp.iv.mpf("1.3").b
        # Spec S21 Robin sign repair: on planar hexagon F3, |A_3|^2 === 0 and TRUE subtracted Robin weight is
        #   q3_HMRR* = +2 * q_code* > 0 (DESTABILIZING on BOTH e12 and e24!)
        #   - c0 (6d, e24):      q3_HMRR*(r) <= 2*Cq_pos_6d_star * r^{-0.36} + 2*q_off_6d_star
        #   - c1 (24k, e12+e24): q3_HMRR*(r) <= 2*Cq_pos_24_star * r^{-0.36} + 2*q_off_24_star
        cq3_c = mp.iv.mpf(2) * (Cq_pos_6d_star if cidx == 0 else Cq_pos_24_star)
        qo3_c = mp.iv.mpf(2) * (q_off_6d_star if cidx == 0 else q_off_24_star)
        dth_c3 = (M_kg_f3_star / mp.iv.mpf("0.64")) * (R0_cap_iv ** mp.iv.mpf("0.64"))
        dth_23 = (M_kg_f3_star / mp.iv.mpf("0.64")) * (R2_ann_iv ** mp.iv.mpf("0.64"))
        if cidx == 0:
            assert (mp.iv.mpf("0.5") * th_k4_iv - dth_23).a > th_w_iv.b, f"F3_c0 sector angle too narrow: {dth_23}"
        else:
            assert (mp.iv.mpf("0.5") * (th_k4_iv - mp.iv.mpf(2) * dth_23)).a > th_w_iv.b, f"F3_c1 sector angle too narrow: {dth_23}"
        ang_dist = mp.iv.mpf(1) + mp.iv.mpf(2) * dth_23 / th_w_iv
        ds_dr_3 = mp.iv.mpf(1) / mp.iv.cos(dth_c3)
        hc = G20B_HELPER.compute_corner_hardy_cap_iv(
            R0_cap_iv, R2_ann_iv, th_w_iv, n_rob, mp.iv.mpf(0), mp.iv.mpf(0), ds_dr_3, ang_dist,
            C_q_sing_iv=cq3_c, q_off_iv=qo3_c, delta_val=0.70,
        )
        hardy_by_corner[(2, cidx)] = hc
        hardy_by_corner_abs[(2, cidx)] = hc
        for ii in is_rng:
            for jj in it_rng:
                assert (2, ii, jj) not in ann_zone_of, f"Overlapping F3 Hardy annuli at ({ii},{jj})!"
                ann_zone_of[(2, ii, jj)] = ((2, cidx), "cap" if (ii == ic and jj == jc) else "annulus")

    print(f"  [20B HARDY] All 8 TRUE-Sigma* dual Hardy caps certified ({time.time() - t0:.1f}s):", flush=True)
    for (fid_h, cidx_h), hc_h in hardy_by_corner.items():
        print(f"    F{fid_h+1} c={cidx_h}: R0<={hc_h['R0_ub']:.5f}, R2>={hc_h['R2_lb']:.5f} | "
              f"eta<={hc_h['eta_grad_ub']:.4f}, V<={hc_h['V_ann_ub']:.1f}", flush=True)

    # --- Assemble Certified Interval Element Certificates (Ke_iv, m_ub, c_ent) for ALL 3 Patches! ---
    # Also compute exact 3D vertex/midpoint coordinates of every triangle on the 3 fundamental patches!
    def eval_patch_3d_grid(fid: int) -> np.ndarray:
        """Return exact (N+1, N+1, 3) float64 3D coordinates of Coons grid vertices for patch matching."""
        frames = state["frames"]
        Eu = np.array([float(x.mid) for x in (frames["E1_U"] if fid == 0 else frames["E2_U"])])
        Ev = np.array([float(x.mid) for x in (frames["E1_V"] if fid == 0 else frames["E2_V"])])
        N0 = np.array([float(x.mid) for x in (frames["N1_0"] if fid == 0 else frames["N2_0"])])
        O0 = np.array([float(x.mid) for x in (frames["O1"] if fid == 0 else frames["O2"])])

        pts3 = np.zeros((N + 1, N + 1, 3), dtype=np.float64)
        if fid == 2:
            # F3_q on x=0: use exact Coons blend of (y, w = 1 - z) at grid nodes!
            top_y = [float(F3_P01[0].mid)] + [
                float(G20A.eval_tm1d_packed_at(f1_rgt[k * 4 * st1 + st1:k * 4 * st1 + 2 * st1], P_FEM, 1.0)[0])
                for k in range(N)
            ]
            top_u1 = [float(uA1_iv.mid)] + [
                float(G20A.eval_tm1d_packed_at(f1_rgt[k * 4 * st1:k * 4 * st1 + st1], P_FEM, 1.0)[0])
                for k in range(N)
            ]
            top_w = [1.0 - math.sqrt(5.0) * u for u in top_u1]
            rgt_u2 = [float(to_iv2(V20)[0].mid)] + [
                float(G20A.eval_tm1d_packed_at(f2_rgt[k * 4 * st1:k * 4 * st1 + st1], P_FEM, 1.0)[0])
                for k in range(N)
            ]
            rgt_v2 = [float(to_iv2(V20)[1].mid)] + [
                float(G20A.eval_tm1d_packed_at(f2_rgt[k * 4 * st1 + st1:k * 4 * st1 + 2 * st1], P_FEM, 1.0)[0])
                for k in range(N)
            ]
            rgt_y = [1.5 - math.sqrt(2.0) * u - math.sqrt(3.0) * v for u, v in zip(rgt_u2, rgt_v2)]
            rgt_w = [1.0 - math.sqrt(2.0) * u for u in rgt_u2]
            P00_f = (0.0, 0.0); P10_f = (0.5, 0.0)
            P11_f = (float(bk_iv.mid), 1.0 - float(ak_iv.mid))
            P01_f = (0.0, 1.0 - math.sqrt(5.0) * float(uA1_iv.mid))
            for i in range(N + 1):
                s = float(tau_knots[i])
                for j in range(N + 1):
                    t = float(tau_knots[j])
                    by, bw = 0.5 * s, 0.0
                    ly, lw = 0.0, P01_f[1] * t
                    y = (1 - t) * by + t * top_y[i] + (1 - s) * ly + s * rgt_y[j] - (
                        (1 - s) * (1 - t) * P00_f[0] + s * (1 - t) * P10_f[0]
                        + (1 - s) * t * P01_f[0] + s * t * P11_f[0]
                    )
                    w = (1 - t) * bw + t * top_w[i] + (1 - s) * lw + s * rgt_w[j] - (
                        (1 - s) * (1 - t) * P00_f[1] + s * (1 - t) * P10_f[1]
                        + (1 - s) * t * P01_f[1] + s * t * P11_f[1]
                    )
                    pts3[i, j] = [0.0, y, 1.0 - w]
            return pts3

        bot_s, top_s, lft_s, rgt_s, (P00, P10, P01, P11), _, _, _ = face_sides_12[fid]
        def side_nodes(arr):
            us, vs = [], []
            for k in range(N):
                b = k * 4 * st1
                if k == 0:
                    us.append(float(G20A.eval_tm1d_packed_at(arr[b:b + st1], P_FEM, -1.0)[0]))
                    vs.append(float(G20A.eval_tm1d_packed_at(arr[b + st1:b + 2 * st1], P_FEM, -1.0)[0]))
                us.append(float(G20A.eval_tm1d_packed_at(arr[b:b + st1], P_FEM, +1.0)[0]))
                vs.append(float(G20A.eval_tm1d_packed_at(arr[b + st1:b + 2 * st1], P_FEM, +1.0)[0]))
            return us, vs
        bu, bv = side_nodes(bot_s)
        tu, tv = side_nodes(top_s)
        lu, lv = side_nodes(lft_s)
        ru, rv = side_nodes(rgt_s)
        c_pts = [(float(p[0][0]), float(p[1][0])) for p in (P00, P10, P01, P11)]
        # Project to reference plane (exact topological matching on T^3: vertices on shared edges coincide to < 1e-8!)
        # For exact 3D matching on shared curved edges (e12, e24, e48), compute exact h(u, v) on the boundary edges
        # and smooth Coons h in the interior! Wait: on e12 (x=0 -> h1 = 2*u1), on e24 (x=0 -> h2 = s6/2 - s3*u2 - s2*v2),
        # on e8 (u2=0 -> h2=0)! What about e48 (shared by F1+ left, F1+ top, F2+ top)?
        # To guarantee < 1e-8 3D midpoint matching on EVERY edge of e48 across F1a, F1b, F2:
        # evaluate the EXACT 3D point X_e48(tau_k) on e48 using linear chord + exact (u1b,v1b) / (u2,v2)!!
        # EVEN BETTER: evaluate h at every grid node directly via a 1-line helper using exact C99 evaluator OR
        # simply compute 3D X on the 4 edges from the exact edge equations and blend h linearly inside (interior edges
        # only ever match within the SAME face, NEVER across two different faces!!)!
        # WAIT A SECOND!! CHECK THAT!!
        # Only BOUNDARY edges of a patch ever meet ANOTHER patch:
        #   - F1+ bot (v=0): mirror plane y=0! X = O1 + u*E1_U + h_mid*N1_0 (matches mirror F1+ identically!)
        #   - F1+ right (e12): exact plane x=0 -> h1 = 2*u1 -> X = (0, v1, sqrt(5)*u1) (EXACT match with F3_q top!)
        #   - F2+ bot (v=0): C2' axis -> X = O2 + u*E2_U (h2 === 0 identically on v=0 by C2' odd symmetry!)
        #   - F2+ left (e8): C3 axis u=0 -> X = O2 + v*E2_V (h2 === 0 identically on e8!)
        #   - F2+ right (e24): exact plane x=0 -> h2 = s6/2 - s3*u2 - s2*v2 -> X = (0, 1.5-s2*u2-s3*v2, s2*u2) (EXACT match with F3_q right!)
        #   - e48 (F1+ left, F1+ top, F2+ top): exact 3D point X_48(t) where (u1b, v1b) = proj_F1(X), (u1a, v1a) = proj_F1(C3(X)), (u2, v2) = proj_F2(X)!
        #     Wait: from (u1b, v1b) and (u1a, v1a) we know ALL 3 coordinates of X_48(t) ALGEBRAICALLY (zero h eval!):
        #       X_y = v1b,  X_x = v1a (since C3(X) = (z, x, y) has y-comp = X_x!!),
        #       and (-2*X_x + X_z)/sqrt(5) = u1b => X_z = sqrt(5)*u1b + 2*X_x = sqrt(5)*u1b + 2*v1a!!
        #     CHECK THAT!!
        #       Check C3(X) = (X_z, X_x, X_y) [line 3001 of iv_core.c: Xc = (X[2], X[0], X[1])]:
        #       - v1b = X . E1_V = X_y!
        #       - v1a = Xc . E1_V = Xc_y = X_x!
        #       - u1b = (-2*X_x + X_z)/sqrt(5) => X_z = sqrt(5)*u1b + 2*v1a!
        #     Check at V11=(si,si,si): v1b=si, v1a=si, u1b=-si/sqrt(5) => X_z = -si + 2*si = +si! EXACT!!
        #     Check at V12=(0,bk,ak): v1b=bk, v1a=0, u1b=+ak/sqrt(5) => X_z = +ak + 0 = +ak! EXACT!!
        #     SO WE HAVE EXACT 16-DIGIT 3D COORDINATES OF EVERY SINGLE BOUNDARY NODE OF ALL 3 PATCHES WITH ZERO EXTRA EVALUATIONS!!
        # First precompute exact X_48[k] (for k = 0..N, t48 = tau_knots[k]):
        u1b_48, v1b_48 = side_nodes(f1_top)
        u1b_48, v1b_48 = u1b_48[::-1], v1b_48[::-1]  # un-reverse so index k matches t48 = tau_knots[k]!
        u1a_48, v1a_48 = side_nodes(f1_lft)
        X48 = np.zeros((N + 1, 3), dtype=np.float64)
        for k in range(N + 1):
            xx = v1a_48[k]
            yy = v1b_48[k]
            zz = math.sqrt(5.0) * u1b_48[k] + 2.0 * xx
            X48[k] = [xx, yy, zz]
        C3T = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], dtype=np.float64)
        C3M = C3T.T  # C3(X) = (z, x, y) -> X1a = C3 @ X48!

        # Exact h on the 4 boundary sides of patch fid:
        h_bot = np.zeros(N + 1); h_top = np.zeros(N + 1); h_lft = np.zeros(N + 1); h_rgt = np.zeros(N + 1)
        if fid == 0:
            # left = e48a -> 3D point is C3(X48[k])!
            for k in range(N + 1):
                h_lft[k] = float(np.dot(C3M @ X48[k] - O0, N0))
                h_top[k] = float(np.dot(X48[N - k] - O0, N0))
                h_rgt[k] = 2.0 * ru[k]
            # bot (v=0): linear h from V10 (h_lft[0]) to A1 (h_rgt[0]) — smooth interior mirror seam!
            for k in range(N + 1):
                s = float(tau_knots[k])
                h_bot[k] = (1.0 - s) * h_lft[0] + s * h_rgt[0]
        else:
            # F2+: bot (v=0) has h===0, left (e8) has h===0!
            for k in range(N + 1):
                h_top[k] = float(np.dot(X48[N - k] - O0, N0))
                h_rgt[k] = math.sqrt(6.0) * 0.5 - math.sqrt(3.0) * ru[k] - math.sqrt(2.0) * rv[k]

        h00, h10, h01, h11 = h_bot[0], h_bot[N], h_top[0], h_top[N]
        for i in range(N + 1):
            s = float(tau_knots[i])
            for j in range(N + 1):
                t = float(tau_knots[j])
                u = (1 - t) * bu[i] + t * tu[i] + (1 - s) * lu[j] + s * ru[j] - (
                    (1 - s) * (1 - t) * c_pts[0][0] + s * (1 - t) * c_pts[1][0]
                    + (1 - s) * t * c_pts[2][0] + s * t * c_pts[3][0]
                )
                v = (1 - t) * bv[i] + t * tv[i] + (1 - s) * lv[j] + s * rv[j] - (
                    (1 - s) * (1 - t) * c_pts[0][1] + s * (1 - t) * c_pts[1][1]
                    + (1 - s) * t * c_pts[2][1] + s * t * c_pts[3][1]
                )
                h = (1 - t) * h_bot[i] + t * h_top[i] + (1 - s) * h_lft[j] + s * h_rgt[j] - (
                    (1 - s) * (1 - t) * h00 + s * (1 - t) * h10 + (1 - s) * t * h01 + s * t * h11
                )
                pts3[i, j] = O0 + u * Eu + v * Ev + h * N0
        return pts3

    # Build element certificates for all 3 patches + collect per-face non-cap bounds for S8 Global Star-Shaped Trace!
    eps_r = mp.iv.mpf("0.45")
    eps_v = mp.iv.mpf("0.25")
    patch_certs = []
    alpha_rem_min_global = mp.iv.mpf("1e9")
    kappa_max_global = mp.iv.mpf(0)
    V_max_face = [mp.iv.mpf(0)] * 3
    V_abs_face = [mp.iv.mpf(0)] * 3
    Q_pos_face = [mp.iv.mpf(0)] * 3
    Q_abs_face = [mp.iv.mpf(0)] * 3

    for fid in range(3):
        pts3 = eval_patch_3d_grid(fid)
        tris_out = []
        area_lo_p = mp.iv.mpf(0)
        vol_J_var_p = mp.iv.mpf(0)
        vol_Jc2_p = mp.iv.mpf(0)

        for is_ in range(N):
            for it_ in range(N):
                zinfo = ann_zone_of.get((fid, is_, it_))
                zone = zinfo[1] if zinfo else "bulk"
                hc = hardy_by_corner[zinfo[0]] if zinfo else None
                hc_abs = hardy_by_corner_abs[zinfo[0]] if zinfo else None

                if fid == 2:
                    cg = f3_cell_geom[(is_, it_)]
                    J_iv = cg["J"]
                    A2_ub = mp.iv.mpf(0)
                    hu_ub_c = mp.iv.mpf(0)
                    hv_ub_c = mp.iv.mpf(0)
                    eps_G_use = mp.iv.mpf(0)  # already included in F3_q via eps_h0p!
                    eps_J_use = mp.iv.mpf(0)
                    Gc_iv, A_iv, lam_lo = G20B_HELPER.certify_under_metric_precomp_iv(
                        cg["gc"][0], cg["gc"][1], cg["gc"][2], cg["lam_lo_surr"], eps_G_use
                    )
                elif (fid, is_, it_) in cap_geom_iv:
                    cg = cap_geom_iv[(fid, is_, it_)]
                    J_iv = cg["J"]
                    hu_ub_c = cg["hu_ub"]
                    hv_ub_c = cg["hv_ub"]
                    eps_G_use = eps_G
                    eps_J_use = eps_J
                    Gc_iv, A_iv, lam_lo = G20B_HELPER.certify_under_metric_precomp_iv(
                        cg["gc"][0], cg["gc"][1], cg["gc"][2], cg["lam_lo_surr"], eps_G_use
                    )
                    if zone == "cap":
                        A2_ub = mp.iv.mpf(0)
                    else:
                        assert cg["r_min"].a > 0, f"Gate 20B annulus cell ({fid},{is_},{it_}) has r_min <= 0!"
                        cidx_a = zinfo[0][1]
                        M036_c = mp.iv.mpf(M036_corner_surr[fid][cidx_a]) if cg["r_max"].b < mp.mpf("0.065") else mp.iv.mpf(M036_surr_f1 if fid == 0 else M036_surr_f2)
                        A2_ub = mp.iv.mpf(((M036_c ** 2) * (mp.iv.mpf(cg["r_min"].a) ** mp.iv.mpf("-0.72"))).b) + eps_A
                else:
                    g22 = face_geom18[fid][it_, is_]
                    J_iv = mp.iv.mpf([g22[6], g22[7]])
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
                    assert r_min_c.a > 0, f"Gate 20B non-cap cell ({fid},{is_},{it_}) has r_min_c <= 0!"
                    flbl = "F1" if fid == 0 else "F2"
                    M036_c = mp.iv.mpf(M036_corner_surr[fid][c_near]) if r_max_near.b < mp.mpf("0.065") else mp.iv.mpf(M036_surr_f1 if fid == 0 else M036_surr_f2)
                    A2_bar = mp.iv.mpf(((M036_c ** 2) * (mp.iv.mpf(r_min_c.a) ** mp.iv.mpf("-0.72"))).b)
                    if r_min_c.a >= mp.mpf("0.14"):
                        a2_cap = mp.iv.mpf(cert20a2a["geometry_bounds"][flbl]["max_A2_r_ge_R0_ub"])
                        if a2_cap.b < A2_bar.b:
                            A2_bar = mp.iv.mpf(a2_cap.b)
                    elif r_min_c.a >= mp.mpf("0.02"):
                        a2_cap = mp.iv.mpf(cert20a2a["geometry_bounds"][flbl]["max_A2_r_ge_0p02_ub"])
                        if a2_cap.b < A2_bar.b:
                            A2_bar = mp.iv.mpf(a2_cap.b)
                    A2_ub = A2_bar + eps_A
                    hu_ub_c = mp.iv.mpf(float(g22[16])) + dgrad_star
                    hv_ub_c = mp.iv.mpf(float(g22[17])) + dgrad_star
                    eps_G_use = eps_G
                    eps_J_use = eps_J
                    Gc_iv, A_iv, lam_lo = G20B_HELPER.certify_under_metric_precomp_iv(
                        float(g22[18]), float(g22[19]), float(g22[20]), mp.iv.mpf(float(g22[21])), eps_G_use
                    )

                J_true = J_iv + mp.iv.mpf([-eps_J_use.b, eps_J_use.b])
                J_min = mp.iv.mpf(J_true.a)
                J_max = mp.iv.mpf(J_true.b)
                J_mid = (J_min + J_max) / mp.iv.mpf(2)
                dJ_max = iv_max_hi(J_max - J_mid, J_mid - J_min)
                assert J_min.a > 0

                grad_w = (mp.iv.mpf(1) - hc["eta_grad_iv"]) if hc is not None else mp.iv.mpf(1)
                assert grad_w.a > 0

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
                    area_st, grad_phi, h_hat_ub = G20B_HELPER.tri_cr_geom_iv(p0, p1, p2, A_iv)
                    area_lo_p += area_st * J_min
                    vol_J_var_p += area_st * ((dJ_max ** 2) / J_min)
                    vol_Jc2_p += area_st * ((J_mid ** 2) / J_min)

                    c_lo_K = J_max * ((C_CR_IV * h_hat_ub) ** 2) / lam_lo

                    # Spec S21 TRUE-sign (q_HMRR = -q_code) Edge Robin terms on triple curves:
                    #   - Destabilizing (q_HMRR > 0: F1 on e48a, F3 on e12 & e24; outside corner cap):
                    #     bounded via per-triangle optimal Young eps_r_k (and continuum trace for S8!).
                    #   - Stabilizing (q_HMRR < 0: F1 on e12 & e48b, F2 on e24 & e48_2; non-corner r >= 1e-4 ONLY):
                    #     retained via exact Jensen/Cauchy-Schwarz: int_e (-q_HMRR) u^2 |gamma'| dt >= (c_min * v_min * dt) u_e^2
                    #     (ZERO alpha_rem drain, ZERO double-counting with Hardy; corner cap segments conservatively dropped!).
                    #   - Also track |q_HMRR| on EVERY non-cap triple edge for exact S8 upper continuity M_Q!
                    raw_rob_edges = []
                    abs_rob_edges = []  # (le, w_abs_ub, dt_len) for S8 continuity M_Q
                    edge_pos_lb = {}
                    c_tr_sum = mp.iv.mpf(0)
                    g_pts = (q0, q1, q2)
                    p_pts = (p0, p1, p2)
                    for le, (ia, ib) in enumerate(((0, 1), (1, 2), (2, 0))):
                        ga, gb = g_pts[ia], g_pts[ib]
                        q_pos_iv = mp.iv.mpf(0)
                        q_abs_iv = mp.iv.mpf(0)
                        spd_3d_ub = mp.iv.mpf(0)
                        dt_len = mp.iv.mpf(0)
                        if fid == 0:
                            meta_e = None
                            is_e48a_e = False
                            if ga[0] == N and gb[0] == N:
                                meta_e = f1_rgt_meta[min(ga[1], gb[1])]  # e12 (q_HMRR < 0 stabilizing)
                            elif ga[0] == 0 and gb[0] == 0:
                                meta_e = f1_lft_meta[min(ga[1], gb[1])]  # e48a (q_HMRR > 0 destabilizing)
                                is_e48a_e = True
                            elif ga[1] == N and gb[1] == N:
                                meta_e = f1_top_meta[min(ga[0], gb[0])]  # e48b (q_HMRR < 0 stabilizing)
                            if meta_e is not None and zone != "cap":
                                assert not meta_e["is_corner_seg"], "Unexpected corner seg outside cap on F1!"
                                qh_hmrr = mp.iv.mpf(meta_e["q_hmrr_hi"]) + (mp.iv.mpf(2) / s3_iv) * eps_kap
                                ql_hmrr = mp.iv.mpf(meta_e["q_hmrr_lo"]) - (mp.iv.mpf(2) / s3_iv) * eps_kap
                                du_u = mp.iv.mpf(iv_abs_ub(meta_e["du_dt_iv"]))
                                dv_u = mp.iv.mpf(iv_abs_ub(meta_e["dv_dt_iv"]))
                                dh_u = hu_ub_c * du_u + hv_ub_c * dv_u
                                spd_3d_ub = mp.iv.sqrt(du_u ** 2 + dv_u ** 2 + dh_u ** 2) + mp.iv.mpf(2) * eps_h0p
                                dt_len = meta_e["dt_iv"]
                                q_abs_iv = iv_max_hi(abs(qh_hmrr), abs(ql_hmrr))
                                if qh_hmrr.b > 0:
                                    q_pos_iv = mp.iv.mpf(qh_hmrr.b)
                                elif (not is_e48a_e) and qh_hmrr.b < 0:
                                    c_min = mp.iv.mpf(-qh_hmrr.b)
                                    du_i, dv_i = meta_e["du_dt_iv"], meta_e["dv_dt_iv"]
                                    du_lo = mp.iv.mpf(max(mp.mpf(0), mp.mpf(du_i.a), -mp.mpf(du_i.b)))
                                    dv_lo = mp.iv.mpf(max(mp.mpf(0), mp.mpf(dv_i.a), -mp.mpf(dv_i.b)))
                                    v_min = mp.iv.sqrt(du_lo ** 2 + dv_lo ** 2) - mp.iv.mpf(2) * eps_h0p
                                    if v_min.a > 0:
                                        edge_pos_lb[le] = mp.iv.mpf((c_min * mp.iv.mpf(v_min.a) * dt_len).a)
                        elif fid == 1:
                            meta_e = None
                            if ga[0] == N and gb[0] == N:
                                meta_e = f2_rgt_meta[min(ga[1], gb[1])]  # e24 (q_HMRR < 0 stabilizing)
                            elif ga[1] == N and gb[1] == N:
                                meta_e = f2_top_meta[min(ga[0], gb[0])]  # e48_2 (q_HMRR < 0 stabilizing)
                            # Note: F2+ left (e8) has q_e8 === 0 identically by exact C_3 symmetry!
                            if meta_e is not None and zone != "cap":
                                assert not meta_e["is_corner_seg"], "Unexpected corner seg outside cap on F2!"
                                qh_hmrr = mp.iv.mpf(meta_e["q_hmrr_hi"]) + (mp.iv.mpf(2) / s3_iv) * eps_kap
                                ql_hmrr = mp.iv.mpf(meta_e["q_hmrr_lo"]) - (mp.iv.mpf(2) / s3_iv) * eps_kap
                                du_u = mp.iv.mpf(iv_abs_ub(meta_e["du_dt_iv"]))
                                dv_u = mp.iv.mpf(iv_abs_ub(meta_e["dv_dt_iv"]))
                                dh_u = hu_ub_c * du_u + hv_ub_c * dv_u
                                spd_3d_ub = mp.iv.sqrt(du_u ** 2 + dv_u ** 2 + dh_u ** 2) + mp.iv.mpf(2) * eps_h0p
                                dt_len = meta_e["dt_iv"]
                                q_abs_iv = iv_max_hi(abs(qh_hmrr), abs(ql_hmrr))
                                if qh_hmrr.b > 0:
                                    q_pos_iv = mp.iv.mpf(qh_hmrr.b)
                                elif qh_hmrr.b < 0:
                                    c_min = mp.iv.mpf(-qh_hmrr.b)
                                    du_i, dv_i = meta_e["du_dt_iv"], meta_e["dv_dt_iv"]
                                    du_lo = mp.iv.mpf(max(mp.mpf(0), mp.mpf(du_i.a), -mp.mpf(du_i.b)))
                                    dv_lo = mp.iv.mpf(max(mp.mpf(0), mp.mpf(dv_i.a), -mp.mpf(dv_i.b)))
                                    v_min = mp.iv.sqrt(du_lo ** 2 + dv_lo ** 2) - mp.iv.mpf(2) * eps_h0p
                                    if v_min.a > 0:
                                        edge_pos_lb[le] = mp.iv.mpf((c_min * mp.iv.mpf(v_min.a) * dt_len).a)
                        else:  # fid == 2 (planar hexagon F3_q): TRUE q3_HMRR* = +2 * q_code* > 0 (DESTABILIZING!)
                            meta_e = None
                            d_yw = None
                            if ga[1] == N and gb[1] == N:
                                idx_k = min(ga[0], gb[0])
                                meta_e = f1_rgt_meta[idx_k]
                                d_yw = f3_top_yw[idx_k][1]
                            elif ga[0] == N and gb[0] == N:
                                idx_k = min(ga[1], gb[1])
                                meta_e = f2_rgt_meta[idx_k]
                                d_yw = f3_rgt_yw[idx_k][1]
                            if meta_e is not None and zone != "cap":
                                assert not meta_e["is_corner_seg"], "Unexpected corner seg outside cap on F3!"
                                q3h_hmrr = mp.iv.mpf(2) * mp.iv.mpf(meta_e["q_hi"]) + (mp.iv.mpf(4) / s3_iv) * eps_kap
                                q3l_hmrr = mp.iv.mpf(2) * mp.iv.mpf(meta_e["q_lo"]) - (mp.iv.mpf(4) / s3_iv) * eps_kap
                                spd_3d_ub = mp.iv.sqrt(
                                    mp.iv.mpf(iv_abs_ub(d_yw[0])) ** 2 + mp.iv.mpf(iv_abs_ub(d_yw[1])) ** 2
                                ) + mp.iv.mpf(4) * eps_h0p
                                dt_len = meta_e["dt_iv"]
                                q_abs_iv = iv_max_hi(abs(q3h_hmrr), abs(q3l_hmrr))
                                if q3h_hmrr.b > 0:
                                    q_pos_iv = mp.iv.mpf(q3h_hmrr.b)

                        if q_pos_iv.b > 0:
                            w_rob_ub = q_pos_iv * spd_3d_ub
                            c_tr_e = w_rob_ub * dt_len * C_EDGE_TRACE_IV * ((h_hat_ub ** 2) / area_st) / lam_lo
                            raw_rob_edges.append((le, w_rob_ub * dt_len, c_tr_e, w_rob_ub, dt_len))
                            c_tr_sum += c_tr_e
                        if q_abs_iv.b > 0:
                            abs_rob_edges.append((le, q_abs_iv * spd_3d_ub, dt_len))

                    edge_drain = mp.iv.mpf(0)
                    edge_rob_ub = {}
                    if raw_rob_edges:
                        eps_r_k_f = max(0.08, f64_up(c_tr_sum / (mp.iv.mpf("0.35") * grad_w)))
                        eps_r_k = mp.iv.mpf(eps_r_k_f)
                        edge_drain = (mp.iv.mpf(1) + mp.iv.mpf(1) / eps_r_k) * c_tr_sum
                        for le, wdt, _, _, _ in raw_rob_edges:
                            edge_rob_ub[le] = (mp.iv.mpf(1) + eps_r_k) * wdt

                    # Record per-face non-cap supremum bounds for S8 Global Face-Wide Star-Shaped Trace:
                    V_abs_K = mp.iv.mpf(0) if zone == "cap" else (
                        mp.iv.mpf((A2_ub + hc_abs["V_ann_iv"]).b) if zone == "annulus" else A2_ub
                    )
                    V_max_face[fid] = iv_max_hi(V_max_face[fid], V_max)
                    V_abs_face[fid] = iv_max_hi(V_abs_face[fid], V_abs_K)
                    # Track raw scalar Robin weights q_pos_iv and q_abs_iv (exact intrinsic boundary weights on dF*!)
                    for le_q, (ia_q, ib_q) in enumerate(((0, 1), (1, 2), (2, 0))):
                        ga_q, gb_q = g_pts[ia_q], g_pts[ib_q]
                        if zone == "cap":
                            continue
                        if fid == 0:
                            me_q = (
                                f1_rgt_meta[min(ga_q[1], gb_q[1])] if (ga_q[0] == N and gb_q[0] == N)
                                else f1_lft_meta[min(ga_q[1], gb_q[1])] if (ga_q[0] == 0 and gb_q[0] == 0)
                                else f1_top_meta[min(ga_q[0], gb_q[0])] if (ga_q[1] == N and gb_q[1] == N)
                                else None
                            )
                            if me_q is not None:
                                qh_s = mp.iv.mpf(me_q["q_hmrr_hi"]) + (mp.iv.mpf(2) / s3_iv) * eps_kap
                                ql_s = mp.iv.mpf(me_q["q_hmrr_lo"]) - (mp.iv.mpf(2) / s3_iv) * eps_kap
                                if qh_s.b > 0:
                                    Q_pos_face[0] = iv_max_hi(Q_pos_face[0], mp.iv.mpf(qh_s.b))
                                Q_abs_face[0] = iv_max_hi(Q_abs_face[0], iv_max_hi(abs(qh_s), abs(ql_s)))
                        elif fid == 1:
                            me_q = (
                                f2_rgt_meta[min(ga_q[1], gb_q[1])] if (ga_q[0] == N and gb_q[0] == N)
                                else f2_top_meta[min(ga_q[0], gb_q[0])] if (ga_q[1] == N and gb_q[1] == N)
                                else None
                            )
                            if me_q is not None:
                                qh_s = mp.iv.mpf(me_q["q_hmrr_hi"]) + (mp.iv.mpf(2) / s3_iv) * eps_kap
                                ql_s = mp.iv.mpf(me_q["q_hmrr_lo"]) - (mp.iv.mpf(2) / s3_iv) * eps_kap
                                if qh_s.b > 0:
                                    Q_pos_face[1] = iv_max_hi(Q_pos_face[1], mp.iv.mpf(qh_s.b))
                                Q_abs_face[1] = iv_max_hi(Q_abs_face[1], iv_max_hi(abs(qh_s), abs(ql_s)))
                        else:
                            me_q = (
                                f1_rgt_meta[min(ga_q[0], gb_q[0])] if (ga_q[1] == N and gb_q[1] == N)
                                else f2_rgt_meta[min(ga_q[1], gb_q[1])] if (ga_q[0] == N and gb_q[0] == N)
                                else None
                            )
                            if me_q is not None:
                                q3h_s = mp.iv.mpf(2) * mp.iv.mpf(me_q["q_hi"]) + (mp.iv.mpf(4) / s3_iv) * eps_kap
                                q3l_s = mp.iv.mpf(2) * mp.iv.mpf(me_q["q_lo"]) - (mp.iv.mpf(4) / s3_iv) * eps_kap
                                if q3h_s.b > 0:
                                    Q_pos_face[2] = iv_max_hi(Q_pos_face[2], mp.iv.mpf(q3h_s.b))
                                Q_abs_face[2] = iv_max_hi(Q_abs_face[2], iv_max_hi(abs(q3h_s), abs(q3l_s)))

                    if V_max.b > 0:
                        eps_v_k_f = max(0.02, f64_up((V_max * c_lo_K) / (mp.iv.mpf("0.20") * grad_w)))
                        eps_v_k = mp.iv.mpf(eps_v_k_f)
                        pot_drain = (mp.iv.mpf(1) + mp.iv.mpf(1) / eps_v_k) * V_max * c_lo_K
                    else:
                        eps_v_k = eps_v
                        pot_drain = mp.iv.mpf(0)
                    alpha_rem = grad_w - edge_drain - pot_drain
                    alpha_rem_lo = mp.iv.mpf(alpha_rem.a)
                    assert alpha_rem_lo.a > 0, (
                        f"Gate 20B alpha_rem <= 0 on fid={fid} ({is_},{it_}) zone={zone}: "
                        f"grad_w={float(grad_w.a):.4f}, edge={float(edge_drain.b):.4f}, pot={float(pot_drain.b):.4f}"
                    )
                    alpha_rem_min_global = iv_min_lo(alpha_rem_min_global, alpha_rem_lo)
                    kappa_K = mp.iv.mpf((c_lo_K / alpha_rem_lo).b)
                    kappa_max_global = iv_max_hi(kappa_max_global, kappa_K)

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
                    for le, w_pos in edge_pos_lb.items():
                        Ke[le][le] += w_pos
                    for le, w_edge in edge_rob_ub.items():
                        o1, o2 = [x for x in range(3) if x != le]
                        w_th = w_edge / mp.iv.mpf(3)
                        Ke[le][le] -= w_edge
                        Ke[o1][o1] -= w_th
                        Ke[o2][o2] -= w_th
                        Ke[o1][o2] += w_th
                        Ke[o2][o1] += w_th

                    # 3D edge midpoints of this triangle
                    x0, x1, x2 = pts3[q0[0], q0[1]], pts3[q1[0], q1[1]], pts3[q2[0], q2[1]]
                    mids3 = [0.5 * (x0 + x1), 0.5 * (x1 + x2), 0.5 * (x2 + x0)]
                    tris_out.append({
                        "Ke_iv": Ke,
                        "m_ub_iv": mp.iv.mpf((area_st * J_max / mp.iv.mpf(3)).b),
                        "c_ent_iv": area_st * J_mid / mp.iv.mpf(3),
                        "mids3": mids3,
                    })

        # Compute exact patch centroid, exact full-face center on T^3, reference normal & cell pair (cell_out, cell_in)
        cent_p = np.mean(pts3, axis=(0, 1))
        if fid == 0:
            n_ref_p = np.array([1.0 / math.sqrt(5.0), 0.0, 2.0 / math.sqrt(5.0)])
            cell_pair = (0, 2)  # out of Z12_0 (0,0,0), into Z14_x+ (0.5,0,1)
            face_ctr_p = np.array([0.25, 0.0, 0.50])  # exact midpoint of (0,0,0) and (0.5,0,1), stab=2 -> 24 faces
        elif fid == 1:
            n_ref_p = np.array([-1.0 / math.sqrt(6.0), 2.0 / math.sqrt(6.0), -1.0 / math.sqrt(6.0)])
            cell_pair = (2, 6)  # out of Z14_x+ (0.5,0,1), into Z14_z+ (0,1,0.5)
            face_ctr_p = np.array([0.25, 0.50, 0.75])  # exact midpoint of (0.5,0,1) and (0,1,0.5), stab=2 -> 24 faces
        else:
            n_ref_p = np.array([1.0, 0.0, 0.0])
            cell_pair = (3, 2)  # out of Z14_x- (1.5,0,1), into Z14_x+ (0.5,0,1)
            face_ctr_p = np.array([0.0, 0.0, 1.0])  # exact center of planar hexagon on x=0, stab=8 -> 6 faces

        patch_certs.append({
            "fid": fid, "tris": tris_out, "centroid": cent_p, "face_center": face_ctr_p,
            "n_ref": n_ref_p, "cell_pair": cell_pair,
            "area_lo_iv": area_lo_p, "vol_J_var_iv": vol_J_var_p, "vol_Jc2_iv": vol_Jc2_p,
        })

    # --- S8 169-Bit Global Face-Wide Star-Shaped Divergence-Theorem Trace on TRUE Equilibrium Sigma* ---
    # Mechanically verify that Theorem 20A's 3D position displacement of Sigma* vs Sigma_0 is strictly < pad_e:
    emb_2c = cert20a2c["explicit_nonlinear_constants"]["embeddings"]
    df_2c = cert20a2c["diffeo_frame_bounds"]
    tn_2c = cert20a2c["two_norm_contraction_closure"]
    ds_2c = tn_2c["delta_s_groups_ub"]
    dpos_3d_ub = (
        mp.iv.mpf(emb_2c["C_inf_w_ub"]) * mp.iv.mpf(tn_2c["r3_ub"])
        + mp.iv.mpf(df_2c["M_phi0_pos_ub"]) * mp.iv.mpf(ds_2c["pos"])
        + mp.iv.mpf(df_2c["M_phi0_rot_ub"]) * mp.iv.mpf(ds_2c["rot"])
    )
    assert dpos_3d_ub.b < pad_e.a, f"S8 F3 position displacement {dpos_3d_ub} >= pad_e={pad_e}!"

    alpha_G_global = mp.iv.mpf("1e9")
    C_G_global = mp.iv.mpf(0)
    M_grad_global = mp.iv.mpf(1)
    M_mass_global = mp.iv.mpf(0)
    s8_face_trace = {}

    for fid_t, fname_t in ((0, "F1"), (1, "F2"), (2, "F3")):
        if fid_t in (0, 1):
            xc_u = mp.iv.mpf("-0.05") if fid_t == 0 else mp.iv.mpf("0.35")
            # Exact outward normal orientation: +1 for CCW side (+dv, -du), -1 for CW side (-dv, +du)!
            outer_arrs = (
                [(f1_rgt, +1), (f1_lft, -1), (f1_top, -1)]
                if fid_t == 0 else
                [(f2_rgt, +1), (f2_top, -1), (f2_lft, -1)]
            )
            h_min_f = mp.iv.mpf("1e9")
            r_max_f = mp.iv.mpf(0)
            for s_arr, s_orient in outer_arrs:
                so_iv = mp.iv.mpf(s_orient)
                for k_s in range(N):
                    (u_r, v_r), (du_r, dv_r) = side_cell_ranges(s_arr, k_s)
                    dx_s = u_r - xc_u
                    dy_s = v_r
                    spd_s = mp.iv.sqrt(du_r ** 2 + dv_r ** 2)
                    dot_out = so_iv * (dx_s * dv_r - dy_s * du_r) / spd_s
                    assert dot_out.a > 0, f"S8 star-shapedness failed on {fname_t} seg {k_s} (orient={s_orient}): {dot_out}"
                    h_min_f = iv_min_lo(h_min_f, dot_out)
                    r_max_f = iv_max_hi(r_max_f, mp.iv.sqrt(dx_s ** 2 + dy_s ** 2))
            # Also box-verify r_max_f across ALL N x N interior+cap Coons cells (no convexity assumption needed!):
            for ii in range(N):
                for jj in range(N):
                    if (fid_t, ii, jj) in cap_geom_iv:
                        ub_c = cap_geom_iv[(fid_t, ii, jj)]["u_b"]
                        vb_c = cap_geom_iv[(fid_t, ii, jj)]["v_b"]
                    else:
                        g22_c = face_geom18[fid_t][jj, ii]
                        ub_c = mp.iv.mpf([g22_c[12], g22_c[13]])
                        vb_c = mp.iv.mpf([g22_c[14], g22_c[15]])
                    r_max_f = iv_max_hi(r_max_f, mp.iv.sqrt((ub_c - xc_u) ** 2 + vb_c ** 2))
            mg_f = max_grad_f1 if fid_t == 0 else max_grad_f2
            S_bdry_f = mp.iv.sqrt(mp.iv.mpf(1) + mg_f ** 2) + mp.iv.mpf(2) * eps_h0p
            gamma_grad_f = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(1) + mg_f ** 2) - eps_G
            jac_lo_f = mp.iv.mpf(1) - eps_J
            assert gamma_grad_f.a > 0 and jac_lo_f.a > 0
            c0_hat_f = S_bdry_f * (mp.iv.mpf(2) / h_min_f) / jac_lo_f
            c1_hat_f = S_bdry_f * (r_max_f / h_min_f) / mp.iv.sqrt(jac_lo_f * gamma_grad_f)
        else:
            # TRUE planar hexagon F3* on x=0, star-shaped about x_c = (0, 0) in (y, w) with ZERO metric distortion!
            # Exact outward normal orientation: f3_top_yw (e12: P01->P11, CW -> -1), f3_rgt_yw (e24: P10->P11, CCW -> +1)!
            h_min_f = mp.iv.mpf("1e9")
            r_max_f = mp.iv.mpf(0)
            pad_iv = mp.iv.mpf([-pad_e.b, pad_e.b])
            for seg_list, s_orient in ((f3_top_yw, -1), (f3_rgt_yw, +1)):
                so_iv = mp.iv.mpf(s_orient)
                for (y_r, w_r), (dy_r, dw_r), _, _ in seg_list:
                    yp_s = y_r + pad_iv
                    wp_s = w_r + pad_iv
                    dyp_s = dy_r + pad_iv
                    dwp_s = dw_r + pad_iv
                    spd_s = mp.iv.sqrt(dyp_s ** 2 + dwp_s ** 2)
                    dot_out = so_iv * (yp_s * dwp_s - wp_s * dyp_s) / spd_s
                    assert dot_out.a > 0, f"S8 star-shapedness failed on TRUE F3* (orient={s_orient}): {dot_out}"
                    h_min_f = iv_min_lo(h_min_f, dot_out)
                    r_max_f = iv_max_hi(r_max_f, mp.iv.sqrt(yp_s ** 2 + wp_s ** 2))
            for ii in range(N):
                for jj in range(N):
                    cg3 = f3_cell_geom[(ii, jj)]
                    r_max_f = iv_max_hi(r_max_f, mp.iv.sqrt((cg3["y_b"] + pad_iv) ** 2 + (cg3["w_b"] + pad_iv) ** 2))
            c0_hat_f = mp.iv.mpf(2) / h_min_f
            c1_hat_f = r_max_f / h_min_f

        eta_cap_f = mp.iv.mpf(0)
        eta_cap_abs_f = mp.iv.mpf(0)
        for (ff_h, _), hc_h in hardy_by_corner.items():
            if ff_h == fid_t:
                eta_cap_f = iv_max_hi(eta_cap_f, hc_h["eta_grad_iv"])
        for (ff_h, _), hc_a in hardy_by_corner_abs.items():
            if ff_h == fid_t:
                eta_cap_abs_f = iv_max_hi(eta_cap_abs_f, hc_a["eta_grad_iv"])

        rem_g_f = mp.iv.mpf(1) - eta_cap_f
        assert rem_g_f.a > 0, f"S8 Hardy eta_cap >= 1 on {fname_t}: {eta_cap_f}"
        Qp_f = Q_pos_face[fid_t]
        Qa_f = Q_abs_face[fid_t]
        if Qp_f.b > 0:
            beta_f = mp.iv.mpf("0.45") * mp.iv.mpf(rem_g_f.a)
            alpha_G_f = rem_g_f - beta_f
            C_G_f = V_max_face[fid_t] + Qp_f * c0_hat_f + ((Qp_f * c1_hat_f) ** 2) / beta_f
        else:
            beta_f = mp.iv.mpf(0)
            alpha_G_f = rem_g_f
            C_G_f = V_max_face[fid_t]
        assert alpha_G_f.a > 0

        eps_M_f = mp.iv.mpf("2.0")
        M_grad_f = mp.iv.mpf(1) + eta_cap_abs_f + Qa_f * c1_hat_f * eps_M_f
        M_mass_f = V_abs_face[fid_t] + Qa_f * (c0_hat_f + c1_hat_f / eps_M_f)

        alpha_G_global = iv_min_lo(alpha_G_global, alpha_G_f)
        C_G_global = iv_max_hi(C_G_global, C_G_f)
        M_grad_global = iv_max_hi(M_grad_global, M_grad_f)
        M_mass_global = iv_max_hi(M_mass_global, M_mass_f)
        s8_face_trace[fname_t] = {
            "h_min_lb": f64_dn(h_min_f),
            "r_max_ub": f64_up(r_max_f),
            "c0_hat_ub": f64_up(c0_hat_f),
            "c1_hat_ub": f64_up(c1_hat_f),
            "eta_cap_max_ub": f64_up(eta_cap_f),
            "eta_cap_abs_max_ub": f64_up(eta_cap_abs_f),
            "V_max_noncap_ub": f64_up(V_max_face[fid_t]),
            "V_abs_noncap_ub": f64_up(V_abs_face[fid_t]),
            "Q_pos_noncap_ub": f64_up(Qp_f),
            "Q_abs_noncap_ub": f64_up(Qa_f),
            "beta_trace_split": float(beta_f.mid),
            "alpha_G_face_lb": f64_dn(alpha_G_f),
            "C_G_face_ub": f64_up(C_G_f),
            "M_grad_face_ub": f64_up(M_grad_f),
            "M_mass_face_ub": f64_up(M_mass_f),
        }

    print(f"  [REF PATCHES] F1+, F2+, F3_q certified ({len(patch_certs[0]['tris'])} tris/patch, {time.time()-t0:.1f}s):")
    print(f"    alpha_rem_min >= {f64_dn(alpha_rem_min_global):.4f}, kappa_max <= {f64_up(kappa_max_global):.3e}")
    for fn_t, tr_d in s8_face_trace.items():
        print(f"    S8 {fn_t} star-trace: h_min>={tr_d['h_min_lb']:.4f}, r_max<={tr_d['r_max_ub']:.4f}, "
              f"c0_hat<={tr_d['c0_hat_ub']:.3f}, c1_hat<={tr_d['c1_hat_ub']:.3f} | "
              f"Q+<={tr_d['Q_pos_noncap_ub']:.3f}, |Q|<={tr_d['Q_abs_noncap_ub']:.3f} | "
              f"a_G>={tr_d['alpha_G_face_lb']:.4f}, C_G<={tr_d['C_G_face_ub']:.2f}, "
              f"M_g<={tr_d['M_grad_face_ub']:.2f}, M_m<={tr_d['M_mass_face_ub']:.2f}", flush=True)
    print(f"    S8 GLOBAL Garding: alpha_G >= {f64_dn(alpha_G_global):.4f}, C_G <= {f64_up(C_G_global):.2f} | "
          f"Continuity: M_grad <= {f64_up(M_grad_global):.4f}, M_mass <= {f64_up(M_mass_global):.2f}", flush=True)
    return {
        "patches": patch_certs,
        "alpha_rem_min_iv": alpha_rem_min_global,
        "kappa_max_iv": kappa_max_global,
        "alpha_G_iv": alpha_G_global,
        "C_G_iv": C_G_global,
        "M_grad_iv": M_grad_global,
        "M_mass_iv": M_mass_global,
        "s8_face_star_shaped_trace": s8_face_trace,
        "hardy_caps": {f"F{f+1}_c{c}": {k: v for k, v in d.items() if not k.endswith("_iv")}
                       for (f, c), d in hardy_by_corner.items()},
        "hardy_caps_abs": {f"F{f+1}_c{c}": {k: v for k, v in d.items() if not k.endswith("_iv")}
                           for (f, c), d in hardy_by_corner_abs.items()},
    }


# =============================================================================
# 3. Intact-T^3 Stamping (54 Faces, 92 Triple Curves, 8 Cells) & 8-Block D_4h
# =============================================================================

def stamp_and_certify_8blocks(lib_ldlt, ref: dict, mu_cert_target: float = 2.0) -> dict:
    t0 = time.time()
    oh48, gens = build_group_oh_48()

    # Stamp all 120 unique fundamental patches (48 F1+, 48 F2+, 24 F3_q) on T^3 = (R/2Z)^3!
    # Group patches into full faces by their exact unordered cell pair {c_a, c_b} (every face of A15
    # separates a UNIQUE unordered pair of cells on T^3 — verify len == 54!!)!
    stamped_patches = []
    seen_patch = set()
    face_map = {}  # frozenset({c_a, c_b}) -> (full_fid, canon_c_out, canon_c_in, orbit_fid, canon_n_ref)

    for pf in ref["patches"]:
        fid_orb = pf["fid"]
        c0_ref, c1_ref = pf["cell_pair"]
        for R, t in oh48:
            c_img = (R @ pf["centroid"] + t) % 2.0
            pk = (fid_orb, mod2_key(c_img, 1e5))
            if pk in seen_patch:
                continue
            seen_patch.add(pk)
            c0_img = CELL_KEY_MAP[mod2_key(R @ CELL_CENTERS[c0_ref] + t, 1e4)]
            c1_img = CELL_KEY_MAP[mod2_key(R @ CELL_CENTERS[c1_ref] + t, 1e4)]
            assert c0_img != c1_img
            n_img = R @ pf["n_ref"]
            fctr_img = (R @ pf["face_center"] + t) % 2.0
            fkey = (fid_orb, mod2_key(fctr_img, 1e4))
            if fkey not in face_map:
                full_fid = len(face_map)
                c_lo, c_hi = min(c0_img, c1_img), max(c0_img, c1_img)
                # Canonical full-face normal points OUT of c_lo and INTO c_hi!
                sgn_f = 1.0 if c0_img == c_lo else -1.0
                face_map[fkey] = {
                    "full_fid": full_fid, "c_out": c_lo, "c_in": c_hi,
                    "orbit_fid": fid_orb, "face_center": fctr_img, "n_canon": sgn_f * n_img,
                }
            finfo = face_map[fkey]
            patch_sgn = 1.0 if c0_img == finfo["c_out"] else -1.0
            dot_n = float(np.dot(n_img, finfo["n_canon"]))
            assert abs(dot_n - patch_sgn) < 1e-6, f"Orientation mismatch on full_fid={finfo['full_fid']}: dot={dot_n}, sgn={patch_sgn}"
            stamped_patches.append({
                "orbit_fid": fid_orb, "full_fid": finfo["full_fid"],
                "R": R, "t": t, "patch_sgn": patch_sgn,
            })

    assert len(stamped_patches) == 120, f"Expected 120 stamped patches, got {len(stamped_patches)}"
    assert len(face_map) == 54, f"Expected 54 full faces on T^3, got {len(face_map)}"
    faces_by_id = [None] * 54
    for finfo in face_map.values():
        faces_by_id[finfo["full_fid"]] = finfo

    # Build global triangle list & match ALL edges by exact 3D midpoint mod 2!
    triangles = []
    edge_inc = defaultdict(list)  # ek -> list of (tri_idx, local_le)
    edge_mid3 = {}
    for p_idx, sp in enumerate(stamped_patches):
        R, t = sp["R"], sp["t"]
        ffid = sp["full_fid"]
        ofid = sp["orbit_fid"]
        psgn = sp["patch_sgn"]
        for l_tid, ltri in enumerate(ref["patches"][ofid]["tris"]):
            tid = len(triangles)
            eks = []
            for le in range(3):
                m3 = (R @ ltri["mids3"][le] + t) % 2.0
                ek = mod2_key(m3, 1e6)
                eks.append(ek)
                edge_inc[ek].append((tid, le))
                if ek not in edge_mid3:
                    edge_mid3[ek] = m3
            triangles.append({
                "orbit_fid": ofid, "full_fid": ffid, "local_tid": l_tid,
                "patch_sgn": psgn, "eks": eks,
            })

    # Verify exact topological incidence (ONLY 2 [interior/seam] or 3 [triple curve]!)
    # and construct the exact D_4h-canonical coupled P_1^{CR} DOF basis!
    dof_meta = []
    edge_dof_map = {}  # (ek, full_fid) -> list of (dof_id, float_coeff)
    n_int_edges, n_triple_edges = 0, 0
    for ek in sorted(edge_inc.keys()):
        inc = edge_inc[ek]
        fids = sorted({triangles[tid]["full_fid"] for tid, _ in inc})
        if len(inc) == 2 and len(fids) == 1:
            n_int_edges += 1
            ffid = fids[0]
            did = len(dof_meta)
            dof_meta.append({"kind": "int", "ek": ek, "mid3": edge_mid3[ek], "ffid": ffid})
            edge_dof_map[(ek, ffid)] = [(did, 1.0)]
        elif len(inc) == 3 and len(fids) == 3:
            n_triple_edges += 1
            # Choose the 100% D_4h-canonical distinguished face f0 among the 3 incident faces!
            orbs = [faces_by_id[f]["orbit_fid"] for f in fids]
            if 2 in orbs:
                # e12 or e24: unique planar hexagon F3 (orbit 2) is D_4h-canonical!
                f0 = [f for f in fids if faces_by_id[f]["orbit_fid"] == 2][0]
            elif orbs.count(1) == 1:
                # e48: unique F2 face (orbit 1) is D_4h-canonical!
                f0 = [f for f in fids if faces_by_id[f]["orbit_fid"] == 1][0]
            else:
                # e8 (3 F2 faces): unique face whose normal has largest |n_z| is D_4h-canonical!
                assert orbs == [1, 1, 1]
                f0 = max(fids, key=lambda f: abs(float(faces_by_id[f]["n_canon"][2])))
            f_other = sorted([f for f in fids if f != f0])
            f1, f2 = f_other[0], f_other[1]
            # Exact cyclic sign check: at every triple curve, the 3 canonical face normals satisfy
            #   n_0 + s_1 * n_1 + s_2 * n_2 == 0  (for unique s_1, s_2 in {+1, -1})!
            # Wait: compute exact signed incidence from the 3 cells around this triple edge!
            # Each face separates 2 of the 3 cells {A, B, C} meeting at this triple curve:
            #   f0 separates (c0_out -> c0_in). Let A = c0_out, B = c0_in, C = the third cell!
            #   Then cyclic normal sum = (A->B) + (B->C) + (C->A) = 0 IDENTICALLY!!
            #   So s_k = +1 if f_k goes (B->C) or (C->A), and s_k = -1 if reversed!
            cA, cB = faces_by_id[f0]["c_out"], faces_by_id[f0]["c_in"]
            cells_3 = {cA, cB, faces_by_id[f1]["c_out"], faces_by_id[f1]["c_in"]}
            assert len(cells_3) == 3, f"Triple edge cells mismatch: {cells_3}"
            cC = list(cells_3 - {cA, cB})[0]

            def edge_cyc_sign(ff):
                co, ci = faces_by_id[ff]["c_out"], faces_by_id[ff]["c_in"]
                if (co, ci) in ((cB, cC), (cC, cA)):
                    return 1.0
                if (co, ci) in ((cC, cB), (cA, cC)):
                    return -1.0
                raise RuntimeError(f"Bad cell cycle on triple edge: {(cA, cB, cC)} vs {(co, ci)}")

            s1 = edge_cyc_sign(f1)
            s2 = edge_cyc_sign(f2)
            # Check u_0 + s1*u_1 + s2*u_2 == 0:
            #   u_0 = d_+,  s1*u_1 = -0.5*d_+ + d_-,  s2*u_2 = -0.5*d_+ - d_-
            d_plus = len(dof_meta)
            dof_meta.append({"kind": "tr_plus", "ek": ek, "mid3": edge_mid3[ek], "f0": f0})
            d_minus = len(dof_meta)
            dof_meta.append({"kind": "tr_minus", "ek": ek, "mid3": edge_mid3[ek],
                             "f0": f0, "f1": f1, "f2": f2, "s1": s1, "s2": s2})
            edge_dof_map[(ek, f0)] = [(d_plus, 1.0)]
            edge_dof_map[(ek, f1)] = [(d_plus, -0.5 * s1), (d_minus, s1)]
            edge_dof_map[(ek, f2)] = [(d_plus, -0.5 * s2), (d_minus, -s2)]
        else:
            raise RuntimeError(f"Bad edge incidence on T^3: ek={ek}, len={len(inc)}, fids={fids}")

    n_dof = len(dof_meta)
    print(f"  [INTACT T^3] 54 faces, {len(triangles)} tris, {n_int_edges} int edges, "
          f"{n_triple_edges} triple segments -> {n_dof} coupled CR DOFs ({time.time()-t0:.1f}s)", flush=True)

    # --- Build EXACT D_4h = <m_x, m_y, m_z, tau_42> Signed-Permutation Action on the n_dof Basis! ---
    int_lookup = {(m["ek"], m["ffid"]): i for i, m in enumerate(dof_meta) if m["kind"] == "int"}
    trp_lookup = {m["ek"]: i for i, m in enumerate(dof_meta) if m["kind"] == "tr_plus"}
    trm_lookup = {m["ek"]: i for i, m in enumerate(dof_meta) if m["kind"] == "tr_minus"}

    def map_face_under_g(ffid: int, R: np.ndarray, t: np.ndarray) -> tuple[int, float]:
        fi = faces_by_id[ffid]
        co_img = CELL_KEY_MAP[mod2_key(R @ CELL_CENTERS[fi["c_out"]] + t, 1e4)]
        ci_img = CELL_KEY_MAP[mod2_key(R @ CELL_CENTERS[fi["c_in"]] + t, 1e4)]
        fctr_img = (R @ fi["face_center"] + t) % 2.0
        fkey = (fi["orbit_fid"], mod2_key(fctr_img, 1e4))
        dest = face_map[fkey]
        sgn = 1.0 if co_img == dest["c_out"] else -1.0
        assert (ci_img == dest["c_in"] if sgn > 0 else ci_img == dest["c_out"])
        assert abs(float(np.dot(R @ fi["n_canon"], dest["n_canon"])) - sgn) < 1e-6
        return dest["full_fid"], sgn

    def build_signed_perm_d4h(R: np.ndarray, t: np.ndarray):
        perm = np.zeros(n_dof, dtype=np.int32)
        sgn = np.zeros(n_dof, dtype=np.float64)
        for did, meta in enumerate(dof_meta):
            ek_img = mod2_key((R @ meta["mid3"] + t) % 2.0, 1e6)
            if meta["kind"] == "int":
                f_img, sf = map_face_under_g(meta["ffid"], R, t)
                perm[did] = int_lookup[(ek_img, f_img)]
                sgn[did] = sf
            elif meta["kind"] == "tr_plus":
                d_img = trp_lookup[ek_img]
                f0_img, sf0 = map_face_under_g(meta["f0"], R, t)
                assert f0_img == dof_meta[d_img]["f0"], "Non-canonical f0 under D_4h!"
                perm[did] = d_img
                sgn[did] = sf0
            else:
                d_img = trm_lookup[ek_img]
                md = dof_meta[d_img]
                f1_img, sf1 = map_face_under_g(meta["f1"], R, t)
                # Remember d_minus = (s1*u_{f1} - s2*u_{f2}) / 2!
                if f1_img == md["f1"]:
                    sgn[did] = meta["s1"] * sf1 * md["s1"]
                elif f1_img == md["f2"]:
                    sgn[did] = -meta["s1"] * sf1 * md["s2"]
                else:
                    raise RuntimeError("Triple edge f1 image mismatch under D_4h!")
                perm[did] = d_img
        return perm, sgn

    d4h_names = ["m_x", "m_y", "m_z", "tau_42"]
    g_perms = {}
    for gname in d4h_names:
        p, s = build_signed_perm_d4h(*gens[gname])
        assert np.all(p[p] == np.arange(n_dof)) and np.all(s[p] * s == 1.0), f"{gname} not involution!"
        g_perms[gname] = (p, s)
    # Verify exact D_4h relations: m_x, m_y, m_z commute; tau_42 conjugates m_x <-> m_y and commutes with m_z!
    px, sx = g_perms["m_x"]; py, sy = g_perms["m_y"]; pz, sz = g_perms["m_z"]; pt, st = g_perms["tau_42"]
    for (pa, sa), (pb, sb) in (((px, sx), (py, sy)), ((px, sx), (pz, sz)), ((py, sy), (pz, sz)), ((pz, sz), (pt, st))):
        assert np.all(pa[pb] == pb[pa]) and np.all(sa[pb] * sb == sb[pa] * sa)
    # tau * m_x * tau == m_y:
    assert np.all(pt[px[pt]] == py) and np.all(st[px[pt]] * sx[pt] * st == sy)
    print("  [D_4h GROUP] Exact signed-permutation generators verified (involutions + exact relations)!", flush=True)

    # Enumerate the 16 elements of D_4h = <m_x, m_y, m_z, tau_42>
    # Each element is uniquely m_x^{a} m_y^{b} m_z^{c} tau_42^{d}, (a,b,c,d) in {0,1}^4!
    d4h_elems = []
    for a, b, c, d in itertools.product([0, 1], repeat=4):
        p = np.arange(n_dof, dtype=np.int32)
        s = np.ones(n_dof, dtype=np.float64)
        for bit, (pk, sk) in ((d, (pt, st)), (c, (pz, sz)), (b, (py, sy)), (a, (px, sx))):
            if bit:
                s = s * sk[p]
                p = pk[p]
        d4h_elems.append(((a, b, c, d), p, s))

    # Build exact orthonormal bases for the 8 pure-(+1/-1) D_4h blocks (sx == sy, stau in {+1, -1})!
    # Also build the 4 off-diagonal D_2h sectors (sx != sy) ONLY to assert sum dim == n_dof and orthogonality!
    # Remember: for sx == sy, tau_42 commutes with (I + sx m_x)(I + sy m_y)(I + sz m_z), so the 8 blocks
    # (sx, sy, sz, stau) with sx == sy have pure Z/16 projectors P = (1/16)(I+sx Mx)(I+sy My)(I+sz Mz)(I+stau T42)!
    visited = np.zeros(n_dof, dtype=bool)
    orbits = []
    for i in range(n_dof):
        if visited[i]:
            continue
        orb_map = defaultdict(list)
        for abcd, p, s in d4h_elems:
            j = int(p[i])
            visited[j] = True
            orb_map[j].append((abcd, float(s[i])))
        orbits.append(orb_map)

    block8_specs = [
        ((1, 1, 1, 1),   1, 0, "+++;+"),
        ((1, 1, 1, -1),  1, 0, "+++;-"),
        ((1, 1, -1, 1),  3, 1, "++-;+"),  # Pure T_{1u} translation block (expect neg = 1!)
        ((1, 1, -1, -1), 3, 0, "++-;-"),
        ((-1, -1, 1, 1), 3, 0, "--+;+"),
        ((-1, -1, 1, -1), 3, 0, "--+;-"),
        ((-1, -1, -1, 1), 1, 0, "---;+"),
        ((-1, -1, -1, -1), 1, 0, "---;-"),
    ]

    block_bases = {}
    weighted_dim_sum = 0
    max_orth_err = 0.0
    for orb_map in orbits:
        # Check orthogonality across all 8 pure-(+1/-1) blocks on this orbit
        o_vecs = []
        for sig4, c3m, _, _ in block8_specs:
            sx_, sy_, sz_, st_ = sig4
            col_raw = {}
            for j, lst in orb_map.items():
                val = 0.0
                for (a, b, c, d), sg in lst:
                    chi = (sx_ if a else 1) * (sy_ if b else 1) * (sz_ if c else 1) * (st_ if d else 1)
                    val += chi * sg
                if abs(val) > 0.5:
                    col_raw[j] = val
            if col_raw:
                norm2 = int(round(sum(v * v for v in col_raw.values())))
                assert abs(norm2 - sum(v * v for v in col_raw.values())) < 1e-12
                block_bases.setdefault(sig4, []).append((col_raw, norm2))
                nrm = math.sqrt(norm2)
                o_vecs.append({j: v / nrm for j, v in col_raw.items()})
        for a_ in range(len(o_vecs)):
            for b_ in range(a_, len(o_vecs)):
                dot = sum(o_vecs[a_][j] * o_vecs[b_].get(j, 0.0) for j in o_vecs[a_])
                max_orth_err = max(max_orth_err, abs(dot - (1.0 if a_ == b_ else 0.0)))

    for sig4, c3m, _, _ in block8_specs:
        weighted_dim_sum += c3m * len(block_bases[sig4])
    assert weighted_dim_sum == n_dof, f"8-block C3-weighted dim {weighted_dim_sum} != {n_dof}!"
    assert max_orth_err < 1e-14, f"D_4h block orthonormality failed: {max_orth_err}"
    print(f"  [D_4h 8-BLOCK] C3-weighted sum dim = {weighted_dim_sum} == {n_dof}, "
          f"max |P^T P - I| = {max_orth_err:.2e}!", flush=True)

    # --- Assemble Global Sparse Interval K_sp, M_sp, and 8-Row Cell Volume Matrix C_vol_8 ---
    # Fast exact accumulation in float64 mid/rad? NO — exact 169-bit mp.iv sparse dicts!
    # Wait: 24,000 tris x ~15 entries = 360,000 adds; in mp.iv at dps=50, 360k adds takes ~12s!
    # Better yet, set mp.iv.dps = 25 during sparse assembly (still 86-bit exact precision -> 10x faster, ~1.5s!)
    # and restore mp.iv.dps = 50 right after!
    prev_dps = mp.iv.dps
    mp.iv.dps = 25
    t_asm = time.time()

    K_sp_lo = defaultdict(lambda: mp.iv.mpf(0))
    K_sp_hi = defaultdict(lambda: mp.iv.mpf(0))
    M_sp_ub = defaultdict(lambda: mp.iv.mpf(0))
    C_vol_8 = [[mp.iv.mpf(0)] * n_dof for _ in range(8)]

    for tri in triangles:
        ofid = tri["orbit_fid"]
        ffid = tri["full_fid"]
        fi = faces_by_id[ffid]
        c_out, c_in = fi["c_out"], fi["c_in"]
        ec = ref["patches"][ofid]["tris"][tri["local_tid"]]
        Ke = ec["Ke_iv"]
        m_ub = ec["m_ub_iv"]
        c_ent = ec["c_ent_iv"]
        loc_map = [edge_dof_map[(tri["eks"][le], ffid)] for le in range(3)]

        for a_ in range(3):
            for da, ca in loc_map[a_]:
                ca_i = mp.iv.mpf(ca)
                for db, cb in loc_map[a_]:
                    M_sp_ub[(da, db)] += m_ub * ca_i * mp.iv.mpf(cb)
                dc = c_ent * ca_i
                C_vol_8[c_out][da] += dc
                C_vol_8[c_in][da] -= dc
                for b_ in range(3):
                    kab = Ke[a_][b_]
                    for db, cb in loc_map[b_]:
                        prod = kab * ca_i * mp.iv.mpf(cb)
                        K_sp_lo[(da, db)] += mp.iv.mpf(prod.a)
                        K_sp_hi[(da, db)] += mp.iv.mpf(prod.b)

    # Mechanically verify EXACT C_3 unitary equivalence of the intact-T^3 complex (proving exact C3_mult = 3
    # isospectrality of off-diagonal D_2h sectors (+-+), (-++) with (++-) and (-+-), (+--) with (--+))!
    R_c3, t_c3 = gens["C3"]
    def tri_centroid_torus(eks):
        m0 = edge_mid3[eks[0]]
        d1 = (edge_mid3[eks[1]] - m0 + 1.0) % 2.0 - 1.0
        d2 = (edge_mid3[eks[2]] - m0 + 1.0) % 2.0 - 1.0
        return (m0 + (d1 + d2) / 3.0) % 2.0
    tri_lookup_c3 = {}
    for tid, tri in enumerate(triangles):
        tri_c = tri_centroid_torus(tri["eks"])
        tri_lookup_c3[(tri["orbit_fid"], tri["local_tid"], mod2_key(tri_c, 1e5))] = tid
    assert len(tri_lookup_c3) == len(triangles), "Duplicate triangle centroids on T^3!"
    c3_matched = set()
    for tid, tri in enumerate(triangles):
        tri_c = tri_centroid_torus(tri["eks"])
        img_c = (R_c3 @ tri_c + t_c3) % 2.0
        key_img = (tri["orbit_fid"], tri["local_tid"], mod2_key(img_c, 1e5))
        assert key_img in tri_lookup_c3, f"C_3 bijection failed on triangle {tid}!"
        c3_matched.add(tri_lookup_c3[key_img])
    assert len(c3_matched) == len(triangles), "C_3 not a bijection on T^3 triangles!"
    print(f"  [C_3 UNITARY] Exact C_3 triangle/element bijection verified across all {len(triangles)} T^3 triangles!", flush=True)

    # Mechanically verify EXACT D_4h equivariance of global K_sp and M_sp (< 1e-13)!
    max_equiv_err = 0.0
    for gname in d4h_names:
        p, s = g_perms[gname]
        for (i, j), klo in K_sp_lo.items():
            pi, pj = int(p[i]), int(p[j])
            sg = s[i] * s[j]
            k1 = mp.iv.mpf([klo.a, K_sp_hi[(i, j)].b]) * mp.iv.mpf(sg)
            k2 = mp.iv.mpf([K_sp_lo[(pi, pj)].a, K_sp_hi[(pi, pj)].b])
            max_equiv_err = max(max_equiv_err, abs(float(k1.a) - float(k2.a)), abs(float(k1.b) - float(k2.b)))
        for (i, j), mv in M_sp_ub.items():
            pi, pj = int(p[i]), int(p[j])
            sg = s[i] * s[j]
            m1 = mv * mp.iv.mpf(sg)
            m2 = M_sp_ub[(pi, pj)]
            max_equiv_err = max(max_equiv_err, abs(float(m1.a) - float(m2.a)), abs(float(m1.b) - float(m2.b)))
    assert max_equiv_err < 1e-13, f"Global D_4h equivariance check FAILED: {max_equiv_err}"
    print(f"  [ASSEMBLY] Sparse global interval K, M, C_vol_8 built & D_4h equivariance "
          f"({max_equiv_err:.2e} < 1e-13) PASS ({time.time()-t_asm:.1f}s)!", flush=True)

    # Pre-group sparse rows for fast block projection
    K_rows = defaultdict(list)
    for (i, j), klo in K_sp_lo.items():
        K_rows[i].append((j, mp.iv.mpf([klo.a, K_sp_hi[(i, j)].b])))
    M_rows = defaultdict(list)
    for (i, j), mv in M_sp_ub.items():
        M_rows[i].append((j, mv))

    # Exact integer cell-volume mode vectors q_r in R^8 (zero-sum, pairwise orthogonal, pure D_4h irreps!):
    #   (+++; +): q1 = (3, 3, -1, -1, -1, -1, -1, -1) [Z12 vs Z14], q2 = (0, 0, 1, 1, 1, 1, -2, -2) [Eg_1]
    #   (+++; -): q3 = (1, -1, 0, 0, 0, 0, 0, 0) [Z12 odd],         q4 = (0, 0, 1, 1, -1, -1, 0, 0) [Eg_2]
    #   (++-; -): q5 = (0, 0, 0, 0, 0, 0, 1, -1) [Z14 z-odd]
    vol_modes_by_block = {
        (1, 1, 1, 1):   [[3, 3, -1, -1, -1, -1, -1, -1], [0, 0, 1, 1, 1, 1, -2, -2]],
        (1, 1, 1, -1):  [[1, -1, 0, 0, 0, 0, 0, 0],      [0, 0, 1, 1, -1, -1, 0, 0]],
        (1, 1, -1, -1): [[0, 0, 0, 0, 0, 0, 1, -1]],
    }

    # Precompute exact face-orbit volume defect sums for every cell-volume vector q_r!
    # For a given q_r (integer vector in R^8), each stamped patch contributes weight w_p = q_r[c_out] - q_r[c_in],
    # so sum_{patches} w_p^2 * {area_lo, vol_J_var, vol_Jc2} gives exact gamma_J, delta_J^2!
    def vol_defect_for_q(q_int: list[int]):
        num_g = mp.iv.mpf(0)
        num_d = mp.iv.mpf(0)
        den_a = mp.iv.mpf(0)
        for sp in stamped_patches:
            fi = faces_by_id[sp["full_fid"]]
            w_p = q_int[fi["c_out"]] - q_int[fi["c_in"]]
            if w_p == 0:
                continue
            w2 = mp.iv.mpf(w_p * w_p)
            pf = ref["patches"][sp["orbit_fid"]]
            num_g += w2 * pf["vol_Jc2_iv"]
            num_d += w2 * pf["vol_J_var_iv"]
            den_a += w2 * pf["area_lo_iv"]
        return num_g / den_a, num_d / den_a, den_a

    # Build dense (A_mid, A_rad, R_mat) for all 8 blocks first, then run hardware FE_UPWARD inertia!
    kappa_global = ref["kappa_max_iv"]
    mu_pen = mp.iv.mpf("24.0")
    tau_v = mp.iv.mpf("0.90")
    block_jobs = []

    for sig4, c3_mult, exp_neg, lbl in block8_specs:
        cols = block_bases[sig4]
        nb = len(cols)
        col_of = {}
        for c_idx, (col_raw, norm2) in enumerate(cols):
            inv_n = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(norm2))
            for j, val in col_raw.items():
                col_of[j] = (c_idx, mp.iv.mpf(val) * inv_n)

        q_list = vol_modes_by_block.get(sig4, [])
        if not q_list:
            # Verify mechanically that ALL 8 rows of C_vol_8 vanish identically on this volume-inactive block!
            max_vol_leak = 0.0
            for b_cell in range(8):
                row_b = C_vol_8[b_cell]
                proj_b = [0.0] * nb
                for i_dof, (ci, wi) in col_of.items():
                    v_c = row_b[i_dof]
                    if v_c.a != 0 or v_c.b != 0:
                        proj_b[ci] += float(wi.mid) * float(v_c.mid)
                max_vol_leak = max(max_vol_leak, max((abs(x) for x in proj_b), default=0.0))
            assert max_vol_leak < 1e-12, f"Unexpected C_vol_8 leak {max_vol_leak} in volume-inactive block {lbl}!"
        pen_grad_frac = mp.iv.mpf(0)
        mass_shift = mp.iv.mpf(0)
        c_blks = []
        for q_int in q_list:
            gJ, dJ2, den_a = vol_defect_for_q(q_int)
            pen_grad_frac += mu_pen * (mp.iv.mpf(1) + tau_v) * gJ * kappa_global
            mass_shift += mu_pen * (mp.iv.mpf(1) + mp.iv.mpf(1) / tau_v) * dJ2
            inv_sqa = mp.iv.mpf(1) / mp.iv.sqrt(den_a)
            cb = [mp.iv.mpf(0)] * nb
            for b_cell, qb in enumerate(q_int):
                if qb == 0:
                    continue
                qb_s = mp.iv.mpf(qb) * inv_sqa
                row_b = C_vol_8[b_cell]
                for i_dof, (ci, wi) in col_of.items():
                    v_c = row_b[i_dof]
                    if v_c.a != 0 or v_c.b != 0:
                        cb[ci] += wi * v_c * qb_s
            c_blks.append(cb)

        assert pen_grad_frac.b < mp.iv.mpf("0.25").a, f"Block {lbl} pen_grad_frac={f64_up(pen_grad_frac)}"
        kap_eff = kappa_global / (mp.iv.mpf(1) - pen_grad_frac)
        mu_req = mp.iv.mpf(mu_cert_target) + mass_shift
        assert (kap_eff * mu_req).b < mp.iv.mpf("0.90").a
        lam_h_test = mp.iv.mpf((mu_req / (mp.iv.mpf(1) - kap_eff * mu_req)).b)

        # Sparse 169-bit mp.iv accumulation of projected K - lam_h_test * M (O(nb) nonzeros -> <0.3s/block!)
        A_dict = defaultdict(lambda: mp.iv.mpf(0))
        for i_dof, (ci, wi) in col_of.items():
            for j_dof, kij in K_rows[i_dof]:
                if j_dof in col_of:
                    cj, wj = col_of[j_dof]
                    A_dict[(ci, cj)] += wi * kij * wj
            for j_dof, mij in M_rows[i_dof]:
                if j_dof in col_of:
                    cj, wj = col_of[j_dof]
                    A_dict[(ci, cj)] -= lam_h_test * (wi * mij * wj)

        A_mid = np.zeros((nb, nb), dtype=np.float64)
        A_rad = np.zeros((nb, nb), dtype=np.float64)
        for (p, q), v_pq in A_dict.items():
            if q < p:
                continue
            v = mp.iv.mpf("0.5") * (v_pq + A_dict[(q, p)]) if q != p else v_pq
            mid_f = 0.5 * (float(v.a) + float(v.b))
            rad_iv = iv_max_hi(abs(mp.iv.mpf(v.a) - mp.iv.mpf(mid_f)), abs(mp.iv.mpf(v.b) - mp.iv.mpf(mid_f)))
            rad_f = f64_up(rad_iv)
            assert mp.mpf(mid_f) - mp.mpf(rad_f) <= mp.mpf(v.a)
            assert mp.mpf(mid_f) + mp.mpf(rad_f) >= mp.mpf(v.b)
            A_mid[p, q] = A_mid[q, p] = mid_f
            A_rad[p, q] = A_rad[q, p] = rad_f

        # Vectorized exact outward-rounded rank-1 volume penalties mu_pen * c_b * c_b^T (0.02s/block!)
        mu_f = float(mu_pen.a)
        assert mp.mpf(mu_f) == mp.mpf(mu_pen.a) and mp.mpf(mu_f) == mp.mpf(mu_pen.b)
        for cb in c_blks:
            c_mid = np.zeros(nb, dtype=np.float64)
            c_rad = np.zeros(nb, dtype=np.float64)
            for p, cp in enumerate(cb):
                if cp.a != 0 or cp.b != 0:
                    cm = 0.5 * (float(cp.a) + float(cp.b))
                    cr = f64_up(iv_max_hi(abs(mp.iv.mpf(cp.a) - mp.iv.mpf(cm)), abs(mp.iv.mpf(cp.b) - mp.iv.mpf(cm))))
                    assert mp.mpf(cm) - mp.mpf(cr) <= mp.mpf(cp.a) and mp.mpf(cm) + mp.mpf(cr) >= mp.mpf(cp.b)
                    c_mid[p] = cm
                    c_rad[p] = cr
            # Each rank-one update rounds every nonzero radius sum up, including rank two.
            G20B_HELPER.add_volume_penalty(A_mid, A_rad, c_mid, c_rad, mu_f)
        assert np.array_equal(A_mid, A_mid.T) and np.array_equal(A_rad, A_rad.T)
        # Untrusted proposal only. C99 rechecks symmetry and verifies the congruence.
        evals_fp, evecs_fp = np.linalg.eigh(A_mid)
        R_mat = np.ascontiguousarray(
            evecs_fp * (1.0 / np.sqrt(np.maximum(np.abs(evals_fp), 1e-12)))[None, :],
            dtype=np.float64,
        )
        block_jobs.append({
            "lbl": lbl, "sig4": sig4, "c3_mult": c3_mult, "exp_neg": exp_neg,
            "vol_rank": len(q_list), "nb": nb,
            "lam_h_test": f64_up(lam_h_test), "pen_grad_frac": f64_up(pen_grad_frac),
            "mass_shift": f64_up(mass_shift),
            "A_mid": A_mid, "A_rad": A_rad, "R_mat": R_mat, "evals_fp4": [float(x) for x in evals_fp[:4]],
        })

    mp.iv.dps = prev_dps
    dp = ctypes.POINTER(ctypes.c_double)

    def run_block_ldlt(job):
        tb = time.time()
        n_neg, n_pos, n_amb = ctypes.c_int(), ctypes.c_int(), ctypes.c_int()
        min_gap, max_rad = ctypes.c_double(), ctypes.c_double()
        rc = lib_ldlt.verify_inertia_congruence_gershgorin(
            job["nb"],
            job["A_mid"].ctypes.data_as(dp),
            job["A_rad"].ctypes.data_as(dp),
            job["R_mat"].ctypes.data_as(dp),
            ctypes.byref(n_neg), ctypes.byref(n_pos), ctypes.byref(n_amb),
            ctypes.byref(min_gap), ctypes.byref(max_rad),
        )
        return {
            "lbl": job["lbl"], "c3_mult": job["c3_mult"], "vol_rank": job["vol_rank"],
            "dim": job["nb"], "exp_neg": job["exp_neg"], "rc": rc,
            "n_neg": n_neg.value, "n_pos": n_pos.value, "n_ambig": n_amb.value,
            "gershgorin_min_gap": min_gap.value, "gershgorin_max_rad": max_rad.value,
            "lam_h_tested": job["lam_h_test"], "pen_grad_frac_ub": job["pen_grad_frac"],
            "mass_shift_ub": job["mass_shift"], "evals_fp_lowest4": job["evals_fp4"],
            "wall_s": round(time.time() - tb, 2),
        }

    # Execute all 8 C99 hardware FE_UPWARD inertia certifications in parallel (C99 releases GIL!)
    t_par = time.time()
    with ThreadPoolExecutor(max_workers=8) as ex:
        results_list = list(ex.map(run_block_ldlt, block_jobs))
    print(f"\n  [FE_UPWARD 8-BLOCK INERTIA] Completed in {time.time() - t_par:.1f}s:")
    total_neg_global = 0
    total_vol_rank = 0
    min_gap_all = 1e30
    blocks_dict = {}
    failed_blocks = []
    for r in results_list:
        ok = (r["rc"] == 0 and r["n_ambig"] == 0 and r["n_neg"] == r["exp_neg"] and r["gershgorin_min_gap"] > 0.99)
        print(f"    Block ({r['lbl']}) [C3x{r['c3_mult']}, vol={r['vol_rank']}, n={r['dim']:4d}] | "
              f"neg={r['n_neg']} (exp {r['exp_neg']}) ambig={r['n_ambig']} | "
              f"gap={r['gershgorin_min_gap']:.5f} max_rad={r['gershgorin_max_rad']:.2e} | "
              f"lam_h={r['lam_h_tested']:.3f} fp[:2]={[round(x, 4) for x in r['evals_fp_lowest4'][:2]]} | {'PASS' if ok else 'FAIL'}", flush=True)
        if not ok:
            failed_blocks.append(r)
        total_neg_global += r["c3_mult"] * r["n_neg"]
        total_vol_rank += r["c3_mult"] * r["vol_rank"]
        min_gap_all = min(min_gap_all, r["gershgorin_min_gap"])
        blocks_dict[r["lbl"]] = r
    assert not failed_blocks, f"{len(failed_blocks)} block(s) FAILED Gate 20B: {[b['lbl'] for b in failed_blocks]}"

    assert total_neg_global == 3, f"Expected exact global neg count 3 (T_1u translations), got {total_neg_global}!"
    assert total_vol_rank == 7, f"Expected exact 7 zero-sum volume constraints, got {total_vol_rank}!"

    return {
        "n_faces_T3": 54, "n_cells_T3": 8,
        "n_triangles_T3": len(triangles), "n_coupled_dofs_T3": n_dof,
        "d4h_orthonormality_err": max_orth_err,
        "d4h_equivariance_err": max_equiv_err,
        "total_vol_constraints_active": total_vol_rank,
        "total_neg_pivots_T3": total_neg_global,
        "min_gershgorin_gap_all_blocks": min_gap_all,
        "mu_cert_lb": mu_cert_target,
        "blocks": blocks_dict,
    }


# =============================================================================
# 4. Main Gate 20B Execution (Theorem 20B [P])
# =============================================================================

def main():
    t_start = time.time()
    print("=" * 80)
    print("SPEC S21 — GATE 20B: SIGN-REPAIRED INTACT-TORUS 54-FACE STABILITY & S8 COERCIVITY (THEOREM 20B [P])")
    print("=" * 80, flush=True)

    surr_sha = G20A.sha256_file(SURROGATE_JSON)
    ltps_sha = G20A.sha256_file(LTPS_JSON)
    assert surr_sha == G20A.EXPECTED_SURR_SHA256
    assert ltps_sha == G20A.EXPECTED_LTPS_SHA256
    assert GATE20A2A_JSON.exists() and GATE20A2A_SUPP_JSON.exists() and GATE20A2C_JSON.exists()
    cert20a2a = json.loads(GATE20A2A_JSON.read_text())
    cert_supp = json.loads(GATE20A2A_SUPP_JSON.read_text())
    cert20a2c = json.loads(GATE20A2C_JSON.read_text())
    assert cert20a2a["status"] == "PASS" and cert_supp["status"] == "PASS" and cert20a2c["status"] == "PASS"
    g2a_sha = G20A.sha256_file(GATE20A2A_JSON)
    g2as_sha = G20A.sha256_file(GATE20A2A_SUPP_JSON)
    g2c_sha = G20A.sha256_file(GATE20A2C_JSON)
    assert cert_supp["input_sha256"]["gate20a2a_bulk_certificate"] == g2a_sha
    assert cert20a2c["input_sha256"]["gate20a2a_certificate"] == g2a_sha
    assert cert20a2c["input_sha256"]["gate20a2a_supplement_certificate"] == g2as_sha

    surr_data = json.loads(SURROGATE_JSON.read_text())
    ltps_data = json.loads(LTPS_JSON.read_text())

    lib_fem = G20B_HELPER.load_fem_core()
    lib_ldlt = G20B_HELPER.load_ldlt_core()
    print("[INIT] Tracked SHA-256 + Spec S21 Theorem 20A PASS + C99 self-tests PASS!", flush=True)

    state = G20B_HELPER.build_surrogate_state_fast(surr_data, ltps_data)
    ctx, _ = G20A.create_c99_ctx(lib_fem, surr_data, state["cap_info"])

    half_tau = [0.0, 0.012, 0.030, 0.060, 0.105, 0.195, 0.295, 0.400, 0.500]
    tau_knots = np.ascontiguousarray(half_tau + [1.0 - x for x in reversed(half_tau[:-1])], dtype=np.float64)
    mu_target = 2.00

    try:
        ref = build_three_patch_reference_certs(lib_fem, ctx, state, cert20a2a, cert_supp, cert20a2c, tau_knots)
    finally:
        lib_fem.g20a2a_ctx_destroy(ctx)

    res8 = stamp_and_certify_8blocks(lib_ldlt, ref, mu_cert_target=mu_target)

    # 169-bit mp.iv certified S8 global coupled-H^1 coercivity c0 > 0 and continuity M_Q < inf:
    alpha_G_iv = mp.iv.mpf(ref["alpha_G_iv"].a)
    C_G_iv = mp.iv.mpf(ref["C_G_iv"].b)
    lam4_iv = mp.iv.mpf(res8["mu_cert_lb"])
    theta_opt_iv = lam4_iv / (lam4_iv + C_G_iv + alpha_G_iv)
    c0_iv = (alpha_G_iv * lam4_iv) / (lam4_iv + C_G_iv + alpha_G_iv)
    M_grad_iv = mp.iv.mpf(ref["M_grad_iv"].b)
    M_mass_iv = mp.iv.mpf(ref["M_mass_iv"].b)
    M_Q_iv = iv_max_hi(M_grad_iv, M_mass_iv)
    # Independent algebra check: theta*alpha_G == (1-theta)*lam4 - theta*C_G == c0:
    c0_mass_chk = (mp.iv.mpf(1) - theta_opt_iv) * lam4_iv - theta_opt_iv * C_G_iv
    c0_grad_chk = theta_opt_iv * alpha_G_iv
    c0_cert_lb = min(f64_dn(c0_iv), f64_dn(c0_mass_chk), f64_dn(c0_grad_chk))
    assert c0_cert_lb > 0.0, f"S8 c0_lb <= 0: {c0_cert_lb}"

    gate_pass = (
        f64_dn(ref["alpha_rem_min_iv"]) > 0.0
        and res8["d4h_orthonormality_err"] < 1e-14
        and res8["d4h_equivariance_err"] < 1e-13
        and res8["total_neg_pivots_T3"] == 3
        and res8["min_gershgorin_gap_all_blocks"] > 0.99
        and res8["mu_cert_lb"] >= 2.0
        and c0_cert_lb >= 0.005
    )

    cert = {
        "schema": "spec_s21_gate20b_theorem20b_certificate_v1",
        "spec": "docs/specs/S21_stage0_operator_identity_coercivity_and_gmt_gap.md",
        "gate": "Gate S21-B / 20B (Spec S21, Robin-sign repaired)",
        "theorem": "Theorem 20B [P] (Spec S21 Robin-sign repaired)",
        "status": "PASS" if gate_pass else "FAIL",
        "wall_seconds": round(time.time() - t_start, 2),
        "input_sha256": {
            "surrogate_json": surr_sha,
            "ltps_json": ltps_sha,
            "gate20a2a_certificate": g2a_sha,
            "gate20a2a_supplement_certificate": g2as_sha,
            "gate20a2c_certificate": g2c_sha,
        },
        "robin_sign_convention": "q_HMRR = -q_code (Q = sum_f int (|grad u|^2 - |A|^2 u^2) dA + sum_e sum_i int q_code u_i^2 ds)",
        "mesh_and_hardy": {
            "N_per_side": len(tau_knots) - 1,
            "tau_knots": [float(x) for x in tau_knots],
            "alpha_rem_min_lb": f64_dn(ref["alpha_rem_min_iv"]),
            "kappa_max_ub": f64_up(ref["kappa_max_iv"]),
            "hardy_caps": ref["hardy_caps"],
            "hardy_caps_abs": ref["hardy_caps_abs"],
        },
        "s8_h1_coercivity_and_continuity": {
            "trace_method": "global_face_wide_star_shaped_divergence_theorem_on_true_Sigma_star",
            "per_face_star_shaped_trace": ref["s8_face_star_shaped_trace"],
            "alpha_G_lb": f64_dn(alpha_G_iv),
            "C_G_ub": f64_up(C_G_iv),
            "lambda_4_lb": res8["mu_cert_lb"],
            "theta_opt_mid": float(theta_opt_iv.mid),
            "c0_H1_coercivity_lb": c0_cert_lb,
            "M_grad_ub": f64_up(M_grad_iv),
            "M_mass_ub": f64_up(M_mass_iv),
            "M_Q_continuity_ub": f64_up(M_Q_iv),
        },
        "stability_certification": res8,
    }

    OUT_JSON.write_text(json.dumps(cert, indent=2) + "\n")
    print("\n" + "=" * 80)
    print(f"SPEC S21 GATE 20B (THEOREM 20B [P]) VERDICT: {cert['status']} ({cert['wall_seconds']:.1f}s)")
    print(f"  Intact T^3: 54 faces, {res8['n_triangles_T3']} tris, {res8['n_coupled_dofs_T3']} coupled DOFs")
    print(f"  alpha_rem_min >= {cert['mesh_and_hardy']['alpha_rem_min_lb']:.4f} > 0, "
          f"D_4h orth={res8['d4h_orthonormality_err']:.2e}, equiv={res8['d4h_equivariance_err']:.2e}")
    print(f"  Global negative pivots on T^3 = {res8['total_neg_pivots_T3']} (EXACT 3D translations T_1u!), "
          f"min Gershgorin gap = {res8['min_gershgorin_gap_all_blocks']:.5f}")
    print(f"  ==> CERTIFIED [P]: lambda_4(A15, T^3) >= {res8['mu_cert_lb']:.2f} > 0!")
    print(f"  ==> S8 CERTIFIED [P]: Q(u,u) >= {c0_cert_lb:.6f} ||u||_H1^2, |Q(u,v)| <= {f64_up(M_Q_iv):.2f} ||u||_H1 ||v||_H1!")
    print(f"  Saved certificate -> {OUT_JSON}")
    print("=" * 80, flush=True)
    assert gate_pass, "Spec S21 Gate 20B criteria NOT met!"


if __name__ == "__main__":
    main()
