#!/usr/bin/env python3
"""
Spec S20v4 — Gate 20A-2A Supplement Certificate (106/169-Bit Outward-Rounded):
  1. Verifies SHA-256 chain of pinned A15_RECT48_Y3REG surrogate, LTPS, and
     Gate 20A-2A 2D bulk certificate (`S20v2_gate20a2a_surrogate_certificate.json`).
  2. Executes mandatory C99 startup self-tests (`s20v4_s6_selftest` and
     `s20v4_hsm_continuity_selftest`) verifying exact Taylor-shifted S_6^{(0..4)}(t)/k!
     enclosures and C^0/C^5 smooth-frame continuity across ramp endpoints (closes P1-B).
  3. Certifies exact 169-bit mp.iv K4 nonlinear slaved corner-jet cancellation.
  4. Certifies exact 169-bit mp.iv factored C^infty two-ended harmonic-L^4 collars
     h_{L,4}(xi) = c_ang*xi * [1 + (c_ang*xi/h0)^4 + (xi/(L-xi))^4]^{-1/4} on e48 (L=L_48)
     and e8 (L=2*L_8, restricted to [0, L_8], zero midpoint/mirror kink — closes P1-C).
  5. Runs exact 16-thread 106-bit C99 knot-bracketed 1D edge certification on all 4 edge
     orbits plus exact 106-bit C99 C^{5,1} smooth-frame (S_6 vs S_5) delta_h & D^4/D^5 bounds,
     emitting exact Spec S20v4 Y0_3_s20v4_ub, Y0_4_s20v4_ub, and smooth-frame dihedral cert (N5).
"""
from __future__ import annotations

import ctypes
import json
import math
import subprocess
import sys
import time
from pathlib import Path
import mpmath as mp
import numpy as np

mp.mp.dps = 50
mp.iv.dps = 50  # 169-bit outward-rounded interval arithmetic

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

import s20v2_gate20a2a_certify_surrogate as G20A

SURROGATE_JSON = ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_surrogate.json"
LTPS_JSON      = ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_ltps.json"
GATE20A2A_JSON = ROOT / "experiments" / "results" / "S20v2_gate20a2a_surrogate_certificate.json"
OUT_JSON       = ROOT / "experiments" / "results" / "S20v4_gate20a2a_supplement_certificate.json"

S6_C_SRC = ROOT / "experiments" / "scripts" / "s20v4_smooth_frame_iv.c"
S6_SO    = ROOT / "experiments" / "scripts" / "libs20v4_smooth_frame_iv.so"

R0_IV    = mp.iv.mpf("0.14")
GAMMA_IV = mp.iv.mpf("2.75")
W_VOL_IV = mp.iv.mpf("20.0")
W_DIR_IV = mp.iv.mpf("3.0")   # Spec S20v3 Section 2.3 pre-registered Dirichlet weight
H0_IV    = mp.iv.mpf("0.135") # Spec S20v3 Section 2.2/3 pre-registered collar depth
C_ANG_IV = mp.iv.mpf("0.95")  # Spec S20v3 Section 2.2/3 pre-registered collar angle slope

f64_dn = G20A.f64_dn
f64_up = G20A.f64_up
iv_abs_ub = G20A.iv_abs_ub


def iv_max_hi(a, b):
    return mp.iv.mpf([max(mp.mpf(a.a), mp.mpf(b.a)), max(mp.mpf(a.b), mp.mpf(b.b))])


def iv_min_lo(a, b):
    return mp.iv.mpf([min(mp.mpf(a.a), mp.mpf(b.a)), min(mp.mpf(a.b), mp.mpf(b.b))])


def load_s6_core() -> ctypes.CDLL:
    need_build = (not S6_SO.exists()) or (S6_C_SRC.stat().st_mtime > S6_SO.stat().st_mtime)
    if need_build:
        cmd = [
            "clang", "-O3", "-ffp-contract=off", "-march=native", "-shared", "-fPIC",
            "-Wall", "-Wextra", "-Werror", "-o", str(S6_SO), str(S6_C_SRC), "-lm", "-lpthread",
        ]
        print(f"[BUILD] {' '.join(cmd)}", flush=True)
        subprocess.run(cmd, check=True)
    lib = ctypes.CDLL(str(S6_SO))
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    vp = ctypes.c_void_p

    # Standard g20a2a entry points inherited via #include "s20v2_gate20a2a_iv_core.c"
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
    lib.g20a2a_certify_polar_ring_zone.restype = ctypes.c_int
    lib.g20a2a_certify_polar_ring_zone.argtypes = [
        vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ip, ctypes.c_int, dp, dp, dp
    ]
    lib.g20a2a_certify_edges_ddiv_batch.restype = ctypes.c_int
    lib.g20a2a_certify_edges_ddiv_batch.argtypes = [
        vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ctypes.c_int, dp, dp
    ]
    lib.g20a2a_certify_edges_ddiv_batch_ex.restype = ctypes.c_int
    lib.g20a2a_certify_edges_ddiv_batch_ex.argtypes = [
        vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ctypes.c_int, dp, dp, dp
    ]
    lib.g20a2a_certify_edges_ddiv_batch_asymp.restype = ctypes.c_int
    lib.g20a2a_certify_edges_ddiv_batch_asymp.argtypes = [
        vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ctypes.c_int, dp, dp
    ]
    lib.g20a2a_build_arc_side_4tm.argtypes = [ctypes.c_int, ctypes.c_int, dp, dp, dp, dp, dp, dp, dp]
    lib.g20a2a_build_arc_side_4tm.restype = None
    lib.g20a2a_build_line_side_4tm.argtypes = [ctypes.c_int, ctypes.c_int, dp, dp, dp, dp]
    lib.g20a2a_build_line_side_4tm.restype = None
    # New Spec S20v3 entry points
    lib.s20v3_certify_polar_s6_zone.restype = ctypes.c_int
    lib.s20v3_certify_polar_s6_zone.argtypes = [
        vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp,
        ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int, dp
    ]
    lib.s20v3_certify_coons_d4_d5_grid.restype = ctypes.c_int
    lib.s20v3_certify_coons_d4_d5_grid.argtypes = [
        vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        dp, dp, dp, dp, dp, dp, dp, ctypes.c_int, dp
    ]
    lib.s20v3_eval_point_d4_d5.restype = ctypes.c_int
    lib.s20v3_eval_point_d4_d5.argtypes = [vp, ctypes.c_int, ctypes.c_double, ctypes.c_double, dp, dp]
    lib.s20v3_certify_edges_per_seg_ddiv.restype = ctypes.c_int
    lib.s20v3_certify_edges_per_seg_ddiv.argtypes = [
        vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, ctypes.c_int, dp, dp
    ]
    # Spec S20v4 mandatory S_6 unit & continuity self-tests (closes Audit P1-B!)
    lib.s20v4_s6_selftest.restype = ctypes.c_int
    lib.s20v4_s6_selftest.argtypes = []
    lib.s20v4_hsm_continuity_selftest.restype = ctypes.c_int
    lib.s20v4_hsm_continuity_selftest.argtypes = [vp]
    assert lib.g20a2a_selftest() == 1, "106-bit g20a2a_selftest FAILED!"
    rc_s6 = lib.s20v4_s6_selftest()
    assert rc_s6 == 1, f"106-bit s20v4_s6_selftest FAILED with code {rc_s6}!"
    return lib


# =============================================================================
# 1. Exact 169-Bit K4 Nonlinear Slaved Corner-Jet Cancellation Proof
# =============================================================================

def certify_k4_slaved_jet_cancellation_iv(cap_info: dict) -> dict:
    """
    169-bit mp.iv consistency and operator-norm certification on the K4 tangent cone Gamma_{K4}
    (where exact kernel/orthogonality identities cos(nu2 * th0/2) = 0, ker M(nu2) ray-derivative
    vanishing, and V_quad(b) perp ker M(nu3)^T are proved algebraically over Q(sqrt(2), sqrt(3))
    by the Amendment A1 exact layer `a1_exact_algebra` in `s20v2_a1_subthreshold_witness.py`):
      1. Verifies 169-bit interval consistency of ker M(nu2), ker M(nu3)^T, and V_quad orthogonality.
      2. Certifies sigma_min^+(M(nu3)) via congruence-Gershgorin inertia and 12x12 Rump invertibility of M(nu2+1).
      3. Certifies rigorous 169-bit amplitude bounds on ||phi_nu3^quad|| and ||phi_{nu2+1}^part||
         and surviving cubic weighted corner exponent 6*nu2 - 10.5 > -1.
    """
    a1_exact_cert = cap_info["exact_subthreshold_basis_cert"]
    assert a1_exact_cert["status"] == "PASS", f"Amendment A1 exact layer check failed: {a1_exact_cert.get('status')}"
    g = cap_info["geom"]
    th0 = g["th0"]
    h_th = th0 / mp.iv.mpf(2)
    nu2 = g["nu2"]
    nu3 = mp.iv.mpf(2) * nu2 - mp.iv.mpf(1)
    edges_k4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]

    def build_M_iv(mu_iv):
        c, s = mp.iv.cos(mu_iv * h_th), mp.iv.sin(mu_iv * h_th)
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

    # Exact integer orthogonal basis of 2D ker M(nu2) (pure sin(nu2*th) modes!):
    ker2_int = [
        [1, -1, 0, 0, -1, 1],
        [1, 1, -2, -2, 1, 1],
    ]
    M2 = build_M_iv(nu2)
    max_ker2_res = mp.iv.mpf(0)
    ker2_unit = []
    for bv in ker2_int:
        nrm = mp.iv.sqrt(mp.iv.mpf(sum(x * x for x in bv)))
        u_b = [mp.iv.mpf(x) / nrm for x in bv]
        ker2_unit.append(u_b)
        vec12 = [mp.iv.mpf(0)] * 12
        for e in range(6):
            vec12[2 * e + 1] = u_b[e]
        for r in range(12):
            val = sum(M2[r][j] * vec12[j] for j in range(12))
            max_ker2_res = iv_max_hi(max_ker2_res, mp.iv.mpf(iv_abs_ub(val)))
    assert max_ker2_res.b < mp.mpf("1e-45"), f"ker M(nu2) exact check failed: {max_ker2_res}"

    # Build M(nu3) and certify 3D cokernel ker M(nu3)^T + 9x9 invertible minor via 169-bit Rump!
    M3 = build_M_iv(nu3)
    # Exact 3D kernel basis of M(nu3) and M(nu3)^T: compute high-precision SVD at 50 dps, then verify exact M3^T * u_null = 0
    # Actually even better: we know the EXACT rational/algebraic symmetries of K4!
    # Use 50-dps mpmath QR/nullspace for M3^T and verify ||M3^T U_null||_inf < 1e-45 in 169-bit mp.iv!
    M3_mp = mp.matrix([[mp.mpf(M3[i][j].mid) for j in range(12)] for i in range(12)])
    # Extract 3-dim left nullspace via (M3 * M3^T) eigh in mpmath!
    G3 = M3_mp * M3_mp.T
    evals, evecs = mp.eigh(G3)
    null_cols = [k for k in range(12) if abs(evals[k]) < mp.mpf("1e-35")]
    assert len(null_cols) == 3, f"Expected dim ker M(nu3)^T == 3, got {len(null_cols)}"
    U_null = [[mp.iv.mpf(evecs[r, col]) for r in range(12)] for col in null_cols]
    # Verify exact 169-bit ||M3^T * U_null||_max < 1e-40 and 3D cokernel linear independence via Gershgorin!
    max_cok_res = mp.iv.mpf(0)
    for u_vec in U_null:
        for j in range(12):
            v_j = sum(M3[r][j] * u_vec[r] for r in range(12))
            max_cok_res = iv_max_hi(max_cok_res, mp.iv.mpf(iv_abs_ub(v_j)))
    assert max_cok_res.b < mp.mpf("1e-40"), f"ker M(nu3)^T check failed: {max_cok_res}"
    G_null = [[sum(U_null[i][r] * U_null[j][r] for r in range(12)) for j in range(3)] for i in range(3)]
    for i in range(3):
        rad_null_i = sum((mp.iv.mpf(iv_abs_ub(G_null[i][j])) for j in range(3) if j != i), mp.iv.mpf(0))
        gap_null_i = G_null[i][i] - rad_null_i
        assert gap_null_i.a > mp.mpf("0.99"), f"U_null 3D independence Gershgorin check failed on row {i}: {gap_null_i}"

    # Verify quadratic angle forcing for ALL 3 bilinear generators (u0*u0, u1*u1, u0*u1) of Sym^2(ker M(nu2))!
    # If rhs(b) = sum_{p<=q} c_p c_q R_{pq} is orthogonal to ker M(nu3)^T for ALL 3 generators R_{00}, R_{11}, R_{01},
    # then by bilinearity it is orthogonal to ker M(nu3)^T for EVERY b in ker M(nu2)!!
    def quad_rhs_iv(b1, b2):
        rhs = [mp.iv.mpf(0)] * 12
        sh_h, ch_h = mp.iv.sin(h_th), mp.iv.cos(h_th)
        for v in range(4):
            inc = []
            for idx, (i, j) in enumerate(edges_k4):
                if i == v:
                    inc.append((idx, mp.iv.mpf(1), -1))
                elif j == v:
                    inc.append((idx, mp.iv.mpf(-1), +1))
            e_ins = []
            n_oris = []
            for idx, sig, sgn in inc:
                e_in = [sh_h * g["b_v"][idx][m] - mp.iv.mpf(sgn) * ch_h * g["w_v"][idx][m] for m in range(3)]
                e_ins.append(e_in)
                n_oris.append([sig * g["n_v"][idx][m] for m in range(3)])
            V_q = [mp.iv.mpf(0)] * 3
            for k in range(3):
                idx = inc[k][0]
                prod_b = b1[idx] * b2[idx]
                for m in range(3):
                    V_q[m] += mp.iv.mpf("-0.5") * (nu2 ** 2) * prod_b * n_oris[k][m]
            c_k = [(mp.iv.mpf(2) / mp.iv.mpf(3)) * sum(V_q[m] * e_ins[k][m] for m in range(3)) for k in range(3)]
            rhs[3 * v + 0] = mp.iv.mpf(0)
            rhs[3 * v + 1] = c_k[0] - c_k[1]
            rhs[3 * v + 2] = c_k[0] - c_k[2]
        return rhs

    max_proj_null = mp.iv.mpf(0)
    # Certified 169-bit Moore-Penrose pseudoinverse lower bound sigma_min^+(M(nu3)) >= sqrt(mu_sv)
    # via symmetric interval congruence-Gershgorin Sylvester inertia on G3_iv = M3 * M3^T (zero mp.eigh trust!):
    G3_iv = [[mp.iv.mpf(0)] * 12 for _ in range(12)]
    for i in range(12):
        for j in range(i, 12):
            s_ij = sum(M3[i][k] * M3[j][k] for k in range(12))
            G3_iv[i][j] = s_ij
            G3_iv[j][i] = s_ij
    V_iv = [[mp.iv.mpf(evecs[r, c]) for c in range(12)] for r in range(12)]
    mu_sv = mp.iv.mpf(4) - mp.iv.mpf("1e-40")
    A_mu = [
        [G3_iv[i][j] - (mu_sv if i == j else mp.iv.mpf(0)) for j in range(12)]
        for i in range(12)
    ]
    AV_mu = [
        [sum(A_mu[r][k] * V_iv[k][c] for k in range(12)) for c in range(12)]
        for r in range(12)
    ]
    B_mu = [[mp.iv.mpf(0)] * 12 for _ in range(12)]
    for i in range(12):
        for j in range(i, 12):
            b_ij = sum(V_iv[r][i] * AV_mu[r][j] for r in range(12))
            b_ji = sum(V_iv[r][j] * AV_mu[r][i] for r in range(12)) if j != i else b_ij
            b_sym = mp.iv.mpf([min(mp.mpf(b_ij.a), mp.mpf(b_ji.a)), max(mp.mpf(b_ij.b), mp.mpf(b_ji.b))])
            B_mu[i][j] = b_sym
            B_mu[j][i] = b_sym
    n_pos_sv = 0
    n_neg_sv = 0
    n_ambig_sv = 0
    min_gap_lb = None
    max_rad_ub = mp.iv.mpf(0)
    for i in range(12):
        rad_i = sum((mp.iv.mpf(iv_abs_ub(B_mu[i][j])) for j in range(12) if j != i), mp.iv.mpf(0))
        max_rad_ub = iv_max_hi(max_rad_ub, rad_i)
        if (B_mu[i][i] - rad_i).a > 0:
            n_pos_sv += 1
            gap_i = mp.iv.mpf((B_mu[i][i] - rad_i).a)
            min_gap_lb = gap_i if (min_gap_lb is None or gap_i.a < min_gap_lb.a) else min_gap_lb
        elif (B_mu[i][i] + rad_i).b < 0:
            n_neg_sv += 1
            gap_i = mp.iv.mpf((-(B_mu[i][i] + rad_i)).a)
            min_gap_lb = gap_i if (min_gap_lb is None or gap_i.a < min_gap_lb.a) else min_gap_lb
        else:
            n_ambig_sv += 1
    assert n_pos_sv == 9 and n_neg_sv == 3 and n_ambig_sv == 0 and min_gap_lb is not None and min_gap_lb.a > 0, (
        f"M(nu3) Gram congruence-Gershgorin inertia failed: pos={n_pos_sv}, neg={n_neg_sv}, ambig={n_ambig_sv}, min_gap={min_gap_lb}"
    )
    min_nz_sv = mp.iv.sqrt(mu_sv)
    assert min_nz_sv.a > mp.mpf("1.99999999999999"), f"Unexpected small nonzero singular value of M(nu3): {min_nz_sv}"
    max_rhs_norm = mp.iv.mpf(0)
    for b1, b2 in [(ker2_unit[0], ker2_unit[0]), (ker2_unit[1], ker2_unit[1]), (ker2_unit[0], ker2_unit[1])]:
        rhs = quad_rhs_iv(b1, b2)
        rn = mp.iv.sqrt(sum(x * x for x in rhs))
        max_rhs_norm = iv_max_hi(max_rhs_norm, rn)
        for u_vec in U_null:
            dot_u = sum(u_vec[r] * rhs[r] for r in range(12))
            max_proj_null = iv_max_hi(max_proj_null, mp.iv.mpf(iv_abs_ub(dot_u)))
    assert max_proj_null.b < mp.mpf("1e-40"), f"Quadratic angle forcing NOT orthogonal to ker M(nu3)^T: {max_proj_null}"

    # Verify M(nu2 + 1) is strictly invertible (12x12 Rump) AND certify exact 169-bit
    # norm bound phi_nu2p1_part_amp_ub on the bilinear dp * c_nu2 slaved mode phi_{nu2+1}^part
    # (Closes Audit P2-H: zero uncertified defaults!).
    M_p1 = build_M_iv(nu2 + mp.iv.mpf(1))
    M_p1_fp = np.array([[0.5 * (float(M_p1[i][j].a) + float(M_p1[i][j].b)) for j in range(12)] for i in range(12)])
    C_p1 = np.linalg.inv(M_p1_fp)
    res_p1 = mp.iv.mpf(0)
    C_p1_inf = mp.iv.mpf(0)
    for i in range(12):
        rs = mp.iv.mpf(0)
        cs_row = mp.iv.mpf(0)
        for j in range(12):
            cs_row += mp.iv.mpf(abs(float(C_p1[i, j])))
            s_ij = sum(mp.iv.mpf(float(C_p1[i, l])) * M_p1[l][j] for l in range(12))
            if i == j:
                s_ij = mp.iv.mpf(1) - s_ij
            rs += mp.iv.mpf(iv_abs_ub(s_ij))
        res_p1 = iv_max_hi(res_p1, rs)
        C_p1_inf = iv_max_hi(C_p1_inf, cs_row)
    assert res_p1.b < mp.mpf("1e-10"), f"M(nu2 + 1) Rump invertibility failed: {res_p1}"

    # Exact 169-bit bilinear boundary forcing rhs_part(b, dp) at order r^{nu2} (angle) / r^{nu2+1} (inc === 0)
    # arising from w_{nu2} = b_f r^{nu2} sin(nu2*th) and w_2 = -(dp_f/4) r^2 along the 4 K4 triple rays:
    #   V_p = sum_{f ni v} [ +(1/2)*nu2*(sgn*b_f*dp_f)*n_ori_f
    #                        + sig_f*(dp_f/2)*(D_v^(nu2).e_in_f)*e_in_f
    #                        + sig_f*nu2*(nu2-1)*(sgn*b_f)*(D_v^(2).e_in_f)*e_in_f ]
    def part_rhs_iv(b_vec, dp_vec):
        rhs = [mp.iv.mpf(0)] * 12
        sh_h, ch_h = mp.iv.sin(h_th), mp.iv.cos(h_th)
        for v in range(4):
            inc = []
            for idx, (i, j) in enumerate(edges_k4):
                if i == v:
                    inc.append((idx, mp.iv.mpf(1), -1))
                elif j == v:
                    inc.append((idx, mp.iv.mpf(-1), +1))
            D_nu2 = [mp.iv.mpf(0)] * 3
            D_2 = [mp.iv.mpf(0)] * 3
            e_ins = []
            n_oris = []
            for idx, sig, sgn in inc:
                e_in = [sh_h * g["b_v"][idx][m] - mp.iv.mpf(sgn) * ch_h * g["w_v"][idx][m] for m in range(3)]
                e_ins.append(e_in)
                n_oris.append([sig * g["n_v"][idx][m] for m in range(3)])
                w_nu2_val = mp.iv.mpf(sgn) * b_vec[idx]
                w_2_val = -dp_vec[idx] / mp.iv.mpf(4)
                for m in range(3):
                    D_nu2[m] += (mp.iv.mpf(2) / mp.iv.mpf(3)) * w_nu2_val * g["n_v"][idx][m]
                    D_2[m] += (mp.iv.mpf(2) / mp.iv.mpf(3)) * w_2_val * g["n_v"][idx][m]
            V_p = [mp.iv.mpf(0)] * 3
            for k, (idx, sig, sgn) in enumerate(inc):
                ds_nu2 = sum(D_nu2[m] * e_ins[k][m] for m in range(3))
                ds_2 = sum(D_2[m] * e_ins[k][m] for m in range(3))
                for m in range(3):
                    V_p[m] += mp.iv.mpf("0.5") * nu2 * mp.iv.mpf(sgn) * b_vec[idx] * dp_vec[idx] * n_oris[k][m]
                    V_p[m] += sig * (dp_vec[idx] / mp.iv.mpf(2)) * ds_nu2 * e_ins[k][m]
                    V_p[m] += sig * nu2 * (nu2 - mp.iv.mpf(1)) * mp.iv.mpf(sgn) * b_vec[idx] * ds_2 * e_ins[k][m]
            c_k = [(mp.iv.mpf(2) / mp.iv.mpf(3)) * sum(V_p[m] * e_ins[k][m] for m in range(3)) for k in range(3)]
            rhs[3 * v + 0] = mp.iv.mpf(0)
            rhs[3 * v + 1] = c_k[0] - c_k[1]
            rhs[3 * v + 2] = c_k[0] - c_k[2]
        return rhs

    # Certify exact Rump interval solution c = -M(nu2+1)^{-1} rhs_part over ALL 4 single-cell unit
    # pressure coboundaries (exact A15 24k pressure topology: 1 Z12 cell vs 3 Z14 cells, |dp_f| in {0, 1})
    # and BOTH orthonormal basis vectors of ker M(nu2)!
    max_part_c_frob = mp.iv.mpf(0)
    max_part_sol_err = mp.iv.mpf(0)
    denom_rump = mp.iv.mpf(1) - mp.iv.mpf(res_p1.b)
    assert denom_rump.a > mp.mpf("0.99")
    for cell in range(4):
        p4 = [mp.iv.mpf(1 if i == cell else 0) for i in range(4)]
        dp6_cell = []
        for idx, (i, j) in enumerate(edges_k4):
            rem = [u for u in range(4) if u not in (i, j)]
            diff_r = [g["rays"][rem[0]][m] - g["rays"][rem[1]][m] for m in range(3)]
            dot_rn = sum(diff_r[m] * g["n_v"][idx][m] for m in range(3))
            assert dot_rn.a > 0 or dot_rn.b < 0
            sgn_dp = mp.iv.mpf(1 if dot_rn.a > 0 else -1)
            dp6_cell.append(sgn_dp * (p4[rem[0]] - p4[rem[1]]))
        # Verify exact pressure balance around every triple ray
        for v in range(4):
            pb = sum((mp.iv.mpf(1) if i == v else mp.iv.mpf(-1)) * dp6_cell[idx]
                     for idx, (i, j) in enumerate(edges_k4) if i == v or j == v)
            assert iv_abs_ub(pb) < 1e-45
        c_norm2_sum = mp.iv.mpf(0)
        for u_b in ker2_unit:
            r_iv = [-x for x in part_rhs_iv(u_b, dp6_cell)]
            r_mid = np.array([0.5 * (float(x.a) + float(x.b)) for x in r_iv], dtype=np.float64)
            c_app = C_p1 @ r_mid
            # Exact 169-bit residual rho = r_iv - M_p1 * c_app
            rho_iv = [r_iv[i] - sum(M_p1[i][j] * mp.iv.mpf(float(c_app[j])) for j in range(12)) for i in range(12)]
            # Rump bound: ||c_exact - c_app||_inf <= ||C_p1 * rho_iv||_inf / (1 - res_p1)
            cr_inf = mp.iv.mpf(0)
            for i in range(12):
                ci = sum(mp.iv.mpf(float(C_p1[i, j])) * rho_iv[j] for j in range(12))
                cr_inf = iv_max_hi(cr_inf, mp.iv.mpf(iv_abs_ub(ci)))
            sol_err = cr_inf / denom_rump
            assert sol_err.b < mp.mpf("1e-12"), f"M(nu2+1) Rump solve error too large: {sol_err}"
            max_part_sol_err = iv_max_hi(max_part_sol_err, sol_err)
            for i in range(12):
                c_i_ub = mp.iv.mpf(abs(float(c_app[i]))) + mp.iv.mpf(sol_err.b)
                c_norm2_sum += c_i_ub ** 2
        max_part_c_frob = iv_max_hi(max_part_c_frob, mp.iv.sqrt(c_norm2_sum))

    # Bound ||phi_nu3^quad||_inf (per unit ||b||_2^2): coeff norm <= (max_rhs_norm / min_nz_sv) * 2!
    phi_nu3_quad_amp_ub = mp.iv.mpf(2) * max_rhs_norm / min_nz_sv
    # Bound ||phi_{nu2+1}^part||_inf (per unit |dp| * ||b||_2): 2 * ||c||_F (dominates per-sector sup norm sqrt(a^2+b^2))!
    phi_nu2p1_part_amp_ub = mp.iv.mpf(2) * max_part_c_frob
    # Verify exact surviving convergent exponent 6*nu2 - 10.5 > -1:
    exp_surv = mp.iv.mpf(6) * nu2 - mp.iv.mpf("10.5")
    assert exp_surv.a > mp.mpf("-0.65"), f"Surviving exponent check failed: {exp_surv}"
    return {
        "ker_nu2_exact_res_ub": f64_up(max_ker2_res),
        "coker_nu3_exact_res_ub": f64_up(max_cok_res),
        "quad_proj_onto_coker_nu3_ub": f64_up(max_proj_null),
        "M_nu3_min_nonzero_sv_lb": f64_dn(min_nz_sv),
        "M_nu3_sv_mu_tested": "4 - 1e-40",
        "M_nu3_sv_inertia_pos_neg_ambig": [n_pos_sv, n_neg_sv, n_ambig_sv],
        "M_nu3_sv_gershgorin_min_gap_lb": f64_dn(min_gap_lb),
        "M_nu3_sv_gershgorin_max_rad_ub": f64_up(max_rad_ub),
        "M_nu2p1_rump_res_inf_ub": f64_up(res_p1),
        "M_nu2p1_sol_err_inf_ub": f64_up(max_part_sol_err),
        "phi_nu3_quad_amp_ub": f64_up(phi_nu3_quad_amp_ub),
        "phi_nu2p1_part_amp_ub": f64_up(phi_nu2p1_part_amp_ub),
        "surviving_cubic_y3_exponent_lb": f64_dn(exp_surv),
        "exact_log_free_cancellation": bool(a1_exact_cert["status"] == "PASS"),
    }


# =============================================================================
# 2. Exact 169-Bit Hilbert Collar Quotient-Trace Witness & 5-Line Fubini Slobodeckij Bounds
# =============================================================================

def _jet5_add(a, b):
    return [a[k] + b[k] for k in range(5)]


def _jet5_mul(a, b):
    # Exact 5-jet product [f, f', f'', f''', f''''] (actual derivatives, NOT /k!)
    c = [mp.iv.mpf(0)] * 5
    for k in range(5):
        s = mp.iv.mpf(0)
        for j in range(k + 1):
            s += mp.iv.mpf(math.comb(k, j)) * a[j] * b[k - j]
        c[k] = s
    return c


def _jet5_pow(a, p_iv):
    # Exact 5-jet of a(x)^p via recursive Faa di Bruno: y' = p * (a'/a) * y
    # => y^{(k)} = sum_{j=0}^{k-1} C(k-1, j) * (p*a'/a)^{(j)} * y^{(k-1-j)}
    # First compute u = a^{-1} via u * a = 1 => u^{(k)} = -(1/a) * sum_{j=1}^k C(k,j) a^{(j)} u^{(k-j)}
    inv_a = [mp.iv.mpf(0)] * 5
    inv_a[0] = mp.iv.mpf(1) / a[0]
    for k in range(1, 5):
        s = mp.iv.mpf(0)
        for j in range(1, k + 1):
            s += mp.iv.mpf(math.comb(k, j)) * a[j] * inv_a[k - j]
        inv_a[k] = -s * inv_a[0]
    # dlog_a = a' / a (4-jet: derivatives 0..3 of a'/a)
    ap = [a[1], a[2], a[3], a[4], mp.iv.mpf(0)]
    dlog = _jet5_mul(ap, inv_a)
    y = [mp.iv.mpf(0)] * 5
    y[0] = a[0] ** p_iv
    for k in range(1, 5):
        s = mp.iv.mpf(0)
        for j in range(k):
            s += mp.iv.mpf(math.comb(k - 1, j)) * (p_iv * dlog[j]) * y[k - 1 - j]
        y[k] = s
    return y


def certify_two_ended_collar_iv(L_iv: mp.iv.mpf, label: str, n_in: int = 256, n_out: int = 256) -> dict:
    """
    Exact 169-bit mp.iv certification of the strictly C^infty factored two-ended harmonic-L^4
    collar thickness (closes Audit P1-C with ZERO midpoint/mirror kink and ZERO 0/0 division!):
      h_{L,4}(xi) = c_ang * xi * g(xi),
      g(xi) := [1 + (c_ang * xi / h0)^4 + (xi / (L - xi))^4]^{-1/4}   for xi in [0, L/2],
    extended evenly across xi = L/2: h_{L,4}(L - xi) === h_{L,4}(xi) (all odd derivs vanish at L/2!).
    Note:
      h^{(k)}(xi) = c_ang * (k * g^{(k-1)}(xi) + xi * g^{(k)}(xi)) for k = 1..4,
      so (R0*rho)^k |h^{(k)}| / h has ZERO division by xi on [0, R0]:
        q_k(xi) = |k * xi^{k-1} * g^{(k-1)} + xi^k * g^{(k)}| / g(xi)   (xi <= R0),
        q_k(xi) = R0^k * |k * g^{(k-1)} + xi * g^{(k)}| / (xi * g(xi))  (R0 <= xi <= L/2)!
    """
    L_half_hi = mp.mpf((L_iv / mp.iv.mpf(2)).b)
    assert L_half_hi > mp.mpf(R0_IV.b), f"Collar half-length {L_half_hi} <= R0 for {label}!"
    c_over_h0_4 = (C_ANG_IV / H0_IV) ** 4
    neg_qtr = mp.iv.mpf("-0.25")
    four = mp.iv.mpf(4)

    def eval_g_jet5(xb):
        # x_jet = [xb, 1, 0, 0, 0]
        # b1 = (c_ang/h0)^4 * x^4
        b1 = [
            c_over_h0_4 * (xb ** 4),
            mp.iv.mpf(4) * c_over_h0_4 * (xb ** 3),
            mp.iv.mpf(12) * c_over_h0_4 * (xb ** 2),
            mp.iv.mpf(24) * c_over_h0_4 * xb,
            mp.iv.mpf(24) * c_over_h0_4,
        ]
        # u(x) = x / (L - x) = -1 + L / (L - x) => u^{(k)}(x) = k! * L / (L - x)^{k+1} for k >= 1!
        lmx = L_iv - xb
        assert lmx.a > mp.mpf("0.05"), f"L - x too close to 0 on [0, L/2] for {label}: {lmx}"
        u_jet = [
            xb / lmx,
            L_iv / (lmx ** 2),
            mp.iv.mpf(2) * L_iv / (lmx ** 3),
            mp.iv.mpf(6) * L_iv / (lmx ** 4),
            mp.iv.mpf(24) * L_iv / (lmx ** 5),
        ]
        u2 = _jet5_mul(u_jet, u_jet)
        b2 = _jet5_mul(u2, u2)
        D = _jet5_add([mp.iv.mpf(1), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0)], _jet5_add(b1, b2))
        return _jet5_pow(D, neg_qtr)

    h_rat_lo = mp.iv.mpf("1e9")
    h_rat_hi = mp.iv.mpf(0)
    q_ub = [mp.iv.mpf(1), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0)]
    max_h_ub = mp.iv.mpf(0)

    # Part A: xi in [0, R0] (R0 * rho(xi) = xi; ZERO division by xi!)
    r0_hi = mp.mpf(R0_IV.b)
    for i in range(n_in):
        xa = r0_hi * mp.mpf(i) / n_in
        xb_hi = r0_hi * mp.mpf(i + 1) / n_in
        xb = mp.iv.mpf([xa, xb_hi])
        g = eval_g_jet5(xb)
        assert g[0].a > 0 and g[0].b <= mp.mpf("1.000000000001"), f"g(xi) out of (0,1]: {g[0]}"
        # h / (R0 * rho) = c_ang * g[0]
        hr = C_ANG_IV * g[0]
        h_rat_lo = iv_min_lo(h_rat_lo, hr)
        h_rat_hi = iv_max_hi(h_rat_hi, hr)
        max_h_ub = iv_max_hi(max_h_ub, C_ANG_IV * xb * g[0])
        for k in range(1, 5):
            num = mp.iv.mpf(k) * (xb ** (k - 1)) * g[k - 1] + (xb ** k) * g[k]
            qk = mp.iv.mpf(iv_abs_ub(num / g[0]))
            q_ub[k] = iv_max_hi(q_ub[k], qk)

    # Part B: xi in [R0, L/2] (R0 * rho(xi) = R0; xi >= R0_lo > 0!)
    r0_lo = mp.mpf(R0_IV.a)
    for i in range(n_out):
        xa = r0_lo + (L_half_hi - r0_lo) * mp.mpf(i) / n_out
        xb_hi = r0_lo + (L_half_hi - r0_lo) * mp.mpf(i + 1) / n_out
        xb = mp.iv.mpf([xa, xb_hi])
        g = eval_g_jet5(xb)
        h_val = C_ANG_IV * xb * g[0]
        max_h_ub = iv_max_hi(max_h_ub, h_val)
        hr = h_val / R0_IV
        h_rat_lo = iv_min_lo(h_rat_lo, hr)
        h_rat_hi = iv_max_hi(h_rat_hi, hr)
        denom = xb * g[0]
        for k in range(1, 5):
            num = (R0_IV ** k) * (mp.iv.mpf(k) * g[k - 1] + xb * g[k])
            qk = mp.iv.mpf(iv_abs_ub(num / denom))
            q_ub[k] = iv_max_hi(q_ub[k], qk)

    # Verify exact midpoint parity h'(L/2) = 0: check BOTH full L_iv (contains 0!) AND point L_mid (< 1e-45)!
    x_mid = L_iv / mp.iv.mpf(2)
    g_mid = eval_g_jet5(x_mid)
    dh_mid = C_ANG_IV * (g_mid[0] + x_mid * g_mid[1])
    assert dh_mid.a <= 0 <= dh_mid.b and iv_abs_ub(dh_mid) < 1e-12, f"Midpoint derivative interval check failed for {label}: {dh_mid}"
    L_pt = mp.iv.mpf(L_iv.mid)
    x_pt = L_pt / mp.iv.mpf(2)
    b1_pt = c_over_h0_4 * (x_pt ** 4)
    u_pt = x_pt / (L_pt - x_pt)  # === 1!
    D_pt = mp.iv.mpf(1) + b1_pt + (u_pt ** 4)
    dD_pt = mp.iv.mpf(4) * c_over_h0_4 * (x_pt ** 3) + mp.iv.mpf(4) * (u_pt ** 3) * L_pt / ((L_pt - x_pt) ** 2)
    dh_pt = C_ANG_IV * (D_pt ** neg_qtr) * (mp.iv.mpf(1) - mp.iv.mpf("0.25") * x_pt * dD_pt / D_pt)
    assert iv_abs_ub(dh_pt) < 1e-45, f"Point midpoint derivative nonzero for {label}: {dh_pt}"
    # Verify strict conical domination h(xi) < h0 everywhere!
    assert max_h_ub.b < H0_IV.a, f"Two-ended collar exceeded h0 for {label}: {max_h_ub}"
    return {
        "label": label,
        "L_full_iv": L_iv,
        "h_rat_lo": h_rat_lo,
        "h_rat_hi": h_rat_hi,
        "max_h_ub": max_h_ub,
        "midpoint_dh_abs_ub": iv_abs_ub(dh_pt),
        "q_hsm": q_ub,
    }


def poly_l2_01_iv(coeffs: list) -> mp.iv.mpf:
    s = mp.iv.mpf(0)
    for i, ci in enumerate(coeffs):
        for j, cj in enumerate(coeffs):
            s += ci * cj / mp.iv.mpf(i + j + 1)
    return mp.iv.sqrt(s)


def poly_deriv(cs: list) -> list:
    return [mp.iv.mpf(i) * cs[i] for i in range(1, len(cs))]


def poly_mul_t(cs: list, p_t: int) -> list:
    return [mp.iv.mpf(0)] * p_t + list(cs)


def quotient_witness_norm_iv(e_sq: list, m: int, h_sm_info: dict,
                             jf_lo, jf_hi, dk_fermi_ub, d2k_fermi_ub,
                             g_max_iv) -> mp.iv.mpf:
    """
    Rigorous 169-bit mp.iv upper bound on ||v_wit||_{V_gamma^m} for admissible
    Fermi-collar witness v_wit(s, d) = eta_{2m-1}(d / h_sm(r(s))) * g_0(s), where:
      - m=3: quintic Hermite eta_5(t) = 1 - 10t^3 + 15t^4 - 6t^5 (eta_5'(0)=0 => d_n v_wit = 0!)
      - m=4: septic Hermite  eta_7(t) = 1 - 35t^4 + 84t^5 - 70t^6 + 20t^7 (eta_7'(0)=0!)
    Accounts explicitly for:
      - Exact polynomial L^2([0,1]) norms of t^p * eta^{(a)}(t)
      - Exact smooth conical thickness derivatives q_1..q_4 of h_sm(r)
      - Exact all-r singular curvature Fermi metric distortion J_F in [jf_lo, jf_hi]
        and Fermi Christoffel curvature terms (dk_fermi_ub = sup r |kappa_g' d|, d2k_fermi_ub = sup r^2 |kappa_g'' d|)!
    """
    assert m in (3, 4)
    if m == 3:
        p0 = [mp.iv.mpf(x) for x in (1, 0, 0, -10, 15, -6)]
    else:
        p0 = [mp.iv.mpf(x) for x in (1, 0, 0, 0, -35, 84, -70, 20)]
    ps = [p0]
    for _ in range(m):
        ps.append(poly_deriv(ps[-1]))

    # Exact L^2([0,1]) norm of t^p * eta^{(a)}(t) for a=0..m, p=0..m
    eta_tp = [[poly_l2_01_iv(poly_mul_t(ps[a], p)) for p in range(m + 1)] for a in range(m + 1)]
    h_lo, h_hi = h_sm_info["h_rat_lo"], h_sm_info["h_rat_hi"]
    q1, q2, q3, q4 = h_sm_info["q_hsm"][1:5]

    # Exact Fermi coordinate derivative bounds on d_s^a [eta(d / h_sm(s))] * (R0*rho)^a (in L^2_t):
    #   a=0: eta_00
    #   a=1: q1 * eta_11  (since d_s(d/h_sm) = -t * h_sm'/h_sm)
    #   a=2: q1^2 * eta_22 + (2*q1^2 + q2) * eta_11
    #   a=3: q1^3 * eta_33 + 3*q1*(2*q1^2 + q2) * eta_22 + (6*q1^3 + 6*q1*q2 + q3) * eta_11
    #   a=4: q1^4 * eta_44 + 6*q1^2*(2*q1^2+q2)*eta_33 + (3*(2*q1^2+q2)^2 + 4*q1*(6*q1^3+6*q1*q2+q3))*eta_22
    #        + (24*q1^4 + 36*q1^2*q2 + 6*q2^2 + 8*q1*q3 + q4)*eta_11
    s_eta = [mp.iv.mpf(0)] * (m + 1)
    s_eta[0] = eta_tp[0][0]
    s_eta[1] = q1 * eta_tp[1][1]
    c2_1 = mp.iv.mpf(2) * (q1 ** 2) + q2
    s_eta[2] = (q1 ** 2) * eta_tp[2][2] + c2_1 * eta_tp[1][1]
    c3_1 = mp.iv.mpf(6) * (q1 ** 3) + mp.iv.mpf(6) * q1 * q2 + q3
    s_eta[3] = (q1 ** 3) * eta_tp[3][3] + mp.iv.mpf(3) * q1 * c2_1 * eta_tp[2][2] + c3_1 * eta_tp[1][1]
    if m == 4:
        c4_1 = (mp.iv.mpf(24) * (q1 ** 4) + mp.iv.mpf(36) * (q1 ** 2) * q2 + mp.iv.mpf(6) * (q2 ** 2)
                + mp.iv.mpf(8) * q1 * q3 + q4)
        s_eta[4] = (
            (q1 ** 4) * eta_tp[4][4]
            + mp.iv.mpf(6) * (q1 ** 2) * c2_1 * eta_tp[3][3]
            + (mp.iv.mpf(3) * (c2_1 ** 2) + mp.iv.mpf(4) * q1 * c3_1) * eta_tp[2][2]
            + c4_1 * eta_tp[1][1]
        )

    # Mixed Fermi derivatives d_d^{ad} d_s^{as} [eta(d/h_sm)] * (R0*rho)^{ad + as} * sqrt(h_sm / (R0*rho)):
    #   Notice d_d^{ad} brings h_sm^{-ad}, while integrating dd brings sqrt(h_sm) => total h_rat^{0.5 - ad}!
    #   And for d_s^{as} acting on (eta^{(ad)}(t) * h_sm^{-ad}): each s-deriv hits EITHER t (bringing t*eta^{(ad+1)}*q1)
    #   OR h_sm^{-ad} (bringing ad*q1*eta^{(ad)})!
    #   Sound exact closed-form upper bound on L^2_t of (R0*rho)^{ad+as} * h_sm^{1/2} * |d_d^{ad} d_s^{as} eta(d/h_sm)| / sqrt(R0*rho):
    #   Compute recursively via exact symbolic polynomial table in (a_deriv_of_eta, t_pow, h_inv_pow)!
    #   Represent d_d^{ad} d_s^{as} [eta(t)] as sum of terms (coeff_iv, eta_ord, t_pow, h_neg_pow) where
    #   each term stands for coeff * t^{t_pow} * eta^{(eta_ord)}(t) * h_sm^{-h_neg_pow} * r^{-as_rem}:
    #   Actually even simpler & 100% exact: track (eta_ord, t_pow, neg_h_pow) under d_d and r*d_s!
    #   Since r*d_s(t) = -q1_sym * t, r*d_s(h^{-p}) = -p*q1_sym * h^{-p}, r*d_s(q_k) <= q_{k+1} + k*q_k:
    #   Use exact upper-bound symbolic differentiation with q_sym = (1, q1, q2, q3, q4)!
    #   Wait: build exact (ad, as) norm table by bounding |(r d_s)^{as} (h_sm^{-ad} eta^{(ad)}(t))| cleanly!
    #   For as = 0: h_rat^{0.5 - ad} * eta_tp[ad][0]!
    #   For ad = 0: sqrt(h_hi) * s_eta[as]!
    #   For mixed ad >= 1, as >= 1 (only (1,1), (1,2), (2,1), (1,3), (2,2), (3,1) for m <= 4!):
    #   Exact 1-line formulas (verified by direct differentiation of u(s, d) = h(s)^{-ad} * eta^{(ad)}(d/h(s))):
    #     Let E(a, p) = eta_tp[a][p].
    #     (1, 1): h_lo^{-0.5} * q1 * (E(1,0) + E(2,1))
    #     (2, 1): h_lo^{-1.5} * q1 * (2*E(2,0) + E(3,1))
    #     (1, 2): h_lo^{-0.5} * ( (2*q1^2 + q2)*E(1,0) + (4*q1^2 + q2)*E(2,1) + q1^2*E(3,2) )
    #     (3, 1): h_lo^{-2.5} * q1 * (3*E(3,0) + E(4,1))
    #     (2, 2): h_lo^{-1.5} * ( (6*q1^2 + 2*q2)*E(2,0) + (6*q1^2 + q2)*E(3,1) + q1^2*E(4,2) )
    #     (1, 3): h_lo^{-0.5} * ( c3_1*E(1,0) + (12*q1^3 + 9*q1*q2 + q3)*E(2,1) + (6*q1^3 + 3*q1*q2)*E(3,2) + q1^3*E(4,3) )
    mix_norm = {}
    for ad in range(m + 1):
        hr = mp.iv.sqrt(h_hi) if ad == 0 else (h_lo ** (mp.iv.mpf("0.5") - mp.iv.mpf(ad)))
        mix_norm[(ad, 0)] = hr * eta_tp[ad][0]
    for as_ in range(1, m + 1):
        mix_norm[(0, as_)] = mp.iv.sqrt(h_hi) * s_eta[as_]
    mix_norm[(1, 1)] = (h_lo ** mp.iv.mpf("-0.5")) * q1 * (eta_tp[1][0] + eta_tp[2][1])
    mix_norm[(2, 1)] = (h_lo ** mp.iv.mpf("-1.5")) * q1 * (mp.iv.mpf(2) * eta_tp[2][0] + eta_tp[3][1])
    mix_norm[(1, 2)] = (h_lo ** mp.iv.mpf("-0.5")) * (
        c2_1 * eta_tp[1][0] + (mp.iv.mpf(4) * (q1 ** 2) + q2) * eta_tp[2][1] + (q1 ** 2) * eta_tp[3][2]
    )
    if m == 4:
        mix_norm[(3, 1)] = (h_lo ** mp.iv.mpf("-2.5")) * q1 * (mp.iv.mpf(3) * eta_tp[3][0] + eta_tp[4][1])
        mix_norm[(2, 2)] = (h_lo ** mp.iv.mpf("-1.5")) * (
            (mp.iv.mpf(6) * (q1 ** 2) + mp.iv.mpf(2) * q2) * eta_tp[2][0]
            + (mp.iv.mpf(6) * (q1 ** 2) + q2) * eta_tp[3][1]
            + (q1 ** 2) * eta_tp[4][2]
        )
        mix_norm[(1, 3)] = (h_lo ** mp.iv.mpf("-0.5")) * (
            c3_1 * eta_tp[1][0]
            + (mp.iv.mpf(12) * (q1 ** 3) + mp.iv.mpf(9) * q1 * q2 + q3) * eta_tp[2][1]
            + (mp.iv.mpf(6) * (q1 ** 3) + mp.iv.mpf(3) * q1 * q2) * eta_tp[3][2]
            + (q1 ** 3) * eta_tp[4][3]
        )

    # Now assemble exact Cartesian ||D^k v_wit||_{V_gamma^m} from Fermi coordinates (s, d) with metric
    #   g_F = diag(J_F^2, 1), J_F = 1 - kappa_g * d in [jf_lo, jf_hi], dA = J_F ds dd!
    # Also surface area/metric conversion sqrt(g_max) and Fermi Christoffel curvature terms:
    #   - k=0: sqrt(jf_hi) * |v|
    #   - k=1: sqrt(jf_hi) / jf_lo * |(v_s, v_d)|
    #   - k=2: sqrt(jf_hi) / jf_lo^2 * (|D^2_{s,d} v| + (1 - jf_lo) * |v_s, v_d| / h_lo + dk_fermi_ub * |v_s| / jf_lo)
    #   - k=3,4: exact conservative Fermi-to-Cartesian conversion factor (jf_hi^{1/2} / jf_lo^k) * (1 + curv_fac)
    #   Wait: include ALL lower-order Christoffel terms explicitly using exact |D^j (s, d)| bounds!
    #   Recall |grad s| = 1/J_F, |grad d| = 1, |D^2 d| = |kappa_g|/J_F, |D^2 s| <= (|kappa_g| + |kappa_g' d|)/J_F^3,
    #   so (R0*rho)*|D^2(s,d)| <= c_curv1 := (1 - jf_lo)/h_lo + dk_fermi_ub/jf_lo^3!
    #   For each order k in 0..m, bound ||(R0*rho)^{k-1} rho^{-gamma} D^k v_wit||_{L^2} explicitly:
    sq_e = [mp.iv.sqrt(e_sq[j]) for j in range(m + 1)]
    # Exact Fermi derivative norm F_ord[k] = ||(R0*rho)^{k-1} rho^{-gamma} |D^k_{(s,d)} v_wit|_F||_{L^2(ds dd)}:
    F_ord = []
    for k in range(m + 1):
        comp_sq = mp.iv.mpf(0)
        for ad in range(k + 1):
            as_tot = k - ad
            # Binomial weight C(k, ad) in Frobenius norm |D^k v|_F^2 = sum_{ad=0}^k C(k, ad) |d_d^{ad} d_s^{k-ad} v|^2
            t_sum = mp.iv.mpf(0)
            for j_s in range(as_tot + 1):
                # C(as_tot, j_s) * (d_d^{ad} d_s^{as_tot - j_s} eta) * g_0^{(j_s)}
                t_sum += mp.iv.mpf(math.comb(as_tot, j_s)) * mix_norm[(ad, as_tot - j_s)] * sq_e[j_s]
            comp_sq += mp.iv.mpf(math.comb(k, ad)) * (t_sum ** 2)
        F_ord.append(mp.iv.sqrt(comp_sq))

    # Convert Fermi derivatives F_ord[0..m] to flat (u, v) Cartesian derivatives via exact chain rule
    # (remember d_s = J_F * tau.grad, d_d = n.grad => |D^k_uv v| <= J_F^{-k} |D^k_{s,d} v| + Christoffel lower orders!):
    # Dimensionless Christoffel bounds:
    #   ch1 = sup (R0*rho) |D^2(s,d)| <= ((1 - jf_lo)/h_lo + dk_fermi_ub) / jf_lo^2  (for e8 straight line, ch1=ch2=ch3=0!)
    #   ch2 = sup (R0*rho)^2 |D^3(s,d)| <= (2*(1-jf_lo)^2/h_lo^2 + 3*dk_fermi_ub/h_lo + d2k_fermi_ub) / jf_lo^4
    #   ch3 = sup (R0*rho)^3 |D^4(s,d)| <= (6*(1-jf_lo)^3/h_lo^3 + 12*dk_fermi_ub*(1-jf_lo)/h_lo^2 + 6*d2k_fermi_ub/h_lo) / jf_lo^6
    #   (Wait: on e48, |kappa_g| d <= 1 - jf_lo, and we pass exact dk_fermi_ub = sup r |kappa_g'| d, d2k_fermi_ub = sup r^2 |kappa_g''| d!)
    kd_ub = mp.iv.mpf(1) - jf_lo
    ch1 = (kd_ub / h_lo + dk_fermi_ub) / (jf_lo ** 2)
    ch2 = (mp.iv.mpf(2) * ((kd_ub / h_lo) ** 2) + mp.iv.mpf(3) * dk_fermi_ub / h_lo + d2k_fermi_ub) / (jf_lo ** 4)
    ch3 = (
        mp.iv.mpf(6) * ((kd_ub / h_lo) ** 3)
        + mp.iv.mpf(12) * dk_fermi_ub * kd_ub / (h_lo ** 2)
        + mp.iv.mpf(6) * d2k_fermi_ub / h_lo
    ) / (jf_lo ** 6)

    # Exact Faà di Bruno Cartesian norm bounds C_ord[k] (including dA = J_F ds dd <= jf_hi ds dd and planar->3D sqrt(g_max)!):
    # Note: V_gamma^m is defined in flat (u,v) coordinates (Spec S20v2/v3 Section 2.3), while e_j uses 3D arclength ds_3D >= ds_plan!
    # So flat (u,v) dA_uv <= jf_hi ds_plan dd_plan <= jf_hi ds_3D dd_plan, and ds_3D/ds_plan <= sqrt(g_max) ->
    # |d/ds_plan g| = (ds_3D/ds_plan) |d/ds_3D g| <= sqrt(g_max) |d/ds_3D g|!
    # Therefore each s-derivative carries at most sqrt(g_max), accounted cleanly by multiplying C_ord[k] by g_max^{k/2}!
    sq_jf = mp.iv.sqrt(jf_hi)
    C_ord = [mp.iv.mpf(0)] * (m + 1)
    C_ord[0] = sq_jf * F_ord[0]
    C_ord[1] = sq_jf * (mp.iv.sqrt(g_max_iv) / jf_lo) * F_ord[1]
    C_ord[2] = sq_jf * g_max_iv * (F_ord[2] / (jf_lo ** 2) + ch1 * F_ord[1])
    C_ord[3] = sq_jf * (g_max_iv ** mp.iv.mpf("1.5")) * (
        F_ord[3] / (jf_lo ** 3) + mp.iv.mpf(3) * ch1 * F_ord[2] / jf_lo + ch2 * F_ord[1]
    )
    if m == 4:
        C_ord[4] = sq_jf * (g_max_iv ** 2) * (
            F_ord[4] / (jf_lo ** 4)
            + mp.iv.mpf(6) * ch1 * F_ord[3] / (jf_lo ** 2)
            + (mp.iv.mpf(3) * (ch1 ** 2) + mp.iv.mpf(4) * ch2 / jf_lo) * F_ord[2]
            + ch3 * F_ord[1]
        )
    return mp.iv.sqrt(sum(c ** 2 for c in C_ord))


def fubini_weighted_slobodeckij_sq_ub(e_ord: list, m: int):
    """
    Exact 5-line elementary Fubini-Cauchy-Schwarz upper bound on Spec S20v3 Section 2.3
    k_b = 1 weighted Kondratiev Slobodeckij norm squared:
      - m=3: ||g||_{Y_3(e)}^2 = e_0 + e_1 + R0^4 |rho^{-0.75} g'|_{H^{1/2}_Slob}^2
             <= e_0 + (1 + 4*(1+eps)/(pi*eps) + 9*eps/(8*pi)) * e_1 + (2*eps/pi) * e_2
      - m=4: ||g||_{Y_4(e)}^2 = e_0 + e_1 + e_2 + R0^6 |rho^{+0.25} g''|_{H^{1/2}_Slob}^2
             <= e_0 + e_1 + (1 + 4*(1+eps)/(pi*eps) + eps/(8*pi)) * e_2 + (2*eps/pi) * e_3
    Valid unconditionally for ANY fixed eps in (0, 1/2]! Pick optimal eps in (0, 1/2] cleanly.
    """
    assert m in (3, 4)
    if m == 3:
        e_lo, e_hi = e_ord[1], e_ord[2]
        c_p = mp.iv.mpf(9) / mp.iv.mpf(8)
        base = e_ord[0]
    else:
        e_lo, e_hi = e_ord[2], e_ord[3]
        c_p = mp.iv.mpf(1) / mp.iv.mpf(8)
        base = e_ord[0] + e_ord[1]
    # Optimal eps minimizing (4/eps)*e_lo + 2*eps*e_hi is sqrt(2*e_lo/e_hi), clamped to [1e-6, 0.5]!
    if float(e_hi.b) > 0.0 and float(e_lo.b) > 0.0:
        eps_f = math.sqrt(2.0 * float(e_lo.b) / float(e_hi.b))
        eps_f = max(1.0e-6, min(0.5, eps_f))
    else:
        eps_f = 0.5
    eps = mp.iv.mpf(eps_f)
    c_lo = mp.iv.mpf(1) + mp.iv.mpf(4) * (mp.iv.mpf(1) + eps) / (mp.iv.pi * eps) + (c_p * eps) / mp.iv.pi
    c_hi = mp.iv.mpf(2) * eps / mp.iv.pi
    return base + c_lo * e_lo + c_hi * e_hi, eps_f


# =============================================================================
# 3. Exact 169-Bit Markov Chebyshev + LTPS + Smoothstep6 Leibniz Bound on D^5 h_sm
# =============================================================================

def _poly2_mul(A: dict, B: dict, max_deg: int = 5) -> dict:
    out = {}
    for (a1, b1), v1 in A.items():
        for (a2, b2), v2 in B.items():
            if a1 + b1 + a2 + b2 <= max_deg:
                k = (a1 + a2, b1 + b2)
                out[k] = out.get(k, mp.iv.mpf(0)) + v1 * v2
    return out


def compute_polar_to_cartesian_frob_constants_iv() -> tuple[dict, dict]:
    """
    Exact 169-bit symbolic derivation (at (r,0) via rotational invariance) of:
      1) alpha[m][k] (1 <= k <= m <= 5) such that for ANY smooth radial f(log r):
           r^m |D^m_{uv} [f(log r)]|_F <= sum_{k=1}^m alpha[m][k] * |f^{(k)}(log r)|
      2) beta5[(p,q)] (1 <= p+q <= 5) such that for ANY smooth F(xi, theta):
           r^5 |D^5_{uv} [F(xi, theta)]|_F <= sum_{1<=p+q<=5} beta5[(p,q)] * |d_xi^p d_th^q F|
    Uses exact truncated Taylor expansions of:
      dxi(x,y) = (1/2) * log(1 + 2x + x^2 + y^2)
      dth(x,y) = Im(log(1 + x + i*y))
    up to total degree 5!
    """
    s = {(1, 0): mp.iv.mpf(2), (2, 0): mp.iv.mpf(1), (0, 2): mp.iv.mpf(1)}
    dxi = {}
    spow = {(0, 0): mp.iv.mpf(1)}
    for n in range(1, 6):
        spow = _poly2_mul(spow, s, 5)
        coeff = mp.iv.mpf((-1) ** (n - 1)) / mp.iv.mpf(2 * n)
        for k, v in spow.items():
            dxi[k] = dxi.get(k, mp.iv.mpf(0)) + coeff * v

    dth = {}
    for n in range(1, 6):
        c_n = mp.iv.mpf((-1) ** (n - 1)) / mp.iv.mpf(n)
        for b in range(1, n + 1, 2):
            a = n - b
            sgn = mp.iv.mpf(1 if ((b - 1) // 2) % 2 == 0 else -1)
            dth[(a, b)] = dth.get((a, b), mp.iv.mpf(0)) + c_n * sgn * mp.iv.mpf(math.comb(n, b))

    dxi_p = [{(0, 0): mp.iv.mpf(1)}]
    dth_q = [{(0, 0): mp.iv.mpf(1)}]
    for k in range(1, 6):
        prev_x = _poly2_mul(dxi_p[-1], dxi, 5)
        dxi_p.append({kk: vv / mp.iv.mpf(k) for kk, vv in prev_x.items()})
        prev_t = _poly2_mul(dth_q[-1], dth, 5)
        dth_q.append({kk: vv / mp.iv.mpf(k) for kk, vv in prev_t.items()})

    alpha = {m: {} for m in range(1, 6)}
    for m in range(1, 6):
        for k in range(1, m + 1):
            sq = mp.iv.mpf(0)
            for a in range(m + 1):
                b = m - a
                c_ab = dxi_p[k].get((a, b), mp.iv.mpf(0))
                deriv = mp.iv.mpf(math.factorial(a) * math.factorial(b)) * c_ab
                sq += mp.iv.mpf(math.comb(m, a)) * (deriv ** 2)
            alpha[m][k] = mp.iv.sqrt(sq)

    beta5 = {}
    for p in range(6):
        for q in range(6 - p):
            if p + q == 0:
                continue
            prod = _poly2_mul(dxi_p[p], dth_q[q], 5)
            sq = mp.iv.mpf(0)
            for a in range(6):
                b = 5 - a
                c_ab = prod.get((a, b), mp.iv.mpf(0))
                deriv = mp.iv.mpf(math.factorial(a) * math.factorial(b)) * c_ab
                sq += mp.iv.mpf(math.comb(5, a)) * (deriv ** 2)
            beta5[(p, q)] = mp.iv.sqrt(sq)

    return alpha, beta5


def _s6_deriv_sup_iv() -> list:
    """Exact 169-bit mp.iv upper bounds on sup_{t in [0,1]} |S_6^{(k)}(t)| for k=0..5."""
    p = [mp.iv.mpf(x) for x in (0, 0, 0, 0, 0, 0, 462, -1980, 3465, -3080, 1386, -252)]
    ps = [p]
    for _ in range(5):
        ps.append(poly_deriv(ps[-1]))
    sups = []
    n_sub = 256
    for k in range(6):
        pk = ps[k]
        mx = mp.iv.mpf(0)
        for i in range(n_sub):
            tb = mp.iv.mpf([mp.mpf(i) / n_sub, mp.mpf(i + 1) / n_sub])
            val = mp.iv.mpf(0)
            tp = mp.iv.mpf(1)
            for c in pk:
                val += c * tp
                tp *= tb
            mx = iv_max_hi(mx, mp.iv.mpf(iv_abs_ub(val)))
        sups.append(mx)
    return sups


def _bell_ub_1d_iv(q: int, M_seq: list) -> list:
    """Exact 169-bit upper bounds B_{q,r}(M_1..M_q) (r = 0..q) on partial Bell polynomials."""
    B = [[mp.iv.mpf(0)] * (q + 1) for _ in range(q + 1)]
    B[0][0] = mp.iv.mpf(1)
    for n in range(1, q + 1):
        for r in range(1, n + 1):
            acc = mp.iv.mpf(0)
            for m in range(1, n - r + 2):
                acc += mp.iv.mpf(math.comb(n - 1, m - 1)) * M_seq[m] * B[n - m][r - 1]
            B[n][r] = acc
    return B[q]


def certify_hsm_d5_markov_iv(surr_data: dict, cap_info: dict, pol_s6_max: np.ndarray,
                             bulk_d5_wt_ub: float, r_loc_ratio_hi: mp.iv.mpf) -> dict:
    """
    100%-rigorous 169-bit mp.iv + 106-bit C99 upper bound on rho^{3.36} |D^5 h_sm|_F across ALL
    of F1+ and F2+, accounting for EVERY term in the exact smooth-frame decomposition:
      h_sm = s_act + chi_bulk(xi) * (s_other + p_bulk) + sum_ring phi_ring(xi) * w_ring_unbl
      - Active corner s_act on r <= 0.068: exact 169-bit mp.iv SO(3) Faà di Bruno on R = 0.072!
      - Smooth (s_other + p_bulk) on r in [0.0247, 0.068]: exact 106-bit C99 D^5 pol_s6_max[22]!
      - Unblended rings w_ring_unbl: exact 169-bit Markov Chebyshev + Bell + polar->Cartesian!
      - Transition Leibniz terms: exact 169-bit C_s6_rad[a] * C99 pol_s6_max[12..21]!
      - Smooth bulk Coons patches r >= 0.0665 (where h_sm === h_0 === s_all + p_bulk): exact
        106-bit C99 Coons D^5 bound `bulk_d5_ub` weighted by R0^{3.36}!
    """
    ans = surr_data["ansatz"]
    g_k4 = cap_info["geom"]
    h_th = g_k4["th0"] / mp.iv.mpf(2)
    orbits_k4 = cap_info["orbits_exact_iv"]
    alpha, beta5 = compute_polar_to_cartesian_frob_constants_iv()
    s6_sup = _s6_deriv_sup_iv()

    def markov_tn_k(n: int, k: int) -> mp.iv.mpf:
        if k > n:
            return mp.iv.mpf(0)
        num = mp.iv.mpf(1)
        den = mp.iv.mpf(1)
        for m in range(k):
            num *= mp.iv.mpf(n * n - m * m)
            den *= mp.iv.mpf(2 * m + 1)
        return num / den

    q33_min = mp.iv.mpf(1)
    for fid in range(2):
        for cidx in range(3):
            q33 = abs(cap_info["corners_so3"][fid][cidx]["c0"])
            if q33.a < q33_min.a:
                q33_min = mp.iv.mpf(q33.a)
    assert q33_min.a > mp.mpf("0.92"), f"Unexpected small SO(3) q33: {q33_min}"

    def ltps_so3_weighted_d1_to_d5(R_disk: mp.iv.mpf) -> tuple[list, dict]:
        W = [mp.iv.mpf(0)] * 6
        exps_k = [mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf("0.36"), mp.iv.mpf("1.36"), mp.iv.mpf("2.36"), mp.iv.mpf("3.36")]
        # Explicit K4-to-face polar radius containment check (r_{K4} <= r_uv * sqrt(g_max) <= R_disk for r_uv <= 0.068):
        polar_to_k4_ub = mp.iv.mpf("0.068") * r_loc_ratio_hi
        assert polar_to_k4_ub.b <= R_disk.a, (
            f"K4 disk R_disk={R_disk} does not cover polar outer radius 0.068 * r_loc_ratio_hi={polar_to_k4_ub}"
        )
        # Self-consistent 169-bit curved-sector angular deviation bound over all 6 sheets per orbit:
        th_ext = mp.iv.mpf("0.10")
        h_ext = h_th + th_ext
        R_w = R_disk * mp.iv.mpf("1.08")
        h_eval_by_orb = {}
        curved_ext_cert = {
            "R_disk": float(R_disk.mid),
            "polar_outer_r_uv": 0.068,
            "polar_to_k4_radius_ub": f64_up(polar_to_k4_ub),
            "polar_to_k4_radius_margin_lb": f64_dn(R_disk - polar_to_k4_ub),
            "th_ext": 0.1,
            "R_w_factor": 1.08,
            "per_orbit": {},
        }
        for orb_c in ("w24", "w16", "w6d"):
            W_orb = mp.iv.mpf(0)
            for sec in orbits_k4[orb_c]:
                W_orb = iv_max_hi(W_orb, G20A.ltps_sup_bound_on_disk(g_k4, sec, R_w, h_ext, mp.iv.mpf(-1)))
            assert (mp.iv.mpf(1) - mp.iv.mpf(2) * W_orb).a > 0
            edge_dev = (mp.iv.mpf(2) * W_orb) / (mp.iv.mpf(1) - mp.iv.mpf(2) * W_orb)
            ang_margin = th_ext - edge_dev
            rad_margin = R_w - (mp.iv.mpf(1) + edge_dev) * R_disk
            assert edge_dev.b < th_ext.a and ang_margin.a > 0
            assert ((mp.iv.mpf(1) + edge_dev) * R_disk).b <= R_w.a and rad_margin.a >= 0
            h_eval_c = h_th + mp.iv.mpf(edge_dev.b)
            h_eval_by_orb[orb_c] = h_eval_c
            curved_ext_cert["per_orbit"][orb_c] = {
                "W_over_r_ub": f64_up(W_orb),
                "edge_deviation_ub": f64_up(edge_dev),
                "h_eval_ub": f64_up(h_eval_c),
                "angular_margin_lb": f64_dn(ang_margin),
                "radial_margin_lb": f64_dn(rad_margin),
            }
        def _is_cart_poly_lt(ky, deg_lim: int) -> bool:
            na, nb, p, q, ma, mb, _ = ky
            return (nb == 0 and p == 0 and q == 0 and mb == 0 and 0 <= na < deg_lim and ma <= na and (na - ma) % 2 == 0)
        for orb_k, sec_id in [("w24", 1), ("w24", 3), ("w24", 5), ("w6d", 1), ("w16", 3), ("w16", 4), ("w16", 0)]:
            wf = orbits_k4[orb_k][sec_id]
            h_eval = h_eval_by_orb[orb_k]
            for ord_k in range(1, 6):
                # Exact algebraic drop: Cartesian polynomials of degree < ord_k have identically zero ord_k-th derivative!
                wf_ord = {ky: vl for ky, vl in wf.items() if not _is_cart_poly_lt(ky, ord_k)}
                d_cur = [wf_ord]
                for _ in range(ord_k):
                    d_nxt = []
                    for idx_p, term in enumerate(d_cur):
                        tx, ty = G20A.ltps_dx_dy(g_k4, term)
                        tx = {ky: vl for ky, vl in tx.items() if vl.a != 0 or vl.b != 0}
                        ty = {ky: vl for ky, vl in ty.items() if vl.a != 0 or vl.b != 0}
                        if idx_p == 0:
                            d_nxt.append(tx)
                        d_nxt.append(ty)
                    d_cur = d_nxt
                dk_sq = mp.iv.mpf(0)
                for j, tm in enumerate(d_cur):
                    v = G20A.ltps_sup_bound_on_disk(g_k4, tm, R_disk, h_eval, exps_k[ord_k])
                    dk_sq += mp.iv.mpf(math.comb(ord_k, j)) * (v ** 2)
                W[ord_k] = iv_max_hi(W[ord_k], mp.iv.sqrt(dk_sq))
        s_q = mp.iv.sqrt(mp.iv.mpf(1) - q33_min ** 2)
        cz_lb = q33_min - s_q * W[1]
        assert cz_lb.a > mp.mpf("0.5"), f"SO(3) implicit denominator too small: {cz_lb}"
        S = [mp.iv.mpf(0)] * 6
        S[1] = (s_q + W[1]) / cz_lb
        L1 = mp.iv.sqrt(mp.iv.mpf(1) + S[1] ** 2)
        R064 = R_disk ** mp.iv.mpf("0.64")
        S[2] = (W[2] * (L1 ** 2)) / cz_lb
        S2w = R064 * S[2]
        S[3] = (W[3] * (L1 ** 3) + mp.iv.mpf(3) * W[2] * L1 * S2w) / cz_lb
        S3w = R064 * S[3]
        S[4] = (
            W[4] * (L1 ** 4)
            + mp.iv.mpf(6) * W[3] * (L1 ** 2) * S2w
            + W[2] * (mp.iv.mpf(4) * L1 * S3w + mp.iv.mpf(3) * (S2w ** 2))
        ) / cz_lb
        S4w = R064 * S[4]
        S[5] = (
            W[5] * (L1 ** 5)
            + mp.iv.mpf(10) * W[4] * (L1 ** 3) * S2w
            + W[3] * (mp.iv.mpf(10) * (L1 ** 2) * S3w + mp.iv.mpf(15) * L1 * (S2w ** 2))
            + W[2] * (mp.iv.mpf(5) * L1 * S4w + mp.iv.mpf(10) * S3w * S2w)
        ) / cz_lb
        return S, curved_ext_cert

    S_cap, curved_ext_0p072 = ltps_so3_weighted_d1_to_d5(mp.iv.mpf("0.072"))
    M_ltps_d3_wt = S_cap[3]
    M_ltps_d4_wt = S_cap[4]
    M_ltps_d5_wt = S_cap[5]

    M_ring_unbl_d5_wt_ub = mp.iv.mpf(0)
    spec0_r = G20A.build_face_ring_spec_arrays(ans, 0)
    inv_2d = mp.iv.mpf(1) / (mp.iv.mpf(2) * mp.iv.mpf(spec0_r["delta"]))
    C_s6_rad = [mp.iv.mpf(1)]
    for a in range(1, 6):
        acc_a = mp.iv.mpf(0)
        for k in range(1, a + 1):
            acc_a += alpha[a][k] * s6_sup[k] * (inv_2d ** k)
        C_s6_rad.append(acc_a)

    for fid, cname in ((0, "c1_lin_qd4_hex"), (1, "c2_lin_qd4_hex")):
        rdict = G20A.build_face_ring_spec_arrays(ans, fid)
        coeffs = [G20A.qd4_hex_to_iv(h4) for h4 in surr_data[cname]]
        n_b = rdict["n_bulk"]
        xi0_f = float(rdict["xi0"])
        dxi_f = float(rdict["dxi"])
        del_f = float(rdict["delta"])
        for c_i in range(3):
            if c_i >= 1:
                inv_th = mp.iv.mpf(1) / mp.iv.mpf(rdict["th_half"][c_i])
                M_th = [mp.iv.mpf(0), inv_th, mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0)]
                has_odd = False
            elif fid == 0:
                c_f1 = mp.iv.mpf(2) / (mp.iv.mpf(1) - mp.iv.mpf(rdict["c0_param"]))
                M_th = [mp.iv.mpf(0)] + [c_f1] * 5
                has_odd = False
            else:
                inv_c0 = mp.iv.mpf(1) / mp.iv.mpf(rdict["c0_param"])
                inv_c0_2 = inv_c0 ** 2
                M_th = [mp.iv.mpf(0)] + [(mp.iv.mpf(2) ** k) * inv_c0_2 for k in range(1, 6)]
                has_odd = True
            bell_th = [_bell_ub_1d_iv(q, M_th) for q in range(6)]

            ring_d5_per_k = []
            for rk_i in range(3):
                idx_r = c_i * 3 + rk_i
                off = int(rdict["ring_off"][idx_r])
                cnt = int(rdict["ring_cnt"][idx_r])
                xk = xi0_f + dxi_f * rk_i
                xk1 = xi0_f + dxi_f * (rk_i + 1)
                alo = xk if rk_i == 0 else (xk - del_f)
                bhi = xk1 if rk_i == 2 else (xk1 + del_f)
                xi_mid = mp.iv.mpf("0.5") * (mp.iv.mpf(alo) + mp.iv.mpf(bhi))
                xi_half = mp.iv.mpf("0.5") * (mp.iv.mpf(bhi) - mp.iv.mpf(alo))
                r_lo_iv = mp.iv.exp(mp.iv.mpf(alo))
                r_hi_iv = mp.iv.exp(mp.iv.mpf(bhi))
                r_mid_iv = mp.iv.exp(xi_mid)
                r_sc_iv = r_mid_iv ** mp.iv.mpf(rdict["gamma_scale"])
                rhat8 = (r_hi_iv / r_mid_iv) ** int(rdict["r_pow"])
                inv_xh = mp.iv.mpf(1) / xi_half

                d_pq = {(p, q): mp.iv.mpf(0) for p in range(6) for q in range(6 - p) if p + q >= 1}
                for m_j in range(cnt):
                    cm = mp.iv.mpf(iv_abs_ub(coeffs[n_b + off + m_j]))
                    ia, ib = int(rdict["ring_a"][off + m_j]), int(rdict["ring_b"][off + m_j])
                    dx_p = [mp.iv.mpf(0)] * 6
                    for p in range(6):
                        acc_p = mp.iv.mpf(0)
                        for j in range(min(p, ia) + 1):
                            acc_p += mp.iv.mpf(math.comb(p, j)) * (mp.iv.mpf(8) ** (p - j)) * markov_tn_k(ia, j) * (inv_xh ** j)
                        dx_p[p] = acc_p
                    dt_raw = [mp.iv.mpf(0)] * 6
                    dt_raw[0] = mp.iv.mpf(1)
                    for q in range(1, 6):
                        acc_q = mp.iv.mpf(0)
                        for r in range(1, min(q, ib) + 1):
                            acc_q += bell_th[q][r] * markov_tn_k(ib, r)
                        dt_raw[q] = acc_q
                    if has_odd:
                        dt_q = [mp.iv.mpf(0)] * 6
                        for q in range(6):
                            acc_q = mp.iv.mpf(0)
                            for m in range(q + 1):
                                acc_q += mp.iv.mpf(math.comb(q, m)) * inv_c0 * dt_raw[q - m]
                            dt_q[q] = acc_q
                    else:
                        dt_q = dt_raw
                    for (p, q) in d_pq:
                        d_pq[(p, q)] += cm * dx_p[p] * dt_q[q]

                tot_5 = mp.iv.mpf(0)
                for (p, q), val in d_pq.items():
                    tot_5 += beta5[(p, q)] * val
                ring_d5_wt = r_sc_iv * rhat8 * tot_5 * (r_lo_iv ** mp.iv.mpf("-1.64"))
                ring_d5_per_k.append(ring_d5_wt)
            max_pair = iv_max_hi(ring_d5_per_k[0] + ring_d5_per_k[1], ring_d5_per_k[1] + ring_d5_per_k[2])
            M_ring_unbl_d5_wt_ub = iv_max_hi(M_ring_unbl_d5_wt_ub, max_pair)

    leib_bulk_tr = mp.iv.mpf(0)
    leib_ring_tr = mp.iv.mpf(0)
    for a in range(1, 6):
        k = 5 - a
        binom = mp.iv.mpf(math.comb(5, a))
        leib_bulk_tr += binom * C_s6_rad[a] * mp.iv.mpf(float(pol_s6_max[12 + k]))
        leib_ring_tr += binom * C_s6_rad[a] * mp.iv.mpf(float(pol_s6_max[17 + k]))

    M_polar_sother_pb_d5_wt = mp.iv.mpf(float(pol_s6_max[22]))
    M_polar_d5_wt = (
        M_ltps_d5_wt
        + M_polar_sother_pb_d5_wt
        + leib_bulk_tr
        + M_ring_unbl_d5_wt_ub
        + leib_ring_tr
    )
    M_bulk_zone_d5_wt = mp.iv.mpf(bulk_d5_wt_ub)
    M_hsm_d5_wt_all = iv_max_hi(M_polar_d5_wt, M_bulk_zone_d5_wt)

    return {
        "q33_min_lb": f64_dn(q33_min),
        "C_s6_rad_ub": [f64_up(x) for x in C_s6_rad],
        "M_ltps_d3_wt_ub": f64_up(M_ltps_d3_wt),
        "M_ltps_d4_wt_ub": f64_up(M_ltps_d4_wt),
        "M_ltps_d5_wt_ub": f64_up(M_ltps_d5_wt),
        "M_polar_sother_pb_d5_wt_ub": f64_up(M_polar_sother_pb_d5_wt),
        "M_bulk_coons_d5_wt_ub": float(bulk_d5_wt_ub),
        "M_ring_unbl_d5_wt_ub": f64_up(M_ring_unbl_d5_wt_ub),
        "leibniz_bulk_tr_d5_wt_ub": f64_up(leib_bulk_tr),
        "leibniz_ring_tr_d5_wt_ub": f64_up(leib_ring_tr),
        "M_polar_d5_wt_ub": f64_up(M_polar_d5_wt),
        "M_bulk_zone_d5_wt_ub": f64_up(M_bulk_zone_d5_wt),
        "M_hsm_d5_wt_all_ub": f64_up(M_hsm_d5_wt_all),
        "curved_sector_extension_0p072": curved_ext_0p072,
    }


def main():
    t_start = time.time()
    print("=" * 80)
    print("SPEC S20v3 — GATE 20A-2A SUPPLEMENT CERTIFICATE")
    print("=" * 80, flush=True)

    # 0. Verify SHA-256 chain of pinned inputs + Gate 20A-2A PASS certificate
    surr_sha = G20A.sha256_file(SURROGATE_JSON)
    ltps_sha = G20A.sha256_file(LTPS_JSON)
    g2a_sha  = G20A.sha256_file(GATE20A2A_JSON)
    assert surr_sha == G20A.EXPECTED_SURR_SHA256
    assert ltps_sha == G20A.EXPECTED_LTPS_SHA256
    cert2a = json.loads(GATE20A2A_JSON.read_text())
    assert cert2a["status"] == "PASS"
    assert cert2a["input_sha256"]["surrogate_json"] == surr_sha
    assert cert2a["input_sha256"]["ltps_json"] == ltps_sha

    surr_data = json.loads(SURROGATE_JSON.read_text())
    ltps_data = json.loads(LTPS_JSON.read_text())
    lib = load_s6_core()
    print(f"[INIT] Pinned SHA-256 verified + libs20v4_smooth_frame_iv.so g20a2a & S_6 self-tests PASS!", flush=True)

    # 1. Exact 169-bit corner cap proof on r in (0, R_TINY_EDGE] (1.8e-7, optimal cap/ddiv balance!)
    #    + K4 nonlinear slaved corner-jet cancellation
    R_TINY_EDGE = 1.8e-7
    cap_info = G20A.certify_corner_caps_mpiv(surr_data, ltps_data, r_tiny=R_TINY_EDGE)
    slaved_jet_cert = certify_k4_slaved_jet_cancellation_iv(cap_info)
    print(f"[PART 1 PASS] K4 slaved-jet cancellation: proj_coker_nu3 <= {slaved_jet_cert['quad_proj_onto_coker_nu3_ub']:.3e}, "
          f"M(nu2+1) rump <= {slaved_jet_cert['M_nu2p1_rump_res_inf_ub']:.3e}, "
          f"phi_nu2p1_part_amp <= {slaved_jet_cert['phi_nu2p1_part_amp_ub']:.4f}", flush=True)

    ctx, specs = G20A.create_c99_ctx(lib, surr_data, cap_info)
    rc_cont = lib.s20v4_hsm_continuity_selftest(ctx)
    assert rc_cont == 1, f"106-bit s20v4_hsm_continuity_selftest FAILED with code {rc_cont}!"
    print(f"[INIT] s20v4_hsm_continuity_selftest PASS (C^0/C^1 ring & bulk ramp continuity of hsm_out/dh_out + exact inside/outside vanishing verified)!", flush=True)
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)

    try:
        # 2. Exact tiny_t endpoints at r = R_TINY_EDGE = 1.8e-7 via single-strip probe (~0.1s)
        xi_tiny = G20A.f64_dn(mp.iv.log(mp.iv.mpf(R_TINY_EDGE)))
        assert mp.iv.exp(mp.iv.mpf(xi_tiny)).b <= mp.iv.mpf(R_TINY_EDGE).a, (
            f"xi_tiny exp exceeds R_TINY_EDGE: {mp.iv.exp(mp.iv.mpf(xi_tiny))} vs {R_TINY_EDGE}"
        )
        xi_probe = np.ascontiguousarray([xi_tiny - 1e-3, xi_tiny], dtype=np.float64)
        nth_probe = np.ascontiguousarray([12], dtype=np.int32)
        tiny_t = [[None] * 3 for _ in range(2)]
        tiny_th = [[None] * 3 for _ in range(2)]
        for fid in range(2):
            for cidx in range(3):
                out30_p = np.zeros(30, dtype=np.float64)
                th_p = np.zeros(6, dtype=np.float64)
                t_p = np.zeros(6, dtype=np.float64)
                nf_p = lib.g20a2a_certify_polar_ring_zone(
                    ctx, fid, cidx, 8, 1, xi_probe.ctypes.data_as(dp), nth_probe.ctypes.data_as(ip),
                    12, out30_p.ctypes.data_as(dp), th_p.ctypes.data_as(dp), t_p.ctypes.data_as(dp),
                )
                assert nf_p == 0, f"tiny_t probe failed at face={fid}, corner={cidx}"
                tiny_t[fid][cidx] = (tuple(t_p[0:3]), tuple(t_p[3:6]))
                tiny_th[fid][cidx] = (float(th_p[0]), float(th_p[3]))

        # Also probe exact 106-bit outer_th & outer_t at r_out_coons = 0.0665 (strictly > 0.065 bulk knot
        # and strictly < 0.068 polar_s6_zone outer radius -> zero-gap overlap between polar & Coons patches!)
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
                nf_p = lib.g20a2a_certify_polar_ring_zone(
                    ctx, fid, cidx, 8, 1, xi_out_p.ctypes.data_as(dp), nth_probe.ctypes.data_as(ip),
                    12, out30_p.ctypes.data_as(dp), th_p.ctypes.data_as(dp), t_p.ctypes.data_as(dp),
                )
                assert nf_p == 0, f"outer_th probe failed at face={fid}, corner={cidx}"
                outer_th[fid][cidx] = (float(th_p[0]), float(th_p[3]))
                outer_theta_ddiv[fid][cidx] = (tuple(th_p[0:3]), tuple(th_p[3:6]))
                outer_t_ddiv[fid][cidx] = (tuple(t_p[0:3]), tuple(t_p[3:6]))

        # 3. Fast 16-thread 106-bit C99 Edge Integrals (e12, e24, e8, e48) + exact C_dq_6d (P2-C(ii))!
        t_edg = time.time()
        zero_ddiv = G20A.iv_to_ddiv3(mp.iv.mpf(0))
        t_e48_lo = min([tiny_t[0][2][0], tiny_t[0][0][1], tiny_t[1][1][0]],
                       key=lambda d: float(G20A.ddiv3_to_iv(*d).a))
        t_e48_hi = max([tiny_t[0][1][1], tiny_t[0][1][0], tiny_t[1][2][1]],
                       key=lambda d: float(G20A.ddiv3_to_iv(*d).b))
        edge_defs = [
            (0, "e12", zero_ddiv,       tiny_t[0][2][1]),
            (1, "e24", tiny_t[1][0][0], tiny_t[1][1][1]),
            (2, "e8",  zero_ddiv,       tiny_t[1][2][0]),
            (3, "e48", t_e48_lo,        t_e48_hi),
        ]
        edge_out = {}
        P_EDGE = 10
        for eid, ename, ta_d, tb_d in edge_defs:
            t_e0 = time.time()
            # Use exact zero-radius IEEE binary64 outer endpoints [ta_f, tb_f] strictly containing [ta_d, tb_d]
            # (guaranteed 100% overlap with 169-bit corner cap r <= R_TINY_EDGE, zero rad/ht amplification!)
            ta_f = G20A.f64_dn(G20A.ddiv3_to_iv(*ta_d))
            tb_f = G20A.f64_up(G20A.ddiv3_to_iv(*tb_d))
            assert 0.0 <= ta_f < tb_f < 1.0
            pts_t = [ta_f]
            t_cur = ta_f
            while t_cur < tb_f - 1e-15:
                d_end = max(1e-11, 1.0 - t_cur) if eid in (0, 2) else max(1e-11, min(t_cur, 1.0 - t_cur))
                h = 0.015 * d_end if d_end < 3e-4 else (0.006 * d_end if d_end < 0.22 else 0.006)
                t_nxt = min(tb_f, t_cur + h)
                if tb_f - t_nxt < 0.3 * h:
                    t_nxt = tb_f
                pts_t.append(t_nxt)
                t_cur = t_nxt
            pend_segs = [
                (G20A.iv_to_ddiv3(mp.iv.mpf(pts_t[j])),
                 G20A.iv_to_ddiv3(mp.iv.mpf(pts_t[j + 1])))
                for j in range(len(pts_t) - 1)
            ]
            # Exact single-pass adaptive accumulator: EVERY converged segment is evaluated ONCE (zero 2nd full pass!)
            acc_by = [mp.iv.mpf(0)] * 5
            acc_ang = [mp.iv.mpf(0)] * 4
            e24_asymp_rows = []
            n_acc = 0
            y4_tol = 1.0e-26
            for _ in range(44):
                if not pend_segs:
                    break
                npend = len(pend_segs)
                p_arr = np.ascontiguousarray([x for a_d, b_d in pend_segs for x in (*a_d, *b_d)], dtype=np.float64)
                seg_out10 = np.zeros(npend * 10, dtype=np.float64)
                seg_as = np.zeros(npend * 20, dtype=np.float64) if eid == 1 else None
                lib.s20v3_certify_edges_per_seg_ddiv(
                    ctx, eid, P_EDGE, npend, p_arr.ctypes.data_as(dp), 16,
                    seg_out10.ctypes.data_as(dp),
                    seg_as.ctypes.data_as(dp) if seg_as is not None else None,
                )
                seg_out10 = seg_out10.reshape(npend, 10)
                if seg_as is not None:
                    seg_as = seg_as.reshape(npend, 20)
                next_pend = []
                for k, (a_d, b_d) in enumerate(pend_segs):
                    ok_k = (seg_out10[k, 0] > 0.5)
                    # Weighted check across ALL derivative orders (matches S20v2 y4_tol=1e-26 & w_j>3e-13!)
                    y4_k = float(
                        1.0e3 * seg_out10[k, 1] + 1.0e2 * seg_out10[k, 2] + 1.0e1 * seg_out10[k, 3]
                        + seg_out10[k, 4] + seg_out10[k, 5]
                        + 1.0e1 * seg_out10[k, 6] + seg_out10[k, 7] + seg_out10[k, 8] + seg_out10[k, 9]
                    ) if ok_k else -1.0
                    w_j = float(G20A.ddiv3_to_iv(*b_d).b - G20A.ddiv3_to_iv(*a_d).a)
                    w_min_bis = 8.0e-14 if eid == 3 else 3.0e-13
                    if (not ok_k) or (y4_k > y4_tol and w_j > w_min_bis):
                        mid_iv = (G20A.ddiv3_to_iv(*a_d) + G20A.ddiv3_to_iv(*b_d)) / 2
                        mid_d = G20A.iv_to_ddiv3(mp.iv.mpf(mid_iv.a))
                        next_pend.append((a_d, mid_d))
                        next_pend.append((mid_d, b_d))
                    else:
                        for j_o in range(5):
                            acc_by[j_o] = acc_by[j_o] + mp.iv.mpf(float(seg_out10[k, 1 + j_o]))
                        for j_o in range(4):
                            acc_ang[j_o] = acc_ang[j_o] + mp.iv.mpf(float(seg_out10[k, 6 + j_o]))
                        if seg_as is not None:
                            e24_asymp_rows.append(seg_as[k].copy())
                        n_acc += 1
                pend_segs = next_pend
            assert not pend_segs, f"Edge {ename} still had {len(pend_segs)} unconverged segments!"
            edge_out[ename] = {
                "n_seg": n_acc,
                "by_ord_sq": acc_by,
                "ang_ord_sq": acc_ang,
                "seg_asymp": np.asarray(e24_asymp_rows, dtype=np.float64) if eid == 1 else None,
            }
            print(f"  [EDGE {ename:3s}] n_seg={n_acc:5d} ({time.time()-t_e0:.1f}s) | sqrt(e_0..e_4)={[f'{math.sqrt(float(x.b)):.2e}' for x in acc_by]}", flush=True)

        # Extract exact C_dq_6d_r_le_0p065_ub & C_dkg_6d_r_le_0p065_ub on e24@6d (closes Audit P2-C(ii)!)
        nu2_a = cap_info["geom"]["nu2"]
        nu3_a = mp.iv.mpf(2) * nu2_a - mp.iv.mpf(1)
        p_dnu = nu3_a - mp.iv.mpf(2)
        p_m_nu2 = nu2_a - mp.iv.mpf(2)
        R_pure_f = float(cap_info["R_pure_asymp"].a)
        cm_6d = cap_info["cap_ray_asymp"]["e24@6d"][1]
        C_dq_6d = cm_6d["E_q"]
        C_dkg_6d = cm_6d["E_kg"]
        sa24 = edge_out["e24"]["seg_asymp"]
        for idx in range(sa24.shape[0]):
            row = sa24[idx]
            r_lo, r_hi = float(row[0]), float(row[1])
            if r_lo > 0.065 or r_hi < R_pure_f:
                continue
            r_lo_iv = mp.iv.mpf(r_lo)
            r_iv = mp.iv.mpf([r_lo, r_hi])
            q_iv_f = mp.iv.mpf([float(row[4]), float(row[5])])
            k_iv_f = mp.iv.mpf([float(row[11]), float(row[12])])
            dq_f = mp.iv.mpf(iv_abs_ub(q_iv_f - cm_6d["cl_q"] * (r_iv ** p_m_nu2))) / (r_lo_iv ** p_dnu)
            dk_f = mp.iv.mpf(iv_abs_ub(k_iv_f - cm_6d["cl_k"] * (r_iv ** p_m_nu2))) / (r_lo_iv ** p_dnu)
            C_dq_6d = iv_max_hi(C_dq_6d, dq_f)
            C_dkg_6d = iv_max_hi(C_dkg_6d, dk_f)
        print(f"[PART 2 PASS] All 4 edges certified in {time.time() - t_edg:.1f}s! "
              f"e24@6d C_dq_6d <= {f64_up(C_dq_6d):.5f}, C_dkg_6d <= {f64_up(C_dkg_6d):.5f}", flush=True)

        # 4. Exact 16-Thread 106-Bit Smooth-Frame (S_6 vs S_5) + D^4 h_0 / D^4 h_sm Certification!
        t_s6 = time.time()
        spec0_r = G20A.build_face_ring_spec_arrays(surr_data["ansatz"], 0)
        k_raw = list(spec0_r["knots_xi"])
        x_rc = math.log(float(surr_data["ansatz"]["r_core"]))
        k_raw += [math.nextafter(math.nextafter(x_rc, -math.inf), -math.inf),
                  math.nextafter(math.nextafter(x_rc, math.inf), math.inf)]
        # Split smoothly at bulk_a_lo_f (~0.02479) so inner ring-only zone uses P=5, dxi=0.14, n_th=12
        # and outer bulk-blend zone (degree-34 p_bulk!) uses P=6, dxi=0.045, n_th=20 (zero wrapping!)
        xi_split = float(spec0_r["bulk_a_lo_f"])
        kxi_in  = sorted(set([math.log(1.4e-4)] + [x for x in k_raw if math.log(1.4e-4) < x < xi_split] + [xi_split]))
        kxi_out = sorted(set([xi_split] + [x for x in k_raw if xi_split < x < math.log(0.068)] + [math.log(0.068)]))
        def _make_xi_arr(ks_list, max_step):
            pts = []
            for a_k, b_k in zip(ks_list[:-1], ks_list[1:]):
                n_s = max(1, int(math.ceil((b_k - a_k) / max_step)))
                seg_k = np.linspace(a_k, b_k, n_s + 1)
                pts.extend(seg_k[:-1])
            pts.append(ks_list[-1])
            return np.ascontiguousarray(pts, dtype=np.float64)
        xi_arr_in  = _make_xi_arr(kxi_in, 0.14)
        xi_arr_out = _make_xi_arr(kxi_out, 0.045)

        pol_s6_max = np.zeros(23, dtype=np.float64)
        for fid in range(2):
            for cidx in range(3):
                t_c0 = time.time()
                t_a = min(tiny_th[fid][cidx][0], outer_th[fid][cidx][0]) - 0.04
                t_b = max(tiny_th[fid][cidx][1], outer_th[fid][cidx][1]) + 0.04
                if fid == 0 and cidx == 0:
                    t_a = 0.0
                if fid == 1 and cidx == 0:
                    t_b = math.pi
                out_in = np.zeros(23, dtype=np.float64)
                nf_in = lib.s20v3_certify_polar_s6_zone(
                    ctx, fid, cidx, 5, len(xi_arr_in) - 1, xi_arr_in.ctypes.data_as(dp),
                    t_a, t_b, 12, 16, out_in.ctypes.data_as(dp),
                )
                assert nf_in == 0, f"s20v3_certify_polar_s6_zone(in) failed on F{fid+1} c={cidx}: nf={nf_in}"
                out_out = np.zeros(23, dtype=np.float64)
                nf_out = lib.s20v3_certify_polar_s6_zone(
                    ctx, fid, cidx, 6, len(xi_arr_out) - 1, xi_arr_out.ctypes.data_as(dp),
                    t_a, t_b, 20, 16, out_out.ctypes.data_as(dp),
                )
                assert nf_out == 0, f"s20v3_certify_polar_s6_zone(out) failed on F{fid+1} c={cidx}: nf={nf_out}"
                out23 = np.maximum(out_in, out_out)
                pol_s6_max = np.maximum(pol_s6_max, out23)
                print(f"  [S6 F{fid+1} c={cidx}] ({time.time()-t_c0:.1f}s) |D1 dh|<={out23[5]:.2e}, r|D2 dh|<={out23[6]:.2e}, "
                      f"r^2|D3 dh|<={out23[7]:.2e}, r^3|D4 dh|<={out23[8]:.2e}, r^{{2.36}}|D4 h0|<={out23[9]:.2f}, "
                      f"r^{{3.36}}|D5_ot+pb|<={out23[22]:.3f}", flush=True)

        # Certify exact D^3, D^4, rho^{3.36} D^5 h_sm (= h_0) on ALL 14 exact Coons patches covering F1+ & F2+ for r >= 0.0665!
        P_BULK = 6
        st1_b = 3 * (P_BULK + 1) + 1
        r_out_iv = mp.iv.exp(mp.iv.mpf(float(xi_out_p[-1])))
        r_out_ddiv = G20A.iv_to_ddiv3(r_out_iv)
        c_uv_ddiv = [
            [(G20A.iv_to_ddiv3(cap_info["corners_so3"][f][c]["u0"]),
              G20A.iv_to_ddiv3(cap_info["corners_so3"][f][c]["v0"])) for c in range(3)]
            for f in range(2)
        ]

        def build_curved_side_4tm(edge_id: int, offset_4: int, ta_d, tb_d, n_sub: int, reverse: bool = False):
            seg6, knots = G20A.make_ddiv_subgrid(ta_d, tb_d, n_sub)
            nc = 12 if edge_id == 3 else 4
            out25 = np.zeros(25, dtype=np.float64)
            curves = np.zeros(n_sub * nc * st1_b, dtype=np.float64)
            nf = lib.g20a2a_certify_edges_ddiv_batch(
                ctx, edge_id, P_BULK, n_sub, seg6.ctypes.data_as(dp), 16,
                out25.ctypes.data_as(dp), curves.ctypes.data_as(dp),
            )
            assert nf == 0, f"FATAL: Coons boundary curve edge_id={edge_id} failed ({nf}/{n_sub})!"
            side_4tm = G20A.extract_4tm_slice(curves, P_BULK, nc, offset_4, reverse=reverse)
            s0 = side_4tm[0:4 * st1_b]
            s1 = side_4tm[(n_sub - 1) * 4 * st1_b:n_sub * 4 * st1_b]
            p_start = (G20A.eval_tm1d_packed_at(s0[0:st1_b], P_BULK, -1.0),
                       G20A.eval_tm1d_packed_at(s0[st1_b:2 * st1_b], P_BULK, -1.0))
            p_end   = (G20A.eval_tm1d_packed_at(s1[0:st1_b], P_BULK, +1.0),
                       G20A.eval_tm1d_packed_at(s1[st1_b:2 * st1_b], P_BULK, +1.0))
            return side_4tm, knots, p_start, p_end

        def build_line_side(pa, pb, n_sub: int):
            knots = np.linspace(0.0, 1.0, n_sub + 1, dtype=np.float64)
            pa6 = np.ascontiguousarray(list(pa[0]) + list(pa[1]), dtype=np.float64)
            pb6 = np.ascontiguousarray(list(pb[0]) + list(pb[1]), dtype=np.float64)
            out = np.zeros(n_sub * 4 * st1_b, dtype=np.float64)
            lib.g20a2a_build_line_side_4tm(P_BULK, n_sub, knots.ctypes.data_as(dp),
                                           pa6.ctypes.data_as(dp), pb6.ctypes.data_as(dp), out.ctypes.data_as(dp))
            return out, knots

        def build_arc_side(uc_d, vc_d, th_a, th_b, n_sub: int):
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
            th_iv = G20A.ddiv3_to_iv(*th_d)
            u_iv = G20A.ddiv3_to_iv(*uc_d) + r_out_iv * mp.iv.cos(th_iv)
            v_iv = G20A.ddiv3_to_iv(*vc_d) + r_out_iv * mp.iv.sin(th_iv)
            return (G20A.iv_to_ddiv3(u_iv), G20A.iv_to_ddiv3(v_iv))

        bulk_d3_ub, bulk_d4_ub, bulk_d5_wt_ub, bulk_min_J = 0.0, 0.0, 0.0, 1e30

        def run_coons_d45(fid: int, label: str, s_knots, t_knots, bot, top, left, right, P00, P10, P01, P11):
            nonlocal bulk_d3_ub, bulk_d4_ub, bulk_d5_wt_ub, bulk_min_J
            c24 = np.ascontiguousarray(
                list(P00[0]) + list(P00[1]) + list(P10[0]) + list(P10[1])
                + list(P01[0]) + list(P01[1]) + list(P11[0]) + list(P11[1]),
                dtype=np.float64,
            )
            out4 = np.zeros(4, dtype=np.float64)
            nf = lib.s20v3_certify_coons_d4_d5_grid(
                ctx, fid, P_BULK, len(s_knots) - 1, len(t_knots) - 1,
                s_knots.ctypes.data_as(dp), t_knots.ctypes.data_as(dp),
                bot.ctypes.data_as(dp), top.ctypes.data_as(dp),
                left.ctypes.data_as(dp), right.ctypes.data_as(dp),
                c24.ctypes.data_as(dp), 16, out4.ctypes.data_as(dp),
            )
            assert nf == 0, f"FATAL: Coons D4/D5 patch {label} failed on {nf} cells!"
            assert out4[3] > 0.0, f"FATAL: Coons D4/D5 patch {label} non-positive Jacobian {out4[3]}!"
            bulk_d3_ub = max(bulk_d3_ub, float(out4[0]))
            bulk_d4_ub = max(bulk_d4_ub, float(out4[1]))
            bulk_d5_wt_ub = max(bulk_d5_wt_ub, float(out4[2]))
            bulk_min_J = min(bulk_min_J, float(out4[3]))
            print(f"  [COONS D4/D5 {label:7s}] {len(s_knots)-1:2d}x{len(t_knots)-1:2d} | "
                  f"|D3|<={out4[0]:.3f}, |D4|<={out4[1]:.2f}, rho^{{3.36}}|D5|<={out4[2]:.3f}, minJ={out4[3]:.2e}", flush=True)

        # Identical 14-patch Coons cover to S20v2 Gate 20A-2A (6 collars + 8 convex central quads)
        t_034 = G20A.iv_to_ddiv3(mp.iv.mpf("0.34"))
        t_066 = G20A.iv_to_ddiv3(mp.iv.mpf("0.66"))
        t_045 = G20A.iv_to_ddiv3(mp.iv.mpf("0.45"))
        t_038 = G20A.iv_to_ddiv3(mp.iv.mpf("0.38"))
        t_062 = G20A.iv_to_ddiv3(mp.iv.mpf("0.62"))
        NS_C1, NS_C2, NT_C = 14, 22, 12
        N_Q1, N_Q2 = 18, 22

        # F1+ Collar 0, 1, 2
        u10_d, v10_d = c_uv_ddiv[0][0]
        A0 = (G20A.iv_to_ddiv3(G20A.ddiv3_to_iv(*u10_d) + mp.iv.mpf("0.15")), zero_ddiv)
        P10_r0_m = arc_pt(u10_d, v10_d, outer_theta_ddiv[0][0][0])
        left_c, tk, P10_r0_p, A6 = build_curved_side_4tm(3, 4, outer_t_ddiv[0][0][1], t_034, NT_C, reverse=False)
        right_c, _ = build_line_side(P10_r0_m, A0, NT_C)
        bot_c, sk = build_arc_side(u10_d, v10_d, outer_theta_ddiv[0][0][1], outer_theta_ddiv[0][0][0], NS_C1)
        top_c, _ = build_line_side(A6, A0, NS_C1)
        run_coons_d45(0, "F1_col0", sk, tk, bot_c, top_c, left_c, right_c, P10_r0_p, P10_r0_m, A6, A0)

        u11_d, v11_d = c_uv_ddiv[0][1]
        left_c, tk, P11_r0_p, A4 = build_curved_side_4tm(3, 0, t_066, outer_t_ddiv[0][1][1], NT_C, reverse=True)
        right_c, _, P11_r0_m, A5 = build_curved_side_4tm(3, 4, t_066, outer_t_ddiv[0][1][0], NT_C, reverse=True)
        bot_c, sk = build_arc_side(u11_d, v11_d, outer_theta_ddiv[0][1][1], outer_theta_ddiv[0][1][0], NS_C2)
        top_c, _ = build_line_side(A4, A5, NS_C2)
        run_coons_d45(0, "F1_col1", sk, tk, bot_c, top_c, left_c, right_c, P11_r0_p, P11_r0_m, A4, A5)

        u12_d, v12_d = c_uv_ddiv[0][2]
        left_c, tk, P12_r0_p, A2 = build_curved_side_4tm(0, 0, t_045, outer_t_ddiv[0][2][1], NT_C, reverse=True)
        right_c, _, P12_r0_m, A3 = build_curved_side_4tm(3, 0, outer_t_ddiv[0][2][0], t_034, NT_C, reverse=False)
        bot_c, sk = build_arc_side(u12_d, v12_d, outer_theta_ddiv[0][2][1], outer_theta_ddiv[0][2][0], NS_C2)
        top_c, _ = build_line_side(A2, A3, NS_C2)
        run_coons_d45(0, "F1_col2", sk, tk, bot_c, top_c, left_c, right_c, P12_r0_p, P12_r0_m, A2, A3)

        # F2+ Collar 0, 1, 2
        u20_d, v20_d = c_uv_ddiv[1][0]
        B1 = (G20A.iv_to_ddiv3(G20A.ddiv3_to_iv(*u20_d) - mp.iv.mpf("0.15")), zero_ddiv)
        P20_r0_p = arc_pt(u20_d, v20_d, outer_theta_ddiv[1][0][1])
        left_c, tk = build_line_side(P20_r0_p, B1, NT_C)
        right_c, _, P20_r0_m, B2 = build_curved_side_4tm(1, 0, outer_t_ddiv[1][0][0], t_038, NT_C, reverse=False)
        bot_c, sk = build_arc_side(u20_d, v20_d, outer_theta_ddiv[1][0][1], outer_theta_ddiv[1][0][0], NS_C1)
        top_c, _ = build_line_side(B1, B2, NS_C1)
        run_coons_d45(1, "F2_col0", sk, tk, bot_c, top_c, left_c, right_c, P20_r0_p, P20_r0_m, B1, B2)

        u21_d, v21_d = c_uv_ddiv[1][1]
        left_c, tk, P21_r0_p, B3 = build_curved_side_4tm(1, 0, t_062, outer_t_ddiv[1][1][1], NT_C, reverse=True)
        right_c, _, P21_r0_m, B4 = build_curved_side_4tm(3, 8, outer_t_ddiv[1][1][0], t_034, NT_C, reverse=False)
        bot_c, sk = build_arc_side(u21_d, v21_d, outer_theta_ddiv[1][1][1], outer_theta_ddiv[1][1][0], NS_C2)
        top_c, _ = build_line_side(B3, B4, NS_C2)
        run_coons_d45(1, "F2_col1", sk, tk, bot_c, top_c, left_c, right_c, P21_r0_p, P21_r0_m, B3, B4)

        u22_d, v22_d = c_uv_ddiv[1][2]
        B6 = (zero_ddiv, G20A.iv_to_ddiv3(mp.iv.mpf("0.04")))
        P22_r0_m = arc_pt(u22_d, v22_d, outer_theta_ddiv[1][2][0])
        left_c, tk, P22_r0_p, B5 = build_curved_side_4tm(3, 8, t_066, outer_t_ddiv[1][2][1], NT_C, reverse=True)
        right_c, _ = build_line_side(P22_r0_m, B6, NT_C)
        bot_c, sk = build_arc_side(u22_d, v22_d, outer_theta_ddiv[1][2][1], outer_theta_ddiv[1][2][0], NS_C2)
        top_c, _ = build_line_side(B5, B6, NS_C2)
        run_coons_d45(1, "F2_col2", sk, tk, bot_c, top_c, left_c, right_c, P22_r0_p, P22_r0_m, B5, B6)

        # F1+ 4 Central Quads
        H1 = (G20A.iv_to_ddiv3(mp.iv.mpf("-0.02")), G20A.iv_to_ddiv3(mp.iv.mpf("0.14")))
        M1_mid = (zero_ddiv, zero_ddiv)
        e12_mid_s, k_e12, A1, _ = build_curved_side_4tm(0, 0, zero_ddiv, t_045, N_Q1, reverse=False)
        e48b_mid_s, k_48b, _, _ = build_curved_side_4tm(3, 0, t_034, t_066, N_Q2, reverse=False)
        e48a_mid_s, k_48a, _, _ = build_curved_side_4tm(3, 4, t_034, t_066, N_Q2, reverse=True)

        bot, sk = build_line_side(H1, A6, N_Q1)
        rgt, tk = build_line_side(A6, A0, N_Q1)
        top, _  = build_line_side(M1_mid, A0, N_Q1)
        lft, _  = build_line_side(H1, M1_mid, N_Q1)
        run_coons_d45(0, "F1_Q0", sk, tk, bot, top, lft, rgt, H1, A6, M1_mid, A0)

        bot, sk = build_line_side(M1_mid, A1, N_Q1)
        top, _  = build_line_side(H1, A2, N_Q1)
        lft, _  = build_line_side(M1_mid, H1, N_Q1)
        run_coons_d45(0, "F1_Q1", sk, k_e12, bot, top, lft, e12_mid_s, M1_mid, A1, H1, A2)

        bot, sk = build_line_side(A2, A3, N_Q2)
        top, _  = build_line_side(H1, A4, N_Q2)
        lft, _  = build_line_side(A2, H1, N_Q2)
        run_coons_d45(0, "F1_Q2", sk, k_48b, bot, top, lft, e48b_mid_s, A2, A3, H1, A4)

        bot, sk = build_line_side(A4, A5, N_Q2)
        top, _  = build_line_side(H1, A6, N_Q2)
        lft, _  = build_line_side(A4, H1, N_Q2)
        run_coons_d45(0, "F1_Q3", sk, k_48a, bot, top, lft, e48a_mid_s, A4, A5, H1, A6)

        # F2+ 4 Central Quads
        H2 = (G20A.iv_to_ddiv3(mp.iv.mpf("0.30")), G20A.iv_to_ddiv3(mp.iv.mpf("0.12")))
        M2 = (G20A.iv_to_ddiv3(mp.iv.mpf("0.30")), zero_ddiv)
        B0 = (zero_ddiv, zero_ddiv)
        e24_mid_s, k_e24, _, _ = build_curved_side_4tm(1, 0, t_038, t_062, N_Q1, reverse=False)
        e48_f2_s,  k_48f, _, _ = build_curved_side_4tm(3, 8, t_034, t_066, N_Q2, reverse=False)

        bot, sk = build_line_side(B0, M2, N_Q1)
        rgt, tk = build_line_side(M2, H2, N_Q1)
        top, _  = build_line_side(B6, H2, N_Q1)
        lft, _  = build_line_side(B0, B6, N_Q1)
        run_coons_d45(1, "F2_Q0", sk, tk, bot, top, lft, rgt, B0, M2, B6, H2)

        bot, sk = build_line_side(M2, B1, N_Q1)
        rgt, tk = build_line_side(B1, B2, N_Q1)
        top, _  = build_line_side(H2, B2, N_Q1)
        lft, _  = build_line_side(M2, H2, N_Q1)
        run_coons_d45(1, "F2_Q1", sk, tk, bot, top, lft, rgt, M2, B1, H2, B2)

        bot, sk = build_line_side(H2, B2, N_Q1)
        top, _  = build_line_side(B4, B3, N_Q1)
        lft, _  = build_line_side(H2, B4, N_Q1)
        run_coons_d45(1, "F2_Q2", sk, k_e24, bot, top, lft, e24_mid_s, H2, B2, B4, B3)

        bot, sk = build_line_side(H2, B4, N_Q2)
        top, _  = build_line_side(B6, B5, N_Q2)
        lft, _  = build_line_side(H2, B6, N_Q2)
        run_coons_d45(1, "F2_Q3", sk, k_48f, bot, top, lft, e48_f2_s, H2, B4, B6, B5)

        print(f"[PART 3 PASS] S_6 smooth-frame & 14-patch Coons D^4/D^5 certified in {time.time() - t_s6:.1f}s! "
              f"bulk |D3|<={bulk_d3_ub:.3f}, |D4|<={bulk_d4_ub:.2f}, rho^{{3.36}}|D5|<={bulk_d5_wt_ub:.3f}, minJ={bulk_min_J:.2e}", flush=True)
    finally:
        lib.g20a2a_ctx_destroy(ctx)

    # 5. Compute exact 169-bit Spec S20v4 Y0_3 & Y0_4 residuals (C^infty Two-Ended Collars + Fubini-Weighted Angle!)
    M_grad = max(cert2a["geometry_bounds"]["F1"]["max_grad_all_ub"], cert2a["geometry_bounds"]["F2"]["max_grad_all_ub"])
    g_max_iv = mp.iv.mpf(1) + mp.iv.mpf(M_grad) ** 2
    rb2a = cert2a["hmrr_robin_and_edge_bounds"]
    L48_iv = mp.iv.mpf([mp.mpf(rb2a["e48"]["length_lo"]), mp.mpf(rb2a["e48"]["length_hi"])])
    L8_full_iv = mp.iv.mpf(2) * mp.iv.mpf([mp.mpf(rb2a["e8"]["length_lo"]), mp.mpf(rb2a["e8"]["length_hi"])])
    h_col_e48 = certify_two_ended_collar_iv(L48_iv, "e48")
    h_col_e8  = certify_two_ended_collar_iv(L8_full_iv, "e8")
    print(f"[COLLAR PASS] C^infty two-ended harmonic-L^4 collars certified (h'(L/2)===0):", flush=True)
    print(f"  e48 (L={float(L48_iv.mid):.6f}): h_rat=[{f64_dn(h_col_e48['h_rat_lo']):.4f}, {f64_up(h_col_e48['h_rat_hi']):.4f}], "
          f"q_1..4={[round(f64_up(x), 4) for x in h_col_e48['q_hsm'][1:]]}", flush=True)
    print(f"  e8  (2*L8={float(L8_full_iv.mid):.6f}): h_rat=[{f64_dn(h_col_e8['h_rat_lo']):.4f}, {f64_up(h_col_e8['h_rat_hi']):.4f}], "
          f"q_1..4={[round(f64_up(x), 4) for x in h_col_e8['q_hsm'][1:]]}", flush=True)

    # Exact all-r singular curvature Fermi distortion on e48b (and exact 0 on straight e8!):
    ca = cert2a["hmrr_robin_and_edge_bounds"]["corner_asymptotics_r_le_0p065"]
    kg_48_bulk = mp.iv.mpf(cert2a["hmrr_robin_and_edge_bounds"]["e48"]["max_kg_geodesic_ub"])
    C_kg_sing = iv_max_hi(mp.iv.mpf(ca["C_kg_sing_24k_ub"]), mp.iv.mpf(ca["C_kg_sing_6d_ub"]))
    # For r <= 0.02: d * |kappa_g| <= c_ang * r * (C_kg_sing * r^{-0.36} + kg_48_bulk) <= c_ang * (C_kg_sing * 0.02^{0.64} + 0.02*kg_48_bulk)
    # For r >= 0.02: d * |kappa_g| <= h0 * kg_48_bulk
    kd_48_in  = C_ANG_IV * (C_kg_sing * (mp.iv.mpf("0.02") ** mp.iv.mpf("0.64")) + mp.iv.mpf("0.02") * kg_48_bulk)
    kd_48_out = H0_IV * kg_48_bulk
    kd_48_ub  = iv_max_hi(kd_48_in, kd_48_out)
    jf_48_lo  = mp.iv.mpf(1) - kd_48_ub
    jf_48_hi  = mp.iv.mpf(1) + kd_48_ub
    assert jf_48_lo.a > mp.mpf("0.90"), f"Fermi Jacobian too distorted on e48: {jf_48_lo}"

    # Exact 169-bit + 106-bit D^3..D^5 LTPS/Markov bounds on (0, 0.072] + polar/bulk cover:
    d5_cert = certify_hsm_d5_markov_iv(
        surr_data, cap_info, pol_s6_max, bulk_d5_wt_ub, r_loc_ratio_hi=mp.iv.sqrt(g_max_iv)
    )

    # Analytic 169-bit 3D-to-planar Fermi Christoffel bounds dk_48_ub = sup r |kappa_g'| d, d2k_48_ub = sup r^2 |kappa_g''| d
    # on e48 (derived in paper3/supplement/REPRODUCIBILITY.md, Section "Analytic Majorants Encoded in the Verifiers"):
    M036_iv = iv_max_hi(
        mp.iv.mpf(cert2a["geometry_bounds"]["F1"]["max_r_pow_0p36_D2_all_ub"]),
        mp.iv.mpf(cert2a["geometry_bounds"]["F2"]["max_r_pow_0p36_D2_all_ub"]),
    )
    M136_s6 = iv_max_hi(mp.iv.mpf(float(pol_s6_max[11])), mp.iv.mpf(d5_cert["M_ltps_d3_wt_ub"]))
    M236_s6 = iv_max_hi(mp.iv.mpf(float(pol_s6_max[9])), mp.iv.mpf(d5_cert["M_ltps_d4_wt_ub"]))
    M2_bulk = iv_max_hi(
        mp.iv.mpf(cert2a["geometry_bounds"]["F1"]["max_D2_r_ge_0p02_ub"]),
        mp.iv.mpf(cert2a["geometry_bounds"]["F2"]["max_D2_r_ge_0p02_ub"]),
    )
    M3_bulk = mp.iv.mpf(bulk_d3_ub)
    M4_bulk = mp.iv.mpf(bulk_d4_ub)
    c4_s3 = mp.iv.mpf(4) / mp.iv.sqrt(mp.iv.mpf(3))
    r0_064 = R0_IV ** mp.iv.mpf("0.64")
    X2w = c4_s3 * M036_iv
    X3w = c4_s3 * (M136_s6 + mp.iv.mpf(10) * (M036_iv ** 2) * r0_064)
    X4w = c4_s3 * (M236_s6 + mp.iv.mpf(25) * M136_s6 * M036_iv * r0_064 + mp.iv.mpf(80) * (M036_iv ** 3) * (r0_064 ** 2))
    X2b = c4_s3 * M2_bulk
    X3b = c4_s3 * (M3_bulk + mp.iv.mpf(10) * (M2_bulk ** 2))
    X4b = c4_s3 * (M4_bulk + mp.iv.mpf(25) * M3_bulk * M2_bulk + mp.iv.mpf(80) * (M2_bulk ** 3))
    dk_pol  = C_ANG_IV * r0_064 * ((g_max_iv ** 2) * X3w + mp.iv.mpf(3) * (g_max_iv ** mp.iv.mpf("2.5")) * (X2w ** 2) * r0_064)
    dk_blk  = R0_IV * H0_IV * ((g_max_iv ** 2) * X3b + mp.iv.mpf(3) * (g_max_iv ** mp.iv.mpf("2.5")) * (X2b ** 2))
    dk_48_ub = iv_max_hi(dk_pol, dk_blk)
    d2k_pol = C_ANG_IV * r0_064 * (
        (g_max_iv ** mp.iv.mpf("2.5")) * X4w
        + mp.iv.mpf(10) * (g_max_iv ** 3) * X3w * X2w * r0_064
        + mp.iv.mpf(15) * (g_max_iv ** mp.iv.mpf("3.5")) * (X2w ** 3) * (r0_064 ** 2)
    )
    d2k_blk = (R0_IV ** 2) * H0_IV * (
        (g_max_iv ** mp.iv.mpf("2.5")) * X4b
        + mp.iv.mpf(10) * (g_max_iv ** 3) * X3b * X2b
        + mp.iv.mpf(15) * (g_max_iv ** mp.iv.mpf("3.5")) * (X2b ** 3)
    )
    d2k_48_ub = iv_max_hi(d2k_pol, d2k_blk)

    # Exact 169-bit per-order split of cap boundary residuals from G20A's exact Leibniz-Cauchy multipliers:
    # Since cap_bnd_y3_sq = A * sum_{k=0}^{3-kb} l_m[k]^2 + B * sum_{k=0}^{3-kb} l_s[k]^2 (A, B >= 0),
    # each order j satisfies e_j(cap) <= max(l_m[j]^2 / sum_m, l_s[j]^2 / sum_s) * cap_bnd_y3_sq,
    # and the top order (4-kb) is bounded cleanly by cap_bnd_y4_sq - cap_bnd_y3_sq (strictly >= 0)!
    def _leibniz_cauchy_sq(alpha_iv, j_ord: int, rho_iv):
        tot = mp.iv.mpf(0)
        for mm in range(j_ord + 1):
            fall = mp.iv.mpf(1)
            for tt in range(j_ord - mm):
                fall *= abs(alpha_iv - mp.iv.mpf(tt))
            tot += mp.iv.mpf(math.comb(j_ord, mm) * math.factorial(mm)) * fall / (rho_iv ** mm)
        return tot ** 2

    rho_cap = mp.iv.mpf("0.72")
    lm_inc = [_leibniz_cauchy_sq(mp.iv.mpf("4.50"), j, rho_cap) for j in range(4)]
    ls_inc = [_leibniz_cauchy_sq(mp.iv.mpf("2.90"), j, rho_cap) for j in range(4)]
    s_lm_inc, s_ls_inc = sum(lm_inc), sum(ls_inc)
    f_inc = [iv_max_hi(lm_inc[j] / s_lm_inc, ls_inc[j] / s_ls_inc) for j in range(4)]

    lm_ang = [_leibniz_cauchy_sq(mp.iv.mpf("3.50"), j, rho_cap) for j in range(3)]
    ls_ang = [_leibniz_cauchy_sq(mp.iv.mpf("1.90"), j, rho_cap) for j in range(3)]
    s_lm_ang, s_ls_ang = sum(lm_ang), sum(ls_ang)
    f_ang = [iv_max_hi(lm_ang[j] / s_lm_ang, ls_ang[j] / s_ls_ang) for j in range(3)]

    def _cap_top_diff(y4_sq, y3_sq):
        diff = y4_sq - y3_sq
        return mp.iv.mpf([max(mp.mpf(0), mp.mpf(diff.a)), max(mp.mpf(0), mp.mpf(diff.b))])

    e8_sq = [edge_out["e8"]["by_ord_sq"][j] + f_inc[j] * cap_info["cap_bnd_y3_sq"]["e8"] for j in range(4)] + [
        edge_out["e8"]["by_ord_sq"][4] + _cap_top_diff(cap_info["cap_bnd_y4_sq"]["e8"], cap_info["cap_bnd_y3_sq"]["e8"])
    ]
    inc48_sq = [edge_out["e48"]["by_ord_sq"][j] + f_inc[j] * cap_info["cap_bnd_y3_sq"]["inc48"] for j in range(4)] + [
        edge_out["e48"]["by_ord_sq"][4] + _cap_top_diff(cap_info["cap_bnd_y4_sq"]["inc48"], cap_info["cap_bnd_y3_sq"]["inc48"])
    ]
    e12_sq = [edge_out["e12"]["by_ord_sq"][j] + f_ang[j] * cap_info["cap_bnd_y3_sq"]["e12"] for j in range(3)] + [
        edge_out["e12"]["by_ord_sq"][3] + _cap_top_diff(cap_info["cap_bnd_y4_sq"]["e12"], cap_info["cap_bnd_y3_sq"]["e12"])
    ]
    e24_sq = [edge_out["e24"]["by_ord_sq"][j] + f_ang[j] * cap_info["cap_bnd_y3_sq"]["e24"] for j in range(3)] + [
        edge_out["e24"]["by_ord_sq"][3] + _cap_top_diff(cap_info["cap_bnd_y4_sq"]["e24"], cap_info["cap_bnd_y3_sq"]["e24"])
    ]
    ang48_sq = [edge_out["e48"]["ang_ord_sq"][j] + f_ang[j] * cap_info["cap_bnd_y3_sq"]["ang48"] for j in range(3)] + [
        edge_out["e48"]["ang_ord_sq"][3] + _cap_top_diff(cap_info["cap_bnd_y4_sq"]["ang48"], cap_info["cap_bnd_y3_sq"]["ang48"])
    ]

    # Quotient-trace witness bounds using exact C^infty two-ended collars h_{L48,4} and h_{2*L8,4} (closes P1-C!):
    e8_Y3_q = W_DIR_IV * quotient_witness_norm_iv(e8_sq, 3, h_col_e8, mp.iv.mpf(1), mp.iv.mpf(1), mp.iv.mpf(0), mp.iv.mpf(0), g_max_iv)
    e8_Y4_q = W_DIR_IV * quotient_witness_norm_iv(e8_sq, 4, h_col_e8, mp.iv.mpf(1), mp.iv.mpf(1), mp.iv.mpf(0), mp.iv.mpf(0), g_max_iv)
    inc48_Y3_q = W_DIR_IV * quotient_witness_norm_iv(inc48_sq, 3, h_col_e48, jf_48_lo, jf_48_hi, dk_48_ub, d2k_48_ub, g_max_iv)
    inc48_Y4_q = W_DIR_IV * quotient_witness_norm_iv(inc48_sq, 4, h_col_e48, jf_48_lo, jf_48_hi, dk_48_ub, d2k_48_ub, g_max_iv)

    # 5-line Fubini-Cauchy-Schwarz weighted Slobodeckij bounds on k_b=1 angle channels (e12, e24, ang48)
    e12_Y3_sq, eps_e12_3 = fubini_weighted_slobodeckij_sq_ub(e12_sq, 3)
    e24_Y3_sq, eps_e24_3 = fubini_weighted_slobodeckij_sq_ub(e24_sq, 3)
    ang48_Y3_sq, eps_ang48_3 = fubini_weighted_slobodeckij_sq_ub(ang48_sq, 3)
    e12_Y4_sq, eps_e12_4 = fubini_weighted_slobodeckij_sq_ub(e12_sq, 4)
    e24_Y4_sq, eps_e24_4 = fubini_weighted_slobodeckij_sq_ub(e24_sq, 4)
    ang48_Y4_sq, eps_ang48_4 = fubini_weighted_slobodeckij_sq_ub(ang48_sq, 4)

    # Combine with pinned Gate 20A-2A 2D interior & volume residuals!
    b3_2a = cert2a["residuals_equilibrated"]["breakdown_Y3"]
    b4_2a = cert2a["residuals_equilibrated"]["breakdown_Y4"]
    vol_w = mp.iv.mpf(b3_2a["vol_weighted"])
    f1_y3 = mp.iv.mpf(b3_2a["F1_int"])
    f2_y3 = mp.iv.mpf(b3_2a["F2_int"])
    f1_y4 = mp.iv.mpf(b4_2a["F1_int"])
    f2_y4 = mp.iv.mpf(b4_2a["F2_int"])

    Y0_3_s20v3 = mp.iv.sqrt(
        vol_w ** 2 + f1_y3 ** 2 + f2_y3 ** 2
        + e12_Y3_sq + e24_Y3_sq + ang48_Y3_sq
        + e8_Y3_q ** 2 + inc48_Y3_q ** 2
    )
    Y0_4_s20v3 = mp.iv.sqrt(
        vol_w ** 2 + f1_y4 ** 2 + f2_y4 ** 2
        + e12_Y4_sq + e24_Y4_sq + ang48_Y4_sq
        + e8_Y4_q ** 2 + inc48_Y4_q ** 2
    )

    # 6. Exact 169-bit + 106-bit D^4 / D^5 h_sm bounds across all zones (using d5_cert computed above!)
    M_h0_d4_wt_all = iv_max_hi(
        mp.iv.mpf(d5_cert["M_ltps_d4_wt_ub"]),
        iv_max_hi(mp.iv.mpf(float(pol_s6_max[9])), mp.iv.mpf(bulk_d4_ub) * (R0_IV ** mp.iv.mpf("2.36"))),
    )
    M_hsm_d4_wt_all = iv_max_hi(
        mp.iv.mpf(d5_cert["M_ltps_d4_wt_ub"]),
        iv_max_hi(mp.iv.mpf(float(pol_s6_max[10])), mp.iv.mpf(bulk_d4_ub) * (R0_IV ** mp.iv.mpf("2.36"))),
    )

    # 7. Exact 169-bit Smooth-Frame Dihedral Angle Deviation Certificate along e48 (closes Audit Note N5!):
    #    For h_0, |N_{1b} + N_{1a} + N_2| <= ang48_linf_ub (pinned in Gate 20A-2A).
    #    For smooth frame h_sm = h_0 - delta_h, |N_sm - N_0| <= |grad(delta_h)| <= D1_dh_ub on every sheet,
    #    so |N_{1b}^sm + N_{1a}^sm + N_2^sm| <= ang48_linf_ub + 3 * D1_dh_ub := eps_ang_sm!
    #    Since |N_i^sm| = 1 and |N_a + N_b + N_c| <= eps, each pairwise dot product satisfies
    #      |N_i . N_j + 1/2| <= eps + 0.5 * eps^2 => |sin(theta_{ij}) - sqrt(3)/2| <= (2/sqrt(3)) * (eps + 0.5*eps^2),
    #    giving an exact interval bound on the dihedral ratio sin(theta_{1b,1a}^sm) / sin(theta_{2,1a}^sm) = 1 + delta_dih!
    ang48_linf_0 = mp.iv.mpf(cert2a["residuals_equilibrated"]["Linf_ub"]["ang48"])
    d1_dh_iv = mp.iv.mpf(float(pol_s6_max[5]))
    eps_ang_sm = ang48_linf_0 + mp.iv.mpf(3) * d1_dh_iv
    d_cos_sm = eps_ang_sm + mp.iv.mpf("0.5") * (eps_ang_sm ** 2)
    s3_half = mp.iv.sqrt(mp.iv.mpf(3)) / mp.iv.mpf(2)
    sin_lo_sm = mp.iv.sqrt(mp.iv.mpf(1) - (mp.iv.mpf("0.5") + d_cos_sm) ** 2)
    sin_hi_sm = mp.iv.sqrt(mp.iv.mpf(1) - (mp.iv.mpf("0.5") - d_cos_sm) ** 2)
    dih_ratio_ub = sin_hi_sm / sin_lo_sm
    dih_dev_0_ub = dih_ratio_ub - mp.iv.mpf(1)
    assert dih_dev_0_ub.b < mp.mpf("1e-7"), f"Smooth-frame dihedral deviation too large: {dih_dev_0_ub}"

    gate_pass = (
        f64_up(Y0_3_s20v3) <= 3.0e-12
        and f64_up(Y0_4_s20v3) <= 1.0e-10
        and float(pol_s6_max[5]) < 1.0e-4
        and slaved_jet_cert["exact_log_free_cancellation"]
    )

    cert = {
        "schema": "spec_s20v4_gate20a2a_supplement_certificate_v1",
        "spec": "docs/specs/S20v4_certified_curved_a15_diffeo_smooth_collar_theorem.md",
        "gate": "Gate 20A-2A Supplement (Spec S20v4)",
        "status": "PASS" if gate_pass else "FAIL",
        "wall_seconds": round(time.time() - t_start, 2),
        "input_sha256": {
            "surrogate_json": surr_sha,
            "ltps_json": ltps_sha,
            "gate20a2a_bulk_certificate": g2a_sha,
        },
        "parameters": {
            "R0": 0.14, "gamma": 2.75, "w_vol": 20.0, "w_dir": 3.0,
            "h0": 0.135, "c_ang": 0.95,
        },
        "s6_selftest_status": {
            "g20a2a_selftest": True,
            "s20v4_s6_selftest": True,
            "s20v4_hsm_continuity_selftest": True,
        },
        "k4_slaved_jet_cancellation_cert": slaved_jet_cert,
        "residuals_s20v4": {
            "Y0_3_s20v4_ub": f64_up(Y0_3_s20v3),
            "Y0_4_s20v4_ub": f64_up(Y0_4_s20v3),
            "breakdown_Y3": {
                "vol_weighted": f64_up(vol_w),
                "F1_int": f64_up(f1_y3),
                "F2_int": f64_up(f2_y3),
                "e12_fubini": f64_up(mp.iv.sqrt(e12_Y3_sq)),
                "e24_fubini": f64_up(mp.iv.sqrt(e24_Y3_sq)),
                "ang48_fubini": f64_up(mp.iv.sqrt(ang48_Y3_sq)),
                "e8_quotient_witness": f64_up(e8_Y3_q),
                "inc48_quotient_witness": f64_up(inc48_Y3_q),
            },
            "breakdown_Y4": {
                "vol_weighted": f64_up(vol_w),
                "F1_int": f64_up(f1_y4),
                "F2_int": f64_up(f2_y4),
                "e12_fubini": f64_up(mp.iv.sqrt(e12_Y4_sq)),
                "e24_fubini": f64_up(mp.iv.sqrt(e24_Y4_sq)),
                "ang48_fubini": f64_up(mp.iv.sqrt(ang48_Y4_sq)),
                "e8_quotient_witness": f64_up(e8_Y4_q),
                "inc48_quotient_witness": f64_up(inc48_Y4_q),
            },
            "raw_edge_sqrt_e_j": {
                "e8":    [f64_up(mp.iv.sqrt(x)) for x in e8_sq],
                "inc48": [f64_up(mp.iv.sqrt(x)) for x in inc48_sq],
                "e12":   [f64_up(mp.iv.sqrt(x)) for x in e12_sq],
                "e24":   [f64_up(mp.iv.sqrt(x)) for x in e24_sq],
                "ang48": [f64_up(mp.iv.sqrt(x)) for x in ang48_sq],
            },
            "fubini_eps_used": {
                "Y3": {"e12": eps_e12_3, "e24": eps_e24_3, "ang48": eps_ang48_3},
                "Y4": {"e12": eps_e12_4, "e24": eps_e24_4, "ang48": eps_ang48_4},
            },
            "smooth_collar_e48": {
                "L_full_lo": f64_dn(L48_iv),
                "L_full_hi": f64_up(L48_iv),
                "h_rat_lo_lb": f64_dn(h_col_e48["h_rat_lo"]),
                "h_rat_hi_ub": f64_up(h_col_e48["h_rat_hi"]),
                "max_h_ub": f64_up(h_col_e48["max_h_ub"]),
                "midpoint_dh_abs_ub": h_col_e48["midpoint_dh_abs_ub"],
                "q_hsm_ub": [f64_up(x) for x in h_col_e48["q_hsm"]],
                "jf_48_lo_lb": f64_dn(jf_48_lo),
                "jf_48_hi_ub": f64_up(jf_48_hi),
                "dk_48_ub": f64_up(dk_48_ub),
                "d2k_48_ub": f64_up(d2k_48_ub),
            },
            "smooth_collar_e8": {
                "L_full_lo": f64_dn(L8_full_iv),
                "L_full_hi": f64_up(L8_full_iv),
                "h_rat_lo_lb": f64_dn(h_col_e8["h_rat_lo"]),
                "h_rat_hi_ub": f64_up(h_col_e8["h_rat_hi"]),
                "max_h_ub": f64_up(h_col_e8["max_h_ub"]),
                "midpoint_dh_abs_ub": h_col_e8["midpoint_dh_abs_ub"],
                "q_hsm_ub": [f64_up(x) for x in h_col_e8["q_hsm"]],
            },
        },
        "smooth_frame_dihedral_n5_cert": {
            "ang48_linf_surr_ub": f64_up(ang48_linf_0),
            "eps_ang_sm_ub": f64_up(eps_ang_sm),
            "sin_theta_lo_lb": f64_dn(sin_lo_sm),
            "sin_theta_hi_ub": f64_up(sin_hi_sm),
            "dih_ratio_ub": f64_up(dih_ratio_ub),
            "dih_dev_0_ub": f64_up(dih_dev_0_ub),
        },
        "corner_6d_edge_diffs": {
            "C_dq_6d_r_le_0p065_ub": f64_up(C_dq_6d),
            "C_dkg_6d_r_le_0p065_ub": f64_up(C_dkg_6d),
        },
        "smooth_frame_s6_cert": {
            "delta_h_unweighted_ub": [float(pol_s6_max[k]) for k in range(5)],
            "delta_h_kondratiev_mult_ub": {
                "D1_dh_ub": float(pol_s6_max[5]),
                "r_D2_dh_ub": float(pol_s6_max[6]),
                "r2_D3_dh_ub": float(pol_s6_max[7]),
                "r3_D4_dh_ub": float(pol_s6_max[8]),
            },
            "M_h0_D4_r236_all_ub": f64_up(M_h0_d4_wt_all),
            "M_hsm_D4_r236_all_ub": f64_up(M_hsm_d4_wt_all),
            "M_hsm_D3_r136_polar_ub": f64_up(M136_s6),
            "M_bulk_D3_ub": bulk_d3_ub,
            "M_bulk_D4_ub": bulk_d4_ub,
            "M_bulk_D5_wt_ub": bulk_d5_wt_ub,
            "M_bulk_coons_min_J_lb": bulk_min_J,
            "d5_markov_ltps": d5_cert,
        },
    }

    OUT_JSON.write_text(json.dumps(cert, indent=2) + "\n")
    print("\n" + "=" * 80)
    print(f"SPEC S20v4 GATE 20A-2A SUPPLEMENT VERDICT: {cert['status']} ({cert['wall_seconds']:.1f}s)")
    print(f"  Y0_3_s20v4 <= {f64_up(Y0_3_s20v3):.4e} (target <= 3.0e-12)")
    print(f"    breakdown: {cert['residuals_s20v4']['breakdown_Y3']}")
    print(f"  Y0_4_s20v4 <= {f64_up(Y0_4_s20v3):.4e} (target <= 1.0e-10)")
    print(f"  S_6 delta_h mult bounds: {cert['smooth_frame_s6_cert']['delta_h_kondratiev_mult_ub']}")
    print(f"  N5 smooth-frame dihedral ratio <= {f64_up(dih_ratio_ub):.12f} (dev <= {f64_up(dih_dev_0_ub):.3e})")
    print(f"  M_h0_D4_wt <= {f64_up(M_h0_d4_wt_all):.3f}, M_hsm_D5_wt <= {d5_cert['M_hsm_d5_wt_all_ub']:.3e}")
    print(f"  Saved -> {OUT_JSON}")
    print("=" * 80, flush=True)
    assert gate_pass, "Spec S20v4 Gate 20A-2A Supplement FAILED!"


if __name__ == "__main__":
    main()
