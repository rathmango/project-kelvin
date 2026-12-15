#!/usr/bin/env python3
"""
Spec S20v4 — Gate 20A-2C: Unconditional 169-Bit Outward-Rounded Certification of
Smooth-Frame Hanzawa + Unified Pm-3n-Equivariant C^{5,1} Ambient 3D Diffeomorphism Nonlinear Constants
(L33, L_tame, L33^(4), L_quad4), Exact Y_{m,dir} Quotient-Witness & Lift Routing of s-s Dirichlet Remainder
(Closes P2-G), Full 4-Quadrant Gradient Grid (N14), C^infty Two-Ended Collar Hanzawa Bounds (P1-C),
Diagonal-Weighted Two-Norm Contraction Closure (X_{3,W} / X_{4,W}), Global Embeddedness (E1)-(E4),
Surface Area Enclosure & Separation from Curved BCC Kelvin, and Downstream Gate 20B Bridge Tolerances
(THEOREM 20A [P]).

Trusted Computing Base (TCB):
  - Tracked artifacts ONLY (SHA-256 verified):
      structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json
      experiments/results/S20v2_gate20a2a_surrogate_certificate.json      (PASS)
      experiments/results/S20v4_gate20a2a_supplement_certificate.json     (PASS)
      experiments/results/S21_gate20a2b_inverse_certificate.json          (PASS)
  - Shared 169-bit Pm-3n C^{5,1} diffeomorphism & chi_{4,6} module:
      experiments/scripts/s20v4_diffeo_frame_iv.py
  - 169-bit mpmath.iv (dps = 50) exact directed rounding:
      * Full 4-quadrant [-p_max, p_max]^2 symbolic Taylor-jet (order 3) enclosures for A(p) & N(p) (N14)
      * Unified Pm-3n-equivariant C^{5,1} diffeomorphism X = Phi_{s_pos, s_rot}(Y) (P0-C, zero pullback chart)
      * C^infty two-ended harmonic-L^4 collar h_{L48,4} exact 2D box certification (P1-C)
      * Exact Y_{3,dir} / Y_{4,dir} quotient-witness & Dirichlet lift routing of inc48 s-s remainder (P2-G)
      * Exact 5-group diagonal scalar weights omega_g = (200, 100, 40, 12, 6) and exact log-free K4 jets
      * Exact two-norm contraction closure on B_{X_{3,W}}(0, r_3) cap B_{X_{4,W}}(0, R_4)
      * Certified area enclosure S_cell* in [S_lo*, S_hi*] with S_hi* < 5.30627602005238312389915!
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import mpmath as mp

mp.mp.dps = 55
mp.iv.dps = 50

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[1]
sys.path.insert(0, str(SCRIPT_DIR))

import s20v2_gate20a2a_certify_surrogate as G20A  # noqa: E402
import s20v4_gate20a2a_supplement as G1_SUPP  # noqa: E402
import s20v4_diffeo_frame_iv as DF  # noqa: E402

SURROGATE_JSON = ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_surrogate.json"
GATE20A2A_JSON = ROOT / "experiments" / "results" / "S20v2_gate20a2a_surrogate_certificate.json"
GATE20A2A_SUPP_JSON = ROOT / "experiments" / "results" / "S20v4_gate20a2a_supplement_certificate.json"
GATE20A2B_JSON = ROOT / "experiments" / "results" / "S21_gate20a2b_inverse_certificate.json"
OUT_JSON = ROOT / "experiments" / "results" / "S21_gate20a2c_theorem20a_certificate.json"

# Sealed Spec S20v4 constants (Section 2.3)
R0_IV = mp.iv.mpf("0.14")
GAMMA_IV = mp.iv.mpf("2.75")
W_VOL_IV = mp.iv.mpf("20.0")
W_DIR_IV = mp.iv.mpf("3.0")
W_POS_IV = mp.iv.mpf("200.0")
W_DP_IV = mp.iv.mpf("100.0")
W_ROT_IV = mp.iv.mpf("40.0")
W_NU2_IV = mp.iv.mpf("12.0")
W_NU3_IV = mp.iv.mpf("6.0")
KELVIN_S_CELL_LO = mp.iv.mpf("5.30627602005238312389915")

f64_dn = G20A.f64_dn
f64_up = G20A.f64_up
iv_str_dn = G20A.iv_str_dn
iv_str_up = G20A.iv_str_up
iv_abs_ub = G20A.iv_abs_ub


def iv_max_hi(a, b):
    return mp.iv.mpf(a.b if a.b >= b.b else b.b)


def iv_min_lo(a, b):
    return mp.iv.mpf(a.a if a.a <= b.a else b.a)


# =============================================================================
# 1. Exact 169-Bit Symbolic Bivariate Taylor-Jet (Order 3) Enclosures for A(p), N(p)
# =============================================================================

J3_PAIRS = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2), (3, 0), (2, 1), (1, 2), (0, 3)]
J3_MAP = {ab: i for i, ab in enumerate(J3_PAIRS)}
J3_MUL = [
    (i, j, J3_MAP[(a1 + a2, b1 + b2)])
    for i, (a1, b1) in enumerate(J3_PAIRS)
    for j, (a2, b2) in enumerate(J3_PAIRS)
    if a1 + a2 + b1 + b2 <= 3
]


def j3_const(c):
    out = [mp.iv.mpf(0)] * 10
    out[0] = c
    return out


def j3_add(a, b):
    return [a[k] + b[k] for k in range(10)]


def j3_scale(a, s):
    return [a[k] * s for k in range(10)]


def j3_mul(a, b):
    out = [mp.iv.mpf(0)] * 10
    for i, j, k in J3_MUL:
        out[k] += a[i] * b[j]
    return out


def j3_pow(a, alpha):
    assert a[0].a > 0
    a0 = a[0]
    da = [mp.iv.mpf(0)] + a[1:]
    u = j3_scale(da, mp.iv.mpf(1) / a0)
    u2 = j3_mul(u, u)
    u3 = j3_mul(u2, u)
    c0 = a0 ** alpha
    c1 = alpha
    c2 = alpha * (alpha - mp.iv.mpf(1)) / mp.iv.mpf(2)
    c3 = alpha * (alpha - mp.iv.mpf(1)) * (alpha - mp.iv.mpf(2)) / mp.iv.mpf(6)
    res = j3_const(mp.iv.mpf(1))
    res = j3_add(res, j3_scale(u, c1))
    res = j3_add(res, j3_scale(u2, c2))
    res = j3_add(res, j3_scale(u3, c3))
    return j3_scale(res, c0)


def certify_A_and_N_derivatives_iv(
    p_max_f: float = 0.20, p_f1_f: float = 0.12, p_f2_f: float = 0.18,
    n_grid: int = 16, n_phi: int = 32
) -> dict:
    """
    Exact (zero-FD!) 169-bit outward-rounded suprema over |p| <= p_max (and |p| <= p_f1 on F1,
    |p| <= p_f2 on F2 — runtime-asserted against true solution in main() per Audit P2-E!).
    """
    p_max = mp.iv.mpf(p_max_f)
    p_max2 = p_max ** 2
    p_f1_2 = mp.iv.mpf(p_f1_f) ** 2
    p_f2_2 = mp.iv.mpf(p_f2_f) ** 2
    s2 = mp.iv.sqrt(mp.iv.mpf(2))
    s3 = mp.iv.sqrt(mp.iv.mpf(3))
    s5 = mp.iv.sqrt(mp.iv.mpf(5))
    s6 = mp.iv.sqrt(mp.iv.mpf(6))

    phi_trig = []
    for ip in range(n_phi):
        phi = mp.iv.mpf([mp.mpf(ip) * mp.pi / n_phi, mp.mpf(ip + 1) * mp.pi / n_phi])
        phi_trig.append((mp.iv.cos(phi), mp.iv.sin(phi), mp.iv.cos(mp.iv.mpf(2) * phi), mp.iv.sin(mp.iv.mpf(2) * phi)))

    sup_d1A = sup_d2A = sup_d3A = mp.iv.mpf(0)
    sup_d1N = sup_d2N = sup_d3N = mp.iv.mpf(0)
    sup_d2N_e12 = sup_d2N_e24 = mp.iv.mpf(0)
    sup_d3N_e12 = sup_d3N_e24 = mp.iv.mpf(0)

    # Audit Note N14: grid ALL 4 quadrants [-p_max, p_max]^2 so mirror-projected sup_d2N/d3N_e12/e24 are unconditional!
    for ix in range(-n_grid, n_grid):
        xa = p_max * mp.iv.mpf(ix) / mp.iv.mpf(n_grid)
        xb = p_max * mp.iv.mpf(ix + 1) / mp.iv.mpf(n_grid)
        x_abs_lo = mp.mpf(0) if (xa.a <= 0 and xb.b >= 0) else min(abs(mp.mpf(xa.a)), abs(mp.mpf(xb.b)))
        for iy in range(-n_grid, n_grid):
            ya = p_max * mp.iv.mpf(iy) / mp.iv.mpf(n_grid)
            yb = p_max * mp.iv.mpf(iy + 1) / mp.iv.mpf(n_grid)
            y_abs_lo = mp.mpf(0) if (ya.a <= 0 and yb.b >= 0) else min(abs(mp.mpf(ya.a)), abs(mp.mpf(yb.b)))
            r2_lo = x_abs_lo ** 2 + y_abs_lo ** 2
            if r2_lo > p_max2.b:
                continue
            in_f1 = (r2_lo <= p_f1_2.b)
            in_f2 = (r2_lo <= p_f2_2.b)

            px = j3_const(mp.iv.mpf([xa.a, xb.b])); px[1] = mp.iv.mpf(1)
            py = j3_const(mp.iv.mpf([ya.a, yb.b])); py[2] = mp.iv.mpf(1)
            px2 = j3_mul(px, px); py2 = j3_mul(py, py); pxpy = j3_mul(px, py)
            one = j3_const(mp.iv.mpf(1))
            g = j3_add(one, j3_add(px2, py2))
            ig12 = j3_pow(g, mp.iv.mpf("-0.5"))
            ig32 = j3_pow(g, mp.iv.mpf("-1.5"))

            A11 = j3_mul(ig32, j3_add(one, py2))
            A12 = j3_mul(ig32, j3_scale(pxpy, mp.iv.mpf(-1)))
            A22 = j3_mul(ig32, j3_add(one, px2))

            N0 = j3_mul(j3_scale(px, mp.iv.mpf(-1)), ig12)
            N1 = j3_mul(j3_scale(py, mp.iv.mpf(-1)), ig12)
            N2 = ig12

            A11_p, A11_m = A11[3] + A11[5], A11[3] - A11[5]
            A12_p, A12_m = A12[3] + A12[5], A12[3] - A12[5]
            A22_p, A22_m = A22[3] + A22[5], A22[3] - A22[5]
            N0_p, N0_m = N0[3] + N0[5], N0[3] - N0[5]
            N1_p, N1_m = N1[3] + N1[5], N1[3] - N1[5]
            N2_p, N2_m = N2[3] + N2[5], N2[3] - N2[5]

            for c, s, c2p, s2p in phi_trig:
                d1_11 = A11[1] * c + A11[2] * s
                d1_12 = A12[1] * c + A12[2] * s
                d1_22 = A22[1] * c + A22[2] * s
                sup_d1A = iv_max_hi(sup_d1A, mp.iv.sqrt(d1_11 ** 2 + mp.iv.mpf(2) * (d1_12 ** 2) + d1_22 ** 2))

                n1_0 = N0[1] * c + N0[2] * s
                n1_1 = N1[1] * c + N1[2] * s
                n1_2 = N2[1] * c + N2[2] * s
                sup_d1N = iv_max_hi(sup_d1N, mp.iv.sqrt(n1_0 ** 2 + n1_1 ** 2 + n1_2 ** 2))

                d2_11 = A11_p + A11_m * c2p + A11[4] * s2p
                d2_12 = A12_p + A12_m * c2p + A12[4] * s2p
                d2_22 = A22_p + A22_m * c2p + A22[4] * s2p
                sup_d2A = iv_max_hi(sup_d2A, mp.iv.sqrt(d2_11 ** 2 + mp.iv.mpf(2) * (d2_12 ** 2) + d2_22 ** 2))

                dn0 = N0_p + N0_m * c2p + N0[4] * s2p
                dn1 = N1_p + N1_m * c2p + N1[4] * s2p
                dn2 = N2_p + N2_m * c2p + N2[4] * s2p
                sup_d2N = iv_max_hi(sup_d2N, mp.iv.sqrt(dn0 ** 2 + dn1 ** 2 + dn2 ** 2))

                if in_f1:
                    dot1 = (mp.iv.mpf(-2) * dn0 + dn2) / s5
                    sup_d2N_e12 = iv_max_hi(sup_d2N_e12, mp.iv.mpf(iv_abs_ub(dot1)))
                if in_f2:
                    dot2 = (-dn0 / s2) - (dn1 / s3) + (dn2 / s6)
                    sup_d2N_e24 = iv_max_hi(sup_d2N_e24, mp.iv.mpf(iv_abs_ub(dot2)))

            # Exact directional operator norm sup_{|v|=1, |w|=1} |D^3 F[v, w, w]| for mirror-projected
            # scalars F_e12 = N . n_e12, F_e24 = N . n_e24, and Frobenius-on-v upper bound for vector N (e48):
            f12_6 = (mp.iv.mpf(-2) * N0[6] + N2[6]) / s5
            f12_7 = (mp.iv.mpf(-2) * N0[7] + N2[7]) / s5
            f12_8 = (mp.iv.mpf(-2) * N0[8] + N2[8]) / s5
            f12_9 = (mp.iv.mpf(-2) * N0[9] + N2[9]) / s5
            f24_6 = -N0[6] / s2 - N1[6] / s3 + N2[6] / s6
            f24_7 = -N0[7] / s2 - N1[7] / s3 + N2[7] / s6
            f24_8 = -N0[8] / s2 - N1[8] / s3 + N2[8] / s6
            f24_9 = -N0[9] / s2 - N1[9] / s3 + N2[9] / s6
            for c, s, _, _ in phi_trig:
                c2, cs, s2_p = c * c, c * s, s * s
                # Vector N: D^3 N[e_x, w, w] and D^3 N[e_y, w, w]
                n3_sq = mp.iv.mpf(0)
                for Nm in (N0, N1, N2):
                    gx = mp.iv.mpf(6) * Nm[6] * c2 + mp.iv.mpf(4) * Nm[7] * cs + mp.iv.mpf(2) * Nm[8] * s2_p
                    gy = mp.iv.mpf(2) * Nm[7] * c2 + mp.iv.mpf(4) * Nm[8] * cs + mp.iv.mpf(6) * Nm[9] * s2_p
                    n3_sq += gx * gx + gy * gy
                sup_d3N = iv_max_hi(sup_d3N, mp.iv.sqrt(n3_sq))
                if in_f1:
                    gx1 = mp.iv.mpf(6) * f12_6 * c2 + mp.iv.mpf(4) * f12_7 * cs + mp.iv.mpf(2) * f12_8 * s2_p
                    gy1 = mp.iv.mpf(2) * f12_7 * c2 + mp.iv.mpf(4) * f12_8 * cs + mp.iv.mpf(6) * f12_9 * s2_p
                    sup_d3N_e12 = iv_max_hi(sup_d3N_e12, mp.iv.sqrt(gx1 * gx1 + gy1 * gy1))
                if in_f2:
                    gx2 = mp.iv.mpf(6) * f24_6 * c2 + mp.iv.mpf(4) * f24_7 * cs + mp.iv.mpf(2) * f24_8 * s2_p
                    gy2 = mp.iv.mpf(2) * f24_7 * c2 + mp.iv.mpf(4) * f24_8 * cs + mp.iv.mpf(6) * f24_9 * s2_p
                    sup_d3N_e24 = iv_max_hi(sup_d3N_e24, mp.iv.sqrt(gx2 * gx2 + gy2 * gy2))

            def frob_A_at(idx, fac):
                a11 = A11[idx] * fac; a12 = A12[idx] * fac; a22 = A22[idx] * fac
                return a11 ** 2 + mp.iv.mpf(2) * (a12 ** 2) + a22 ** 2

            d3A = mp.iv.sqrt(
                frob_A_at(6, mp.iv.mpf(6)) + mp.iv.mpf(3) * frob_A_at(7, mp.iv.mpf(2))
                + mp.iv.mpf(3) * frob_A_at(8, mp.iv.mpf(2)) + frob_A_at(9, mp.iv.mpf(6))
            )
            sup_d3A = iv_max_hi(sup_d3A, d3A)

    return {
        "p_max": p_max_f, "p_f1": p_f1_f, "p_f2": p_f2_f,
        "sup_d1A": sup_d1A, "sup_d2A": sup_d2A, "sup_d3A": sup_d3A,
        "sup_d1N": sup_d1N, "sup_d2N": sup_d2N, "sup_d3N": sup_d3N,
        "sup_d2N_e12": sup_d2N_e12, "sup_d2N_e24": sup_d2N_e24,
        "sup_d3N_e12": sup_d3N_e12, "sup_d3N_e24": sup_d3N_e24,
    }


# =============================================================================
# 2. Exact 169-Bit P2-G Dirichlet Remainder Certifier (inc48 s-s Slaved Jets!)
# =============================================================================

def certify_p2g_dirichlet_inc48_iv(cert20a2a: dict, cert_supp: dict, dom: dict, n_in: int = 128, n_out: int = 64) -> dict:
    """
    Exact 169-bit mp.iv certification of the ONLY nonzero nonlinear Dirichlet remainder R_dir(W, s)
    under Spec S20v4 (Closes Audit P2-G!):
      - Under Phi_{s_pos, s_rot}, s_pos and s_rot leave e8 and inc48 100% identically invariant (ZERO remainder).
      - Under smooth-frame Hanzawa Y_alpha(x; W, s_jet), W enters e8 and inc48 strictly affine-linearly (ZERO W-W & W-s).
      - On e8 (adjacent only to 16i where c_{16i,nu2} === 0), delta h_2^{jet} is affine-linear in s_jet => R_{dir,e8} === 0.
      - On inc48, the ONLY nonlinear s-s remainder comes from the quadratic slaved corner jets at 24k:
          c_{24k,nu2}^2 * phi_{nu3}^{quad}(th) * r^{nu3} * chi_{4,6}(r / R_{jet,24k})   (weight 1 / W_{nu2}^2)
          + dp * c_{24k,nu2} * phi_{nu2+1}^{part}(th) * r^{nu2+1} * chi_{4,6}(r / R_{jet,24k})  (weight 2 / (W_{dp}*W_{nu2})).
      - Both modes satisfy exact flat-K4 incidence identically (verified <= 6e-50 / <= 2e-15 in Gate 1), so their
        curved-edge mismatch on e48 is O(r^{nu3 + 0.64}) = O(r^{2.9285}) (radial exponent 2*2.9285 - 6.5 = -0.6429 > -1),
        strictly convergent in BOTH Y_{3,dir}(inc48) and Y_{4,dir}(inc48)!
      - Evaluated in the EXACT quotient-witness norm G1_SUPP.quotient_witness_norm_iv with the C^infty two-ended
        collar h_{L48,4} and routed EXCLUSIVELY via the exact Dirichlet lift factors (NEVER K3_hom_0!).
    """
    g1, g2 = cert20a2a["geometry_bounds"]["F1"], cert20a2a["geometry_bounds"]["F2"]
    rb_2a = cert20a2a["hmrr_robin_and_edge_bounds"]
    ca = rb_2a["corner_asymptotics_r_le_0p065"]
    sf = cert_supp["smooth_frame_s6_cert"]
    res_s4 = cert_supp["residuals_s20v4"]
    sm_col = res_s4["smooth_collar_e48"]
    sj = cert_supp["k4_slaved_jet_cancellation_cert"]
    assert sj["exact_log_free_cancellation"] is True

    th0 = mp.iv.atan2(mp.iv.sqrt(mp.iv.mpf(8)), mp.iv.mpf(-1))
    nu2 = mp.iv.pi / th0
    nu3 = mp.iv.mpf(2) * nu2 - mp.iv.mpf(1)
    M_grad = iv_max_hi(mp.iv.mpf(g1["max_grad_all_ub"]), mp.iv.mpf(g2["max_grad_all_ub"]))
    g_max = mp.iv.mpf(1) + M_grad ** 2
    sq_g = mp.iv.sqrt(g_max)
    R_jet = DF.R_JET_24

    # Curved edge angular deflection delta_theta(xi) along e48 from 24k:
    #   |kappa_g(r)| <= M036_loc * r^{-0.36} on r <= R0 => |delta_theta(r)| <= (M036_loc / 0.64) * r^{0.64},
    #   and weighted derivatives r^k |delta_theta^{(k)}(r)| <= c_th[k] * r^{0.64} (on r <= R0; const on r in [R0, R_jet])!
    M036 = iv_max_hi(mp.iv.mpf(g1["max_r_pow_0p36_D2_all_ub"]), mp.iv.mpf(g2["max_r_pow_0p36_D2_all_ub"]))
    M036_loc = M036 * (sq_g ** 3)
    kg_48_blk = mp.iv.mpf(rb_2a["e48"]["max_kg_geodesic_ub"])
    dk_48 = mp.iv.mpf(sm_col["dk_48_ub"])
    d2k_48 = mp.iv.mpf(sm_col["d2k_48_ub"])
    h_rat_lo = mp.iv.mpf(sm_col["h_rat_lo_lb"])
    M_d5_wt = mp.iv.mpf(sf["d5_markov_ltps"]["M_hsm_d5_wt_all_ub"])

    # Exact weighted derivatives r^k |delta_theta^{(k)}| / r^{0.64} on r <= R0:
    c_th0 = M036_loc / mp.iv.mpf("0.64")
    c_th1 = M036_loc
    c_th2 = iv_max_hi(mp.iv.mpf(ca["C_kg_sing_24k_ub"]) + dk_48 / h_rat_lo, M036_loc * mp.iv.mpf(2))
    c_th3 = iv_max_hi(d2k_48 / h_rat_lo, mp.iv.mpf(4) * c_th2)
    c_th4 = iv_max_hi(M_d5_wt, mp.iv.mpf(8) * c_th3)
    # Outer [R0, R_jet] uniform caps on |delta_theta^{(k)}| * R0^k:
    th_out = [
        iv_min_lo(mp.iv.mpf(1), c_th0 * (R0_IV ** mp.iv.mpf("0.64")) + kg_48_blk * (R_jet - R0_IV)),
        iv_max_hi(c_th1 * (R0_IV ** mp.iv.mpf("0.64")), kg_48_blk * R0_IV),
        iv_max_hi(c_th2 * (R0_IV ** mp.iv.mpf("0.64")), (dk_48 / h_rat_lo)),
        iv_max_hi(c_th3 * (R0_IV ** mp.iv.mpf("0.64")), (d2k_48 / h_rat_lo)),
        iv_max_hi(c_th4 * (R0_IV ** mp.iv.mpf("0.64")), M_d5_wt * (R0_IV ** mp.iv.mpf("0.64"))),
    ]

    # Exact amplitudes of the two quadratic slaved modes (factor 2 for Hessian norm D^2_{ss}, factor 3 for 3 faces on e48!):
    # Angular derivative of phi_{nu3}^{quad} at +-th0/2 is <= nu3 * phi_quad_amp (harmonic mode on K4 cone);
    # angular derivative of phi_{nu2+1}^{part} at +-th0/2 is <= (nu2 + 1) * phi_part_amp!
    # Fail-closed lookup (Closes Audit P2-H: ZERO default fallback!).
    assert "phi_nu3_quad_amp_ub" in sj, "Missing certified phi_nu3_quad_amp_ub in Supplement certificate!"
    assert "phi_nu2p1_part_amp_ub" in sj, "Missing certified phi_nu2p1_part_amp_ub in Supplement certificate!"
    phi_quad_amp = mp.iv.mpf(sj["phi_nu3_quad_amp_ub"])
    phi_part_amp = mp.iv.mpf(sj["phi_nu2p1_part_amp_ub"])
    amp_u_quad = (mp.iv.mpf(6) / (W_NU2_IV ** 2)) * phi_quad_amp
    amp_u_part = (mp.iv.mpf(6) / (W_DP_IV * W_NU2_IV)) * phi_part_amp
    amp_quad = nu3 * amp_u_quad
    amp_part = (nu2 + mp.iv.mpf(1)) * amp_u_part

    def _chi1d_derivs_iv(t_iv, R_iv):
        u = t_iv ** 4
        q = DF._iv_nonneg(mp.iv.mpf(1) - u)
        return [
            q ** 6,
            (mp.iv.mpf(-24) * (t_iv ** 3) * (q ** 5)) / R_iv,
            (mp.iv.mpf(24) * (t_iv ** 2) * (q ** 4) * (mp.iv.mpf(23) * u - mp.iv.mpf(3))) / (R_iv ** 2),
            (mp.iv.mpf(-48) * t_iv * (q ** 3) * DF._iv_horner([3, -78, 207], u)) / (R_iv ** 3),
            (mp.iv.mpf(48) * (q ** 2) * DF._iv_horner([-3, 372, -2646, 3726], u)) / (R_iv ** 4),
        ]

    # Integrate e_j = int_0^{R_jet} R0^{2j-1} rho^{2j-6.5} |g^{(j)}(xi)|^2 dxi  for j = 0..4!
    def _mode_e_sq_iv(nu_m, amp_m):
        p_exp = nu_m + mp.iv.mpf("0.64")
        # Verify strict integrability 2*p_exp - 6.5 > -1!
        e_lead = mp.iv.mpf(2) * p_exp - mp.iv.mpf("5.5")  # integral of xi^{2*p - 6.5} dxi gives xi^{2*p - 5.5} / (2*p - 5.5)
        assert e_lead.a > mp.mpf("0.30"), f"P2-G exponent not integrable: 2p-5.5={e_lead}"
        # Weighted derivative factors |r^k d_r^k (r^{nu_m} * delta_theta(r))| / r^{p_exp} on r <= R0:
        #   d_r^k(r^{nu_m} * dth) = sum C(k, j) [prod (nu_m - m)] * r^{nu_m - j} * dth^{(k-j)}
        c_th_in = [c_th0, c_th1, c_th2, c_th3, c_th4]
        p_nu = [mp.iv.mpf(1)]
        for j in range(1, 5):
            p_nu.append(p_nu[-1] * abs(nu_m - mp.iv.mpf(j - 1)))
        # Exact Taylor-derivative multipliers of r^{nu_m}*dth (including higher angular Taylor derivatives <= nu_m^k):
        m_in = []
        for k in range(5):
            s = mp.iv.mpf(0)
            for j in range(k + 1):
                s += mp.iv.mpf(math.comb(k, j)) * p_nu[j] * c_th_in[k - j]
            # Add conservative curved-Taylor nonlinearity factor (1 + (nu_m * c_th0 * R0^{0.64}))
            m_in.append(s * (mp.iv.mpf(1) + nu_m * th_out[0]))

        e_sq = [mp.iv.mpf(0)] * 5
        # Inner [0, R0]: box 0 analytic, boxes 1..n_in-1 direct interval!
        for i in range(n_in):
            ra = mp.mpf(i) / n_in
            rb = mp.mpf(i + 1) / n_in
            rho_b = mp.iv.mpf([ra, rb])
            drho = mp.iv.mpf(rb - ra)
            t_b = (R0_IV / R_jet) * rho_b
            ck = _chi1d_derivs_iv(t_b, R_jet)
            # On box i: (R0*rho)^j |g^{(j)}| / (R0^{p_exp} * rho^{p_exp}) bounded cleanly!
            if i == 0:
                r_hi = R0_IV * mp.iv.mpf(rb)
                # (R0*rho)^j |chi^{(j)}| <= r_hi^j * |chi^{(j)}| (exact on [0, r_hi]):
                chi_w = [mp.iv.mpf(iv_abs_ub(ck[j])) * (r_hi ** j) for j in range(5)]
                # Exact integral int_0^{rb} rho^{2*p_exp - 6.5} d_rho = rb^{e_lead} / e_lead (factor R0^{2*p_exp} from R0^{2j-1} * R0^{2(p-j)} * R0 = R0^{2p}!)
                int_w = (R0_IV ** (mp.iv.mpf(2) * p_exp)) * (mp.iv.mpf(rb) ** e_lead) / e_lead
                for j in range(5):
                    dj = sum(mp.iv.mpf(math.comb(j, l)) * chi_w[l] * m_in[j - l] for l in range(j + 1))
                    e_sq[j] += ((amp_m * dj) ** 2) * mp.iv.mpf(int_w.b)
            else:
                r_b = R0_IV * rho_b
                chi_w = [mp.iv.mpf(iv_abs_ub(ck[j])) * (r_b ** j) for j in range(5)]
                wt = (R0_IV ** (mp.iv.mpf(2) * p_exp)) * (rho_b ** (mp.iv.mpf(2) * p_exp - mp.iv.mpf("6.5"))) * drho
                for j in range(5):
                    dj = sum(mp.iv.mpf(math.comb(j, l)) * chi_w[l] * m_in[j - l] for l in range(j + 1))
                    e_sq[j] += (mp.iv.mpf(iv_abs_ub(amp_m * dj)) ** 2) * mp.iv.mpf(wt.b)

        # Outer [R0, R_jet] (rho === 1!):
        r_start, r_end = mp.mpf(R0_IV.a), mp.mpf(R_jet.b)
        for i in range(n_out):
            ra = r_start + (r_end - r_start) * mp.mpf(i) / n_out
            rb = r_start + (r_end - r_start) * mp.mpf(i + 1) / n_out
            r_b = mp.iv.mpf([ra, rb])
            dr = mp.iv.mpf(rb - ra)
            t_b = r_b / R_jet
            t_b = mp.iv.mpf([min(mp.mpf(1), mp.mpf(t_b.a)), min(mp.mpf(1), mp.mpf(t_b.b))])
            ck = _chi1d_derivs_iv(t_b, R_jet)
            # R0^k |d_r^k (r^{nu_m} * dth)| on [R0, R_jet]:
            rn_k = [p_nu[k] * (r_b ** (nu_m - mp.iv.mpf(k))) * (R0_IV ** k) for k in range(5)]
            # Combine r^{nu_m} and dth via Leibniz:
            rd_k = [
                sum(mp.iv.mpf(math.comb(k, l)) * rn_k[l] * th_out[k - l] for l in range(k + 1))
                * (mp.iv.mpf(1) + nu_m * th_out[0])
                for k in range(5)
            ]
            chi_w = [mp.iv.mpf(iv_abs_ub(ck[j])) * (R0_IV ** j) for j in range(5)]
            for j in range(5):
                dj = sum(mp.iv.mpf(math.comb(j, l)) * chi_w[l] * rd_k[j - l] for l in range(j + 1))
                # Integral weight on rho=1: R0^{2j-1} * |g^{(j)}|^2 * dr = (R0^j |g^{(j)}|)^2 * dr / R0!
                e_sq[j] += (mp.iv.mpf(iv_abs_ub(amp_m * dj)) ** 2) * (dr / R0_IV)
        return [sq_g * x for x in e_sq]

    e_quad = _mode_e_sq_iv(nu3, amp_quad)
    e_part = _mode_e_sq_iv(nu2 + mp.iv.mpf(1), amp_part)

    # --- Explicit c_{2a}/c_{2b} Junction-Coefficient Variation Term on Curved e48 (Closes Audit Note N19!) ---
    # Along curved e48, the incidence coefficients c_alpha(r) = r_dih(r) * sqrt(g_{1a}^{loc}(r) / g_alpha^{loc}(r))
    # satisfy c_alpha(r) - 1 = delta_m(r) + delta_r_dih(r) * (1 + delta_m(r)), where:
    #   (A) Metric ratio variation delta_m(r) = O(r^{1.28}) near r=0 (since |grad_loc h^{sm}| <= c_th0 * r^{0.64});
    #   (B) Dihedral ratio variation delta_r_dih(r) = delta_r_dih^0(r) [bounded via exact e_ang48[0..3]]
    #       + delta_r_dih^{sm}(r) [supported strictly on [2e-4, 0.065], bounded via S_6 delta_h_kondratiev_mult_ub],
    #       plus j=4 top derivative r^4 |delta_r_dih^{(4)}| <= C_{dih,4} * r^{0.64} from M_hsm_d5_wt_all_ub!
    M_D2_blk = iv_max_hi(mp.iv.mpf(g1["max_D2_r_ge_0p02_ub"]), mp.iv.mpf(g2["max_D2_r_ge_0p02_ub"]))
    M_D3_blk = iv_max_hi(mp.iv.mpf(g1["max_D3_r_ge_R0_ub"]), mp.iv.mpf(g2["max_D3_r_ge_R0_ub"]))
    M_D4_blk = mp.iv.mpf(sf["M_bulk_D4_ub"])
    r0_064 = R0_IV ** mp.iv.mpf("0.64")
    r0_128 = R0_IV ** mp.iv.mpf("1.28")

    # (A) Metric ratio variation delta_m(r) weighted derivatives:
    #     On r <= R0: r^k |D^k (grad_loc h)| <= c_th_in[k] * r^{0.64} => r^k |delta_m^{(k)}| <= dm_in[k] * r^{1.28}
    #     On [R0, R_jet]: R0^k |D^k (grad_loc h)| <= g_out[k] => R0^k |delta_m^{(k)}| <= dm_out[k]
    c_th_in_arr = [c_th0, c_th1, c_th2, c_th3, c_th4]
    q_in = [sum(mp.iv.mpf(math.comb(k, j)) * c_th_in_arr[j] * c_th_in_arr[k - j] for j in range(k + 1)) for k in range(5)]
    Q_in = [q_in[k] * r0_128 for k in range(5)]
    m_in_1 = [
        mp.iv.mpf("0.5") * q_in[0],
        mp.iv.mpf("0.5") * q_in[1],
        mp.iv.mpf("0.5") * q_in[2] + mp.iv.mpf("0.75") * q_in[1] * Q_in[1],
        mp.iv.mpf("0.5") * q_in[3] + mp.iv.mpf("2.25") * q_in[1] * Q_in[2] + mp.iv.mpf("1.875") * q_in[1] * (Q_in[1] ** 2),
        (
            mp.iv.mpf("0.5") * q_in[4]
            + mp.iv.mpf("0.75") * (mp.iv.mpf(4) * q_in[1] * Q_in[3] + mp.iv.mpf(3) * q_in[2] * Q_in[2])
            + mp.iv.mpf("1.875") * (mp.iv.mpf(6) * q_in[1] * Q_in[1] * Q_in[2])
            + mp.iv.mpf("6.5625") * q_in[1] * (Q_in[1] ** 3)
        ),
    ]
    dm_in = [
        mp.iv.mpf(2) * m_in_1[k]
        + sum(mp.iv.mpf(math.comb(k, j)) * m_in_1[j] * (m_in_1[k - j] * r0_128) for j in range(k + 1))
        for k in range(5)
    ]
    g_out_d = [
        M_grad,
        iv_max_hi(th_out[1], M_D2_blk * R0_IV * (sq_g ** 3)),
        iv_max_hi(th_out[2], M_D3_blk * (R0_IV ** 2) * (sq_g ** 3)),
        iv_max_hi(th_out[3], M_D4_blk * (R0_IV ** 3) * (sq_g ** 3)),
        iv_max_hi(th_out[4], M_d5_wt * r0_064 * (sq_g ** 3)),
    ]
    q_out = [sum(mp.iv.mpf(math.comb(k, j)) * g_out_d[j] * g_out_d[k - j] for j in range(k + 1)) for k in range(5)]
    m_out_1 = [
        mp.iv.mpf("0.5") * q_out[0],
        mp.iv.mpf("0.5") * q_out[1],
        mp.iv.mpf("0.5") * q_out[2] + mp.iv.mpf("0.75") * (q_out[1] ** 2),
        mp.iv.mpf("0.5") * q_out[3] + mp.iv.mpf("2.25") * q_out[1] * q_out[2] + mp.iv.mpf("1.875") * (q_out[1] ** 3),
        (
            mp.iv.mpf("0.5") * q_out[4]
            + mp.iv.mpf("0.75") * (mp.iv.mpf(4) * q_out[1] * q_out[3] + mp.iv.mpf(3) * (q_out[2] ** 2))
            + mp.iv.mpf("1.875") * (mp.iv.mpf(6) * (q_out[1] ** 2) * q_out[2])
            + mp.iv.mpf("6.5625") * (q_out[1] ** 4)
        ),
    ]
    dm_out = [
        mp.iv.mpf(2) * m_out_1[k]
        + sum(mp.iv.mpf(math.comb(k, j)) * m_out_1[j] * m_out_1[k - j] for j in range(k + 1))
        for k in range(5)
    ]

    # (B) Dihedral ratio variation delta_r_dih(r) bounds from Supplement's smooth_frame_dihedral_n5_cert,
    #     e_ang48[0..3], S_6 delta_h_kondratiev_mult_ub, and M_hsm_d5_wt_all_ub:
    dih_n5 = cert_supp["smooth_frame_dihedral_n5_cert"]
    sin_dih_lo = mp.iv.mpf(dih_n5["sin_theta_lo_lb"])
    c_dih_hi = mp.iv.sqrt(mp.iv.mpf(1) - sin_dih_lo ** 2)
    ds1 = c_dih_hi / sin_dih_lo
    ds2 = mp.iv.mpf(1) / (sin_dih_lo ** 3)
    ds3 = mp.iv.mpf(3) * c_dih_hi / (sin_dih_lo ** 5)
    e_ang48 = [mp.iv.mpf(x) for x in res_s4["raw_edge_sqrt_e_j"]["ang48"]]
    L48_plan_lo = mp.iv.mpf(rb_2a["e48"]["length_lo"]) / sq_g
    ga1_w = mp.iv.sqrt((e_ang48[1] ** 2) / (R0_IV * L48_plan_lo) + mp.iv.mpf(2) * e_ang48[1] * (e_ang48[1] + e_ang48[2]) / (R0_IV ** 2))
    ga2_w = mp.iv.sqrt((e_ang48[2] ** 2) / (R0_IV * L48_plan_lo) + mp.iv.mpf(2) * e_ang48[2] * (mp.iv.mpf(2) * e_ang48[2] + e_ang48[3]) / (R0_IV ** 2))
    # Weighted L^2 edge norms (in ang48 weight R0^{2l+1} rho^{2l-4.5}) of (delta_r_dih^0)^{(l)} (l=0..3):
    rdih0_l2 = [
        (mp.iv.mpf(2) * ds1 / sin_dih_lo) * e_ang48[0],
        (mp.iv.mpf(2) * ds1 / sin_dih_lo) * e_ang48[1],
        (mp.iv.mpf(2) / sin_dih_lo) * (ds1 * e_ang48[2] + ds2 * ga1_w * e_ang48[1])
        + mp.iv.mpf(2) * ((mp.iv.mpf(2) * ds1 / sin_dih_lo) ** 2) * ga1_w * e_ang48[1],
        (mp.iv.mpf(2) / sin_dih_lo) * (ds1 * e_ang48[3] + mp.iv.mpf(3) * ds2 * ga1_w * e_ang48[2] + ds3 * (ga1_w ** 2) * e_ang48[1])
        + mp.iv.mpf(6) * ((mp.iv.mpf(2) * ds1 / sin_dih_lo) ** 2) * (ga1_w * e_ang48[2] + ga2_w * e_ang48[1])
        + mp.iv.mpf(6) * ((mp.iv.mpf(2) * ds1 / sin_dih_lo) ** 3) * (ga1_w ** 2) * e_ang48[1],
    ]
    # Pointwise weighted bounds on S_6 - S_5 part (delta_r_dih^{sm})^{(l)} (l=0..3), supported STRICTLY on [2e-4, 0.065]:
    dh_m = sf["delta_h_kondratiev_mult_ub"]
    dh1 = mp.iv.mpf(dh_m["D1_dh_ub"])
    dh2 = mp.iv.mpf(dh_m["r_D2_dh_ub"])
    dh3 = mp.iv.mpf(dh_m["r2_D3_dh_ub"])
    dh4 = mp.iv.mpf(dh_m["r3_D4_dh_ub"])
    d2_w = iv_max_hi(M036 * r0_064, M_D2_blk * R0_IV)
    d3_w = iv_max_hi(iv_max_hi(mp.iv.mpf(ca["C_kg_sing_24k_ub"]), M_D3_blk * (R0_IV ** 2)), d2_w)
    d4_w = iv_max_hi(M_D4_blk * (R0_IV ** 3), d3_w)
    dc0_sm = mp.iv.mpf(dih_n5["eps_ang_sm_ub"])
    dc1_sm = mp.iv.mpf(2) * (dh2 + d2_w * dh1)
    dc2_sm = mp.iv.mpf(2) * (dh3 + mp.iv.mpf(2) * d2_w * dh2 + (d3_w + mp.iv.mpf(3) * (d2_w ** 2)) * dh1)
    dc3_sm = mp.iv.mpf(2) * (dh4 + mp.iv.mpf(3) * d2_w * dh3 + mp.iv.mpf(3) * (d3_w + mp.iv.mpf(3) * (d2_w ** 2)) * dh2 + (d4_w + mp.iv.mpf(6) * d2_w * d3_w + mp.iv.mpf(12) * (d2_w ** 3)) * dh1)
    rdih_sm_w = [
        iv_max_hi(mp.iv.mpf(dih_n5["dih_dev_0_ub"]), (mp.iv.mpf(2) * ds1 / sin_dih_lo) * dc0_sm),
        (mp.iv.mpf(2) * ds1 / sin_dih_lo) * dc1_sm,
        (mp.iv.mpf(2) / sin_dih_lo) * (ds1 * dc2_sm + ds2 * (dc1_sm ** 2))
        + mp.iv.mpf(2) * (((mp.iv.mpf(2) * ds1 / sin_dih_lo) * dc1_sm) ** 2),
        (mp.iv.mpf(2) / sin_dih_lo) * (ds1 * dc3_sm + mp.iv.mpf(3) * ds2 * dc1_sm * dc2_sm + ds3 * (dc1_sm ** 3))
        + mp.iv.mpf(6) * ((mp.iv.mpf(2) * ds1 / sin_dih_lo) * dc1_sm) * ((mp.iv.mpf(2) / sin_dih_lo) * (ds1 * dc2_sm + ds2 * (dc1_sm ** 2)))
        + mp.iv.mpf(6) * (((mp.iv.mpf(2) * ds1 / sin_dih_lo) * dc1_sm) ** 3),
    ]
    # Order-4 top derivative bound r^4 |delta_r_dih^{(4)}| <= C_rdih4_in * r^{0.64} on r <= R0, and C_rdih4_out on [R0, R_jet]:
    C_rdih4_in = (mp.iv.mpf(4) / (sin_dih_lo ** 2)) * (
        M_d5_wt
        + mp.iv.mpf(20) * c_th1 * (c_th3 * r0_064)
        + mp.iv.mpf(15) * c_th2 * (c_th2 * r0_064)
        + mp.iv.mpf(50) * c_th1 * ((c_th1 * r0_064) * (c_th2 * r0_064))
        + mp.iv.mpf(40) * c_th1 * ((c_th1 * r0_064) ** 3)
    )
    C_rdih4_out = (mp.iv.mpf(4) / (sin_dih_lo ** 2)) * (
        M_d5_wt * r0_064
        + mp.iv.mpf(20) * d2_w * d4_w + mp.iv.mpf(15) * (d3_w ** 2)
        + mp.iv.mpf(50) * (d2_w ** 2) * d3_w + mp.iv.mpf(40) * (d2_w ** 4)
    )
    # Sup of r^k |chi_{4,6}^{(k)}(r/R_jet)| over r in [0, R_jet] via 64-box interval scan:
    chi_sup_w = [mp.iv.mpf(0)] * 5
    for bi in range(64):
        tb = mp.iv.mpf([mp.mpf(bi) / 64, mp.mpf(bi + 1) / 64])
        ck = _chi1d_derivs_iv(tb, R_jet)
        for j in range(5):
            chi_sup_w[j] = iv_max_hi(chi_sup_w[j], mp.iv.mpf(iv_abs_ub(ck[j])) * ((R_jet * tb) ** j))

    def _mode_coeff_var_e_sq_iv(nu_m, amp_u):
        p_nu = [mp.iv.mpf(1)]
        for j in range(1, 5):
            p_nu.append(p_nu[-1] * abs(nu_m - mp.iv.mpf(j - 1)))
        # Exact Faà di Bruno bounds on r^k |d_r^k phi(theta(r))| / phi_amp:
        def _ang_chain(d_arr):
            return [
                mp.iv.mpf(1),
                nu_m * d_arr[1],
                nu_m * d_arr[2] + (nu_m ** 2) * (d_arr[1] ** 2),
                nu_m * d_arr[3] + mp.iv.mpf(3) * (nu_m ** 2) * d_arr[1] * d_arr[2] + (nu_m ** 3) * (d_arr[1] ** 3),
                (
                    nu_m * d_arr[4]
                    + (nu_m ** 2) * (mp.iv.mpf(4) * d_arr[1] * d_arr[3] + mp.iv.mpf(3) * (d_arr[2] ** 2))
                    + mp.iv.mpf(6) * (nu_m ** 3) * (d_arr[1] ** 2) * d_arr[2]
                    + (nu_m ** 4) * (d_arr[1] ** 4)
                ),
            ]
        a_in = _ang_chain([c * r0_064 for c in c_th_in_arr])
        a_out = _ang_chain(th_out)
        # r^k |d_r^k (r^{nu_m} * phi(th(r)))| / (phi_amp * r^{nu_m}):
        u_in = [sum(mp.iv.mpf(math.comb(k, j)) * p_nu[j] * a_in[k - j] for j in range(k + 1)) for k in range(5)]
        u_out = [sum(mp.iv.mpf(math.comb(k, j)) * p_nu[j] * a_out[k - j] for j in range(k + 1)) for k in range(5)]

        # (A) Metric ratio variation delta_m(r) * u(r) * chi(r/R_jet): radial exponent p_m = nu_m + 1.28!
        p_m = nu_m + mp.iv.mpf("1.28")
        e_lead_m = mp.iv.mpf(2) * p_m - mp.iv.mpf("5.5")
        assert e_lead_m.a > mp.mpf("1.5"), f"N19 metric-variation exponent unexpected: {e_lead_m}"
        mu_in = [sum(mp.iv.mpf(math.comb(k, j)) * dm_in[j] * u_in[k - j] for j in range(k + 1)) for k in range(5)]
        e_dm_sq = [mp.iv.mpf(0)] * 5
        for i in range(n_in):
            ra, rb_f = mp.mpf(i) / n_in, mp.mpf(i + 1) / n_in
            rho_b = mp.iv.mpf([ra, rb_f])
            drho = mp.iv.mpf(rb_f - ra)
            t_b = (R0_IV / R_jet) * rho_b
            ck = _chi1d_derivs_iv(t_b, R_jet)
            if i == 0:
                r_hi = R0_IV * mp.iv.mpf(rb_f)
                chi_w = [mp.iv.mpf(iv_abs_ub(ck[j])) * (r_hi ** j) for j in range(5)]
                int_w = (R0_IV ** (mp.iv.mpf(2) * p_m)) * (mp.iv.mpf(rb_f) ** e_lead_m) / e_lead_m
                for j in range(5):
                    dj = sum(mp.iv.mpf(math.comb(j, l)) * chi_w[l] * mu_in[j - l] for l in range(j + 1))
                    e_dm_sq[j] += ((amp_u * dj) ** 2) * mp.iv.mpf(int_w.b)
            else:
                r_b = R0_IV * rho_b
                chi_w = [mp.iv.mpf(iv_abs_ub(ck[j])) * (r_b ** j) for j in range(5)]
                wt = (R0_IV ** (mp.iv.mpf(2) * p_m)) * (rho_b ** (mp.iv.mpf(2) * p_m - mp.iv.mpf("6.5"))) * drho
                for j in range(5):
                    dj = sum(mp.iv.mpf(math.comb(j, l)) * chi_w[l] * mu_in[j - l] for l in range(j + 1))
                    e_dm_sq[j] += (mp.iv.mpf(iv_abs_ub(amp_u * dj)) ** 2) * mp.iv.mpf(wt.b)
        r_start, r_end = mp.mpf(R0_IV.a), mp.mpf(R_jet.b)
        for i in range(n_out):
            ra = r_start + (r_end - r_start) * mp.mpf(i) / n_out
            rb_f = r_start + (r_end - r_start) * mp.mpf(i + 1) / n_out
            r_b = mp.iv.mpf([ra, rb_f])
            dr = mp.iv.mpf(rb_f - ra)
            t_b = r_b / R_jet
            t_b = mp.iv.mpf([min(mp.mpf(1), mp.mpf(t_b.a)), min(mp.mpf(1), mp.mpf(t_b.b))])
            ck = _chi1d_derivs_iv(t_b, R_jet)
            rn_k = [p_nu[k] * (r_b ** (nu_m - mp.iv.mpf(k))) * (R0_IV ** k) for k in range(5)]
            ru_k = [sum(mp.iv.mpf(math.comb(k, l)) * rn_k[l] * a_out[k - l] for l in range(k + 1)) for k in range(5)]
            dmu_k = [sum(mp.iv.mpf(math.comb(k, l)) * dm_out[l] * ru_k[k - l] for l in range(k + 1)) for k in range(5)]
            chi_w = [mp.iv.mpf(iv_abs_ub(ck[j])) * (R0_IV ** j) for j in range(5)]
            for j in range(5):
                dj = sum(mp.iv.mpf(math.comb(j, l)) * chi_w[l] * dmu_k[j - l] for l in range(j + 1))
                e_dm_sq[j] += (mp.iv.mpf(iv_abs_ub(amp_u * dj)) ** 2) * (dr / R0_IV)
        e_dm_sq = [sq_g * x for x in e_dm_sq]

        # (B) Dihedral ratio variation delta_r_dih(r) * (1 + delta_m(r)) * u(r) * chi(r/R_jet):
        #     Uniform weighted derivative envelope G_tot[k] on (R0*rho)^k |g_eff^{(k)}| / (amp_u * r^{nu_m}):
        dm_env = [sq_g] + [iv_max_hi(dm_in[k] * r0_128, dm_out[k]) for k in range(1, 5)]
        u_env = [iv_max_hi(u_in[k], u_out[k]) for k in range(5)]
        g_nochi = [sum(mp.iv.mpf(math.comb(k, l)) * dm_env[l] * u_env[k - l] for l in range(k + 1)) for k in range(5)]
        G_tot = [sum(mp.iv.mpf(math.comb(k, l)) * chi_sup_w[l] * g_nochi[k - l] for l in range(k + 1)) for k in range(5)]
        # Max of r^{nu_m} / (R0*rho) over (0, R_jet] is R_jet^{nu_m} / R0 (exact since nu_m > 1 and R_jet > R0!):
        r_over_wt = (R_jet ** nu_m) / R0_IV
        # Exact integral int_{r_in}^{r_out} r^{2*nu_m - 6.5} dr for smooth-frame S_6 - S_5 band [2e-4, 0.065]:
        r_in_sm, r_out_sm = mp.iv.mpf("2e-4"), mp.iv.mpf("0.065")
        p_sm = mp.iv.mpf("5.5") - mp.iv.mpf(2) * nu_m
        if p_sm.a > 0:
            int_sm = ((r_in_sm ** (-p_sm)) - (r_out_sm ** (-p_sm))) / p_sm
        else:
            q_sm = -p_sm
            int_sm = ((r_out_sm ** q_sm) - (r_in_sm ** q_sm)) / q_sm
        sqrt_sm_wt = mp.iv.sqrt(sq_g * (R0_IV ** mp.iv.mpf("5.5")) * int_sm)

        e_rdih_sqrt = [mp.iv.mpf(0)] * 5
        for j in range(5):
            # l = 0..min(j, 3): surrogate angle part (via e_ang48) + S_6 - S_5 band part (via rdih_sm_w)
            s_j = mp.iv.mpf(0)
            for l in range(min(j, 3) + 1):
                fac = mp.iv.mpf(math.comb(j, l)) * amp_u * G_tot[j - l]
                s_j += fac * (r_over_wt * rdih0_l2[l] + sqrt_sm_wt * rdih_sm_w[l])
            e_rdih_sqrt[j] = s_j
        # l = 4 top term ONLY for j = 4: (delta_r_dih)^{(4)} * g_eff, radial exponent p_d4 = nu_m + 0.64!
        p_d4 = nu_m + mp.iv.mpf("0.64")
        e_lead_d4 = mp.iv.mpf(2) * p_d4 - mp.iv.mpf("5.5")
        assert e_lead_d4.a > mp.mpf("0.30")
        int_d4_in = (R0_IV ** (mp.iv.mpf(2) * p_d4)) / e_lead_d4
        int_d4_out = ((R_jet ** (mp.iv.mpf(2) * nu_m)) * (R_jet - R0_IV)) / R0_IV
        e_d4_sq = sq_g * ((amp_u * G_tot[0]) ** 2) * (
            (C_rdih4_in ** 2) * int_d4_in + (C_rdih4_out ** 2) * int_d4_out
        )
        e_rdih_sqrt[4] += mp.iv.sqrt(e_d4_sq)

        return [(mp.iv.sqrt(e_dm_sq[j]) + e_rdih_sqrt[j]) ** 2 for j in range(5)]

    e_cv_quad = _mode_coeff_var_e_sq_iv(nu3, amp_u_quad)
    e_cv_part = _mode_coeff_var_e_sq_iv(nu2 + mp.iv.mpf(1), amp_u_part)
    e_cv_sq = [(mp.iv.sqrt(e_cv_quad[j]) + mp.iv.sqrt(e_cv_part[j])) ** 2 for j in range(5)]

    # Minkowski sum of angular deflection (quad + part) AND explicit c_{2a}/c_{2b} coefficient variation (N19):
    e_tot_sq = [
        (mp.iv.sqrt(e_quad[j]) + mp.iv.sqrt(e_part[j]) + mp.iv.sqrt(e_cv_sq[j])) ** 2
        for j in range(5)
    ]

    h_sm_info = {
        "h_rat_lo": mp.iv.mpf(sm_col["h_rat_lo_lb"]),
        "h_rat_hi": mp.iv.mpf(sm_col["h_rat_hi_ub"]),
        "q_hsm": [mp.iv.mpf(x) for x in sm_col["q_hsm_ub"]],
    }
    jf_lo = mp.iv.mpf(sm_col["jf_48_lo_lb"])
    jf_hi = mp.iv.mpf(sm_col["jf_48_hi_ub"])
    L33_dir_inc48 = W_DIR_IV * G1_SUPP.quotient_witness_norm_iv(
        e_tot_sq[:4], 3, h_sm_info, jf_lo, jf_hi, dk_48, d2k_48, g_max,
    )
    L33_4_dir_inc48 = W_DIR_IV * G1_SUPP.quotient_witness_norm_iv(
        e_tot_sq[:5], 4, h_sm_info, jf_lo, jf_hi, dk_48, d2k_48, g_max,
    )
    L33_dir_cv_only = W_DIR_IV * G1_SUPP.quotient_witness_norm_iv(
        e_cv_sq[:4], 3, h_sm_info, jf_lo, jf_hi, dk_48, d2k_48, g_max,
    )
    L33_4_dir_cv_only = W_DIR_IV * G1_SUPP.quotient_witness_norm_iv(
        e_cv_sq[:5], 4, h_sm_info, jf_lo, jf_hi, dk_48, d2k_48, g_max,
    )
    return {
        "L33_dir_inc48_iv": L33_dir_inc48,
        "L33_4_dir_inc48_iv": L33_4_dir_inc48,
        "L33_dir_inc48_ub": f64_up(L33_dir_inc48),
        "L33_4_dir_inc48_ub": f64_up(L33_4_dir_inc48),
        "L33_dir_inc48_coeff_var_n19_ub": f64_up(L33_dir_cv_only),
        "L33_4_dir_inc48_coeff_var_n19_ub": f64_up(L33_4_dir_cv_only),
        "raw_sqrt_e_j_ub": [f64_up(mp.iv.sqrt(x)) for x in e_tot_sq],
        "L33_dir_e8_exact": 0.0,
    }


# =============================================================================
# 3. Exact 169-Bit Smooth-Frame Hanzawa Collar Bounds (Two-Ended C^infty h_{L48,4})
# =============================================================================

def certify_hanzawa_collar_bounds_iv(cert20a2a: dict, cert_supp: dict, dom: dict,
                                     Theta_min, alpha_sec,
                                     C_inf_w, C_inf_w_wt, C_inf_Dw, C_inf_Dw_wt, C_inf_D2w_wt) -> dict:
    """
    Tight 100%-rigorous 169-bit bounds on the linear boundary-aligned Hanzawa horizontal shift
      psi_alpha(gamma_alpha(xi) + d * d_alpha; W_1)
        = eta_Hanz(d / h_sm(xi)) * [a_{alpha,b}(xi) (W_1 o Theta_{1b<-alpha}) + a_{alpha,a}(xi) (W_1 o Theta_{1a<-alpha})]
    via exact 169-bit mp.iv 2D box covering over ALL r in (0, inf) (compactified by y = u/(1+u) in [0, 1],
    u = (c_ang*r/h0)^4) and ALL t = d/h_sm in [0, 1], with exact tangent-plane projection bounds on
    a_{alpha,beta}, exact pullback rho-weight ratio rho_th_rat, and exact boundary d = 0 derivative bounds!
    """
    g1, g2 = cert20a2a["geometry_bounds"]["F1"], cert20a2a["geometry_bounds"]["F2"]
    sf = cert_supp["smooth_frame_s6_cert"]
    res_s4 = cert_supp["residuals_s20v4"]
    sm_col = res_s4["smooth_collar_e48"]
    sm_col_e8 = res_s4["smooth_collar_e8"]
    assert sm_col["midpoint_dh_abs_ub"] < 1e-40, f"e48 two-ended collar midpoint kink: {sm_col}"
    assert sm_col_e8["midpoint_dh_abs_ub"] < 1e-40, f"e8 mirror collar midpoint kink: {sm_col_e8}"
    q_hsm = [mp.iv.mpf(x) for x in sm_col["q_hsm_ub"]]
    L48_iv = mp.iv.mpf([mp.mpf(sm_col["L_full_lo"]), mp.mpf(sm_col["L_full_hi"])])
    M_grad_1 = mp.iv.mpf(g1["max_grad_all_ub"])
    M_grad_2 = mp.iv.mpf(g2["max_grad_all_ub"])
    M_grad = iv_max_hi(M_grad_1, M_grad_2)
    g_max = mp.iv.mpf(1) + M_grad ** 2
    sq_gmax = mp.iv.sqrt(g_max)
    r0_064 = R0_IV ** mp.iv.mpf("0.64")
    M036 = iv_max_hi(mp.iv.mpf(g1["max_r_pow_0p36_D2_all_ub"]), mp.iv.mpf(g2["max_r_pow_0p36_D2_all_ub"]))
    M136 = iv_max_hi(mp.iv.mpf(dom["M136_r_le_R0_ub"]), mp.iv.mpf(sf["M_hsm_D3_r136_polar_ub"]))
    M236 = mp.iv.mpf(sf["M_hsm_D4_r236_all_ub"])
    M_D2_blk = iv_max_hi(mp.iv.mpf(g1["max_D2_r_ge_R0_ub"]), mp.iv.mpf(g2["max_D2_r_ge_R0_ub"]))
    M_D3_blk = iv_max_hi(mp.iv.mpf(g1["max_D3_r_ge_R0_ub"]), mp.iv.mpf(g2["max_D3_r_ge_R0_ub"]))
    M_D4_blk = mp.iv.mpf(sf["M_bulk_D4_ub"])

    d2_w = iv_max_hi(M036 * r0_064, M_D2_blk * R0_IV)
    d3_w = iv_max_hi(M136 * r0_064, M_D3_blk * (R0_IV ** 2))
    d4_w = iv_max_hi(M236 * r0_064, M_D4_blk * (R0_IV ** 3))

    h0_iv = mp.iv.mpf("0.135")
    c_ang_iv = mp.iv.mpf("0.95")
    h_rat_lo = mp.iv.mpf(sm_col["h_rat_lo_lb"])
    jf_lo = mp.iv.mpf(sm_col["jf_48_lo_lb"])
    jf_hi = mp.iv.mpf(sm_col["jf_48_hi_ub"])
    jac_th = (jf_hi / jf_lo) * sq_gmax
    sq_jf_rat = mp.iv.sqrt(jf_hi / jf_lo)

    # Exact strip skew & pullback rho-weight ratio across all 3 e48 collars:
    sin_48_lo = mp.iv.mpf("1")
    cos_48_hi = mp.iv.mpf("0")
    for ek_48 in ("F1_e48b", "F1_e48a", "F2_e48"):
        sin_48_lo = iv_min_lo(sin_48_lo, mp.iv.mpf(dom["strips"][ek_48]["sin_lo"]))
        cos_48_hi = iv_max_hi(cos_48_hi, mp.iv.mpf(dom["strips"][ek_48]["cos_hi"]))
    c_48_rat = cos_48_hi / sin_48_lo
    assert c_48_rat.b < mp.mpf("0.20")
    rho_th_rat = mp.iv.sqrt(((mp.iv.mpf(1) + c_48_rat) / (mp.iv.mpf(1) - c_48_rat)) * g_max)
    # Strip metric distortion (s, d) -> (u, v) on e48: |grad_{u,v}| <= (1/sqrt(1 - cos_hi)) * |grad_{s,d}|
    mu_st_48 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(1) - cos_48_hi)
    # Exact 120-deg angle check from Gate 20A-2A for tangent-plane projections of q_{1b}, q_{1a}:
    ang48_linf = mp.iv.mpf(cert20a2a["residuals_equilibrated"]["Linf_ub"]["ang48"])
    assert ang48_linf.b < mp.mpf("1e-9"), f"e48 angle residual too large for 120-deg projection bound: {ang48_linf}"
    eps_120 = mp.iv.mpf("1e-7")
    inv_s3 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(3))
    two_s3 = mp.iv.mpf(2) * inv_s3
    # Exact 2-line base-plane projection bounds on |a_{alpha,beta}| (since |q| <= 2/sqrt(3), |q^perp| <= 1/sqrt(3)):
    a_self_f1 = inv_s3 + M_grad_1 + eps_120
    a_other_f1 = two_s3 + eps_120
    a_f1_pt = a_self_f1 + a_other_f1
    a_f2_each = inv_s3 + M_grad_2 + eps_120
    a_f2_pt = mp.iv.mpf(2) * a_f2_each
    # Exact L^2 pullback amplitude factors using certified f1_e48_cover_mult == 2 (B^2 + A^2 <= 2 ||W_1||^2):
    #   On F1+: (a_self B + a_other A)^2 + (a_self A + a_other B)^2 <= (a_self + a_other)^2 (A^2 + B^2) <= 2 a_f1_pt^2!
    #   On F2+: a_f2_each (B + A) <= a_f2_each * sqrt(2) * sqrt(A^2 + B^2) <= 2 a_f2_each = a_f2_pt!
    assert int(dom["f1_e48_cover_mult"]) == 2
    sq2 = mp.iv.sqrt(mp.iv.mpf(2))
    c_48b_L2 = (a_self_f1 + a_other_f1 * sq2) * sq_jf_rat
    c_48a_L2 = (a_self_f1 * sq2 + a_other_f1) * sq_jf_rat
    c_f1_L2 = sq2 * a_f1_pt * sq_jf_rat
    c_f2_L2 = a_f2_pt * sq_jf_rat
    c_all_L2 = mp.iv.sqrt(c_f1_L2 ** 2 + c_f2_L2 ** 2)

    # Exact 169-bit polynomial derivatives of eta_Hanz(t) = (1 - t)^4 * (1 + 2.1t + 2.5t^2):
    eta_p = [mp.iv.mpf(x) for x in ("1", "-1.9", "0.1", "-1.4", "7.6", "-7.9", "2.5")]
    eta_ds = [eta_p]
    for _ in range(6):
        prev = eta_ds[-1]
        eta_ds.append([mp.iv.mpf(i) * prev[i] for i in range(1, len(prev))])

    def eval_poly_pt_iv(cs, t0_iv):
        val = mp.iv.mpf(0)
        tp = mp.iv.mpf(1)
        for c_p in cs:
            val += c_p * tp
            tp *= t0_iv
        return val

    def eval_eta_centered_iv(k_ord: int, t_iv):
        # Exact centered Taylor polynomial shift p(t) = sum_{j>=0} (p^(j)(t0)/j!) (t - t0)^j
        # eliminates monomial interval dependency wrapping on [t_a, t_b].
        t0 = mp.iv.mpf(t_iv.mid)
        dt = t_iv - t0
        val = mp.iv.mpf(0)
        dtp = mp.iv.mpf(1)
        fac = mp.iv.mpf(1)
        for j in range(len(eta_ds[k_ord])):
            val += (eval_poly_pt_iv(eta_ds[k_ord + j], t0) / fac) * dtp
            dtp *= dt
            fac *= mp.iv.mpf(j + 1)
        return val

    # Precompute 64 t-boxes in [0, 1] for eta^{(1..4)}(t):
    n_t = 64
    t_boxes = []
    sup_e4_0 = mp.iv.mpf(0)
    for it in range(n_t):
        tb = mp.iv.mpf([mp.mpf(it) / n_t, mp.mpf(it + 1) / n_t])
        e1b = eval_eta_centered_iv(1, tb)
        e2b = eval_eta_centered_iv(2, tb)
        e3b = eval_eta_centered_iv(3, tb)
        e4b = eval_eta_centered_iv(4, tb)
        sup_e4_0 = iv_max_hi(sup_e4_0, mp.iv.mpf(iv_abs_ub(e4b)))
        t_boxes.append((tb, e1b, e2b, e3b))

    # Exact 169-bit 2D (xi, t) box covering over ALL xi in [0, L48/2] for the strictly C^infty two-ended
    # harmonic-L^4 collar h_{L48,4}(xi) = c_ang*xi * [1 + (c_ang*xi/h0)^4 + (xi/(L48-xi))^4]^{-1/4} (closes P1-C!):
    # ZERO 0/0 division at xi = 0, exact evenness across xi = L48/2 (h'(L48/2) === 0)!
    c_over_h0_4 = (c_ang_iv / h0_iv) ** 4
    neg_qtr = mp.iv.mpf("-0.25")

    def _eval_g_jet4_e48(xb):
        b1 = [
            c_over_h0_4 * (xb ** 4),
            mp.iv.mpf(4) * c_over_h0_4 * (xb ** 3),
            mp.iv.mpf(12) * c_over_h0_4 * (xb ** 2),
            mp.iv.mpf(24) * c_over_h0_4 * xb,
            mp.iv.mpf(24) * c_over_h0_4,
        ]
        lmx = L48_iv - xb
        u_jet = [
            xb / lmx,
            L48_iv / (lmx ** 2),
            mp.iv.mpf(2) * L48_iv / (lmx ** 3),
            mp.iv.mpf(6) * L48_iv / (lmx ** 4),
            mp.iv.mpf(24) * L48_iv / (lmx ** 5),
        ]
        u2 = G1_SUPP._jet5_mul(u_jet, u_jet)
        b2 = G1_SUPP._jet5_mul(u2, u2)
        D = G1_SUPP._jet5_add([mp.iv.mpf(1), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0)], G1_SUPP._jet5_add(b1, b2))
        return G1_SUPP._jet5_pow(D, neg_qtr)

    xi_intervals = []
    n_xi_in, n_xi_out = 48, 32
    r0_hi = mp.mpf(R0_IV.b)
    L_half_hi = mp.mpf((L48_iv / mp.iv.mpf(2)).b)
    for ir in range(n_xi_in):
        xa = r0_hi * mp.mpf(ir) / n_xi_in
        xb_hi = r0_hi * mp.mpf(ir + 1) / n_xi_in
        xi_intervals.append((mp.iv.mpf([xa, xb_hi]), True))
    r0_lo = mp.mpf(R0_IV.a)
    for ir in range(n_xi_out):
        xa = r0_lo + (L_half_hi - r0_lo) * mp.mpf(ir) / n_xi_out
        xb_hi = r0_lo + (L_half_hi - r0_lo) * mp.mpf(ir + 1) / n_xi_out
        xi_intervals.append((mp.iv.mpf([xa, xb_hi]), False))

    y_profile = []
    ec0 = mp.iv.mpf(1)
    ec1 = ec2 = ec3 = ec3_lap = mp.iv.mpf(0)
    for xb, is_inner in xi_intervals:
        g = _eval_g_jet4_e48(xb)
        g0 = g[0]
        g1r, g2r, g3r = g[1] / g0, g[2] / g0, g[3] / g0
        if is_inner:
            # R0 * rho(xi) === xi: ZERO 0/0 division!
            inv_hr = mp.iv.mpf(1) / (c_ang_iv * g0)
            h1 = mp.iv.mpf(1) + xb * g1r
            h2 = mp.iv.mpf(2) * xb * g1r + (xb ** 2) * g2r
            h3 = mp.iv.mpf(3) * (xb ** 2) * g2r + (xb ** 3) * g3r
            rho_b = mp.iv.mpf([max(mp.mpf(0), mp.mpf((xb / R0_IV).a)), min(mp.mpf(1), mp.mpf((xb / R0_IV).b))])
        else:
            # R0 * rho(xi) === R0, xi >= R0 > 0:
            r0_ov_x = R0_IV / xb
            inv_hr = r0_ov_x / (c_ang_iv * g0)
            h1 = r0_ov_x * (mp.iv.mpf(1) + xb * g1r)
            h2 = (r0_ov_x ** 2) * (mp.iv.mpf(2) * xb * g1r + (xb ** 2) * g2r)
            h3 = (r0_ov_x ** 3) * (mp.iv.mpf(3) * (xb ** 2) * g2r + (xb ** 3) * g3r)
            rho_b = mp.iv.mpf(1)
        # Exact derivatives of 1/h relative to 1/h: a_k = (R0*rho)^k * (1/h)^{(k)} / (1/h)
        a1_y = -h1
        a2_y = mp.iv.mpf(2) * (h1 ** 2) - h2
        a3_y = mp.iv.mpf(-6) * (h1 ** 3) + mp.iv.mpf(6) * h1 * h2 - h3

        md1 = md2 = md3f = md3l = mp.iv.mpf(0)
        for tb, e1b, e2b, e3b in t_boxes:
            d1_d = e1b * inv_hr
            d1_r = e1b * tb * a1_y
            md1 = iv_max_hi(md1, mp.iv.sqrt(d1_d ** 2 + d1_r ** 2))

            d2_dd = e2b * (inv_hr ** 2)
            d2_dr = (e2b * tb + e1b) * inv_hr * a1_y
            d2_rr = e2b * ((tb * a1_y) ** 2) + e1b * tb * a2_y
            md2 = iv_max_hi(md2, mp.iv.sqrt(d2_dd ** 2 + mp.iv.mpf(2) * (d2_dr ** 2) + d2_rr ** 2))

            d3_ddd = e3b * (inv_hr ** 3)
            d3_ddr = (e3b * tb + mp.iv.mpf(2) * e2b) * (inv_hr ** 2) * a1_y
            d3_drr = (e3b * ((tb * a1_y) ** 2) + e2b * (mp.iv.mpf(2) * tb * (a1_y ** 2) + tb * a2_y) + e1b * a2_y) * inv_hr
            d3_rrr = e3b * ((tb * a1_y) ** 3) + mp.iv.mpf(3) * e2b * (tb * a1_y) * (tb * a2_y) + e1b * tb * a3_y
            md3f = iv_max_hi(md3f, mp.iv.sqrt(d3_ddd ** 2 + mp.iv.mpf(3) * (d3_ddr ** 2) + mp.iv.mpf(3) * (d3_drr ** 2) + d3_rrr ** 2))
            md3l = iv_max_hi(md3l, mp.iv.sqrt((d3_ddd + d3_drr) ** 2 + (d3_ddr + d3_rrr) ** 2))

        # Apply exact Fermi curvature + constant-chord-normal strip distortion (1/jf_lo^k * mu_st^k):
        f_dist = mu_st_48 / jf_lo
        md1_e = md1 * f_dist
        md2_e = md2 * (f_dist ** 2)
        md3f_e = md3f * (f_dist ** 3)
        md3l_e = md3l * (f_dist ** 3)
        ec1 = iv_max_hi(ec1, md1_e)
        ec2 = iv_max_hi(ec2, md2_e)
        ec3 = iv_max_hi(ec3, md3f_e)
        ec3_lap = iv_max_hi(ec3_lap, md3l_e)
        y_profile.append((rho_b, md1_e, md2_e, md3f_e, md3l_e))

    # Normalized (unit |a|) weighted product (eta_Hanz * a) derivative bounds (R0*rho)^k |D^k(eta * a)| / |a|:
    a_base_n = two_s3 * sq_gmax
    a1_r = mp.iv.mpf(2) * a_base_n * d2_w / sin_48_lo
    a2_r = mp.iv.mpf(2) * a_base_n * (d3_w + mp.iv.mpf(3) * a_base_n * (d2_w ** 2)) / (sin_48_lo ** 2)
    a3_r = mp.iv.mpf(2) * a_base_n * (d4_w + mp.iv.mpf(6) * a_base_n * d2_w * d3_w + mp.iv.mpf(12) * (a_base_n ** 2) * (d2_w ** 3)) / (sin_48_lo ** 3)
    ea_u = [
        ec0,
        ec1 + ec0 * a1_r,
        ec2 + mp.iv.mpf(2) * ec1 * a1_r + ec0 * a2_r,
        ec3 + mp.iv.mpf(3) * ec2 * a1_r + mp.iv.mpf(3) * ec1 * a2_r + ec0 * a3_r,
    ]
    # Exact 1-line interpolation sup |W|/rho for pointwise bounds:
    C_w_q1 = (C_inf_w ** (mp.iv.mpf(7) / mp.iv.mpf(11))) * (C_inf_w_wt ** (mp.iv.mpf(4) / mp.iv.mpf(11)))
    C_psi0_inf = a_f1_pt * C_inf_w
    C_psi0_wt = a_f1_pt * (rho_th_rat ** mp.iv.mpf("2.75")) * C_inf_w_wt
    C_psi0_q1 = a_f1_pt * rho_th_rat * C_w_q1
    C_psi1_inf = a_f1_pt * ((ea_u[1] / R0_IV) * rho_th_rat * C_w_q1 + jac_th * C_inf_Dw)
    C_psi1_wt = a_f1_pt * ((ea_u[1] / R0_IV) * (rho_th_rat ** mp.iv.mpf("2.75")) * C_inf_w_wt + jac_th * (rho_th_rat ** mp.iv.mpf("1.75")) * C_inf_Dw_wt)
    C_psi2_wt = a_f1_pt * (
        (ea_u[2] / (R0_IV ** 2)) * (rho_th_rat ** mp.iv.mpf("2.75")) * C_inf_w_wt
        + mp.iv.mpf(2) * (ea_u[1] / R0_IV) * jac_th * (rho_th_rat ** mp.iv.mpf("1.75")) * C_inf_Dw_wt
        + (jac_th ** 2) * (rho_th_rat ** mp.iv.mpf("0.75")) * C_inf_D2w_wt
    )

    # Exact L^2_{wt} energy bounds per face & global (including rho_th_rat^{gamma+1-k} weight pullback!):
    r_k = [rho_th_rat ** (GAMMA_IV + mp.iv.mpf(1) - mp.iv.mpf(k)) for k in range(4)]
    def _l2_vec(c_amp):
        return [
            c_amp * r_k[0] * ea_u[0],
            c_amp * mp.iv.sqrt((r_k[0] * ea_u[1]) ** 2 + (r_k[1] * ea_u[0] * jac_th) ** 2),
            c_amp * mp.iv.sqrt((r_k[0] * ea_u[2]) ** 2 + (mp.iv.mpf(2) * r_k[1] * ea_u[1] * jac_th) ** 2 + (r_k[2] * ea_u[0] * (jac_th ** 2)) ** 2),
            c_amp * mp.iv.sqrt((r_k[0] * ea_u[3]) ** 2 + (mp.iv.mpf(3) * r_k[1] * ea_u[2] * jac_th) ** 2 + (mp.iv.mpf(3) * r_k[2] * ea_u[1] * (jac_th ** 2)) ** 2 + (r_k[3] * ea_u[0] * (jac_th ** 3)) ** 2),
        ]
    M_psi_L2_f1 = _l2_vec(c_f1_L2)
    M_psi_L2_f2 = _l2_vec(c_f2_L2)
    M_psi_L2 = _l2_vec(c_all_L2)

    # Stage-2 top-order D^4 psi energy bound using exact Faa di Bruno on two-ended C^infty collar q_hsm[1..4]:
    ih = mp.iv.mpf(1) / h_rat_lo
    q1, q2, q3, q4 = q_hsm[1], q_hsm[2], q_hsm[3], q_hsm[4]
    sup_e1_0 = max((mp.iv.mpf(iv_abs_ub(b[1])) for b in t_boxes), key=lambda x: x.b)
    sup_e2_0 = max((mp.iv.mpf(iv_abs_ub(b[2])) for b in t_boxes), key=lambda x: x.b)
    sup_e3_0 = max((mp.iv.mpf(iv_abs_ub(b[3])) for b in t_boxes), key=lambda x: x.b)
    c2_q = mp.iv.mpf(2) * (q1 ** 2) + q2
    c3_q = mp.iv.mpf(6) * (q1 ** 3) + mp.iv.mpf(6) * q1 * q2 + q3
    c4_q = mp.iv.mpf(24) * (q1 ** 4) + mp.iv.mpf(36) * (q1 ** 2) * q2 + mp.iv.mpf(6) * (q2 ** 2) + mp.iv.mpf(8) * q1 * q3 + q4
    M_psi_L2_4_top = c_all_L2 * (rho_th_rat ** mp.iv.mpf("0.25")) * (jac_th ** 4)
    ec4_rough = (
        sup_e4_0 * ((ih * (mp.iv.mpf(1) + q1)) ** 4)
        + mp.iv.mpf(6) * sup_e3_0 * ((ih * (mp.iv.mpf(1) + q1)) ** 2) * (ih * c2_q)
        + sup_e2_0 * (mp.iv.mpf(3) * ((ih * c2_q) ** 2) + mp.iv.mpf(4) * (ih * (mp.iv.mpf(1) + q1)) * (ih * c3_q))
        + sup_e1_0 * (ih * c4_q)
    ) * ((mu_st_48 / jf_lo) ** 4)
    ea4_u = ec4_rough + mp.iv.mpf(4) * ec3 * a1_r + mp.iv.mpf(6) * ec2 * a2_r + mp.iv.mpf(4) * ec1 * a3_r
    M_psi_L2_4_low = c_all_L2 * mp.iv.sqrt(
        (r_k[0] * ea4_u) ** 2 + (mp.iv.mpf(4) * r_k[1] * ea_u[3] * jac_th) ** 2
        + (mp.iv.mpf(6) * r_k[2] * ea_u[2] * (jac_th ** 2)) ** 2
        + (mp.iv.mpf(4) * r_k[3] * ea_u[1] * (jac_th ** 3)) ** 2
    )
    return {
        "ea_u": ea_u, "a_r": [mp.iv.mpf(1), a1_r, a2_r, a3_r],
        "ec": [ec0, ec1, ec2, ec3], "ec3_lap": ec3_lap,
        "y_profile": y_profile, "q_hsm": q_hsm,
        "a_f1_pt": a_f1_pt, "a_f2_pt": a_f2_pt,
        "a_self_f1": a_self_f1, "a_other_f1": a_other_f1, "a_f2_each": a_f2_each,
        "c_48b_L2": c_48b_L2, "c_48a_L2": c_48a_L2, "c_f1_L2": c_f1_L2, "c_f2_L2": c_f2_L2, "c_all_L2": c_all_L2,
        "jac_th": jac_th, "rho_th_rat": rho_th_rat, "r_k": r_k,
        "sin_48_lo": sin_48_lo, "cos_48_hi": cos_48_hi, "mu_st_48": mu_st_48, "jf_lo": jf_lo,
        "h_rat_lo": h_rat_lo,
        "C_psi0_inf": C_psi0_inf, "C_psi0_wt": C_psi0_wt, "C_psi0_q1": C_psi0_q1,
        "C_psi1_inf": C_psi1_inf, "C_psi1_wt": C_psi1_wt,
        "C_psi2_wt": C_psi2_wt,
        "M_psi_L2": M_psi_L2, "M_psi_L2_f1": M_psi_L2_f1, "M_psi_L2_f2": M_psi_L2_f2,
        "M_psi_L2_4_top": M_psi_L2_4_top, "M_psi_L2_4_low": M_psi_L2_4_low,
        "d2_w": d2_w, "d3_w": d3_w, "d4_w": d4_w,
    }


# =============================================================================
# 4. Exact 169-Bit Spec S20v4 Nonlinear Constants (L33, L_tame, L33^(4), L_quad4)
# =============================================================================

def certify_nonlinear_constants_iv(
    cert20a2a: dict, cert_supp: dict, cert20a2b: dict, A_N: dict,
    surr_data: dict
) -> dict:
    g1, g2 = cert20a2a["geometry_bounds"]["F1"], cert20a2a["geometry_bounds"]["F2"]
    rb = cert20a2a["hmrr_robin_and_edge_bounds"]
    ca = rb["corner_asymptotics_r_le_0p065"]
    sf = cert_supp["smooth_frame_s6_cert"]
    dom = cert20a2b["domain_geometry_certs"]

    H0_wt = iv_max_hi(mp.iv.mpf(g1["max_r_pow_0p36_D2_r_le_R0_ub"]), mp.iv.mpf(g2["max_r_pow_0p36_D2_r_le_R0_ub"]))
    H0_bulk = iv_max_hi(mp.iv.mpf(g1["max_D2_r_ge_R0_ub"]), mp.iv.mpf(g2["max_D2_r_ge_R0_ub"]))
    D3h0_bulk = iv_max_hi(mp.iv.mpf(g1["max_D3_r_ge_R0_ub"]), mp.iv.mpf(g2["max_D3_r_ge_R0_ub"]))
    H0_eff = iv_max_hi(H0_wt * (R0_IV ** mp.iv.mpf("-0.36")), H0_bulk)
    M136_all = iv_max_hi(mp.iv.mpf(dom["M136_r_le_R0_ub"]), mp.iv.mpf(sf["M_hsm_D3_r136_polar_ub"]))
    D3h0_eff = iv_max_hi(M136_all * (R0_IV ** mp.iv.mpf("-1.36")), D3h0_bulk)
    M236_hsm = mp.iv.mpf(sf["M_hsm_D4_r236_all_ub"])
    M_D4_blk = mp.iv.mpf(sf["M_bulk_D4_ub"])
    M_d5_hsm_wt = mp.iv.mpf(sf["d5_markov_ltps"]["M_hsm_d5_wt_all_ub"])
    M_grad_all = iv_max_hi(mp.iv.mpf(g1["max_grad_all_ub"]), mp.iv.mpf(g2["max_grad_all_ub"]))
    g_max = mp.iv.mpf(1) + M_grad_all ** 2
    r0_064 = R0_IV ** mp.iv.mpf("0.64")
    d2_w = iv_max_hi(H0_wt * r0_064, H0_bulk * R0_IV)
    d3_w = iv_max_hi(M136_all * r0_064, D3h0_bulk * (R0_IV ** 2))
    d4_w = iv_max_hi(M236_hsm * r0_064, M_D4_blk * (R0_IV ** 3))
    d5_w = M_d5_hsm_wt * r0_064
    dh_m = sf["delta_h_kondratiev_mult_ub"]
    dh_D1 = mp.iv.mpf(dh_m["D1_dh_ub"])
    dh_rD2 = mp.iv.mpf(dh_m["r_D2_dh_ub"])
    dh_r2D3 = mp.iv.mpf(dh_m["r2_D3_dh_ub"])
    dh_r3D4 = mp.iv.mpf(dh_m["r3_D4_dh_ub"])

    # --- (A) Exact 3-Line Sector-Averaging H^2 -> L^inf on FULL F1 & FULL F2 ---
    # Since E_0^2 + E_1^2 + E_2^2 <= 1, a*E_0^2 + b*E_1^2 + c*E_2^2 <= max(a, b, c) identically!
    Theta_min = mp.iv.mpf(dom["inscribed_sector"]["Theta_min_lb"])
    alpha_sec = mp.iv.mpf(dom["inscribed_sector"]["alpha_sec_lb"])
    sym_fac = mp.iv.sqrt(mp.iv.mpf(2))
    I0_sq = mp.iv.mpf(33) / mp.iv.mpf(16)
    I1_sq = mp.iv.mpf(51) / mp.iv.mpf(40)
    I2_sq = mp.iv.mpf(129) / mp.iv.mpf(4480)
    C_sec = sym_fac * mp.iv.sqrt(
        iv_max_hi(iv_max_hi(I0_sq / (alpha_sec ** 2), I1_sq), (alpha_sec ** 2) * I2_sq) / Theta_min
    )
    C_inf_w = C_sec
    C_inf_Dw = C_sec / R0_IV
    c_opt_w = mp.iv.mpf("0.42")
    op_w = mp.iv.mpf(1) + c_opt_w
    C_inf_w_wt = sym_fac * mp.iv.sqrt(
        iv_max_hi(
            iv_max_hi((I0_sq / (c_opt_w ** 2)) * (op_w ** mp.iv.mpf("7.5")), I1_sq * (op_w ** mp.iv.mpf("5.5"))),
            (c_opt_w ** 2) * I2_sq * (op_w ** mp.iv.mpf("3.5")),
        ) / Theta_min
    )
    c_opt_dw = mp.iv.mpf("0.50")
    op_dw = mp.iv.mpf(1) + c_opt_dw
    C_inf_Dw_wt = sym_fac * mp.iv.sqrt(
        iv_max_hi(
            iv_max_hi((I0_sq / (c_opt_dw ** 2)) * (op_dw ** mp.iv.mpf("5.5")), I1_sq * (op_dw ** mp.iv.mpf("3.5"))),
            (c_opt_dw ** 2) * I2_sq * (op_dw ** mp.iv.mpf("1.5")),
        ) / Theta_min
    ) / R0_IV
    r32 = mp.iv.mpf("1.5")
    r12 = mp.iv.mpf("0.5")
    C_inf_D2w_wt = sym_fac * mp.iv.sqrt(
        (mp.iv.mpf(4) * I0_sq * (r32 ** mp.iv.mpf("3.5")) + I1_sq * (r32 ** mp.iv.mpf("1.5"))
         + mp.iv.mpf("0.25") * I2_sq * (r12 ** mp.iv.mpf("-0.5"))) / Theta_min
    ) / (R0_IV ** 2)
    C_inf_D2w_all = iv_max_hi(C_sec / (R0_IV ** 2), C_inf_D2w_wt)

    C_agmon_mix = sym_fac * (mp.iv.mpf(2) * ((I0_sq * I2_sq) ** mp.iv.mpf("0.25"))) / ((R0_IV ** 2) * mp.iv.sqrt(Theta_min))
    C_agmon_r3 = sym_fac * mp.iv.sqrt(I1_sq / Theta_min) / (R0_IV ** 2)

    # Exact smooth-frame Hanzawa collar bounds (169-bit 2D (y, t) box covering over ALL r in (0, inf)):
    hz = certify_hanzawa_collar_bounds_iv(
        cert20a2a, cert_supp, dom, Theta_min, alpha_sec,
        C_inf_w, C_inf_w_wt, C_inf_Dw, C_inf_Dw_wt, C_inf_D2w_wt,
    )

    # --- (B) Global Coons [0,1]^2 Certified Squared Ladyzhenskaya & Strip Ladyzhenskaya ---
    # Exact squared Coons Ladyzhenskaya: ||u||_{L^4(Omega_f)}^2 <= lad_c0^2 ||u||_{L^2}^2 + lad_c1^2 ||u||_{L^2}||grad u||_{L^2}!
    lad_c0 = iv_max_hi(mp.iv.mpf(dom["coons_ladyzhenskaya"][0]["lad_c0_ub"]), mp.iv.mpf(dom["coons_ladyzhenskaya"][1]["lad_c0_ub"]))
    lad_c1 = iv_max_hi(mp.iv.mpf(dom["coons_ladyzhenskaya"][0]["lad_c1_ub"]), mp.iv.mpf(dom["coons_ladyzhenskaya"][1]["lad_c1_ub"]))
    half_gamma = mp.iv.mpf("0.5") * GAMMA_IV
    lad_c0_sq = lad_c0 ** 2
    lad_c1_sq = lad_c1 ** 2
    # Exact eigenvalue maximum of (lad_c0^2 + 0.375*lad_c1^2/R0)*E_2^2 + (lad_c1^2/R0)*E_2*E_3 over E_2^2 + E_3^2 <= 1:
    a_lad = lad_c0_sq + mp.iv.mpf("0.375") * lad_c1_sq / R0_IV
    b_lad = mp.iv.mpf("0.5") * lad_c1_sq / R0_IV
    lad_eff = mp.iv.mpf("0.5") * a_lad + mp.iv.sqrt((mp.iv.mpf("0.5") * a_lad) ** 2 + b_lad ** 2)
    # Exact 4-line strip Ladyzhenskaya on Omega_{col}(e48):
    H_48_min = iv_min_lo(
        iv_min_lo(mp.iv.mpf(dom["strips"]["F1_e48b"]["H"]), mp.iv.mpf(dom["strips"]["F1_e48a"]["H"])),
        mp.iv.mpf(dom["strips"]["F2_e48"]["H"]),
    )
    c_lad_col_0 = mp.iv.sqrt(mp.iv.mpf(1) + hz["cos_48_hi"]) / hz["sin_48_lo"]
    c_lad_col_v0 = mp.iv.mpf(1) / (mp.iv.mpf(2) * H_48_min * hz["sin_48_lo"])

    # --- (C) Interior Mean-Curvature Quadratic Bound L33_int via Exact 2-Line Graph-Pullback Identity (P0-B!) ---
    sup_d1A, sup_d2A, sup_d3A = A_N["sup_d1A"], A_N["sup_d2A"], A_N["sup_d3A"]
    sup_d1N, sup_d2N, sup_d3N = A_N["sup_d1N"], A_N["sup_d2N"], A_N["sup_d3N"]
    c_M = mp.iv.mpf(1) / (mp.iv.mpf(1) - mp.iv.mpf("1e-4"))
    c_M2 = c_M ** 2

    p1_inf = C_inf_Dw + d2_w * (hz["C_psi0_q1"] / R0_IV) + hz["C_psi1_inf"] * dh_D1
    p1_L2_fac = mp.iv.mpf(1) + d2_w * hz["M_psi_L2"][0] + hz["M_psi_L2"][1] * dh_D1
    H1_L2_fac = mp.iv.mpf(1) + d3_w * hz["M_psi_L2"][0] + (mp.iv.mpf(2) * hz["M_psi_L2"][1] * dh_rD2 + hz["M_psi_L2"][2] * dh_D1)
    DH1_L2_fac = mp.iv.mpf(1) + d4_w * hz["M_psi_L2"][0] + d3_w * hz["M_psi_L2"][1] + (mp.iv.mpf(3) * hz["M_psi_L2"][1] * dh_r2D3 + mp.iv.mpf(3) * hz["M_psi_L2"][2] * dh_rD2 + hz["M_psi_L2"][3] * dh_D1)
    L33_int_j0_g = mp.iv.mpf(2) * sup_d1A * p1_inf * H1_L2_fac + sup_d2A * H0_eff * R0_IV * p1_inf * p1_L2_fac
    L33_int_j1_g = (
        mp.iv.mpf(2) * sup_d1A * p1_inf * DH1_L2_fac
        + mp.iv.mpf(2) * sup_d1A * lad_eff * p1_L2_fac * H1_L2_fac
        + mp.iv.mpf(4) * sup_d2A * H0_eff * R0_IV * p1_inf * H1_L2_fac
        + (sup_d3A * (H0_eff ** 2) + sup_d2A * D3h0_eff) * (R0_IV ** 2) * p1_inf * p1_L2_fac
    )

    # Exact 169-Bit Weighted Young's Inequality Certification of SymPy-Verified H2_j0 & H2_j1 on S_+^3!
    # For any bilinear D^2 Q[U, V] = B(U, V) + B(V, U) with |B(U, V)| <= sum_m f_m(E^U) g_m(E^V),
    # Young's inequality gives |B(U, V) + B(V, U)| <= sup_{E in S_+^3} sum_m (lam_m f_m(E)^2 + g_m(E)^2 / lam_m)
    # for ALL independent unit U, V in X_3 and ANY positive weights lam_m > 0 (EXACT factor of 2 included!).
    y_prof = hz["y_profile"]
    rho_th_rat = hz["rho_th_rat"]
    jac_th = hz["jac_th"]
    r_k = hz["r_k"]
    ea_u = hz["ea_u"]
    a_r = hz["a_r"]
    p2_f1_sq = mp.iv.mpf(A_N["p_f1"]) ** 2
    p2_f2_sq = mp.iv.mpf(A_N["p_f2"]) ** 2
    two_ov_th = mp.iv.mpf(2) / Theta_min
    w_glob_c = (two_ov_th * I0_sq / (alpha_sec ** 2), two_ov_th * I1_sq, two_ov_th * (alpha_sec ** 2) * I2_sq)
    dw_glob_c = tuple(x / (R0_IV ** 2) for x in w_glob_c)
    y_eval_data = []
    beta_cands = [mp.iv.mpf(x) for x in ("0.35", "0.50", "0.75", "1.10", "1.60")]
    for rho_b, md1_e, md2_e, md3f_e, md3l_e in y_prof:
        rp_hi = min(mp.mpf(1), mp.mpf((rho_th_rat * mp.iv.mpf(rho_b.b)).b))
        w_opts = [
            tuple(
                two_ov_th * c_base * ((mp.iv.mpf(rp_hi) ** mp.iv.mpf("1.75")) * rho_th_rat / R0_IV) ** 2
                for c_base in (
                    (I0_sq / (c_opt_w ** 2)) * (op_w ** mp.iv.mpf("7.5")),
                    I1_sq * (op_w ** mp.iv.mpf("5.5")),
                    (c_opt_w ** 2) * I2_sq * (op_w ** mp.iv.mpf("3.5")),
                )
            )
        ]
        dw_opts = [dw_glob_c]
        if rho_b.a > 0:
            inv_rr2 = mp.iv.mpf(1) / ((mp.iv.mpf(rho_b.a) * R0_IV) ** 2)
            w_opts.append(tuple(x * inv_rr2 for x in w_glob_c))
            for cb in beta_cands:
                beta_v = iv_min_lo(alpha_sec, cb * mp.iv.mpf(rp_hi))
                if beta_v.a <= 0:
                    continue
                M_v = iv_min_lo(mp.iv.mpf(1), mp.iv.mpf(rp_hi) + beta_v)
                w_opts.append((
                    two_ov_th * (I0_sq / (beta_v ** 2)) * (M_v ** mp.iv.mpf("7.5")) * inv_rr2,
                    two_ov_th * I1_sq * (M_v ** mp.iv.mpf("5.5")) * inv_rr2,
                    two_ov_th * (beta_v ** 2) * I2_sq * (M_v ** mp.iv.mpf("3.5")) * inv_rr2,
                ))
                dw_opts.append((
                    two_ov_th * (I0_sq / (beta_v ** 2)) * (M_v ** mp.iv.mpf("5.5")) / (R0_IV ** 2),
                    two_ov_th * I1_sq * (M_v ** mp.iv.mpf("3.5")) / (R0_IV ** 2),
                    two_ov_th * (beta_v ** 2) * I2_sq * (M_v ** mp.iv.mpf("1.5")) / (R0_IV ** 2),
                ))
        else:
            dw_opts.append(tuple(
                two_ov_th * c_base * ((mp.iv.mpf(rp_hi) ** mp.iv.mpf("1.75")) / R0_IV) ** 2
                for c_base in (
                    (I0_sq / (c_opt_dw ** 2)) * (op_dw ** mp.iv.mpf("5.5")),
                    I1_sq * (op_dw ** mp.iv.mpf("3.5")),
                    (c_opt_dw ** 2) * I2_sq * (op_dw ** mp.iv.mpf("1.5")),
                )
            ))
        d1_ea = md1_e + a_r[1]
        d2_ea = md2_e + mp.iv.mpf(2) * md1_e * a_r[1] + a_r[2]
        d3_ea_f1 = (md3l_e + p2_f1_sq * md3f_e) + mp.iv.mpf(3) * md2_e * a_r[1] + mp.iv.mpf(3) * md1_e * a_r[2] + a_r[3]
        d3_ea_f2 = (md3l_e + p2_f2_sq * md3f_e) + mp.iv.mpf(3) * md2_e * a_r[1] + mp.iv.mpf(3) * md1_e * a_r[2] + a_r[3]
        y_eval_data.append((w_opts, dw_opts, d1_ea, d2_ea, d3_ea_f1, d3_ea_f2))

    y_eval_f = [
        (
            [(float(a.b), float(b.b), float(c.b)) for (a, b, c) in wo],
            [(float(a.b), float(b.b), float(c.b)) for (a, b, c) in dwo],
            float(d1.b), float(d2.b), float(d31.b), float(d32.b),
        )
        for (wo, dwo, d1, d2, d31, d32) in y_eval_data
    ]
    jac_f = float(jac_th.b)
    rk_f = [float(x.b) for x in r_k]
    eau_f = [float(x.b) for x in ea_u]
    d2w_f, d3w_f, d4w_f = float(d2_w.b), float(d3_w.b), float(d4_w.b)
    dh1_f, dh2_f, dh3_f = float(dh_D1.b), float(dh_rD2.b), float(dh_r2D3.b)
    dwg_f = tuple(float(x.b) for x in dw_glob_c)
    R0_f = float(R0_IV.a)
    clad0_f, cladv0_f = float(c_lad_col_0.b), float(c_lad_col_v0.b)
    c_M3 = c_M ** 3
    c_M4 = c_M ** 4

    # Precompute 512 169-bit mp.iv spherical boxes covering S_+^3 = {E >= 0, |E| = 1} (exact pi_iv, clamped to [0, 1]):
    def _build_s3_iv_boxes(n_s: int = 8):
        pi_iv = mp.iv.pi
        th_bs = [
            mp.iv.mpf([(mp.iv.mpf(k) * pi_iv / (2 * n_s)).a, (mp.iv.mpf(k + 1) * pi_iv / (2 * n_s)).b])
            for k in range(n_s)
        ]
        def _c01(x):
            return mp.iv.mpf([max(mp.mpf(0), x.a), min(mp.mpf(1), x.b)])
        cs_bs = [(_c01(mp.iv.cos(tb)), _c01(mp.iv.sin(tb))) for tb in th_bs]
        boxes = []
        for c1, s1 in cs_bs:
            e0 = c1
            for c2, s2 in cs_bs:
                e1 = s1 * c2
                s12 = s1 * s2
                for c3, s3 in cs_bs:
                    boxes.append((e0, e1, s12 * c3, s12 * s3))
        return boxes

    s3_boxes_iv = _build_s3_iv_boxes(8)
    s3_grid_f = []
    for i0 in range(7):
        for i1 in range(7):
            for i2 in range(7):
                for i3 in range(7):
                    if i0 + i1 + i2 + i3 == 0:
                        continue
                    sn = math.sqrt(i0 * i0 + i1 * i1 + i2 * i2 + i3 * i3)
                    s3_grid_f.append((i0 / sn, i1 / sn, i2 / sn, i3 / sn))

    # Precompute y-profile maxima on s3_grid_f & s3_boxes_iv (reused by both H2_j0 and H2_j1!):
    def _precomp_y_f(e0, e1, e2, e3):
        dw_g = math.sqrt(dwg_f[0] * e1 * e1 + dwg_f[1] * e2 * e2 + dwg_f[2] * e3 * e3)
        mwr = md1w = md2w = md1dw = md2dw = md3dw1 = md3dw2 = 0.0
        for wo, dwo, d1, d2, d31, d32 in y_eval_f:
            wr = math.sqrt(min(a * e0 * e0 + b * e1 * e1 + c * e2 * e2 for a, b, c in wo))
            dw = math.sqrt(min(a * e1 * e1 + b * e2 * e2 + c * e3 * e3 for a, b, c in dwo))
            if wr > mwr: mwr = wr
            if d1 * wr > md1w: md1w = d1 * wr
            if d2 * wr > md2w: md2w = d2 * wr
            if d1 * dw > md1dw: md1dw = d1 * dw
            if d2 * dw > md2dw: md2dw = d2 * dw
            if d31 * dw > md3dw1: md3dw1 = d31 * dw
            if d32 * dw > md3dw2: md3dw2 = d32 * dw
        return dw_g, mwr, md1w, md2w, md1dw, md2dw, md3dw1, md3dw2

    y_grid_f_cache = [(e, _precomp_y_f(*e)) for e in s3_grid_f]

    def _precomp_y_iv(e0, e1, e2, e3):
        e0_2, e1_2, e2_2, e3_2 = e0 ** 2, e1 ** 2, e2 ** 2, e3 ** 2
        dw_g = mp.iv.sqrt(dw_glob_c[0] * e1_2 + dw_glob_c[1] * e2_2 + dw_glob_c[2] * e3_2)
        mwr = md1w = md2w = md1dw = md2dw = md3dw1 = md3dw2 = mp.iv.mpf(0)
        for wo, dwo, d1, d2, d31, d32 in y_eval_data:
            wr_sq = None
            for a_c, b_c, c_c in wo:
                v_sq = a_c * e0_2 + b_c * e1_2 + c_c * e2_2
                if wr_sq is None or v_sq.b < wr_sq.b:
                    wr_sq = v_sq
            dw_sq = None
            for a_c, b_c, c_c in dwo:
                v_sq = a_c * e1_2 + b_c * e2_2 + c_c * e3_2
                if dw_sq is None or v_sq.b < dw_sq.b:
                    dw_sq = v_sq
            wr = mp.iv.sqrt(wr_sq)
            dw = mp.iv.sqrt(dw_sq)
            mwr = iv_max_hi(mwr, wr)
            md1w = iv_max_hi(md1w, d1 * wr)
            md2w = iv_max_hi(md2w, d2 * wr)
            md1dw = iv_max_hi(md1dw, d1 * dw)
            md2dw = iv_max_hi(md2dw, d2 * dw)
            md3dw1 = iv_max_hi(md3dw1, d31 * dw)
            md3dw2 = iv_max_hi(md3dw2, d32 * dw)
        return dw_g, mwr, md1w, md2w, md1dw, md2dw, md3dw1, md3dw2

    y_boxes_iv_cache = [(e, _precomp_y_iv(*e)) for e in s3_boxes_iv]

    def _opt_and_cert_young_iv(pairs_fn_f, pairs_fn_iv, scale_iv) -> mp.iv.mpf:
        """Optimize positive Young weights lam_m in float64, then certify EXACT 169-bit mp.iv upper bound
        sum_m (lam_m * f_m^2 + g_m^2 / lam_m) over ALL 512 boxes covering S_+^3 (exact factor 2 for B(U,V)+B(V,U)!)."""
        pts = [pairs_fn_f(e, yc) for (e, yc) in y_grid_f_cache]
        n_m = len(pts[0])
        max_f = [max(p[m][0] for p in pts) for m in range(n_m)]
        max_g = [max(p[m][1] for p in pts) for m in range(n_m)]
        u_log = [math.log(max(1e-6, min(1e6, max_g[m] / max(max_f[m], 1e-12)))) for m in range(n_m)]
        best_val = 1e30
        best_u = list(u_log)
        for it in range(80):
            lams = [math.exp(u) for u in u_log]
            worst_v = -1.0
            worst_p = None
            for p in pts:
                val = sum(lams[m] * p[m][0] * p[m][0] + p[m][1] * p[m][1] / lams[m] for m in range(n_m))
                if val > worst_v:
                    worst_v = val
                    worst_p = p
            if worst_v < best_val:
                best_val = worst_v
                best_u = list(u_log)
            grads = [lams[m] * (worst_p[m][0] ** 2) - (worst_p[m][1] ** 2) / lams[m] for m in range(n_m)]
            gn = math.sqrt(sum(g * g for g in grads)) + 1e-12
            step = 0.6 / math.sqrt(1.0 + it)
            u_log = [max(-12.0, min(12.0, u_log[m] - step * grads[m] / gn)) for m in range(n_m)]
        lams_iv = [mp.iv.mpf(f"{math.exp(u):.6g}") for u in best_u]
        worst = mp.iv.mpf(0)
        for (e, yc) in y_boxes_iv_cache:
            ps = pairs_fn_iv(e, yc)
            tot_b = mp.iv.mpf(0)
            for (fv, gv), lm in zip(ps, lams_iv):
                tot_b += lm * (fv ** 2) + (gv ** 2) / lm
            worst = iv_max_hi(worst, tot_b)
        return scale_iv * worst

    # --- SymPy-Exact H2_j0[U, V] (R0 ||rho^{-1.75} H_2[U, V]||_{L^2}) ---
    # Leading (W, psi): -(D^2 psi_U DW_V + 2 D psi_U D^2 W_V) + (U <-> V)
    # Smooth frame h_sm & dh: -(D^2 h_sm (psi_U D^2 psi_V + Dpsi_U Dpsi_V) + 2 D^3 h_sm psi_U Dpsi_V)
    #                         + (3 D(dh) Dpsi_U D^2 psi_V + 3 D^2(dh) Dpsi_U Dpsi_V) + (U <-> V)
    def _h2_j0_pairs_f(a_pt_f, c_l2_f, mode: str):
        def fn(e, yc):
            e0, e1, e2, e3 = e
            dw_g, mwr, md1w, md2w, md1dw, md2dw, _, _ = yc
            cpsi1 = a_pt_f * (md1w + jac_f * dw_g)
            m1 = c_l2_f * math.hypot(rk_f[0] * eau_f[1] * e0, rk_f[1] * jac_f * e1)
            m2 = c_l2_f * math.sqrt((rk_f[0] * eau_f[2] * e0) ** 2 + (2 * rk_f[1] * eau_f[1] * jac_f * e1) ** 2 + (rk_f[2] * jac_f * jac_f * e2) ** 2)
            cross_p = [
                (c_l2_f * rk_f[0] * e0, md2dw),
                (2.0 * a_pt_f * jac_f * md1dw, e1),
                (c_l2_f * rk_f[2] * (jac_f ** 2) * e2, dw_g),
                (2.0 * a_pt_f * md1w, e2),
                (2.0 * a_pt_f * jac_f * dw_g, e2),
            ]
            pure1_p = [
                (a_pt_f * mwr, d2w_f * m2 + 2.0 * d3w_f * m1),
                (cpsi1, (d2w_f + 3.0 * dh2_f) * m1 + 3.0 * dh1_f * m2),
            ]
            if mode == "both": return cross_p + pure1_p
            return cross_p if mode == "cross" else pure1_p
        return fn

    def _h2_j0_pairs_iv(a_pt_iv, c_l2_iv, mode: str):
        def fn(e, yc):
            e0, e1, e2, e3 = e
            dw_g, mwr, md1w, md2w, md1dw, md2dw, _, _ = yc
            cpsi1 = a_pt_iv * (md1w + jac_th * dw_g)
            m1 = c_l2_iv * mp.iv.sqrt((r_k[0] * ea_u[1] * e0) ** 2 + (r_k[1] * jac_th * e1) ** 2)
            m2 = c_l2_iv * mp.iv.sqrt((r_k[0] * ea_u[2] * e0) ** 2 + (mp.iv.mpf(2) * r_k[1] * ea_u[1] * jac_th * e1) ** 2 + (r_k[2] * (jac_th ** 2) * e2) ** 2)
            cross_p = [
                (c_l2_iv * r_k[0] * e0, md2dw),
                (mp.iv.mpf(2) * a_pt_iv * jac_th * md1dw, e1),
                (c_l2_iv * r_k[2] * (jac_th ** 2) * e2, dw_g),
                (mp.iv.mpf(2) * a_pt_iv * md1w, e2),
                (mp.iv.mpf(2) * a_pt_iv * jac_th * dw_g, e2),
            ]
            pure1_p = [
                (a_pt_iv * mwr, d2_w * m2 + mp.iv.mpf(2) * d3_w * m1),
                (cpsi1, (d2_w + mp.iv.mpf(3) * dh_rD2) * m1 + mp.iv.mpf(3) * dh_D1 * m2),
            ]
            if mode == "both": return cross_p + pure1_p
            return cross_p if mode == "cross" else pure1_p
        return fn

    # --- SymPy-Exact H2_j1[U, V] (R0^2 ||rho^{-0.75} D(H_2[U, V])||_{L^2}) ---
    # Exact SymPy d/dx(hyy2[U, V]):
    #   Leading (W, psi): -(D^3 psi_U DW_V + 3 D^2 psi_U D^2 W_V + 2 D psi_U D^3 W_V) + (U <-> V),
    #   with D^2 psi = D^2(eta a) W + 2 D(eta a) DW + (eta a) D^2 W decomposed (Ladyzhenskaya on pure D^2 W only!),
    #   Smooth frame h_sm (ZERO D^5 h_sm!): -(D^2 h_sm (psi_U D^3 psi_V + 3 Dpsi_U D^2 psi_V)
    #     + 3 D^3 h_sm (psi_U D^2 psi_V + Dpsi_U Dpsi_V) + 2 D^4 h_sm psi_U Dpsi_V) + (U <-> V),
    #   dh terms: +(3 D(dh) (Dpsi_U D^3 psi_V + D^2 psi_U D^2 psi_V) + 9 D^2(dh) Dpsi_U D^2 psi_V + 3 D^3(dh) Dpsi_U Dpsi_V) + (U <-> V)!
    def _h2_j1_pairs_f(a_pt_f, c_l2_f, is_f2: bool, mode: str):
        def fn(e, yc):
            e0, e1, e2, e3 = e
            dw_g, mwr, md1w, md2w, md1dw, md2dw, md3dw1, md3dw2 = yc
            md3dw = md3dw2 if is_f2 else md3dw1
            cpsi1 = a_pt_f * (md1w + jac_f * dw_g)
            m1 = c_l2_f * math.hypot(rk_f[0] * eau_f[1] * e0, rk_f[1] * jac_f * e1)
            m2 = c_l2_f * math.sqrt((rk_f[0] * eau_f[2] * e0) ** 2 + (2 * rk_f[1] * eau_f[1] * jac_f * e1) ** 2 + (rk_f[2] * jac_f * jac_f * e2) ** 2)
            m3 = c_l2_f * math.sqrt((rk_f[0] * eau_f[3] * e0) ** 2 + (3 * rk_f[1] * eau_f[2] * jac_f * e1) ** 2 + (3 * rk_f[2] * eau_f[1] * jac_f * jac_f * e2) ** 2 + (rk_f[3] * (jac_f ** 3) * e3) ** 2)
            ul4_pure = c_l2_f * rk_f[2] * (jac_f ** 2) * math.sqrt((clad0_f / R0_f) * e2 * (jac_f * e3 + 0.375 * e2))
            vl4_pure = math.sqrt(cladv0_f * e2 * e2 + (clad0_f / R0_f) * e2 * (e3 + 0.375 * e2))
            cross_p = [
                (c_l2_f * rk_f[0] * e0, md3dw),
                (3.0 * a_pt_f * jac_f * md2dw, e1),
                (3.0 * c_l2_f * rk_f[2] * eau_f[1] * (jac_f ** 2) * e2, dw_g),
                (c_l2_f * rk_f[3] * (jac_f ** 3) * e3, dw_g),
                (3.0 * a_pt_f * md2w, e2),
                (6.0 * a_pt_f * jac_f * md1dw, e2),
                (3.0 * ul4_pure, vl4_pure),
                (2.0 * cpsi1, e3),
            ]
            pure1_p = [
                (a_pt_f * mwr, d2w_f * m3 + 3.0 * d3w_f * m2 + 2.0 * d4w_f * m1),
                (cpsi1, (3.0 * d2w_f + 9.0 * dh2_f) * m2 + (3.0 * d3w_f + 3.0 * dh3_f) * m1 + 3.0 * dh1_f * m3),
            ]
            if mode == "both": return cross_p + pure1_p
            return cross_p if mode == "cross" else pure1_p
        return fn

    def _h2_j1_pairs_iv(a_pt_iv, c_l2_iv, is_f2: bool, mode: str):
        def fn(e, yc):
            e0, e1, e2, e3 = e
            dw_g, mwr, md1w, md2w, md1dw, md2dw, md3dw1, md3dw2 = yc
            md3dw = md3dw2 if is_f2 else md3dw1
            cpsi1 = a_pt_iv * (md1w + jac_th * dw_g)
            m1 = c_l2_iv * mp.iv.sqrt((r_k[0] * ea_u[1] * e0) ** 2 + (r_k[1] * jac_th * e1) ** 2)
            m2 = c_l2_iv * mp.iv.sqrt((r_k[0] * ea_u[2] * e0) ** 2 + (mp.iv.mpf(2) * r_k[1] * ea_u[1] * jac_th * e1) ** 2 + (r_k[2] * (jac_th ** 2) * e2) ** 2)
            m3 = c_l2_iv * mp.iv.sqrt((r_k[0] * ea_u[3] * e0) ** 2 + (mp.iv.mpf(3) * r_k[1] * ea_u[2] * jac_th * e1) ** 2 + (mp.iv.mpf(3) * r_k[2] * ea_u[1] * (jac_th ** 2) * e2) ** 2 + (r_k[3] * (jac_th ** 3) * e3) ** 2)
            ul4_pure = c_l2_iv * r_k[2] * (jac_th ** 2) * mp.iv.sqrt((c_lad_col_0 / R0_IV) * e2 * (jac_th * e3 + mp.iv.mpf("0.375") * e2))
            vl4_pure = mp.iv.sqrt(c_lad_col_v0 * (e2 ** 2) + (c_lad_col_0 / R0_IV) * e2 * (e3 + mp.iv.mpf("0.375") * e2))
            cross_p = [
                (c_l2_iv * r_k[0] * e0, md3dw),
                (mp.iv.mpf(3) * a_pt_iv * jac_th * md2dw, e1),
                (mp.iv.mpf(3) * c_l2_iv * r_k[2] * ea_u[1] * (jac_th ** 2) * e2, dw_g),
                (c_l2_iv * r_k[3] * (jac_th ** 3) * e3, dw_g),
                (mp.iv.mpf(3) * a_pt_iv * md2w, e2),
                (mp.iv.mpf(6) * a_pt_iv * jac_th * md1dw, e2),
                (mp.iv.mpf(3) * ul4_pure, vl4_pure),
                (mp.iv.mpf(2) * cpsi1, e3),
            ]
            pure1_p = [
                (a_pt_iv * mwr, d2_w * m3 + mp.iv.mpf(3) * d3_w * m2 + mp.iv.mpf(2) * d4_w * m1),
                (cpsi1, (mp.iv.mpf(3) * d2_w + mp.iv.mpf(9) * dh_rD2) * m2 + (mp.iv.mpf(3) * d3_w + mp.iv.mpf(3) * dh_r2D3) * m1 + mp.iv.mpf(3) * dh_D1 * m3),
            ]
            if mode == "both": return cross_p + pure1_p
            return cross_p if mode == "cross" else pure1_p
        return fn

    def _opt_and_cert_cross_young_iv(pairs_fn_f, pairs_fn_iv, scale_iv, h_f1_iv, h_f2_pure1_iv) -> mp.iv.mpf:
        """100%-sound cross-face Young certifier for ALL independent unit U=(U1,U2), V=(V1,V2) in X_3:
        Let alpha_1 = (||U1||^2 + ||V1||^2)/2 in [0, 1], so ||U1|| ||V1|| <= alpha_1 and (||U2||^2+||V2||^2)/2 = 1-alpha_1.
        For cross bilinear B12(U1,V2) + B12(V1,U2) <= alpha_1 * S_f + (1 - alpha_1) * S_g,
        where S_f = scale * sup_{E in S_+^3} sum_m lam_m f_m(E)^2 and S_g = scale * sup_{E' in S_+^3} sum_m g_m(E')^2 / lam_m,
        convexity in alpha_1 in [0, 1] gives EXACT global maximum: max(S_g, sqrt(h_f1^2 + (S_f + h_f2_pure1)^2))!"""
        pts = [pairs_fn_f(e, yc) for (e, yc) in y_grid_f_cache]
        n_m = len(pts[0])
        h1_f = float(h_f1_iv.b)
        hp_f = float(h_f2_pure1_iv.b)
        sc_f = float(scale_iv.b)
        max_f = [max(p[m][0] for p in pts) for m in range(n_m)]
        max_g = [max(p[m][1] for p in pts) for m in range(n_m)]
        u_log = [math.log(max(1e-6, min(1e6, max_g[m] / max(max_f[m], 1e-12)))) for m in range(n_m)]
        best_val = 1e30
        best_u = list(u_log)
        for it in range(80):
            lams = [math.exp(u) for u in u_log]
            sf_v = -1.0; sf_p = None
            sg_v = -1.0; sg_p = None
            for p in pts:
                vf = sum(lams[m] * p[m][0] * p[m][0] for m in range(n_m))
                vg = sum(p[m][1] * p[m][1] / lams[m] for m in range(n_m))
                if vf > sf_v: sf_v = vf; sf_p = p
                if vg > sg_v: sg_v = vg; sg_p = p
            sf_s, sg_s = sc_f * sf_v, sc_f * sg_v
            # Find optimal global scale tau > 0 to equalize sg_s/tau == hypot(h1_f, tau*sf_s + hp_f):
            lo_t, hi_t = 1e-4, 1e4
            for _ in range(30):
                mid_t = math.sqrt(lo_t * hi_t)
                if sg_s / mid_t > math.hypot(h1_f, mid_t * sf_s + hp_f):
                    lo_t = mid_t
                else:
                    hi_t = mid_t
            tau_o = math.sqrt(lo_t * hi_t)
            cur_v = max(sg_s / tau_o, math.hypot(h1_f, tau_o * sf_s + hp_f))
            if cur_v < best_val:
                best_val = cur_v
                best_u = [u + math.log(tau_o) for u in u_log]
            # Subgradient step on log(sf_v * sg_v) = log(sf_v) + log(sg_v) to minimize product S_f * S_g:
            grads = [
                (lams[m] * sf_p[m][0] ** 2) / max(sf_v, 1e-18)
                - (sg_p[m][1] ** 2 / lams[m]) / max(sg_v, 1e-18)
                for m in range(n_m)
            ]
            gn = math.sqrt(sum(g * g for g in grads)) + 1e-12
            step = 0.5 / math.sqrt(1.0 + it)
            u_log = [max(-12.0, min(12.0, u_log[m] - step * grads[m] / gn)) for m in range(n_m)]
        lams_iv = [mp.iv.mpf(f"{math.exp(u):.6g}") for u in best_u]
        sf_iv = mp.iv.mpf(0)
        sg_iv = mp.iv.mpf(0)
        for (e, yc) in y_boxes_iv_cache:
            ps = pairs_fn_iv(e, yc)
            vf_b = mp.iv.mpf(0)
            vg_b = mp.iv.mpf(0)
            for (fv, gv), lm in zip(ps, lams_iv):
                vf_b += lm * (fv ** 2)
                vg_b += (gv ** 2) / lm
            sf_iv = iv_max_hi(sf_iv, vf_b)
            sg_iv = iv_max_hi(sg_iv, vg_b)
        sf_sc = scale_iv * sf_iv
        sg_sc = scale_iv * sg_iv
        return iv_max_hi(sg_sc, mp.iv.sqrt(h_f1_iv ** 2 + (sf_sc + h_f2_pure1_iv) ** 2))

    a1_f, c1_f = float(hz["a_f1_pt"].b), float(hz["c_f1_L2"].b)
    a2_f, c2_f = float(hz["a_f2_pt"].b), float(hz["c_f2_L2"].b)
    H2_j0_f1 = _opt_and_cert_young_iv(_h2_j0_pairs_f(a1_f, c1_f, "both"), _h2_j0_pairs_iv(hz["a_f1_pt"], hz["c_f1_L2"], "both"), c_M3)
    H2_j0_f2p = _opt_and_cert_young_iv(_h2_j0_pairs_f(a2_f, c2_f, "pure1"), _h2_j0_pairs_iv(hz["a_f2_pt"], hz["c_f2_L2"], "pure1"), c_M3)
    H2_j0 = _opt_and_cert_cross_young_iv(_h2_j0_pairs_f(a2_f, c2_f, "cross"), _h2_j0_pairs_iv(hz["a_f2_pt"], hz["c_f2_L2"], "cross"), c_M3, H2_j0_f1, H2_j0_f2p)

    H2_j1_f1 = _opt_and_cert_young_iv(_h2_j1_pairs_f(a1_f, c1_f, False, "both"), _h2_j1_pairs_iv(hz["a_f1_pt"], hz["c_f1_L2"], False, "both"), c_M4)
    H2_j1_f2p = _opt_and_cert_young_iv(_h2_j1_pairs_f(a2_f, c2_f, True, "pure1"), _h2_j1_pairs_iv(hz["a_f2_pt"], hz["c_f2_L2"], True, "pure1"), c_M4)
    H2_j1 = (
        _opt_and_cert_cross_young_iv(_h2_j1_pairs_f(a2_f, c2_f, True, "cross"), _h2_j1_pairs_iv(hz["a_f2_pt"], hz["c_f2_L2"], True, "cross"), c_M4, H2_j1_f1, H2_j1_f2p)
        + mp.iv.mpf(6) * c_M4 * (hz["C_psi2_wt"] * R0_IV * hz["M_psi_L2"][2] * dh_D1)
    )

    Q1_inf = C_inf_Dw + d2_w * (hz["C_psi0_q1"] / R0_IV)
    Q1_L2 = mp.iv.mpf(1) + d2_w * hz["M_psi_L2"][0]
    DQ1_L2 = mp.iv.mpf(1) + d3_w * hz["M_psi_L2"][0] + d2_w * hz["M_psi_L2"][1]
    # Exact SymPy p2[U, V] = -(Dpsi_U DW_V + Dpsi_V DW_U) - D^2 h_sm (psi_U Dpsi_V + psi_V Dpsi_U) + 2 D(dh) Dpsi_U Dpsi_V (factor 2!):
    p2_j0 = mp.iv.mpf(2) * c_M2 * (hz["C_psi1_inf"] * Q1_L2 + hz["C_psi1_inf"] * hz["M_psi_L2"][1] * dh_D1)
    p2_j1 = mp.iv.mpf(2) * c_M3 * (
        hz["M_psi_L2"][2] * Q1_inf + hz["C_psi1_inf"] * DQ1_L2
        + mp.iv.mpf(2) * hz["C_psi1_inf"] * hz["M_psi_L2"][2] * dh_D1
        + hz["C_psi1_inf"] * hz["M_psi_L2"][1] * dh_rD2
    )
    L33_int_j0 = L33_int_j0_g + H2_j0 + sup_d1A * H0_eff * R0_IV * p2_j0
    L33_int_j1 = (
        L33_int_j1_g + H2_j1 + sup_d1A * H0_eff * R0_IV * (H2_j0 + p2_j1)
        + (sup_d2A * (H0_eff ** 2) + sup_d1A * D3h0_eff) * (R0_IV ** 2) * p2_j0
    )
    L33_int = mp.iv.sqrt(L33_int_j0 ** 2 + L33_int_j1 ** 2)

    # --- (D) Full rho-Weighted Angle Strip Bounds (Closes Audit P1-A, P2-A, P2-B, N7 + Hanzawa!) ---
    # 1. Exact 1/(2*pi)-normalized Slobodeckij seminorm |v|_{H^{1/2}(e)}^2 on weighted v = rho^{-0.75} D^2 w (Y_3)
    #    and v = rho^{+0.25} D^3 w (Y_4), matching Spec S20v4 Section 2.3 Y_3(e) & Y_4(e) identically!
    # 2. Exact 3-line strip L^4(e) theorem with certified PLANAR edge length L_plan_lo = L_3D_lo / sqrt(g_max) (Audit P2-B!).
    # 3. Exact 1-line C^{0,0.64} singular corner curvature commutator sqrt(L_hi^{0.28}/(pi*0.28))*(C_kg_sing/0.64) (Audit P2-A!).
    # 4. Explicit D^3 N[d_s grad h_0, grad w, grad w] boundary couplings in BOTH Y_3 and Y_4 (Audit Note N7!).
    # 5. Exact affine-linear inc48: L33_inc48 === 0 identically (Audit P0-B!).
    c0_tr = mp.iv.mpf(dom["c0_tr_ub"])
    c1_tr = mp.iv.mpf(dom["c1_tr_ub"])
    C_kg_sing_map = {
        "F1_e12":  mp.iv.mpf(ca["C_kg_sing_24k_ub"]),
        "F1_e48a": mp.iv.mpf(ca["C_kg_sing_24k_ub"]),
        "F1_e48b": mp.iv.mpf(ca["C_kg_sing_24k_ub"]),
        "F2_e24":  iv_max_hi(mp.iv.mpf(ca["C_kg_sing_24k_ub"]), mp.iv.mpf(ca["C_kg_sing_6d_ub"])),
        "F2_e48":  mp.iv.mpf(ca["C_kg_sing_24k_ub"]),
    }
    L_lo_map = {
        "F1_e12":  mp.iv.mpf(rb["e12"]["length_lo"]),
        "F1_e48a": mp.iv.mpf(rb["e48"]["length_lo"]),
        "F1_e48b": mp.iv.mpf(rb["e48"]["length_lo"]),
        "F2_e24":  mp.iv.mpf(rb["e24"]["length_lo"]),
        "F2_e48":  mp.iv.mpf(rb["e48"]["length_lo"]),
    }
    L_hi_map = {
        "F1_e12":  mp.iv.mpf(rb["e12"]["length_hi"]),
        "F1_e48a": mp.iv.mpf(rb["e48"]["length_hi"]),
        "F1_e48b": mp.iv.mpf(rb["e48"]["length_hi"]),
        "F2_e24":  mp.iv.mpf(rb["e24"]["length_hi"]),
        "F2_e48":  mp.iv.mpf(rb["e48"]["length_hi"]),
    }
    sq_gmax = mp.iv.sqrt(g_max)
    two_036 = mp.iv.mpf(2) ** mp.iv.mpf("0.36")

    def cert_strip_traces_iv(ek: str, mult_override=None) -> dict:
        st = dom["strips"][ek]
        H_s = mp.iv.mpf(st["H"])
        sin_lo = mp.iv.mpf(st["sin_lo"])
        cos_hi = mp.iv.mpf(st["cos_hi"])
        kg_e = mp.iv.mpf(st["kg_ub"])
        c_kg_s = C_kg_sing_map[ek]
        mult = mp.iv.mpf(st["mult_full_sym"] if mult_override is None else mult_override)
        L_plan_lo = L_lo_map[ek] / sq_gmax
        L_hi = L_hi_map[ek]

        def exact_tanh_coeff(alpha, beta):
            s_ab = mp.iv.sqrt(alpha / beta)
            r_ab = cos_hi * s_ab
            dist = mp.iv.mpf(1) + mp.iv.mpf("0.5") * (r_ab ** 2) + r_ab * mp.iv.sqrt(mp.iv.mpf(1) + mp.iv.mpf("0.25") * (r_ab ** 2))
            x_th = s_ab * (mp.iv.pi / L_hi) * H_s
            em2x = mp.iv.exp(-mp.iv.mpf(2) * x_th)
            th_v = (mp.iv.mpf(1) - em2x) / (mp.iv.mpf(1) + em2x)
            return (dist * mult) / (sin_lo * mp.iv.sqrt(alpha * beta) * th_v)

        c0_s = mult / (H_s * sin_lo)
        c1_s = mult / sin_lo
        tr_d1_l2 = mp.iv.sqrt(mp.iv.mpf("0.5") * c0_s + mp.iv.sqrt((mp.iv.mpf("0.5") * c0_s) ** 2 + (c1_s / R0_IV) ** 2))
        p2a_s = c0_s / (R0_IV ** 2)
        p2b_s = c1_s / (R0_IV ** 3)
        tr_d2_l2 = mp.iv.sqrt(mp.iv.mpf("0.5") * p2a_s + mp.iv.sqrt((mp.iv.mpf("0.5") * p2a_s) ** 2 + p2b_s ** 2))

        def wt_ibp_l2(k_ord: int, p_wt: mp.iv.mpf):
            a_v = (c0_s + mp.iv.mpf(2) * c1_s * p_wt / R0_IV) * (R0_IV ** (2 - 2 * k_ord))
            b_v = c1_s * (R0_IV ** (1 - 2 * k_ord))
            return mp.iv.sqrt(mp.iv.mpf("0.5") * a_v + mp.iv.sqrt((mp.iv.mpf("0.5") * a_v) ** 2 + b_v ** 2))

        tr_d0_m275_l2 = wt_ibp_l2(0, mp.iv.mpf("2.75"))
        tr_d0_m325_l2 = wt_ibp_l2(0, mp.iv.mpf("3.25"))
        tr_d1_m05_l2  = wt_ibp_l2(1, mp.iv.mpf("0.50"))
        tr_d1_m10_l2  = wt_ibp_l2(1, mp.iv.mpf("1.00"))
        tr_d1_m175_l2 = wt_ibp_l2(1, mp.iv.mpf("1.75"))
        tr_d1_m225_l2 = wt_ibp_l2(1, mp.iv.mpf("2.25"))
        tr_d2_m075_l2 = wt_ibp_l2(2, mp.iv.mpf("0.75"))
        tr_d2_m125_l2 = wt_ibp_l2(2, mp.iv.mpf("1.25"))
        tr_d3_p025_l2 = wt_ibp_l2(3, mp.iv.mpf("0.25"))

        jac_fac = mp.iv.sqrt(mult / sin_lo)
        s1c_iv = mp.iv.sqrt(mp.iv.mpf(1) + cos_hi)
        l4_wt_max_4 = mp.iv.mpf(0)
        n_th4, n_ph4 = 32, 16
        for k_t in range(n_th4):
            th_b = mp.iv.mpf([mp.mpf(k_t) * mp.pi / (2 * n_th4), mp.mpf(k_t + 1) * mp.pi / (2 * n_th4)])
            a_b = mp.iv.cos(th_b)
            b_b = mp.iv.sin(th_b)
            A_b = jac_fac * (a_b / R0_IV)
            B_b = jac_fac * ((b_b + mp.iv.mpf("0.75") * a_b) / (R0_IV ** 2))
            for k_p in range(n_ph4):
                ph_b = mp.iv.mpf([mp.mpf(k_p) * mp.pi / (2 * n_ph4), mp.mpf(k_p + 1) * mp.pi / (2 * n_ph4)])
                Bs_b = s1c_iv * B_b * mp.iv.cos(ph_b)
                Bn_b = s1c_iv * B_b * mp.iv.sin(ph_b) + A_b / H_s
                v4_b = (mp.iv.mpf(4) / L_plan_lo) * (A_b ** 2) * (Bn_b ** 2) + mp.iv.mpf(8) * A_b * Bs_b * (Bn_b ** 2)
                l4_wt_max_4 = iv_max_hi(l4_wt_max_4, v4_b)
        tr_d2_m075_l4 = l4_wt_max_4 ** mp.iv.mpf("0.25")

        c_iso = exact_tanh_coeff(mp.iv.mpf(1), mp.iv.mpf(1))
        c_ang_main = iv_max_hi(exact_tanh_coeff(mp.iv.mpf(1), mp.iv.mpf("2.25")), exact_tanh_coeff(mp.iv.mpf("0.75"), mp.iv.mpf(3)))
        c_ang_perp = iv_max_hi(exact_tanh_coeff(mp.iv.mpf(3), mp.iv.mpf("0.75")), exact_tanh_coeff(mp.iv.mpf("2.25"), mp.iv.mpf(1)))

        curv_comm_ang = (
            two_036 * mp.iv.sqrt((L_hi ** mp.iv.mpf("0.28")) / (mp.iv.pi * mp.iv.mpf("0.28"))) * (c_kg_s / mp.iv.mpf("0.64"))
            + mp.iv.sqrt(L_hi / (mp.iv.mpf(2) * mp.iv.pi)) * kg_e
        )
        c9_16 = mp.iv.mpf(9) / mp.iv.mpf(16)
        tr_ang_m075_h12 = (
            (mp.iv.sqrt(c_ang_main + c9_16 * c_iso) + cos_hi * mp.iv.sqrt(c_ang_perp + c9_16 * c_iso)) / (R0_IV ** 2)
            + curv_comm_ang * tr_d2_m075_l2
        )
        c49_16 = mp.iv.mpf(49) / mp.iv.mpf(16)
        tr_d1_m175_h12 = (mp.iv.sqrt(mp.iv.mpf(1) + c49_16) * mp.iv.sqrt(c_iso) / R0_IV) + curv_comm_ang * tr_d1_m175_l2
        tr_d0_m275_h12 = (mp.iv.sqrt(mp.iv.mpf(1) + mp.iv.mpf("2.75") ** 2) * mp.iv.sqrt(c_iso))
        tr_iso_m075_h12 = (mp.iv.sqrt(mp.iv.mpf(25) / mp.iv.mpf(16)) * mp.iv.sqrt(c_iso)) / (R0_IV ** 2)
        tr_d3_p025_h12 = (
            (mp.iv.sqrt(mp.iv.mpf(17)) / mp.iv.mpf(4)) * mp.iv.sqrt(c_iso) / (R0_IV ** 3)
            + curv_comm_ang * tr_d3_p025_l2
        )
        return {
            "L_hi": L_hi, "L_plan_lo": L_plan_lo, "curv_comm_ang": curv_comm_ang,
            "c0_s": c0_s, "c1_s": c1_s,
            "tr_d0_m275_l2": tr_d0_m275_l2, "tr_d0_m325_l2": tr_d0_m325_l2,
            "tr_d0_m275_h12": tr_d0_m275_h12,
            "tr_d1_l2": tr_d1_l2, "tr_d2_l2": tr_d2_l2,
            "tr_d1_m05_l2": tr_d1_m05_l2, "tr_d1_m10_l2": tr_d1_m10_l2,
            "tr_d1_m175_l2": tr_d1_m175_l2, "tr_d1_m225_l2": tr_d1_m225_l2,
            "tr_d1_m175_h12": tr_d1_m175_h12,
            "tr_d2_m075_l2": tr_d2_m075_l2, "tr_d2_m125_l2": tr_d2_m125_l2,
            "tr_d2_m075_l4": tr_d2_m075_l4,
            "tr_ang_m075_h12": tr_ang_m075_h12, "tr_iso_m075_h12": tr_iso_m075_h12,
            "tr_d3_p025_l2": tr_d3_p025_l2, "tr_d3_p025_h12": tr_d3_p025_h12,
        }

    st_12 = cert_strip_traces_iv("F1_e12")
    st_24 = cert_strip_traces_iv("F2_e24")
    st_48b = cert_strip_traces_iv("F1_e48b")
    st_48f2 = cert_strip_traces_iv("F2_e48")
    assert int(dom["f1_e48_cover_mult"]) == 2
    st_48a_m1 = cert_strip_traces_iv("F1_e48a", mult_override=1.0)
    st_48a_m2 = cert_strip_traces_iv("F1_e48a", mult_override=2.0)

    f2_n7_inf = H0_eff
    f2_n7_hol = two_036 * (H0_eff + M136_all * (R0_IV ** mp.iv.mpf("-0.36"))) / (mp.iv.mpf("0.64") * r0_064)

    # Exact d = 0 boundary Hanzawa derivative structure on e48 (two-ended C^infty collar h_{L48,4}!):
    #   d_d psi(s, 0) = (eta'(0) / h_{L48,4}(s)) * a(s) * W_opp(s)   [NO DW_opp!]
    #   d_s psi(s, 0) = a'(s) * W_opp(s) + a(s) * d_s W_opp(s)       [NO eta'(0)!]
    #   (R0*rho)^2 |d_s(eta'(0) / h_{L48,4})| <= eta'(0) * q_hsm[1] / h_rat_lo (EXACT for two-ended collar P1-C!)
    eta_p0 = mp.iv.mpf("1.9")
    c_dp0 = eta_p0 / hz["h_rat_lo"]
    c_dp0_d = eta_p0 * hz["q_hsm"][1] / hz["h_rat_lo"]
    C_w_q1_b = (C_inf_w ** (mp.iv.mpf(7) / mp.iv.mpf(11))) * (C_inf_w_wt ** (mp.iv.mpf(4) / mp.iv.mpf(11)))
    C_psi1_bdry_u = mp.iv.sqrt(
        ((c_dp0 / R0_IV) * rho_th_rat * C_w_q1_b) ** 2
        + ((a_r[1] / R0_IV) * rho_th_rat * C_w_q1_b + jac_th * C_inf_Dw) ** 2
    ) * hz["mu_st_48"]
    # Single-collar (mult = 1) worst strip across (e48b, e48a_m1) on F1+, with rho_th_rat pullback weights:
    #   Because f1_e48_cover_mult == 2 (x_a^2 + x_b^2 <= 2 ||W_1||^2):
    #   - Sum over (1a, 1b) of bilinear (psi_sheet, W_sheet) uses ||S||_2 = a_f1_pt and x_a^2+x_b^2 <= 2 => factor 2 * a_f1_pt per copy!
    #   - On F2 (sheet 2), psi_2 = a_f2_each*(W_1a + W_1b) has x_a + x_b <= sqrt(2)*sqrt(x_a^2+x_b^2) <= 2 ||W_1|| => factor a_f2_pt!
    c0_48m1 = iv_max_hi(st_48b["c0_s"], st_48a_m1["c0_s"])
    c1_48m1 = iv_max_hi(st_48b["c1_s"], st_48a_m1["c1_s"])
    c0_48f2 = st_48f2["c0_s"]
    c1_48f2 = st_48f2["c1_s"]
    tr48m1_d0_m275 = iv_max_hi(st_48b["tr_d0_m275_l2"], st_48a_m1["tr_d0_m275_l2"]) * (rho_th_rat ** mp.iv.mpf("2.75"))
    tr48m1_d0_m325 = iv_max_hi(st_48b["tr_d0_m325_l2"], st_48a_m1["tr_d0_m325_l2"]) * (rho_th_rat ** mp.iv.mpf("3.25"))
    tr48m1_d0_m275_h12 = iv_max_hi(st_48b["tr_d0_m275_h12"], st_48a_m1["tr_d0_m275_h12"]) * (rho_th_rat ** mp.iv.mpf("2.75"))
    tr48m1_d1_m175 = iv_max_hi(st_48b["tr_d1_m175_l2"], st_48a_m1["tr_d1_m175_l2"]) * (rho_th_rat ** mp.iv.mpf("1.75"))
    tr48m1_d1_m225 = iv_max_hi(st_48b["tr_d1_m225_l2"], st_48a_m1["tr_d1_m225_l2"]) * (rho_th_rat ** mp.iv.mpf("2.25"))
    tr48m1_d1_m175_h12 = iv_max_hi(st_48b["tr_d1_m175_h12"], st_48a_m1["tr_d1_m175_h12"]) * (rho_th_rat ** mp.iv.mpf("1.75"))
    tr48m1_d2_m125 = iv_max_hi(st_48b["tr_d2_m125_l2"], st_48a_m1["tr_d2_m125_l2"]) * (rho_th_rat ** mp.iv.mpf("1.25"))
    tr48m1_d2_m075_l2 = iv_max_hi(st_48b["tr_d2_m075_l2"], st_48a_m1["tr_d2_m075_l2"]) * (rho_th_rat ** mp.iv.mpf("0.75"))
    tr48m1_d2_m075_l4 = iv_max_hi(st_48b["tr_d2_m075_l4"], st_48a_m1["tr_d2_m075_l4"]) * (rho_th_rat ** mp.iv.mpf("0.75"))
    tr48m1_ang_m075_h12 = iv_max_hi(st_48b["tr_ang_m075_h12"], st_48a_m1["tr_ang_m075_h12"]) * (rho_th_rat ** mp.iv.mpf("0.75"))

    def ang_graph_parts_iv(st_d: dict, d2n_use, d3n_use):
        """Pure-graph (no Hanzawa) angle residual (j0, j1, j32_tot) for a single sheet."""
        L_hi_e = st_d["L_hi"]
        hol_fac = mp.iv.sqrt((L_hi_e ** mp.iv.mpf("0.28")) / (mp.iv.pi * mp.iv.mpf("0.28")))
        l4_fac = ((mp.iv.mpf(2) * L_hi_e) ** mp.iv.mpf("0.25")) / mp.iv.sqrt(mp.iv.pi)
        fub_h12 = mp.iv.sqrt(mp.iv.mpf(4) / mp.iv.pi)
        j0 = d2n_use * mp.iv.sqrt(R0_IV) * C_inf_Dw * st_d["tr_d1_m225_l2"]
        j1 = (
            d2n_use * (R0_IV ** mp.iv.mpf("1.5")) * mp.iv.mpf(2) * C_inf_Dw * st_d["tr_d2_m125_l2"]
            + d3n_use * (R0_IV ** mp.iv.mpf("1.5")) * H0_eff * C_inf_Dw * st_d["tr_d1_m175_l2"]
        )
        j32_lin = d2n_use * mp.iv.mpf(2) * (R0_IV ** 2) * C_inf_Dw * st_d["tr_ang_m075_h12"]
        j32_quad = d2n_use * mp.iv.mpf(2) * l4_fac * (R0_IV ** 2) * st_d["tr_d2_m075_l2"] * st_d["tr_d2_m075_l4"]
        uw_l2 = C_inf_Dw * st_d["tr_d1_m175_l2"]
        uw_h1 = C_inf_Dw * ((mp.iv.mpf("1.75") / R0_IV) * st_d["tr_d1_m225_l2"] + mp.iv.mpf(2) * st_d["tr_d2_m125_l2"])
        uw_h12 = fub_h12 * mp.iv.sqrt(uw_l2 * uw_h1)
        j32_n7 = d3n_use * (R0_IV ** 2) * (f2_n7_inf * uw_h12 + hol_fac * f2_n7_hol * uw_l2)
        return j0, j1, j32_lin + j32_n7 + j32_quad

    # Mirror edges e12 (F1) & e24 (F2): pure graph (zero Hanzawa collar!), orthogonal faces => max(e12, e24) per channel!
    e12_j0, e12_j1, e12_j32 = ang_graph_parts_iv(st_12, A_N["sup_d2N_e12"], A_N["sup_d3N_e12"])
    e24_j0, e24_j1, e24_j32 = ang_graph_parts_iv(st_24, A_N["sup_d2N_e24"], A_N["sup_d3N_e24"])
    L33_e12_e24_j0 = iv_max_hi(e12_j0, e24_j0)
    L33_e12_e24_j1 = iv_max_hi(e12_j1, e24_j1)
    L33_e12_e24_j32 = iv_max_hi(e12_j32, e24_j32)
    L33_e12_e24 = mp.iv.sqrt(L33_e12_e24_j0 ** 2 + L33_e12_e24_j1 ** 2 + L33_e12_e24_j32 ** 2)

    # --- Exact SymPy-Verified e48 Angle Residual N1b - C3^T N1a + N2 Split into (j0, j1, j32) ---
    # Exact 100%-sound cross-face bound for ALL independent unit U=(U1,U2), V=(V1,V2):
    #   alpha_1 = (||U1||^2 + ||V1||^2)/2 in [0, 1]  =>  ||D^2(ang48)[U,V]|| <= max(A11 + S_f12, A22 + S_g12)!
    # Where A11 covers (N1b - C3^T N1a) + pure-(W1,W1) terms in N2, A22 covers pure-graph (W2,W2) in N2,
    # and (S_f12, S_g12) covers cross (W1,W2) Hanzawa terms in N2 with EXACT factor 2 for U <-> V!
    L_hi_48 = st_48b["L_hi"]
    hol_48 = mp.iv.sqrt((L_hi_48 ** mp.iv.mpf("0.28")) / (mp.iv.pi * mp.iv.mpf("0.28")))
    l4_48 = ((mp.iv.mpf(2) * L_hi_48) ** mp.iv.mpf("0.25")) / mp.iv.sqrt(mp.iv.pi)
    fub_48 = mp.iv.sqrt(mp.iv.mpf(4) / mp.iv.pi)

    def _wt_tr_E_f(c0_f, c1_f, k_ord: int, p_wt: float, ek: float, ek1: float) -> float:
        av = (c0_f + 2.0 * c1_f * p_wt / R0_f) * (R0_f ** (2 - 2 * k_ord))
        bv = c1_f * (R0_f ** (1 - 2 * k_ord))
        return math.sqrt(av * ek * ek + 2.0 * bv * ek * ek1)

    def _wt_tr_E_iv(c0_iv, c1_iv, k_ord: int, p_wt: mp.iv.mpf, ek, ek1):
        av = (c0_iv + mp.iv.mpf(2) * c1_iv * p_wt / R0_IV) * (R0_IV ** (2 - 2 * k_ord))
        bv = c1_iv * (R0_IV ** (1 - 2 * k_ord))
        return mp.iv.sqrt(av * (ek ** 2) + mp.iv.mpf(2) * bv * ek * ek1)

    def _opt_and_cert_ang_cross_iv(pairs_fn_f, pairs_fn_iv, scale_iv, a11_iv, a22_iv) -> mp.iv.mpf:
        """100%-sound linear cross-face Young certifier: max(A11 + S_f, A22 + S_g) over ALL independent U, V in X_3!"""
        pts = [pairs_fn_f(e, yc) for (e, yc) in y_grid_f_cache]
        n_m = len(pts[0])
        a11_f, a22_f, sc_f = float(a11_iv.b), float(a22_iv.b), float(scale_iv.b)
        max_f = [max(p[m][0] for p in pts) for m in range(n_m)]
        max_g = [max(p[m][1] for p in pts) for m in range(n_m)]
        u_log = [math.log(max(1e-6, min(1e6, max_g[m] / max(max_f[m], 1e-12)))) for m in range(n_m)]
        best_val = 1e30; best_u = list(u_log)
        for it in range(80):
            lams = [math.exp(u) for u in u_log]
            sf_v = -1.0; sf_p = None; sg_v = -1.0; sg_p = None
            for p in pts:
                vf = sum(lams[m] * p[m][0] ** 2 for m in range(n_m))
                vg = sum(p[m][1] ** 2 / lams[m] for m in range(n_m))
                if vf > sf_v: sf_v = vf; sf_p = p
                if vg > sg_v: sg_v = vg; sg_p = p
            sf_s, sg_s = sc_f * sf_v, sc_f * sg_v
            # Solve a11_f + tau*sf_s == a22_f + sg_s/tau (exact quadratic in tau > 0!):
            diff_a = a11_f - a22_f
            disc = diff_a * diff_a + 4.0 * sf_s * sg_s
            tau_o = max(1e-6, (-diff_a + math.sqrt(disc)) / max(2.0 * sf_s, 1e-18))
            cur_v = max(a11_f + tau_o * sf_s, a22_f + sg_s / tau_o)
            if cur_v < best_val:
                best_val = cur_v
                best_u = [u + math.log(tau_o) for u in u_log]
            grads = [
                (lams[m] * sf_p[m][0] ** 2) / max(sf_v, 1e-18)
                - (sg_p[m][1] ** 2 / lams[m]) / max(sg_v, 1e-18)
                for m in range(n_m)
            ]
            gn = math.sqrt(sum(g * g for g in grads)) + 1e-12
            step = 0.5 / math.sqrt(1.0 + it)
            u_log = [max(-12.0, min(12.0, u_log[m] - step * grads[m] / gn)) for m in range(n_m)]
        lams_iv = [mp.iv.mpf(f"{math.exp(u):.6g}") for u in best_u]
        sf_iv = mp.iv.mpf(0); sg_iv = mp.iv.mpf(0)
        for (e, yc) in y_boxes_iv_cache:
            ps = pairs_fn_iv(e, yc)
            vf_b = mp.iv.mpf(0); vg_b = mp.iv.mpf(0)
            for (fv, gv), lm in zip(ps, lams_iv):
                vf_b += lm * (fv ** 2)
                vg_b += (gv ** 2) / lm
            sf_iv = iv_max_hi(sf_iv, vf_b)
            sg_iv = iv_max_hi(sg_iv, vg_b)
        return iv_max_hi(a11_iv + scale_iv * sf_iv, a22_iv + scale_iv * sg_iv)

    # Pure F2 graph on e48 (A22):
    a22_j0, a22_j1, a22_j32 = ang_graph_parts_iv(st_48f2, sup_d2N, sup_d3N)

    # (D.1) Exact SymPy-verified j0 channel of ang48 (goes into L33_j0 with K3_hom_0!):
    #   Uses Way 2 (||rho^{-3.25} W||_{L^2(e)} * |DW|_inf) + Young on S_+^3 with EXACT factor 2 for U <-> V!
    c0_m1_f, c1_m1_f = float(c0_48m1.b), float(c1_48m1.b)
    c0_f2_f, c1_f2_f = float(c0_48f2.b), float(c1_48f2.b)
    mu48_f = float(hz["mu_st_48"].b)
    cdp0_f, cdp0d_f = float(c_dp0.b), float(c_dp0_d.b)
    ar1_f, ar2_f = float(a_r[1].b), float(a_r[2].b)
    rtr_f = float(rho_th_rat.b)
    sd1n_f, sd2n_f, sd3n_f = float(sup_d1N.b), float(sup_d2N.b), float(sup_d3N.b)
    h0e_f = float(H0_eff.b)
    sq_R0_f = math.sqrt(R0_f)

    def _ang48_j0_f1_f(e, yc):
        e0, e1, e2, e3 = e
        dw_g, mwr, md1w, _, _, _, _, _ = yc
        tr0_m325 = _wt_tr_E_f(c0_m1_f, c1_m1_f, 0, 3.25, e0, e1) * (rtr_f ** 3.25)
        tr1_m225 = _wt_tr_E_f(c0_m1_f, c1_m1_f, 1, 2.25, e1, e2)
        tr1_m225_r = tr1_m225 * (rtr_f ** 2.25)
        # Sheet 1a + 1b pure-F1: factor 2 on graph (2 sheets, cover_mult=2) + factor 2*a_f1_pt per copy on Hanzawa!
        # Wait: graph D^2 N[p1(U), p1(V)] is ONE symmetric copy (weight 0.5 in 2*B -> multiply by 1/sqrt(2) on f, g or put factor 0.5 inside f):
        p1_inf_1 = dw_g + a1_f * d2w_f * mwr + a1_f * dh1_f * mu48_f * (cdp0_f * mwr + jac_f * dw_g)
        p1_l2_1 = tr1_m225 + a1_f * (d2w_f / R0_f) * tr0_m325 + a1_f * dh1_f * mu48_f * ((cdp0_f / R0_f) * tr0_m325 + jac_f * tr1_m225_r)
        # Pure-W1 part inside N2: a_f2_pt^2 * (d2_w * ...)^2 (tiny!):
        p1_inf_2p = a2_f * d2w_f * mwr + a2_f * dh1_f * mu48_f * (cdp0_f * mwr + jac_f * dw_g)
        p1_l2_2p = a2_f * (d2w_f / R0_f) * tr0_m325 + a2_f * dh1_f * mu48_f * ((cdp0_f / R0_f) * tr0_m325 + jac_f * tr1_m225_r)
        # Hanzawa p2[U,V] = -(Dpsi_U DW_V + Dpsi_V DW_U) - D^2 h_sm (psi_U Dpsi_V + psi_V Dpsi_U) + 2 D(dh) Dpsi_U Dpsi_V:
        #   In sqrt(R0) * ||rho^{-2.25} Dpsi_U DW_V||_{L^2}:
        #     d_d psi * DW: (cdp0 / sqrt(R0)) * tr0_m325 * dw_g  [Way 2!]
        #     d_s psi * DW: (ar1 / sqrt(R0)) * tr0_m325 * dw_g + sqrt(R0) * jac * tr1_m225_r * dw_g
        dpsi_w_l2 = mu48_f * (((cdp0_f + ar1_f) / sq_R0_f) * tr0_m325 + sq_R0_f * jac_f * tr1_m225_r)
        c1_m = float(c_M2.b)
        return [
            (sd2n_f * sq_R0_f * p1_inf_1, p1_l2_1),  # factor 2 on F1 graph (sum of 1a+1b) = weight 1.0 in Young!
            (0.5 * sd2n_f * sq_R0_f * p1_inf_2p, p1_l2_2p),
            (2.0 * a1_f * sd1n_f * c1_m * dpsi_w_l2, dw_g),
            (2.0 * a1_f * sd1n_f * c1_m * dpsi_w_l2, a1_f * d2w_f * mwr + a1_f * dh1_f * mu48_f * (cdp0_f * mwr + jac_f * dw_g)),
            (a2_f * sd1n_f * c1_m * dpsi_w_l2, a2_f * d2w_f * mwr + a2_f * dh1_f * mu48_f * (cdp0_f * mwr + jac_f * dw_g)),
        ]

    def _ang48_j0_f1_iv(e, yc):
        e0, e1, e2, e3 = e
        dw_g, mwr, md1w, _, _, _, _, _ = yc
        tr0_m325 = _wt_tr_E_iv(c0_48m1, c1_48m1, 0, mp.iv.mpf("3.25"), e0, e1) * (rho_th_rat ** mp.iv.mpf("3.25"))
        tr1_m225 = _wt_tr_E_iv(c0_48m1, c1_48m1, 1, mp.iv.mpf("2.25"), e1, e2)
        tr1_m225_r = tr1_m225 * (rho_th_rat ** mp.iv.mpf("2.25"))
        a1_i, a2_i = hz["a_f1_pt"], hz["a_f2_pt"]
        sq_R0 = mp.iv.sqrt(R0_IV)
        p1_inf_1 = dw_g + a1_i * d2_w * mwr + a1_i * dh_D1 * hz["mu_st_48"] * (c_dp0 * mwr + jac_th * dw_g)
        p1_l2_1 = tr1_m225 + a1_i * (d2_w / R0_IV) * tr0_m325 + a1_i * dh_D1 * hz["mu_st_48"] * ((c_dp0 / R0_IV) * tr0_m325 + jac_th * tr1_m225_r)
        p1_inf_2p = a2_i * d2_w * mwr + a2_i * dh_D1 * hz["mu_st_48"] * (c_dp0 * mwr + jac_th * dw_g)
        p1_l2_2p = a2_i * (d2_w / R0_IV) * tr0_m325 + a2_i * dh_D1 * hz["mu_st_48"] * ((c_dp0 / R0_IV) * tr0_m325 + jac_th * tr1_m225_r)
        dpsi_w_l2 = hz["mu_st_48"] * (((c_dp0 + a_r[1]) / sq_R0) * tr0_m325 + sq_R0 * jac_th * tr1_m225_r)
        return [
            (sup_d2N * sq_R0 * p1_inf_1, p1_l2_1),
            (mp.iv.mpf("0.5") * sup_d2N * sq_R0 * p1_inf_2p, p1_l2_2p),
            (mp.iv.mpf(2) * a1_i * sup_d1N * c_M2 * dpsi_w_l2, dw_g),
            (mp.iv.mpf(2) * a1_i * sup_d1N * c_M2 * dpsi_w_l2, a1_i * d2_w * mwr + a1_i * dh_D1 * hz["mu_st_48"] * (c_dp0 * mwr + jac_th * dw_g)),
            (a2_i * sup_d1N * c_M2 * dpsi_w_l2, a2_i * d2_w * mwr + a2_i * dh_D1 * hz["mu_st_48"] * (c_dp0 * mwr + jac_th * dw_g)),
        ]

    def _ang48_j0_cross_f(e, yc):
        e0, e1, e2, e3 = e
        dw_g, mwr, _, _, _, _, _, _ = yc
        tr0_m325 = _wt_tr_E_f(c0_m1_f, c1_m1_f, 0, 3.25, e0, e1) * (rtr_f ** 3.25)
        tr1_m225_r = _wt_tr_E_f(c0_m1_f, c1_m1_f, 1, 2.25, e1, e2) * (rtr_f ** 2.25)
        tr1_m225_f2 = _wt_tr_E_f(c0_f2_f, c1_f2_f, 1, 2.25, e1, e2)
        dpsi_w_l2 = mu48_f * (((cdp0_f + ar1_f) / sq_R0_f) * tr0_m325 + sq_R0_f * jac_f * tr1_m225_r)
        c1_m = float(c_M2.b)
        return [
            (a2_f * sd1n_f * c1_m * dpsi_w_l2, dw_g),
            (a2_f * sd2n_f * sq_R0_f * (d2w_f * mwr + dh1_f * mu48_f * (cdp0_f * mwr + jac_f * dw_g)), tr1_m225_f2),
        ]

    def _ang48_j0_cross_iv(e, yc):
        e0, e1, e2, e3 = e
        dw_g, mwr, _, _, _, _, _, _ = yc
        tr0_m325 = _wt_tr_E_iv(c0_48m1, c1_48m1, 0, mp.iv.mpf("3.25"), e0, e1) * (rho_th_rat ** mp.iv.mpf("3.25"))
        tr1_m225_r = _wt_tr_E_iv(c0_48m1, c1_48m1, 1, mp.iv.mpf("2.25"), e1, e2) * (rho_th_rat ** mp.iv.mpf("2.25"))
        tr1_m225_f2 = _wt_tr_E_iv(c0_48f2, c1_48f2, 1, mp.iv.mpf("2.25"), e1, e2)
        a2_i = hz["a_f2_pt"]
        sq_R0 = mp.iv.sqrt(R0_IV)
        dpsi_w_l2 = hz["mu_st_48"] * (((c_dp0 + a_r[1]) / sq_R0) * tr0_m325 + sq_R0 * jac_th * tr1_m225_r)
        return [
            (a2_i * sup_d1N * c_M2 * dpsi_w_l2, dw_g),
            (a2_i * sup_d2N * sq_R0 * (d2_w * mwr + dh_D1 * hz["mu_st_48"] * (c_dp0 * mwr + jac_th * dw_g)), tr1_m225_f2),
        ]

    a11_j0 = _opt_and_cert_young_iv(_ang48_j0_f1_f, _ang48_j0_f1_iv, mp.iv.mpf(1))
    L33_ang48_j0 = _opt_and_cert_ang_cross_iv(_ang48_j0_cross_f, _ang48_j0_cross_iv, mp.iv.mpf(1), a11_j0, a22_j0)

    # (D.2) Exact SymPy-verified j1 channel of ang48 (goes into L33_j1 with K3_hom_1 ~ 450!):
    def _ang48_j1_sheet_iv(st_d: dict, ap_iv, mult_f1_factor: mp.iv.mpf, include_cross_only: bool = False):
        """Exact SymPy j1 bound for sheet(s) on e48 (includes exact factor 2 for U <-> V on all Hanzawa terms!)."""
        p1_inf_e = C_inf_Dw + ap_iv * (d2_w / R0_IV) * rho_th_rat * C_w_q1_b + ap_iv * C_psi1_bdry_u * dh_D1
        p1_m175_l2 = (
            st_d["tr_d1_m175_l2"]
            + ap_iv * (d2_w / R0_IV) * tr48m1_d0_m325
            + ap_iv * dh_D1 * hz["mu_st_48"] * ((c_dp0 / R0_IV) * tr48m1_d0_m325 + jac_th * tr48m1_d1_m225)
        )
        dp1_m125_l2 = (
            st_d["tr_d2_m125_l2"]
            + ap_iv * ((d3_w + d2_w * a_r[1]) / (R0_IV ** 2)) * tr48m1_d0_m325
            + ap_iv * (d2_w / R0_IV) * jac_th * tr48m1_d1_m225
            + ap_iv * (dh_rD2 / R0_IV + dh_D1 * (c_dp0_d + a_r[1]) / R0_IV) * hz["mu_st_48"] * ((c_dp0 / R0_IV) * tr48m1_d0_m325 + jac_th * tr48m1_d1_m225)
            + ap_iv * dh_D1 * hz["mu_st_48"] * jac_th * tr48m1_d2_m125
        )
        c_psi1_b = ap_iv * C_psi1_bdry_u
        ds_dpsi_m125_l2 = ap_iv * hz["mu_st_48"] * (
            ((c_dp0_d + c_dp0 * a_r[1] + a_r[2]) / (R0_IV ** 2)) * tr48m1_d0_m325
            + ((c_dp0 + mp.iv.mpf(2) * a_r[1]) / R0_IV) * jac_th * tr48m1_d1_m225
            + jac_th * tr48m1_d2_m125
        )
        dpsi_m225_l2 = ap_iv * hz["mu_st_48"] * ((c_dp0 / R0_IV) * tr48m1_d0_m325 + jac_th * tr48m1_d1_m225)
        j1_g = (
            sup_d2N * (R0_IV ** mp.iv.mpf("1.5")) * mp.iv.mpf(2) * p1_inf_e * dp1_m125_l2
            + sup_d3N * (R0_IV ** mp.iv.mpf("1.5")) * H0_eff * p1_inf_e * p1_m175_l2
        )
        # Exact factor 2 for D^2(Dpsi^T DW)[U,V] = Dpsi_U^T DW_V + Dpsi_V^T DW_U!
        hz_1 = mp.iv.mpf(2) * sup_d1N * c_M3 * (R0_IV ** mp.iv.mpf("1.5")) * (
            c_psi1_b * dp1_m125_l2 + p1_inf_e * ds_dpsi_m125_l2
            + dh_D1 * c_psi1_b * ds_dpsi_m125_l2 + (dh_rD2 / R0_IV) * c_psi1_b * dpsi_m225_l2
        )
        return mult_f1_factor * (j1_g + hz_1)

    # (D.3) Exact SymPy-verified j32 channel of ang48 (goes into L33_top with K3_hom_top ~ 15!):
    def _ang48_j32_sheet_iv(st_d: dict, ap_iv, mult_f1_factor: mp.iv.mpf):
        p1_inf_e = C_inf_Dw + ap_iv * (d2_w / R0_IV) * rho_th_rat * C_w_q1_b + ap_iv * C_psi1_bdry_u * dh_D1
        p1_m225_l2 = st_d["tr_d1_m225_l2"] + ap_iv * (d2_w / R0_IV) * tr48m1_d0_m325 + ap_iv * dh_D1 * hz["mu_st_48"] * ((c_dp0 / R0_IV) * tr48m1_d0_m325 + jac_th * tr48m1_d1_m225)
        p1_m175_l2 = st_d["tr_d1_m175_l2"] + ap_iv * (d2_w / R0_IV) * tr48m1_d0_m325 + ap_iv * dh_D1 * hz["mu_st_48"] * ((c_dp0 / R0_IV) * tr48m1_d0_m325 + jac_th * tr48m1_d1_m225)
        dp1_m125_l2 = st_d["tr_d2_m125_l2"] + ap_iv * ((d3_w + d2_w * a_r[1]) / (R0_IV ** 2)) * tr48m1_d0_m325 + ap_iv * (d2_w / R0_IV) * jac_th * tr48m1_d1_m225 + ap_iv * dh_D1 * hz["mu_st_48"] * jac_th * tr48m1_d2_m125
        dp1_m075_l2 = st_d["tr_d2_m075_l2"] + ap_iv * ((d3_w + d2_w * a_r[1]) / (R0_IV ** 2)) * tr48m1_d0_m275 + ap_iv * (d2_w / R0_IV) * jac_th * tr48m1_d1_m175 + ap_iv * dh_D1 * hz["mu_st_48"] * jac_th * tr48m1_d2_m075_l2
        dp1_m075_h12 = (
            st_d["tr_ang_m075_h12"]
            + ap_iv * ((d3_w + d2_w * a_r[1]) / (R0_IV ** 2)) * (tr48m1_d0_m275_h12 + hol_48 * f2_n7_hol * tr48m1_d0_m325)
            + ap_iv * (d2_w / R0_IV) * jac_th * (tr48m1_d1_m175_h12 + hol_48 * f2_n7_hol * tr48m1_d1_m225)
            + ap_iv * dh_D1 * hz["mu_st_48"] * jac_th * tr48m1_ang_m075_h12
        )
        dp1_m075_l4 = st_d["tr_d2_m075_l4"] + (L_hi_48 ** mp.iv.mpf("0.25")) * ap_iv * (
            ((d3_w + d2_w * a_r[1]) / (R0_IV ** 2)) * rho_th_rat * C_w_q1_b
            + (d2_w / R0_IV) * jac_th * C_inf_Dw
            + dh_D1 * (hz["C_psi2_wt"] / hz["a_f1_pt"])
        )
        j32_lin = sup_d2N * mp.iv.mpf(2) * (R0_IV ** 2) * p1_inf_e * dp1_m075_h12
        j32_quad = sup_d2N * mp.iv.mpf(2) * l4_48 * (R0_IV ** 2) * dp1_m075_l2 * dp1_m075_l4
        uw_l2 = p1_inf_e * p1_m175_l2
        uw_h1 = p1_inf_e * ((mp.iv.mpf("1.75") / R0_IV) * p1_m225_l2 + mp.iv.mpf(2) * dp1_m125_l2)
        uw_h12 = fub_48 * mp.iv.sqrt(uw_l2 * uw_h1)
        j32_n7 = sup_d3N * (R0_IV ** 2) * (f2_n7_inf * uw_h12 + hol_48 * f2_n7_hol * uw_l2)

        c_psi1_b = ap_iv * C_psi1_bdry_u
        ds_dpsi_m075_l2 = ap_iv * hz["mu_st_48"] * (
            ((c_dp0_d + c_dp0 * a_r[1] + a_r[2]) / (R0_IV ** 2)) * tr48m1_d0_m275
            + ((c_dp0 + mp.iv.mpf(2) * a_r[1]) / R0_IV) * jac_th * tr48m1_d1_m175
            + jac_th * tr48m1_d2_m075_l2
        )
        ds_dpsi_m075_h12 = ap_iv * hz["mu_st_48"] * (
            ((c_dp0_d + c_dp0 * a_r[1] + a_r[2]) / (R0_IV ** 2)) * (tr48m1_d0_m275_h12 + (mp.iv.sqrt(L_hi_48 / (mp.iv.mpf(2) * mp.iv.pi)) / R0_IV) * tr48m1_d0_m325)
            + ((c_dp0 + mp.iv.mpf(2) * a_r[1]) / R0_IV) * jac_th * (tr48m1_d1_m175_h12 + (mp.iv.sqrt(L_hi_48 / (mp.iv.mpf(2) * mp.iv.pi)) / R0_IV) * tr48m1_d1_m225)
            + jac_th * tr48m1_ang_m075_h12
        )
        ds_dpsi_m075_l4 = ap_iv * hz["mu_st_48"] * (
            (L_hi_48 ** mp.iv.mpf("0.25")) * (
                ((c_dp0_d + c_dp0 * a_r[1] + a_r[2]) / (R0_IV ** 2)) * rho_th_rat * C_w_q1_b
                + ((c_dp0 + mp.iv.mpf(2) * a_r[1]) / R0_IV) * jac_th * C_inf_Dw
            )
            + jac_th * tr48m1_d2_m075_l4
        )
        # Exact factor 2 for D^2(Dpsi^T DW)[U,V] = Dpsi_U^T DW_V + Dpsi_V^T DW_U!
        hz_32 = mp.iv.mpf(2) * sup_d1N * c_M3 * (R0_IV ** 2) * (
            c_psi1_b * dp1_m075_h12
            + l4_48 * ds_dpsi_m075_l4 * dp1_m075_l2
            + p1_inf_e * ds_dpsi_m075_h12
            + l4_48 * dp1_m075_l4 * ds_dpsi_m075_l2
            + mp.iv.mpf(2) * dh_D1 * (c_psi1_b * ds_dpsi_m075_h12 + l4_48 * ds_dpsi_m075_l4 * ds_dpsi_m075_l2)
        )
        return mult_f1_factor * (j32_lin + j32_n7 + j32_quad + hz_32)

    # Combine F1 (N1b - C3^T N1a, cover_mult == 2 => mult_f1_factor = 2 on st_48m1) + N2 (st_48f2)
    # via 100%-sound sum A11 + A22 (conservatively upper-bounding the exact 2x2 face matrix norm for j1 & j32!):
    # Note: for N2, any term bilinear in (W1, W2) or (W1, W1) or (W2, W2) is bounded by ||N1a+N1b|| + ||N2||
    # since ||W_1|| <= 1 and ||W_2|| <= 1! (And for j1, K3_hom_1 ~ 450; for j32, K3_hom_top ~ 15!)
    st_48m1_max = {
        k: iv_max_hi(st_48b[k], st_48a_m1[k])
        for k in st_48b
    }
    L33_ang48_j1 = _ang48_j1_sheet_iv(st_48m1_max, hz["a_f1_pt"], mp.iv.mpf(2)) + _ang48_j1_sheet_iv(st_48f2, hz["a_f2_pt"], mp.iv.mpf(1))
    L33_ang48_j32 = _ang48_j32_sheet_iv(st_48m1_max, hz["a_f1_pt"], mp.iv.mpf(2)) + _ang48_j32_sheet_iv(st_48f2, hz["a_f2_pt"], mp.iv.mpf(1))
    L33_ang48 = mp.iv.sqrt(L33_ang48_j0 ** 2 + L33_ang48_j1 ** 2 + L33_ang48_j32 ** 2)

    L33_inc48 = mp.iv.mpf(0)
    L33_bdry_j0 = mp.iv.sqrt(L33_ang48_j0 ** 2 + L33_e12_e24_j0 ** 2)
    L33_bdry_j1 = mp.iv.sqrt(L33_ang48_j1 ** 2 + L33_e12_e24_j1 ** 2)
    L33_bdry_j32 = mp.iv.sqrt(L33_ang48_j32 ** 2 + L33_e12_e24_j32 ** 2)
    L33_bdry = mp.iv.sqrt(L33_ang48 ** 2 + L33_e12_e24 ** 2)

    all_strips = (st_12, st_24, st_48b, st_48f2, st_48a_m2)
    tr_d1_l2_max = max((s["tr_d1_l2"] for s in all_strips), key=lambda x: x.b)
    tr_d1_m05_l2_max = max((s["tr_d1_m05_l2"] for s in all_strips), key=lambda x: x.b)
    tr_d1_m10_l2_max = max((s["tr_d1_m10_l2"] for s in all_strips), key=lambda x: x.b)
    tr_d2_l2_max = max((s["tr_d2_l2"] for s in all_strips), key=lambda x: x.b)
    tr_d2_m075_l2_max = max((s["tr_d2_m075_l2"] for s in all_strips), key=lambda x: x.b)
    tr_d2_m075_h12_max = max((s["tr_ang_m075_h12"] for s in all_strips), key=lambda x: x.b)
    tr_d3_p025_l2_max = max((s["tr_d3_p025_l2"] for s in all_strips), key=lambda x: x.b)
    tr_d3_p025_h12_max = max((s["tr_d3_p025_h12"] for s in all_strips), key=lambda x: x.b)
    L_hi_max = max((s["L_hi"] for s in all_strips), key=lambda x: x.b)
    L48_hi_iv = mp.iv.mpf(rb["e48"]["length_hi"])

    # --- (E) Unified Pm-3n C^{5,1} Diffeomorphism Phi_{s_pos, s_rot} + Hanzawa Volume + Slaved Corner-Jet Terms ---
    # Closes Audit P0-C (ZERO old pullback chart; BOTH s_pos and s_rot handled inside DF.certify_diffeo_nonlinear_iv!)
    area_f1_ub = mp.iv.mpf(cert20a2a["enclosures"]["area_F1_half"]["hi"])
    area_f2_ub = mp.iv.mpf(cert20a2a["enclosures"]["area_F2_half"]["hi"])
    A_tot_ub = area_f1_ub + area_f2_ub
    L_e_tot_ub = (
        mp.iv.mpf(rb["e12"]["length_hi"]) + mp.iv.mpf(rb["e24"]["length_hi"])
        + mp.iv.mpf(rb["e8"]["length_hi"]) + mp.iv.mpf(3) * mp.iv.mpf(rb["e48"]["length_hi"])
    )
    e48_strips = (st_48b, st_48f2, st_48a_m2)
    tr_d0_m275_l2_48 = max((s["tr_d0_m275_l2"] for s in e48_strips), key=lambda x: x.b)
    tr_d1_m175_l2_48 = max((s["tr_d1_m175_l2"] for s in e48_strips), key=lambda x: x.b)
    tr_d0_m275_h12_48 = max((s["tr_d0_m275_h12"] for s in e48_strips), key=lambda x: x.b)
    tr_d1_m175_h12_48 = max((s["tr_d1_m175_h12"] for s in e48_strips), key=lambda x: x.b)
    tr_d2_m075_l2_48 = max((s["tr_d2_m075_l2"] for s in e48_strips), key=lambda x: x.b)
    tr_d2_m075_h12_48 = max((s["tr_ang_m075_h12"] for s in e48_strips), key=lambda x: x.b)
    tr_d3_p025_l2_48 = max((s["tr_d3_p025_l2"] for s in e48_strips), key=lambda x: x.b)
    tr_d3_p025_h12_48 = max((s["tr_d3_p025_h12"] for s in e48_strips), key=lambda x: x.b)
    df_nl = DF.certify_diffeo_nonlinear_iv(
        mp.iv.mpf(A_N["p_max"]), d2_w, d3_w, d4_w,
        W_POS_IV, W_ROT_IV, W_VOL_IV,
        tr_d0_m275_l2_48, tr_d1_m175_l2_48,
        tr_d2_m075_l2_48, tr_d2_m075_h12_48, tr_d3_p025_l2_48, tr_d3_p025_h12_48,
        L48_hi_iv, area_f1_ub,
        M_psi_L2=hz["M_psi_L2"], M_psi_L2_4_top=hz["M_psi_L2_4_top"], M_psi_L2_4_low=hz["M_psi_L2_4_low"],
        a_bdry_pt=iv_max_hi(hz["a_f1_pt"], hz["a_f2_pt"]), a_bdry_r=hz["a_r"],
        jac_th=hz["jac_th"], rho_th_rat=hz["rho_th_rat"],
        tr_d0_m275_h12_max=tr_d0_m275_h12_48, tr_d1_m175_h12_max=tr_d1_m175_h12_48,
        d5_w=d5_w, dh_D1=dh_D1, dh_rD2=dh_rD2,
        C_inf_Dw_val=C_inf_Dw,
    )
    # Exact P2-G Dirichlet remainder (inc48 s-s quadratic slaved jets, routed ONLY via exact Dirichlet lift!):
    p2g_dir = certify_p2g_dirichlet_inc48_iv(cert20a2a, cert_supp, dom)
    L33_dir_inc48 = p2g_dir["L33_dir_inc48_iv"]
    L33_4_dir_inc48 = p2g_dir["L33_4_dir_inc48_iv"]

    # Exact SymPy-verified closed-surface Reynolds second variation D^2 V[U, V] of Z12 under Hanzawa immersion:
    eps_dpsi_b = mp.iv.mpf("1e-4")
    det_ub_v = mp.iv.mpf(1) + mp.iv.mpf(2) * eps_dpsi_b
    psi1_L2_f1 = R0_IV * hz["M_psi_L2_f1"][0]
    def _w0_strip_l2(ek_w: str, mult_w: mp.iv.mpf):
        st_w = dom["strips"][ek_w]
        c0w = mult_w / (mp.iv.mpf(st_w["H"]) * mp.iv.mpf(st_w["sin_lo"]))
        c1w = mult_w / mp.iv.mpf(st_w["sin_lo"])
        aw = c0w * (R0_IV ** 2); bw = c1w * R0_IV
        return mp.iv.sqrt(mp.iv.mpf("0.5") * aw + mp.iv.sqrt((mp.iv.mpf("0.5") * aw) ** 2 + bw ** 2))
    w1_48b_l2 = _w0_strip_l2("F1_e48b", mp.iv.mpf(1))
    w1_48a_l2 = _w0_strip_l2("F1_e48a", mp.iv.mpf(1))
    w1_48m1_l2 = iv_max_hi(w1_48b_l2, w1_48a_l2)
    bdry_vol_hz = mp.iv.mpf(2) * hz["a_f1_pt"] * (w1_48m1_l2 ** 2)
    int_vol_hz = (
        det_ub_v * c_M2 * (
            psi1_L2_f1
            + d2_w * R0_IV * (hz["M_psi_L2_f1"][0] ** 2)
            + mp.iv.sqrt(mp.iv.mpf(2)) * dh_D1 * psi1_L2_f1 * hz["M_psi_L2_f1"][1]
        )
        + mp.iv.mpf(2) * eps_dpsi_b * (R0_IV * hz["M_psi_L2_f1"][1] + c_M * psi1_L2_f1 * mp.iv.sqrt(mp.iv.mpf(2)) * hz["M_psi_L2_f1"][1])
    )
    L33_vol_hz = W_VOL_IV * mp.iv.mpf(24) * (int_vol_hz + bdry_vol_hz)
    L33_vol = df_nl["L33_frame_vol_iv"] + L33_vol_hz

    # Cross term from inner corner-jet scalars ONLY (s_dp / 100, s_nu2 / 12, s_nu3 / 6; s_pos & s_rot are in Phi!):
    nu2_iv = mp.iv.pi / mp.iv.atan2(mp.iv.sqrt(mp.iv.mpf(8)), mp.iv.mpf(-1))
    nu3_iv = mp.iv.mpf(2) * nu2_iv - mp.iv.mpf(1)
    C_sing_D1 = mp.iv.sqrt(mp.iv.mpf(2)) * nu2_iv * (R0_IV ** (nu2_iv - mp.iv.mpf(1)))
    C_sing_D2 = mp.iv.sqrt(mp.iv.mpf(3) * ((nu2_iv * (nu2_iv - mp.iv.mpf(1))) ** 2) + ((nu2_iv + nu2_iv ** 2) ** 2))
    C_nu3_D1 = mp.iv.sqrt(mp.iv.mpf(2)) * nu3_iv * (R0_IV ** (nu3_iv - mp.iv.mpf(1)))
    C_nu3_D2 = mp.iv.sqrt(mp.iv.mpf(3) * ((nu3_iv * (nu3_iv - mp.iv.mpf(1))) ** 2) + ((nu3_iv + nu3_iv ** 2) ** 2))
    c_jet_d1_W = mp.iv.sqrt(
        ((mp.iv.mpf("0.5") * R0_IV) / W_DP_IV) ** 2
        + mp.iv.mpf(2) * ((C_sing_D1 / W_NU2_IV) ** 2)
        + mp.iv.mpf(2) * ((C_nu3_D1 / W_NU3_IV) ** 2)
    )
    c_jet_d2_W = mp.iv.sqrt(
        (mp.iv.mpf(1) / W_DP_IV) ** 2
        + mp.iv.mpf(2) * ((C_sing_D2 * (R0_IV ** (nu2_iv - mp.iv.mpf(2))) / W_NU2_IV) ** 2)
        + mp.iv.mpf(2) * ((C_nu3_D2 * (R0_IV ** (nu3_iv - mp.iv.mpf(2))) / W_NU3_IV) ** 2)
    )
    L33_cross_jet = mp.iv.mpf(2) * (
        sup_d1A * (c_jet_d1_W + c_jet_d2_W * R0_IV * C_inf_Dw_wt)
        + sup_d2N * c_jet_d1_W * (R0_IV ** 2) * tr_d2_m075_h12_max
    )
    L33_cross = L33_cross_jet

    # Pure scalar-scalar quadratic term L33_scal for inner corner jets (s_dp, s_nu2, s_nu3; s_pos & s_rot are in Phi!):
    sj_cert = cert_supp["k4_slaved_jet_cancellation_cert"]
    assert sj_cert["exact_log_free_cancellation"] is True
    phi_quad_amp = mp.iv.mpf(sj_cert["phi_nu3_quad_amp_ub"])
    p_conv = mp.iv.mpf(6) * nu2_iv - mp.iv.mpf("9.5")
    assert p_conv.a > mp.mpf("0.35"), f"Slaved-jet convergent exponent too small: {p_conv}"
    I_conv_sqrt = mp.iv.sqrt((R0_IV ** p_conv) / p_conv)
    jet0_iv = [G20A.qd4_hex_to_iv(r) for r in surr_data["jet_qd4_hex"]]
    c_nu2_0_ub = mp.iv.mpf("0.25")
    assert max(iv_abs_ub(jet0_iv[k]) for k in (4, 5, 6)) < 0.25

    r_wt_3nu2 = (R0_IV ** mp.iv.mpf("2.25")) * I_conv_sqrt
    ss_nu2_slaved = (mp.iv.mpf(2) / (W_NU2_IV ** 2)) * c_nu2_0_ub * (
        (sup_d2A + sup_d3N) * (C_sing_D2 ** 2) + sup_d2N * phi_quad_amp * C_nu3_D2 * C_sing_D2
    ) * r_wt_3nu2
    ss_nu2_nu3 = (mp.iv.mpf(4) / (W_NU2_IV * W_NU3_IV)) * (sup_d1A + sup_d2N) * C_sing_D2 * C_nu3_D2 * r_wt_3nu2
    ss_nu3_sq = (mp.iv.mpf(2) / (W_NU3_IV ** 2)) * (sup_d1A + sup_d2N) * (C_nu3_D2 ** 2) * (R0_IV ** (mp.iv.mpf(2) * nu3_iv - GAMMA_IV))
    ss_dp_sq = (mp.iv.mpf(1) / (W_DP_IV ** 2)) * (sup_d2A + sup_d2N) * (R0_IV ** mp.iv.mpf("0.5"))
    L33_scal = ss_nu2_slaved + ss_nu2_nu3 + ss_nu3_sq + ss_dp_sq

    L33_frame_tot = mp.iv.sqrt(df_nl["L33_frame_j0_iv"] ** 2 + df_nl["L33_frame_j1_iv"] ** 2 + df_nl["L33_frame_top_iv"] ** 2)
    L33_total = mp.iv.sqrt(L33_int ** 2 + L33_bdry ** 2 + L33_vol ** 2 + L33_dir_inc48 ** 2) + L33_cross + L33_scal + L33_frame_tot

    # --- (F) Exact Moser-Tame Stage-2 Y_4 Constants (L_tame, L33^(4), L_quad4) — ZERO D^5 h_0! ---
    # Exact affine-linear inc48: L_tame_inc48 === 0, L33_4_inc48 === 0, L_quad4_inc48 === 0!
    L_tame_int_g = (
        mp.iv.mpf(2) * sup_d1A * p1_inf
        + mp.iv.mpf(6) * sup_d1A * R0_IV * C_inf_D2w_wt
        + mp.iv.mpf(4) * sup_d2A * H0_eff * R0_IV * p1_inf
    )
    # Hanzawa Stage-2 top-order D^4 W / D^4 psi tame terms (exact factor 2 for U <-> V!):
    L_tame_int_hz = mp.iv.mpf(2) * c_M4 * (
        hz["M_psi_L2_4_top"] * Q1_inf
        + mp.iv.mpf(2) * hz["C_psi1_inf"] * (mp.iv.mpf(1) + mp.iv.mpf(3) * dh_D1 * hz["M_psi_L2_4_top"])
    )
    L_tame_int = L_tame_int_g + L_tame_int_hz

    # Weighted Stage-2 Y_4 angle tame bound (including Note N7 D^3 N[d_s grad h_0, ...] & exact factor-2 Hanzawa!):
    #   Target: R0^3 |rho^{+0.25} g''|_{H^{1/2}_Slob}!
    #   g'' = 2 D^2 N[DW, D^3 W] + 2 D^2 N[D^2 W, D^2 W] + 4 D^3 N[d_s grad h_0, DW, D^2 W] + D^3 N[d_s^2 grad h_0, DW, DW] + D^4 N[...]
    L_tame_bdry_ang = mp.iv.mpf(2) * (
        sup_d2N * (
            mp.iv.mpf(2) * (R0_IV ** 3) * p1_inf * tr_d3_p025_h12_max
            + mp.iv.mpf(4) * (R0_IV ** 3) * C_inf_D2w_wt * tr_d2_m075_h12_max
        )
        + sup_d3N * mp.iv.mpf(4) * H0_eff * (R0_IV ** 3) * C_inf_Dw_wt * tr_d2_m075_h12_max
        + mp.iv.mpf(2) * sup_d1N * c_M3 * (R0_IV ** 3) * hz["C_psi1_inf"] * tr_d3_p025_h12_max
    )
    L_tame_bdry = mp.iv.sqrt(mp.iv.mpf(2)) * L_tame_bdry_ang  # L_tame_inc48 === 0 (s-s only, ZERO W-W/W-s)!
    L_tame_total = mp.iv.sqrt(L_tame_int ** 2 + L_tame_bdry ** 2) + df_nl["L_tame_frame_iv"] + L33_cross + mp.iv.mpf("0.5") * L33_total

    # L33_4 (X_3 x X_3 -> Y_4 homogeneous-Dirichlet quadratic terms; P2-G L33_4_dir_inc48 routed separately via K4_high_with_dir!):
    L33_4_j2_int_g = (
        mp.iv.mpf(2) * sup_d2A * H0_eff * R0_IV * lad_eff * p1_L2_fac * H1_L2_fac
        + mp.iv.mpf(4) * (sup_d3A * (H0_eff ** 2) + sup_d2A * D3h0_eff) * (R0_IV ** 2) * p1_inf * H1_L2_fac
        + sup_d2A * (d4_w / R0_IV) * R0_IV * p1_inf * p1_L2_fac
    )
    L33_4_j2_int_hz = mp.iv.mpf(2) * c_M4 * (
        hz["M_psi_L2_4_low"] * Q1_inf
        + mp.iv.mpf(4) * hz["M_psi_L2"][3] * (C_inf_D2w_wt * R0_IV + d3_w * hz["C_psi0_wt"] / R0_IV)
        + mp.iv.mpf(2) * hz["C_psi1_inf"] * (d5_w * hz["M_psi_L2"][0] + mp.iv.mpf(2) * d4_w * hz["M_psi_L2"][1] + d3_w * hz["M_psi_L2"][2])
        + hz["C_psi1_inf"] * hz["M_psi_L2"][1] * (d4_w + mp.iv.mpf(3) * dh_r3D4)
    )
    L33_4_total = mp.iv.sqrt(L33_total ** 2 + (L33_4_j2_int_g + L33_4_j2_int_hz) ** 2) + df_nl["L33_4_frame_iv"] + mp.iv.mpf(2) * L33_scal

    L_quad4_int = mp.iv.mpf(3) * sup_d2A * (p1_inf ** 2) + mp.iv.mpf(6) * sup_d2A * p1_inf * R0_IV * C_inf_D2w_wt + mp.iv.mpf(2) * c_M4 * (hz["C_psi1_inf"] ** 2) * (mp.iv.mpf(4) + d2_w)
    L_quad4_bdry = mp.iv.mpf(3) * sup_d3N * (p1_inf ** 2) * (R0_IV ** 3) * tr_d3_p025_h12_max
    L_quad4_total = mp.iv.sqrt(L_quad4_int ** 2 + L_quad4_bdry ** 2) + L_tame_total

    # Exact graded Y_3 homogeneous norm components (n_0, n_1, n_top) matching Gate 20A-2B (K3_hom_0, K3_hom_1, K3_hom_top)!
    # Note: P2-G L33_dir_inc48 is NOT put in L33_j0; it is routed EXCLUSIVELY through the exact Dirichlet lift!
    L33_j0 = mp.iv.sqrt(L33_int_j0 ** 2 + L33_bdry_j0 ** 2) + df_nl["L33_frame_j0_iv"] + L33_cross + L33_scal
    L33_j1 = L33_bdry_j1 + df_nl["L33_frame_j1_iv"]
    L33_top = mp.iv.sqrt(L33_int_j1 ** 2 + L33_bdry_j32 ** 2) + df_nl["L33_frame_top_iv"]

    return {
        "embeddings": {
            "Theta_min": float(Theta_min.a),
            "alpha_sec": float(alpha_sec.a),
            "full_face_sym_factor": f64_up(sym_fac),
            "C_inf_w_iv": C_inf_w, "C_inf_w_wt_iv": C_inf_w_wt,
            "C_inf_Dw_iv": C_inf_Dw, "C_inf_Dw_wt_iv": C_inf_Dw_wt,
            "C_inf_D2w_wt_iv": C_inf_D2w_wt, "C_inf_D2w_all_iv": C_inf_D2w_all,
            "C_agmon_mix_iv": C_agmon_mix, "C_agmon_r3_iv": C_agmon_r3,
            "lad_c0_iv": lad_c0, "lad_c1_iv": lad_c1,
            "tr_d2_m075_h12_max_iv": tr_d2_m075_h12_max,
            "tr_d3_p025_h12_max_iv": tr_d3_p025_h12_max,
            "C_sing_D2_iv": C_sing_D2, "C_nu3_D2_iv": C_nu3_D2,
            "C_psi0_inf_iv": hz["C_psi0_inf"], "C_psi1_inf_iv": hz["C_psi1_inf"],
            "C_psi2_wt_iv": hz["C_psi2_wt"],
            "M_psi_L2_0_iv": hz["M_psi_L2"][0], "M_psi_L2_1_iv": hz["M_psi_L2"][1],
            "M_psi_L2_2_iv": hz["M_psi_L2"][2], "M_psi_L2_3_iv": hz["M_psi_L2"][3],
        },
        "diffeo_frame_nonlinear": df_nl,
        "p2g_dirichlet_cert": p2g_dir,
        "L33_breakdown": {
            "L33_int_ub": f64_up(L33_int),
            "L33_int_j0_ub": f64_up(L33_int_j0),
            "L33_int_j1_ub": f64_up(L33_int_j1),
            "L33_int_graph_ub": f64_up(mp.iv.sqrt(L33_int_j0_g ** 2 + L33_int_j1_g ** 2)),
            "L33_ang48_ub": f64_up(L33_ang48),
            "L33_ang48_j0_ub": f64_up(L33_ang48_j0),
            "L33_ang48_j1_ub": f64_up(L33_ang48_j1),
            "L33_ang48_j32_ub": f64_up(L33_ang48_j32),
            "L33_e12_e24_ub": f64_up(L33_e12_e24),
            "L33_inc48_W_exact": 0.0,
            "L33_dir_e8_exact": 0.0,
            "L33_dir_inc48_ss_ub": f64_up(L33_dir_inc48),
            "L33_4_dir_inc48_ss_ub": f64_up(L33_4_dir_inc48),
            "L33_frame_j0_ub": f64_up(df_nl["L33_frame_j0_iv"]),
            "L33_frame_j1_ub": f64_up(df_nl["L33_frame_j1_iv"]),
            "L33_frame_top_ub": f64_up(df_nl["L33_frame_top_iv"]),
            "L33_frame_vol_ub": f64_up(df_nl["L33_frame_vol_iv"]),
            "L33_vol_weighted_ub": f64_up(L33_vol),
            "L33_cross_jet_ub": f64_up(L33_cross),
            "L33_scal_jet_ub": f64_up(L33_scal),
            "L33_graded_j0_ub": f64_up(L33_j0),
            "L33_graded_j1_ub": f64_up(L33_j1),
            "L33_graded_top_ub": f64_up(L33_top),
        },
        "L33_int_iv": L33_int,
        "L33_bdry_iv": L33_bdry,
        "L33_j0_iv": L33_j0,
        "L33_j1_iv": L33_j1,
        "L33_top_iv": L33_top,
        "L33_vol_iv": L33_vol,
        "L33_dir_inc48_iv": L33_dir_inc48,
        "L33_4_dir_inc48_iv": L33_4_dir_inc48,
        "L33_cross_iv": L33_cross,
        "L33_scal_iv": L33_scal,
        "L33_iv": L33_total,
        "L_tame_iv": L_tame_total,
        "L33_4_iv": L33_4_total,
        "L_quad4_iv": L_quad4_total,
        "area_div_helpers": {
            "M_psi_L2_f1_0_iv": hz["M_psi_L2_f1"][0],
            "M_psi_L2_f1_1_iv": hz["M_psi_L2_f1"][1],
            "M_psi_L2_f2_0_iv": hz["M_psi_L2_f2"][0],
            "M_psi_L2_f2_1_iv": hz["M_psi_L2_f2"][1],
            "a_f1_pt_iv": hz["a_f1_pt"],
            "a_f2_pt_iv": hz["a_f2_pt"],
            "w1_48m1_l2_iv": w1_48m1_l2,
            "d2_w_iv": d2_w,
            "dh_D1_iv": dh_D1,
            "c_M_iv": c_M,
        },
    }


# =============================================================================
# 5. Main Gate 20A-2C Execution (Theorem 20A [P] under Spec S20v4)
# =============================================================================

def main():
    t_start = time.time()
    print("=" * 80)
    print("SPEC S21 — GATE 20A-2C (ROBIN-SIGN REPAIRED): TWO-NORM CONTRACTION CLOSURE (THEOREM 20A [P])")
    print("=" * 80, flush=True)

    # 0. Verify SHA-256 chain of pinned surrogate + Gate 20A-2A Bulk/Supplement + Gate 20A-2B!
    surr_sha = G20A.sha256_file(SURROGATE_JSON)
    assert surr_sha == G20A.EXPECTED_SURR_SHA256
    assert GATE20A2A_JSON.exists() and GATE20A2A_SUPP_JSON.exists() and GATE20A2B_JSON.exists()
    cert20a2a = json.loads(GATE20A2A_JSON.read_text())
    cert_supp = json.loads(GATE20A2A_SUPP_JSON.read_text())
    cert20a2b = json.loads(GATE20A2B_JSON.read_text())
    assert cert20a2a["status"] == "PASS" and cert_supp["status"] == "PASS" and cert20a2b["status"] == "PASS"
    g2a_sha = G20A.sha256_file(GATE20A2A_JSON)
    g2as_sha = G20A.sha256_file(GATE20A2A_SUPP_JSON)
    g2b_sha = G20A.sha256_file(GATE20A2B_JSON)
    assert cert_supp["input_sha256"]["gate20a2a_bulk_certificate"] == g2a_sha
    assert cert20a2b["input_sha256"]["gate20a2a_certificate"] == g2a_sha
    assert cert20a2b["input_sha256"]["gate20a2a_supplement_certificate"] == g2as_sha
    surr_data = json.loads(SURROGATE_JSON.read_text())

    # 1. Exact 169-bit 4-quadrant symbolic derivatives of A(p), N(p) (N14), Pm-3n C^{5,1} diffeomorphism geometry,
    #    and unified Hanzawa + Phi_{s_pos, s_rot} + P2-G nonlinear bounds (P0-C, P1-C, P2-G)!
    jet0_iv = [G20A.qd4_hex_to_iv(r) for r in surr_data["jet_qd4_hex"]]
    diffeo_geom = DF.certify_pm3n_frame_geometry_iv(jet0_iv[0], jet0_iv[1], jet0_iv[2])
    dom = cert20a2b["domain_geometry_certs"]
    A_N = certify_A_and_N_derivatives_iv(p_max_f=0.20, p_f1_f=0.12, p_f2_f=0.18, n_grid=16)
    nl = certify_nonlinear_constants_iv(cert20a2a, cert_supp, cert20a2b, A_N, surr_data)
    df_nl = nl["diffeo_frame_nonlinear"]
    p2g_dir = nl["p2g_dirichlet_cert"]

    # 2. Extract certified inputs from Gate 20A-2A Supplement & Gate 20A-2B
    res_s4 = cert_supp["residuals_s20v4"]
    Y0_3 = mp.iv.mpf(res_s4["Y0_3_s20v4_ub"])
    Y0_4 = mp.iv.mpf(res_s4["Y0_4_s20v4_ub"])
    inv_g = cert20a2b["inverse_and_garding"]
    k3_pa = inv_g["K3_pure_analytic"]
    vl_2b = cert20a2b["volume_bump_and_quotient_lift"]
    K3 = mp.iv.mpf(inv_g["K3_W_tot_ub"])
    K3_hom_pure = mp.iv.mpf(k3_pa["K3_hom_pure_ub"])
    K3_hom_0 = mp.iv.mpf(k3_pa["K3_hom_0_ub"])
    K3_hom_1 = mp.iv.mpf(k3_pa["K3_hom_1_ub"])
    K3_hom_top = mp.iv.mpf(k3_pa["K3_hom_top_ub"])
    conj_fac_3 = mp.iv.mpf(k3_pa["conj_fac_3_ub"])
    K4_high = mp.iv.mpf(inv_g["K4_high_ub"])
    K4_high_with_dir = mp.iv.mpf(inv_g["K4_high_with_dir_ub"])
    K4_mid = mp.iv.mpf(inv_g["K4_mid_ub"])
    C43 = mp.iv.mpf(inv_g["C43_ub"])

    L33 = nl["L33_iv"]
    L_tame = nl["L_tame_iv"]
    L33_4 = nl["L33_4_iv"]
    L_quad4 = nl["L_quad4_iv"]
    L33_dir_inc48 = nl["L33_dir_inc48_iv"]
    L33_4_dir_inc48 = nl["L33_4_dir_inc48_iv"]

    # 3. Stage 1: Exact Graded Homogeneous X_{3,W} Banach Contraction + Exact P2-G Dirichlet Lift Routing (strict q_{3,W} < 1)!
    #    - Homogeneous PDE/angle/frame initial residual & nonlinear terms use exact graded triple (K3_hom_0, K3_hom_1, K3_hom_top)
    #      certified with N16 dominance assertions in Gate 20A-2B.
    #    - P2-G s-s Dirichlet remainder L33_dir_inc48 (R_{dir,e8} === 0 identically) is routed EXCLUSIVELY through
    #      the exact graded Dirichlet lift factor (NEVER through K3_hom_0 directly!).
    b3_s = res_s4["breakdown_Y3"]
    raw_e = res_s4["raw_edge_sqrt_e_j"]
    Y0_int_tot = mp.iv.sqrt(mp.iv.mpf(b3_s["F1_int"]) ** 2 + mp.iv.mpf(b3_s["F2_int"]) ** 2)
    Y0_ang_e0 = mp.iv.sqrt(
        mp.iv.mpf(raw_e["e12"][0]) ** 2 + mp.iv.mpf(raw_e["e24"][0]) ** 2 + mp.iv.mpf(raw_e["ang48"][0]) ** 2
    )
    Y0_ang_e1 = mp.iv.sqrt(
        mp.iv.mpf(raw_e["e12"][1]) ** 2 + mp.iv.mpf(raw_e["e24"][1]) ** 2 + mp.iv.mpf(raw_e["ang48"][1]) ** 2
    )
    Y0_ang_top = mp.iv.sqrt(
        mp.iv.mpf(b3_s["e12_fubini"]) ** 2 + mp.iv.mpf(b3_s["e24_fubini"]) ** 2 + mp.iv.mpf(b3_s["ang48_fubini"]) ** 2
    )
    Y0_e8 = mp.iv.mpf(b3_s["e8_quotient_witness"])
    Y0_inc48 = mp.iv.mpf(b3_s["inc48_quotient_witness"])
    Y0_vol = mp.iv.mpf(b3_s["vol_weighted"])
    M_c2b_3 = mp.iv.mpf(vl_2b["M_inv_c2b_3_ub"])
    CL0_j0 = mp.iv.mpf(vl_2b["CL0_j0_ub"])
    CL0_j1 = mp.iv.mpf(vl_2b["CL0_j1_ub"])
    eq_0 = mp.iv.mpf(vl_2b["eq_0_ub"])
    eq_1 = mp.iv.mpf(vl_2b["eq_1_ub"])
    C_qtr_3_top = mp.iv.mpf(vl_2b["C_q_tr_3_top_ub"])
    phi0_L0_j0 = R0_IV * mp.iv.mpf(vl_2b["phi0_norm_L0_L2_ub"])
    phi0_L0_Y3 = mp.iv.mpf(vl_2b["phi0_norm_L0_Y3_ub"])
    phi0_X3 = mp.iv.mpf(vl_2b["phi0_norm_X3_ub"])
    # Disjoint face supports: v_{e8} is supported ONLY on F2+, v_{inc48} is supported ONLY on F1+ => L^2 quadrature!
    dir_n0 = mp.iv.sqrt(
        ((CL0_j0 / W_DIR_IV) * Y0_e8) ** 2
        + ((M_c2b_3 * mp.iv.sqrt(CL0_j0 ** 2 + eq_0 ** 2) / W_DIR_IV) * Y0_inc48) ** 2
    )
    dir_n1 = (M_c2b_3 * eq_1 / W_DIR_IV) * Y0_inc48
    dir_ntop = mp.iv.sqrt(
        ((CL0_j1 / W_DIR_IV) * Y0_e8) ** 2
        + ((M_c2b_3 * mp.iv.sqrt(CL0_j1 ** 2 + C_qtr_3_top ** 2) / W_DIR_IV) * Y0_inc48) ** 2
    )
    vol_j0_fac = phi0_L0_j0 / W_VOL_IV
    vol_top_fac = phi0_L0_Y3 / W_VOL_IV
    vol_dir_fac = conj_fac_3 * (phi0_X3 / W_VOL_IV)
    dir_X3_shift = mp.iv.sqrt((Y0_e8 / W_DIR_IV) ** 2 + ((M_c2b_3 / W_DIR_IV) * Y0_inc48) ** 2)
    n_F0_inv = (
        mp.iv.sqrt(K3_hom_0 ** 2 + K3_hom_top ** 2) * Y0_int_tot
        + K3_hom_0 * (Y0_ang_e0 + dir_n0)
        + K3_hom_1 * (Y0_ang_e1 + dir_n1)
        + K3_hom_top * (Y0_ang_top + dir_ntop)
        + (K3_hom_0 * vol_j0_fac + K3_hom_top * vol_top_fac + vol_dir_fac) * Y0_vol
        + conj_fac_3 * dir_X3_shift
    )

    dir_lift_K3_fac = (M_c2b_3 / W_DIR_IV) * (
        K3_hom_0 * mp.iv.sqrt(CL0_j0 ** 2 + eq_0 ** 2)
        + K3_hom_1 * eq_1
        + K3_hom_top * mp.iv.sqrt(CL0_j1 ** 2 + C_qtr_3_top ** 2)
        + conj_fac_3
    )
    L33_eff_K3 = (
        K3_hom_0 * (nl["L33_j0_iv"] + vol_j0_fac * nl["L33_vol_iv"])
        + K3_hom_1 * nl["L33_j1_iv"]
        + K3_hom_top * (nl["L33_top_iv"] + vol_top_fac * nl["L33_vol_iv"])
        + vol_dir_fac * nl["L33_vol_iv"]
        + dir_lift_K3_fac * L33_dir_inc48
    )

    q3 = mp.iv.mpf(2) * n_F0_inv * L33_eff_K3
    assert q3.b < mp.iv.mpf(1).a, f"Stage 1 contraction FAILED: q3_W = {q3} >= 1!"
    sq1mq3 = mp.iv.sqrt(mp.iv.mpf(1) - q3)
    kappa3 = mp.iv.mpf(1) - sq1mq3
    r3 = kappa3 / L33_eff_K3
    r3_ub = mp.iv.mpf(r3.b)

    # 4. Stage 2: X_{4,W} Hilbert Weak-Compactness Invariance (strict eta_{4,high} < 1)
    #    - Homogeneous-Dirichlet W-W / W-s nonlinear terms route via K4_high (L_tame, L_quad4, L33_4).
    #    - Initial residual Y0_4 AND P2-G s-s Dirichlet remainder L33_4_dir_inc48 route via K4_high_with_dir!
    eta4_high = mp.iv.mpf("0.5") * K4_high * (L_tame * r3_ub + L_quad4 * (r3_ub ** 2))
    assert eta4_high.b < mp.iv.mpf(1).a, f"Stage 2 X_4 invariance FAILED: eta4_high = {eta4_high} >= 1!"
    rhs_Y3_star = Y0_3 + mp.iv.mpf("0.5") * L33 * (r3_ub ** 2)
    num_R4 = (
        K4_high_with_dir * (Y0_4 + mp.iv.mpf("0.5") * L33_4_dir_inc48 * (r3_ub ** 2))
        + K4_high * (mp.iv.mpf("0.5") * L33_4 * (r3_ub ** 2))
        + K4_mid * rhs_Y3_star
        + C43 * r3_ub
    )
    R4 = num_R4 / (mp.iv.mpf(1) - eta4_high)
    R4_ub = mp.iv.mpf(R4.b)

    # 5. Per-Group True-Solution Scalar Perturbations & Domain Ball Assertions (Audit P2-E + P0-C!)
    emb = nl["embeddings"]
    ds_pos_ub = r3_ub / W_POS_IV
    ds_dp_ub = r3_ub / W_DP_IV
    ds_rot_ub = r3_ub / W_ROT_IV
    dc_nu2_ub = r3_ub / W_NU2_IV
    dc_nu3_ub = r3_ub / W_NU3_IV
    ds_l2_ub = mp.iv.sqrt(ds_pos_ub ** 2 + ds_dp_ub ** 2 + ds_rot_ub ** 2 + dc_nu2_ub ** 2 + dc_nu3_ub ** 2)

    dw_linf_ub = emb["C_inf_w_iv"] * r3_ub
    dgrad_w_ub = emb["C_inf_Dw_iv"] * r3_ub
    dpsi_linf_ub = emb["C_psi0_inf_iv"] * r3_ub
    dDpsi_linf_ub = emb["C_psi1_inf_iv"] * r3_ub
    assert dDpsi_linf_ub.b < mp.mpf("1e-4"), f"Hanzawa ||D psi||_inf exceeded 1e-4 ball: {dDpsi_linf_ub}"

    # Global C^0 / C^1 / C^2 / C^3 bounds on unified 3D diffeomorphism Phi_{s_pos, s_rot} - Id & certified ball caps:
    assert r3_ub.b <= mp.mpf("1e-6"), f"Stage 1 radius r3_ub={r3_ub} exceeded r3_ball_cap=1e-6!"
    dPhi_0_ub = df_nl["M_phi0_pos_iv"] * ds_pos_ub + df_nl["M_phi0_rot_iv"] * ds_rot_ub
    dDPhi_linf_ub = df_nl["M_phi1_pos_iv"] * ds_pos_ub + df_nl["M_phi1_rot_iv"] * ds_rot_ub
    dDPhi_nr_linf_ub = df_nl["M_phi1_pos_iv"] * ds_pos_ub + df_nl["M_phi1_rot_nr_iv"] * ds_rot_ub
    dD2Phi_linf_ub = df_nl["M_phi2_pos_iv"] * ds_pos_ub + df_nl["M_phi2_rot_iv"] * ds_rot_ub
    dD3Phi_linf_ub = df_nl["M_phi3_pos_iv"] * ds_pos_ub + df_nl["M_phi3_rot_iv"] * ds_rot_ub
    assert dDPhi_linf_ub.b < mp.mpf("1e-3"), f"||D(Phi - Id)||_inf exceeded 1e-3 cap: {dDPhi_linf_ub}"
    assert dD2Phi_linf_ub.b < mp.mpf("1e-3"), f"||D^2 Phi||_inf exceeded 1e-3 cap: {dD2Phi_linf_ub}"
    assert dD3Phi_linf_ub.b < mp.mpf("1e-2"), f"||D^3 Phi||_inf exceeded 1e-2 cap: {dD3Phi_linf_ub}"

    g1_b, g2_b = cert20a2a["geometry_bounds"]["F1"], cert20a2a["geometry_bounds"]["F2"]
    M_grad_f1 = mp.iv.mpf(g1_b["max_grad_all_ub"])
    M_grad_f2 = mp.iv.mpf(g2_b["max_grad_all_ub"])
    M_grad_surr = iv_max_hi(M_grad_f1, M_grad_f2)
    M_D2_bulk = iv_max_hi(mp.iv.mpf(g1_b["max_D2_r_ge_0p02_ub"]), mp.iv.mpf(g2_b["max_D2_r_ge_0p02_ub"]))
    M_D2_r_ge_R0 = iv_max_hi(mp.iv.mpf(g1_b["max_D2_r_ge_R0_ub"]), mp.iv.mpf(g2_b["max_D2_r_ge_R0_ub"]))
    M_D3_r_ge_R0 = iv_max_hi(mp.iv.mpf(g1_b["max_D3_r_ge_R0_ub"]), mp.iv.mpf(g2_b["max_D3_r_ge_R0_ub"]))
    M036_surr = iv_max_hi(mp.iv.mpf(g1_b["max_r_pow_0p36_D2_r_le_R0_ub"]), mp.iv.mpf(g2_b["max_r_pow_0p36_D2_r_le_R0_ub"]))
    M136_r_le_R0 = mp.iv.mpf(dom["M136_r_le_R0_ub"])
    M072_16i_r_le_R0 = mp.iv.mpf(dom["M072_16i_r_le_R0_ub"])

    nu2_s = mp.iv.pi / mp.iv.atan2(mp.iv.sqrt(mp.iv.mpf(8)), mp.iv.mpf(-1))
    nu3_s = mp.iv.mpf(2) * nu2_s - mp.iv.mpf(1)
    c_nu2_d1 = mp.iv.sqrt(mp.iv.mpf(2)) * nu2_s * (R0_IV ** (nu2_s - mp.iv.mpf(1)))
    c_nu3_d1 = mp.iv.sqrt(mp.iv.mpf(2)) * nu3_s * (R0_IV ** (nu3_s - mp.iv.mpf(1)))
    dgrad_hz_ub = (M036_surr * (R0_IV ** mp.iv.mpf("0.64")) / R0_IV) * emb["C_psi0_inf_iv"] * r3_ub + mp.iv.mpf(2) * dDpsi_linf_ub * (dgrad_w_ub + mp.iv.mpf(cert_supp["smooth_frame_s6_cert"]["delta_h_kondratiev_mult_ub"]["D1_dh_ub"]))
    dgrad_jet_ub = (mp.iv.mpf("0.5") * R0_IV) * ds_dp_ub + c_nu2_d1 * dc_nu2_ub + c_nu3_d1 * dc_nu3_ub
    dgrad_Y_ub = dgrad_w_ub + dgrad_hz_ub + dgrad_jet_ub
    assert dgrad_Y_ub.b < mp.mpf("1e-4"), f"Inner Hanzawa gradient shift exceeded eps_p_cap=1e-4: {dgrad_Y_ub}"
    dgrad_scal_ub = dgrad_jet_ub + mp.iv.mpf(2) * dDPhi_linf_ub * (mp.iv.mpf(1) + M_grad_surr)
    dgrad_tot_ub = dgrad_w_ub + dgrad_hz_ub + dgrad_scal_ub
    assert (M_grad_f1 + dgrad_tot_ub).b <= mp.iv.mpf(A_N["p_f1"]).a, f"F1 gradient escaped p_f1={A_N['p_f1']}!"
    assert (M_grad_f2 + dgrad_tot_ub).b <= mp.iv.mpf(A_N["p_f2"]).a, f"F2 gradient escaped p_f2={A_N['p_f2']}!"
    assert (M_grad_surr + dgrad_tot_ub).b <= mp.iv.mpf(A_N["p_max"]).a, "Gradient escaped p_max ball!"

    # 6. Downstream Theorem 20A Observables:
    # 6A. True-solution Global Embeddedness (E1)-(E4):
    #     Because ||D(Phi - Id)||_inf < 1e-3 << 1, Phi_{s_pos, s_rot} is a global C^{5,1} diffeomorphism of T^3,
    #     automatically transferring global embeddedness from inner immersion Y to X = Phi(Y)!
    e_surr = cert20a2a["global_embeddedness_E1_E4"]
    dX_ub = dw_linf_ub + dpsi_linf_ub * (mp.iv.mpf(1) + M_grad_surr) + dPhi_0_ub
    dN_ub = A_N["sup_d1N"] * dgrad_Y_ub + mp.iv.mpf(2) * dDPhi_linf_ub
    linf_max_surr = mp.iv.mpf(max(
        e_surr["faces"]["F1"]["max_linf_1_ub"], e_surr["faces"]["F1"]["max_linf_2_ub"],
        e_surr["faces"]["F2"]["max_linf_1_ub"], e_surr["faces"]["F2"]["max_linf_2_ub"],
    ))
    d_star_ub = dX_ub + mp.iv.sqrt(mp.iv.mpf(3)) * linf_max_surr * dN_ub
    star_min_true = mp.iv.mpf(min(
        e_surr["faces"]["F1"]["min_star_1_lb"], e_surr["faces"]["F1"]["min_star_2_lb"],
        e_surr["faces"]["F2"]["min_star_1_lb"], e_surr["faces"]["F2"]["min_star_2_lb"],
    )) - d_star_ub
    linf_max_true = linf_max_surr + dX_ub
    tri_min_true = mp.iv.mpf(min(e_surr["k4_trihedral_cone_min_margins"].values())) - (mp.iv.mpf(2) * ds_rot_ub + dN_ub)
    emb_true_pass = (dDPhi_linf_ub.b < mp.mpf("1e-3") and star_min_true.a > 0.25 and linf_max_true.b < 0.85 and tri_min_true.a > 0.15)
    assert emb_true_pass, f"True-solution embeddedness failed: dDPhi={dDPhi_linf_ub}, star={star_min_true}, linf={linf_max_true}, tri={tri_min_true}"

    # 6B. Certified Normalized Surface Area Enclosure S_cell* in [S_lo*, S_hi*] via Divergence Theorem + Phi Jacobian:
    enc = cert20a2a["enclosures"]
    rb_2a = cert20a2a["hmrr_robin_and_edge_bounds"]
    S_surr = mp.iv.mpf([mp.mpf(enc["S_cell"]["lo"]), mp.mpf(enc["S_cell"]["hi"])])
    A1_ub = mp.iv.mpf(enc["area_F1_half"]["hi"])
    A2_ub = mp.iv.mpf(enc["area_F2_half"]["hi"])
    L48_hi = mp.iv.mpf(rb_2a["e48"]["length_hi"])
    ah = nl["area_div_helpers"]

    def _cert_face_area_pert_iv(A_ub, p0_ub, m_psi0, m_psi1, bdry_amp_iv):
        p_star_ub = p0_ub + dgrad_Y_ub
        sq_g0 = mp.iv.sqrt(mp.iv.mpf(1) + p0_ub ** 2)
        sq_gs = mp.iv.sqrt(mp.iv.mpf(1) + p_star_ub ** 2)
        e_psi_l2 = m_psi1 * r3_ub
        dp_l2 = ah["c_M_iv"] * (mp.iv.mpf(1) + ah["d2_w_iv"] * m_psi0 + ah["dh_D1_iv"] * m_psi1) * r3_ub + mp.iv.sqrt(A_ub) * dgrad_jet_ub
        div_bdry = sq_g0 * mp.iv.sqrt(L48_hi) * bdry_amp_iv * ah["w1_48m1_l2_iv"] * r3_ub
        div_int = mp.iv.sqrt(A_ub) * p0_ub * ah["d2_w_iv"] * m_psi0 * r3_ub
        div_quad = mp.iv.sqrt(mp.iv.mpf(2)) * e_psi_l2 * p_star_ub * dp_l2
        det_rem = sq_gs * (mp.iv.mpf("0.5") * (e_psi_l2 ** 2))
        slope_term = p_star_ub * mp.iv.sqrt(A_ub) * dp_l2
        dA_Y = div_bdry + div_int + div_quad + det_rem + slope_term
        dA_Phi = (mp.iv.mpf(2) * dDPhi_linf_ub + dDPhi_linf_ub ** 2) * (A_ub + dA_Y)
        return dA_Y + dA_Phi

    dA_f1 = _cert_face_area_pert_iv(A1_ub, M_grad_f1, ah["M_psi_L2_f1_0_iv"], ah["M_psi_L2_f1_1_iv"], mp.iv.mpf(2) * ah["a_f1_pt_iv"])
    dA_f2 = _cert_face_area_pert_iv(A2_ub, M_grad_f2, ah["M_psi_L2_f2_0_iv"], ah["M_psi_L2_f2_1_iv"], ah["a_f2_pt_iv"])
    dA_f3 = (mp.iv.mpf(rb_2a["e12"]["length_hi"]) + mp.iv.mpf(rb_2a["e24"]["length_hi"])) * dX_ub
    dS_cell_ub = mp.iv.mpf(12) * dA_f1 + mp.iv.mpf(12) * dA_f2 + mp.iv.mpf(6) * dA_f3
    S_star = mp.iv.mpf([S_surr.a - dS_cell_ub.b, S_surr.b + dS_cell_ub.b])
    S_star_width = f64_up(mp.iv.mpf(S_star.b - S_star.a))
    sep_kelvin = mp.iv.mpf(KELVIN_S_CELL_LO.a - S_star.b)
    assert S_star_width <= 1.0e-5, f"S_cell* width {S_star_width} > 1e-5!"
    assert S_star.b < KELVIN_S_CELL_LO.a, f"S_cell* failed separation from Kelvin: {S_star.b} vs {KELVIN_S_CELL_LO.a}"

    # 6C. Certified Pressure Enclosure dp*:
    dp_surr = mp.iv.mpf([mp.mpf(enc["dp"]["lo"]), mp.mpf(enc["dp"]["hi"])])
    dp_star = mp.iv.mpf([dp_surr.a - ds_dp_ub.b, dp_surr.b + ds_dp_ub.b])
    assert dp_star.a > 0.165 and dp_star.b < 0.168

    # 6D. Certified True-Solution Corner Constants & Global Weighted Agmon Bound:
    Theta_min_agm = mp.iv.mpf(dom["inscribed_sector"]["Theta_min_lb"])
    sym_fac_agm = mp.iv.sqrt(mp.iv.mpf(2))
    I0_sq_agm = mp.iv.mpf(33) / mp.iv.mpf(16)
    I1_sq_agm = mp.iv.mpf(51) / mp.iv.mpf(40)
    I2_sq_agm = mp.iv.mpf(129) / mp.iv.mpf(4480)
    alpha_opt_f = min(0.5, math.sqrt(math.sqrt(float(I0_sq_agm.b) / float(I2_sq_agm.a)) * (float(r3_ub.b) / max(float(R4_ub.a), 1e-30))))
    alpha_opt_f = max(1.0e-6, min(0.5, alpha_opt_f))
    alpha_agm = mp.iv.mpf(alpha_opt_f)
    c_agm_r3 = sym_fac_agm * mp.iv.sqrt(
        I0_sq_agm * ((mp.iv.mpf(1) + alpha_agm) ** mp.iv.mpf("3.5")) / (alpha_agm ** 2)
        + I1_sq_agm * ((mp.iv.mpf(1) + alpha_agm) ** mp.iv.mpf("1.5"))
    ) / ((R0_IV ** 2) * mp.iv.sqrt(Theta_min_agm))
    c_agm_R4 = sym_fac_agm * mp.iv.sqrt(
        I2_sq_agm * ((mp.iv.mpf(1) - alpha_agm) ** mp.iv.mpf("-0.5"))
    ) * alpha_agm / ((R0_IV ** 2) * mp.iv.sqrt(Theta_min_agm))
    d2w_agmon_rho075 = c_agm_r3 * r3_ub + c_agm_R4 * R4_ub
    d2_hz_rho075 = emb["C_psi2_wt_iv"] * r3_ub * (M_grad_surr + dgrad_tot_ub + mp.iv.mpf("1e-4")) + mp.iv.mpf(2) * dDpsi_linf_ub * (M036_surr * (R0_IV ** mp.iv.mpf("-0.36")) + d2w_agmon_rho075)
    d2_tot_rho075 = d2w_agmon_rho075 + d2_hz_rho075
    assert (d2_tot_rho075 * R0_IV).b < mp.mpf("1e-3"), f"Inner Hanzawa D^2 shift exceeded eps_Z_cap=1e-3: {d2_tot_rho075 * R0_IV}"

    C_sing_D2 = emb["C_sing_D2_iv"]
    C_nu3_D2 = emb["C_nu3_D2_iv"]

    dM036_scal_ub = (
        (mp.iv.mpf(2) * dDPhi_nr_linf_ub + dDPhi_nr_linf_ub ** 2) * M036_surr
        + (R0_IV ** mp.iv.mpf("0.36")) * dD2Phi_linf_ub * (mp.iv.mpf(1) + M_grad_surr ** 2)
        + C_sing_D2 * dc_nu2_ub
        + C_nu3_D2 * (R0_IV ** (nu3_s - mp.iv.mpf("1.64"))) * dc_nu3_ub
        + (R0_IV ** mp.iv.mpf("0.36")) * ds_dp_ub
    )
    M036_star_ub = M036_surr + dM036_scal_ub + d2_tot_rho075 * (R0_IV ** mp.iv.mpf("0.36"))
    C_A_star_ub = M036_star_ub ** 2
    s3_inv2 = mp.iv.mpf(2) / mp.iv.sqrt(mp.iv.mpf(3))
    C_q_star_ub = s3_inv2 * M036_star_ub

    # 6E. Certified Outside-Ball (r >= R0), Global-Annulus (r >= 1e-4) & Exact nu_2 - 2 Cap Bridge Tolerances (Audit P2-C + P0-C!)
    M_D2_r_ge_1e4 = iv_max_hi(M_D2_bulk, M036_star_ub * (mp.iv.mpf("1e-4") ** mp.iv.mpf("-0.36")))
    dgrad_scal_r1e4 = dgrad_scal_ub
    d2_scal_bulk = (
        (mp.iv.mpf(2) * dDPhi_nr_linf_ub + dDPhi_nr_linf_ub ** 2) * M_D2_r_ge_R0
        + dD2Phi_linf_ub * (mp.iv.mpf(1) + M_grad_surr ** 2)
        + ds_dp_ub
        + C_sing_D2 * (R0_IV ** mp.iv.mpf("-0.36")) * dc_nu2_ub
        + C_nu3_D2 * (R0_IV ** (nu3_s - mp.iv.mpf(2))) * dc_nu3_ub
    )
    d2_scal_r1e4 = iv_max_hi(d2_scal_bulk, dM036_scal_ub * (mp.iv.mpf("1e-4") ** mp.iv.mpf("-0.36")))
    d2_use = d2_tot_rho075 + d2_scal_bulk

    eps_psi = dDPhi_nr_linf_ub + dDpsi_linf_ub
    p1_ub = M_grad_surr + dgrad_tot_ub
    det_psi_err = mp.iv.sqrt(mp.iv.mpf(2)) * eps_psi + mp.iv.mpf("0.5") * (eps_psi ** 2)
    sqg_err = p1_ub * dgrad_tot_ub
    eps_J = (mp.iv.mpf(1) + det_psi_err) * (mp.iv.mpf(1) + sqg_err) - mp.iv.mpf(1)
    dg_pull = (M_grad_surr + p1_ub) * dgrad_tot_ub + (mp.iv.mpf(2) * eps_psi + eps_psi ** 2) * (mp.iv.mpf(1) + p1_ub ** 2)
    assert dg_pull.b < mp.mpf("0.25"), f"Pullback metric perturbation too large: {dg_pull}"
    eps_G = (mp.iv.mpf(1) + p1_ub ** 2) * ((mp.iv.mpf(1) + eps_J) * (dg_pull / (mp.iv.mpf(1) - dg_pull)) + eps_J)
    eps_A = mp.iv.mpf(2) * (M_D2_r_ge_R0 + d2_use) * d2_use + mp.iv.mpf(4) * (M_D2_r_ge_R0 ** 2) * dgrad_tot_ub
    eps_kappa = d2_use + mp.iv.mpf(3) * M_D2_r_ge_R0 * dgrad_tot_ub
    eps_h0p = dgrad_tot_ub + (mp.iv.mpf(1) + M_grad_surr) * eps_psi

    dgrad_wt_r3 = emb["C_inf_Dw_wt_iv"] * r3_ub
    eps_A_ann = (
        mp.iv.mpf(2) * M036_surr * (R0_IV ** mp.iv.mpf("-0.36")) * d2_tot_rho075
        + mp.iv.mpf(2) * M_D2_r_ge_1e4 * d2_scal_r1e4
        + (d2_tot_rho075 + d2_scal_r1e4) ** 2
        + mp.iv.mpf(4) * (M036_surr ** 2) * (R0_IV ** mp.iv.mpf("-0.72")) * dgrad_wt_r3
        + mp.iv.mpf(4) * (M_D2_r_ge_1e4 ** 2) * dgrad_scal_r1e4
    )
    eps_kappa_ann = (
        d2_tot_rho075 + d2_scal_r1e4
        + mp.iv.mpf(3) * M036_surr * (R0_IV ** mp.iv.mpf("-0.36")) * dgrad_wt_r3
        + mp.iv.mpf(3) * M_D2_r_ge_1e4 * dgrad_scal_r1e4
    )
    eps_A_global = iv_max_hi(eps_A, eps_A_ann)
    eps_kappa_global = iv_max_hi(eps_kappa, eps_kappa_ann)

    # Exact ALL-r in (0, 1e-4] corner-cap Robin perturbations for Gate 20B under Phi_{s_pos, s_rot} (Spec S20v4 Sec 2.3!):
    #   On r <= 1e-4, Phi_{s_pos, s_rot} = rigid Euclidean isometry + O(r^4), so s_pos & s_rot produce
    #   EXACT ZERO leading r^{nu2-2} and r^{nu3-2} curvature shift (only tiny O(r^2) distortion cap_d1, cap_d2)!
    cap_d1_ub = df_nl["cap_r1e4_d1_pos_iv"] * ds_pos_ub + df_nl["cap_r1e4_d1_rot_iv"] * ds_rot_ub
    cap_d2_ub = df_nl["cap_r1e4_d2_pos_iv"] * ds_pos_ub + df_nl["cap_r1e4_d2_rot_iv"] * ds_rot_ub
    dCq_cap_ub = s3_inv2 * (dM036_scal_ub + mp.iv.mpf(3) * M036_surr * dgrad_tot_ub)
    eps_kap_cap_const_ub = (
        d2_tot_rho075
        + mp.iv.mpf(3) * M036_surr * (R0_IV ** mp.iv.mpf("-0.36")) * dgrad_wt_r3
        + cap_d2_ub * (mp.iv.mpf(1) + M_grad_surr ** 2)
        + ds_dp_ub
    )
    eps_q_cap_const_ub = s3_inv2 * eps_kap_cap_const_ub
    ca_h = rb_2a["corner_asymptotics_r_le_0p065"]
    C_q_sing_max = iv_max_hi(mp.iv.mpf(ca_h["C_q_sing_24k_ub"]), mp.iv.mpf(ca_h["C_q_sing_6d_ub"]))
    dc_lead_cap_exact_ub = (
        (mp.iv.mpf(4) / mp.iv.mpf(3)) * nu2_s * (nu2_s - mp.iv.mpf(1)) * dc_nu2_ub
        + (mp.iv.mpf(6) * cap_d1_ub + cap_d1_ub ** 2 + mp.iv.mpf(3) * dgrad_Y_ub) * C_q_sing_max
    )
    phi_quad_amp = mp.iv.mpf(cert_supp["k4_slaved_jet_cancellation_cert"]["phi_nu3_quad_amp_ub"])
    dCq_cap_nu3_ub = s3_inv2 * (
        C_nu3_D2 * (dc_nu3_ub + mp.iv.mpf(2) * phi_quad_amp * dc_nu2_ub)
        + M136_r_le_R0 * cap_d1_ub
    )
    M036_16i_c = iv_max_hi(
        mp.iv.mpf(g1_b["per_corner_max_r_pow_0p36_D2_r_le_0p065_ub"][1]),
        mp.iv.mpf(g2_b["per_corner_max_r_pow_0p36_D2_r_le_0p065_ub"][2]),
    )
    r_ftc_16i = mp.iv.mpf("1e-8")
    M_D2_16i_rstar = iv_max_hi(
        M036_16i_c * (r_ftc_16i ** mp.iv.mpf("-0.36")),
        M036_surr * (mp.iv.mpf("0.065") ** mp.iv.mpf("-0.36")),
    )
    M_D2_16i_cap = M_D2_16i_rstar + (M072_16i_r_le_R0 / mp.iv.mpf("0.28")) * (r_ftc_16i ** mp.iv.mpf("0.28"))
    d2_scal_16i_cap = (
        (mp.iv.mpf(2) * cap_d1_ub + cap_d1_ub ** 2) * M_D2_16i_cap
        + cap_d2_ub * (mp.iv.mpf(1) + M_grad_surr ** 2)
        + ds_dp_ub
        + C_nu3_D2 * (R0_IV ** (nu3_s - mp.iv.mpf(2))) * dc_nu3_ub
    )
    eps_kap_16i_cap_ub = eps_kap_cap_const_ub + d2_scal_16i_cap + mp.iv.mpf(3) * M_D2_16i_cap * dgrad_Y_ub
    eps_q_16i_cap_ub = s3_inv2 * eps_kap_16i_cap_ub

    tol_max = max(f64_up(eps_G), f64_up(eps_J), f64_up(eps_A), f64_up(eps_kappa), f64_up(eps_h0p))
    assert tol_max <= 1.0e-3, f"Outside-ball C^2 bridge tolerance {tol_max} > 1e-3!"

    gate_pass = (
        q3.b < mp.iv.mpf(1).a
        and eta4_high.b < mp.iv.mpf(1).a
        and emb_true_pass
        and S_star_width <= 1.0e-5
        and S_star.b < KELVIN_S_CELL_LO.a
        and tol_max <= 1.0e-3
    )

    cert = {
        "schema": "spec_s21_gate20a2c_theorem20a_certificate_v1",
        "spec": "docs/specs/S21_stage0_operator_identity_coercivity_and_gmt_gap.md",
        "gate": "Gate S21-A / 20A-2C (Spec S21, Robin-sign repaired)",
        "theorem": "Theorem 20A [P] (Spec S21 Robin-sign repaired)",
        "status": "PASS" if gate_pass else "FAIL",
        "wall_seconds": round(time.time() - t_start, 2),
        "input_sha256": {
            "surrogate_json": surr_sha,
            "gate20a2a_certificate": g2a_sha,
            "gate20a2a_supplement_certificate": g2as_sha,
            "gate20a2b_certificate": g2b_sha,
        },
        "symbolic_tensor_bounds_p_le_0p20": {
            k: (v if isinstance(v, float) else f64_up(v)) for k, v in A_N.items()
        },
        "diffeo_frame_geometry": diffeo_geom,
        "diffeo_frame_bounds": {
            "M_phi0_pos_ub": f64_up(df_nl["M_phi0_pos_iv"]),
            "M_phi1_pos_ub": f64_up(df_nl["M_phi1_pos_iv"]),
            "M_phi2_pos_ub": f64_up(df_nl["M_phi2_pos_iv"]),
            "M_phi0_rot_ub": f64_up(df_nl["M_phi0_rot_iv"]),
            "M_phi1_rot_ub": f64_up(df_nl["M_phi1_rot_iv"]),
            "M_phi1_rot_nr_ub": f64_up(df_nl["M_phi1_rot_nr_iv"]),
            "M_phi2_rot_ub": f64_up(df_nl["M_phi2_rot_iv"]),
            "immersion_tensor_M_j": df_nl["immersion_tensor_M_j"],
            "immersion_tensor_N_j": df_nl["immersion_tensor_N_j"],
            "dDPhi_linf_ub": f64_up(dDPhi_linf_ub),
            "cap_r1e4_d1_ub": f64_up(cap_d1_ub),
            "cap_r1e4_d2_ub": f64_up(cap_d2_ub),
        },
        "p2g_dirichlet_remainder_cert": {
            "L33_dir_e8_exact": 0.0,
            "L33_dir_inc48_ub": p2g_dir["L33_dir_inc48_ub"],
            "L33_4_dir_inc48_ub": p2g_dir["L33_4_dir_inc48_ub"],
            "L33_dir_inc48_coeff_var_n19_ub": p2g_dir["L33_dir_inc48_coeff_var_n19_ub"],
            "L33_4_dir_inc48_coeff_var_n19_ub": p2g_dir["L33_4_dir_inc48_coeff_var_n19_ub"],
            "dir_lift_K3_fac_ub": f64_up(dir_lift_K3_fac),
            "dir_lift_K3_contrib_ub": f64_up(dir_lift_K3_fac * L33_dir_inc48),
            "raw_sqrt_e_j_ub": p2g_dir["raw_sqrt_e_j_ub"],
            "routed_via_exact_dirichlet_lift_only": True,
        },
        "explicit_nonlinear_constants": {
            "L33_ub": f64_up(L33),
            "L_tame_ub": f64_up(L_tame),
            "L33_4_ub": f64_up(L33_4),
            "L_quad4_ub": f64_up(L_quad4),
            "L33_breakdown": nl["L33_breakdown"],
            "embeddings": {k.replace("_iv", "_ub"): (v if isinstance(v, float) else f64_up(v))
                           for k, v in emb.items()},
        },
        "two_norm_contraction_closure": {
            "Y0_3_ub": f64_up(Y0_3),
            "Y0_4_ub": f64_up(Y0_4),
            "K3_W_ub": f64_up(K3),
            "K3_hom_pure_ub": f64_up(K3_hom_pure),
            "K3_hom_0_ub": f64_up(K3_hom_0),
            "K3_hom_1_ub": f64_up(K3_hom_1),
            "K3_hom_top_ub": f64_up(K3_hom_top),
            "n_F0_inv_X3_ub": f64_up(n_F0_inv),
            "L33_eff_K3_ub": f64_up(L33_eff_K3),
            "K4_high_ub": f64_up(K4_high),
            "K4_high_with_dir_ub": f64_up(K4_high_with_dir),
            "K4_mid_ub": f64_up(K4_mid),
            "C43_ub": f64_up(C43),
            "q3_W_ub": f64_up(q3),
            "kappa3_contraction_rate_ub": f64_up(kappa3),
            "r3_ub": f64_up(r3_ub),
            "eta4_high_ub": f64_up(eta4_high),
            "R4_ub": f64_up(R4_ub),
            "delta_s_groups_ub": {
                "pos": f64_up(ds_pos_ub), "dp": f64_up(ds_dp_ub), "rot": f64_up(ds_rot_ub),
                "nu2": f64_up(dc_nu2_ub), "nu3": f64_up(dc_nu3_ub), "l2_total": f64_up(ds_l2_ub),
            },
            "hanzawa_dDpsi_linf_ub": f64_up(dDpsi_linf_ub),
            "diffeo_dDPhi_linf_ub": f64_up(dDPhi_linf_ub),
        },
        "theorem_20a_observables": {
            "S_cell_star": {
                "lo": iv_str_dn(S_star, 24),
                "hi": iv_str_up(S_star, 24),
                "width_ub": S_star_width,
                "kelvin_curved_lo_ref": "5.30627602005238312389915",
                "separation_below_kelvin_lb": iv_str_dn(sep_kelvin, 18),
                "strictly_below_kelvin": bool(S_star.b < KELVIN_S_CELL_LO.a),
            },
            "dp_star": {
                "lo": iv_str_dn(dp_star, 20),
                "hi": iv_str_up(dp_star, 20),
            },
            "global_embeddedness_true_sigma_star": {
                "pass": emb_true_pass,
                "dDPhi_linf_ub": f64_up(dDPhi_linf_ub),
                "min_star_lb": f64_dn(star_min_true),
                "max_linf_ub": f64_up(linf_max_true),
                "min_trihedral_margin_lb": f64_dn(tri_min_true),
            },
            "true_corner_constants": {
                "M036_surr_ub": f64_up(M036_surr),
                "M036_star_ub": f64_up(M036_star_ub),
                "C_A_ub": f64_up(C_A_star_ub),
                "C_q_ub": f64_up(C_q_star_ub),
            },
            "surrogate_bridge_tolerances": {
                "dgrad_tot_ub": f64_up(dgrad_tot_ub),
                "d2w_agmon_r_ge_R0_ub": f64_up(d2_tot_rho075),
                "d2w_global_all_r_ub": f64_up(d2_tot_rho075),
                "eps_G_ub": f64_up(eps_G),
                "eps_J_ub": f64_up(eps_J),
                "eps_A_r_ge_R0_ub": f64_up(eps_A),
                "eps_kappa_r_ge_R0_ub": f64_up(eps_kappa),
                "eps_A_global_r_ge_1e4_ub": f64_up(eps_A_global),
                "eps_kappa_global_r_ge_1e4_ub": f64_up(eps_kappa_global),
                "eps_h0p_ub": f64_up(eps_h0p),
                "dCq_cap_all_r_ub": f64_up(dCq_cap_ub),
                "dc_lead_cap_exact_ub": f64_up(dc_lead_cap_exact_ub),
                "dCq_cap_nu3_ub": f64_up(dCq_cap_nu3_ub),
                "eps_kap_cap_const_ub": f64_up(eps_kap_cap_const_ub),
                "eps_q_cap_const_ub": f64_up(eps_q_cap_const_ub),
                "eps_kap_16i_cap_all_r_ub": f64_up(eps_kap_16i_cap_ub),
                "eps_q_16i_cap_all_r_ub": f64_up(eps_q_16i_cap_ub),
            },
        },
    }

    OUT_JSON.write_text(json.dumps(cert, indent=2) + "\n")
    print("\n" + "=" * 80)
    print(f"SPEC S21 GATE 20A-2C (THEOREM 20A [P]) VERDICT: {cert['status']} ({cert['wall_seconds']:.2f}s)")
    print(f"  Explicit L33 <= {f64_up(L33):.2f} (int={nl['L33_breakdown']['L33_int_ub']:.1f}, ang48={nl['L33_breakdown']['L33_ang48_ub']:.1f}, "
          f"frame_j0={nl['L33_breakdown']['L33_frame_j0_ub']:.1f}, P2G_inc48={p2g_dir['L33_dir_inc48_ub']:.3e})")
    print(f"  Stage 1 (X_{'{3,W}'}): q3_W <= {f64_up(q3):.4f} (< 1), r3 <= {f64_up(r3_ub):.3e}")
    print(f"  Stage 2 (X_{'{4,W}'}): eta4_high <= {f64_up(eta4_high):.3e} (< 1), R4 <= {f64_up(R4_ub):.3e}")
    print(f"  S_cell* in [{cert['theorem_20a_observables']['S_cell_star']['lo']}, {cert['theorem_20a_observables']['S_cell_star']['hi']}] "
          f"(width <= {S_star_width:.3e}, below Kelvin by >= {cert['theorem_20a_observables']['S_cell_star']['separation_below_kelvin_lb']})")
    print(f"  Bridge: eps_G<={f64_up(eps_G):.2e}, eps_A(all)<={f64_up(eps_A_global):.2e}, dc_lead_exact<={f64_up(dc_lead_cap_exact_ub):.2e}, "
          f"||D(Phi-Id)||_inf<={f64_up(dDPhi_linf_ub):.2e}")
    print(f"  Saved certificate -> {OUT_JSON}")
    print("=" * 80, flush=True)
    assert gate_pass, "Spec S21 Gate 20A-2C criteria NOT met!"


if __name__ == "__main__":
    main()
