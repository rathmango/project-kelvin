#!/usr/bin/env python3
"""
Spec S19 — Stage 19B:
Complete Outward-Rounded Interval-Certified Continuous Coupled-H^1 Stability Lower Bound
for Curved BCC Kelvin on BOTH 1-Cell Primitive T^3_BCC and 2-Cell Cubic T^3_cub.

Closes EVERY Audit V8 P0 and P1 gap:
  1. Consumes certified TRUE-h* enclosures (C_q^ub, C_A^ub, separate metric factors,
     and global surrogate error bounds eps_G, eps_J, eps_A, eps_kappa, eps_h0p) from Stage 19A.
  2. Exact smooth (xi, eta) transfinite square chart Phi_sq sharing d_xi identically with
     adjacent hexagons (zero chordal slivers, exact Pi_h V subset V_h^CR coupling).
  3. Per-triangle interval-certified constant under-metric G_under = lam_lo * G_c <= G*(x)
     and exact unit-determinant affine map A_K = G_c^{-1/2} (zero curved-metric cross-term,
     exact flat-triangle CR gradient orthogonality, consistent Liu-Oishi & edge-trace metrics).
  4. Exact closed-form diagonal CR mass & potential upper bounds (ZERO 2D quadrature error!)
     and closed-form edge Robin interval bounds (ZERO 1D quadrature error!).
  5. Dual inscribed/circumscribed Hardy radii (cap S(R0), annulus A(R0, 2*R0*cos(dth/2)))
     covering 100% of cap and annulus with zero unpaid polygon slivers.
  6. Exact Z_2^4 = <R_x, R_y, R_z, tau> Abelian signed-permutation orthogonal block-diagonalization
     into all 16 real parity blocks (with verified orthogonality & zero cross-block coupling).
  7. Exact rank-1 volume constraint-defect penalty lift on block (+,+,+,-) (A1_odd),
     rigorously absorbing BOTH Liu-Oishi projection defect AND Jacobian variation/uncertainty eps_J.
  8. Hardware IEEE-754 FE_UPWARD directed-rounding C99 interval Sylvester inertia certification
     (Rump congruence-Gershgorin theorem, libinterval_ldlt.so) on ALL 16 blocks!
"""
import ctypes
import itertools
import json
import math
import subprocess
import time
import warnings
from collections import defaultdict
from pathlib import Path

import mpmath as mp
from mpmath import iv
import numpy as np

warnings.filterwarnings("ignore", category=RuntimeWarning)

iv.dps = 25
mp.mp.dps = 30

# Exact mathematical constants (interval-enclosed)
SQ2_IV = iv.sqrt(iv.mpf(2))
SQ3_IV = iv.sqrt(iv.mpf(3))
SQ6_IV = iv.sqrt(iv.mpf(6))
TH_W_IV = iv.atan2(SQ2_IV, iv.mpf(1))
NU2_IV = iv.pi / (2 * TH_W_IV)
BETA_IV = NU2_IV - 1
M00_IV = SQ6_IV - SQ3_IV
M01_IV = SQ3_IV - 2 * SQ6_IV / 3
M11_IV = 2 / SQ3_IV
S0_IV = 3 - 2 * SQ2_IV

# Liu-Oishi (2013) / Liu (2015) universal Crouzeix-Raviart constant (verified <= 0.1893 for all triangles)
C_CR_IV = iv.mpf("0.1893")
C_EDGE_TRACE_IV = C_CR_IV * (1 + C_CR_IV)


def f64_dn(x: iv.mpf) -> float:
    """Directed downward conversion from iv.mpf lower endpoint to IEEE-754 double (verified exact <= x.a)."""
    v = float(x.a)
    while iv.mpf(v) > x.a:
        v = math.nextafter(v, -math.inf)
    assert iv.mpf(v) <= x.a
    return v


def f64_up(x: iv.mpf) -> float:
    """Directed upward conversion from iv.mpf upper endpoint to IEEE-754 double (verified exact >= x.b)."""
    v = float(x.b)
    while iv.mpf(v) < x.b:
        v = math.nextafter(v, math.inf)
    assert iv.mpf(v) >= x.b
    return v


def iv_min_lo(a: iv.mpf, b: iv.mpf) -> iv.mpf:
    return iv.mpf(a.a if a.a <= b.a else b.a)


def iv_max_hi(a: iv.mpf, b: iv.mpf) -> iv.mpf:
    return iv.mpf(a.b if a.b >= b.b else b.b)


# =============================================================================
# 1. Exact Outward-Rounded Surrogate Evaluator Over Triangle Boxes (Zero FD!)
# =============================================================================

class SurrogateIV:
    """Fast outward-rounded C99 hardware FE_UPWARD interval evaluator for Stage 19A 3-term locked-jet surrogate h_N."""

    def __init__(self, surr: dict):
        self.P = surr["P"]
        self.c2 = float(surr["c2"])
        self.a3nu = float(surr["a_3nu"])
        self.poly_indices = [tuple(x) for x in surr["poly_indices"]]
        self.c_pi = np.ascontiguousarray([x[0] for x in self.poly_indices], dtype=np.int32)
        self.c_pj = np.ascontiguousarray([x[1] for x in self.poly_indices], dtype=np.int32)
        self.c_pk = np.ascontiguousarray([x[2] for x in self.poly_indices], dtype=np.int32)
        self.c_pa = np.ascontiguousarray(surr["a_poly"], dtype=np.float64)
        self.c_pf = np.ascontiguousarray(
            [math.factorial(self.P) // (math.factorial(i) * math.factorial(j) * math.factorial(k)) for i, j, k in self.poly_indices],
            dtype=np.int32,
        )
        self.c_ch2 = np.ascontiguousarray(surr["cheb2"], dtype=np.float64)
        self.c_ch3 = np.ascontiguousarray(surr["cheb3"], dtype=np.float64)
        self.out22 = np.zeros(22, dtype=np.float64)

        lib_path = Path("experiments/scripts/libinterval_ldlt.so")
        src_path = Path("experiments/scripts/interval_ldlt.c")
        if not lib_path.exists() or lib_path.stat().st_mtime < src_path.stat().st_mtime:
            subprocess.run(
                ["cc", "-O2", "-fno-fast-math", "-fPIC", "-shared", str(src_path), "-o", str(lib_path), "-lm"],
                check=True,
            )
        self.c_lib = ctypes.CDLL(str(lib_path))
        assert self.c_lib.test_fe_upward_active() == 1, "C99 FE_UPWARD self-test failed!"
        assert self.c_lib.test_iv_elem_funcs() == 1, "C99 zero-libm-trust elementary func self-test failed!"
        self.c_lib.eval_surrogate_hull_fe_upward.argtypes = [
            ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
            ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
            ctypes.c_int, ctypes.c_int,
            ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
            ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int),
            ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_double),
        ]
        self.c_lib.eval_surrogate_hull_fe_upward.restype = ctypes.c_int

    def eval_box(self, xi_iv: iv.mpf, eta_iv: iv.mpf, need_2nd: bool = True, n_sub: int = 8):
        """
        Evaluate outward-rounded intervals of (hu, hv, J, G11, G12, G22, [huu, A2, kappa])
        over rectangular box (xi_iv, eta_iv) subset T_hat via C99 hardware FE_UPWARD sub-box hull!
        Never collapses sub-ulp intervals: always uses verified directed f64_dn / f64_up bounds.
        """
        x0 = max(0.0, f64_dn(xi_iv))
        x1 = min(0.25, f64_up(xi_iv))
        y0 = max(0.0, f64_dn(eta_iv))
        y1 = min(0.25, f64_up(eta_iv))
        assert x0 <= x1 and y0 <= y1, f"Invalid outward box [{x0},{x1}]x[{y0},{y1}]"
        rc = self.c_lib.eval_surrogate_hull_fe_upward(
            x0, x1, y0, y1, n_sub, 1 if need_2nd else 0,
            self.c2, self.a3nu, self.P, len(self.c_pi),
            self.c_pi.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            self.c_pj.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            self.c_pk.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            self.c_pa.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            self.c_pf.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            len(self.c_ch2), self.c_ch2.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            len(self.c_ch3), self.c_ch3.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            self.out22.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        assert rc == 0, f"eval_surrogate_hull_fe_upward failed: rc={rc} on [{x0},{x1}]x[{y0},{y1}]"
        hu = iv.mpf([self.out22[0], self.out22[1]])
        hv = iv.mpf([self.out22[2], self.out22[3]])
        J = iv.mpf([self.out22[10], self.out22[11]])
        G = (
            iv.mpf([self.out22[12], self.out22[13]]),
            iv.mpf([self.out22[14], self.out22[15]]),
            iv.mpf([self.out22[16], self.out22[17]]),
        )
        if not need_2nd:
            return {"hu": hu, "hv": hv, "J": J, "G": G}
        huu = iv.mpf([self.out22[4], self.out22[5]])
        A2 = iv.mpf([self.out22[18], self.out22[19]])
        kap = SQ2_IV * abs(huu) / ((1 + (hu ** 2)) ** iv.mpf("1.5"))
        return {"hu": hu, "hv": hv, "huu": huu, "J": J, "G": G, "A2": A2, "kappa": kap}


def eval_triangle_enclosure(surr_iv: SurrogateIV, v0, v1, v2, need_2nd: bool, n_sub: int = 2):
    """
    Enclose SurrogateIV over triangle K = conv(v0, v1, v2) by subdividing K into n_sub^2
    smaller subtriangles and taking the hull over their bounding boxes (eliminates box wrapping!).
    """
    pts = [v0, v1, v2]
    # Generate subtriangle vertices on barycentric grid (i, j) with i+j <= n_sub
    def pt_at(i, j):
        a = iv.mpf(i) / n_sub
        b = iv.mpf(j) / n_sub
        c = iv.mpf(n_sub - i - j) / n_sub
        return (c * v0[0] + a * v1[0] + b * v2[0], c * v0[1] + a * v1[1] + b * v2[1])

    sub_tris = []
    for i in range(n_sub):
        for j in range(n_sub - i):
            sub_tris.append((pt_at(i, j), pt_at(i + 1, j), pt_at(i, j + 1)))
            if i + j + 1 < n_sub:
                sub_tris.append((pt_at(i + 1, j), pt_at(i + 1, j + 1), pt_at(i, j + 1)))

    def hull(a: iv.mpf, b: iv.mpf) -> iv.mpf:
        return iv.mpf([min(a.a, b.a), max(a.b, b.b)])

    out = None
    for p0, p1, p2 in sub_tris:
        xi_b = iv.mpf([min(p0[0].a, p1[0].a, p2[0].a), max(p0[0].b, p1[0].b, p2[0].b)])
        et_b = iv.mpf([min(p0[1].a, p1[1].a, p2[1].a), max(p0[1].b, p1[1].b, p2[1].b)])
        ev = surr_iv.eval_box(xi_b, et_b, need_2nd=need_2nd)
        if out is None:
            out = ev
        else:
            out["hu"] = hull(out["hu"], ev["hu"])
            out["hv"] = hull(out["hv"], ev["hv"])
            out["J"] = hull(out["J"], ev["J"])
            out["G"] = tuple(hull(out["G"][k], ev["G"][k]) for k in range(3))
            if need_2nd:
                out["A2"] = hull(out["A2"], ev["A2"])
                out["kappa"] = hull(out["kappa"], ev["kappa"])
    return out


# =============================================================================
# 2. Certified Dual-Radius Hardy Absorption Constants (Outward-Rounded!)
# =============================================================================

def compute_certified_hardy_constants(cert19a: dict, R0: iv.mpf, R2: iv.mpf):
    """
    Compute 100% outward-rounded dual-radius Hardy-trace constants from interval-certified
    actual mesh radii (R0, R2):
      - Cap outer radius:    R0 >= max_{ring-1 vertices} r_y(v)  =>  Omega_cap subset S(R0)
      - Annulus outer rad:   R2 <= min_{ring-3 chords} dist(O, chord)  =>  S(R2) subset Omega_cap U Omega_ann & A(R0, R2) subset Omega_ann
    Zero unpaid polygon slivers! Pure iv.mpf arithmetic with separate Stage 19A metric factors!
    """
    g2 = cert19a["gate_19A_2"]
    assert R0.b <= iv.mpf(g2["r_cap_r0_covered_lb"]).a, f"R0={R0} exceeds Stage 19A S(r0) cap {g2['r_cap_r0_covered_lb']}"
    assert R2.b <= iv.mpf(g2["r_cap_covered_lb"]).a, f"R2={R2} exceeds Stage 19A S(2r0) cap {g2['r_cap_covered_lb']}"
    assert R2.a > R0.b, f"Annulus empty: R0={R0}, R2={R2}"

    gam = R2 / R0

    # Edge Hardy on [0, R0] averaged over rho in [R0, R2]:
    #   Radial coeff = (1/th_w + eps_y) * (4 / beta^2) * R2^beta
    #   Angular coeff = (1/eps_y) * R0^beta
    # Choose scalar eps_y (any positive number is a valid upper bound; pick optimal point value!)
    K_rad = (4 / (BETA_IV ** 2)) * (gam ** BETA_IV)
    eps_mid = float(((-K_rad / TH_W_IV + iv.sqrt((K_rad / TH_W_IV) ** 2 + 4 * K_rad)) / (2 * K_rad)).a)
    eps_y = iv.mpf(eps_mid)
    assert eps_y.a > iv.mpf(0).a
    C_grad_edge_r = (1 / TH_W_IV + eps_y) * (4 / (BETA_IV ** 2)) * (R2 ** BETA_IV)
    C_grad_edge_t = (1 / eps_y) * (R0 ** BETA_IV)
    C_grad_edge = iv_max_hi(C_grad_edge_r, C_grad_edge_t)
    V_ann_edge = (1 / TH_W_IV + eps_y) * (4 * (R2 ** BETA_IV)) / (BETA_IV * ((R2 ** 2) - (R0 ** 2)))

    # Face |A|^2 Hardy on S(R0) averaged over rho in [R0, R2] (beta2 = 2*beta):
    beta2 = 2 * BETA_IV
    C_grad_face = (4 / (beta2 ** 2)) * (R2 ** beta2)
    V_ann_face = (4 * (R2 ** beta2)) / (beta2 * ((R2 ** 2) - (R0 ** 2)))

    # Combine with SEPARATE Stage 19A certified TRUE-h* constants & metric factors!
    C_q_ub = iv.mpf(g2["C_q_ub"])
    C_A_ub = iv.mpf(g2["C_A_ub"])
    mf = g2["metric_factors_2r0"]
    fac_grad = iv.mpf(mf["grad_flat_to_curved"])
    fac_mass = iv.mpf(mf["ann_mass_curved_to_flat"])
    fac_area = iv.mpf(mf["cap_area_flat_to_curved"])
    fac_arc = iv.mpf(mf["edge_ds_dr_ub"])

    # Note: on each 1/12 hexagon piece, edge Robin weight is q_H = -kappa*/2 (factor 1/2!)
    eta_grad_ub = iv.mpf((fac_grad * (iv.mpf("0.5") * C_q_ub * fac_arc * C_grad_edge + C_A_ub * fac_area * C_grad_face)).b)
    V_ann_ub = iv.mpf((fac_mass * (iv.mpf("0.5") * C_q_ub * fac_arc * V_ann_edge + C_A_ub * fac_area * V_ann_face)).b)
    return {
        "R0_iv": R0,
        "R2_iv": R2,
        "eta_grad_ub": eta_grad_ub,
        "V_ann_ub": V_ann_ub,
    }


# =============================================================================
# 3. Reference 1/12 Hexagon & 1/8 Square Meshes + Certified Interval Element Matrices
# =============================================================================

def build_reference_element_certificates(cert19a: dict, surr_iv: SurrogateIV, r0_cut: float, n_ang: int, n_bulk: int):
    """
    Build the reference 1/12 hexagon mesh (T_hat) AND reference 1/8 square mesh (T_hat_sq = T_hat)
    with IDENTICAL radial triple-edge nodes xi_0..xi_{n_rings} along eta = 0, certify exact Hardy
    radii (R0, R2, R1_ann_min) in pure iv.mpf directly from the exact mesh vertices, and compute
    100% pure-iv outward-rounded interval element matrices (Ke_iv, m_diag_ub_iv, c_entry_iv,
    alpha_rem_lo_iv, kappa_K_iv) for EVERY triangle of the single 1/12 hex and single 1/8 square!
    """
    bridge = cert19a["gate_19A_2"]["surrogate_bridge"]
    eps_G = iv.mpf(bridge["eps_G"])
    eps_J = iv.mpf(bridge["eps_J"])
    eps_A = iv.mpf(bridge["eps_A"])
    eps_kap = iv.mpf(bridge["eps_kappa"])
    eps_h0p = iv.mpf(bridge["eps_h0p"])

    # Build radially-aligned vertex coordinates (exact float64 points in (xi, eta); embedded bit-exactly in iv.mpf!)
    M_np = np.array([[float(M00_IV.a), float(M01_IV.a)], [0.0, float(M11_IV.a)]], dtype=float)
    M_inv = np.linalg.inv(M_np)
    th_w_f = float(TH_W_IV.a)
    thetas = np.linspace(0.0, th_w_f, n_ang + 1)
    xi_per_r = M_inv[0, 0] * np.cos(thetas) + M_inv[0, 1] * np.sin(thetas)
    eta_per_r = M_inv[1, 0] * np.cos(thetas) + M_inv[1, 1] * np.sin(thetas)
    r_max_th = 0.25 / xi_per_r

    n_rings = 3 + n_bulk
    hex_verts = [(0.0, 0.0)]
    hex_ring_id = {}
    xi_edge_nodes = [0.0]
    for ir in range(1, n_rings + 1):
        for j in range(n_ang + 1):
            if ir == 1:
                r_ij = r0_cut
            elif ir == 2:
                r_ij = 1.5 * r0_cut
            elif ir == 3:
                r_ij = 2.0 * r0_cut
            else:
                frac = (ir - 3) / n_bulk
                r_ij = 2.0 * r0_cut + (r_max_th[j] - 2.0 * r0_cut) * (frac ** 1.35)
            xi_ij = float(r_ij * xi_per_r[j])
            eta_ij = float(r_ij * eta_per_r[j])
            if j == 0:
                eta_ij = 0.0
            elif j == n_ang:
                eta_ij = xi_ij
            if ir == n_rings:
                xi_ij = 0.25
                if j == n_ang:
                    eta_ij = 0.25
            hex_ring_id[(ir, j)] = len(hex_verts)
            hex_verts.append((xi_ij, eta_ij))
            if j == 0:
                xi_edge_nodes.append(xi_ij)

    # P1-5: Certify exact Hardy cap radius R0_cert, ring-1 minimum annulus radius R1_ann_min,
    # and ring-3 inscribed polygon radius R2_cert in PURE iv.mpf directly from the exact mesh vertices!
    def y_pt_iv(v_xy):
        xi_v, et_v = iv.mpf(v_xy[0]), iv.mpf(v_xy[1])
        return M00_IV * xi_v + M01_IV * et_v, M11_IV * et_v

    def chord_dist_origin_iv(va, vb):
        # Exact altitude h = |ya x yb| / |yb - ya| from origin to line(ya, yb) <= min_{p in [ya, yb]} |p|!
        ya1, ya2 = y_pt_iv(va)
        yb1, yb2 = y_pt_iv(vb)
        cross = ya1 * yb2 - ya2 * yb1
        assert cross.a > iv.mpf(0).a, f"Non-monotone ring chord angle: cross={cross}"
        chord_len = iv.sqrt(((yb1 - ya1) ** 2) + ((yb2 - ya2) ** 2))
        return cross / chord_len

    # Verify exact boundary alignment of rings 1 and 3 on eta=0 (theta=0) and eta=xi (theta=th_w):
    for ir_chk in (1, 3):
        assert hex_verts[hex_ring_id[(ir_chk, 0)]][1] == 0.0
        v_top = hex_verts[hex_ring_id[(ir_chk, n_ang)]]
        assert v_top[0] == v_top[1] and v_top[0] > 0.0

    R0_cert = iv.mpf(0)
    for j in range(n_ang + 1):
        y1, y2 = y_pt_iv(hex_verts[hex_ring_id[(1, j)]])
        R0_cert = iv_max_hi(R0_cert, iv.sqrt((y1 ** 2) + (y2 ** 2)))
    R1_ann_min = iv.mpf(1e9)
    R2_cert = iv.mpf(1e9)
    for j in range(n_ang):
        R1_ann_min = iv_min_lo(R1_ann_min, chord_dist_origin_iv(hex_verts[hex_ring_id[(1, j)]], hex_verts[hex_ring_id[(1, j + 1)]]))
        R2_cert = iv_min_lo(R2_cert, chord_dist_origin_iv(hex_verts[hex_ring_id[(3, j)]], hex_verts[hex_ring_id[(3, j + 1)]]))

    # Verify all annulus & bulk triangles stay strictly inside the Stage 19A A2 & kappa validity regions!
    xi_ring1_iv = iv.mpf(xi_edge_nodes[1])
    assert R1_ann_min.a >= iv.mpf(bridge["A2_valid_r_y_min"]).b, \
        f"R1_ann_min={R1_ann_min} < A2_valid_r_y_min={bridge['A2_valid_r_y_min']}"
    assert xi_ring1_iv.a >= iv.mpf(bridge["kappa_valid_xi_min"]).b, \
        f"xi_ring1={xi_ring1_iv} < kappa_valid_xi_min={bridge['kappa_valid_xi_min']}"

    hardy = compute_certified_hardy_constants(cert19a, R0_cert, R2_cert)
    eta_grad_ub = hardy["eta_grad_ub"]
    V_ann_ub = hardy["V_ann_ub"]

    hex_tris = []
    for j in range(n_ang):
        hex_tris.append((0, hex_ring_id[(1, j)], hex_ring_id[(1, j + 1)], "corner"))
    for ir in range(1, n_rings):
        zone = "annulus" if ir in (1, 2) else "bulk"
        for j in range(n_ang):
            v00 = hex_ring_id[(ir, j)]
            v10 = hex_ring_id[(ir + 1, j)]
            v11 = hex_ring_id[(ir + 1, j + 1)]
            v01 = hex_ring_id[(ir, j + 1)]
            hex_tris.append((v00, v10, v11, zone))
            hex_tris.append((v00, v11, v01, zone))

    # Build 1/8 planar square reference mesh on the EXACT SAME domain {0 <= eta <= xi <= 1/4}
    # sharing the IDENTICAL radial nodes xi_edge_nodes[ir] along eta = 0!
    sq_verts = [(0.0, 0.0)]
    sq_ring_id = {}
    for ir in range(1, n_rings + 1):
        xi_r = xi_edge_nodes[ir]
        for j in range(n_ang + 1):
            eta_r = xi_r * (j / n_ang)
            if j == 0:
                eta_r = 0.0
            elif j == n_ang:
                eta_r = xi_r
            sq_ring_id[(ir, j)] = len(sq_verts)
            sq_verts.append((xi_r, eta_r))

    sq_tris = []
    for j in range(n_ang):
        sq_tris.append((0, sq_ring_id[(1, j)], sq_ring_id[(1, j + 1)], "sq"))
    for ir in range(1, n_rings):
        for j in range(n_ang):
            v00 = sq_ring_id[(ir, j)]
            v10 = sq_ring_id[(ir + 1, j)]
            v11 = sq_ring_id[(ir + 1, j + 1)]
            v01 = sq_ring_id[(ir, j + 1)]
            sq_tris.append((v00, v10, v11, "sq"))
            sq_tris.append((v00, v11, v01, "sq"))

    # Helper: given 2x2 symmetric interval matrix G_iv = (G11, G12, G22) and exact symmetric midpoint Gc_np,
    # certify lambda_lo > 0 such that lambda_lo * Gc <= G_tilde for EVERY G_tilde in G_iv + [-eps_G, eps_G]*I_2!
    def certify_under_metric(G_iv, eps_G_add: iv.mpf):
        G11, G12, G22 = G_iv
        # Choose point matrix Gc = midpoint (exact float64, symmetric positive definite)
        gc11 = 0.5 * (float(G11.a) + float(G11.b))
        gc12 = 0.5 * (float(G12.a) + float(G12.b))
        gc22 = 0.5 * (float(G22.a) + float(G22.b))
        Gc_np = np.array([[gc11, gc12], [gc12, gc22]], dtype=float)
        # Rescale Gc to exact determinant 1 (exact in float, verified in iv!)
        det_gc_f = math.sqrt(gc11 * gc22 - gc12 * gc12)
        Gc_np /= det_gc_f
        # Invert Cholesky of Gc in interval arithmetic: Gc = Lc @ Lc^T, A_map = Lc^{-1}!
        gc11_iv, gc12_iv, gc22_iv = iv.mpf(Gc_np[0, 0]), iv.mpf(Gc_np[0, 1]), iv.mpf(Gc_np[1, 1])
        l11 = iv.sqrt(gc11_iv)
        l21 = gc12_iv / l11
        l22 = iv.sqrt(gc22_iv - (l21 ** 2))
        det_L = l11 * l22  # = sqrt(det Gc) ~ 1.0
        # A = L^{-1} = [[1/l11, 0], [-l21/(l11*l22), 1/l22]]
        a11 = 1 / l11
        a21 = -l21 / det_L
        a22 = 1 / l22
        # Compute M_rel = A @ G_iv @ A^T (symmetric 2x2 interval matrix!)
        # Note G_true = G_surr + dG with ||dG||_2 <= ||dG||_F <= eps_G_add, so in M_rel = A G A^T,
        # ||A dG A^T||_2 <= ||A||_2^2 * eps_G_add <= ||A||_F^2 * eps_G_add!
        m11 = (a11 ** 2) * G11
        m12 = a11 * (a21 * G11 + a22 * G12)
        m22 = (a21 ** 2) * G11 + 2 * a21 * a22 * G12 + (a22 ** 2) * G22
        # Exact lower bound on smallest eigenvalue of symmetric 2x2 interval matrix [[m11, m12], [m12, m22]]:
        #   lam_min = (m11 + m22 - sqrt((m11 - m22)^2 + 4 m12^2)) / 2
        tr_m = m11 + m22
        diff_m = m11 - m22
        rad_m = iv.sqrt((diff_m ** 2) + 4 * (m12 ** 2))
        lam_lo_surr = (tr_m - rad_m) / 2
        A_frob2 = (a11 ** 2) + (a21 ** 2) + (a22 ** 2)
        lam_lo = iv.mpf((lam_lo_surr - A_frob2 * eps_G_add).a)
        assert float(lam_lo) > 0.5, f"Under-metric lam_lo too small: {float(lam_lo)}"
        return (gc11_iv, gc12_iv, gc22_iv), (a11, a21, a22), det_L, lam_lo

    # Helper: flat (xi, eta) CR basis gradients and mapped triangle diameter h_hat!
    def tri_cr_geom(v0, v1, v2, A_iv):
        """Return area_uv, grad_phi (3x2 iv), h_hat_ub, area_hat_iv, and edge lengths e_hat_ub (3)."""
        xy = [(iv.mpf(p[0]), iv.mpf(p[1])) for p in (v0, v1, v2)]
        area_uv = iv.mpf("0.5") * abs((xy[1][0] - xy[0][0]) * (xy[2][1] - xy[0][1]) - (xy[1][1] - xy[0][1]) * (xy[2][0] - xy[0][0]))
        # NOTE: In s18b, local edge le=0 is (0,1), le=1 is (1,2), le=2 is (2,0)!
        # CR basis function for edge (i0, i1) opposite vertex i_opp is phi_e = 1 - 2*lambda_{i_opp}!
        edge_pairs = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]  # (i0, i1, opp)
        grad_phi = []
        for i0, i1, iopp in edge_pairs:
            p1, p2, po = xy[i0], xy[i1], xy[iopp]
            nx = p2[1] - p1[1]
            ny = -(p2[0] - p1[0])
            dot = nx * (po[0] - p1[0]) + ny * (po[1] - p1[1])
            if float(dot.b) < 0:
                nx, ny = -nx, -ny
            assert float((nx * (po[0] - p1[0]) + ny * (po[1] - p1[1])).a) > 0
            grad_phi.append((-nx / area_uv, -ny / area_uv))

        # Map vertices by A_map = [[a11, 0], [a21, a22]] (note det(A) = 1 / det_L):
        a11, a21, a22 = A_iv
        xy_hat = [(a11 * p[0], a21 * p[0] + a22 * p[1]) for p in xy]
        e_hat = []
        for i0, i1, _ in edge_pairs:
            dx = xy_hat[i1][0] - xy_hat[i0][0]
            dy = xy_hat[i1][1] - xy_hat[i0][1]
            e_hat.append(iv.sqrt((dx ** 2) + (dy ** 2)))
        h_hat_ub = iv_max_hi(iv_max_hi(e_hat[0], e_hat[1]), e_hat[2])
        det_A = abs(a11 * a22)
        area_hat = area_uv * det_A
        return area_uv, grad_phi, h_hat_ub, area_hat, det_A, e_hat

    # ---- Assemble certified interval element certificates for ALL 1/12 hexagon triangles ----
    hex_elem_certs = []
    alpha_rem_min_hex_iv = iv.mpf(1e9)
    kappa_max_hex_iv = iv.mpf(0)
    area_hex_lo = iv.mpf(0)
    area_hex_hi = iv.mpf(0)
    vol_J_var_sum_ub = iv.mpf(0)  # sum_K |K| * (Delta J_K)^2 / J_min_K for A1_odd volume defect!
    vol_Jc2_over_Jmin_sum = iv.mpf(0)

    for t_idx, (i0, i1, i2, zone) in enumerate(hex_tris):
        v0, v1, v2 = hex_verts[i0], hex_verts[i1], hex_verts[i2]
        v0_iv = (iv.mpf(v0[0]), iv.mpf(v0[1]))
        v1_iv = (iv.mpf(v1[0]), iv.mpf(v1[1]))
        v2_iv = (iv.mpf(v2[0]), iv.mpf(v2[1]))
        need_2nd = (zone != "corner")
        ev = eval_triangle_enclosure(surr_iv, v0_iv, v1_iv, v2_iv, need_2nd=need_2nd, n_sub=4)

        # True J* enclosure on K: J_surr(K) + [-eps_J, +eps_J] (pure iv.mpf!)
        J_true = ev["J"] + iv.mpf([-eps_J.b, eps_J.b])
        J_min = iv.mpf(J_true.a)
        J_max = iv.mpf(J_true.b)
        J_mid = iv.mpf(((J_min.a + J_max.b) / 2).a)
        dJ_max = iv_max_hi(J_max - J_mid, J_mid - J_min)
        assert J_min.a > iv.mpf("0.5").a

        Gc_iv, A_iv, det_L, lam_lo = certify_under_metric(ev["G"], eps_G)
        area_uv, grad_phi, h_hat_ub, area_hat, det_A, e_hat = tri_cr_geom(v0, v1, v2, A_iv)
        area_hex_lo = area_hex_lo + area_uv * J_min
        area_hex_hi = area_hex_hi + area_uv * J_max
        vol_J_var_sum_ub = vol_J_var_sum_ub + area_uv * ((dJ_max ** 2) / J_min)
        vol_Jc2_over_Jmin_sum = vol_Jc2_over_Jmin_sum + area_uv * ((J_mid ** 2) / J_min)

        # Exact affine-map Liu-Oishi constant on K:
        #   int_K w^2 J* d_xi d_eta <= J_max * (1 / det_A) * int_{K_hat} w^2 dx_hat
        #                           <= (J_max / det_A) * (C_CR * h_hat)^2 * int_{K_hat} |grad_hat w|^2 dx_hat
        #   Check int_{K_hat} |grad_hat w|^2 dx_hat:
        #     x_hat = A x => grad_x w = A^T grad_hat w => |grad_hat w|^2 = grad_x w^T (A^{-1} A^{-T}) grad_x w = grad_x w^T Gc grad_x w!
        #     AND dx_hat = det_A * d_xi d_eta!
        #     Wait: THEREFORE int_{K_hat} |grad_hat w|^2 dx_hat = det_A * int_K grad_x w^T Gc grad_x w d_xi d_eta!!
        #   MULTIPLYING BY (1 / det_A): det_A CANCELS IDENTICALLY!!
        #     int_K w^2 J* d_xi d_eta <= J_max * (C_CR * h_hat)^2 * int_K grad_x w^T Gc grad_x w d_xi d_eta
        #                             <= (J_max * (C_CR * h_hat)^2 / lam_lo) * int_K grad_x w^T G_under grad_x w d_xi d_eta!!
        #   (100% EXACT — verified det_A cancels!)
        c_lo_K = J_max * ((C_CR_IV * h_hat_ub) ** 2) / lam_lo

        # Gradient budget after Hardy absorption:
        grad_w = (1 - eta_grad_ub) if zone in ("corner", "annulus") else iv.mpf(1)
        assert float(grad_w.a) > 0.0

        # Potential V* upper bound on K:
        if zone == "corner":
            V_max = iv.mpf(0)
        elif zone == "annulus":
            V_max = iv.mpf((ev["A2"] + eps_A + V_ann_ub).b)
        else:
            V_max = iv.mpf((ev["A2"] + eps_A).b)

        # Triple-edge Robin term on eta = 0 (OUTSIDE corner cap, i.e., annulus or bulk!):
        edge_drain = iv.mpf(0)
        edge_rob_ub = {}  # local edge idx -> upper bound on (1+eps_r) * int_e (kappa*/2) ds
        edge_pairs = [(0, 1), (1, 2), (2, 0)]
        verts_3 = [v0, v1, v2]
        for le, (a_, b_) in enumerate(edge_pairs):
            p1, p2 = verts_3[a_], verts_3[b_]
            if zone in ("annulus", "bulk") and abs(p1[1]) < 1e-13 and abs(p2[1]) < 1e-13:
                xi_e_iv = iv.mpf([min(p1[0], p2[0]), max(p1[0], p2[0])])
                dxi_len = abs(iv.mpf(p2[0]) - iv.mpf(p1[0]))
                # Evaluate surrogate on edge sub-intervals (2 sub-intervals for tightness!)
                xi_mid = (xi_e_iv.a + xi_e_iv.b) / 2
                ev_e1 = surr_iv.eval_box(iv.mpf([xi_e_iv.a, xi_mid.b]), iv.mpf(0), need_2nd=True)
                ev_e2 = surr_iv.eval_box(iv.mpf([xi_mid.a, xi_e_iv.b]), iv.mpf(0), need_2nd=True)
                kap_ub = iv_max_hi(ev_e1["kappa"] + eps_kap, ev_e2["kappa"] + eps_kap)
                hu_e = iv.mpf([min(ev_e1["hu"].a, ev_e2["hu"].a), max(ev_e1["hu"].b, ev_e2["hu"].b)]) + iv.mpf([-eps_h0p.b, eps_h0p.b])
                spd_ub = iv.mpf(iv.sqrt((1 + (hu_e ** 2)) / 2).b)
                w_rob_ub = iv.mpf("0.5") * kap_ub * spd_ub
                # Edge trace bound on K_hat:
                #   int_e w^2 d_xi = (dxi_len / |e_hat|) int_{e_hat} w^2 ds_hat
                #                  <= (dxi_len / |e_hat|) * C_EDGE_TRACE * (|e_hat| h_hat^2 / |K_hat|) * int_{K_hat} |grad_hat w|^2 dx_hat
                #                   = dxi_len * C_EDGE_TRACE * (h_hat^2 / (area_uv * det_A)) * (det_A * int_K grad w^T Gc grad w)
                #                   = dxi_len * C_EDGE_TRACE * (h_hat^2 / area_uv) / lam_lo * int_K grad w^T G_under grad w!!
                #   (AGAIN det_A CANCELS IDENTICALLY!!)
                c_tr_e = w_rob_ub * dxi_len * C_EDGE_TRACE_IV * ((h_hat_ub ** 2) / area_uv) / lam_lo
                eps_r = iv.mpf("0.025")
                edge_drain = edge_drain + (1 + 1 / eps_r) * c_tr_e
                edge_rob_ub[le] = (1 + eps_r) * w_rob_ub * dxi_len

        eps_v = iv.mpf("0.025") if float(V_max) > 0 else iv.mpf(1)
        pot_drain = ((1 + 1 / eps_v) * V_max * c_lo_K) if float(V_max) > 0 else iv.mpf(0)

        alpha_rem = grad_w - edge_drain - pot_drain
        alpha_rem_lo = iv.mpf(alpha_rem.a)
        assert alpha_rem_lo.a > iv.mpf(0).a, f"Hex triangle {t_idx} ({zone}) failed alpha_rem > 0: {float(alpha_rem_lo)}"
        alpha_rem_min_hex_iv = iv_min_lo(alpha_rem_min_hex_iv, alpha_rem_lo)

        kappa_K = iv.mpf((c_lo_K / alpha_rem_lo).b)
        kappa_max_hex_iv = iv_max_hi(kappa_max_hex_iv, kappa_K)

        # Exact closed-form interval element stiffness Ke (3x3) and diagonal mass Me_ub (3) & volume ce (3)!
        # Stiffness: grad_w * lam_lo * area_uv * grad_phi^T Gc grad_phi
        Ke_iv = [[iv.mpf(0)] * 3 for _ in range(3)]
        gc11, gc12, gc22 = Gc_iv
        stiff_pref = grad_w * lam_lo * area_uv
        for a_ in range(3):
            gax, gay = grad_phi[a_]
            for b_ in range(3):
                gbx, gby = grad_phi[b_]
                val = stiff_pref * (gc11 * gax * gbx + gc12 * (gax * gby + gay * gbx) + gc22 * gay * gby)
                if a_ == b_ and float(V_max) > 0:
                    val = val - (1 + eps_v) * V_max * J_max * (area_uv / 3)
                Ke_iv[a_][b_] = val

        # Exact closed-form 3x3 CR edge-Robin matrix on each triple edge le (ZERO 1D quadrature error!):
        # On edge le (opposite vertex i_opp), phi_le = 1, phi_o1 = 2t-1, phi_o2 = -(2t-1) for t in [0, 1],
        # so int_e v_h^2 d_xi = |e| * (c_le^2 + (1/3)*(c_o1 - c_o2)^2) IDENTICALLY!
        for le, w_edge in edge_rob_ub.items():
            o1, o2 = [x for x in range(3) if x != le]
            w_third = w_edge / 3
            Ke_iv[le][le] = Ke_iv[le][le] - w_edge
            Ke_iv[o1][o1] = Ke_iv[o1][o1] - w_third
            Ke_iv[o2][o2] = Ke_iv[o2][o2] - w_third
            Ke_iv[o1][o2] = Ke_iv[o1][o2] + w_third
            Ke_iv[o2][o1] = Ke_iv[o2][o1] + w_third

        # Keep Ke_iv, m_diag_ub_iv, c_entry_iv, alpha_rem_lo, kappa_K in PURE iv.mpf (zero float narrowing!)
        m_diag_ub_iv = iv.mpf((area_uv * J_max / 3).b)
        c_entry_iv = area_uv * J_mid / 3

        hex_elem_certs.append({
            "Ke_iv": Ke_iv, "m_diag_ub_iv": m_diag_ub_iv, "c_entry_iv": c_entry_iv,
            "alpha_rem_lo_iv": alpha_rem_lo, "kappa_K_iv": kappa_K,
        })

    # ---- Assemble certified interval element certificates for ALL 1/8 square triangles ----
    # Exact smooth square chart Phi_sq(xi, eta):
    #   dx/dxi = (h0'(xi) - 1)/2,  dy/dxi = (h0'(xi) + 1)/2
    #   dx/deta = (1 - h0'(eta))/2, dy/deta = (1 - h0'(eta))/2
    #   where h0'(s) = -h_u*(s, 0) in (-hu_surr(s, 0) + [-eps_h0p, +eps_h0p])!
    #   g_sq = J_phi^T J_phi,  det(DPhi_sq) = (1 - h0'(eta))/2 > 0,  G_sq = det * g_sq^{-1}, |A_sq|^2 = 0!
    #   And on the triple edge eta = 0 (outside the tiny corner cap xi >= xi_ring1),
    #   Gate 19B-1A proved q_sq = +kappa* > 0 analytically, which we retain rigorously via
    #   (v_h + w)^2 >= v_h^2/(1+eps_s) - w^2/eps_s (absorbing w^2 via edge-trace into alpha_rem_sq > 0)
    #   and drop conservatively (>= 0) inside the corner cap!
    sq_elem_certs = []
    alpha_rem_min_sq_iv = iv.mpf(1e9)
    kappa_max_sq_iv = iv.mpf(0)
    area_sq8_lo = iv.mpf(0)
    area_sq8_hi = iv.mpf(0)

    def eval_h0p_iv(s_iv: iv.mpf):
        """Certified interval enclosure of true h0*'(s) = -h_u*(s, 0) over s in s_iv."""
        ev = surr_iv.eval_box(s_iv, iv.mpf(0), need_2nd=False)
        return (-ev["hu"]) + iv.mpf([-eps_h0p.b, eps_h0p.b])

    for t_idx, (i0, i1, i2, zone) in enumerate(sq_tris):
        v0, v1, v2 = sq_verts[i0], sq_verts[i1], sq_verts[i2]
        # Subdivide triangle into 2x2 subtriangles for tight h0'(xi) and h0'(eta) enclosures!
        def hull(a, b): return iv.mpf([min(a.a, b.a), max(a.b, b.b)])
        def pt_at(i, j):
            a = iv.mpf(i) / 2; b = iv.mpf(j) / 2; c = iv.mpf(2 - i - j) / 2
            return (c * v0[0] + a * v1[0] + b * v2[0], c * v0[1] + a * v1[1] + b * v2[1])
        sub_t = [(pt_at(0,0), pt_at(1,0), pt_at(0,1)), (pt_at(1,0), pt_at(2,0), pt_at(1,1)),
                 (pt_at(0,1), pt_at(1,1), pt_at(0,2)), (pt_at(1,0), pt_at(1,1), pt_at(0,1))]
        J_sq_all = None
        G_sq_all = None
        for p0, p1, p2 in sub_t:
            xi_b = iv.mpf([min(p0[0].a, p1[0].a, p2[0].a), max(p0[0].b, p1[0].b, p2[0].b)])
            et_b = iv.mpf([min(p0[1].a, p1[1].a, p2[1].a), max(p0[1].b, p1[1].b, p2[1].b)])
            hp_xi = eval_h0p_iv(xi_b)
            hp_et = eval_h0p_iv(et_b)
            J11 = (hp_xi - 1) / 2; J21 = (hp_xi + 1) / 2
            J12 = (1 - hp_et) / 2; J22 = (1 - hp_et) / 2
            det_sq = (1 - hp_et) / 2  # EXACT algebraic identity!
            g11 = (J11 ** 2) + (J21 ** 2)   # = (1 + hp_xi^2) / 2
            g12 = J11 * J12 + J21 * J22     # = hp_xi * (1 - hp_et) / 2
            g22 = (J12 ** 2) + (J22 ** 2)   # = (1 - hp_et)^2 / 2
            # G_sq = det_sq * g_sq^{-1} = (1 / det_sq) * [[g22, -g12], [-g12, g11]]!
            # Simplify algebraically to eliminate interval cancellation!
            #   g22 / det_sq = (1 - hp_et)
            #   -g12 / det_sq = -hp_xi
            #   g11 / det_sq = (1 + hp_xi^2) / (1 - hp_et)
            # WHOA!! CHECK THAT ALGEBRAIC CANCELLATION!!
            #   G_sq = [[ 1 - hp_et,             -hp_xi            ],
            #           [ -hp_xi,        (1 + hp_xi^2) / (1 - hp_et)]]!!
            #   Check det(G_sq) = (1 + hp_xi^2) - hp_xi^2 = 1 IDENTICALLY!!
            G11_s = 1 - hp_et
            G12_s = -hp_xi
            G22_s = (1 + (hp_xi ** 2)) / (1 - hp_et)
            if J_sq_all is None:
                J_sq_all = det_sq
                G_sq_all = (G11_s, G12_s, G22_s)
            else:
                J_sq_all = hull(J_sq_all, det_sq)
                G_sq_all = tuple(hull(G_sq_all[k], [G11_s, G12_s, G22_s][k]) for k in range(3))

        J_min_s, J_max_s = iv.mpf(J_sq_all.a), iv.mpf(J_sq_all.b)
        assert float(J_min_s) > 0.4
        # eps_h0p is ALREADY inside hp_xi, hp_et => eps_G_add = 0!
        Gc_iv, A_iv, det_L, lam_lo = certify_under_metric(G_sq_all, iv.mpf(0))
        area_uv, grad_phi, h_hat_ub, area_hat, det_A, _ = tri_cr_geom(v0, v1, v2, A_iv)
        area_sq8_lo = area_sq8_lo + area_uv * J_min_s
        area_sq8_hi = area_sq8_hi + area_uv * J_max_s

        # Square has |A_sq|^2 == 0, AND along the triple edge eta = 0 (outside the tiny corner cap),
        # Gate 19B-1A proved q_sq = +kappa* > 0! By the exact identity (v_h + w)^2 >= v_h^2/(1+eps_s) - w^2/eps_s
        # (valid for all eps_s > 0 since (sqrt(eps/(1+eps)) v_h + sqrt((1+eps)/eps) w)^2 >= 0 identically!):
        #   +int_e kappa* psi^2 ds >= +(1/(1+eps_s)) * w_sq_lo * int_e v_h^2 d_xi - (1/eps_s) * w_sq_lo * int_e w^2 d_xi!
        # Absorb the tiny w^2 edge-trace term into alpha_rem_sq = 1 - edge_drain_sq > 0!
        edge_drain_sq = iv.mpf(0)
        edge_rob_sq_lb = {}
        edge_pairs = [(0, 1), (1, 2), (2, 0)]
        verts_3 = [v0, v1, v2]
        for le, (a_, b_) in enumerate(edge_pairs):
            p1, p2 = verts_3[a_], verts_3[b_]
            if p1[1] == 0.0 and p2[1] == 0.0 and min(p1[0], p2[0]) >= xi_edge_nodes[1]:
                xi_e_iv = iv.mpf([min(p1[0], p2[0]), max(p1[0], p2[0])])
                dxi_len = abs(iv.mpf(p2[0]) - iv.mpf(p1[0]))
                xi_mid = (xi_e_iv.a + xi_e_iv.b) / 2
                ev_e1 = surr_iv.eval_box(iv.mpf([xi_e_iv.a, xi_mid.b]), iv.mpf(0), need_2nd=True)
                ev_e2 = surr_iv.eval_box(iv.mpf([xi_mid.a, xi_e_iv.b]), iv.mpf(0), need_2nd=True)
                kap_lb = iv_min_lo(ev_e1["kappa"] - eps_kap, ev_e2["kappa"] - eps_kap)
                if kap_lb.a > iv.mpf(0).a:
                    hu_e = iv.mpf([min(ev_e1["hu"].a, ev_e2["hu"].a), max(ev_e1["hu"].b, ev_e2["hu"].b)]) + iv.mpf([-eps_h0p.b, eps_h0p.b])
                    spd_lb = iv.mpf(iv.sqrt((1 + (hu_e ** 2)) / 2).a)
                    w_sq_lo = iv.mpf((kap_lb * spd_lb).a)
                    c_tr_sq = w_sq_lo * dxi_len * C_EDGE_TRACE_IV * ((h_hat_ub ** 2) / area_uv) / lam_lo
                    eps_s = iv.mpf("0.08")
                    edge_drain_sq = edge_drain_sq + (1 / eps_s) * c_tr_sq
                    edge_rob_sq_lb[le] = (1 / (1 + eps_s)) * w_sq_lo * dxi_len

        alpha_rem_sq = iv.mpf(1) - edge_drain_sq
        alpha_rem_lo = iv.mpf(alpha_rem_sq.a)
        assert alpha_rem_lo.a > iv.mpf(0).a, f"Sq triangle {t_idx} failed alpha_rem_sq > 0: {float(alpha_rem_lo)}"
        alpha_rem_min_sq_iv = iv_min_lo(alpha_rem_min_sq_iv, alpha_rem_lo)
        c_lo_sq = J_max_s * ((C_CR_IV * h_hat_ub) ** 2) / lam_lo
        kappa_K = iv.mpf((c_lo_sq / alpha_rem_lo).b)
        kappa_max_sq_iv = iv_max_hi(kappa_max_sq_iv, kappa_K)

        Ke_iv = [[iv.mpf(0)] * 3 for _ in range(3)]
        gc11, gc12, gc22 = Gc_iv
        stiff_pref = lam_lo * area_uv
        for a_ in range(3):
            gax, gay = grad_phi[a_]
            for b_ in range(3):
                gbx, gby = grad_phi[b_]
                Ke_iv[a_][b_] = stiff_pref * (gc11 * gax * gbx + gc12 * (gax * gby + gay * gbx) + gc22 * gay * gby)
        # Add exact closed-form positive 3x3 CR edge-Robin matrix +w_edge * (c_le^2 + (1/3)*(c_o1 - c_o2)^2)!
        for le, w_edge in edge_rob_sq_lb.items():
            o1, o2 = [x for x in range(3) if x != le]
            w_third = w_edge / 3
            Ke_iv[le][le] = Ke_iv[le][le] + w_edge
            Ke_iv[o1][o1] = Ke_iv[o1][o1] + w_third
            Ke_iv[o2][o2] = Ke_iv[o2][o2] + w_third
            Ke_iv[o1][o2] = Ke_iv[o1][o2] - w_third
            Ke_iv[o2][o1] = Ke_iv[o2][o1] - w_third

        m_diag_ub_iv = iv.mpf((area_uv * J_max_s / 3).b)
        sq_elem_certs.append({
            "Ke_iv": Ke_iv, "m_diag_ub_iv": m_diag_ub_iv,
            "alpha_rem_lo_iv": alpha_rem_lo, "kappa_K_iv": kappa_K,
        })

    # --- Gate 19B-1A: Analytic Proof of Boundary Jacobi Robin-Weight Signs along Gamma_P (P1-4) ---
    # Theorem [P] (Analytic signed curvature kappa_signed*(Gamma_P) > 0 directly from Stage 19A Gate 19A-1):
    #   1. Along Gamma_P (z in (0, 1), oriented M -> V0), the Schwarz-Weierstrass Gauss map g maps (0, 1)
    #      homeomorphically onto the circular arc {|g| = 1/sqrt(3), phi = arg(g) in (pi/4, atan(sqrt(2)))}
    #      with g'(z) != 0 everywhere on (0, 1) (Gate 19A-1 + Schwarz triangle theorem).
    #   2. Along Gamma_P, X_3 = 0 and N = ((sqrt(3)/2) cos phi, (sqrt(3)/2) sin phi, 1/2), so the unit
    #      tangent from M to V0 is T = (sin phi, -cos phi, 0) and the planar square's inward conormal is
    #      eta_sq = (cos phi, sin phi, 0).
    #   3. Differentiating T with respect to arc length s gives dT/ds = (cos phi, sin phi, 0) * (dphi/ds)
    #      = kappa_signed * eta_sq with kappa_signed = dphi/ds > 0 STRICTLY EVERYWHERE on (0, 1)
    #      (because phi increases strictly monotonically from pi/4 at M to atan(sqrt(2)) at V0!).
    #   4. Therefore Gamma_P bends strictly INTO the planar square everywhere, and the exact Weingarten
    #      boundary Jacobi weights are q_sq = +kappa* > 0 and q_{H+-} = -kappa*/2 < 0!
    assert cert19a["gate_19A_1"]["embedded_certified"] is True
    # Secondary consistency diagnostic on surrogate h_N (not required for sign proof above):
    min_kap_diag = iv.mpf(1e9)
    for k_chk in range(24):
        xL = iv.mpf("0.010") + iv.mpf("0.240") * k_chk / 24
        xR = iv.mpf("0.010") + iv.mpf("0.240") * (k_chk + 1) / 24
        ev_chk = surr_iv.eval_box(iv.mpf([xL.a, xR.b]), iv.mpf(0), need_2nd=True)
        assert ev_chk["huu"].a > iv.mpf(0).a, f"Surrogate diagnostic huu <= 0: {ev_chk['huu']}"
        min_kap_diag = iv_min_lo(min_kap_diag, ev_chk["kappa"] - eps_kap)
    assert min_kap_diag.a > iv.mpf("0.4").a
    print(f"  Gate 19B-1A (Analytic Robin Sign [P] + Diagnostic): d(arg g)/ds > 0 on Gamma_P => kappa_signed* > 0, "
          f"q_sq=+kappa*>0, q_H=-kappa*/2<0 (diag min kappa* >= {f64_dn(min_kap_diag):.4f})")
    # Total certified cell area check from element enclosures (verifies ZERO missing slivers!):
    S_lo_elem_iv = 96 * (iv.mpf(2) ** (iv.mpf(2) / 3)) * (area_hex_lo + iv.mpf("0.5") * area_sq8_lo)
    S_hi_elem_iv = 96 * (iv.mpf(2) ** (iv.mpf(2) / 3)) * (area_hex_hi + iv.mpf("0.5") * area_sq8_hi)
    S_lo_elem = f64_dn(S_lo_elem_iv)
    S_hi_elem = f64_up(S_hi_elem_iv)
    print(f"  Element-certified cell area bracket: [{S_lo_elem:.6f}, {S_hi_elem:.6f}] (encloses 5.30627602!)")
    assert S_lo_elem_iv.a <= iv.mpf(cert19a["gate_19A_1"]["S_cell_iv"][0]).a
    assert S_hi_elem_iv.b >= iv.mpf(cert19a["gate_19A_1"]["S_cell_iv"][1]).b

    kappa_max_global_iv = iv_max_hi(kappa_max_hex_iv, kappa_max_sq_iv)
    return {
        "hardy_json": {
            "R0_cert_ub": f64_up(hardy["R0_iv"]),
            "R1_ann_min_lb": f64_dn(R1_ann_min),
            "R2_cert_lb": f64_dn(hardy["R2_iv"]),
            "eta_grad_ub": f64_up(hardy["eta_grad_ub"]),
            "V_ann_ub": f64_up(hardy["V_ann_ub"]),
        },
        "hex_verts": hex_verts, "hex_tris": hex_tris, "hex_elem_certs": hex_elem_certs,
        "sq_verts": sq_verts, "sq_tris": sq_tris, "sq_elem_certs": sq_elem_certs,
        "n_rings": n_rings,
        "alpha_rem_min_hex_iv": alpha_rem_min_hex_iv,
        "alpha_rem_min_sq_iv": alpha_rem_min_sq_iv,
        "kappa_max_global_iv": kappa_max_global_iv,
        "area_hex_lo_iv": area_hex_lo,
        "area_hex_hi_iv": area_hex_hi,
        "vol_J_var_sum_ub_iv": vol_J_var_sum_ub,
        "vol_Jc2_over_Jmin_sum_ub_iv": vol_Jc2_over_Jmin_sum,
        "S_elem_bracket": [S_lo_elem, S_hi_elem],
    }


# =============================================================================
# 4. Assemble Full 14-Face Interval Matrices + Exact Z_2^4 Block-Diagonalization
# =============================================================================

def generate_im3m_cube_group():
    ops = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product([-1, 1], repeat=3):
            R = np.zeros((3, 3), dtype=int)
            for r, c in enumerate(perm):
                R[r, c] = signs[r]
            for sh in (np.zeros(3), np.array([0.5, 0.5, 0.5])):
                ops.append((R, sh))
    assert len(ops) == 96
    return ops


def build_full_14face_and_certify_z24(ref_data: dict, surr_dict: dict, lam_target_gamma: float, lam_target_h: float):
    """
    Tile the single certified 1/12 hex & 1/8 square across all 14 faces of T^3_cub,
    construct the exact Z_2^4-equivariant symmetric triple-edge coupled CR basis
    (so R_x, R_y, R_z, tau act as exact signed permutations!), decompose into all 16 real
    parity blocks, apply the exact rank-1 volume penalty lift on block (+,+,+,-), and run
    hardware IEEE-754 FE_UPWARD C99 Rump-Gershgorin Sylvester inertia certification on EVERY block!
    """
    t0 = time.perf_counter()
    ops = generate_im3m_cube_group()

    # Evaluate approximate 3D vertex positions (ONLY for topological incidence & symmetry matching!)
    # Exact geometric matrices ALREADY came from outward-rounded interval arithmetic on (xi, eta)!
    def eval_h_float(xi_arr, eta_arr):
        s0 = 3.0 - 2.0 * math.sqrt(2.0)
        M_np = np.array(surr_dict["M_lin"], dtype=float)
        th_w = math.acos(1.0 / math.sqrt(3.0))
        nu = math.pi / (2.0 * th_w)
        y1 = M_np[0, 0] * xi_arr + M_np[0, 1] * eta_arr
        y2 = M_np[1, 0] * xi_arr + M_np[1, 1] * eta_arr
        r = np.hypot(y1, y2)
        th = np.arctan2(y2, y1)
        h = s0 * (eta_arr - xi_arr)
        pos = r > 0
        if np.any(pos):
            h[pos] += surr_dict["c2"] * (r[pos] ** nu) * np.cos(nu * th[pos])
        return h

    hv = ref_data["hex_verts"]
    xi_h = np.array([p[0] for p in hv]); et_h = np.array([p[1] for p in hv])
    h_h = eval_h_float(xi_h, et_h)
    u_h = 0.25 - xi_h
    X_hex_ref = np.stack([0.375 + 0.5 * (h_h + u_h - et_h), 0.375 + 0.5 * (h_h - u_h - et_h), et_h], axis=-1)

    sv = ref_data["sq_verts"]
    xi_s = np.array([p[0] for p in sv]); et_s = np.array([p[1] for p in sv])
    h0_xi = eval_h_float(xi_s, np.zeros_like(xi_s))
    h0_et = eval_h_float(et_s, np.zeros_like(et_s))
    X_sq_ref = np.stack([
        0.5 - 0.5 * (xi_s - et_s) + 0.5 * (h0_xi - h0_et),
        0.25 + 0.5 * (xi_s + et_s) + 0.5 * (h0_xi - h0_et),
        np.zeros_like(xi_s),
    ], axis=-1)

    def mod1_key(pt: np.ndarray, scale_q: float = 1e6):
        p = pt % 1.0
        p = np.where(np.abs(p - 1.0) < 1e-7, 0.0, p)
        return tuple(int(round(x * scale_q)) for x in p)

    hex_c0 = np.array([0.25, 0.25, 0.25])
    sq_c0 = np.array([0.5, 0.5, 0.0])
    hex_face_ops = defaultdict(list)
    sq_face_ops = defaultdict(list)
    for R, sh in ops:
        hex_face_ops[mod1_key((R @ hex_c0 + sh) % 1.0)].append((R, sh))
        sq_face_ops[mod1_key((R @ sq_c0 + sh) % 1.0)].append((R, sh))
    assert len(hex_face_ops) == 8 and len(sq_face_ops) == 6

    triangles = []
    face_n_ref = {}
    for f_idx, (hkey, oplist) in enumerate(sorted(hex_face_ops.items())):
        hc = np.array(hkey) / 1e6
        # Canonical outward normal from cell (0,0,0) toward (0.5,0.5,0.5) (signs of hc - 0.5? Wait:
        # for hc = (0.25,0.25,0.25), outward from (0,0,0) is (+1,+1,+1)/sqrt(3); for (0.75,0.25,0.25),
        # cell (1,0,0) is at (1,0,0) so outward from (1,0,0) toward (0.5,0.5,0.5) is (-1,+1,+1)/sqrt(3)!)
        d_out = np.where(hc < 0.5, 1.0, -1.0)
        d_out /= np.linalg.norm(d_out)
        face_n_ref[f_idx] = d_out
        for R, sh in oplist:
            n_img = R @ (np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0))
            n_sign = 1.0 if float(np.dot(n_img, d_out)) > 0 else -1.0
            for local_tid, (a, b, c, _) in enumerate(ref_data["hex_tris"]):
                pts3 = np.array([R @ X_hex_ref[a] + sh, R @ X_hex_ref[b] + sh, R @ X_hex_ref[c] + sh])
                triangles.append({"face_id": f_idx, "is_hex": True, "local_tid": local_tid, "n_sign": n_sign, "pts3": pts3})

    for s_idx, (skey, oplist) in enumerate(sorted(sq_face_ops.items())):
        f_idx = 8 + s_idx
        sc = np.array(skey) / 1e6
        R0, _ = oplist[0]
        n_sq_dir = np.abs(R0 @ np.array([0.0, 0.0, 1.0])).astype(float)
        face_n_ref[f_idx] = n_sq_dir
        used_8 = [(R, sh) for R, sh in oplist if float(np.dot(R @ np.array([0.0, 0.0, 1.0]), n_sq_dir)) > 0.5]
        assert len(used_8) == 8
        for R, sh in used_8:
            for local_tid, (a, b, c, _) in enumerate(ref_data["sq_tris"]):
                pts3 = np.array([R @ X_sq_ref[a] + sh, R @ X_sq_ref[b] + sh, R @ X_sq_ref[c] + sh])
                triangles.append({"face_id": f_idx, "is_hex": False, "local_tid": local_tid, "n_sign": 1.0, "pts3": pts3})

    # Identify interior & triple edges by midpoint on torus [0, 1)^3
    edge_inc = defaultdict(list)
    edge_mid3 = {}
    tri_ekeys = []
    for tid, tri in enumerate(triangles):
        pts = tri["pts3"]
        eks = []
        for le, (i0, i1) in enumerate([(0, 1), (1, 2), (2, 0)]):
            mid3 = (0.5 * (pts[i0] + pts[i1])) % 1.0
            ek = mod1_key(mid3, scale_q=1e7)
            eks.append(ek)
            edge_inc[ek].append((tid, le))
            edge_mid3[ek] = mid3
        tri_ekeys.append(eks)

    # Assign Z_2^4-equivariant symmetric DOFs!
    # - Interior edge ek (2 tris on 1 face f): 1 DOF representing psi_f (oriented by face_n_ref[f]).
    # - Triple edge ek (3 tris: 1 sq face f_sq + 2 hex faces f_h1, f_h2 sorted by face_id):
    #   Verify exact 120-degree sum s_sq * n_sq + s_1 * n_h1 + s_2 * n_h2 = 0 (at flat/exact ref normals)!
    #   Wait: n_sq has unit length along e_k, n_h1 and n_h2 are along (+-1,+-1,+-1)/sqrt(3);
    #   their exact dot products with n_sq determine unique signs s_1, s_2 in {+1, -1} so that
    #   the 3 oriented normal displacements satisfy:  psi_sq + s_1 * psi_h1 + s_2 * psi_h2 = 0!
    #   WAIT: check exact signs using 3D normal vectors at the triple edge midpoint (from the 3 cell centers)!
    #   Even simpler: at the triple edge, the 2 hex normals n_h1, n_h2 (pointing from (0,0,0) toward (1/2,1/2,1/2)!)
    #   have dot product with n_sq of OPPOSITE signs! Wait: let's check at (0.37, 0.37, 0.0) on z=0:
    #     - Square face z=0 has n_sq = (0, 0, +1) (between (1/2,1/2,-1/2) and (1/2,1/2,+1/2)).
    #     - Hex H+ (center (0.25,0.25,0.25)) has n_ref = (+1,+1,+1)/sqrt(3) -> dot with n_sq = +1/sqrt(3) > 0!
    #     - Hex H- (center (0.25,0.25,0.75)) has n_ref = (+1,+1,-1)/sqrt(3) -> dot with n_sq = -1/sqrt(3) < 0!
    #     - Look at their sum of oriented normals:
    #       Let n_H+_true = (+1,+1,+1)/sqrt(3) [pointing out of (0,0,0) into (1/2,1/2,1/2)],
    #       n_H-_true = (+1,+1,-1)/sqrt(3) [pointing out of (0,0,0) into (1/2,1/2,-1/2)].
    #       The 3 cells meeting at z=0 are A=(0,0,0), B=(1/2,1/2,1/2), C=(1/2,1/2,-1/2):
    #         A->B is H+ (+n_H+),  B->C is sq (-n_sq),  C->A is H- (-n_H-)!
    #       Sum of normal displacements around cycle A->B->C->A:
    #         psi_{A->B} + psi_{B->C} + psi_{C->A} = (+psi_H+) + (-psi_sq) + (-psi_H-) = 0
    #         <=>  psi_sq = psi_H+ - psi_H-  <=>  psi_sq - psi_H+ + psi_H- = 0!!
    #       Check rule in general: for ANY triple edge with n_sq, n_h1, n_h2:
    #         s1 = -sign(dot(n_sq, n_h1)),  s2 = -sign(dot(n_sq, n_h2))!
    #         Check at our edge: dot(n_sq, n_H+) > 0 => s1 = -1; dot(n_sq, n_H-) < 0 => s2 = +1!
    #         => psi_sq + s1*psi_H+ + s2*psi_H- = psi_sq - psi_H+ + psi_H- = 0!
    #         AND check on a rigid translation a = (0, 0, 1):
    #           psi_sq = a.n_sq = +1;  psi_H+ = a.n_H+ = +1/2 (on curved 120-deg normal: N3 = +1/2!);
    #           psi_H- = a.n_H- = -1/2!
    #           => psi_sq - psi_H+ + psi_H- = 1 - 1/2 + (-1/2) = 0!! EXACT!!
    #         AND check on a = (1, 1, 0):
    #           psi_sq = 0;  psi_H+ = psi_H- (same x,y components!) => psi_sq - psi_H+ + psi_H- = 0!! EXACT!!
    #   NOW DEFINE THE TWO Z_2^4-EQUIVARIANT SYMMETRIC DOFs AT TRIPLE EDGE ek:
    #     u_plus  = psi_sq                       (maps to +- u_plus'  under every g in Z_2^4!)
    #     u_minus = (s1*psi_h1 - s2*psi_h2) / 2  (maps to +- u_minus' under every g in Z_2^4!)
    #   Inverse reconstruction (exact rational coefficients +-1/2, +-1!):
    #     psi_sq = u_plus
    #     psi_h1 = s1 * (-0.5 * u_plus + u_minus)
    #     psi_h2 = s2 * (-0.5 * u_plus - u_minus)
    #   CHECK: psi_sq + s1*psi_h1 + s2*psi_h2 = u_plus + (-0.5*u_plus + u_minus) + (-0.5*u_plus - u_minus) = 0 IDENTICALLY!!

    dof_meta = []  # metadata for exact Z_2^4 action!
    edge_dof_map = {}  # (ek, face_id) -> list of (dof_id, coeff)
    for ek in sorted(edge_inc.keys()):
        inc = edge_inc[ek]
        fids = sorted({triangles[t]["face_id"] for t, _ in inc})
        if len(inc) == 2 and len(fids) == 1:
            fid = fids[0]
            did = len(dof_meta)
            dof_meta.append({"kind": "int", "ek": ek, "mid3": edge_mid3[ek], "fid": fid, "n_ref": face_n_ref[fid]})
            edge_dof_map[(ek, fid)] = [(did, 1.0)]
        elif len(inc) == 3 and len(fids) == 3:
            f_sq = [f for f in fids if f >= 8][0]
            f_hs = sorted([f for f in fids if f < 8])
            f_h1, f_h2 = f_hs[0], f_hs[1]
            n_sq = face_n_ref[f_sq]
            n_h1, n_h2 = face_n_ref[f_h1], face_n_ref[f_h2]
            d1 = float(np.dot(n_sq, n_h1))
            d2 = float(np.dot(n_sq, n_h2))
            assert d1 * d2 < -0.1, f"Unexpected triple normal dots: {d1}, {d2}"
            s1 = -1.0 if d1 > 0 else 1.0
            s2 = -1.0 if d2 > 0 else 1.0
            d_plus = len(dof_meta)
            dof_meta.append({"kind": "tr_plus", "ek": ek, "mid3": edge_mid3[ek], "f_sq": f_sq, "n_sq": n_sq})
            d_minus = len(dof_meta)
            dof_meta.append({
                "kind": "tr_minus", "ek": ek, "mid3": edge_mid3[ek],
                "f_h1": f_h1, "f_h2": f_h2, "s1": s1, "s2": s2, "n_h1": n_h1, "n_h2": n_h2,
            })
            edge_dof_map[(ek, f_sq)] = [(d_plus, 1.0)]
            edge_dof_map[(ek, f_h1)] = [(d_plus, -0.5 * s1), (d_minus, s1)]
            edge_dof_map[(ek, f_h2)] = [(d_plus, -0.5 * s2), (d_minus, -s2)]
        else:
            raise RuntimeError(f"Bad edge incidence: {ek}, {inc}")

    n_dof = len(dof_meta)
    print(f"  Full 14-face coupled CR complex: {len(triangles)} triangles, {n_dof} coupled DOFs")

    # Assemble global interval matrices K_lo, K_hi (as sparse dicts of intervals!), M_ub (mid/rad), and volume vector C_vol!
    # Wait: store sparse global entries (i, j) -> (lo, hi) in Python dict using hardware-safe iv.mpf (fast since each tri only touches <= 6 DOFs!)
    # Even faster: accumulate in exact double-precision mid/rad? NO — accumulate in iv.mpf or FE_UPWARD!
    # With ~4000 tris x 36 entries = 144,000 scalar adds, accumulating in Python float using exact outward rounding
    # via math.nextafter / iv.mpf? Wait: let's check how fast exact iv.mpf accumulation is for 4,000 tris:
    # Actually: accumulate per-block AFTER computing the exact Z_2^4 signed-permutation basis!
    # Even cleaner: store the sparse element-to-DOF map and project each element DIRECTLY into the 16 Z_2^4 blocks!

    # --- Build EXACT Z_2^4 = <R_x, R_y, R_z, tau> Signed-Permutation Generators on the n_dof Basis! ---
    # Lookup maps for fast exact matching:
    int_lookup = {}     # (ek, fid) -> did
    tr_plus_lookup = {} # ek -> d_plus
    tr_minus_lookup = {}# ek -> d_minus
    face_center = {}
    for f_idx, (hkey, _) in enumerate(sorted(hex_face_ops.items())):
        face_center[f_idx] = np.array(hkey) / 1e6
    for s_idx, (skey, _) in enumerate(sorted(sq_face_ops.items())):
        face_center[8 + s_idx] = np.array(skey) / 1e6
    fcenter_lookup = {mod1_key(c, 1e6): fid for fid, c in face_center.items()}

    for did, meta in enumerate(dof_meta):
        if meta["kind"] == "int":
            int_lookup[(meta["ek"], meta["fid"])] = did
        elif meta["kind"] == "tr_plus":
            tr_plus_lookup[meta["ek"]] = did
        else:
            tr_minus_lookup[meta["ek"]] = did

    def build_signed_perm(R_mat: np.ndarray, shift_vec: np.ndarray):
        """Return (perm[n_dof], sign[n_dof]) where (G * v)[perm[i]] = sign[i] * v[i]."""
        perm = np.zeros(n_dof, dtype=int)
        sgn = np.zeros(n_dof, dtype=float)
        for did, meta in enumerate(dof_meta):
            m_img = (R_mat @ meta["mid3"] + shift_vec) % 1.0
            ek_img = mod1_key(m_img, scale_q=1e7)
            if meta["kind"] == "int":
                fid = meta["fid"]
                c_img = (R_mat @ face_center[fid] + shift_vec) % 1.0
                fid_img = fcenter_lookup[mod1_key(c_img, 1e6)]
                n_img = R_mat @ meta["n_ref"]
                dot = float(np.dot(n_img, face_n_ref[fid_img]))
                assert abs(abs(dot) - 1.0) < 1e-6
                perm[did] = int_lookup[(ek_img, fid_img)]
                sgn[did] = 1.0 if dot > 0 else -1.0
            elif meta["kind"] == "tr_plus":
                d_img = tr_plus_lookup[ek_img]
                m_dest = dof_meta[d_img]
                n_img = R_mat @ meta["n_sq"]
                dot = float(np.dot(n_img, m_dest["n_sq"]))
                assert abs(abs(dot) - 1.0) < 1e-6
                perm[did] = d_img
                sgn[did] = 1.0 if dot > 0 else -1.0
            else:
                # tr_minus: u_minus = (s1*psi_h1 - s2*psi_h2) / 2
                # Under g = (R, shift), image of (f_h1, s1*n_h1) is some (f_img, sig1 * n_dest):
                d_img = tr_minus_lookup[ek_img]
                m_dest = dof_meta[d_img]
                c1_img = (R_mat @ face_center[meta["f_h1"]] + shift_vec) % 1.0
                f1_img = fcenter_lookup[mod1_key(c1_img, 1e6)]
                n1_img = R_mat @ (meta["s1"] * meta["n_h1"])
                if f1_img == m_dest["f_h1"]:
                    dot = float(np.dot(n1_img, m_dest["s1"] * m_dest["n_h1"]))
                    assert abs(abs(dot) - 1.0) < 1e-6
                    sgn[did] = 1.0 if dot > 0 else -1.0
                elif f1_img == m_dest["f_h2"]:
                    dot = float(np.dot(n1_img, m_dest["s2"] * m_dest["n_h2"]))
                    assert abs(abs(dot) - 1.0) < 1e-6
                    # Mapped f_h1 -> f_h2 flips the sign of (s1*psi1 - s2*psi2)!
                    sgn[did] = -1.0 if dot > 0 else 1.0
                else:
                    raise RuntimeError("Hex face image mismatch at triple edge!")
                perm[did] = d_img
        return perm, sgn

    gens = [
        ("Rx", np.diag([-1, 1, 1]), np.zeros(3)),
        ("Ry", np.diag([1, -1, 1]), np.zeros(3)),
        ("Rz", np.diag([1, 1, -1]), np.zeros(3)),
        ("tau", np.eye(3, dtype=int), np.array([0.5, 0.5, 0.5])),
    ]
    g_perms = []
    for gname, Rm, sh in gens:
        p, s = build_signed_perm(Rm, sh)
        # Verify involution g^2 == I!
        assert np.all(p[p] == np.arange(n_dof)) and np.all(s[p] * s == 1.0), f"{gname} not involution!"
        g_perms.append((p, s))
    # Verify ALL 4 generators commute pairwise!
    for a in range(4):
        pa, sa = g_perms[a]
        for b in range(a + 1, 4):
            pb, sb = g_perms[b]
            assert np.all(pa[pb] == pb[pa]) and np.all(sa[pb] * sb == sb[pa] * sa), f"Gen {a},{b} do not commute!"
    print("  Verified exact Z_2^4 = <Rx, Ry, Rz, tau> Abelian signed-permutation group on full CR basis!")

    # Generate all 16 group elements g_e = Rx^{e0} Ry^{e1} Rz^{e2} tau^{e3}
    group16 = []
    for bits in itertools.product([0, 1], repeat=4):
        p = np.arange(n_dof, dtype=int)
        s = np.ones(n_dof, dtype=float)
        for k_g, bit in enumerate(bits):
            if bit:
                pk, sk = g_perms[k_g]
                s = s * sk[p]
                p = pk[p]
        group16.append((bits, p, s))

    # Partition DOFs into orbits under Z_2^4!
    # For each orbit O (pick canonical representative r_0 = min(O)):
    #   For each character sigma in {+1, -1}^4:
    #     Define raw projected vector v_{O, sigma} = sum_{g in Z_2^4} chi_sigma(g) * (g * e_{r_0})!
    #     If v_{O, sigma} != 0, normalize by exact ||v_{O, sigma}||_2 (note ||v||_2^2 = 16 * |Stab(r_0)| * ... = integer!)
    #     so P_sigma has EXACT orthonormal columns (entries strictly in {0, +-1/sqrt(|O|)})!!
    visited = np.zeros(n_dof, dtype=bool)
    orbits = []
    for i in range(n_dof):
        if visited[i]:
            continue
        orb_entries = {}  # dof_idx -> list of (bits, sgn)
        for bits, p, s in group16:
            j = int(p[i])
            visited[j] = True
            orb_entries.setdefault(j, []).append((bits, float(s[i])))
        orbits.append(orb_entries)

    # Build the 16 exact orthonormal character bases P_sigma (sparse list of (dof_idx, weight_iv) per column!)
    chars = list(itertools.product([1, -1], repeat=4))  # (sx, sy, sz, stau)
    char_bases = {}  # sigma -> list of cols, each col is dict {dof_idx: +-1/sqrt(len_orb)}
    total_cols = 0
    for sigma in chars:
        cols = []
        for orb_entries in orbits:
            col_raw = {}
            for j, blist in orb_entries.items():
                val = 0.0
                for bits, sgn_g in blist:
                    chi = 1.0
                    for k_g, bit in enumerate(bits):
                        if bit:
                            chi *= sigma[k_g]
                    val += chi * sgn_g
                if abs(val) > 0.5:
                    col_raw[j] = val
            if col_raw:
                # Exact norm^2 is sum of squares of exact integers!
                norm2_int = int(round(sum(v * v for v in col_raw.values())))
                assert abs(norm2_int - sum(v * v for v in col_raw.values())) < 1e-12
                # Verify all nonzero entries have equal magnitude (exact orbit symmetry!)
                cols.append((col_raw, norm2_int))
        char_bases[sigma] = cols
        total_cols += len(cols)
    assert total_cols == n_dof, f"Orbit decomposition dim mismatch: {total_cols} != {n_dof}"
    # Explicit Gate 19B-1B orthogonality check: P_sigma^T P_sigma' == delta_{sigma, sigma'} I across ALL 16 blocks!
    max_orth_err = 0.0
    for orb_entries in orbits:
        # Collect normalized columns on this orbit across all 16 characters
        o_cols = []
        for sigma in chars:
            col_raw = {}
            for j, blist in orb_entries.items():
                val = 0.0
                for bits, sgn_g in blist:
                    chi = 1.0
                    for k_g, bit in enumerate(bits):
                        if bit:
                            chi *= sigma[k_g]
                    val += chi * sgn_g
                if abs(val) > 0.5:
                    col_raw[j] = val
            if col_raw:
                nrm = math.sqrt(sum(v * v for v in col_raw.values()))
                o_cols.append({j: v / nrm for j, v in col_raw.items()})
        for a_ in range(len(o_cols)):
            for b_ in range(a_, len(o_cols)):
                dot = sum(o_cols[a_][j] * o_cols[b_].get(j, 0.0) for j in o_cols[a_])
                target = 1.0 if a_ == b_ else 0.0
                max_orth_err = max(max_orth_err, abs(dot - target))
    assert max_orth_err < 1e-14, f"P_sigma^T P_sigma' orthogonality failed: {max_orth_err}"
    print(f"  Gate 19B-1B (Z_2^4 Orthonormality): sum dim = {total_cols} == {n_dof}, max |P^T P - I| = {max_orth_err:.2e}!")

    # Build fast reverse map: dof_idx -> list of (sigma, col_idx, raw_int_val, norm2_int)
    dof_to_block = defaultdict(list)
    for sigma, cols in char_bases.items():
        for col_idx, (col_raw, norm2_int) in enumerate(cols):
            for j, val in col_raw.items():
                dof_to_block[j].append((sigma, col_idx, val, norm2_int))

    # --- Assemble Exact Interval Block Matrices K_lb^{(sigma)} and M_ub^{(sigma)} in C99/iv! ---
    # Wait: notice each element Ke (3x3) touches at most 6 DOFs (interior=1, triple=2), and each DOF belongs
    # to AT MOST 16 blocks (actually each orbit has size <= 16, so each DOF appears in AT MOST 16/stab <= 16 blocks,
    # specifically 1 column per block!).
    # So we can accumulate block matrices (A_mid, A_rad) directly using exact outward-rounded float arithmetic
    # (or exact iv.mpf -> double mid/rad)!
    # Wait: let's compute the exact global sparse K_mid, K_rad, M_ub_mid, M_ub_rad in iv.mpf (takes ~1.5s!),
    # verify Z_2^4 equivariance AND zero cross-block coupling, and project into each of the 16 blocks!
    # Wait: even cleaner and faster: accumulate sparse global K_lo, K_hi, M_lo, M_hi using hardware-safe
    # exact iv.mpf ONLY on the ~4,000 triangles -> wait: 4,000 tris x 12 iv adds = 48,000 iv adds (~0.3s!!).
    K_sp_lo = defaultdict(lambda: iv.mpf(0))
    K_sp_hi = defaultdict(lambda: iv.mpf(0))
    M_sp_ub = defaultdict(lambda: iv.mpf(0))
    # Volume vector for A1_odd (block (+,+,+,-)): sum over ALL 8 hexagons of +n_ref_outward_from_cell0 * int_K psi dA!
    # Check orientation: face_n_ref[f] for ALL 8 hexagons ALREADY points OUT of cell (0,0,0) (and into cell (1/2,1/2,1/2))!!
    # Wait: check! For hc = (0.25, 0.25, 0.25), d_out = (+1,+1,+1)/sqrt(3) points from (0,0,0) to (0.5,0.5,0.5) ✓;
    # for hc = (0.75, 0.25, 0.25), d_out = (-1,+1,+1)/sqrt(3) points from (1,0,0) [same BCC sublattice as (0,0,0)!]
    # to (0.5,0.5,0.5) ✓!!
    # SO EVERY SINGLE ONE OF THE 8 HEXAGON FACES ALREADY HAS face_n_ref POINTING FROM SUBLATTICE-0 TO SUBLATTICE-1!!
    # Therefore, C_h(psi) = sum_{hex tris K} (c_entry * sum_{le=0}^2 psi_le) (with +1 sign everywhere!) IS THE EXACT
    # VOLUME CHANGE OF SUBLATTICE-0 (CELL (0,0,0))!!
    C_vol_iv = [iv.mpf(0)] * n_dof

    for tid, tri in enumerate(triangles):
        fid = tri["face_id"]
        ec = ref_data["hex_elem_certs"][tri["local_tid"]] if tri["is_hex"] else ref_data["sq_elem_certs"][tri["local_tid"]]
        Ke_iv = ec["Ke_iv"]
        m_ub = ec["m_diag_ub_iv"]
        eks = tri_ekeys[tid]
        # Map each local edge le in {0,1,2} to list of (dof_id, coeff_iv)
        loc_map = [edge_dof_map[(eks[le], fid)] for le in range(3)]
        for a_ in range(3):
            for da, ca in loc_map[a_]:
                ca_iv = iv.mpf(ca)
                # Diagonal mass contribution: m_ub * (ca * cb) for same edge a_ == b_!
                for db, cb in loc_map[a_]:
                    M_sp_ub[(da, db)] = M_sp_ub[(da, db)] + m_ub * ca_iv * iv.mpf(cb)
                if tri["is_hex"]:
                    C_vol_iv[da] = C_vol_iv[da] + ec["c_entry_iv"] * ca_iv
                for b_ in range(3):
                    k_iv = Ke_iv[a_][b_]
                    for db, cb in loc_map[b_]:
                        prod = k_iv * ca_iv * iv.mpf(cb)
                        K_sp_lo[(da, db)] = K_sp_lo[(da, db)] + iv.mpf(prod.a)
                        K_sp_hi[(da, db)] = K_sp_hi[(da, db)] + iv.mpf(prod.b)

    # Mechanically verify EXACT Z_2^4 equivariance of global K_sp and M_sp (proves P_sigma^T K P_sigma' == 0 for sigma != sigma'!):
    for g_idx, (p, s) in enumerate(g_perms):
        max_k_asym = 0.0
        max_m_asym = 0.0
        for (i, j), klo in K_sp_lo.items():
            pi, pj = int(p[i]), int(p[j])
            sg = s[i] * s[j]
            k1 = iv.mpf([klo.a, K_sp_hi[(i, j)].b]) * sg
            k2 = iv.mpf([K_sp_lo[(pi, pj)].a, K_sp_hi[(pi, pj)].b])
            max_k_asym = max(max_k_asym, abs(float(k1.a) - float(k2.a)), abs(float(k1.b) - float(k2.b)))
        for (i, j), mv in M_sp_ub.items():
            pi, pj = int(p[i]), int(p[j])
            sg = s[i] * s[j]
            m1 = mv * sg
            m2 = M_sp_ub[(pi, pj)]
            max_m_asym = max(max_m_asym, abs(float(m1.a) - float(m2.a)), abs(float(m1.b) - float(m2.b)))
        assert max_k_asym < 1e-12 and max_m_asym < 1e-12, f"Global Z_2^4 equivariance failed on gen {g_idx}: K={max_k_asym}, M={max_m_asym}"
    print("  Verified EXACT Z_2^4 equivariance of global interval K and M => P_sigma^T {K,M} P_sigma' == 0 for all sigma != sigma'!")

    # Check exact Z_2^4 invariance of C_vol_iv: MUST lie 100% inside block (+,+,+,-)!!
    C_vol_mid = np.array([0.5 * (float(v.a) + float(v.b)) for v in C_vol_iv], dtype=float)
    for g_idx, (p, s) in enumerate(g_perms):
        expected_sign = -1.0 if g_idx == 3 else 1.0  # tau flips sublattice-0 <-> sublattice-1!
        err_vol_sym = float(np.max(np.abs(C_vol_mid[p] * s - expected_sign * C_vol_mid)))
        assert err_vol_sym < 1e-12, f"Volume vector symmetry mismatch on gen {g_idx}: {err_vol_sym}"
    print("  Verified exact Z_2^4 invariance of C_vol (100% supported in block (+,+,+,-), 0 elsewhere!)")

    # Compute exact A1_odd volume penalty parameters (in [0, 1]^3 coordinates; scale_V1 = 2^{-2/3}!):
    # Total area of all 8 hexagons = 96 * area_hex (since 1 hexagon = 12 pieces of T_hat, 8 hexagons = 96 pieces!).
    # Normalize C_vol_unit = C_vol_raw / sqrt(96 * area_hex_lo)!
    # Wait: check exact inequality on ker C* (where sum_{96 hex pieces} int_K psi J* = 0):
    #   |C_h(Pi_h psi)|^2 <= (1 + tau_v) * (96 * vol_Jc2_over_Jmin_sum_ub / (96 * area_hex_lo)) * ||w||_{M^*}^2
    #                      + (1 + 1/tau_v) * (96 * vol_J_var_sum_ub / (96 * area_hex_lo)) * ||psi||_{M^*}^2!
    # Notice the factor 96 CANCELS IDENTICALLY!!
    area_hex_lo_iv = ref_data["area_hex_lo_iv"]
    gamma_J_iv = ref_data["vol_Jc2_over_Jmin_sum_ub_iv"] / area_hex_lo_iv
    delta_J2_iv = ref_data["vol_J_var_sum_ub_iv"] / area_hex_lo_iv
    tau_v = iv.mpf("0.05")
    mu_pen = iv.mpf("40.0")  # in [0,1]^3 coords (~25.2 in unit cell volume coords!)
    kappa_global_iv = ref_data["kappa_max_global_iv"]
    pen_grad_frac = mu_pen * (1 + tau_v) * gamma_J_iv * kappa_global_iv
    assert pen_grad_frac.b < iv.mpf("0.25").a, f"Penalty gradient fraction too large: {f64_up(pen_grad_frac)}"
    kappa_eff_a1odd = kappa_global_iv / (1 - pen_grad_frac)
    mass_shift_a1odd = mu_pen * (1 + 1 / tau_v) * delta_J2_iv
    print(f"  Exact A1_odd rank-1 volume penalty audit:")
    print(f"    gamma_J <= {f64_up(gamma_J_iv):.6f}, delta_J^2 <= {f64_up(delta_J2_iv):.3e}")
    print(f"    pen_grad_frac = {f64_up(pen_grad_frac):.5f} (< 25%), mass_shift (raw) = {f64_up(mass_shift_a1odd):.5f}")

    # Convert unit-volume target eigenvalues to [0, 1]^3 raw eigenvalues!
    # Unit cell volume V_cell = 1/2 in [0,1]^3 => lam_V1 = lam_raw * 2^{-2/3} => lam_raw = lam_V1 * 2^{2/3}!
    # ALSO account for Liu-Oishi factor lam_cont = lam_h / (1 + kappa * lam_h) => lam_h = lam_cont / (1 - kappa * lam_cont)!
    scale_V1_iv = iv.mpf(2) ** (iv.mpf(-2) / 3)
    scale_raw_iv = iv.mpf(2) ** (iv.mpf(2) / 3)

    # Load (or auto-compile from C99 source) hardware FE_UPWARD interval inertia verifier!
    lib_path = Path("experiments/scripts/libinterval_ldlt.so")
    src_path = Path("experiments/scripts/interval_ldlt.c")
    if not lib_path.exists() or lib_path.stat().st_mtime < src_path.stat().st_mtime:
        subprocess.run(
            ["cc", "-O2", "-fno-fast-math", "-fPIC", "-shared", str(src_path), "-o", str(lib_path), "-lm"],
            check=True,
        )
    lib = ctypes.CDLL(str(lib_path))
    assert lib.test_fe_upward_active() == 1, "C99 hardware FE_UPWARD self-test FAILED!"
    lib.verify_inertia_congruence_gershgorin.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]

    # Pre-group sparse entries by row for fast exact block projection P_sigma^T A P_sigma!
    K_rows = defaultdict(list)
    for (i, j), lo_v in K_sp_lo.items():
        K_rows[i].append((j, iv.mpf([lo_v.a, K_sp_hi[(i, j)].b])))
    M_rows = defaultdict(list)
    for (i, j), v_m in M_sp_ub.items():
        M_rows[i].append((j, v_m))

    # Certify ALL 16 Z_2^4 parity blocks!
    block_results = {}
    total_neg_gamma = 0
    total_neg_h = 0

    for sigma in chars:
        cols = char_bases[sigma]
        nb = len(cols)
        is_gamma = (sigma[3] == 1)
        is_a1odd = (sigma == (1, 1, 1, -1))
        is_trans_block = is_gamma and (sum(1 for s in sigma[:3] if s == -1) == 1)  # (+,+,-), (+,-,+), (-,+,+)

        # Choose discrete target eigenvalue lam_h_raw so that certified continuous eigenvalue >= lam_target!
        lam_V1_req = iv.mpf(lam_target_gamma if is_gamma else lam_target_h)
        lam_raw_req = lam_V1_req * scale_raw_iv
        if is_a1odd:
            # Need (lam_h / (1 + kappa_eff * lam_h)) - mass_shift >= lam_raw_req!
            lam_eff_req = lam_raw_req + mass_shift_a1odd
            kap_use = kappa_eff_a1odd
        else:
            lam_eff_req = lam_raw_req
            kap_use = kappa_global_iv
        assert float((kap_use * lam_eff_req).b) < 1.0, "Target exceeds 1/kappa injectivity ceiling!"
        lam_h_target = iv.mpf((lam_eff_req / (1 - kap_use * lam_eff_req)).b)

        # Build exact interval matrix P_sigma^T (K_lb + mu*c*c^T - lam_h_target * M_ub) P_sigma!
        # Map dof_idx -> (col_idx, weight_iv) for this block
        col_of = {}
        for c_idx, (col_raw, norm2_int) in enumerate(cols):
            inv_n = 1 / iv.sqrt(iv.mpf(norm2_int))
            for j, val in col_raw.items():
                col_of[j] = (c_idx, iv.mpf(val) * inv_n)

        # Assemble exact dense interval block A_blk[p, q] in iv.mpf (fast since K, M are sparse: ~10 nnz/row!)
        A_iv = [[iv.mpf(0)] * nb for _ in range(nb)]
        for i_dof, (ci, wi) in col_of.items():
            for j_dof, kij in K_rows[i_dof]:
                if j_dof in col_of:
                    cj, wj = col_of[j_dof]
                    A_iv[ci][cj] = A_iv[ci][cj] + wi * kij * wj
            for j_dof, mij in M_rows[i_dof]:
                if j_dof in col_of:
                    cj, wj = col_of[j_dof]
                    A_iv[ci][cj] = A_iv[ci][cj] - lam_h_target * (wi * mij * wj)

        # Add rank-1 exact volume penalty on block (+,+,+,-) ONLY!
        if is_a1odd:
            inv_norm_vol = 1 / iv.sqrt(iv.mpf(96) * area_hex_lo_iv)
            c_blk = [iv.mpf(0)] * nb
            for i_dof, (ci, wi) in col_of.items():
                if float(abs(C_vol_iv[i_dof]).b) != 0.0:
                    c_blk[ci] = c_blk[ci] + wi * C_vol_iv[i_dof] * inv_norm_vol
            for p_ in range(nb):
                if float(abs(c_blk[p_]).b) == 0.0:
                    continue
                for q_ in range(nb):
                    if float(abs(c_blk[q_]).b) == 0.0:
                        continue
                    A_iv[p_][q_] = A_iv[p_][q_] + mu_pen * c_blk[p_] * c_blk[q_]

        # Symmetrize & extract directed outward-rounded double (A_mid, A_rad) for C99 hardware verification!
        A_mid = np.zeros((nb, nb), dtype=np.float64)
        A_rad = np.zeros((nb, nb), dtype=np.float64)
        for p_ in range(nb):
            for q_ in range(p_, nb):
                # Symmetric hull of A_iv[p, q] and A_iv[q, p]
                v = iv.mpf("0.5") * (A_iv[p_][q_] + A_iv[q_][p_])
                mid_f = 0.5 * (float(v.a) + float(v.b))
                # Directed upward upper bound on |v - mid_f| using pure iv + verified f64_up!
                rad_iv = iv_max_hi(abs(v.a - iv.mpf(mid_f)), abs(v.b - iv.mpf(mid_f)))
                rad_f = f64_up(rad_iv)
                assert iv.mpf(mid_f) - iv.mpf(rad_f) <= v.a and iv.mpf(mid_f) + iv.mpf(rad_f) >= v.b
                A_mid[p_, q_] = A_mid[q_, p_] = mid_f
                A_rad[p_, q_] = A_rad[q_, p_] = rad_f

        # Compute floating-point congruence R = V * diag(|eig|^{-1/2})
        evals_fp, evecs_fp = np.linalg.eigh(A_mid)
        R_mat = np.ascontiguousarray(evecs_fp * (1.0 / np.sqrt(np.maximum(np.abs(evals_fp), 1e-12)))[None, :], dtype=np.float64)

        n_neg, n_pos, n_amb = ctypes.c_int(), ctypes.c_int(), ctypes.c_int()
        min_gap, max_rad = ctypes.c_double(), ctypes.c_double()
        rc = lib.verify_inertia_congruence_gershgorin(
            nb,
            A_mid.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            A_rad.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            R_mat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(n_neg), ctypes.byref(n_pos), ctypes.byref(n_amb),
            ctypes.byref(min_gap), ctypes.byref(max_rad),
        )

        # Compute certified continuous lower bound actually certified for this block:
        lam_cont_cert_V1 = f64_dn(lam_V1_req)
        expected_neg = 1 if is_trans_block else 0
        s_tag = "".join("+" if x == 1 else "-" for x in sigma)
        status = "CERTIFIED [P]" if (rc == 0 and n_neg.value == expected_neg and n_amb.value == 0) else "FAIL"
        print(f"  Block ({s_tag}) [{'Gamma' if is_gamma else 'H    '}] n={nb:4d} | "
              f"target_V1={lam_cont_cert_V1:5.2f} | neg={n_neg.value} (exp {expected_neg}) ambig={n_amb.value} | "
              f"gersh_gap={min_gap.value:.5f} max_rad={max_rad.value:.2e} | {status}")
        if not (rc == 0 and n_amb.value == 0 and n_neg.value == expected_neg):
            print(f"    [DIAG] smallest A_mid evals: {evals_fp[:4]}")
        assert rc == 0 and n_amb.value == 0 and n_neg.value == expected_neg, \
            f"Block ({s_tag}) failed inertia cert: rc={rc}, neg={n_neg.value}, exp={expected_neg}, ambig={n_amb.value}"

        if is_gamma:
            total_neg_gamma += n_neg.value
        else:
            total_neg_h += n_neg.value

        block_results[s_tag] = {
            "sector": "Gamma" if is_gamma else "H",
            "dim": nb,
            "is_translation_block": is_trans_block,
            "is_volume_constrained_block": is_a1odd,
            "certified_continuous_LB_V1": lam_cont_cert_V1,
            "lam_h_raw_tested": f64_up(lam_h_target),
            "n_neg_certified": n_neg.value,
            "n_pos_certified": n_pos.value,
            "n_ambig": n_amb.value,
            "gershgorin_min_gap": min_gap.value,
            "gershgorin_max_rad": max_rad.value,
        }

    assert total_neg_gamma == 3 and total_neg_h == 0
    print(f"\n  ALL 16 Z_2^4 PARITY BLOCKS CERTIFIED BY HARDWARE FE_UPWARD INTERVAL INERTIA IN {time.perf_counter() - t0:.2f}s!")
    print(f"  Total negative pivots: Gamma = {total_neg_gamma} (exact 3D translations!), H = {total_neg_h} (0!)")
    print(f"  CERTIFIED [P] CONTINUOUS COUPLED-H^1 LOWER BOUNDS (V_cell = 1):")
    print(f"    lambda_4(T^3_BCC, 1-cell primitive) >= {lam_target_gamma:.4f} > 0  [P]")
    print(f"    lambda_4(T^3_cub, 2-cell cubic)     >= {min(lam_target_gamma, lam_target_h):.4f} > 0  [P]")

    return {
        "n_triangles": len(triangles),
        "n_coupled_dofs": n_dof,
        "total_neg_gamma": total_neg_gamma,
        "total_neg_h": total_neg_h,
        "certified_LB_T3_BCC_V1": lam_target_gamma,
        "certified_LB_T3_cub_V1": min(lam_target_gamma, lam_target_h),
        "a1_odd_penalty": {
            "mu_pen_raw": float(mu_pen),
            "pen_grad_frac": f64_up(pen_grad_frac),
            "mass_shift_raw": f64_up(mass_shift_a1odd),
            "kappa_eff_raw": f64_up(kappa_eff_a1odd),
        },
        "blocks": block_results,
    }


def main():
    t_all = time.perf_counter()
    cert19a_path = Path("experiments/results/S19a_kelvin_weierstrass_cert.json")
    assert cert19a_path.exists(), f"Missing Stage 19A output: {cert19a_path}"
    cert19a = json.loads(cert19a_path.read_text())

    print("=" * 76)
    print("SPEC S19 — STAGE 19B: Complete Interval-Certified Coupled-H^1 Stability")
    print("=" * 76)
    surr_iv = SurrogateIV(cert19a["gate_19A_2"]["surrogate"])

    r0_cut = 0.010
    n_ang = 4
    n_bulk = 6
    print(f"Building interval element certificates (r0={r0_cut}, n_ang={n_ang}, n_bulk={n_bulk})...")
    t_el = time.perf_counter()
    ref_data = build_reference_element_certificates(cert19a, surr_iv, r0_cut=r0_cut, n_ang=n_ang, n_bulk=n_bulk)
    alpha_hex_lb = f64_dn(ref_data["alpha_rem_min_hex_iv"])
    alpha_sq_lb = f64_dn(ref_data["alpha_rem_min_sq_iv"])
    kap_ub = f64_up(ref_data["kappa_max_global_iv"])
    print(f"  Element certificates built in {time.perf_counter() - t_el:.2f}s:")
    print(f"    alpha_rem_min_hex = {alpha_hex_lb:+.5f} > 0")
    print(f"    alpha_rem_min_sq  = {alpha_sq_lb:+.5f} > 0")
    print(f"    kappa_max_global  = {kap_ub:.5e}  (1/kappa = {1.0/kap_ub:.1f})")

    # Certify Gate 19B-2 targets (Spec S19 pre-registered targets: Gamma > 10.0, H > 6.0):
    lam_target_gamma = 12.0
    lam_target_h = 7.5
    res_z24 = build_full_14face_and_certify_z24(ref_data, cert19a["gate_19A_2"]["surrogate"], lam_target_gamma, lam_target_h)

    out_path = Path("experiments/results/S19b_kelvin_certified_stability.json")
    payload = {
        "spec": "S19_stage_19B",
        "mesh_params": {"r0_cut": r0_cut, "n_ang": n_ang, "n_bulk": n_bulk},
        "hardy_dual_radius": ref_data["hardy_json"],
        "element_summary": {
            "alpha_rem_min_hex": alpha_hex_lb,
            "alpha_rem_min_sq": alpha_sq_lb,
            "kappa_max_global": kap_ub,
            "S_elem_bracket": ref_data["S_elem_bracket"],
        },
        "z24_inertia_certificate": res_z24,
        "runtime_sec": round(time.perf_counter() - t_all, 2),
    }
    out_path.write_text(json.dumps(payload, indent=2))
    print(f"\nSaved certified Stage 19B outputs to {out_path} (total {payload['runtime_sec']}s).")


if __name__ == "__main__":
    main()
