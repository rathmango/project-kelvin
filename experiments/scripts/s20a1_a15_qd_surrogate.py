#!/usr/bin/env python3
"""
Spec S20 — Gate 20A-1 (64-Digit Quad-Double Extended-Jet A15 Surrogate Constructor):

Constructs an ultra-high-precision, O_h-symmetric Cartesian-graph surrogate for
equal-volume curved Weaire-Phelan (A15) on T^3 = (R/2Z)^3 in 64-digit quad-double
arithmetic (C99 libs20a1_qd.so + mpmath dps=65), locking ALL 6 corners (v10, v11, v12
on F1; v20, v21, v22 on F2) algebraically through order nu_max = 7.65 (including ALL
exact nonlinear interior/boundary particular solutions, exact resonant Mellin logs
r^nu (ln r)^p, exact implicit SO(3) tangent-cone reparameterization, and exact degree
k_Herm = 7 multi-corner Hermite vanishing of the smooth remainder!).

Target (floating-point diagnostics of the surrogate; NOT an interval-certified bound):
  - H^2_{0.75}(cyl) residual norm (r0 = 0.14, gamma = 2.75) <= 1e-20, all holdout L^inf residuals
    <= 1e-20, |V(Z12) - 1| <= 1e-24.
  - 25+ digit normalized area S_cell and pressure jump Delta_p.

Measured outcome of the default ladder (deg 28 / 34 / 40, nu_max = 7.65, k_herm = 7; see the output JSON):
  every degree converges to its least-squares minimum, but the residual is approximation-limited with an
  algebraic rate (H2_cyl ~ deg^-9.5, L^inf ~ deg^-11..-13): H2_cyl = 1.5e-9 / 2.4e-10 / 5.1e-11 and
  max L^inf = 1.2e-10 / 1.4e-11 / 1.7e-12. The 1e-20 residual targets are therefore NOT met (only the
  |V(Z12) - 1| <= 1e-24 target is), and S_cell / Delta_p are stable to ~1e-15 / ~1e-13 between deg 34 and 40.

Solver (see solve_qd_vp): nested variable projection (inner bulk-only Gauss-Newton at fixed jet, outer
Levenberg-Marquardt on the 26 jet scalars from one Householder QR reduction), with
  (1) edge samples tied to the CURRENT K4 vertices (frozen samples at t ~ 1e-8 from a vertex make the
      angle residuals only Hoelder-continuous in the vertex displacement and stall any Newton-type step),
  (2) the exact derivative of the DISCRETE volume functional (adjoint through the transfinite grid), and
  (3) a volume-target shift that cancels the quadrature error of the discrete volume rule against an
      accurate n = 240 / 320, smoothstep-p = 5 rule (converged to ~1e-27).
"""

from __future__ import annotations

import argparse
import ctypes
import json
import math
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.linalg import qr as scipy_qr

import s20a1_a15_locked_jet_surrogate as old_s20a1

mp.mp.dps = 65

ROOT = Path(__file__).resolve().parents[2]
SCRIPT_DIR = Path(__file__).resolve().parent
C_SRC = SCRIPT_DIR / "s20a1_qd_core.c"
SO_PATH = SCRIPT_DIR / "libs20a1_qd.so"
OLD_SURR_JSON = ROOT / "experiments" / "results" / "S20a1_locked_jet_surrogate.json"
OUT_JSON = ROOT / "experiments" / "results" / "S20a1_qd_surrogate.json"

SECTORS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
S_IDX = {f: i for i, f in enumerate(SECTORS)}

TH0_MP = mp.acos(mp.mpf(-1) / 3)
NU2_MP = mp.pi / TH0_MP

# Exact 65-digit canonical frames for F1 and F2
IS5 = mp.mpf(1) / mp.sqrt(5)
E1_U = [-2 * IS5, mp.mpf(0), IS5]
E1_V = [mp.mpf(0), mp.mpf(1), mp.mpf(0)]
N1_0 = [IS5, mp.mpf(0), 2 * IS5]

IS2 = mp.mpf(1) / mp.sqrt(2)
IS3 = mp.mpf(1) / mp.sqrt(3)
IS6 = mp.mpf(1) / mp.sqrt(6)
O2 = [mp.mpf("0.5"), mp.mpf("0.5"), mp.mpf("0.5")]
E2_U = [-IS2, mp.mpf(0), IS2]
E2_V = [-IS3, -IS3, -IS3]
N2_0 = [-IS6, 2 * IS6, -IS6]


# =============================================================================
# 64-Digit mpmath <-> qd4 (4 IEEE-754 double limbs) Exact Conversion
# =============================================================================

def mp_to_qd4(x) -> tuple[float, float, float, float]:
    r = mp.mpf(x)
    d0 = float(r); r -= mp.mpf(d0)
    d1 = float(r); r -= mp.mpf(d1)
    d2 = float(r); r -= mp.mpf(d2)
    d3 = float(r)
    return (d0, d1, d2, d3)


def qd4_to_mp(d) -> mp.mpf:
    return mp.mpf(float(d[0])) + mp.mpf(float(d[1])) + mp.mpf(float(d[2])) + mp.mpf(float(d[3]))


def mp_list_to_qd4_arr(vals) -> np.ndarray:
    arr = np.empty((len(vals), 4), dtype=np.float64)
    for i, v in enumerate(vals):
        arr[i] = mp_to_qd4(v)
    return np.ascontiguousarray(arr)


def qd4_arr_to_mp_list(arr: np.ndarray) -> list[mp.mpf]:
    return [qd4_to_mp(arr[i]) for i in range(arr.shape[0])]


def mp_vec_dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def proj_F1_mp(X):
    return mp_vec_dot(X, E1_U), mp_vec_dot(X, E1_V), mp_vec_dot(X, N1_0)


def proj_F2_mp(X):
    D = [X[0] - O2[0], X[1] - O2[1], X[2] - O2[2]]
    return mp_vec_dot(D, E2_U), mp_vec_dot(D, E2_V), mp_vec_dot(D, N2_0)


def apply_c3_mp(X):
    """Right-multiplication X @ C3_MAT = C3_MAT^T @ X = [X[2], X[0], X[1]]."""
    return [X[2], X[0], X[1]]


def apply_c3T_mp(X):
    """Right-multiplication X @ C3_MAT.T = C3_MAT @ X = [X[1], X[2], X[0]]."""
    return [X[1], X[2], X[0]]


def t2d_idx(a: int, b: int) -> int:
    s = a + b
    return (s * (s + 1)) // 2 + b


def t2d_len(K: int) -> int:
    return ((K + 1) * (K + 2)) // 2


# =============================================================================
# Build / Load C99 Quad-Double Shared Library
# =============================================================================

def load_qd_lib() -> ctypes.CDLL:
    deps = [C_SRC, SCRIPT_DIR / "qd_core.h", SCRIPT_DIR / "k4_series_qd.h"]
    need_build = (not SO_PATH.exists()) or any(p.stat().st_mtime > SO_PATH.stat().st_mtime for p in deps)
    if need_build:
        cmd = [
            "clang", "-O3", "-ffp-contract=off", "-march=native",
            "-Wall", "-Wextra", "-shared", "-fPIC",
            str(C_SRC), "-lpthread", "-lm", "-o", str(SO_PATH),
        ]
        subprocess.run(cmd, check=True)

    lib = ctypes.CDLL(str(SO_PATH))
    c_dp = ctypes.POINTER(ctypes.c_double)
    c_ip = ctypes.POINTER(ctypes.c_int)
    c_vp = ctypes.c_void_p

    lib.a15_ctx_create.argtypes = [ctypes.c_double, ctypes.c_int]
    lib.a15_ctx_create.restype = c_vp

    lib.a15_ctx_destroy.argtypes = [c_vp]
    lib.a15_ctx_destroy.restype = None

    lib.a15_ctx_clone_series.argtypes = [c_vp, c_vp]
    lib.a15_ctx_clone_series.restype = None

    lib.a15_ctx_set_hom_basis.argtypes = [c_vp, ctypes.c_int, ctypes.c_int, c_ip, c_ip, c_dp]
    lib.a15_ctx_set_hom_basis.restype = None

    lib.a15_ctx_update_jet.argtypes = [c_vp, c_dp, ctypes.c_int, ctypes.c_int]
    lib.a15_ctx_update_jet.restype = None

    lib.a15_ctx_get_corner_info.argtypes = [c_vp, ctypes.c_int, ctypes.c_int, c_dp]
    lib.a15_ctx_get_corner_info.restype = None

    lib.a15_eval_corners_batch.argtypes = [c_vp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                           ctypes.c_int, c_dp, c_dp, c_dp, ctypes.c_int]
    lib.a15_eval_corners_batch.restype = None

    lib.a15_eval_cheb_batch.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, c_ip, c_ip,
                                        ctypes.c_double, ctypes.c_double, ctypes.c_double,
                                        ctypes.c_int, c_dp, c_dp, c_dp, c_dp, ctypes.c_int]
    lib.a15_eval_cheb_batch.restype = None

    lib.a15_qd_qr_ls.argtypes = [ctypes.c_int, ctypes.c_int, c_dp, c_dp, c_dp, ctypes.c_double, ctypes.c_int]
    lib.a15_qd_qr_ls.restype = None

    lib.a15_qd_qr_reduce.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, c_dp, c_dp,
                                     c_dp, c_dp, c_dp, c_dp, c_dp, ctypes.c_int]
    lib.a15_qd_qr_reduce.restype = None

    lib.a15_qd_lu_solve_multi.argtypes = [ctypes.c_int, ctypes.c_int, c_dp, c_dp, c_dp]
    lib.a15_qd_lu_solve_multi.restype = None

    lib.a15_qd_matmul.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, c_dp, c_dp, c_dp, ctypes.c_int]
    lib.a15_qd_matmul.restype = None

    lib.a15_eval_pde_t2d2_from_h_t2d4.argtypes = [ctypes.c_int, c_dp, c_dp, c_dp]
    lib.a15_eval_pde_t2d2_from_h_t2d4.restype = None

    lib.a15_qd_add_arr.argtypes = [ctypes.c_size_t, c_dp, c_dp, c_dp]
    lib.a15_qd_add_arr.restype = None
    lib.a15_qd_sub_arr.argtypes = [ctypes.c_size_t, c_dp, c_dp, c_dp]
    lib.a15_qd_sub_arr.restype = None
    lib.a15_qd_row_lincomb.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, c_dp, c_dp, c_dp]
    lib.a15_qd_row_lincomb.restype = None

    lib.a15_eval_pde_from_h_t2d2.argtypes = [ctypes.c_int, c_dp, c_dp, c_dp]
    lib.a15_eval_pde_from_h_t2d2.restype = None
    lib.a15_qd_transfinite_grid.argtypes = [ctypes.c_int, c_dp, c_dp, c_dp, c_dp, c_dp, c_dp, c_dp, c_dp, c_dp, c_dp, c_dp]
    lib.a15_qd_transfinite_grid.restype = None
    lib.a15_qd_vol_sum.argtypes = [ctypes.c_int, c_dp, c_dp, c_dp, c_dp, c_dp]
    lib.a15_qd_vol_sum.restype = None
    return lib


def dp_ptr(arr: np.ndarray | None):
    if arr is None:
        return ctypes.POINTER(ctypes.c_double)()
    return arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


def ip_ptr(arr: np.ndarray):
    return arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int))


# =============================================================================
# Exact 65-Digit Symmetry-Invariant Homogeneous Mellin Bases (24k, 16i, 6d)
# =============================================================================

def compute_exact_homogeneous_bases(nu_max: float) -> dict:
    """
    Compute exact 65-digit orthonormal symmetry-invariant homogeneous Mellin basis
    vectors in ker(M(nu)) for all roots nu in (1.5, nu_max] for orbits 24k, 16i, 6d.
    Verifies ||M(nu) v|| < 1e-55 and ||(G - I) v|| < 1e-55!
    Note: The leading nu2 & nu3 vectors are aligned with the exact canonical conventions
    of s20a1 (B_unit, A3_hom_24k/B3_hom_24k, A3_hom_16i/B3_hom_16i) so jet10 warm-start
    transfers directly without any sign or scale ambiguity!
    """
    inv_s3 = mp.mpf(1) / mp.sqrt(3)
    rays = [
        [inv_s3, inv_s3, inv_s3], [inv_s3, -inv_s3, -inv_s3],
        [-inv_s3, -inv_s3, inv_s3], [-inv_s3, inv_s3, -inv_s3],
    ]
    c_half, s_half = inv_s3, mp.sqrt(mp.mpf(2) / 3)
    dot = mp_vec_dot
    cross = lambda a, b: [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
    unit = lambda a: [x / mp.sqrt(dot(a, a)) for x in a]
    sigma, ray_inc = {}, {k: [] for k in range(4)}
    for f in SECTORS:
        i, j = f
        b = unit([rays[i][m] + rays[j][m] for m in range(3)])
        w = unit([rays[j][m] - rays[i][m] for m in range(3)])
        n = unit(cross(b, w))
        for k, tk in [
            (i, [s_half * b[m] + c_half * w[m] for m in range(3)]),
            (j, [s_half * b[m] - c_half * w[m] for m in range(3)]),
        ]:
            sigma[(f, k)] = 1 if dot(cross(rays[k], tk), n) > 0 else -1
        ray_inc[i].append(f); ray_inc[j].append(f)

    def build_M(nu):
        c, s = mp.cos(nu * TH0_MP / 2), mp.sin(nu * TH0_MP / 2)
        M = mp.matrix(12, 12)
        row = 0
        for k in range(4):
            inc = ray_inc[k]
            for f in inc:
                idx, sig, sgn = S_IDX[f], sigma[(f, k)], (-1 if k == f[0] else 1)
                M[row, idx] = sig * c; M[row, 6 + idx] = sig * sgn * s
            def dr(f):
                idx, sig, sgn = S_IDX[f], sigma[(f, k)], (-1 if k == f[0] else 1)
                v = [mp.mpf(0)] * 12; v[idx] = sig * s; v[6 + idx] = -sig * sgn * c
                return v
            v0, v1, v2 = dr(inc[0]), dr(inc[1]), dr(inc[2])
            for j in range(12):
                M[row + 1, j] = v0[j] - v1[j]; M[row + 2, j] = v1[j] - v2[j]
            row += 3
        return M

    def sym_mat(perm, improper):
        det_g = mp.mpf(-1 if improper else 1)
        G = mp.matrix(12, 12)
        for f in SECTORS:
            pi, pj = perm[f[0]], perm[f[1]]
            fp, sw = ((pi, pj), mp.mpf(1)) if pi < pj else ((pj, pi), mp.mpf(-1))
            sn = det_g * sw
            idx, idxp = S_IDX[f], S_IDX[fp]
            G[idxp, idx] = sn
            G[6 + idxp, 6 + idx] = det_g
        return G

    G_24k = [sym_mat([0, 1, 3, 2], True)]
    G_16i = [sym_mat([0, 2, 3, 1], False)]
    G_6d = [
        sym_mat([0, 1, 3, 2], True),
        sym_mat([1, 0, 2, 3], True),
        sym_mat([2, 3, 1, 0], True),
    ]

    # Canonical leading modes matching s20a1 jet10 exact scaling:
    B_unit_12 = [mp.mpf(0)] * 6 + [mp.mpf(x) for x in [0, -1, 1, 1, -1, 0]]
    s2, s6, s3 = mp.sqrt(2), mp.sqrt(6), mp.sqrt(3)
    v3_24k = [mp.mpf(0), mp.mpf("-0.25"), mp.mpf("0.25"), mp.mpf("-0.25"), mp.mpf("0.25"), mp.mpf("0.5"),
              mp.mpf(0), -1/(2*s2), 1/(2*s2), -1/(2*s2), 1/(2*s2), mp.mpf(0)]
    v3_16i = [-1/s6, -1/s6, -1/s6, mp.mpf(0), mp.mpf(0), mp.mpf(0),
              1/(2*s3), 1/(2*s3), 1/(2*s3), -1/(2*s3), -1/(2*s3), -1/(2*s3)]

    all_roots = [
        ((0, 1), NU2_MP),
        ((-1, 2), 2 * NU2_MP - 1),
        ((0, 2), 2 * NU2_MP),
        ((1, 2), 2 * NU2_MP + 1),
        ((0, 3), 3 * NU2_MP),
        ((-1, 4), 4 * NU2_MP - 1),
        ((0, 4), 4 * NU2_MP),
        ((1, 4), 4 * NU2_MP + 1),
        ((0, 5), 5 * NU2_MP),
    ]

    out = {0: [], 1: [], 2: []}  # 0=24k, 1=16i, 2=6d -> list of (na, nb, vec12_mp)
    sym_sets = {0: G_24k, 1: G_16i, 2: G_6d}

    for (na, nb), nu_v in all_roots:
        if float(nu_v) > nu_max + 1e-6:
            continue
        M = build_M(nu_v)
        # Stack [M; G_1 - I; ...] and find exact 65-digit nullspace via mp.svd_r!
        for oid in (0, 1, 2):
            if (na, nb) == (0, 1):
                if oid in (0, 2):
                    vec = B_unit_12
                    assert mp.norm(M * mp.matrix(vec)) < mp.mpf("1e-55")
                    out[oid].append((na, nb, vec))
                continue
            if (na, nb) == (-1, 2):
                if oid == 0:
                    assert mp.norm(M * mp.matrix(v3_24k)) < mp.mpf("1e-55")
                    out[oid].append((na, nb, v3_24k))
                elif oid == 1:
                    assert mp.norm(M * mp.matrix(v3_16i)) < mp.mpf("1e-55")
                    out[oid].append((na, nb, v3_16i))
                continue
            Gs = sym_sets[oid]
            rows = 12 * (1 + len(Gs))
            A = mp.matrix(rows, 12)
            for i in range(12):
                for j in range(12):
                    A[i, j] = M[i, j]
            for gi, G in enumerate(Gs):
                off = 12 * (gi + 1)
                for i in range(12):
                    for j in range(12):
                        A[off + i, j] = G[i, j] - (mp.mpf(1) if i == j else mp.mpf(0))
            _, S_m, V_m = mp.svd_r(A)
            for k in range(12):
                if abs(S_m[k]) < mp.mpf("1e-30"):
                    vec = [V_m[k, j] for j in range(12)]
                    # Double check exact nullity!
                    assert mp.norm(M * mp.matrix(vec)) < mp.mpf("1e-50")
                    for G in Gs:
                        assert mp.norm((G - mp.eye(12)) * mp.matrix(vec)) < mp.mpf("1e-50")
                    out[oid].append((na, nb, vec))
    return out


# =============================================================================
# High-Precision Gauss-Legendre Nodes & Differentiation Matrix in mpmath
# =============================================================================

def leggauss_mp(n: int) -> tuple[list[mp.mpf], list[mp.mpf]]:
    """Compute exact 65-digit Gauss-Legendre nodes & weights on [0, 1]."""
    x0, _ = np.polynomial.legendre.leggauss(n)
    xs, ws = [], []
    for k in range(n):
        t = mp.mpf(float(x0[k]))
        for _ in range(12):
            p0, p1 = mp.mpf(1), t
            for m in range(2, n + 1):
                p0, p1 = p1, ((2 * m - 1) * t * p1 - (m - 1) * p0) / m
            dp = n * (t * p1 - p0) / (t * t - 1)
            dt = p1 / dp
            t -= dt
            if abs(dt) < mp.mpf("1e-62"):
                break
        w = mp.mpf(2) / ((1 - t * t) * dp * dp)
        xs.append((t + 1) / 2)
        ws.append(w / 2)
    return xs, ws


def quintic_cluster_mp(tau_list: list[mp.mpf]) -> tuple[list[mp.mpf], list[mp.mpf]]:
    s_l, ds_l = [], []
    for tau in tau_list:
        t2 = tau * tau
        s_l.append(t2 * tau * (10 - 15 * tau + 6 * t2))
        ds_l.append(30 * t2 * (1 - tau) * (1 - tau))
    return s_l, ds_l


def smoothstep_cluster_mp(tau_list: list[mp.mpf], p: int) -> tuple[list[mp.mpf], list[mp.mpf]]:
    """Order-p polynomial smoothstep t = I_tau(p, p) = int_0^tau s^(p-1) (1-s)^(p-1) ds / B(p, p)
    (degree 2p-1, t ~ C tau^p at both ends; p = 3 is exactly quintic_cluster_mp)."""
    if p == 3:
        return quintic_cluster_mp(tau_list)
    # Exact rational coefficients: t = sum_k (-1)^k C(p-1, k) tau^(p+k) / (p+k) / B(p, p)
    inv_beta = mp.mpf(math.factorial(2 * p - 1)) / (mp.mpf(math.factorial(p - 1)) ** 2)
    coef = [mp.mpf((-1) ** k * math.comb(p - 1, k)) / (p + k) * inv_beta for k in range(p)]
    s_l, ds_l = [], []
    for tau in tau_list:
        acc = mp.mpf(0)
        for k in range(p - 1, -1, -1):
            acc = acc * tau + coef[k]
        s_l.append(acc * tau ** p)
        ds_l.append(inv_beta * (tau * (1 - tau)) ** (p - 1))
    return s_l, ds_l


def gl_diff_matrix_mp(nodes: list[mp.mpf]) -> list[list[mp.mpf]]:
    n = len(nodes)
    bw = [mp.mpf(1)] * n
    for i in range(n):
        for j in range(n):
            if i != j:
                bw[i] /= (nodes[i] - nodes[j])
    D = [[mp.mpf(0)] * n for _ in range(n)]
    for i in range(n):
        s = mp.mpf(0)
        for j in range(n):
            if i != j:
                D[i][j] = (bw[j] / bw[i]) / (nodes[i] - nodes[j])
                s += D[i][j]
        D[i][i] = -s
    return D


# =============================================================================
# 64-Digit Hermite-Locked A15 Surrogate Ansatz
# =============================================================================

class A15QDSurrogate:
    def __init__(self, lib: ctypes.CDLL, hom_bases: dict, nu_max: float = 7.65,
                 k_herm: int = 7, deg: int = 32, n_threads: int = 16):
        self.lib = lib
        self.hom_bases = hom_bases
        self.nu_max = nu_max
        self.k_herm = k_herm
        self.deg = deg
        self.n_threads = n_threads

        self.u1_mid, self.u1_rad, self.v1_rad = -0.08, 0.42, 0.48
        self.u2_mid, self.u2_rad, self.v2_rad = 0.36, 0.40, 0.42

        self.n_h24 = len(hom_bases[0])
        self.n_h16 = len(hom_bases[1])
        self.n_h6d = len(hom_bases[2])
        self.n_jet = 6 + self.n_h24 + self.n_h16 + self.n_h6d

        # Create primary C99 context and load exact 64-digit homogeneous bases
        self.ctx = self._make_ctx()

        # Build Hermite row index specs for order 0..k_herm!
        # Full corner: all (a, b) with a+b <= k_herm
        # Even v=0 corner (v10): b even, a+b <= k_herm
        # Odd  v=0 corner (v20): b odd,  a+b <= k_herm
        self.herm1_rows = []  # list of (c_idx, t2d_id)
        for s in range(k_herm + 1):
            for b in range(0, s + 1, 2):
                self.herm1_rows.append((0, t2d_idx(s - b, b)))
        for c_idx in (1, 2):
            for s in range(k_herm + 1):
                for b in range(s + 1):
                    self.herm1_rows.append((c_idx, t2d_idx(s - b, b)))
        self.n_lock1 = len(self.herm1_rows)

        self.herm2_rows = []
        for s in range(k_herm + 1):
            for b in range(1, s + 1, 2):
                self.herm2_rows.append((0, t2d_idx(s - b, b)))
        for c_idx in (1, 2):
            for s in range(k_herm + 1):
                for b in range(s + 1):
                    self.herm2_rows.append((c_idx, t2d_idx(s - b, b)))
        self.n_lock2 = len(self.herm2_rows)

        # Polynomial modes (F1: j even; F2: j odd)
        p1_all = [(i, j) for i in range(deg + 1) for j in range(0, deg + 1, 2) if i + j <= deg + 2]
        p1_all.sort(key=lambda m: (m[0] + m[1], m[1], m[0]))
        p2_all = [(i, j) for i in range(deg + 1) for j in range(1, deg + 1, 2) if i + j <= deg + 2]
        p2_all.sort(key=lambda m: (m[0] + m[1], m[1], m[0]))
        assert len(p1_all) > self.n_lock1 + 10 and len(p2_all) > self.n_lock2 + 10

        # Deterministic pivoted-QR selection of low-degree Hermite locking columns!
        self._select_lock_modes(p1_all, p2_all)
        self.n_p1 = len(self.p1_modes)
        self.n_p2 = len(self.p2_modes)
        self.n1_free = self.n_p1 - self.n_lock1
        self.n2_free = self.n_p2 - self.n_lock2
        self.n_tot = self.n_jet + self.n1_free + self.n2_free

        # Target of the DISCRETE volume functional (shifted off 1 to cancel its own quadrature error,
        # so that the accurately integrated V(Z12) equals 1; see main()).
        self.vol_target = mp.mpf(1)

        # Cache for current jet state
        self._jet_cache_key = None
        self.f1_cinfo = None
        self.f2_cinfo = None
        self.t1_rhs_qd4 = None
        self.t2_rhs_qd4 = None
        self.M1_map_qd4 = None  # shape (n_lock1, n1_free, 4)
        self.M2_map_qd4 = None  # shape (n_lock2, n2_free, 4)
        self.c1_rhs_sol_qd4 = None  # H1_lock^{-1} * t1_rhs, shape (n_lock1, 4)
        self.c2_rhs_sol_qd4 = None

    def _make_ctx(self):
        ctx = self.lib.a15_ctx_create(ctypes.c_double(self.nu_max), ctypes.c_int(self.k_herm))
        for oid in (0, 1, 2):
            modes = self.hom_bases[oid]
            nm = len(modes)
            na_a = np.array([m[0] for m in modes], dtype=np.int32)
            nb_a = np.array([m[1] for m in modes], dtype=np.int32)
            vecs = np.empty((nm, 12, 4), dtype=np.float64)
            for mi, (_, _, v12) in enumerate(modes):
                for j in range(12):
                    vecs[mi, j] = mp_to_qd4(v12[j])
            vecs = np.ascontiguousarray(vecs)
            self.lib.a15_ctx_set_hom_basis(ctx, oid, nm, ip_ptr(na_a), ip_ptr(nb_a), dp_ptr(vecs))
        return ctx

    def close(self):
        if self.ctx:
            self.lib.a15_ctx_destroy(self.ctx)
            self.ctx = None

    def _select_lock_modes(self, p1_all, p2_all):
        # Reference corners from converged A15
        ak, bk, si = 0.6398965422, 0.2929421594, 0.4080444108
        u1c = [proj_F1_mp([mp.mpf(ak), mp.mpf(0), mp.mpf(bk)])[0],
               proj_F1_mp([mp.mpf(si), mp.mpf(si), mp.mpf(si)])[0],
               proj_F1_mp([mp.mpf(0), mp.mpf(bk), mp.mpf(ak)])[0]]
        v1c = [mp.mpf(0), proj_F1_mp([mp.mpf(si), mp.mpf(si), mp.mpf(si)])[1],
               proj_F1_mp([mp.mpf(0), mp.mpf(bk), mp.mpf(ak)])[1]]
        u2c = [proj_F2_mp([mp.mpf(0), mp.mpf("0.5"), mp.mpf(1)])[0],
               proj_F2_mp([mp.mpf(0), mp.mpf(bk), mp.mpf(ak)])[0],
               proj_F2_mp([mp.mpf(si), mp.mpf(si), mp.mpf(si)])[0]]
        v2c = [mp.mpf(0), proj_F2_mp([mp.mpf(0), mp.mpf(bk), mp.mpf(ak)])[1],
               proj_F2_mp([mp.mpf(si), mp.mpf(si), mp.mpf(si)])[1]]

        lenK = t2d_len(self.k_herm)
        max_low = min(self.deg + 2, max(18, 2 * self.k_herm + 6))

        def pick(p_all, uc, vc, herm_rows, n_lock, um, ur, vr):
            low = [idx for idx, m in enumerate(p_all) if m[0] + m[1] <= max_low]
            pi = np.array([p_all[idx][0] for idx in low], dtype=np.int32)
            pj = np.array([p_all[idx][1] for idx in low], dtype=np.int32)
            uq = mp_list_to_qd4_arr(uc)
            vq = mp_list_to_qd4_arr(vc)
            out = np.empty((3, lenK, len(low), 4), dtype=np.float64)
            self.lib.a15_eval_cheb_batch(self.deg, self.k_herm, len(low), ip_ptr(pi), ip_ptr(pj),
                                         um, ur, vr, 3, dp_ptr(uq), dp_ptr(vq), None, dp_ptr(out), 1)
            H_f = np.empty((n_lock, len(low)), dtype=np.float64)
            for r, (ci, tid) in enumerate(herm_rows):
                H_f[r, :] = out[ci, tid, :, 0]
            # Row-equilibrate H_f before pivoted QR so high-derivative rows don't dominate!
            rn = np.linalg.norm(H_f, axis=1, keepdims=True)
            rn = np.where(rn > 1e-30, rn, 1.0)
            _, _, piv = scipy_qr(H_f / rn, pivoting=True)
            lock_set = {low[int(p)] for p in piv[:n_lock]}
            # Check condition number of selected lock block in float64
            cols = sorted(lock_set)
            c_idx = [low.index(c) for c in cols]
            cond = float(np.linalg.cond(H_f[:, c_idx] / rn))
            ordered = [p_all[i] for i in cols] + [m for i, m in enumerate(p_all) if i not in lock_set]
            return ordered, cond

        self.p1_modes, self.cond_H1 = pick(p1_all, u1c, v1c, self.herm1_rows, self.n_lock1,
                                           self.u1_mid, self.u1_rad, self.v1_rad)
        self.p2_modes, self.cond_H2 = pick(p2_all, u2c, v2c, self.herm2_rows, self.n_lock2,
                                           self.u2_mid, self.u2_rad, self.v2_rad)
        self.p1_i = np.ascontiguousarray([m[0] for m in self.p1_modes], dtype=np.int32)
        self.p1_j = np.ascontiguousarray([m[1] for m in self.p1_modes], dtype=np.int32)
        self.p2_i = np.ascontiguousarray([m[0] for m in self.p2_modes], dtype=np.int32)
        self.p2_j = np.ascontiguousarray([m[1] for m in self.p2_modes], dtype=np.int32)

    def _prepare_jet_on_ctx(self, ctx, jet_qd4: np.ndarray, recompute_mask: int = 7, n_threads: int = 1):
        """Prepare corner series, corner info, and 64-digit Hermite lock maps on a given ctx!"""
        self.lib.a15_ctx_update_jet(ctx, dp_ptr(jet_qd4), self.n_jet, recompute_mask)
        f1_c = []
        f2_c = []
        for ci in range(3):
            buf = np.empty((7, 4), dtype=np.float64)
            self.lib.a15_ctx_get_corner_info(ctx, 0, ci, dp_ptr(buf))
            f1_c.append(qd4_arr_to_mp_list(buf))
            self.lib.a15_ctx_get_corner_info(ctx, 1, ci, dp_ptr(buf))
            f2_c.append(qd4_arr_to_mp_list(buf))

        lenK = t2d_len(self.k_herm)

        def build_face_lock(face_id, fc, pi, pj, n_p, n_lock, n_free, herm_rows, um, ur, vr):
            uc = mp_list_to_qd4_arr([fc[0][0], fc[1][0], fc[2][0]])
            vc = mp_list_to_qd4_arr([fc[0][1], fc[1][1], fc[2][1]])
            # 1) Evaluate Chebyshev basis at the 3 corners up to k_herm
            B_c = np.empty((3, lenK, n_p, 4), dtype=np.float64)
            self.lib.a15_eval_cheb_batch(self.deg, self.k_herm, n_p, ip_ptr(pi), ip_ptr(pj),
                                         um, ur, vr, 3, dp_ptr(uc), dp_ptr(vc), None, dp_ptr(B_c), 1)
            # 2) Evaluate OTHER corners' S_{c'}(u, v) at each corner c up to k_herm!
            other_c = np.empty((3, lenK, 4), dtype=np.float64)
            for ci in range(3):
                self.lib.a15_eval_corners_batch(ctx, face_id, self.k_herm, ci, 1,
                                                dp_ptr(uc[ci:ci+1]), dp_ptr(vc[ci:ci+1]),
                                                dp_ptr(other_c[ci:ci+1]), 1)
            # Assemble H_lock (n_lock, n_lock, 4) and B_rhs = [-other_vec, H_free] (1 + n_free, n_lock, 4) [col-major!]
            H_lock = np.empty((n_lock, n_lock, 4), dtype=np.float64)
            B_col = np.empty((1 + n_free, n_lock, 4), dtype=np.float64)
            for r, (ci, tid) in enumerate(herm_rows):
                H_lock[r, :, :] = B_c[ci, tid, :n_lock, :]
                B_col[0, r, :] = -other_c[ci, tid, :]  # target = -sum_{c' != c} S_{c'}
                B_col[1:, r, :] = B_c[ci, tid, n_lock:, :]
            H_lock = np.ascontiguousarray(H_lock)
            B_col = np.ascontiguousarray(B_col)
            X_col = np.empty_like(B_col)
            self.lib.a15_qd_lu_solve_multi(n_lock, 1 + n_free, dp_ptr(H_lock), dp_ptr(B_col), dp_ptr(X_col))
            # X_col[0] = c_rhs_sol (n_lock, 4); X_col[1:].transpose(1,0,2) = M_map (n_lock, n_free, 4)
            c_rhs_sol = np.ascontiguousarray(X_col[0])
            M_map = np.ascontiguousarray(np.transpose(X_col[1:], (1, 0, 2)))
            return c_rhs_sol, M_map

        c1_rhs, M1_map = build_face_lock(0, f1_c, self.p1_i, self.p1_j, self.n_p1, self.n_lock1,
                                         self.n1_free, self.herm1_rows, self.u1_mid, self.u1_rad, self.v1_rad)
        c2_rhs, M2_map = build_face_lock(1, f2_c, self.p2_i, self.p2_j, self.n_p2, self.n_lock2,
                                         self.n2_free, self.herm2_rows, self.u2_mid, self.u2_rad, self.v2_rad)
        return {"f1_c": f1_c, "f2_c": f2_c, "c1_rhs": c1_rhs, "M1_map": M1_map, "c2_rhs": c2_rhs, "M2_map": M2_map}

    def prepare_jet(self, jet_qd4: np.ndarray, recompute_mask: int = 7):
        key = jet_qd4.tobytes()
        if self._jet_cache_key == key:
            return
        st = self._prepare_jet_on_ctx(self.ctx, jet_qd4, recompute_mask, self.n_threads)
        self.f1_cinfo = st["f1_c"]; self.f2_cinfo = st["f2_c"]
        self.c1_rhs_sol_qd4 = st["c1_rhs"]; self.M1_map_qd4 = st["M1_map"]
        self.c2_rhs_sol_qd4 = st["c2_rhs"]; self.M2_map_qd4 = st["M2_map"]
        self._jet_cache_key = key

    def reconstruct_poly_coeffs(self, state: dict, c1_free_qd4: np.ndarray, c2_free_qd4: np.ndarray):
        """c_lock = c_rhs_sol - M_map @ c_free in exact 64-digit qd!"""
        tmp1 = np.empty((self.n_lock1, 4), dtype=np.float64)
        self.lib.a15_qd_matmul(self.n_lock1, self.n1_free, 1, dp_ptr(state["M1_map"]), dp_ptr(c1_free_qd4), dp_ptr(tmp1), 1)
        c1_lock = mp_list_to_qd4_arr([qd4_to_mp(state["c1_rhs"][i]) - qd4_to_mp(tmp1[i]) for i in range(self.n_lock1)])
        c1_full = np.ascontiguousarray(np.vstack([c1_lock, c1_free_qd4]))

        tmp2 = np.empty((self.n_lock2, 4), dtype=np.float64)
        self.lib.a15_qd_matmul(self.n_lock2, self.n2_free, 1, dp_ptr(state["M2_map"]), dp_ptr(c2_free_qd4), dp_ptr(tmp2), 1)
        c2_lock = mp_list_to_qd4_arr([qd4_to_mp(state["c2_rhs"][i]) - qd4_to_mp(tmp2[i]) for i in range(self.n_lock2)])
        c2_full = np.ascontiguousarray(np.vstack([c2_lock, c2_free_qd4]))
        return c1_full, c2_full

    def eval_h_t2d(self, ctx, face_id: int, c_full_qd4: np.ndarray, u_qd4: np.ndarray, v_qd4: np.ndarray,
                   K: int = 2, n_threads: int = 16) -> np.ndarray:
        """Evaluate exact Taylor2D(K) of h_f = P_f + sum_c S_{f,c} at npts points in 64-digit qd!
           Returns qd4 array of shape (npts, t2d_len(K), 4)."""
        npts = u_qd4.shape[0]
        lenK = t2d_len(K)
        out_c = np.empty((npts, lenK, 4), dtype=np.float64)
        out_p = np.empty((npts, lenK, 4), dtype=np.float64)
        self.lib.a15_eval_corners_batch(ctx, face_id, K, -1, npts, dp_ptr(u_qd4), dp_ptr(v_qd4), dp_ptr(out_c), n_threads)
        if face_id == 0:
            self.lib.a15_eval_cheb_batch(self.deg, K, self.n_p1, ip_ptr(self.p1_i), ip_ptr(self.p1_j),
                                         self.u1_mid, self.u1_rad, self.v1_rad,
                                         npts, dp_ptr(u_qd4), dp_ptr(v_qd4), dp_ptr(c_full_qd4), dp_ptr(out_p), n_threads)
        else:
            self.lib.a15_eval_cheb_batch(self.deg, K, self.n_p2, ip_ptr(self.p2_i), ip_ptr(self.p2_j),
                                         self.u2_mid, self.u2_rad, self.v2_rad,
                                         npts, dp_ptr(u_qd4), dp_ptr(v_qd4), dp_ptr(c_full_qd4), dp_ptr(out_p), n_threads)
        # Sum in exact 64-digit C99 qd!
        res = np.empty_like(out_c)
        self.lib.a15_qd_add_arr(npts * lenK, dp_ptr(out_c), dp_ptr(out_p), dp_ptr(res))
        return res

    def eval_h_vals_mp(self, ctx, face_id: int, c_full_qd4: np.ndarray, u_list: list[mp.mpf], v_list: list[mp.mpf],
                       K: int = 2, n_threads: int = 16):
        """Return tuple of lists of exact partial derivatives (h, hu, hv, [huu, huv, hvv]) as mp.mpf!"""
        uq = mp_list_to_qd4_arr(u_list)
        vq = mp_list_to_qd4_arr(v_list)
        t_arr = self.eval_h_t2d(ctx, face_id, c_full_qd4, uq, vq, K, n_threads)
        n = len(u_list)
        h = [qd4_to_mp(t_arr[i, 0]) for i in range(n)]
        if K == 0:
            return (h,)
        hu = [qd4_to_mp(t_arr[i, 1]) for i in range(n)]
        hv = [qd4_to_mp(t_arr[i, 2]) for i in range(n)]
        if K == 1:
            return h, hu, hv
        # Remember Taylor2D power series: c[2,0] = huu/2, c[1,1] = huv, c[0,2] = hvv/2!
        huu = [2 * qd4_to_mp(t_arr[i, 3]) for i in range(n)]
        huv = [qd4_to_mp(t_arr[i, 4]) for i in range(n)]
        hvv = [2 * qd4_to_mp(t_arr[i, 5]) for i in range(n)]
        return h, hu, hv, huu, huv, hvv

    def normal_F1_mp(self, hu, hv):
        inv = mp.mpf(1) / mp.sqrt(1 + hu * hu + hv * hv)
        return [(N1_0[m] - hu * E1_U[m] - hv * E1_V[m]) * inv for m in range(3)]

    def normal_F2_mp(self, hu, hv):
        inv = mp.mpf(1) / mp.sqrt(1 + hu * hu + hv * hv)
        return [(N2_0[m] - hu * E2_U[m] - hv * E2_V[m]) * inv for m in range(3)]

    def solve_edge_e12_mp(self, ctx, c1_full, ak_mp, y_list, n_threads=16, u_init=None):
        n = len(y_list)
        u = list(u_init) if u_init is not None else [ak_mp * IS5 for _ in range(n)]
        for _ in range(18):
            h, hu, _ = self.eval_h_vals_mp(ctx, 0, c1_full, u, y_list, K=1, n_threads=n_threads)
            max_du = mp.mpf(0)
            for i in range(n):
                du = -(h[i] - 2 * u[i]) / (hu[i] - 2)
                u[i] += du
                if abs(du) > max_du:
                    max_du = abs(du)
            if max_du < mp.mpf("1e-58"):
                break
        h, hu, hv, huu, huv, hvv = self.eval_h_vals_mp(ctx, 0, c1_full, u, y_list, K=2, n_threads=n_threads)
        X = [[u[i]*E1_U[m] + y_list[i]*E1_V[m] + h[i]*N1_0[m] for m in range(3)] for i in range(n)]
        return u, h, hu, hv, huu, huv, X

    def solve_edge_e24_mp(self, ctx, c2_full, t_list, ak_mp, bk_mp, n_threads=16, u_init=None):
        u2_20, v2_20, _ = proj_F2_mp([mp.mpf(0), mp.mpf("0.5"), mp.mpf(1)])
        u2_21, v2_21, _ = proj_F2_mp([mp.mpf(0), bk_mp, ak_mp])
        n = len(t_list)
        v = [v2_20 + t * (v2_21 - v2_20) for t in t_list]
        u = list(u_init) if u_init is not None else [u2_20 + t * (u2_21 - u2_20) for t in t_list]
        cu, cv, cn = E2_U[0], E2_V[0], N2_0[0]
        for _ in range(18):
            h, hu, _ = self.eval_h_vals_mp(ctx, 1, c2_full, u, v, K=1, n_threads=n_threads)
            max_du = mp.mpf(0)
            for i in range(n):
                du = -(mp.mpf("0.5") + u[i]*cu + v[i]*cv + h[i]*cn) / (cu + hu[i]*cn)
                u[i] += du
                if abs(du) > max_du:
                    max_du = abs(du)
            if max_du < mp.mpf("1e-58"):
                break
        h, hu, hv, huu, huv, hvv = self.eval_h_vals_mp(ctx, 1, c2_full, u, v, K=2, n_threads=n_threads)
        X = [[O2[m] + u[i]*E2_U[m] + v[i]*E2_V[m] + h[i]*N2_0[m] for m in range(3)] for i in range(n)]
        return u, v, hu, hv, huu, huv, X

    def solve_edge_e48_mp(self, ctx, c1_full, t_list, ak_mp, bk_mp, si_mp, n_threads=16, ab_init=None):
        p0 = [mp.mpf(0), bk_mp, ak_mp]
        p1 = [si_mp, si_mp, si_mp]
        d_ch = [p1[m] - p0[m] for m in range(3)]
        dn = mp.sqrt(mp_vec_dot(d_ch, d_ch))
        e_ch = [d_ch[m] / dn for m in range(3)]
        tmp = [mp.mpf(1), mp.mpf(0), mp.mpf(0)] if abs(e_ch[0]) < mp.mpf("0.8") else [mp.mpf(0), mp.mpf(1), mp.mpf(0)]
        cross = lambda a, b: [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
        q1 = cross(e_ch, tmp); q1n = mp.sqrt(mp_vec_dot(q1, q1)); q1 = [x / q1n for x in q1]
        q2 = cross(e_ch, q1)
        n = len(t_list)
        a_l = list(ab_init[0]) if ab_init is not None else [mp.mpf(0)] * n
        b_l = list(ab_init[1]) if ab_init is not None else [mp.mpf(0)] * n
        for _ in range(18):
            u_cat, v_cat, h1bt, h1at = [], [], [], []
            for i in range(n):
                X = [p0[m] + t_list[i]*d_ch[m] + a_l[i]*q1[m] + b_l[i]*q2[m] for m in range(3)]
                u1b, v1b, hb = proj_F1_mp(X)
                u_cat.append(u1b); v_cat.append(v1b); h1bt.append(hb)
            for i in range(n):
                X = [p0[m] + t_list[i]*d_ch[m] + a_l[i]*q1[m] + b_l[i]*q2[m] for m in range(3)]
                u1a, v1a, ha = proj_F1_mp(apply_c3_mp(X))
                u_cat.append(u1a); v_cat.append(v1a); h1at.append(ha)
            hc, huc, hvc = self.eval_h_vals_mp(ctx, 0, c1_full, u_cat, v_cat, K=1, n_threads=n_threads)
            max_d = mp.mpf(0)
            for i in range(n):
                r1 = hc[i] - h1bt[i]
                r2 = hc[n + i] - h1at[i]
                g1 = [huc[i]*E1_U[m] + hvc[i]*E1_V[m] - N1_0[m] for m in range(3)]
                g2_raw = [huc[n + i]*E1_U[m] + hvc[n + i]*E1_V[m] - N1_0[m] for m in range(3)]
                g2 = apply_c3T_mp(g2_raw)
                j11, j12 = mp_vec_dot(g1, q1), mp_vec_dot(g1, q2)
                j21, j22 = mp_vec_dot(g2, q1), mp_vec_dot(g2, q2)
                det = j11 * j22 - j12 * j21
                da = -(j22 * r1 - j12 * r2) / det
                db = -(-j21 * r1 + j11 * r2) / det
                a_l[i] += da; b_l[i] += db
                if max(abs(da), abs(db)) > max_d:
                    max_d = max(abs(da), abs(db))
            if max_d < mp.mpf("1e-58"):
                break
        X_list, u1b_l, v1b_l, u1a_l, v1a_l = [], [], [], [], []
        for i in range(n):
            X = [p0[m] + t_list[i]*d_ch[m] + a_l[i]*q1[m] + b_l[i]*q2[m] for m in range(3)]
            u1b, v1b, _ = proj_F1_mp(X)
            u1a, v1a, _ = proj_F1_mp(apply_c3_mp(X))
            X_list.append(X); u1b_l.append(u1b); v1b_l.append(v1b); u1a_l.append(u1a); v1a_l.append(v1a)
        return X_list, u1b_l, v1b_l, u1a_l, v1a_l, q1, q2, (a_l, b_l)

    def build_domain_points_mp(self, ctx, c1_full, c2_full, ak_mp, bk_mp, si_mp,
                               tau_nodes: list[mp.mpf], cluster: bool = True, n_threads: int = 16,
                               p_cluster: int = 3):
        t_nodes = smoothstep_cluster_mp(tau_nodes, p_cluster)[0] if cluster else tau_nodes
        m = len(t_nodes)
        _, _, _, _, _, _, X_e12 = self.solve_edge_e12_mp(ctx, c1_full, ak_mp, [bk_mp * t for t in t_nodes], n_threads)
        u1_e12 = [proj_F1_mp(X)[0] for X in X_e12]
        v1_e12 = [proj_F1_mp(X)[1] for X in X_e12]
        u1_m12 = self.solve_edge_e12_mp(ctx, c1_full, ak_mp, [mp.mpf(0)], 1)[0][0]
        X_48, u1b, v1b, u1a, v1a, _, _, _ = self.solve_edge_e48_mp(ctx, c1_full, t_nodes, ak_mp, bk_mp, si_mp, n_threads)

        u10 = proj_F1_mp([ak_mp, mp.mpf(0), bk_mp])[0]
        u11, v11, _ = proj_F1_mp([si_mp, si_mp, si_mp])
        u12, v12, _ = proj_F1_mp([mp.mpf(0), bk_mp, ak_mp])
        D = gl_diff_matrix_mp(tau_nodes)

        def coons(p00, p10, p11, p01, bot, top, lft, rgt):
            Pu = [[mp.mpf(0)] * m for _ in range(m)]
            Pv = [[mp.mpf(0)] * m for _ in range(m)]
            for i in range(m):
                a = t_nodes[i]
                for j in range(m):
                    b = t_nodes[j]
                    Pu[i][j] = ((1-b)*bot[i][0] + b*top[i][0] + (1-a)*lft[j][0] + a*rgt[j][0]
                                - (1-a)*(1-b)*p00[0] - a*(1-b)*p10[0] - a*b*p11[0] - (1-a)*b*p01[0])
                    Pv[i][j] = ((1-b)*bot[i][1] + b*top[i][1] + (1-a)*lft[j][1] + a*rgt[j][1]
                                - (1-a)*(1-b)*p00[1] - a*(1-b)*p10[1] - a*b*p11[1] - (1-a)*b*p01[1])
            J = [[mp.mpf(0)] * m for _ in range(m)]
            for i in range(m):
                for j in range(m):
                    dua = sum(D[i][k] * Pu[k][j] for k in range(m))
                    dva = sum(D[i][k] * Pv[k][j] for k in range(m))
                    dub = sum(D[j][k] * Pu[i][k] for k in range(m))
                    dvb = sum(D[j][k] * Pv[i][k] for k in range(m))
                    J[i][j] = abs(dua * dvb - dva * dub)
            return ([Pu[i][j] for i in range(m) for j in range(m)],
                    [Pv[i][j] for i in range(m) for j in range(m)],
                    [J[i][j] for i in range(m) for j in range(m)])

        U1, V1, J1 = coons(
            (u10, mp.mpf(0)), (u1_m12, mp.mpf(0)), (u12, v12), (u11, v11),
            [(u10 + t*(u1_m12 - u10), mp.mpf(0)) for t in t_nodes],
            [(u1b[m-1-i], v1b[m-1-i]) for i in range(m)],
            [(u1a[j], v1a[j]) for j in range(m)],
            [(u1_e12[j], v1_e12[j]) for j in range(m)],
        )

        u20 = proj_F2_mp([mp.mpf(0), mp.mpf("0.5"), mp.mpf(1)])[0]
        u21, v21, _ = proj_F2_mp([mp.mpf(0), bk_mp, ak_mp])
        u22, v22, _ = proj_F2_mp([si_mp, si_mp, si_mp])
        u2_e24, v2_e24, _, _, _, _, X_e24 = self.solve_edge_e24_mp(ctx, c2_full, t_nodes, ak_mp, bk_mp, n_threads)
        u2_48 = [proj_F2_mp(X)[0] for X in X_48]
        v2_48 = [proj_F2_mp(X)[1] for X in X_48]
        U2, V2, J2 = coons(
            (u20, mp.mpf(0)), (mp.mpf(0), mp.mpf(0)), (mp.mpf(0), v22), (u21, v21),
            [(u20 * (1 - t), mp.mpf(0)) for t in t_nodes],
            [(u2_48[i], v2_48[i]) for i in range(m)],
            [(u2_e24[j], v2_e24[j]) for j in range(m)],
            [(mp.mpf(0), t * v22) for t in t_nodes],
        )
        return U1, V1, J1, U2, V2, J2, X_e12, X_e24, D

    # =========================================================================
    # Asymptotic Cancellation Self-Test (Zero Bulk DOFs -> O(r^{nu_max - 2})!)
    # =========================================================================

    def verify_asymptotics(self, jet_qd4: np.ndarray, c1_free_qd4: np.ndarray, c2_free_qd4: np.ndarray) -> dict:
        self.prepare_jet(jet_qd4, recompute_mask=7)
        st = {
            "f1_c": self.f1_cinfo, "f2_c": self.f2_cinfo,
            "c1_rhs": self.c1_rhs_sol_qd4, "M1_map": self.M1_map_qd4,
            "c2_rhs": self.c2_rhs_sol_qd4, "M2_map": self.M2_map_qd4,
        }
        c1_full, c2_full = self.reconstruct_poly_coeffs(st, c1_free_qd4, c2_free_qd4)
        ak_mp, bk_mp, si_mp, dp_mp = qd4_to_mp(jet_qd4[0]), qd4_to_mp(jet_qd4[1]), qd4_to_mp(jet_qd4[2]), qd4_to_mp(jet_qd4[5])

        rs = [mp.mpf("1e-2"), mp.mpf("1e-3"), mp.mpf("1e-4")]
        report = {}

        def pde_at(face_id, u_l, v_l):
            _, hu, hv, huu, huv, hvv = self.eval_h_vals_mp(self.ctx, face_id, c1_full if face_id == 0 else c2_full,
                                                           u_l, v_l, K=2, n_threads=1)
            out = []
            for i in range(len(u_l)):
                g = 1 + hu[i]**2 + hv[i]**2
                num = (1 + hv[i]**2)*huu[i] - 2*hu[i]*hv[i]*huv[i] + (1 + hu[i]**2)*hvv[i]
                out.append(abs(num / (g * mp.sqrt(g)) + (dp_mp if face_id == 0 else mp.mpf(0))))
            return out

        for label, face_id, ci, th_r in [
            ("F1_v10", 0, 0, mp.mpf("0.3")), ("F1_v11", 0, 1, mp.mpf("0.2")), ("F1_v12", 0, 2, mp.mpf("0.25")),
            ("F2_v20", 1, 0, mp.mpf("0.25")), ("F2_v21", 1, 1, mp.mpf("0.2")), ("F2_v22", 1, 2, mp.mpf("-0.2")),
        ]:
            info = (self.f1_cinfo if face_id == 0 else self.f2_cinfo)[ci]
            u0, v0, _, m00, m01, m10, m11 = info
            det = m00 * m11 - m01 * m10
            mi00, mi01, mi10, mi11 = m11 / det, -m01 / det, -m10 / det, m00 / det
            ct, st_a = mp.cos(th_r), mp.sin(th_r)
            ul = [u0 + (mi00 * ct + mi01 * st_a) * r for r in rs]
            vl = [v0 + (mi10 * ct + mi11 * st_a) * r for r in rs]
            vals = pde_at(face_id, ul, vl)
            sl = float(mp.log10(vals[0] / vals[2]) / 2) if vals[2] > 0 else float("inf")
            report[label] = {"r1e-2": float(vals[0]), "r1e-3": float(vals[1]), "r1e-4": float(vals[2]), "slope": sl}

        ts = [mp.mpf("1e-2"), mp.mpf("1e-3"), mp.mpf("1e-4")]
        _, _, hu12, hv12, _, _, _ = self.solve_edge_e12_mp(self.ctx, c1_full, ak_mp, [bk_mp * (1 - t) for t in ts], 1)
        e12_v = [abs(self.normal_F1_mp(hu12[i], hv12[i])[0] - mp.mpf("0.5")) for i in range(3)]
        report["e12_at_24k"] = {"t1e-2": float(e12_v[0]), "t1e-4": float(e12_v[2]),
                                "slope": float(mp.log10(e12_v[0] / max(e12_v[2], mp.mpf("1e-60"))) / 2)}

        _, _, hu24a, hv24a, _, _, _ = self.solve_edge_e24_mp(self.ctx, c2_full, ts, ak_mp, bk_mp, 1)
        e24_6 = [abs(self.normal_F2_mp(hu24a[i], hv24a[i])[0] + mp.mpf("0.5")) for i in range(3)]
        report["e24_at_6d"] = {"t1e-2": float(e24_6[0]), "t1e-4": float(e24_6[2]),
                               "slope": float(mp.log10(e24_6[0] / max(e24_6[2], mp.mpf("1e-60"))) / 2)}

        _, _, hu24b, hv24b, _, _, _ = self.solve_edge_e24_mp(self.ctx, c2_full, [1 - t for t in ts], ak_mp, bk_mp, 1)
        e24_24 = [abs(self.normal_F2_mp(hu24b[i], hv24b[i])[0] + mp.mpf("0.5")) for i in range(3)]
        report["e24_at_24k"] = {"t1e-2": float(e24_24[0]), "t1e-4": float(e24_24[2]),
                                "slope": float(mp.log10(e24_24[0] / max(e24_24[2], mp.mpf("1e-60"))) / 2)}

        for tag, t_arr in [("24k", ts), ("16i", [1 - t for t in ts])]:
            X48, u1b, v1b, u1a, v1a, _, _, _ = self.solve_edge_e48_mp(self.ctx, c1_full, t_arr, ak_mp, bk_mp, si_mp, 1)
            u2_48 = [proj_F2_mp(X)[0] for X in X48]
            v2_48 = [proj_F2_mp(X)[1] for X in X48]
            h2_t = [proj_F2_mp(X)[2] for X in X48]
            h2_v, hu2_v, hv2_v = self.eval_h_vals_mp(self.ctx, 1, c2_full, u2_48, v2_48, K=1, n_threads=1)
            inc_v = [abs(h2_v[i] - h2_t[i]) for i in range(3)]
            _, hu1b, hv1b = self.eval_h_vals_mp(self.ctx, 0, c1_full, u1b, v1b, K=1, n_threads=1)
            _, hu1a, hv1a = self.eval_h_vals_mp(self.ctx, 0, c1_full, u1a, v1a, K=1, n_threads=1)
            ang_v = []
            for i in range(3):
                nb = self.normal_F1_mp(hu1b[i], hv1b[i])
                n2 = self.normal_F2_mp(hu2_v[i], hv2_v[i])
                na = apply_c3T_mp(self.normal_F1_mp(hu1a[i], hv1a[i]))
                d = [nb[m] + n2[m] - na[m] for m in range(3)]
                ang_v.append(mp.sqrt(mp_vec_dot(d, d)))
            report[f"inc48_at_{tag}"] = {"t1e-2": float(inc_v[0]), "t1e-4": float(inc_v[2]),
                                         "slope": float(mp.log10(inc_v[0] / max(inc_v[2], mp.mpf("1e-60"))) / 2)}
            report[f"ang48_at_{tag}"] = {"t1e-2": float(ang_v[0]), "t1e-4": float(ang_v[2]),
                                         "slope": float(mp.log10(ang_v[0] / max(ang_v[2], mp.mpf("1e-60"))) / 2)}

        _, v22, _ = proj_F2_mp([si_mp, si_mp, si_mp])
        e8_v = [abs(x) for x in self.eval_h_vals_mp(self.ctx, 1, c2_full, [mp.mpf(0)] * 3,
                                                    [v22 * (1 - t) for t in ts], K=0, n_threads=1)[0]]
        report["e8_at_16i"] = {"t1e-2": float(e8_v[0]), "t1e-4": float(e8_v[2]),
                               "slope": float(mp.log10(e8_v[0] / max(e8_v[2], mp.mpf("1e-60"))) / 2)}
        return report

    # =========================================================================
    # Residual & Full 64-Digit Jacobian (Analytic IFT Bulk + Parallel FD Jet!)
    # =========================================================================

    def _eval_res_on_ctx(self, ctx, state: dict, jet_qd4: np.ndarray, c1_free_qd4: np.ndarray, c2_free_qd4: np.ndarray,
                         u1_int: list[mp.mpf], v1_int: list[mp.mpf], u2_int: list[mp.mpf], v2_int: list[mp.mpf],
                         tau_edg: list[mp.mpf], w_edg: list[mp.mpf], D_gl: list[list[mp.mpf]],
                         grid_verts: tuple[mp.mpf, mp.mpf, mp.mpf], n_threads: int = 16,
                         return_aux: bool = False, edge_warm: dict | None = None,
                         pre_qd4: dict | None = None):
        ak_mp, bk_mp, si_mp, dp_mp = qd4_to_mp(jet_qd4[0]), qd4_to_mp(jet_qd4[1]), qd4_to_mp(jet_qd4[2]), qd4_to_mp(jet_qd4[5])
        # Edge samples are tied to the CURRENT vertices (ak, bk, si), not to the frozen grid vertices: the
        # clustered edge nodes sit as close as t ~ 1e-8 to the K4 vertices, where the normals vary like
        # r^(nu2 - 1); sampling at frozen positions makes the angle residuals a merely Hoelder-continuous
        # function of the vertex displacement on that scale (measured: a 6e-8 vertex step turned a predicted
        # 3e-7 residual into 8e-6). With vertex-following samples the residual is smooth in the jet.
        # (grid_verts still fixes the interior PDE collocation points, whose distance to the vertices is >= 3e-4.)
        ak_g, bk_g, si_g = ak_mp, bk_mp, si_mp
        c1_full, c2_full = self.reconstruct_poly_coeffs(state, c1_free_qd4, c2_free_qd4)
        t_edg = pre_qd4["t_edg"] if pre_qd4 else quintic_cluster_mp(tau_edg)[0]
        m = len(t_edg)

        # 1) Interior PDE1, PDE2 (fast pure-C99 qd when return_aux=False!)
        u1q = pre_qd4["u1_int_qd4"] if pre_qd4 else mp_list_to_qd4_arr(u1_int)
        v1q = pre_qd4["v1_int_qd4"] if pre_qd4 else mp_list_to_qd4_arr(v1_int)
        u2q = pre_qd4["u2_int_qd4"] if pre_qd4 else mp_list_to_qd4_arr(u2_int)
        v2q = pre_qd4["v2_int_qd4"] if pre_qd4 else mp_list_to_qd4_arr(v2_int)

        h1_t2 = self.eval_h_t2d(ctx, 0, c1_full, u1q, v1q, K=2, n_threads=n_threads)
        h2_t2 = self.eval_h_t2d(ctx, 1, c2_full, u2q, v2q, K=2, n_threads=n_threads)
        dp_q = np.ascontiguousarray(jet_qd4[5], dtype=np.float64)
        zero_q = np.zeros(4, dtype=np.float64)
        r_p1_q = np.empty((len(u1_int), 4), dtype=np.float64)
        r_p2_q = np.empty((len(u2_int), 4), dtype=np.float64)
        self.lib.a15_eval_pde_from_h_t2d2(len(u1_int), dp_ptr(h1_t2), dp_ptr(dp_q), dp_ptr(r_p1_q))
        self.lib.a15_eval_pde_from_h_t2d2(len(u2_int), dp_ptr(h2_t2), dp_ptr(zero_q), dp_ptr(r_p2_q))
        res_pde1 = qd4_arr_to_mp_list(r_p1_q)
        res_pde2 = qd4_arr_to_mp_list(r_p2_q)

        if return_aux:
            hu1 = qd4_arr_to_mp_list(h1_t2[:, 1])
            hv1 = qd4_arr_to_mp_list(h1_t2[:, 2])
            huu1 = [2 * x for x in qd4_arr_to_mp_list(h1_t2[:, 3])]
            huv1 = qd4_arr_to_mp_list(h1_t2[:, 4])
            hvv1 = [2 * x for x in qd4_arr_to_mp_list(h1_t2[:, 5])]
            g1_l = [1 + hu1[i]**2 + hv1[i]**2 for i in range(len(u1_int))]
            ig1_l = [mp.mpf(1) / (g * mp.sqrt(g)) for g in g1_l]
            num1_l = [(1 + hv1[i]**2)*huu1[i] - 2*hu1[i]*hv1[i]*huv1[i] + (1 + hu1[i]**2)*hvv1[i] for i in range(len(u1_int))]

            hu2 = qd4_arr_to_mp_list(h2_t2[:, 1])
            hv2 = qd4_arr_to_mp_list(h2_t2[:, 2])
            huu2 = [2 * x for x in qd4_arr_to_mp_list(h2_t2[:, 3])]
            huv2 = qd4_arr_to_mp_list(h2_t2[:, 4])
            hvv2 = [2 * x for x in qd4_arr_to_mp_list(h2_t2[:, 5])]
            g2_l = [1 + hu2[i]**2 + hv2[i]**2 for i in range(len(u2_int))]
            ig2_l = [mp.mpf(1) / (g * mp.sqrt(g)) for g in g2_l]
            num2_l = [(1 + hv2[i]**2)*huu2[i] - 2*hu2[i]*hv2[i]*huv2[i] + (1 + hu2[i]**2)*hvv2[i] for i in range(len(u2_int))]

        # 2) e12
        y_12 = [bk_g * t for t in t_edg]
        u12_0 = edge_warm["u1_12"] if edge_warm else None
        u1_12, h1_12, hu1_12, hv1_12, huu1_12, huv1_12, X_e12_g = self.solve_edge_e12_mp(ctx, c1_full, ak_g, y_12, n_threads, u_init=u12_0)
        N1_12 = [self.normal_F1_mp(hu1_12[i], hv1_12[i]) for i in range(m)]
        res_e12 = [N1_12[i][0] - mp.mpf("0.5") for i in range(m)]

        # 3) e24
        u24_0 = edge_warm["u2_24"] if edge_warm else None
        u2_24, v2_24, hu2_24, hv2_24, huu2_24, huv2_24, _ = self.solve_edge_e24_mp(ctx, c2_full, t_edg, ak_g, bk_g, n_threads, u_init=u24_0)
        N2_24 = [self.normal_F2_mp(hu2_24[i], hv2_24[i]) for i in range(m)]
        res_e24 = [N2_24[i][0] + mp.mpf("0.5") for i in range(m)]

        # 4) e8
        _, v22_g, _ = proj_F2_mp([si_g, si_g, si_g])
        v_e8 = [v22_g * t for t in t_edg]
        res_e8 = self.eval_h_vals_mp(ctx, 1, c2_full, [mp.mpf(0)] * m, v_e8, K=0, n_threads=n_threads)[0]

        # 5) e48 incidence + 120-deg angle
        ab48_0 = edge_warm["ab48"] if edge_warm else None
        X_48, u1b, v1b, u1a, v1a, q1, q2, ab48 = self.solve_edge_e48_mp(ctx, c1_full, t_edg, ak_g, bk_g, si_g, n_threads, ab_init=ab48_0)
        u2_48 = [proj_F2_mp(X)[0] for X in X_48]
        v2_48 = [proj_F2_mp(X)[1] for X in X_48]
        h2_48_t = [proj_F2_mp(X)[2] for X in X_48]
        K_edg = 2 if return_aux else 1
        vals2_48 = self.eval_h_vals_mp(ctx, 1, c2_full, u2_48, v2_48, K=K_edg, n_threads=n_threads)
        h2_48, hu2_48, hv2_48 = vals2_48[0], vals2_48[1], vals2_48[2]
        res_inc48 = [h2_48[i] - h2_48_t[i] for i in range(m)]

        vals1b = self.eval_h_vals_mp(ctx, 0, c1_full, u1b, v1b, K=K_edg, n_threads=n_threads)
        vals1a = self.eval_h_vals_mp(ctx, 0, c1_full, u1a, v1a, K=K_edg, n_threads=n_threads)
        hu1b, hv1b = vals1b[1], vals1b[2]
        hu1a, hv1a = vals1a[1], vals1a[2]
        N1b = [self.normal_F1_mp(hu1b[i], hv1b[i]) for i in range(m)]
        N1a = [self.normal_F1_mp(hu1a[i], hv1a[i]) for i in range(m)]
        N1a_rot = [apply_c3T_mp(N1a[i]) for i in range(m)]
        N2_48 = [self.normal_F2_mp(hu2_48[i], hv2_48[i]) for i in range(m)]
        res_ang48 = [N1b[i][c] + N2_48[i][c] - N1a_rot[i][c] for i in range(m) for c in range(3)]

        # 6) Exact Volume V(Z12) = 1 (pure C99 qd transfinite grid + volume sum, zero Python GIL!)
        if max(abs(ak_mp - ak_g), abs(bk_mp - bk_g), abs(si_mp - si_g)) < mp.mpf("1e-55"):
            X_e12_v = X_e12_g
            hu_e12_v = hu1_12
            u1b_v, v1b_v, u1a_v, v1a_v = u1b, v1b, u1a, v1a
            q1_v, q2_v = q1, q2
        else:
            _, _, hu_e12_v, _, _, _, X_e12_v = self.solve_edge_e12_mp(ctx, c1_full, ak_mp, [bk_mp * t for t in t_edg], n_threads, u_init=u1_12)
            _, u1b_v, v1b_v, u1a_v, v1a_v, q1_v, q2_v, _ = self.solve_edge_e48_mp(ctx, c1_full, t_edg, ak_mp, bk_mp, si_mp, n_threads, ab_init=ab48)
        u1_e12_p = [proj_F1_mp(X)[0] for X in X_e12_v]
        v1_e12_p = [proj_F1_mp(X)[1] for X in X_e12_v]
        u1m_0 = [edge_warm["u1_m12"]] if edge_warm else None
        sol_m12 = self.solve_edge_e12_mp(ctx, c1_full, ak_mp, [mp.mpf(0)], 1, u_init=u1m_0)
        u1_m12, hu_m12 = sol_m12[0][0], sol_m12[2][0]
        u10 = proj_F1_mp([ak_mp, mp.mpf(0), bk_mp])[0]
        u11, v11, _ = proj_F1_mp([si_mp, si_mp, si_mp])
        u12, v12, _ = proj_F1_mp([mp.mpf(0), bk_mp, ak_mp])

        t_q = pre_qd4["t_edg_qd4"] if pre_qd4 else mp_list_to_qd4_arr(t_edg)
        w_q = pre_qd4["w_edg_qd4"] if pre_qd4 else mp_list_to_qd4_arr(w_edg)
        D_q = pre_qd4["D_gl_qd4"] if pre_qd4 else mp_list_to_qd4_arr([D_gl[i][j] for i in range(m) for j in range(m)])
        bot_q = np.ascontiguousarray(mp_list_to_qd4_arr(
            [x for t in t_edg for x in (u10 + t*(u1_m12 - u10), mp.mpf(0))]
        ).reshape(m, 2, 4))
        top_q = np.ascontiguousarray(mp_list_to_qd4_arr(
            [x for i in range(m) for x in (u1b_v[m-1-i], v1b_v[m-1-i])]
        ).reshape(m, 2, 4))
        lft_q = np.ascontiguousarray(mp_list_to_qd4_arr(
            [x for j in range(m) for x in (u1a_v[j], v1a_v[j])]
        ).reshape(m, 2, 4))
        rgt_q = np.ascontiguousarray(mp_list_to_qd4_arr(
            [x for j in range(m) for x in (u1_e12_p[j], v1_e12_p[j])]
        ).reshape(m, 2, 4))
        cor_q = mp_list_to_qd4_arr([u10, mp.mpf(0), u1_m12, mp.mpf(0), u12, v12, u11, v11])

        U1v_q = np.empty((m * m, 4), dtype=np.float64)
        V1v_q = np.empty((m * m, 4), dtype=np.float64)
        WJ1v_q = np.empty((m * m, 4), dtype=np.float64)
        self.lib.a15_qd_transfinite_grid(m, dp_ptr(t_q), dp_ptr(w_q), dp_ptr(D_q),
                                         dp_ptr(bot_q), dp_ptr(top_q), dp_ptr(lft_q), dp_ptr(rgt_q),
                                         dp_ptr(cor_q), dp_ptr(U1v_q), dp_ptr(V1v_q), dp_ptr(WJ1v_q))
        if return_aux:
            h1v_t2 = self.eval_h_t2d(ctx, 0, c1_full, U1v_q, V1v_q, K=2, n_threads=n_threads)
            h1v_t1 = np.ascontiguousarray(h1v_t2[:, :3, :])
        else:
            h1v_t1 = self.eval_h_t2d(ctx, 0, c1_full, U1v_q, V1v_q, K=1, n_threads=n_threads)
        vol_q = np.empty(4, dtype=np.float64)
        self.lib.a15_qd_vol_sum(m * m, dp_ptr(U1v_q), dp_ptr(V1v_q), dp_ptr(h1v_t1), dp_ptr(WJ1v_q), dp_ptr(vol_q))
        vol = qd4_to_mp(vol_q)
        res_vol = [vol - self.vol_target]

        w_e12, w_e24, w_e8, w_inc, w_ang, w_vol = mp.mpf(3), mp.mpf(3), mp.mpf(10), mp.mpf(10), mp.mpf(3), mp.mpf(20)
        r_vec = (res_pde1 + res_pde2
                 + [w_e12 * x for x in res_e12]
                 + [w_e24 * x for x in res_e24]
                 + [w_e8 * x for x in res_e8]
                 + [w_inc * x for x in res_inc48]
                 + [w_ang * x for x in res_ang48]
                 + [w_vol * x for x in res_vol])
        if not return_aux:
            return r_vec
        huu2_48, huv2_48, hvv2_48 = vals2_48[3], vals2_48[4], vals2_48[5]
        huu1b, huv1b, hvv1b = vals1b[3], vals1b[4], vals1b[5]
        huu1a, huv1a, hvv1a = vals1a[3], vals1a[4], vals1a[5]
        aux = {
            "hu1": hu1, "hv1": hv1, "huu1": huu1, "huv1": huv1, "hvv1": hvv1,
            "g1": g1_l, "ig1": ig1_l, "num1": num1_l,
            "hu2": hu2, "hv2": hv2, "huu2": huu2, "huv2": huv2, "hvv2": hvv2,
            "g2": g2_l, "ig2": ig2_l, "num2": num2_l,
            "u1_12": u1_12, "y_12": y_12, "hu1_12": hu1_12, "hv1_12": hv1_12, "huu1_12": huu1_12, "huv1_12": huv1_12, "N1_12": N1_12,
            "u2_24": u2_24, "v2_24": v2_24, "hu2_24": hu2_24, "hv2_24": hv2_24, "huu2_24": huu2_24, "huv2_24": huv2_24, "N2_24": N2_24,
            "v_e8": v_e8,
            "u1b": u1b, "v1b": v1b, "u1a": u1a, "v1a": v1a, "u2_48": u2_48, "v2_48": v2_48,
            "q1": q1, "q2": q2,
            "hu1b": hu1b, "hv1b": hv1b, "huu1b": huu1b, "huv1b": huv1b, "hvv1b": hvv1b, "N1b": N1b,
            "hu1a": hu1a, "hv1a": hv1a, "huu1a": huu1a, "huv1a": huv1a, "hvv1a": hvv1a, "N1a": N1a,
            "hu2_48": hu2_48, "hv2_48": hv2_48, "huu2_48": huu2_48, "huv2_48": huv2_48, "hvv2_48": hvv2_48, "N2_48": N2_48,
            "U1v": qd4_arr_to_mp_list(U1v_q), "V1v": qd4_arr_to_mp_list(V1v_q), "WJ1v": qd4_arr_to_mp_list(WJ1v_q),
            "edge_warm": {"u1_12": u1_12, "u2_24": u2_24, "ab48": ab48, "u1_m12": u1_m12},
        }
        # Data for the EXACT derivative of the discrete volume functional (boundary nodes of the volume grid)
        vb_h = self.eval_h_vals_mp(ctx, 0, c1_full, list(u1b_v) + list(u1a_v), list(v1b_v) + list(v1a_v),
                                   K=1, n_threads=n_threads)
        aux["vol"] = {
            "t": t_edg,
            "u_e12": u1_e12_p, "y_e12": v1_e12_p, "hu_e12": hu_e12_v,
            "u_m12": u1_m12, "hu_m12": hu_m12,
            "u1b": u1b_v, "v1b": v1b_v, "u1a": u1a_v, "v1a": v1a_v, "q1": q1_v, "q2": q2_v,
            "hu1b": vb_h[1][:m], "hv1b": vb_h[2][:m], "hu1a": vb_h[1][m:], "hv1a": vb_h[2][m:],
            "h": qd4_arr_to_mp_list(h1v_t2[:, 0]), "hu": qd4_arr_to_mp_list(h1v_t2[:, 1]),
            "hv": qd4_arr_to_mp_list(h1v_t2[:, 2]),
            "huu": [2 * x for x in qd4_arr_to_mp_list(h1v_t2[:, 3])],
            "huv": qd4_arr_to_mp_list(h1v_t2[:, 4]),
            "hvv": [2 * x for x in qd4_arr_to_mp_list(h1v_t2[:, 5])],
        }
        return r_vec, aux

    def _project_cheb_basis(self, face_id: int, state: dict, u_l: list[mp.mpf], v_l: list[mp.mpf],
                            K: int = 2, n_threads: int = 16) -> np.ndarray:
        """Compute projected Chebyshev basis P_proj = B_free - B_lock @ M_map in 64-digit qd!
           Returns array of shape (lenK, npts, n_free, 4) with EXACT partial deriv scaling (2*c[2,0], 2*c[0,2])!"""
        npts = len(u_l)
        lenK = t2d_len(K)
        uq = mp_list_to_qd4_arr(u_l)
        vq = mp_list_to_qd4_arr(v_l)
        if face_id == 0:
            n_p, n_lock, n_free = self.n_p1, self.n_lock1, self.n1_free
            pi, pj, um, ur, vr = self.p1_i, self.p1_j, self.u1_mid, self.u1_rad, self.v1_rad
            M_map = state["M1_map"]
        else:
            n_p, n_lock, n_free = self.n_p2, self.n_lock2, self.n2_free
            pi, pj, um, ur, vr = self.p2_i, self.p2_j, self.u2_mid, self.u2_rad, self.v2_rad
            M_map = state["M2_map"]
        B = np.empty((npts, lenK, n_p, 4), dtype=np.float64)
        self.lib.a15_eval_cheb_batch(self.deg, K, n_p, ip_ptr(pi), ip_ptr(pj),
                                     um, ur, vr, npts, dp_ptr(uq), dp_ptr(vq), None, dp_ptr(B), n_threads)
        # Transpose to (lenK * npts, n_p, 4) -> split lock & free -> single fast 16-thread C99 qd_matmul!
        Bt = np.ascontiguousarray(np.transpose(B, (1, 0, 2, 3)).reshape(lenK * npts, n_p, 4))
        B_lock = np.ascontiguousarray(Bt[:, :n_lock, :])
        B_free = np.ascontiguousarray(Bt[:, n_lock:, :])
        prod = np.empty((lenK * npts, n_free, 4), dtype=np.float64)
        self.lib.a15_qd_matmul(lenK * npts, n_lock, n_free, dp_ptr(B_lock), dp_ptr(M_map), dp_ptr(prod), n_threads)
        # Subtract B_free - prod in vectorized float64? NO! Need exact 64-digit subtraction!
        # Wait: add a tiny C helper? No, even faster: pass -M_map? Let's just use exact two-limb / C?
        # Wait: let's check size: lenK * npts * n_free = 6 * 1200 * 350 = 2.5M entries -> mpmath loop would take 5s!
        # BETTER: multiply [B_free, B_lock] by [I; -M_map] in ONE call to a15_qd_matmul? No, B_free - prod is 10x simpler
        # if we just expose a 5-line C `a15_qd_sub_arr` OR compute in numpy+qd! Let's check:
        # Actually, for the Jacobian of Gauss-Newton, WAIT A SECOND!!
        # Does the Jacobian J in Gauss-Newton need 64-digit accuracy, or does 32-digit/float64 Jacobian give linear convergence?
        # WAIT: If J has only 16 digits (float64), Newton still converges at 1e-16 per step (1e-8 -> 1e-24 -> 1e-40 in 2 steps!!)!
        # NO! When cond(J) ~ 1e8, float64 J loses 8 digits (only 8 digits per step), whereas 64-digit J gives 60 digits per step!
        # Even better: adding a 10-line C `a15_qd_axpy_arr` takes 0.01s to run! Let's use exact qd subtraction via C!
        # Subtract B_free - prod in exact 64-digit C99 qd!
        out = np.empty_like(B_free)
        self.lib.a15_qd_sub_arr(lenK * npts * n_free, dp_ptr(B_free), dp_ptr(prod), dp_ptr(out))
        out = out.reshape(lenK, npts, n_free, 4)
        # Convert Taylor power coeffs c[2,0] and c[0,2] to exact 2nd partial derivs (multiply by 2)
        if K >= 2:
            out[3] *= 2.0
            out[5] *= 2.0
        return np.ascontiguousarray(out)

    def _row_lc(self, w_lists: list[list[mp.mpf]], mats: list[np.ndarray]) -> np.ndarray:
        """Exact 64-digit row linear combination sum_t w[t, i] * mats[t][i, j]."""
        nterms = len(w_lists)
        m, n = mats[0].shape[0], mats[0].shape[1]
        w_arr = np.empty((nterms, m, 4), dtype=np.float64)
        for t in range(nterms):
            for i in range(m):
                w_arr[t, i] = mp_to_qd4(w_lists[t][i])
        M_arr = np.ascontiguousarray(np.stack(mats, axis=0))
        out = np.empty((m, n, 4), dtype=np.float64)
        self.lib.a15_qd_row_lincomb(m, n, nterms, dp_ptr(w_arr), dp_ptr(M_arr), dp_ptr(out))
        return out

    def eval_res_and_jac_qd(self, jet_qd4: np.ndarray, c1_free_qd4: np.ndarray, c2_free_qd4: np.ndarray,
                            u1_int: list[mp.mpf], v1_int: list[mp.mpf], u2_int: list[mp.mpf], v2_int: list[mp.mpf],
                            tau_edg: list[mp.mpf], w_edg: list[mp.mpf], D_gl: list[list[mp.mpf]],
                            grid_verts: tuple[mp.mpf, mp.mpf, mp.mpf], need_jac: bool = True,
                            recompute_mask: int = 7, pre_qd4: dict | None = None,
                            jet_fd: bool = True):
        if pre_qd4 is None:
            t_edg, _ = quintic_cluster_mp(tau_edg)
            m_e = len(t_edg)
            pre_qd4 = {
                "u1_int_qd4": mp_list_to_qd4_arr(u1_int),
                "v1_int_qd4": mp_list_to_qd4_arr(v1_int),
                "u2_int_qd4": mp_list_to_qd4_arr(u2_int),
                "v2_int_qd4": mp_list_to_qd4_arr(v2_int),
                "t_edg": t_edg,
                "t_edg_qd4": mp_list_to_qd4_arr(t_edg),
                "w_edg_qd4": mp_list_to_qd4_arr(w_edg),
                "D_gl_qd4": mp_list_to_qd4_arr([D_gl[i][j] for i in range(m_e) for j in range(m_e)]),
            }
        t_j0 = time.time()
        self.prepare_jet(jet_qd4, recompute_mask=recompute_mask)
        state = {
            "f1_c": self.f1_cinfo, "f2_c": self.f2_cinfo,
            "c1_rhs": self.c1_rhs_sol_qd4, "M1_map": self.M1_map_qd4,
            "c2_rhs": self.c2_rhs_sol_qd4, "M2_map": self.M2_map_qd4,
        }
        r_vec, aux = self._eval_res_on_ctx(self.ctx, state, jet_qd4, c1_free_qd4, c2_free_qd4,
                                           u1_int, v1_int, u2_int, v2_int, tau_edg, w_edg, D_gl,
                                           grid_verts, n_threads=self.n_threads, return_aux=True,
                                           pre_qd4=pre_qd4)
        if not need_jac:
            return r_vec, None
        t_base = time.time() - t_j0

        m_rows = len(r_vec)
        n_jet, n1f, n2f, ntot = self.n_jet, self.n1_free, self.n2_free, self.n_tot
        # Column-major J of shape (ntot, m_rows, 4) for direct handoff to a15_qd_qr_ls!
        J_col = np.zeros((ntot, m_rows, 4), dtype=np.float64)
        c1_sl = slice(n_jet, n_jet + n1f)
        c2_sl = slice(n_jet + n1f, ntot)

        w_e12, w_e24, w_e8, w_inc, w_ang, w_vol = mp.mpf(3), mp.mpf(3), mp.mpf(10), mp.mpf(10), mp.mpf(3), mp.mpf(20)
        row = 0

        # 1a) PDE1 wrt c1_free
        n_p1_r = len(u1_int)
        P1_int = self._project_cheb_basis(0, state, u1_int, v1_int, K=2, n_threads=self.n_threads)
        hu1, hv1, huu1, huv1, hvv1 = aux["hu1"], aux["hv1"], aux["huu1"], aux["huv1"], aux["hvv1"]
        g1, ig1, num1 = aux["g1"], aux["ig1"], aux["num1"]
        dp1 = [(-2*hv1[i]*huv1[i] + 2*hu1[i]*hvv1[i])*ig1[i] - 3*hu1[i]*num1[i]*ig1[i]/g1[i] for i in range(n_p1_r)]
        dq1 = [(2*hv1[i]*huu1[i] - 2*hu1[i]*huv1[i])*ig1[i] - 3*hv1[i]*num1[i]*ig1[i]/g1[i] for i in range(n_p1_r)]
        w_uu1 = [(1 + hv1[i]**2)*ig1[i] for i in range(n_p1_r)]
        w_uv1 = [-2*hu1[i]*hv1[i]*ig1[i] for i in range(n_p1_r)]
        w_vv1 = [(1 + hu1[i]**2)*ig1[i] for i in range(n_p1_r)]
        blk = self._row_lc([dp1, dq1, w_uu1, w_uv1, w_vv1], [P1_int[1], P1_int[2], P1_int[3], P1_int[4], P1_int[5]])
        J_col[c1_sl, row:row + n_p1_r] = np.transpose(blk, (1, 0, 2))
        row += n_p1_r

        # 1b) PDE2 wrt c2_free
        n_p2_r = len(u2_int)
        P2_int = self._project_cheb_basis(1, state, u2_int, v2_int, K=2, n_threads=self.n_threads)
        hu2, hv2, huu2, huv2, hvv2 = aux["hu2"], aux["hv2"], aux["huu2"], aux["huv2"], aux["hvv2"]
        g2, ig2, num2 = aux["g2"], aux["ig2"], aux["num2"]
        dp2 = [(-2*hv2[i]*huv2[i] + 2*hu2[i]*hvv2[i])*ig2[i] - 3*hu2[i]*num2[i]*ig2[i]/g2[i] for i in range(n_p2_r)]
        dq2 = [(2*hv2[i]*huu2[i] - 2*hu2[i]*huv2[i])*ig2[i] - 3*hv2[i]*num2[i]*ig2[i]/g2[i] for i in range(n_p2_r)]
        w_uu2 = [(1 + hv2[i]**2)*ig2[i] for i in range(n_p2_r)]
        w_uv2 = [-2*hu2[i]*hv2[i]*ig2[i] for i in range(n_p2_r)]
        w_vv2 = [(1 + hu2[i]**2)*ig2[i] for i in range(n_p2_r)]
        blk = self._row_lc([dp2, dq2, w_uu2, w_uv2, w_vv2], [P2_int[1], P2_int[2], P2_int[3], P2_int[4], P2_int[5]])
        J_col[c2_sl, row:row + n_p2_r] = np.transpose(blk, (1, 0, 2))
        row += n_p2_r

        m = len(tau_edg)

        # 2) e12 wrt c1_free
        P1_12 = self._project_cheb_basis(0, state, aux["u1_12"], aux["y_12"], K=1, n_threads=self.n_threads)
        hu12, hv12, huu12, huv12, N12 = aux["hu1_12"], aux["hv1_12"], aux["huu1_12"], aux["huv1_12"], aux["N1_12"]
        w0, w1, w2 = [], [], []
        for i in range(m):
            g12 = 1 + hu12[i]**2 + hv12[i]**2
            dNx_p = -E1_U[0]/mp.sqrt(g12) - hu12[i]*N12[i][0]/g12
            dNx_q = -E1_V[0]/mp.sqrt(g12) - hv12[i]*N12[i][0]/g12
            du_f = -mp.mpf(1) / (hu12[i] - 2)
            w0.append(w_e12 * (dNx_p * huu12[i] + dNx_q * huv12[i]) * du_f)
            w1.append(w_e12 * dNx_p)
            w2.append(w_e12 * dNx_q)
        blk = self._row_lc([w0, w1, w2], [P1_12[0], P1_12[1], P1_12[2]])
        J_col[c1_sl, row:row + m] = np.transpose(blk, (1, 0, 2))
        row += m

        # 3) e24 wrt c2_free
        P2_24 = self._project_cheb_basis(1, state, aux["u2_24"], aux["v2_24"], K=1, n_threads=self.n_threads)
        hu24, hv24, huu24, huv24, N24 = aux["hu2_24"], aux["hv2_24"], aux["huu2_24"], aux["huv2_24"], aux["N2_24"]
        cu, cn = E2_U[0], N2_0[0]
        w0, w1, w2 = [], [], []
        for i in range(m):
            g24 = 1 + hu24[i]**2 + hv24[i]**2
            dNx_p = -E2_U[0]/mp.sqrt(g24) - hu24[i]*N24[i][0]/g24
            dNx_q = -E2_V[0]/mp.sqrt(g24) - hv24[i]*N24[i][0]/g24
            du_f = -cn / (cu + cn * hu24[i])
            w0.append(w_e24 * (dNx_p * huu24[i] + dNx_q * huv24[i]) * du_f)
            w1.append(w_e24 * dNx_p)
            w2.append(w_e24 * dNx_q)
        blk = self._row_lc([w0, w1, w2], [P2_24[0], P2_24[1], P2_24[2]])
        J_col[c2_sl, row:row + m] = np.transpose(blk, (1, 0, 2))
        row += m

        # 4) e8 wrt c2_free
        P2_e8 = self._project_cheb_basis(1, state, [mp.mpf(0)] * m, aux["v_e8"], K=0, n_threads=self.n_threads)
        blk = self._row_lc([[w_e8] * m], [P2_e8[0]])
        J_col[c2_sl, row:row + m] = np.transpose(blk, (1, 0, 2))
        row += m

        # 5) e48 incidence + angle wrt c1_free, c2_free
        P1_48b = self._project_cheb_basis(0, state, aux["u1b"], aux["v1b"], K=1, n_threads=self.n_threads)
        P1_48a = self._project_cheb_basis(0, state, aux["u1a"], aux["v1a"], K=1, n_threads=self.n_threads)
        P2_48 = self._project_cheb_basis(1, state, aux["u2_48"], aux["v2_48"], K=1, n_threads=self.n_threads)
        q1, q2 = aux["q1"], aux["q2"]
        q1y, q2y = apply_c3_mp(q1), apply_c3_mp(q2)
        hu1b, hv1b, huu1b, huv1b, hvv1b, N1b = aux["hu1b"], aux["hv1b"], aux["huu1b"], aux["huv1b"], aux["hvv1b"], aux["N1b"]
        hu1a, hv1a, huu1a, huv1a, hvv1a, N1a = aux["hu1a"], aux["hv1a"], aux["huu1a"], aux["huv1a"], aux["hvv1a"], aux["N1a"]
        hu2_48, hv2_48, huu2_48, huv2_48, hvv2_48, N2_48 = aux["hu2_48"], aux["hv2_48"], aux["huu2_48"], aux["huv2_48"], aux["hvv2_48"], aux["N2_48"]

        # Precompute scalar IFT coefficients at each of the m e48 points:
        # da = a_b * P1b[0] + a_a * P1a[0], db = b_b * P1b[0] + b_a * P1a[0]
        ab_l, aa_l, bb_l, ba_l = [], [], [], []
        for i in range(m):
            g1v = [hu1b[i]*E1_U[k] + hv1b[i]*E1_V[k] - N1_0[k] for k in range(3)]
            g2v = apply_c3T_mp([hu1a[i]*E1_U[k] + hv1a[i]*E1_V[k] - N1_0[k] for k in range(3)])
            j11, j12 = mp_vec_dot(g1v, q1), mp_vec_dot(g1v, q2)
            j21, j22 = mp_vec_dot(g2v, q1), mp_vec_dot(g2v, q2)
            det = j11*j22 - j12*j21
            ab_l.append(-j22 / det); aa_l.append(j12 / det)
            bb_l.append(j21 / det);  ba_l.append(-j11 / det)

        # Incidence wrt c1_free and c2_free
        q1_e2u, q2_e2u = mp_vec_dot(q1, E2_U), mp_vec_dot(q2, E2_U)
        q1_e2v, q2_e2v = mp_vec_dot(q1, E2_V), mp_vec_dot(q2, E2_V)
        q1_n2, q2_n2 = mp_vec_dot(q1, N2_0), mp_vec_dot(q2, N2_0)
        wi_b, wi_a = [], []
        for i in range(m):
            f_a = hu2_48[i]*q1_e2u + hv2_48[i]*q1_e2v - q1_n2
            f_b = hu2_48[i]*q2_e2u + hv2_48[i]*q2_e2v - q2_n2
            wi_b.append(w_inc * (f_a * ab_l[i] + f_b * bb_l[i]))
            wi_a.append(w_inc * (f_a * aa_l[i] + f_b * ba_l[i]))
        blk = self._row_lc([wi_b, wi_a], [P1_48b[0], P1_48a[0]])
        J_col[c1_sl, row:row + m] = np.transpose(blk, (1, 0, 2))
        blk2 = self._row_lc([[w_inc] * m], [P2_48[0]])
        J_col[c2_sl, row:row + m] = np.transpose(blk2, (1, 0, 2))
        row += m

        # Angle e48 (3 components) wrt c1_free and c2_free
        q1_e1u, q2_e1u = mp_vec_dot(q1, E1_U), mp_vec_dot(q2, E1_U)
        q1_e1v, q2_e1v = mp_vec_dot(q1, E1_V), mp_vec_dot(q2, E1_V)
        q1y_e1u, q2y_e1u = mp_vec_dot(q1y, E1_U), mp_vec_dot(q2y, E1_U)
        q1y_e1v, q2y_e1v = mp_vec_dot(q1y, E1_V), mp_vec_dot(q2y, E1_V)
        for comp in range(3):
            wc1_b0, wc1_a0, wc1_bu, wc1_bv, wc1_au, wc1_av = [], [], [], [], [], []
            wc2_u, wc2_v = [], []
            for i in range(m):
                gb = 1 + hu1b[i]**2 + hv1b[i]**2
                dNb_p = -E1_U[comp]/mp.sqrt(gb) - hu1b[i]*N1b[i][comp]/gb
                dNb_q = -E1_V[comp]/mp.sqrt(gb) - hv1b[i]*N1b[i][comp]/gb

                ga = 1 + hu1a[i]**2 + hv1a[i]**2
                dNa_p_raw = [-E1_U[k]/mp.sqrt(ga) - hu1a[i]*N1a[i][k]/ga for k in range(3)]
                dNa_q_raw = [-E1_V[k]/mp.sqrt(ga) - hv1a[i]*N1a[i][k]/ga for k in range(3)]
                dNa_p = apply_c3T_mp(dNa_p_raw)[comp]
                dNa_q = apply_c3T_mp(dNa_q_raw)[comp]

                g2e = 1 + hu2_48[i]**2 + hv2_48[i]**2
                dN2_p = -E2_U[comp]/mp.sqrt(g2e) - hu2_48[i]*N2_48[i][comp]/g2e
                dN2_q = -E2_V[comp]/mp.sqrt(g2e) - hv2_48[i]*N2_48[i][comp]/g2e

                # Derivative wrt da and db of (N1b + N2_48 - N1a_rot)[comp]
                c_da = (dNb_p*(huu1b[i]*q1_e1u + huv1b[i]*q1_e1v) + dNb_q*(huv1b[i]*q1_e1u + hvv1b[i]*q1_e1v)
                        + dN2_p*(huu2_48[i]*q1_e2u + huv2_48[i]*q1_e2v) + dN2_q*(huv2_48[i]*q1_e2u + hvv2_48[i]*q1_e2v)
                        - dNa_p*(huu1a[i]*q1y_e1u + huv1a[i]*q1y_e1v) - dNa_q*(huv1a[i]*q1y_e1u + hvv1a[i]*q1y_e1v))
                c_db = (dNb_p*(huu1b[i]*q2_e1u + huv1b[i]*q2_e1v) + dNb_q*(huv1b[i]*q2_e1u + hvv1b[i]*q2_e1v)
                        + dN2_p*(huu2_48[i]*q2_e2u + huv2_48[i]*q2_e2v) + dN2_q*(huv2_48[i]*q2_e2u + hvv2_48[i]*q2_e2v)
                        - dNa_p*(huu1a[i]*q2y_e1u + huv1a[i]*q2y_e1v) - dNa_q*(huv1a[i]*q2y_e1u + hvv1a[i]*q2y_e1v))

                wc1_b0.append(w_ang * (c_da * ab_l[i] + c_db * bb_l[i]))
                wc1_a0.append(w_ang * (c_da * aa_l[i] + c_db * ba_l[i]))
                wc1_bu.append(w_ang * dNb_p); wc1_bv.append(w_ang * dNb_q)
                wc1_au.append(-w_ang * dNa_p); wc1_av.append(-w_ang * dNa_q)
                wc2_u.append(w_ang * dN2_p); wc2_v.append(w_ang * dN2_q)

            blk1 = self._row_lc([wc1_b0, wc1_a0, wc1_bu, wc1_bv, wc1_au, wc1_av],
                                [P1_48b[0], P1_48a[0], P1_48b[1], P1_48b[2], P1_48a[1], P1_48a[2]])
            blk2 = self._row_lc([wc2_u, wc2_v], [P2_48[1], P2_48[2]])
            for i in range(m):
                r_idx = row + 3 * i + comp
                J_col[c1_sl, r_idx] = blk1[i]
                J_col[c2_sl, r_idx] = blk2[i]
        row += 3 * m

        # 6) Volume wrt c1_free: EXACT derivative of the DISCRETE volume functional
        #      V_h = 8 * sum_ij WJ_ij(c) * f(U_ij(c), V_ij(c); c),   f = h - u h_u - v h_v,
        #    by reverse accumulation through the Coons transfinite grid: the grid nodes and Jacobian weights move
        #    with the free boundary curves e12 / e48 and the mirror midpoint m12 (implicit function theorem).
        #    (The continuum shape derivative 24 * int dh du dv differs from this by the quadrature error ~1e-5
        #    relative, which the large cancelling Hermite-locked bulk response amplifies to O(1e-1).)
        vd = aux["vol"]
        tv = vd["t"]
        Dm = np.array([[D_gl[i][j] for j in range(m)] for i in range(m)], dtype=object)
        Um = np.array(aux["U1v"], dtype=object).reshape(m, m)
        Vm = np.array(aux["V1v"], dtype=object).reshape(m, m)
        WJm = np.array(aux["WJ1v"], dtype=object).reshape(m, m)
        hm = np.array(vd["h"], dtype=object).reshape(m, m)
        hum = np.array(vd["hu"], dtype=object).reshape(m, m)
        hvm = np.array(vd["hv"], dtype=object).reshape(m, m)
        huum = np.array(vd["huu"], dtype=object).reshape(m, m)
        huvm = np.array(vd["huv"], dtype=object).reshape(m, m)
        hvvm = np.array(vd["hvv"], dtype=object).reshape(m, m)
        dua, dva = Dm @ Um, Dm @ Vm            # d/da:  sum_k D[i][k] P[k][j]
        dub, dvb = Um @ Dm.T, Vm @ Dm.T        # d/db:  sum_k D[j][k] P[i][k]
        jac = dua * dvb - dva * dub
        W2 = np.array([[w_edg[i] * w_edg[j] for j in range(m)] for i in range(m)], dtype=object)
        sgn = np.array([[mp.mpf(1) if jac[i, j] > 0 else mp.mpf(-1) for j in range(m)] for i in range(m)], dtype=object)
        fm = hm - Um * hum - Vm * hvm
        fU = -(Um * huum + Vm * huvm)
        fV = -(Um * huvm + Vm * hvvm)
        omega = 8 * W2 * sgn * fm
        gU = 8 * WJm * fU + Dm.T @ (omega * dvb) - (omega * dva) @ Dm
        gV = 8 * WJm * fV + (omega * dua) @ Dm - Dm.T @ (omega * dub)
        ta = np.array(tv, dtype=object)
        one_m_t = np.array([1 - x for x in tv], dtype=object)
        BU = gU @ one_m_t                      # d/d bot_u[i]
        TU, TV = gU @ ta, gV @ ta              # d/d top[i]
        LU, LV = one_m_t @ gU, one_m_t @ gV    # d/d lft[j]
        RU = ta @ gU                           # d/d rgt_u[j]
        C10U = -(ta @ gU @ one_m_t)            # d/d c10_u
        g_um = sum(tv[i] * BU[i] for i in range(m)) + C10U
        q1v, q2v = vd["q1"], vd["q2"]
        q1yv, q2yv = apply_c3_mp(q1v), apply_c3_mp(q2v)
        a1u, a1v = mp_vec_dot(q1v, E1_U), mp_vec_dot(q1v, E1_V)
        a2u, a2v = mp_vec_dot(q2v, E1_U), mp_vec_dot(q2v, E1_V)
        y1u, y1v = mp_vec_dot(q1yv, E1_U), mp_vec_dot(q1yv, E1_V)
        y2u, y2v = mp_vec_dot(q2yv, E1_U), mp_vec_dot(q2yv, E1_V)
        w12v, w48b, w48a = [], [], []
        for n in range(m):
            w12v.append(w_vol * RU[n] * (-mp.mpf(1) / (vd["hu_e12"][n] - 2)))
            g_a = TU[m - 1 - n] * a1u + TV[m - 1 - n] * a1v + LU[n] * y1u + LV[n] * y1v
            g_b = TU[m - 1 - n] * a2u + TV[m - 1 - n] * a2v + LU[n] * y2u + LV[n] * y2v
            g1v = [vd["hu1b"][n] * E1_U[k] + vd["hv1b"][n] * E1_V[k] - N1_0[k] for k in range(3)]
            g2v = apply_c3T_mp([vd["hu1a"][n] * E1_U[k] + vd["hv1a"][n] * E1_V[k] - N1_0[k] for k in range(3)])
            j11, j12 = mp_vec_dot(g1v, q1v), mp_vec_dot(g1v, q2v)
            j21, j22 = mp_vec_dot(g2v, q1v), mp_vec_dot(g2v, q2v)
            det = j11 * j22 - j12 * j21
            ab_n, aa_n, bb_n, ba_n = -j22 / det, j12 / det, j21 / det, -j11 / det
            w48b.append(w_vol * (g_a * ab_n + g_b * bb_n))
            w48a.append(w_vol * (g_a * aa_n + g_b * ba_n))
        wm12 = w_vol * g_um * (-mp.mpf(1) / (vd["hu_m12"] - 2))
        wd0 = [w_vol * 8 * x for x in aux["WJ1v"]]
        wdu = [-w_vol * 8 * aux["WJ1v"][k] * aux["U1v"][k] for k in range(m * m)]
        wdv = [-w_vol * 8 * aux["WJ1v"][k] * aux["V1v"][k] for k in range(m * m)]

        def acc_row(weights, basis):
            wrow = np.ascontiguousarray(mp_list_to_qd4_arr(weights).reshape(1, len(weights), 4))
            outr = np.empty((1, n1f, 4), dtype=np.float64)
            self.lib.a15_qd_matmul(1, len(weights), n1f, dp_ptr(wrow), dp_ptr(np.ascontiguousarray(basis)), dp_ptr(outr), 1)
            return qd4_arr_to_mp_list(outr[0])

        P1_vol = self._project_cheb_basis(0, state, aux["U1v"], aux["V1v"], K=1, n_threads=self.n_threads)
        P1_vb = self._project_cheb_basis(
            0, state,
            list(vd["u_e12"]) + [vd["u_m12"]] + list(vd["u1b"]) + list(vd["u1a"]),
            list(vd["y_e12"]) + [mp.mpf(0)] + list(vd["v1b"]) + list(vd["v1a"]),
            K=0, n_threads=self.n_threads)
        parts = [acc_row(wd0, P1_vol[0]), acc_row(wdu, P1_vol[1]), acc_row(wdv, P1_vol[2]),
                 acc_row(w12v + [wm12] + w48b + w48a, P1_vb[0])]
        J_col[c1_sl, row] = mp_list_to_qd4_arr([sum(pt[k] for pt in parts) for k in range(n1f)])

        # 7) Parallel 64-digit forward FD (eps = 1e-24 -> 24 exact digits!) for the n_jet corner scalars!
        # Map each jet index k -> exact orbit recompute_mask (0 for rigid placement ak,bk,si,om24,om16;
        # 3 for dp; 1 for 24k modes; 2 for 16i modes; 4 for 6d modes)!
        def mask_for_jet(k: int) -> int:
            if k < 5:
                return 0
            if k == 5:
                return 3  # dp affects 24k and 16i
            if k < 6 + self.n_h24:
                return 1
            if k < 6 + self.n_h24 + self.n_h16:
                return 2
            return 4

        if not jet_fd:
            # Bulk-only Jacobian (jet columns left identically zero; caller solves on columns n_jet:)
            print(f"      [jac timings: base={t_base:.1f}s, bulk={time.time()-t_j0-t_base:.1f}s, jetFD=skipped]", flush=True)
            return r_vec, np.ascontiguousarray(J_col)

        eps_mp = mp.mpf("1e-24")
        edge_warm = aux["edge_warm"]

        def fd_col_worker(k: int):
            w_ctx = self._make_ctx()
            try:
                # Clone already-solved base K4 series (0.0001s) and ONLY recompute the affected orbit!
                self.lib.a15_ctx_clone_series(w_ctx, self.ctx)
                mk = mask_for_jet(k)
                jp = jet_qd4.copy()
                jp[k] = mp_to_qd4(qd4_to_mp(jet_qd4[k]) + eps_mp)
                st_p = self._prepare_jet_on_ctx(w_ctx, jp, recompute_mask=mk, n_threads=1)
                rp = self._eval_res_on_ctx(w_ctx, st_p, jp, c1_free_qd4, c2_free_qd4,
                                           u1_int, v1_int, u2_int, v2_int, tau_edg, w_edg, D_gl,
                                           grid_verts, n_threads=1, return_aux=False, edge_warm=edge_warm,
                                           pre_qd4=pre_qd4)
                col = mp_list_to_qd4_arr([(rp[i] - r_vec[i]) / eps_mp for i in range(m_rows)])
                return k, col
            finally:
                self.lib.a15_ctx_destroy(w_ctx)

        # Run ALL n_jet FD columns in parallel across 16 cores (each clones base series + warm-starts edges!)
        t_fd0 = time.time()
        with ThreadPoolExecutor(max_workers=min(16, n_jet)) as ex:
            futs = [ex.submit(fd_col_worker, k) for k in range(n_jet)]
            for fut in futs:
                k, col = fut.result()
                J_col[k] = col
        print(f"      [jac timings: base={t_base:.1f}s, bulk={t_fd0-t_j0-t_base:.1f}s, jetFD={time.time()-t_fd0:.1f}s]", flush=True)

        return r_vec, np.ascontiguousarray(J_col)

    # =========================================================================
    # Exact 64-Digit Taylor2D(4) H^2_{0.75}(cyl) & S_cell Diagnostics
    # =========================================================================

    def integrals_mp(self, jet_qd4: np.ndarray, c1_free_qd4: np.ndarray, c2_free_qd4: np.ndarray,
                     n_gl: int, p_cluster: int) -> dict:
        """64-digit volume / area integrals on an n_gl x n_gl Gauss-Legendre Coons grid with order-p
        smoothstep clustering (all corner singularities tau^(p*nu) -> spectrally small for large p)."""
        self.prepare_jet(jet_qd4, recompute_mask=7)
        state = {
            "f1_c": self.f1_cinfo, "f2_c": self.f2_cinfo,
            "c1_rhs": self.c1_rhs_sol_qd4, "M1_map": self.M1_map_qd4,
            "c2_rhs": self.c2_rhs_sol_qd4, "M2_map": self.M2_map_qd4,
        }
        c1_full, c2_full = self.reconstruct_poly_coeffs(state, c1_free_qd4, c2_free_qd4)
        ak_mp, bk_mp, si_mp = qd4_to_mp(jet_qd4[0]), qd4_to_mp(jet_qd4[1]), qd4_to_mp(jet_qd4[2])
        tau, w_tau = leggauss_mp(n_gl)
        _, dt_dtau = smoothstep_cluster_mp(tau, p_cluster)
        U1, V1, J1, U2, V2, J2, X_e12, X_e24, D = self.build_domain_points_mp(
            self.ctx, c1_full, c2_full, ak_mp, bk_mp, si_mp, tau, cluster=True,
            n_threads=self.n_threads, p_cluster=p_cluster)
        m = n_gl
        h1 = self.eval_h_vals_mp(self.ctx, 0, c1_full, U1, V1, K=1, n_threads=self.n_threads)
        h2 = self.eval_h_vals_mp(self.ctx, 1, c2_full, U2, V2, K=1, n_threads=self.n_threads)
        area1 = area2 = vol = mp.mpf(0)
        for i in range(m):
            for j in range(m):
                k = i * m + j
                w = w_tau[i] * w_tau[j]
                area1 += w * mp.sqrt(1 + h1[1][k] ** 2 + h1[2][k] ** 2) * J1[k]
                vol += 8 * w * (h1[0][k] - U1[k] * h1[1][k] - V1[k] * h1[2][k]) * J1[k]
                area2 += w * mp.sqrt(1 + h2[1][k] ** 2 + h2[2][k] ** 2) * J2[k]
        area3_a = sum((bk_mp * w_tau[i] * dt_dtau[i]) * (1 - X_e12[i][2]) for i in range(m))
        dy_e24 = [sum(D[i][k] * X_e24[k][1] for k in range(m)) for i in range(m)]
        area3_b = sum(w_tau[i] * (-dy_e24[i]) * (1 - X_e24[i][2]) for i in range(m))
        area3 = area3_a + area3_b
        return {"vol_Z12": vol, "area_F1_half": area1, "area_F2_half": area2, "area_F3_quarter": area3,
                "S_cell": 12 * area1 + 12 * area2 + 6 * area3}

    def volume_qd(self, jet_qd4: np.ndarray, c1_free_qd4: np.ndarray, c2_free_qd4: np.ndarray,
                  n_gl: int, p_cluster: int) -> mp.mpf:
        """V(Z12) on an n_gl x n_gl Gauss-Legendre Coons grid with order-p smoothstep clustering, evaluated on
        the pure-C quad-double path (transfinite grid + Jacobian weights + volume sum), so that the large
        n_gl needed for |V - 1| ~ 1e-25 stays affordable. The mapped integrand has an endpoint singularity
        tau^(p*nu2 - 1) (edge tangents vary like r^(nu2 - 1) at the K4 vertices), i.e. the rule converges
        like n_gl^(-2 p nu2): measured n^-9.87 for p = 3."""
        self.prepare_jet(jet_qd4, recompute_mask=7)
        c1_full, _ = self.reconstruct_poly_coeffs(_state_of(self), c1_free_qd4, c2_free_qd4)
        ak_mp, bk_mp, si_mp = qd4_to_mp(jet_qd4[0]), qd4_to_mp(jet_qd4[1]), qd4_to_mp(jet_qd4[2])
        tau, w_tau = leggauss_mp(n_gl)
        t_nodes = smoothstep_cluster_mp(tau, p_cluster)[0]
        D = gl_diff_matrix_mp(tau)
        m = n_gl
        nt = self.n_threads
        _, _, _, _, _, _, X_e12 = self.solve_edge_e12_mp(self.ctx, c1_full, ak_mp, [bk_mp * t for t in t_nodes], nt)
        u1_e12 = [proj_F1_mp(X)[0] for X in X_e12]
        v1_e12 = [proj_F1_mp(X)[1] for X in X_e12]
        u1_m12 = self.solve_edge_e12_mp(self.ctx, c1_full, ak_mp, [mp.mpf(0)], 1)[0][0]
        _, u1b, v1b, u1a, v1a, _, _, _ = self.solve_edge_e48_mp(self.ctx, c1_full, t_nodes, ak_mp, bk_mp, si_mp, nt)
        u10 = proj_F1_mp([ak_mp, mp.mpf(0), bk_mp])[0]
        u11, v11, _ = proj_F1_mp([si_mp, si_mp, si_mp])
        u12, v12, _ = proj_F1_mp([mp.mpf(0), bk_mp, ak_mp])
        t_q = mp_list_to_qd4_arr(t_nodes)
        w_q = mp_list_to_qd4_arr(w_tau)
        D_q = mp_list_to_qd4_arr([D[i][j] for i in range(m) for j in range(m)])
        bot_q = np.ascontiguousarray(mp_list_to_qd4_arr(
            [x for t in t_nodes for x in (u10 + t * (u1_m12 - u10), mp.mpf(0))]).reshape(m, 2, 4))
        top_q = np.ascontiguousarray(mp_list_to_qd4_arr(
            [x for i in range(m) for x in (u1b[m - 1 - i], v1b[m - 1 - i])]).reshape(m, 2, 4))
        lft_q = np.ascontiguousarray(mp_list_to_qd4_arr(
            [x for j in range(m) for x in (u1a[j], v1a[j])]).reshape(m, 2, 4))
        rgt_q = np.ascontiguousarray(mp_list_to_qd4_arr(
            [x for j in range(m) for x in (u1_e12[j], v1_e12[j])]).reshape(m, 2, 4))
        cor_q = mp_list_to_qd4_arr([u10, mp.mpf(0), u1_m12, mp.mpf(0), u12, v12, u11, v11])
        U_q = np.empty((m * m, 4), dtype=np.float64)
        V_q = np.empty((m * m, 4), dtype=np.float64)
        WJ_q = np.empty((m * m, 4), dtype=np.float64)
        self.lib.a15_qd_transfinite_grid(m, dp_ptr(t_q), dp_ptr(w_q), dp_ptr(D_q), dp_ptr(bot_q), dp_ptr(top_q),
                                         dp_ptr(lft_q), dp_ptr(rgt_q), dp_ptr(cor_q),
                                         dp_ptr(U_q), dp_ptr(V_q), dp_ptr(WJ_q))
        h_t1 = self.eval_h_t2d(self.ctx, 0, c1_full, U_q, V_q, K=1, n_threads=nt)
        vol_q = np.empty(4, dtype=np.float64)
        self.lib.a15_qd_vol_sum(m * m, dp_ptr(U_q), dp_ptr(V_q), dp_ptr(h_t1), dp_ptr(WJ_q), dp_ptr(vol_q))
        return qd4_to_mp(vol_q)

    def compute_full_diagnostics(self, jet_qd4: np.ndarray, c1_free_qd4: np.ndarray, c2_free_qd4: np.ndarray,
                                 n_gl: int = 36, r0_f: float = 0.14, gamma_f: float = 2.75) -> dict:
        self.prepare_jet(jet_qd4, recompute_mask=7)
        state = {
            "f1_c": self.f1_cinfo, "f2_c": self.f2_cinfo,
            "c1_rhs": self.c1_rhs_sol_qd4, "M1_map": self.M1_map_qd4,
            "c2_rhs": self.c2_rhs_sol_qd4, "M2_map": self.M2_map_qd4,
        }
        c1_full, c2_full = self.reconstruct_poly_coeffs(state, c1_free_qd4, c2_free_qd4)
        ak_mp, bk_mp, si_mp, dp_mp = qd4_to_mp(jet_qd4[0]), qd4_to_mp(jet_qd4[1]), qd4_to_mp(jet_qd4[2]), qd4_to_mp(jet_qd4[5])

        tau, w_tau = leggauss_mp(n_gl)
        _, dt_dtau = quintic_cluster_mp(tau)
        U1, V1, J1, U2, V2, J2, X_e12, X_e24, D = self.build_domain_points_mp(
            self.ctx, c1_full, c2_full, ak_mp, bk_mp, si_mp, tau, cluster=True, n_threads=self.n_threads
        )
        m = n_gl
        W2d = [w_tau[i] * w_tau[j] for i in range(m) for j in range(m)]
        npts = m * m

        # Evaluate exact Taylor2D(4) on ALL n_gl x n_gl interior quadrature points for F1 & F2!
        u1q, v1q = mp_list_to_qd4_arr(U1), mp_list_to_qd4_arr(V1)
        u2q, v2q = mp_list_to_qd4_arr(U2), mp_list_to_qd4_arr(V2)
        h1_t4 = self.eval_h_t2d(self.ctx, 0, c1_full, u1q, v1q, K=4, n_threads=self.n_threads)
        h2_t4 = self.eval_h_t2d(self.ctx, 1, c2_full, u2q, v2q, K=4, n_threads=self.n_threads)

        pde1_t2 = np.empty((npts, 6, 4), dtype=np.float64)
        pde2_t2 = np.empty((npts, 6, 4), dtype=np.float64)
        dp_q = np.array(mp_to_qd4(dp_mp), dtype=np.float64)
        zero_q = np.zeros(4, dtype=np.float64)
        self.lib.a15_eval_pde_t2d2_from_h_t2d4(npts, dp_ptr(h1_t4), dp_ptr(dp_q), dp_ptr(pde1_t2))
        self.lib.a15_eval_pde_t2d2_from_h_t2d4(npts, dp_ptr(h2_t4), dp_ptr(zero_q), dp_ptr(pde2_t2))

        # Compute exact area, volume, L^inf PDE, and dimensionless H^2_{gamma-2}(cyl) norm!
        area_F1_h = mp.mpf(0)
        vol_Z12 = mp.mpf(0)
        area_F2_h = mp.mpf(0)
        # Corner coords for distance r = min_c dist(pt, c)
        c1_pts = [(float(self.f1_cinfo[c][0]), float(self.f1_cinfo[c][1])) for c in range(3)]
        c2_pts = [(float(self.f2_cinfo[c][0]), float(self.f2_cinfo[c][1])) for c in range(3)]

        max_pde1 = max_pde2 = 0.0
        h2_cyl_sq = [0.0, 0.0]  # F1, F2
        h1_cyl_sq = [0.0, 0.0]
        l2_cyl_sq = [0.0, 0.0]
        for i in range(npts):
            h1 = qd4_to_mp(h1_t4[i, 0]); hu1 = qd4_to_mp(h1_t4[i, 1]); hv1 = qd4_to_mp(h1_t4[i, 2])
            sq1 = mp.sqrt(1 + hu1*hu1 + hv1*hv1)
            area_F1_h += W2d[i] * sq1 * J1[i]
            vol_Z12 += 8 * W2d[i] * (h1 - U1[i]*hu1 - V1[i]*hv1) * J1[i]

            hu2 = qd4_to_mp(h2_t4[i, 1]); hv2 = qd4_to_mp(h2_t4[i, 2])
            sq2 = mp.sqrt(1 + hu2*hu2 + hv2*hv2)
            area_F2_h += W2d[i] * sq2 * J2[i]

            # Exact PDE, grad PDE, hess PDE in float64 (already exact to 16 sig figs of tiny ~1e-22!)
            f1 = pde1_t2[i, 0, 0]; f1u = pde1_t2[i, 1, 0]; f1v = pde1_t2[i, 2, 0]
            f1uu = 2.0 * pde1_t2[i, 3, 0]; f1uv = pde1_t2[i, 4, 0]; f1vv = 2.0 * pde1_t2[i, 5, 0]
            if abs(f1) > max_pde1:
                max_pde1 = abs(f1)
            r1 = min(math.hypot(float(U1[i]) - uc, float(V1[i]) - vc) for uc, vc in c1_pts)
            rho1 = min(r1 / r0_f, 1.0)
            dA1 = float(W2d[i] * sq1 * J1[i])
            t0_1 = (r0_f ** 2) * (rho1 ** (2.0 - 2.0 * gamma_f)) * (f1 * f1)
            t1_1 = (r0_f ** 4) * (rho1 ** (4.0 - 2.0 * gamma_f)) * (f1u * f1u + f1v * f1v)
            t2_1 = (r0_f ** 6) * (rho1 ** (6.0 - 2.0 * gamma_f)) * (f1uu * f1uu + 2.0 * f1uv * f1uv + f1vv * f1vv)
            l2_cyl_sq[0] += t0_1 * dA1
            h1_cyl_sq[0] += (t0_1 + t1_1) * dA1
            h2_cyl_sq[0] += (t0_1 + t1_1 + t2_1) * dA1

            f2 = pde2_t2[i, 0, 0]; f2u = pde2_t2[i, 1, 0]; f2v = pde2_t2[i, 2, 0]
            f2uu = 2.0 * pde2_t2[i, 3, 0]; f2uv = pde2_t2[i, 4, 0]; f2vv = 2.0 * pde2_t2[i, 5, 0]
            if abs(f2) > max_pde2:
                max_pde2 = abs(f2)
            r2 = min(math.hypot(float(U2[i]) - uc, float(V2[i]) - vc) for uc, vc in c2_pts)
            rho2 = min(r2 / r0_f, 1.0)
            dA2 = float(W2d[i] * sq2 * J2[i])
            t0_2 = (r0_f ** 2) * (rho2 ** (2.0 - 2.0 * gamma_f)) * (f2 * f2)
            t1_2 = (r0_f ** 4) * (rho2 ** (4.0 - 2.0 * gamma_f)) * (f2u * f2u + f2v * f2v)
            t2_2 = (r0_f ** 6) * (rho2 ** (6.0 - 2.0 * gamma_f)) * (f2uu * f2uu + 2.0 * f2uv * f2uv + f2vv * f2vv)
            l2_cyl_sq[1] += t0_2 * dA2
            h1_cyl_sq[1] += (t0_2 + t1_2) * dA2
            h2_cyl_sq[1] += (t0_2 + t1_2 + t2_2) * dA2

        area_F3_a = sum((bk_mp * w_tau[i] * dt_dtau[i]) * (1 - X_e12[i][2]) for i in range(m))
        dy_e24 = [sum(D[i][k] * X_e24[k][1] for k in range(m)) for i in range(m)]
        area_F3_b = sum(w_tau[i] * (-dy_e24[i]) * (1 - X_e24[i][2]) for i in range(m))
        area_F3_q = area_F3_a + area_F3_b
        S_cell = 12 * area_F1_h + 12 * area_F2_h + 6 * area_F3_q

        # Edge holdout L^inf residuals on n_gl clustered points
        t_edg, _ = quintic_cluster_mp(tau)
        _, _, hu12, hv12, _, _, _ = self.solve_edge_e12_mp(self.ctx, c1_full, ak_mp, [bk_mp * t for t in t_edg], self.n_threads)
        r_e12 = max(float(abs(self.normal_F1_mp(hu12[i], hv12[i])[0] - mp.mpf("0.5"))) for i in range(m))
        _, _, hu24, hv24, _, _, _ = self.solve_edge_e24_mp(self.ctx, c2_full, t_edg, ak_mp, bk_mp, self.n_threads)
        r_e24 = max(float(abs(self.normal_F2_mp(hu24[i], hv24[i])[0] + mp.mpf("0.5"))) for i in range(m))
        _, v22, _ = proj_F2_mp([si_mp, si_mp, si_mp])
        r_e8 = max(float(abs(x)) for x in self.eval_h_vals_mp(self.ctx, 1, c2_full, [mp.mpf(0)]*m, [v22*t for t in t_edg], K=0, n_threads=self.n_threads)[0])
        X48, u1b, v1b, u1a, v1a, _, _, _ = self.solve_edge_e48_mp(self.ctx, c1_full, t_edg, ak_mp, bk_mp, si_mp, self.n_threads)
        u2_48 = [proj_F2_mp(X)[0] for X in X48]; v2_48 = [proj_F2_mp(X)[1] for X in X48]; h2_t = [proj_F2_mp(X)[2] for X in X48]
        h2_48, hu2_48, hv2_48 = self.eval_h_vals_mp(self.ctx, 1, c2_full, u2_48, v2_48, K=1, n_threads=self.n_threads)
        r_inc48 = max(float(abs(h2_48[i] - h2_t[i])) for i in range(m))
        _, hu1b, hv1b = self.eval_h_vals_mp(self.ctx, 0, c1_full, u1b, v1b, K=1, n_threads=self.n_threads)
        _, hu1a, hv1a = self.eval_h_vals_mp(self.ctx, 0, c1_full, u1a, v1a, K=1, n_threads=self.n_threads)
        r_ang48 = 0.0
        for i in range(m):
            nb = self.normal_F1_mp(hu1b[i], hv1b[i]); n2 = self.normal_F2_mp(hu2_48[i], hv2_48[i])
            na = apply_c3T_mp(self.normal_F1_mp(hu1a[i], hv1a[i]))
            d = math.sqrt(sum(float(nb[k] + n2[k] - na[k]) ** 2 for k in range(3)))
            if d > r_ang48:
                r_ang48 = d

        return {
            "S_cell_str": mp.nstr(S_cell, 35),
            "S_cell": float(S_cell),
            "Delta_p_str": mp.nstr(dp_mp, 35),
            "V_Z12_err": float(abs(vol_Z12 - 1)),
            "max_Linf": {
                "PDE1": max_pde1, "PDE2": max_pde2,
                "e12": r_e12, "e24": r_e24, "e8": r_e8, "inc48": r_inc48, "ang48": r_ang48,
            },
            "cyl_norms_r0_0.14_g_2.75": {
                "L2_cyl": math.sqrt(l2_cyl_sq[0] + l2_cyl_sq[1]),
                "H1_cyl": math.sqrt(h1_cyl_sq[0] + h1_cyl_sq[1]),
                "H2_cyl": math.sqrt(h2_cyl_sq[0] + h2_cyl_sq[1]),
                "H2_cyl_F1": math.sqrt(h2_cyl_sq[0]),
                "H2_cyl_F2": math.sqrt(h2_cyl_sq[1]),
            },
        }


def build_collocation_points_mp(ans: A15QDSurrogate, jet_qd4: np.ndarray, c1_free_qd4: np.ndarray,
                                c2_free_qd4: np.ndarray, n_int: int):
    ans.prepare_jet(jet_qd4, recompute_mask=7)
    st = {
        "f1_c": ans.f1_cinfo, "f2_c": ans.f2_cinfo,
        "c1_rhs": ans.c1_rhs_sol_qd4, "M1_map": ans.M1_map_qd4,
        "c2_rhs": ans.c2_rhs_sol_qd4, "M2_map": ans.M2_map_qd4,
    }
    c1_full, c2_full = ans.reconstruct_poly_coeffs(st, c1_free_qd4, c2_free_qd4)
    ak_mp, bk_mp, si_mp = qd4_to_mp(jet_qd4[0]), qd4_to_mp(jet_qd4[1]), qd4_to_mp(jet_qd4[2])
    tau_i = [(1 - mp.cos((k + mp.mpf("0.5")) * mp.pi / n_int)) / 2 for k in range(n_int)]
    U1, V1, _, U2, V2, _, _, _, _ = ans.build_domain_points_mp(
        ans.ctx, c1_full, c2_full, ak_mp, bk_mp, si_mp, tau_i, cluster=False, n_threads=ans.n_threads
    )
    # Add geometric corner rings down to r = 1e-3 to anchor all higher Mellin modes sharply!
    rs = [mp.mpf("1e-3"), mp.mpf("4e-3"), mp.mpf("1.5e-2")]
    angs = [-40, -20, 0, 20, 40]
    for ci in range(3):
        u0, v0, _, m00, m01, m10, m11 = ans.f1_cinfo[ci]
        det = m00*m11 - m01*m10
        mi00, mi01, mi10, mi11 = m11/det, -m01/det, -m10/det, m00/det
        for da in angs:
            th = mp.mpf(da) * mp.pi / 180
            ct, st_a = mp.cos(th), mp.sin(th)
            for r in rs:
                up = u0 + (mi00*ct + mi01*st_a)*r
                vp = v0 + (mi10*ct + mi11*st_a)*r
                if ci == 0 and vp < mp.mpf("-1e-12"):
                    continue
                U1.append(up); V1.append(vp)
    for ci in range(3):
        u0, v0, _, m00, m01, m10, m11 = ans.f2_cinfo[ci]
        det = m00*m11 - m01*m10
        mi00, mi01, mi10, mi11 = m11/det, -m01/det, -m10/det, m00/det
        for da in angs:
            th = mp.mpf(da) * mp.pi / 180
            ct, st_a = mp.cos(th), mp.sin(th)
            for r in rs:
                up = u0 + (mi00*ct + mi01*st_a)*r
                vp = v0 + (mi10*ct + mi11*st_a)*r
                if ci == 0 and vp < mp.mpf("-1e-12"):
                    continue
                U2.append(up); V2.append(vp)
    return (ak_mp, bk_mp, si_mp), U1, V1, U2, V2


def _qd_axpy(base_qd4: np.ndarray, step_qd4: np.ndarray, off: int, n: int, alpha) -> np.ndarray:
    a = mp.mpf(alpha)
    return mp_list_to_qd4_arr([qd4_to_mp(base_qd4[i]) + a * qd4_to_mp(step_qd4[off + i]) for i in range(n)])


def _res_blocks(r, n1: int, n2: int, m: int) -> dict:
    out, o = {}, 0
    for name, ln in [("pde1", n1), ("pde2", n2), ("e12", m), ("e24", m), ("e8", m),
                     ("inc48", m), ("ang48", 3 * m), ("vol", 1)]:
        out[name] = float(mp.sqrt(sum(x * x for x in r[o:o + ln])))
        o += ln
    assert o == len(r)
    return out


def solve_qd_vp(ans: A15QDSurrogate, jet_qd4: np.ndarray, c1_free_qd4: np.ndarray, c2_free_qd4: np.ndarray,
                n_int: int, n_edge: int, max_outer: int = 40, max_inner: int = 10,
                lam0: float = 1e-10, step_tol: float = 1e-26, label: str = ""):
    """
    Nested variable-projection Levenberg-Marquardt in 64-digit quad-double.

    Why not joint Gauss-Newton (the stalled design): h = P_c + S_jet enters the residual through two large,
    almost exactly cancelling pieces. Measured at deg 28: the generalized eigenvalues of the bulk-reduced
    versus unreduced jet Gram matrices span 1e-18 .. 1, i.e. most Mellin-amplitude directions are reproduced
    by the Hermite-locked bulk polynomial to ~1e-9 relative, and a joint step moves ||J_jet dj|| ~ 3e2 against
    ||J_c dc|| ~ 3e2 to gain ~1e-5. The corner series S is nonlinear in the amplitudes (implicit graph
    reparameterization over the tilted tangent cone), with second-order error ~1e-3 * ||J_jet dj||^2, so a
    joint step only decreases the cost for alpha < ~5e-5. For FIXED jet the bulk problem is nearly linear
    and converges in a few cheap bulk-only Gauss-Newton steps. Hence:

      inner:  c*(jet) by bulk-only Gauss-Newton (jet held fixed) to convergence;
      outer:  one Householder QR of [J_c | J_jet | -r] at (jet, c*(jet)) gives the reduced n_jet x n_jet
              problem min ||R_jj dj - y_j||; dj solves (R_jj^T R_jj + lam * G) dj = R_jj^T y_j, where
              G = J_jet^T J_jet is the UNREDUCED jet Gram matrix (so the trust region bounds the true
              function-space size ||J_jet dj|| of the amplitude step, which is what drives the
              nonlinearity); the bulk follows by dc = G_c - H dj and is then re-solved (inner);
              lam adapts on the actual/predicted reduction ratio.
    Termination: the next jet step has ||J_jet dj|| < step_tol (the iteration converges quadratically to
    the least-squares minimum; step_tol = 1e-26 keeps the first-order drift of the single volume row, and
    hence |V(Z12) - 1|, below 1e-25), or 8 consecutive trial steps are rejected, or max_outer is reached.
    """
    tau_e, w_e = leggauss_mp(n_edge)
    D_gl = gl_diff_matrix_mp(tau_e)
    gv, u1_p, v1_p, u2_p, v2_p = build_collocation_points_mp(ans, jet_qd4, c1_free_qd4, c2_free_qd4, n_int)
    n1, n2, m = len(u1_p), len(u2_p), n_edge
    nj, n1f, n2f = ans.n_jet, ans.n1_free, ans.n2_free
    nc = n1f + n2f

    def res(j, a, b, jac=False, jet_fd=True):
        return ans.eval_res_and_jac_qd(j, a, b, u1_p, v1_p, u2_p, v2_p, tau_e, w_e, D_gl, gv, jac, 7, jet_fd=jet_fd)

    def cost_of(r):
        return sum(x * x for x in r)

    def inner(j, a, b, tag, verbose=True):
        """Bulk-only Gauss-Newton with backtracking at fixed jet; returns (a, b, r, cost)."""
        r, J = res(j, a, b, True, jet_fd=False)
        cost = cost_of(r)
        for it in range(max_inner):
            Jb = np.ascontiguousarray(J[nj:])
            b_neg = mp_list_to_qd4_arr([-x for x in r])
            sb = np.empty((nc, 4), dtype=np.float64)
            ans.lib.a15_qd_qr_ls(len(r), nc, dp_ptr(Jb), dp_ptr(b_neg), dp_ptr(sb),
                                 ctypes.c_double(0.0), ans.n_threads)
            accepted = False
            for alpha in (1.0, 0.5, 0.25, 0.125, 0.0625):
                a_n = _qd_axpy(a, sb, 0, n1f, alpha)
                b_n = _qd_axpy(b, sb, n1f, n2f, alpha)
                r_n, J_n = res(j, a_n, b_n, True, jet_fd=False)
                cost_n = cost_of(r_n)
                if cost_n < cost:
                    accepted = True
                    break
            if not accepted:
                break
            rel = float((cost - cost_n) / cost)
            a, b, r, J, cost = a_n, b_n, r_n, J_n, cost_n
            if verbose:
                print(f"      {tag} inner {it}: ||r||_2={mp.nstr(mp.sqrt(cost), 8)} (alpha={alpha:g}, rel_dec={rel:.2e})", flush=True)
            if rel < 1e-28:
                break
        return a, b, r, cost

    jet = jet_qd4.copy()
    c1f, c2f, r, cost = inner(jet, c1_free_qd4.copy(), c2_free_qd4.copy(), f"{label}[init]")
    print(f"    {label} start: ||r||_2={mp.nstr(mp.sqrt(cost), 8)} "
          f"blocks={ {k: float(f'{v:.2e}') for k, v in _res_blocks(r, n1, n2, m).items()} }", flush=True)

    lam = mp.mpf(lam0)
    for it in range(max_outer):
        t_it = time.time()
        r, J_col = res(jet, c1f, c2f, True)
        cost = cost_of(r)
        # Columns reordered: bulk first, jet last
        A = np.ascontiguousarray(np.concatenate([J_col[nj:], J_col[:nj]], axis=0))
        b_neg = mp_list_to_qd4_arr([-x for x in r])
        Rjj_q = np.empty((nj, nj, 4), dtype=np.float64)
        yj_q = np.empty((nj, 4), dtype=np.float64)
        G_q = np.empty((nc, 4), dtype=np.float64)
        H_q = np.empty((nc, nj, 4), dtype=np.float64)
        res2_q = np.empty(4, dtype=np.float64)
        ans.lib.a15_qd_qr_reduce(len(r), nc, nj, dp_ptr(A), dp_ptr(b_neg), dp_ptr(Rjj_q), dp_ptr(yj_q),
                                 dp_ptr(G_q), dp_ptr(H_q), dp_ptr(res2_q), ans.n_threads)
        R = mp.matrix(nj, nj)
        for i in range(nj):
            for j in range(i, nj):
                R[i, j] = qd4_to_mp(Rjj_q[i, j])
        y = mp.matrix([qd4_to_mp(yj_q[i]) for i in range(nj)])
        res2 = qd4_to_mp(res2_q)
        Nrm = R.T * R
        g = R.T * y
        # Trust-region metric: unreduced jet Gram matrix (float64 leading limbs suffice for a metric)
        Jj_f = np.array(J_col[:nj, :, 0])
        Gm_f = Jj_f @ Jj_f.T
        Gm = mp.matrix(nj, nj)
        for i in range(nj):
            for j in range(nj):
                Gm[i, j] = mp.mpf(float(Gm_f[i, j]))
        G = [qd4_to_mp(G_q[k]) for k in range(nc)]
        floor = mp.sqrt(res2)
        t_jac = time.time() - t_it

        accepted = False
        converged = False
        n_rej = 0
        while n_rej < 8:
            dj = mp.lu_solve(Nrm + lam * Gm, g)
            sdj = float(mp.sqrt((dj.T * Gm * dj)[0]))
            pred = res2 + sum(x * x for x in (R * dj - y))
            if sdj < step_tol or (cost - pred) <= mp.mpf("1e-45") * cost:
                converged = True
                break
            dc = [G[k] - sum(qd4_to_mp(H_q[k, j]) * dj[j] for j in range(nj)) for k in range(nc)]
            j_n = mp_list_to_qd4_arr([qd4_to_mp(jet[i]) + dj[i] for i in range(nj)])
            a0 = mp_list_to_qd4_arr([qd4_to_mp(c1f[i]) + dc[i] for i in range(n1f)])
            b0 = mp_list_to_qd4_arr([qd4_to_mp(c2f[i]) + dc[n1f + i] for i in range(n2f)])
            try:
                a_n, b_n, r_n, cost_n = inner(j_n, a0, b0, f"{label}[o{it}]", verbose=False)
            except (ZeroDivisionError, ValueError, FloatingPointError, OverflowError) as exc:
                print(f"      {label}[o{it}] lam={mp.nstr(lam, 3)}: inner failed ({type(exc).__name__})", flush=True)
                lam *= 100
                n_rej += 1
                continue
            rho = (cost - cost_n) / (cost - pred) if cost > pred else mp.mpf(0)
            print(f"      {label}[o{it}] lam={mp.nstr(lam, 3)}: ||r||_2 {mp.nstr(mp.sqrt(cost), 6)} -> {mp.nstr(mp.sqrt(cost_n), 6)} "
                  f"(pred {mp.nstr(mp.sqrt(pred), 6)}, rho={float(rho):+.3f}, ||J_jet dj||={sdj:.2e})", flush=True)
            if cost_n < cost:
                accepted = True
                if rho > mp.mpf("0.9"):
                    lam = max(lam / 10000, mp.mpf("1e-40"))
                elif rho > mp.mpf("0.5"):
                    lam = max(lam / 100, mp.mpf("1e-40"))
                elif rho < mp.mpf("0.25"):
                    lam = lam * 10
                break
            lam *= 100
            n_rej += 1
        if converged:
            print(f"    {label} converged at outer {it}: next step ||J_jet dj||={sdj:.2e} (tol {step_tol:g}, lam={mp.nstr(lam, 3)}, "
                  f"{n_rej} rejections), ||r||_2={mp.nstr(mp.sqrt(cost), 12)}, GN floor={mp.nstr(floor, 12)}", flush=True)
            break
        if not accepted:
            print(f"    {label} outer {it:2d}: no further decrease after {n_rej} rejections "
                  f"(||r||_2={mp.nstr(mp.sqrt(cost), 8)}, GN floor={mp.nstr(floor, 6)})", flush=True)
            break
        ratio = float(mp.sqrt(cost_n / cost))
        print(f"    {label} outer {it:2d}: ||r||_2={mp.nstr(mp.sqrt(cost), 8)} -> {mp.nstr(mp.sqrt(cost_n), 8)} "
              f"(ratio={ratio:.2e}, GN floor={mp.nstr(floor, 6)}, next lam={mp.nstr(lam, 3)}, jac {t_jac:.0f}s, iter {time.time() - t_it:.0f}s) "
              f"blocks={ {k: float(f'{v:.2e}') for k, v in _res_blocks(r_n, n1, n2, m).items()} }", flush=True)
        jet, c1f, c2f, r, cost = j_n, a_n, b_n, r_n, cost_n
    return jet, c1f, c2f


def _state_of(ans: A15QDSurrogate) -> dict:
    return {
        "f1_c": ans.f1_cinfo, "f2_c": ans.f2_cinfo,
        "c1_rhs": ans.c1_rhs_sol_qd4, "M1_map": ans.M1_map_qd4,
        "c2_rhs": ans.c2_rhs_sol_qd4, "M2_map": ans.M2_map_qd4,
    }


def warm_start_from_float64_deg24(ans: A15QDSurrogate, hom_bases: dict):
    """Jet from the float64 deg=24 locked-jet surrogate (16 higher Mellin amplitudes start at 0) and a
    float64 least-squares fit of the free bulk coefficients to that surface (L^inf ~ 1e-6)."""
    old_d24 = json.loads(OLD_SURR_JSON.read_text())["ladder"]["deg_24"]
    old_j10 = old_d24["jet10"]
    # old jet10 = [ak, bk, si, om24, om16, dp, c24_2, c6d_2, c24_3, c16_3]
    n_h24, n_h16, n_h6d = len(hom_bases[0]), len(hom_bases[1]), len(hom_bases[2])
    jet0_mp = [mp.mpf(str(old_j10[i])) for i in range(6)]
    j24 = [mp.mpf(0)] * n_h24; j24[0] = mp.mpf(str(old_j10[6])); j24[1] = mp.mpf(str(old_j10[8]))
    j16 = [mp.mpf(0)] * n_h16; j16[0] = mp.mpf(str(old_j10[9]))
    j6d = [mp.mpf(0)] * n_h6d; j6d[0] = mp.mpf(str(old_j10[7]))
    jet0 = mp_list_to_qd4_arr(jet0_mp + j24 + j16 + j6d)

    old_ans24 = old_s20a1.A15ExactLockedJetAnsatz(deg=24, include_high_sing=True)
    old_z24 = np.array(old_d24["z"], dtype=np.float64)
    c1f = np.zeros((ans.n1_free, 4), dtype=np.float64)
    c2f = np.zeros((ans.n2_free, 4), dtype=np.float64)
    ans.prepare_jet(jet0, recompute_mask=7)
    st0 = _state_of(ans)
    n_fit = max(24, ans.deg)
    k_i = np.arange(n_fit)
    tau_f = 0.5 * (1.0 - np.cos((k_i + 0.5) * math.pi / n_fit))
    _, _, _, U1f, V1f, _, U2f, V2f, _, _, _, _ = old_ans24.build_domain_points(old_z24, tau_f, cluster=False)
    u1l = [mp.mpf(float(x)) for x in U1f.ravel()]
    v1l = [mp.mpf(float(x)) for x in V1f.ravel()]
    u2l = [mp.mpf(float(x)) for x in U2f.ravel()]
    v2l = [mp.mpf(float(x)) for x in V2f.ravel()]
    h1_old = old_ans24.eval_h1(old_z24, U1f.ravel(), V1f.ravel())[0]
    h2_old = old_ans24.eval_h2(old_z24, U2f.ravel(), V2f.ravel())[0]
    c1f0, c2f0 = ans.reconstruct_poly_coeffs(st0, c1f, c2f)
    h1_0 = np.array([float(x) for x in ans.eval_h_vals_mp(ans.ctx, 0, c1f0, u1l, v1l, 0, ans.n_threads)[0]])
    h2_0 = np.array([float(x) for x in ans.eval_h_vals_mp(ans.ctx, 1, c2f0, u2l, v2l, 0, ans.n_threads)[0]])
    P1_fit = ans._project_cheb_basis(0, st0, u1l, v1l, 0, ans.n_threads)[0, :, :, 0]
    P2_fit = ans._project_cheb_basis(1, st0, u2l, v2l, 0, ans.n_threads)[0, :, :, 0]
    c1_w, *_ = np.linalg.lstsq(P1_fit, h1_old - h1_0, rcond=1e-13)
    c2_w, *_ = np.linalg.lstsq(P2_fit, h2_old - h2_0, rcond=1e-13)
    print(f"  Warm-start L^inf fit to float64 deg=24: F1={np.max(np.abs(P1_fit@c1_w-(h1_old-h1_0))):.2e}, "
          f"F2={np.max(np.abs(P2_fit@c2_w-(h2_old-h2_0))):.2e}", flush=True)
    c1f = mp_list_to_qd4_arr([mp.mpf(float(x)) for x in c1_w])
    c2f = mp_list_to_qd4_arr([mp.mpf(float(x)) for x in c2_w])
    return jet0, c1f, c2f


def transfer_free_coeffs(ans: A15QDSurrogate, prev_p1_modes: list, prev_c1_full: np.ndarray,
                         prev_p2_modes: list, prev_c2_full: np.ndarray):
    """Carry the bulk polynomial to a higher degree by (i, j) mode identity on the FULL coefficient set
    (modes absent at the lower degree start at 0). The lock-mode selection may differ between degrees; since
    the lower-degree polynomial satisfies the Hermite lock for the same jet, re-solving the lock at the new
    degree reproduces it exactly, so the starting surface is identical to the converged lower-degree one."""
    c1f = np.zeros((ans.n1_free, 4), dtype=np.float64)
    c2f = np.zeros((ans.n2_free, 4), dtype=np.float64)
    p1_map = {tuple(m): prev_c1_full[i] for i, m in enumerate(prev_p1_modes)}
    p2_map = {tuple(m): prev_c2_full[i] for i, m in enumerate(prev_p2_modes)}
    for i, m in enumerate(ans.p1_modes[ans.n_lock1:]):
        if tuple(m) in p1_map:
            c1f[i] = p1_map[tuple(m)]
    for i, m in enumerate(ans.p2_modes[ans.n_lock2:]):
        if tuple(m) in p2_map:
            c2f[i] = p2_map[tuple(m)]
    return c1f, c2f


TARGETS = {"H2_cyl": 1e-20, "max_Linf": 1e-20, "V_Z12_err": 1e-24}


def finalize_degree(ans: A15QDSurrogate, hom_bases: dict, jet: np.ndarray, c1f: np.ndarray, c2f: np.ndarray,
                    n_int: int, n_edge: int, vq: list, aq: list, ts: float):
    """Volume-target refinement, holdout diagnostics, accurate quadrature and the JSON ladder entry."""
    deg = ans.deg
    # Cancel the quadrature error of the discrete volume functional: shift its target by the accurately
    # integrated V(Z12) - 1 and re-solve (each re-solve also re-grids the PDE points on the current vertices).
    vol_hist = []
    for rnd in range(3):
        v_acc = ans.volume_qd(jet, c1f, c2f, vq[0][0], vq[0][1])
        vol_hist.append(mp.nstr(v_acc - 1, 6))
        print(f"    accurate V(Z12) - 1 = {mp.nstr(v_acc - 1, 6)} (GL{vq[0][0]}, smoothstep p={vq[0][1]}; "
              f"vol_target - 1 = {mp.nstr(ans.vol_target - 1, 6)})", flush=True)
        if rnd == 2 or (rnd >= 1 and abs(v_acc - 1) < mp.mpf("1e-26")):
            break
        ans.vol_target = ans.vol_target - (v_acc - 1)
        jet, c1f, c2f = solve_qd_vp(ans, jet, c1f, c2f, n_int=n_int, n_edge=n_edge,
                                    lam0=1e-30, label=f"deg{deg}/{'BCD'[rnd]}")

    diag = ans.compute_full_diagnostics(jet, c1f, c2f, n_gl=44)
    v_a = ans.volume_qd(jet, c1f, c2f, vq[0][0], vq[0][1])
    v_b = ans.volume_qd(jet, c1f, c2f, vq[1][0], vq[1][1])
    acc_a = ans.integrals_mp(jet, c1f, c2f, aq[0][0], aq[0][1])
    acc_b = ans.integrals_mp(jet, c1f, c2f, aq[1][0], aq[1][1])
    s_diff = float(abs(acc_a["S_cell"] - acc_b["S_cell"]))
    v_diff = float(abs(v_a - v_b))
    diag["V_Z12_err_GL44_quintic"] = diag["V_Z12_err"]
    diag["S_cell_str"] = mp.nstr(acc_b["S_cell"], 35)
    diag["S_cell"] = float(acc_b["S_cell"])
    diag["V_Z12_err"] = float(max(abs(v_a - 1), abs(v_b - 1)))
    diag["accurate_quadrature"] = {
        "volume_rule_a": {"n_gl": vq[0][0], "smoothstep_p": vq[0][1]},
        "volume_rule_b": {"n_gl": vq[1][0], "smoothstep_p": vq[1][1]},
        "V_Z12_minus_1_rule_a": mp.nstr(v_a - 1, 8),
        "V_Z12_minus_1_rule_b": mp.nstr(v_b - 1, 8),
        "V_Z12_rule_diff": v_diff,
        "area_rule_a": {"n_gl": aq[0][0], "smoothstep_p": aq[0][1]},
        "area_rule_b": {"n_gl": aq[1][0], "smoothstep_p": aq[1][1]},
        "S_cell_rule_diff": s_diff,
        "area_F1_half_str": mp.nstr(acc_b["area_F1_half"], 35),
        "area_F2_half_str": mp.nstr(acc_b["area_F2_half"], 35),
        "area_F3_quarter_str": mp.nstr(acc_b["area_F3_quarter"], 35),
        "vol_target_minus_1": mp.nstr(ans.vol_target - 1, 8),
        "V_Z12_minus_1_history": vol_hist,
    }
    cyl = diag["cyl_norms_r0_0.14_g_2.75"]
    print(f"  [DONE deg={deg} in {time.time()-ts:.1f}s]", flush=True)
    print(f"    S_cell  = {diag['S_cell_str']} (rule diff={s_diff:.2e})", flush=True)
    print(f"    Delta_p = {diag['Delta_p_str']} | V_Z12 err={diag['V_Z12_err']:.2e} (rule diff={v_diff:.2e})", flush=True)
    print(f"    Holdout L^inf: { {k: float(f'{v:.2e}') for k, v in diag['max_Linf'].items()} }", flush=True)
    print(f"    Cyl H^2_{{0.75}} (r0=0.14): H2={cyl['H2_cyl']:.3e} (F1={cyl['H2_cyl_F1']:.3e}, F2={cyl['H2_cyl_F2']:.3e}), "
          f"H1={cyl['H1_cyl']:.3e}, L2={cyl['L2_cyl']:.3e}", flush=True)

    ans.prepare_jet(jet, recompute_mask=7)
    c1_full, c2_full = ans.reconstruct_poly_coeffs(_state_of(ans), c1f, c2f)
    entry = {
        "n_tot": ans.n_tot, "n_jet": ans.n_jet, "n_lock1": ans.n_lock1, "n_lock2": ans.n_lock2,
        "n_int": n_int, "n_edge": n_edge,
        "diag": diag,
        "jet_str": [mp.nstr(qd4_to_mp(jet[i]), 55) for i in range(ans.n_jet)],
        "jet_labels": (["ak", "bk", "si", "om24", "om16", "dp"]
                       + [f"24k:{a}+{b}*nu2" for a, b, _ in hom_bases[0]]
                       + [f"16i:{a}+{b}*nu2" for a, b, _ in hom_bases[1]]
                       + [f"6d:{a}+{b}*nu2" for a, b, _ in hom_bases[2]]),
        "jet_qd4": jet.tolist(),
        "c1_free_qd4": c1f.tolist(), "c2_free_qd4": c2f.tolist(),
        "c1_full_qd4": c1_full.tolist(), "c2_full_qd4": c2_full.tolist(),
        "p1_modes": [list(m) for m in ans.p1_modes], "p2_modes": [list(m) for m in ans.p2_modes],
        "cheb_box": {"u1_mid": ans.u1_mid, "u1_rad": ans.u1_rad, "v1_rad": ans.v1_rad,
                     "u2_mid": ans.u2_mid, "u2_rad": ans.u2_rad, "v2_rad": ans.v2_rad},
        "solve_seconds": time.time() - ts,
    }
    return jet, c1f, c2f, entry, c1_full, c2_full


def build_payload(nu_max: float, k_herm: int, ladder: dict, elapsed_s: float) -> dict:
    """Top-level JSON: ladder + honest target check + observed algebraic convergence orders."""
    degs = sorted(int(k.split("_")[1]) for k in ladder)
    summary = []
    for d in degs:
        dg = ladder[f"deg_{d}"]["diag"]
        h2 = dg["cyl_norms_r0_0.14_g_2.75"]["H2_cyl"]
        linf = max(dg["max_Linf"].values())
        verr = dg["V_Z12_err"]
        summary.append({
            "deg": d, "H2_cyl": h2, "max_Linf_all": linf, "V_Z12_err": verr,
            "S_cell_str": dg["S_cell_str"], "Delta_p_str": dg["Delta_p_str"],
            "H2_cyl_met": bool(h2 <= TARGETS["H2_cyl"]),
            "max_Linf_met": bool(linf <= TARGETS["max_Linf"]),
            "V_Z12_err_met": bool(verr <= TARGETS["V_Z12_err"]),
            "targets_met": bool(h2 <= TARGETS["H2_cyl"] and linf <= TARGETS["max_Linf"]
                                and verr <= TARGETS["V_Z12_err"]),
        })
    fit = []
    for a, b in zip(summary[:-1], summary[1:]):
        lr = math.log(b["deg"] / a["deg"])
        fit.append({
            "deg_from": a["deg"], "deg_to": b["deg"],
            "H2_cyl_order": math.log(a["H2_cyl"] / b["H2_cyl"]) / lr,
            "max_Linf_order": math.log(a["max_Linf_all"] / b["max_Linf_all"]) / lr,
        })
    return {
        "nu_max": nu_max, "k_herm": k_herm,
        "evidence_note": ("Quad-double (64-digit) floating-point diagnostics of the surrogate on holdout grids "
                          "(GL44 quintic-clustered interior grid, clustered edge nodes); NOT interval-certified."),
        "targets": TARGETS,
        "summary": summary,
        "convergence_fit": fit,
        "all_targets_met_at_final_degree": bool(summary[-1]["targets_met"]) if summary else False,
        "elapsed_s": elapsed_s,
        "ladder": ladder,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--self-test-only", action="store_true")
    parser.add_argument("--nu-max", type=float, default=7.65)
    parser.add_argument("--k-herm", type=int, default=7)
    parser.add_argument("--degs", type=str, default="28,34,40")
    parser.add_argument("--resume", action="store_true",
                        help="reuse degrees already present in the output JSON (same nu_max / k_herm)")
    parser.add_argument("--vol-quad", type=str, default="240,5;320,5",
                        help="accurate V(Z12) rules 'n_gl,p;n_gl,p' on the C quad-double path "
                             "(first = working rule used for the volume-target shift, second = cross-check)")
    parser.add_argument("--area-quad", type=str, default="120,3;160,3",
                        help="accurate area rules 'n_gl,p;n_gl,p' (first = cross-check, second = reported value)")
    parser.add_argument("--out", type=str, default=str(OUT_JSON))
    args = parser.parse_args()
    out_json = Path(args.out)
    vq = [tuple(int(x) for x in part.split(",")) for part in args.vol_quad.split(";")]
    aq = [tuple(int(x) for x in part.split(",")) for part in args.area_quad.split(";")]
    assert len(vq) == 2 and len(aq) == 2

    t0 = time.time()
    lib = load_qd_lib()
    hom_bases = compute_exact_homogeneous_bases(args.nu_max)
    print(f"=== Spec S20 Gate 20A-1: 64-Digit Quad-Double Extended-Jet A15 Solver (nu_max={args.nu_max}, k_herm={args.k_herm}) ===", flush=True)
    print(f"  Symmetry-invariant homogeneous modes: 24k={len(hom_bases[0])}, 16i={len(hom_bases[1])}, 6d={len(hom_bases[2])}", flush=True)

    degs = [int(x) for x in args.degs.split(",")]

    # 1) Pre-Solve 64-Digit Asymptotic Self-Test (0 free bulk DOFs!)
    ans0 = A15QDSurrogate(lib, hom_bases, nu_max=args.nu_max, k_herm=args.k_herm, deg=degs[0])
    print(f"  Hermite lock cond (deg={degs[0]}, n_lock1={ans0.n_lock1}, n_lock2={ans0.n_lock2}): "
          f"cond_H1={ans0.cond_H1:.2e}, cond_H2={ans0.cond_H2:.2e}", flush=True)
    old_j10 = json.loads(OLD_SURR_JSON.read_text())["ladder"]["deg_24"]["jet10"]
    n_h24, n_h16, n_h6d = len(hom_bases[0]), len(hom_bases[1]), len(hom_bases[2])
    jet0_mp = [mp.mpf(str(old_j10[i])) for i in range(6)]
    j24 = [mp.mpf(0)] * n_h24; j24[0] = mp.mpf(str(old_j10[6])); j24[1] = mp.mpf(str(old_j10[8]))
    j16 = [mp.mpf(0)] * n_h16; j16[0] = mp.mpf(str(old_j10[9]))
    j6d = [mp.mpf(0)] * n_h6d; j6d[0] = mp.mpf(str(old_j10[7]))
    jet0_qd4 = mp_list_to_qd4_arr(jet0_mp + j24 + j16 + j6d)
    c1_z = np.zeros((ans0.n1_free, 4), dtype=np.float64)
    c2_z = np.zeros((ans0.n2_free, 4), dtype=np.float64)
    asym = ans0.verify_asymptotics(jet0_qd4, c1_z, c2_z)
    print("\n--- Pre-Solve 64-Digit Asymptotic Cancellation Self-Test (0 free bulk DOFs!) ---", flush=True)
    for k, v in asym.items():
        if "r1e-2" in v:
            print(f"  {k:14s}: slope={v['slope']:+.3f}  (1e-2={v['r1e-2']:.2e}, 1e-3={v['r1e-3']:.2e}, 1e-4={v['r1e-4']:.2e})", flush=True)
            assert v["slope"] > args.nu_max - 2.2, f"PDE cancellation failed at {k}: {v}"
        else:
            print(f"  {k:14s}: slope={v['slope']:+.3f}  (1e-2={v['t1e-2']:.2e} -> 1e-4={v['t1e-4']:.2e})", flush=True)
            if k.startswith("inc") or k.startswith("e8"):
                assert v["slope"] > args.nu_max - 0.3, f"Incidence cancellation failed at {k}: {v}"
            else:
                assert v["slope"] > args.nu_max - 1.3, f"Angle cancellation failed at {k}: {v}"
    print(f"  [PASS] ALL 6 CORNERS & ALL 4 EDGE ORBITS CANCEL SYMBOLICALLY THROUGH nu_max={args.nu_max}!\n", flush=True)
    ans0.close()
    if args.self_test_only:
        return

    # 2) Degree convergence ladder in 64-digit quad-double (nested variable-projection LM)
    ladder = {}
    if args.resume and out_json.exists():
        old = json.loads(out_json.read_text())
        if old.get("nu_max") == args.nu_max and old.get("k_herm") == args.k_herm:
            ladder = {k: v for k, v in old["ladder"].items() if int(k.split("_")[1]) in degs}
            print(f"  [resume] reusing degrees {sorted(ladder)} from {out_json.name}", flush=True)

    prev = None   # (jet_qd4, p1_modes, c1_full, p2_modes, c2_full)
    for deg in degs:
        key = f"deg_{deg}"
        if key in ladder:
            e = ladder[key]
            prev = (np.array(e["jet_qd4"], dtype=np.float64),
                    [tuple(m) for m in e["p1_modes"]], np.array(e["c1_full_qd4"], dtype=np.float64),
                    [tuple(m) for m in e["p2_modes"]], np.array(e["c2_full_qd4"], dtype=np.float64))
            continue
        ts = time.time()
        ans = A15QDSurrogate(lib, hom_bases, nu_max=args.nu_max, k_herm=args.k_herm, deg=deg)
        if prev is None:
            jet, c1f, c2f = warm_start_from_float64_deg24(ans, hom_bases)
        else:
            jet = prev[0]
            c1f, c2f = transfer_free_coeffs(ans, prev[1], prev[2], prev[3], prev[4])
        print(f"[Solving deg={deg}, n_tot={ans.n_tot} (n_jet={ans.n_jet}, n1f={ans.n1_free}, n2f={ans.n2_free})]", flush=True)
        n_int = deg + 6
        n_edge = deg + 10
        jet, c1f, c2f = solve_qd_vp(ans, jet, c1f, c2f, n_int=n_int, n_edge=n_edge,
                                    lam0=(1e-12 if prev is None else 1e-24), label=f"deg{deg}/A")

        jet, c1f, c2f, entry, c1_full, c2_full = finalize_degree(
            ans, hom_bases, jet, c1f, c2f, n_int, n_edge, vq, aq, ts)
        ladder[key] = entry
        prev = (jet, [tuple(m) for m in ans.p1_modes], c1_full, [tuple(m) for m in ans.p2_modes], c2_full)
        ans.close()

        # Incremental checkpoint save after each degree
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(build_payload(args.nu_max, args.k_herm, ladder, time.time() - t0), indent=2))

    payload = build_payload(args.nu_max, args.k_herm, ladder, time.time() - t0)
    out_json.write_text(json.dumps(payload, indent=2))
    print("\n=== Gate 20A-1 surrogate ladder summary (quad-double diagnostics, not interval-certified) ===", flush=True)
    for row in payload["summary"]:
        print(f"  deg {row['deg']:2d}: H2_cyl={row['H2_cyl']:.3e}  max_Linf={row['max_Linf_all']:.3e}  "
              f"V_Z12_err={row['V_Z12_err']:.2e}  targets_met={row['targets_met']}", flush=True)
    for row in payload["convergence_fit"]:
        print(f"  deg {row['deg_from']} -> {row['deg_to']}: H2_cyl ~ deg^(-{row['H2_cyl_order']:.2f}), "
              f"max_Linf ~ deg^(-{row['max_Linf_order']:.2f})", flush=True)
    print(f"  all targets met at final degree: {payload['all_targets_met_at_final_degree']}", flush=True)
    print(f"\nSaved 64-digit surrogate ladder to {out_json.name} (total {time.time()-t0:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
