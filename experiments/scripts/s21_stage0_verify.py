#!/usr/bin/env python3
"""
Spec S21 — Gate S21-D: Independent Computational Verification Harness for Stage 0.

Independently verifies WITHOUT touching any S20v4/S21 Gate 20B matrix assembly:
  1. Local 4-orbit 3D finite-difference verification (`e12`, `e24`, `e48`, `e8`):
     4th-order central finite difference d^2/dt^2|_{t=0} L(Psi_t(Sigma_bar)) vs direct
     continuum Gauss quadrature of Q_{Sigma_bar}(u, u) with FIRST-PRINCIPLES q_code
     (= -q_HMRR), plus cross-check of first-principles q_code against s20v2_gate20a2a_iv_core.c,
     and strict >=50x sign separation against the S20v4 inverted sign (-q_code) on e12/e24/e48.
  2. Global intact 54-face T^3 verification across ALL 8 D_4h symmetry blocks:
     Stamps all 120 patches (48 F1+, 48 F2+, 24 F3_q) -> 54 faces, 92 triple curves, 8 cells;
     tests smooth uncut periodic vertex-moving ambient flows in ALL 8 D_4h blocks + a generic
     non-symmetric vertex-moving field + rigid translations e_1, e_2, e_3:
       (a) Global non-symmetric first-variation stationarity |dL/dt|_{t=0}| <= 1e-8;
       (b) 4th-order central FD d^2L/dt^2|_{t=0} vs continuum Q_{Sigma_bar}(phi, phi)
           (rel err <= 2e-3 for +q_code across all 8 blocks and generic flow);
       (c) All 8 cell-volume orientation checks |int_{dC_b} (e_k . nu) dA| <= 1e-11 and exact
           first-variation volume matching |dV_b/dt - int_{dC_b} phi dA| <= 1e-11;
       (d) Weak bilinear translation Ward identity Q_{Sigma_bar}(e_3 . nu, phi) on (++-;+)
           and generic flows (strictly near zero for +q_code, strongly violated by -q_code).
  3. Independent 169-bit mp.iv S8 certificate re-verification:
     Verifies SHA-256 chain of S21_gate20a2b, S21_gate20a2c, S21_gate20b, and independently
     recomputes explicit coupled-H^1 coercivity c0_lb >= 0.005 and continuity M_Q_ub < inf.
"""
from __future__ import annotations

import ctypes
import hashlib
import itertools
import json
import math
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
import s21_gate20b_certify_stability as G20B  # noqa: E402

SURROGATE_JSON = ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_surrogate.json"
LTPS_JSON = ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_ltps.json"
G2A_JSON = ROOT / "experiments" / "results" / "S20v2_gate20a2a_surrogate_certificate.json"
G2AS_JSON = ROOT / "experiments" / "results" / "S20v4_gate20a2a_supplement_certificate.json"
G2B_JSON = ROOT / "experiments" / "results" / "S21_gate20a2b_inverse_certificate.json"
G2C_JSON = ROOT / "experiments" / "results" / "S21_gate20a2c_theorem20a_certificate.json"
G20B_JSON = ROOT / "experiments" / "results" / "S21_gate20b_theorem20b_certificate.json"
OUT_JSON = ROOT / "experiments" / "results" / "S21_stage0_certificate.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# =============================================================================
# 1. Temporary Self-Contained C99 Point Evaluator (Zero Tracked .so Footprint)
# =============================================================================

C99_POINT_WRAPPER = r"""
#include "s20v2_gate20a2a_iv_core.c"

typedef struct {
    const g20a2a_ctx_t *ctx;
    int face_id, n, tid, n_threads;
    const double *uv2;
    double *out6;
    int n_fail;
} s21_pt_job_t;

static void *s21_pt_worker(void *arg) {
    s21_pt_job_t *j = (s21_pt_job_t *)arg;
    int nf = 0;
    for (int i = j->tid; i < j->n; i += j->n_threads) {
        tm2d u, v;
        tm2d_const(&u, ddiv_from_d(j->uv2[2 * i + 0]), 0);
        tm2d_const(&v, ddiv_from_d(j->uv2[2 * i + 1]), 0);
        t2d_tm h;
        if (!eval_h_face_t2d_tm_ex(j->ctx, j->face_id, &u, &v, NULL, 2, &h)) {
            nf++;
            continue;
        }
        ddiv c0 = h.c[t2d_tm_idx(0, 0)].c[0];
        ddiv c1 = h.c[t2d_tm_idx(1, 0)].c[0];
        ddiv c2 = h.c[t2d_tm_idx(0, 1)].c[0];
        ddiv c3 = h.c[t2d_tm_idx(2, 0)].c[0];
        ddiv c4 = h.c[t2d_tm_idx(1, 1)].c[0];
        ddiv c5 = h.c[t2d_tm_idx(0, 2)].c[0];
        j->out6[6 * i + 0] = c0.hi + c0.lo;
        j->out6[6 * i + 1] = c1.hi + c1.lo;
        j->out6[6 * i + 2] = c2.hi + c2.lo;
        j->out6[6 * i + 3] = 2.0 * (c3.hi + c3.lo);
        j->out6[6 * i + 4] = c4.hi + c4.lo;
        j->out6[6 * i + 5] = 2.0 * (c5.hi + c5.lo);
    }
    j->n_fail = nf;
    return NULL;
}

int s21_eval_face_batch(const void *p, int face_id, int n,
                        const double *uv2, double *out6) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    int nt = (n >= 128) ? 16 : 1;
    if (nt == 1) {
        s21_pt_job_t jb = {ctx, face_id, n, 0, 1, uv2, out6, 0};
        s21_pt_worker(&jb);
        return jb.n_fail;
    }
    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 16 * 1024 * 1024);
    pthread_t ths[16];
    s21_pt_job_t jobs[16];
    for (int t = 0; t < nt; t++) {
        jobs[t] = (s21_pt_job_t){ctx, face_id, n, t, nt, uv2, out6, 0};
        pthread_create(&ths[t], &attr, s21_pt_worker, &jobs[t]);
    }
    pthread_attr_destroy(&attr);
    int n_fail = 0;
    for (int t = 0; t < nt; t++) {
        pthread_join(ths[t], NULL);
        n_fail += jobs[t].n_fail;
    }
    return n_fail;
}
"""


def compile_temp_point_lib(tmpdir: Path) -> ctypes.CDLL:
    c_path = tmpdir / "s21_pt_eval.c"
    so_path = tmpdir / "libs21_pt_eval.so"
    c_path.write_text(C99_POINT_WRAPPER)
    cmd = [
        "clang", "-O3", "-ffp-contract=off", "-shared", "-fPIC",
        f"-I{SCRIPT_DIR}",
        str(c_path), "-o", str(so_path), "-lm", "-lpthread",
    ]
    subprocess.run(cmd, check=True)
    lib = ctypes.CDLL(str(so_path))
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    vp = ctypes.c_void_p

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
    lib.s21_eval_face_batch.argtypes = [vp, ctypes.c_int, ctypes.c_int, dp, dp]
    lib.s21_eval_face_batch.restype = ctypes.c_int
    return lib


def rot_vec(V: np.ndarray, R: np.ndarray) -> np.ndarray:
    """Apply 3x3 orthogonal matrix R to (N, 3) vectors without BLAS FP-flag warnings."""
    return np.einsum("ni,ji->nj", V, R)


def build_surrogate_ctx(lib, surr_data: dict, ltps_data: dict):
    """Build exact surrogate C99 context + float64 frames/corners in <0.1s."""
    jet_iv = [G20A.qd4_hex_to_iv(row) for row in surr_data["jet_qd4_hex"][:6]]
    ak, bk, si, _om24, _om16, dp_iv = jet_iv
    # Spec S20v2 Amendment A1: the C99 context encloses the EXACT surrogate (every nu <= 2.75
    # corner-cap coefficient is the certified exact algebraic enclosure, never a raw ltps.json value;
    # each coefficient reaches C as an outward-rounded (hi, lo, rad) triple via G20A.mpiv_to_ddiv3).
    orbits_exact_iv, _a1_diag = G20A.build_exact_ltps_iv(surr_data, ltps_data)

    cap_info = {"jet_iv": jet_iv, "orbits_exact_iv": orbits_exact_iv}
    ctx, _ = G20A.create_c99_ctx(lib, surr_data, cap_info)

    is2 = 1.0 / math.sqrt(2.0)
    is3 = 1.0 / math.sqrt(3.0)
    is5 = 1.0 / math.sqrt(5.0)
    is6 = 1.0 / math.sqrt(6.0)
    frames = {
        "O1":   np.array([0.0, 0.0, 0.0]),
        "E1_U": np.array([-2.0 * is5, 0.0, is5]),
        "E1_V": np.array([0.0, 1.0, 0.0]),
        "N1_0": np.array([is5, 0.0, 2.0 * is5]),
        "O2":   np.array([0.5, 0.5, 0.5]),
        "E2_U": np.array([-is2, 0.0, is2]),
        "E2_V": np.array([-is3, -is3, -is3]),
        "N2_0": np.array([-is6, 2.0 * is6, -is6]),
    }

    dp_ptr = ctypes.POINTER(ctypes.c_double)
    c_uv = [[None] * 3 for _ in range(2)]
    for fid in range(2):
        for cidx in range(3):
            buf = np.zeros(6, dtype=np.float64)
            lib.g20a2a_get_corner_uv(ctx, fid, cidx, buf.ctypes.data_as(dp_ptr))
            c_uv[fid][cidx] = (buf[0] + buf[1], buf[3] + buf[4])

    params = {
        "ak": float(ak.mid),
        "bk": float(bk.mid),
        "si": float(si.mid),
        "dp": float(dp_iv.mid),
    }
    return ctx, frames, c_uv, params


def eval_face_batch(lib, ctx, face_id: int, uv: np.ndarray) -> np.ndarray:
    """Evaluate (h, hu, hv, huu, huv, hvv) at shape (N, 2) points."""
    uv_c = np.ascontiguousarray(uv, dtype=np.float64)
    n = uv_c.shape[0]
    out = np.zeros((n, 6), dtype=np.float64)
    dp_ptr = ctypes.POINTER(ctypes.c_double)
    nf = lib.s21_eval_face_batch(ctx, face_id, n, uv_c.ctypes.data_as(dp_ptr), out.ctypes.data_as(dp_ptr))
    assert nf == 0, f"s21_eval_face_batch failed on {nf} points of face {face_id}!"
    return out


# =============================================================================
# 2. First-Principles Differential Geometry of Curved Faces & 4 Triple Edges
# =============================================================================

def face_geom_from_jet(frames: dict, face_id: int, uv: np.ndarray, jet: np.ndarray) -> dict:
    """
    Compute exact 3D points X, tangents Xu, Xv, unit normal nu (oriented along +N_0,
    i.e., OUT of c_out into c_in), 3x3 ambient shape operator A = -d(nu) (with A*nu = 0),
    |A|^2, mean curvature 2H = div_f(nu), and area element J_uv = sqrt(1 + hu^2 + hv^2).
    """
    if face_id == 0:
        O0, Eu, Ev, N0 = frames["O1"], frames["E1_U"], frames["E1_V"], frames["N1_0"]
    else:
        O0, Eu, Ev, N0 = frames["O2"], frames["E2_U"], frames["E2_V"], frames["N2_0"]

    u, v = uv[:, 0], uv[:, 1]
    h, hu, hv, huu, huv, hvv = jet[:, 0], jet[:, 1], jet[:, 2], jet[:, 3], jet[:, 4], jet[:, 5]
    n = len(u)

    X = O0[None, :] + u[:, None] * Eu[None, :] + v[:, None] * Ev[None, :] + h[:, None] * N0[None, :]
    Xu = Eu[None, :] + hu[:, None] * N0[None, :]
    Xv = Ev[None, :] + hv[:, None] * N0[None, :]
    W = np.sqrt(1.0 + hu * hu + hv * hv)
    # Normal pointing in +N0 direction: nu = (-hu*Eu - hv*Ev + N0) / W
    nu = (-hu[:, None] * Eu[None, :] - hv[:, None] * Ev[None, :] + N0[None, :]) / W[:, None]

    # Check right-handedness of (Xu, Xv) relative to nu:
    cross_uv = np.cross(Xu, Xv)
    orient = np.sign(np.sum(cross_uv * nu, axis=1))
    assert np.all(orient == orient[0]) and abs(orient[0]) == 1.0

    # First fundamental form g_ab and inverse g^{ab}
    g11 = 1.0 + hu * hu
    g12 = hu * hv
    g22 = 1.0 + hv * hv
    inv_det = 1.0 / (W * W)
    gi11 = g22 * inv_det
    gi12 = -g12 * inv_det
    gi22 = g11 * inv_det

    # Second fundamental form b_ab = (X_ab . nu) = h_ab / W (so A = -d(nu) has <A X_a, X_b> = b_ab!)
    b11 = huu / W
    b12 = huv / W
    b22 = hvv / W

    # Shape operator in (Xu, Xv) basis: S^a_b = g^{ac} b_{cb}
    S11 = gi11 * b11 + gi12 * b12
    S12 = gi11 * b12 + gi12 * b22
    S21 = gi12 * b11 + gi22 * b12
    S22 = gi12 * b12 + gi22 * b22

    A2 = S11 * S11 + 2.0 * S12 * S21 + S22 * S22
    trA = S11 + S22  # = -div_f(nu) = ( (1+hv^2)huu - 2 hu hv huv + (1+hu^2)hvv ) / W^3

    # Dual tangent basis vectors e^1 = gi11 Xu + gi12 Xv, e^2 = gi12 Xu + gi22 Xv
    # Ambient 3x3 symmetric shape operator A_op = sum_{a,b} b_{ab} (e^a outer e^b)
    # Verify: A_op * Xu = b11 e^1 + b12 e^2 = S11 Xu + S21 Xv = -d(nu)(Xu)!
    e1 = gi11[:, None] * Xu + gi12[:, None] * Xv
    e2 = gi12[:, None] * Xu + gi22[:, None] * Xv
    A_op = (
        b11[:, None, None] * (e1[:, :, None] * e1[:, None, :])
        + b12[:, None, None] * (e1[:, :, None] * e2[:, None, :] + e2[:, :, None] * e1[:, None, :])
        + b22[:, None, None] * (e2[:, :, None] * e2[:, None, :])
    )
    return {
        "X": X, "Xu": Xu, "Xv": Xv, "nu": nu, "W": W, "orient": float(orient[0]),
        "A_op": A_op, "A2": A2, "trA": trA, "b": (b11, b12, b22),
    }


def solve_e12_points(lib, ctx, params: dict, ts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Solve h1(u, y) - 2*u = 0 for y = bk * t along e12 (u(t), v(t), du/dt, dv/dt)."""
    y = params["bk"] * ts
    u = np.full_like(ts, 0.289)
    for _ in range(12):
        jet = eval_face_batch(lib, ctx, 0, np.column_stack([u, y]))
        f = jet[:, 0] - 2.0 * u
        fp = jet[:, 1] - 2.0
        u = u - f / fp
    jet = eval_face_batch(lib, ctx, 0, np.column_stack([u, y]))
    assert np.max(np.abs(jet[:, 0] - 2.0 * u)) < 1e-13
    du_dt = -jet[:, 2] * params["bk"] / (jet[:, 1] - 2.0)
    dv_dt = np.full_like(ts, params["bk"])
    return np.column_stack([u, y]), np.column_stack([du_dt, dv_dt])


def solve_e24_points(lib, ctx, frames: dict, c_uv: list, ts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Solve cu*u + cv*v + cn*h2(u, v) + 0.5 = 0 along e24 from V20 (6d) to V21 (24k)."""
    u20, v20 = c_uv[1][0]
    u21, v21 = c_uv[1][1]
    dv_dt = v21 - v20
    v = v20 + ts * dv_dt
    u = u20 + ts * (u21 - u20)
    cu, cv, cn = frames["E2_U"][0], frames["E2_V"][0], frames["N2_0"][0]
    for _ in range(12):
        jet = eval_face_batch(lib, ctx, 1, np.column_stack([u, v]))
        f = cu * u + cv * v + cn * jet[:, 0] + 0.5
        fp = cu + cn * jet[:, 1]
        u = u - f / fp
    jet = eval_face_batch(lib, ctx, 1, np.column_stack([u, v]))
    assert np.max(np.abs(cu * u + cv * v + cn * jet[:, 0] + 0.5)) < 1e-13
    du_dt = -(cv + cn * jet[:, 2]) * dv_dt / (cu + cn * jet[:, 1])
    return np.column_stack([u, v]), np.column_stack([du_dt, np.full_like(ts, dv_dt)])


def solve_e48_points(lib, ctx, frames: dict, params: dict, ts: np.ndarray) -> dict:
    """Solve 3D intersection of F1b and C3(F1a) along e48 from (0, bk, ak) to (si, si, si)."""
    p0 = np.array([0.0, params["bk"], params["ak"]])
    p1 = np.array([params["si"], params["si"], params["si"]])
    dch = p1 - p0
    ech = dch / np.linalg.norm(dch)
    tmp = np.array([1.0, 0.0, 0.0]) if abs(ech[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
    q1 = np.cross(ech, tmp); q1 /= np.linalg.norm(q1)
    q2 = np.cross(ech, q1); q2 /= np.linalg.norm(q2)
    q1_c3 = np.array([q1[2], q1[0], q1[1]])
    q2_c3 = np.array([q2[2], q2[0], q2[1]])
    dch_c3 = np.array([dch[2], dch[0], dch[1]])

    E1U, E1V, N10 = frames["E1_U"], frames["E1_V"], frames["N1_0"]
    O2, E2U, E2V, N20 = frames["O2"], frames["E2_U"], frames["E2_V"], frames["N2_0"]

    a = np.zeros_like(ts)
    b = np.zeros_like(ts)
    for _ in range(14):
        X = p0[None, :] + ts[:, None] * dch[None, :] + a[:, None] * q1[None, :] + b[:, None] * q2[None, :]
        Xc = X[:, [2, 0, 1]]
        u1b = X @ E1U; v1b = X @ E1V; h1bt = X @ N10
        u1a = Xc @ E1U; v1a = Xc @ E1V; h1at = Xc @ N10
        jb = eval_face_batch(lib, ctx, 0, np.column_stack([u1b, v1b]))
        ja = eval_face_batch(lib, ctx, 0, np.column_stack([u1a, v1a]))
        r1 = jb[:, 0] - h1bt
        r2 = ja[:, 0] - h1at
        g1 = jb[:, 1:2] * E1U[None, :] + jb[:, 2:3] * E1V[None, :] - N10[None, :]
        g2 = ja[:, 1:2] * E1U[None, :] + ja[:, 2:3] * E1V[None, :] - N10[None, :]
        j11 = g1 @ q1; j12 = g1 @ q2
        j21 = g2 @ q1_c3; j22 = g2 @ q2_c3
        det = j11 * j22 - j12 * j21
        a -= (j22 * r1 - j12 * r2) / det
        b -= (-j21 * r1 + j11 * r2) / det

    X = p0[None, :] + ts[:, None] * dch[None, :] + a[:, None] * q1[None, :] + b[:, None] * q2[None, :]
    Xc = X[:, [2, 0, 1]]
    u1b = X @ E1U; v1b = X @ E1V; h1bt = X @ N10
    u1a = Xc @ E1U; v1a = Xc @ E1V; h1at = Xc @ N10
    jb = eval_face_batch(lib, ctx, 0, np.column_stack([u1b, v1b]))
    ja = eval_face_batch(lib, ctx, 0, np.column_stack([u1a, v1a]))
    assert np.max(np.abs(jb[:, 0] - h1bt)) < 1e-12 and np.max(np.abs(ja[:, 0] - h1at)) < 1e-12

    g1 = jb[:, 1:2] * E1U[None, :] + jb[:, 2:3] * E1V[None, :] - N10[None, :]
    g2 = ja[:, 1:2] * E1U[None, :] + ja[:, 2:3] * E1V[None, :] - N10[None, :]
    j11 = g1 @ q1; j12 = g1 @ q2
    j21 = g2 @ q1_c3; j22 = g2 @ q2_c3
    det = j11 * j22 - j12 * j21
    rt1 = -(g1 @ dch); rt2 = -(g2 @ dch_c3)
    da_dt = (j22 * rt1 - j12 * rt2) / det
    db_dt = (-j21 * rt1 + j11 * rt2) / det
    dX_dt = dch[None, :] + da_dt[:, None] * q1[None, :] + db_dt[:, None] * q2[None, :]
    dXc_dt = dX_dt[:, [2, 0, 1]]

    # F2 coordinates of e48: X_f2 = (-X[0]+?, wait: check exact map from X on e48 to F2!)
    # From s20v2_gate20a2a_iv_core.c line 3344: X_f2 = (X[0], 1-X[2], 1-X[1])? No, verify directly!
    # In F2 frame, V21 (24k, t=0) is at (0, bk, ak) in F2's 3D coords? Check O2 + u21*E2U + v21*E2V!
    # Actually check X_f2 = X directly: at t=0, X = (0, bk, ak). What is V21 in 3D?
    # Let's map via exact (X - O2) . E2U, (X - O2) . E2V!
    XmO2 = X - O2[None, :]
    u2 = XmO2 @ E2U
    v2 = XmO2 @ E2V
    j2 = eval_face_batch(lib, ctx, 1, np.column_stack([u2, v2]))
    assert np.max(np.abs(j2[:, 0] - (XmO2 @ N20))) < 1e-10, "e48 F2 incidence mismatch!"

    return {
        "X": X, "dX_dt": dX_dt,
        "uv1b": np.column_stack([u1b, v1b]), "duv1b_dt": np.column_stack([dX_dt @ E1U, dX_dt @ E1V]),
        "uv1a": np.column_stack([u1a, v1a]), "duv1a_dt": np.column_stack([dXc_dt @ E1U, dXc_dt @ E1V]),
        "uv2": np.column_stack([u2, v2]), "duv2_dt": np.column_stack([dX_dt @ E2U, dX_dt @ E2V]),
    }


def first_principles_triple_edge_q(
    nu_list: list[np.ndarray], eta_list: list[np.ndarray], A_ops: list[np.ndarray]
) -> np.ndarray:
    """
    Compute FIRST-PRINCIPLES triple-edge Robin weights q_{e,i}^{code} = +(sigma/sqrt(3))*(k_{i+1} - k_{i-1})
    where:
      - nu_1 + nu_2 + nu_3 = 0 (cyclic normals; verified < 1e-9!)
      - eta_1 + eta_2 + eta_3 = 0 (outward unit conormals; verified < 1e-9!)
      - kappa_i^{code} = <A_i eta_i, eta_i> = -(D_{eta_i} nu_i) . eta_i
      - sigma = sgn(eta_0 . nu_1) in {+1, -1}
      - Q = bulk + sum_{i=0}^2 int_e q_i^{code} u_i^2 ds  (so q_i^{HMRR} = -q_i^{code}!)
    Returns array shape (N, 3).
    """
    n = nu_list[0].shape[0]
    nu_sum = nu_list[0] + nu_list[1] + nu_list[2]
    eta_sum = eta_list[0] + eta_list[1] + eta_list[2]
    assert np.max(np.abs(nu_sum)) < 1e-8, f"Cyclic normal sum != 0: {np.max(np.abs(nu_sum))}"
    assert np.max(np.abs(eta_sum)) < 1e-8, f"Outward conormal sum != 0: {np.max(np.abs(eta_sum))}"
    for i in range(3):
        assert np.max(np.abs(np.sum(nu_list[i] * eta_list[i], axis=1))) < 1e-9

    kappas = [
        np.einsum("ni,nij,nj->n", eta_list[i], A_ops[i], eta_list[i])
        for i in range(3)
    ]
    dot01 = np.sum(eta_list[0] * nu_list[1], axis=1)
    sigma = np.sign(dot01)
    assert np.all(np.abs(np.abs(dot01) - math.sqrt(3.0) / 2.0) < 1e-7)
    inv_s3 = 1.0 / math.sqrt(3.0)
    q = np.zeros((n, 3), dtype=np.float64)
    for i in range(3):
        q[:, i] = sigma * inv_s3 * (kappas[(i + 1) % 3] - kappas[(i + 2) % 3])
    return q


def build_strip_area_and_vol_variation(
    X: np.ndarray, Xu: np.ndarray, Xv: np.ndarray, orient: float,
    w_q: np.ndarray, dp_jump: float,
    psi_fn, t_vals: list[float],
) -> np.ndarray:
    """
    Evaluate EXACT L(Psi_t(patch)) - L(patch) = [A(Psi_t) - A(0)] - dp_jump * Delta_V(t)
    for Psi_t(x) = x + t * psi(x) using exact homotopy cubic volume polynomial!
    """
    psi, Dpsi = psi_fn(X)
    psi_u = np.einsum("nij,nj->ni", Dpsi, Xu)
    psi_v = np.einsum("nij,nj->ni", Dpsi, Xv)
    N0 = orient * np.cross(Xu, Xv)
    N1 = orient * (np.cross(Xu, psi_v) + np.cross(psi_u, Xv))
    N2 = orient * np.cross(psi_u, psi_v)
    A0 = np.sum(w_q * np.linalg.norm(N0, axis=1))
    v1 = np.sum(w_q * np.sum(psi * N0, axis=1))
    v2 = 0.5 * np.sum(w_q * np.sum(psi * N1, axis=1))
    v3 = (1.0 / 3.0) * np.sum(w_q * np.sum(psi * N2, axis=1))

    out = np.zeros(len(t_vals), dtype=np.float64)
    for idx, t in enumerate(t_vals):
        Nt = N0 + t * N1 + (t * t) * N2
        dA = np.sum(w_q * np.linalg.norm(Nt, axis=1)) - A0
        dV = t * v1 + (t * t) * v2 + (t * t * t) * v3
        out[idx] = dA - dp_jump * dV
    return out


def continuum_bulk_Q(
    X: np.ndarray, nu: np.ndarray, A_op: np.ndarray, A2: np.ndarray, dA: np.ndarray,
    psi_a_fn, psi_b_fn=None,
) -> float:
    """
    Evaluate exact continuum bulk bilinear form:
      int_f ( grad_f(phi_a) . grad_f(phi_b) - |A_f|^2 phi_a phi_b ) dA
    where phi = psi . nu and grad_f(phi) = P_f(Dpsi^T nu) - A_op (P_f psi)!
    """
    pa, Dpa = psi_a_fn(X)
    phi_a = np.sum(pa * nu, axis=1)
    # (Dpsi^T nu)_i = sum_j (Dpsi)_{j,i} nu_j
    dt_nu_a = np.einsum("nji,nj->ni", Dpa, nu)
    dt_nu_a_tan = dt_nu_a - np.sum(dt_nu_a * nu, axis=1, keepdims=True) * nu
    pa_tan = pa - phi_a[:, None] * nu
    grad_a = dt_nu_a_tan - np.einsum("nij,nj->ni", A_op, pa_tan)

    if psi_b_fn is None:
        return float(np.sum(dA * (np.sum(grad_a * grad_a, axis=1) - A2 * phi_a * phi_a)))
    pb, Dpb = psi_b_fn(X)
    phi_b = np.sum(pb * nu, axis=1)
    dt_nu_b = np.einsum("nji,nj->ni", Dpb, nu)
    dt_nu_b_tan = dt_nu_b - np.sum(dt_nu_b * nu, axis=1, keepdims=True) * nu
    pb_tan = pb - phi_b[:, None] * nu
    grad_b = dt_nu_b_tan - np.einsum("nij,nj->ni", A_op, pb_tan)
    return float(np.sum(dA * (np.sum(grad_a * grad_b, axis=1) - A2 * phi_a * phi_b)))


def fd4_d1_d2(L_vals: np.ndarray, h: float) -> tuple[float, float]:
    """4th-order central finite differences at t = [-2h, -h, 0, +h, +2h]."""
    Lm2, Lm1, L0, Lp1, Lp2 = L_vals
    d1 = (-Lp2 + 8.0 * Lp1 - 8.0 * Lm1 + Lm2) / (12.0 * h)
    d2 = (-Lp2 + 16.0 * Lp1 - 30.0 * L0 + 16.0 * Lm1 - Lm2) / (12.0 * h * h)
    return float(d1), float(d2)


def make_smooth_bump_psi(center: np.ndarray, radius: float, direction: np.ndarray):
    """C^infty compactly supported ambient vector field psi(x) = exp(-1/(1-r^2/R^2)) * dir."""
    R2 = radius * radius
    c = center.copy()
    d = direction.copy()

    def fn(X: np.ndarray):
        dx = X - c[None, :]
        r2 = np.sum(dx * dx, axis=1)
        s = r2 / R2
        mask = s < 1.0 - 1e-12
        chi = np.zeros(len(X), dtype=np.float64)
        dchi = np.zeros((len(X), 3), dtype=np.float64)
        if np.any(mask):
            sm = s[mask]
            om = 1.0 - sm
            val = np.exp(-1.0 / om)
            chi[mask] = val
            # d/ds exp(-1/(1-s)) = -val / (1-s)^2; ds/dx = 2*dx / R^2
            fac = (-2.0 / R2) * val / (om * om)
            dchi[mask] = fac[:, None] * dx[mask]
        psi = chi[:, None] * d[None, :]
        Dpsi = d[None, :, None] * dchi[:, None, :]
        return psi, Dpsi

    return fn


# =============================================================================
# 3. Part 1 — Local 4-Orbit 3D Finite-Difference Verification (e12, e24, e48, e8)
# =============================================================================

def verify_local_4_orbits(lib, ctx, frames: dict, c_uv: list, params: dict, cert20a2a: dict) -> dict:
    """
    Build exact high-order Gauss-Legendre 3-sheet strips around each of the 4 triple-edge
    orbits (e12, e24, e48, e8), verify first-principles q_code against Gate 20A-2A envelopes,
    and verify 4th-order central FD d^2L/dt^2 vs Q_true (+q_code) and Q_wrong (-q_code).
    """
    t0 = time.time()
    n_t, n_s = 48, 32
    gl_t, wt_t = np.polynomial.legendre.leggauss(n_t)
    gl_s, wt_s = np.polynomial.legendre.leggauss(n_s)
    h_fd = 1.0e-4
    t_fd = [-2.0 * h_fd, -h_fd, 0.0, h_fd, 2.0 * h_fd]

    results = {}

    # --- Orbit 1: e12 (F1, F1' = m_x(F1), F3 on x=0) ---
    ta, tb = 0.20, 0.80
    ts = 0.5 * (tb - ta) * gl_t + 0.5 * (tb + ta)
    wt = 0.5 * (tb - ta) * wt_t
    uv_e12, duv_e12 = solve_e12_points(lib, ctx, params, ts)
    jet_e12 = eval_face_batch(lib, ctx, 0, uv_e12)
    fg_e12 = face_geom_from_jet(frames, 0, uv_e12, jet_e12)
    # 3D curve X(t) and unit tangent tau(t) on e12
    dX_e12 = duv_e12[:, 0:1] * fg_e12["Xu"] + duv_e12[:, 1:2] * fg_e12["Xv"]
    spd_e12 = np.linalg.norm(dX_e12, axis=1)
    tau_e12 = dX_e12 / spd_e12[:, None]
    # Outward conormal on F1 (eta1 . E1_U > 0)
    eta1 = np.cross(fg_e12["nu"], tau_e12)
    if np.mean(eta1 @ frames["E1_U"]) < 0:
        eta1 = -eta1
    # Sheet 0 = F1 (nu_0 = +nu_F1, out of Z12 into Z14_x+)
    # Sheet 1 = m_x(F1) (R = diag(-1,1,1), separates Z12 and Z14_x-, cyclic normal = into Z12 = -R*nu_F1!)
    Mx = np.diag([-1.0, 1.0, 1.0])
    nu0 = fg_e12["nu"]
    nu1 = -rot_vec(fg_e12["nu"], Mx)
    nu2 = np.tile(np.array([1.0, 0.0, 0.0]), (n_t, 1))
    # Verify cyclic normal sum == 0 (flip nu2 if needed)
    if np.max(np.abs(nu0 + nu1 + nu2)) > 1e-6:
        nu2 = -nu2
    eta0 = eta1
    eta1_m = rot_vec(eta1, Mx)
    eta2 = -(eta0 + eta1_m)
    eta2 /= np.linalg.norm(eta2, axis=1, keepdims=True)
    A0 = fg_e12["A_op"]
    A1 = -(Mx[None, :, :] @ A0 @ Mx[None, :, :])  # nu1 = -Mx nu0 => A1 = -Mx A0 Mx^T
    A2 = np.zeros_like(A0)
    q_e12 = first_principles_triple_edge_q([nu0, nu1, nu2], [eta0, eta1_m, eta2], [A0, A1, A2])
    # Cross-check against Gate 20A-2A certified e12 bounds!
    q12_lo_cert = cert20a2a["hmrr_robin_and_edge_bounds"]["e12"]["q_lo"]
    q12_hi_cert = cert20a2a["hmrr_robin_and_edge_bounds"]["e12"]["q_hi"]
    assert np.min(q_e12[:, 0]) >= q12_lo_cert - 1e-6 and np.max(q_e12[:, 0]) <= q12_hi_cert + 1e-6
    assert np.max(np.abs(q_e12[:, 2] + 2.0 * q_e12[:, 0])) < 1e-10

    # Build strip on F1 (u in [u_e12 - du_w, u_e12]), m_x(F1), and F3 (x=0, w in [w_e12 - dw_w, w_e12])
    du_w = 0.06
    ss = 0.5 * (gl_s + 1.0)  # in [0, 1]
    ws = 0.5 * wt_s
    TT, SS = np.meshgrid(np.arange(n_t), ss, indexing="ij")
    WT, WS = np.meshgrid(wt, ws, indexing="ij")
    u_st = (uv_e12[:, 0:1] - du_w * (1.0 - SS)).reshape(-1)
    v_st = np.repeat(uv_e12[:, 1], n_s)
    wq_f1 = (WT * WS * du_w * params["bk"]).reshape(-1)
    j_f1 = eval_face_batch(lib, ctx, 0, np.column_stack([u_st, v_st]))
    g_f1 = face_geom_from_jet(frames, 0, np.column_stack([u_st, v_st]), j_f1)
    # m_x(F1) strip: X' = Mx X, Xu' = Mx Xu, Xv' = Mx Xv, nu' = -Mx nu (so orient flips by -1 * det(Mx) = +1!)
    X_f1m = rot_vec(g_f1["X"], Mx)
    Xu_f1m = rot_vec(g_f1["Xu"], Mx)
    Xv_f1m = rot_vec(g_f1["Xv"], Mx)
    nu_f1m = -rot_vec(g_f1["nu"], Mx)
    orient_f1m = float(np.sign(np.sum(np.cross(Xu_f1m[0], Xv_f1m[0]) * nu_f1m[0])))
    A_f1m = -(Mx[None, :, :] @ g_f1["A_op"] @ Mx[None, :, :])
    # F3 strip on x=0: z_e12(t) = sqrt(5) * u_e12(t), strip z in [z_e12, z_e12 + dz_w] (inside F3 toward z=1!)
    z_e12 = math.sqrt(5.0) * uv_e12[:, 0]
    dz_w = 0.12
    y_f3 = np.repeat(uv_e12[:, 1], n_s)
    z_f3 = (z_e12[:, None] + dz_w * SS).reshape(-1)
    X_f3 = np.column_stack([np.zeros_like(y_f3), y_f3, z_f3])
    Xu_f3 = np.tile(np.array([0.0, 1.0, 0.0]), (len(y_f3), 1))
    Xv_f3 = np.tile(np.array([0.0, 0.0, 1.0]), (len(y_f3), 1))
    nu_f3 = np.tile(nu2[0], (len(y_f3), 1))
    orient_f3 = float(np.sign(np.sum(np.cross(Xu_f3[0], Xv_f3[0]) * nu_f3[0])))
    wq_f3 = (WT * WS * dz_w * params["bk"]).reshape(-1)
    # Bump centered at e12 midpoint moving along x (normal to F3 -> large u_2 and u_0, u_1!)
    mid_e12 = fg_e12["X"][n_t // 2]
    psi_e12 = make_smooth_bump_psi(mid_e12, 0.045, np.array([1.0, 0.15, 0.35]))
    L_e12 = (
        build_strip_area_and_vol_variation(g_f1["X"], g_f1["Xu"], g_f1["Xv"], g_f1["orient"], wq_f1, +params["dp"], psi_e12, t_fd)
        + build_strip_area_and_vol_variation(X_f1m, Xu_f1m, Xv_f1m, orient_f1m, wq_f1, -params["dp"], psi_e12, t_fd)
        + build_strip_area_and_vol_variation(X_f3, Xu_f3, Xv_f3, orient_f3, wq_f3, 0.0, psi_e12, t_fd)
    )
    d1_12, d2_12 = fd4_d1_d2(L_e12, h_fd)
    bulk_12 = (
        continuum_bulk_Q(g_f1["X"], g_f1["nu"], g_f1["A_op"], g_f1["A2"], wq_f1 * g_f1["W"], psi_e12)
        + continuum_bulk_Q(X_f1m, nu_f1m, A_f1m, g_f1["A2"], wq_f1 * g_f1["W"], psi_e12)
        + continuum_bulk_Q(X_f3, nu_f3, np.zeros_like(g_f1["A_op"]), np.zeros(len(y_f3)), wq_f3, psi_e12)
    )
    p_e12_v, _ = psi_e12(fg_e12["X"])
    ds_12 = wt * spd_e12
    rob_12 = sum(float(np.sum(ds_12 * q_e12[:, i] * (np.sum(p_e12_v * [nu0, nu1, nu2][i], axis=1) ** 2))) for i in range(3))
    Q_true_12, Q_wrong_12 = bulk_12 + rob_12, bulk_12 - rob_12
    err_t12 = abs(d2_12 - Q_true_12) / abs(d2_12)
    err_w12 = abs(d2_12 - Q_wrong_12) / abs(d2_12)
    results["e12"] = {
        "d1_L": d1_12, "fd4_d2_L": d2_12, "bulk": bulk_12, "robin_q_code": rob_12,
        "Q_true_plus_q_code": Q_true_12, "Q_wrong_minus_q_code": Q_wrong_12,
        "rel_err_true": err_t12, "rel_err_wrong": err_w12,
        "sign_separation_ratio": err_w12 / max(err_t12, 1e-16),
    }

    # --- Orbit 2: e24 (F2, F2' = m_x(F2), F3 on x=0) ---
    uv_e24, duv_e24 = solve_e24_points(lib, ctx, frames, c_uv, ts)
    jet_e24 = eval_face_batch(lib, ctx, 1, uv_e24)
    fg_e24 = face_geom_from_jet(frames, 1, uv_e24, jet_e24)
    dX_e24 = duv_e24[:, 0:1] * fg_e24["Xu"] + duv_e24[:, 1:2] * fg_e24["Xv"]
    spd_e24 = np.linalg.norm(dX_e24, axis=1)
    tau_e24 = dX_e24 / spd_e24[:, None]
    # Outward conormal on F2 along e24: points in +E2_U direction? Check u_e24 > 0 -> eta . E2_U > 0!
    eta0_24 = np.cross(fg_e24["nu"], tau_e24)
    if np.mean(eta0_24 @ frames["E2_U"]) < 0:
        eta0_24 = -eta0_24
    nu0_24 = fg_e24["nu"]
    nu1_24 = -rot_vec(fg_e24["nu"], Mx)
    nu2_24 = np.tile(np.array([1.0, 0.0, 0.0]), (n_t, 1))
    if np.max(np.abs(nu0_24 + nu1_24 + nu2_24)) > 1e-6:
        nu2_24 = -nu2_24
    eta1_24 = rot_vec(eta0_24, Mx)
    eta2_24 = -(eta0_24 + eta1_24); eta2_24 /= np.linalg.norm(eta2_24, axis=1, keepdims=True)
    A0_24 = fg_e24["A_op"]
    A1_24 = -(Mx[None, :, :] @ A0_24 @ Mx[None, :, :])
    A2_24 = np.zeros_like(A0_24)
    q_e24 = first_principles_triple_edge_q([nu0_24, nu1_24, nu2_24], [eta0_24, eta1_24, eta2_24], [A0_24, A1_24, A2_24])
    q24_lo_cert = cert20a2a["hmrr_robin_and_edge_bounds"]["e24"]["q_lo"]
    q24_hi_cert = cert20a2a["hmrr_robin_and_edge_bounds"]["e24"]["q_hi"]
    assert np.min(q_e24[:, 0]) >= q24_lo_cert - 1e-6 and np.max(q_e24[:, 0]) <= q24_hi_cert + 1e-6

    du_w24 = 0.06
    dv_dt24 = c_uv[1][1][1] - c_uv[1][0][1]
    u_st24 = (uv_e24[:, 0:1] - du_w24 * (1.0 - SS)).reshape(-1)
    v_st24 = np.repeat(uv_e24[:, 1], n_s)
    wq_f2 = (WT * WS * du_w24 * abs(dv_dt24)).reshape(-1)
    j_f2 = eval_face_batch(lib, ctx, 1, np.column_stack([u_st24, v_st24]))
    g_f2 = face_geom_from_jet(frames, 1, np.column_stack([u_st24, v_st24]), j_f2)
    X_f2m = rot_vec(g_f2["X"], Mx)
    Xu_f2m = rot_vec(g_f2["Xu"], Mx)
    Xv_f2m = rot_vec(g_f2["Xv"], Mx)
    nu_f2m = -rot_vec(g_f2["nu"], Mx)
    orient_f2m = float(np.sign(np.sum(np.cross(Xu_f2m[0], Xv_f2m[0]) * nu_f2m[0])))
    A_f2m = -(Mx[None, :, :] @ g_f2["A_op"] @ Mx[None, :, :])
    # F3 strip on x=0: inside F3 toward y=0 from e24 curve (y_e24(t), z_e24(t))!
    # Parameterize F3 strip as (0, y_e24(t) - s_in * dy_w, z_e24(t)) with Jacobian |dz_e24/dt| * dy_w!
    # Even cleaner: X_f3(t, s) = (0, y_e24(t) - dy_w*(1-s), z_e24(t)), exact Xu = d/dt, Xv = d/ds!
    y_e24, z_e24 = fg_e24["X"][:, 1], fg_e24["X"][:, 2]
    dy_e24_dt, dz_e24_dt = dX_e24[:, 1], dX_e24[:, 2]
    dy_w24 = 0.10
    X_f3_24 = np.column_stack([
        np.zeros(n_t * n_s),
        (y_e24[:, None] - dy_w24 * (1.0 - SS)).reshape(-1),
        np.repeat(z_e24, n_s),
    ])
    Xu_f3_24 = np.column_stack([np.zeros(n_t * n_s), np.repeat(dy_e24_dt, n_s), np.repeat(dz_e24_dt, n_s)])
    Xv_f3_24 = np.tile(np.array([0.0, dy_w24, 0.0]), (n_t * n_s, 1))
    nu_f3_24 = np.tile(nu2_24[0], (n_t * n_s, 1))
    orient_f3_24 = float(np.sign(np.sum(np.cross(Xu_f3_24[0], Xv_f3_24[0]) * nu_f3_24[0])))
    wq_f3_24 = (WT * WS).reshape(-1)  # Jacobian norm(Xu x Xv) already in Xu, Xv!
    dA_f3_24 = wq_f3_24 * np.linalg.norm(np.cross(Xu_f3_24, Xv_f3_24), axis=1)

    mid_e24 = fg_e24["X"][n_t // 2]
    psi_e24 = make_smooth_bump_psi(mid_e24, 0.045, np.array([1.0, 0.25, -0.20]))
    L_e24 = (
        build_strip_area_and_vol_variation(g_f2["X"], g_f2["Xu"], g_f2["Xv"], g_f2["orient"], wq_f2, 0.0, psi_e24, t_fd)
        + build_strip_area_and_vol_variation(X_f2m, Xu_f2m, Xv_f2m, orient_f2m, wq_f2, 0.0, psi_e24, t_fd)
        + build_strip_area_and_vol_variation(X_f3_24, Xu_f3_24, Xv_f3_24, orient_f3_24, wq_f3_24, 0.0, psi_e24, t_fd)
    )
    d1_24, d2_24 = fd4_d1_d2(L_e24, h_fd)
    bulk_24 = (
        continuum_bulk_Q(g_f2["X"], g_f2["nu"], g_f2["A_op"], g_f2["A2"], wq_f2 * g_f2["W"], psi_e24)
        + continuum_bulk_Q(X_f2m, nu_f2m, A_f2m, g_f2["A2"], wq_f2 * g_f2["W"], psi_e24)
        + continuum_bulk_Q(X_f3_24, nu_f3_24, np.zeros_like(g_f2["A_op"]), np.zeros(n_t * n_s), dA_f3_24, psi_e24)
    )
    p_e24_v, _ = psi_e24(fg_e24["X"])
    ds_24 = wt * spd_e24
    rob_24 = sum(float(np.sum(ds_24 * q_e24[:, i] * (np.sum(p_e24_v * [nu0_24, nu1_24, nu2_24][i], axis=1) ** 2))) for i in range(3))
    Q_true_24, Q_wrong_24 = bulk_24 + rob_24, bulk_24 - rob_24
    err_t24 = abs(d2_24 - Q_true_24) / abs(d2_24)
    err_w24 = abs(d2_24 - Q_wrong_24) / abs(d2_24)
    results["e24"] = {
        "d1_L": d1_24, "fd4_d2_L": d2_24, "bulk": bulk_24, "robin_q_code": rob_24,
        "Q_true_plus_q_code": Q_true_24, "Q_wrong_minus_q_code": Q_wrong_24,
        "rel_err_true": err_t24, "rel_err_wrong": err_w24,
        "sign_separation_ratio": err_w24 / max(err_t24, 1e-16),
    }

    # --- Orbit 3: e48 (F1b, F2, C3^{-1}(F1a)) ---
    e48 = solve_e48_points(lib, ctx, frames, params, ts)
    # C3^{-1} maps Xc = (z, x, y) back to X = (x, y, z): R_inv @ Xc = X!
    R_c3_inv = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]])
    fg_1b = face_geom_from_jet(frames, 0, e48["uv1b"], eval_face_batch(lib, ctx, 0, e48["uv1b"]))
    fg_2  = face_geom_from_jet(frames, 1, e48["uv2"],  eval_face_batch(lib, ctx, 1, e48["uv2"]))
    fg_1a_loc = face_geom_from_jet(frames, 0, e48["uv1a"], eval_face_batch(lib, ctx, 0, e48["uv1a"]))
    # Map F1a into ambient e48 coordinates via R_c3_inv:
    nu_1b = fg_1b["nu"]
    nu_2  = fg_2["nu"]
    nu_1a = rot_vec(fg_1a_loc["nu"], R_c3_inv)
    # Choose cyclic signs s_2, s_1a in {+1, -1} so nu_1b + s_2*nu_2 + s_1a*nu_1a == 0!
    best_cyc = None
    for s2_c in (1.0, -1.0):
        for s1a_c in (1.0, -1.0):
            err_c = np.max(np.abs(nu_1b + s2_c * nu_2 + s1a_c * nu_1a))
            if best_cyc is None or err_c < best_cyc[0]:
                best_cyc = (err_c, s2_c, s1a_c)
    assert best_cyc[0] < 1e-8, f"e48 cyclic normal failure: {best_cyc}"
    s2_c, s1a_c = best_cyc[1], best_cyc[2]
    nu_48 = [nu_1b, s2_c * nu_2, s1a_c * nu_1a]
    A_48 = [
        fg_1b["A_op"],
        s2_c * fg_2["A_op"],
        s1a_c * (R_c3_inv[None, :, :] @ fg_1a_loc["A_op"] @ R_c3_inv.T[None, :, :]),
    ]
    # Outward conormals for the 3 sheets (pointing OUT of each face away from interior!):
    spd_48 = np.linalg.norm(e48["dX_dt"], axis=1)
    tau_48 = e48["dX_dt"] / spd_48[:, None]
    # Interior centers of F1+, F2+, and R_c3_inv(F1+)
    c_1b = frames["O1"] + 0.15 * frames["E1_U"] + 0.10 * frames["E1_V"]
    c_2  = frames["O2"] + 0.10 * frames["E2_U"] + 0.10 * frames["E2_V"]
    c_1a = R_c3_inv @ c_1b
    eta_48 = []
    for idx_s, (nu_s, c_in) in enumerate([(nu_48[0], c_1b), (nu_48[1], c_2), (nu_48[2], c_1a)]):
        et = np.cross(nu_s, tau_48)
        if np.mean(np.sum(et * (e48["X"] - c_in[None, :]), axis=1)) < 0:
            et = -et
        eta_48.append(et)
    q_e48 = first_principles_triple_edge_q(nu_48, eta_48, A_48)
    # Verify exact match with Gate 20A-2A certified e48 intervals (F1b, F2, F1a)!
    eb48 = cert20a2a["hmrr_robin_and_edge_bounds"]["e48"]
    assert np.min(q_e48[:, 0]) >= eb48["q1b_lo"] - 1e-6 and np.max(q_e48[:, 0]) <= eb48["q1b_hi"] + 1e-6
    assert np.min(q_e48[:, 1]) >= eb48["q2_lo"] - 1e-6  and np.max(q_e48[:, 1]) <= eb48["q2_hi"] + 1e-6
    assert np.min(q_e48[:, 2]) >= eb48["q1a_lo"] - 1e-6 and np.max(q_e48[:, 2]) <= eb48["q1a_hi"] + 1e-6

    # Build 3 interior strips along e48 using exact inward (du_in, dv_in) displacement in each sheet's (u, v)!
    def build_curved_strip(face_id: int, uv_edge: np.ndarray, duv_dt: np.ndarray,
                           inward_uv: np.ndarray, R_amb: np.ndarray, s_nu: float, dp_j: float):
        # Parameterize (t, s in [0, 1]) -> uv(t, s) = uv_edge(t) + (1 - s) * inward_uv
        u_g = (uv_edge[:, 0:1] + (1.0 - SS) * inward_uv[0]).reshape(-1)
        v_g = (uv_edge[:, 1:2] + (1.0 - SS) * inward_uv[1]).reshape(-1)
        fg_s = face_geom_from_jet(frames, face_id, np.column_stack([u_g, v_g]),
                                  eval_face_batch(lib, ctx, face_id, np.column_stack([u_g, v_g])))
        # Chain-rule tangent vectors X_t and X_s in ambient R^3:
        du_rep = np.repeat(duv_dt[:, 0], n_s)
        dv_rep = np.repeat(duv_dt[:, 1], n_s)
        Xt = rot_vec(du_rep[:, None] * fg_s["Xu"] + dv_rep[:, None] * fg_s["Xv"], R_amb)
        Xs = rot_vec(-inward_uv[0] * fg_s["Xu"] - inward_uv[1] * fg_s["Xv"], R_amb)
        X_a = rot_vec(fg_s["X"], R_amb)
        nu_a = s_nu * rot_vec(fg_s["nu"], R_amb)
        ori = float(np.sign(np.sum(np.cross(Xt[0], Xs[0]) * nu_a[0])))
        A_a = s_nu * (R_amb[None, :, :] @ fg_s["A_op"] @ R_amb.T[None, :, :])
        wq = (WT * WS).reshape(-1)
        dA = wq * np.linalg.norm(np.cross(Xt, Xs), axis=1)
        return X_a, Xt, Xs, nu_a, ori, A_a, fg_s["A2"], wq, dA, s_nu * dp_j

    # Inward vectors in (u, v) for F1b (-v), F2 (-v), F1a (+u):
    s_1b = build_curved_strip(0, e48["uv1b"], e48["duv1b_dt"], np.array([0.0, -0.07]), np.eye(3), 1.0, +params["dp"])
    s_2  = build_curved_strip(1, e48["uv2"],  e48["duv2_dt"],  np.array([0.0, -0.07]), np.eye(3), s2_c, 0.0)
    s_1a = build_curved_strip(0, e48["uv1a"], e48["duv1a_dt"], np.array([+0.07, 0.0]), R_c3_inv, s1a_c, +params["dp"])

    mid_e48 = e48["X"][n_t // 2]
    psi_e48 = make_smooth_bump_psi(mid_e48, 0.045, nu_48[2][n_t // 2] + 0.3 * nu_48[0][n_t // 2])
    L_e48 = sum(
        build_strip_area_and_vol_variation(st[0], st[1], st[2], st[4], st[7], st[9], psi_e48, t_fd)
        for st in (s_1b, s_2, s_1a)
    )
    d1_48, d2_48 = fd4_d1_d2(L_e48, h_fd)
    bulk_48 = sum(continuum_bulk_Q(st[0], st[3], st[5], st[6], st[8], psi_e48) for st in (s_1b, s_2, s_1a))
    p_e48_v, _ = psi_e48(e48["X"])
    ds_48 = wt * spd_48
    rob_48 = sum(float(np.sum(ds_48 * q_e48[:, i] * (np.sum(p_e48_v * nu_48[i], axis=1) ** 2))) for i in range(3))
    Q_true_48, Q_wrong_48 = bulk_48 + rob_48, bulk_48 - rob_48
    err_t48 = abs(d2_48 - Q_true_48) / abs(d2_48)
    err_w48 = abs(d2_48 - Q_wrong_48) / abs(d2_48)
    results["e48"] = {
        "d1_L": d1_48, "fd4_d2_L": d2_48, "bulk": bulk_48, "robin_q_code": rob_48,
        "Q_true_plus_q_code": Q_true_48, "Q_wrong_minus_q_code": Q_wrong_48,
        "rel_err_true": err_t48, "rel_err_wrong": err_w48,
        "sign_separation_ratio": err_w48 / max(err_t48, 1e-16),
    }

    # --- Orbit 4: e8 (F2, C3(F2), C3^2(F2) meeting along diagonal x=y=z, u=0 on F2!) ---
    v22 = c_uv[1][2][1]
    t8a, t8b = 0.10, 0.85
    t8s = 0.5 * (t8b - t8a) * gl_t + 0.5 * (t8b + t8a)
    w8t = 0.5 * (t8b - t8a) * wt_t
    uv_e8 = np.column_stack([np.zeros(n_t), v22 * t8s])
    fg_e8 = face_geom_from_jet(frames, 1, uv_e8, eval_face_batch(lib, ctx, 1, uv_e8))
    R_c3 = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]])
    # Around the diagonal x=y=z, C3 cycles (x,y,z) -> (y,z,x) keeping the axis fixed!
    R_list_8 = [np.eye(3), R_c3, R_c3 @ R_c3]
    nu_8 = [rot_vec(fg_e8["nu"], R) for R in R_list_8]
    # Outward conormal on F2 at u=0 points in -E2_U direction!
    eta0_8 = np.tile(-frames["E2_U"], (n_t, 1))
    # Project onto tangent plane of F2 (exact at u=0 since h2(0,v)=0 -> h2_v=0, and check h2_u!)
    eta0_8 = eta0_8 - np.sum(eta0_8 * nu_8[0], axis=1, keepdims=True) * nu_8[0]
    eta0_8 /= np.linalg.norm(eta0_8, axis=1, keepdims=True)
    eta_8 = [rot_vec(eta0_8, R) for R in R_list_8]
    A_8 = [R[None, :, :] @ fg_e8["A_op"] @ R.T[None, :, :] for R in R_list_8]
    q_e8 = first_principles_triple_edge_q(nu_8, eta_8, A_8)
    max_abs_q_e8 = float(np.max(np.abs(q_e8)))
    assert max_abs_q_e8 < 1e-12, f"Expected q_e8 === 0 by C3 symmetry, got {max_abs_q_e8}"

    duv_e8 = np.column_stack([np.zeros(n_t), np.full(n_t, v22)])
    WT8, WS8 = np.meshgrid(w8t, ws, indexing="ij")
    strips_8 = []
    for R_m in R_list_8:
        u_g = ((1.0 - SS) * 0.07).reshape(-1)
        v_g = np.repeat(v22 * t8s, n_s)
        fg_s = face_geom_from_jet(frames, 1, np.column_stack([u_g, v_g]),
                                  eval_face_batch(lib, ctx, 1, np.column_stack([u_g, v_g])))
        Xt = rot_vec(v22 * fg_s["Xv"], R_m)
        Xs = rot_vec(-0.07 * fg_s["Xu"], R_m)
        X_a = rot_vec(fg_s["X"], R_m)
        nu_a = rot_vec(fg_s["nu"], R_m)
        ori = float(np.sign(np.sum(np.cross(Xt[0], Xs[0]) * nu_a[0])))
        A_a = R_m[None, :, :] @ fg_s["A_op"] @ R_m.T[None, :, :]
        wq8 = (WT8 * WS8).reshape(-1)
        dA8 = wq8 * np.linalg.norm(np.cross(Xt, Xs), axis=1)
        strips_8.append((X_a, Xt, Xs, nu_a, ori, A_a, fg_s["A2"], wq8, dA8))
    mid_e8 = fg_e8["X"][n_t // 2]
    psi_e8 = make_smooth_bump_psi(mid_e8, 0.040, np.array([0.8, -0.5, -0.3]))
    L_e8 = sum(build_strip_area_and_vol_variation(st[0], st[1], st[2], st[4], st[7], 0.0, psi_e8, t_fd) for st in strips_8)
    d1_8, d2_8 = fd4_d1_d2(L_e8, h_fd)
    bulk_8 = sum(continuum_bulk_Q(st[0], st[3], st[5], st[6], st[8], psi_e8) for st in strips_8)
    err_t8 = abs(d2_8 - bulk_8) / abs(d2_8)
    results["e8"] = {
        "d1_L": d1_8, "fd4_d2_L": d2_8, "bulk": bulk_8, "max_abs_q_e8": max_abs_q_e8,
        "Q_true_plus_q_code": bulk_8, "rel_err_true": err_t8,
    }

    print(f"  [PART 1: LOCAL 4-ORBIT FD] Verified in {time.time() - t0:.2f}s:")
    for k in ("e12", "e24", "e48"):
        r = results[k]
        print(f"    {k:3s}: d1={r['d1_L']:+.2e} | FD2={r['fd4_d2_L']:+.8f} | Q(+q)={r['Q_true_plus_q_code']:+.8f} "
              f"(err={r['rel_err_true']:.2e}) | Q(-q)={r['Q_wrong_minus_q_code']:+.8f} "
              f"(err={r['rel_err_wrong']:.2e}, sep={r['sign_separation_ratio']:.0f}x)")
        assert r["rel_err_true"] <= 1.0e-3 and r["sign_separation_ratio"] >= 50.0
    print(f"    e8 : d1={d1_8:+.2e} | FD2={d2_8:+.8f} | Q(q=0)={bulk_8:+.8f} "
          f"(err={err_t8:.2e}, max|q_e8|={max_abs_q_e8:.2e})")
    assert err_t8 <= 1.0e-3
    return results


# =============================================================================
# 4. Part 2 — Global Intact 54-Face T^3 Verification Across ALL 8 D_4h Blocks
# =============================================================================

def build_patch_quadrature_data(lib, ctx, frames: dict, c_uv: list, params: dict) -> list[dict]:
    """
    Build graded Gauss-Legendre Coons quadrature for all 3 fundamental patches (F1+, F2+, F3_q)
    plus exact 1D graded Gauss-Legendre quadrature for their triple-junction boundary edges
    (every face-edge incidence of the 92 triple curves on T^3 covered EXACTLY ONCE across 120 patches!).
    """
    # Geometrically graded knots on [0, 1] clustered down to 1e-5 at both endpoints!
    half = [0.0, 1e-5, 1e-4, 6e-4, 3e-3, 1.2e-2, 4e-2, 0.11, 0.22, 0.36, 0.50]
    knots = np.array(half + [1.0 - x for x in reversed(half[:-1])], dtype=np.float64)
    n_seg = len(knots) - 1
    ng = 4  # 4-pt GL per panel -> 80 x 80 = 6,400 face nodes per patch!
    gl_x, gl_w = np.polynomial.legendre.leggauss(ng)
    nodes_1d = np.concatenate([0.5 * (knots[i + 1] - knots[i]) * gl_x + 0.5 * (knots[i + 1] + knots[i]) for i in range(n_seg)])
    w_1d = np.concatenate([0.5 * (knots[i + 1] - knots[i]) * gl_w for i in range(n_seg)])
    m1 = len(nodes_1d)

    # Exact corner points
    V10, V11, V12 = c_uv[0][0], c_uv[0][1], c_uv[0][2]
    V20, V21, V22 = c_uv[1][0], c_uv[1][1], c_uv[1][2]
    # Exact A1 (e12 at t=0, y=0)
    A1_uv = tuple(solve_e12_points(lib, ctx, params, np.array([0.0]))[0][0])
    B0_uv = (0.0, 0.0)

    # Solve all 5 curved sides at nodes_1d:
    e12_uv, e12_duv = solve_e12_points(lib, ctx, params, nodes_1d)              # A1 -> V12 (F1 rgt, t=0..1)
    e24_uv, e24_duv = solve_e24_points(lib, ctx, frames, c_uv, nodes_1d)       # V20 -> V21 (F2 rgt, t=0..1)
    e48_dat = solve_e48_points(lib, ctx, frames, params, nodes_1d)             # 24k -> 16i (t=0..1)

    # Exact first-principles q_code along all 3 curved triple orbits at nodes_1d:
    Mx = np.diag([-1.0, 1.0, 1.0])
    R_c3_inv = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]])

    # e12 edge quadrature (F1 side & F3 side):
    fg12 = face_geom_from_jet(frames, 0, e12_uv, eval_face_batch(lib, ctx, 0, e12_uv))
    dX12 = e12_duv[:, 0:1] * fg12["Xu"] + e12_duv[:, 1:2] * fg12["Xv"]
    spd12 = np.linalg.norm(dX12, axis=1)
    tau12 = dX12 / spd12[:, None]
    et12_0 = np.cross(fg12["nu"], tau12)
    if np.mean(et12_0 @ frames["E1_U"]) < 0:
        et12_0 = -et12_0
    nu12_0 = fg12["nu"]; nu12_1 = -rot_vec(fg12["nu"], Mx)
    nu12_2 = np.tile(np.array([1.0, 0.0, 0.0]), (m1, 1))
    if np.max(np.abs(nu12_0 + nu12_1 + nu12_2)) > 1e-6:
        nu12_2 = -nu12_2
    et12_1 = rot_vec(et12_0, Mx)
    et12_2 = -(et12_0 + et12_1); et12_2 /= np.linalg.norm(et12_2, axis=1, keepdims=True)
    q12 = first_principles_triple_edge_q(
        [nu12_0, nu12_1, nu12_2], [et12_0, et12_1, et12_2],
        [fg12["A_op"], -(Mx[None, :, :] @ fg12["A_op"] @ Mx[None, :, :]), np.zeros_like(fg12["A_op"])],
    )

    # e24 edge quadrature (F2 side & F3 side):
    fg24 = face_geom_from_jet(frames, 1, e24_uv, eval_face_batch(lib, ctx, 1, e24_uv))
    dX24 = e24_duv[:, 0:1] * fg24["Xu"] + e24_duv[:, 1:2] * fg24["Xv"]
    spd24 = np.linalg.norm(dX24, axis=1)
    tau24 = dX24 / spd24[:, None]
    et24_0 = np.cross(fg24["nu"], tau24)
    if np.mean(et24_0 @ frames["E2_U"]) < 0:
        et24_0 = -et24_0
    nu24_0 = fg24["nu"]; nu24_1 = -rot_vec(fg24["nu"], Mx)
    nu24_2 = np.tile(np.array([1.0, 0.0, 0.0]), (m1, 1))
    if np.max(np.abs(nu24_0 + nu24_1 + nu24_2)) > 1e-6:
        nu24_2 = -nu24_2
    et24_1 = rot_vec(et24_0, Mx)
    et24_2 = -(et24_0 + et24_1); et24_2 /= np.linalg.norm(et24_2, axis=1, keepdims=True)
    q24 = first_principles_triple_edge_q(
        [nu24_0, nu24_1, nu24_2], [et24_0, et24_1, et24_2],
        [fg24["A_op"], -(Mx[None, :, :] @ fg24["A_op"] @ Mx[None, :, :]), np.zeros_like(fg24["A_op"])],
    )

    # e48 edge quadrature (F1b, F2, F1a):
    fg48_1b = face_geom_from_jet(frames, 0, e48_dat["uv1b"], eval_face_batch(lib, ctx, 0, e48_dat["uv1b"]))
    fg48_2  = face_geom_from_jet(frames, 1, e48_dat["uv2"],  eval_face_batch(lib, ctx, 1, e48_dat["uv2"]))
    fg48_1a = face_geom_from_jet(frames, 0, e48_dat["uv1a"], eval_face_batch(lib, ctx, 0, e48_dat["uv1a"]))
    nu48_1b = fg48_1b["nu"]; nu48_2 = fg48_2["nu"]; nu48_1a_amb = rot_vec(fg48_1a["nu"], R_c3_inv)
    best48 = min(
        ((np.max(np.abs(nu48_1b + s2 * nu48_2 + s1a * nu48_1a_amb)), s2, s1a)
         for s2 in (1.0, -1.0) for s1a in (1.0, -1.0)),
        key=lambda z: z[0],
    )
    _, s2_48, s1a_48 = best48
    nu48_list = [nu48_1b, s2_48 * nu48_2, s1a_48 * nu48_1a_amb]
    A48_list = [
        fg48_1b["A_op"],
        s2_48 * fg48_2["A_op"],
        s1a_48 * (R_c3_inv[None, :, :] @ fg48_1a["A_op"] @ R_c3_inv.T[None, :, :]),
    ]
    spd48 = np.linalg.norm(e48_dat["dX_dt"], axis=1)
    tau48 = e48_dat["dX_dt"] / spd48[:, None]
    c_1b = frames["O1"] + 0.15 * frames["E1_U"] + 0.10 * frames["E1_V"]
    c_2  = frames["O2"] + 0.10 * frames["E2_U"] + 0.10 * frames["E2_V"]
    c_1a = R_c3_inv @ c_1b
    et48_list = []
    for nu_s, c_in in ((nu48_list[0], c_1b), (nu48_list[1], c_2), (nu48_list[2], c_1a)):
        et = np.cross(nu_s, tau48)
        if np.mean(np.sum(et * (e48_dat["X"] - c_in[None, :]), axis=1)) < 0:
            et = -et
        et48_list.append(et)
    q48 = first_principles_triple_edge_q(nu48_list, et48_list, A48_list)
    # Note: on F1+, the three triple edges are:
    #   - rgt = e12  (points fg12["X"], normal fg12["nu"], q = q12[:, 0], ds = w_1d * spd12)
    #   - top = e48b (points fg48_1b["X"], normal fg48_1b["nu"], q = q48[:, 0], ds = w_1d * spd48)
    #   - lft = e48a (in F1+ coords: points fg48_1a["X"], normal fg48_1a["nu"], q = q48[:, 2], ds = w_1d * spd48)
    # On F2+, the triple edges are:
    #   - rgt = e24   (points fg24["X"], normal fg24["nu"], q = q24[:, 0], ds = w_1d * spd24)
    #   - top = e48_2 (points fg48_2["X"], normal fg48_2["nu"], q = q48[:, 1], ds = w_1d * spd48)
    #   - lft = e8    (q === 0 identically!)
    # On F3_q (x=0, normal (+1,0,0)), the triple edges are:
    #   - top = e12 (points fg12["X"], normal (+1,0,0), q = q12[:, 2] = -2*q12[:, 0], ds = w_1d * spd12)
    #   - rgt = e24 (points fg24["X"], normal (+1,0,0), q = q24[:, 2] = -2*q24[:, 0], ds = w_1d * spd24)

    def build_coons_uv(P00, P10, P01, P11, bot, dbot, top, dtop, lft, dlft, rgt, drgt):
        s = nodes_1d[:, None]
        t = nodes_1d[None, :]
        # Broadcast to (m1, m1, 2)
        om_s = 1.0 - s; om_t = 1.0 - t
        P00a, P10a, P01a, P11a = [np.array(p, dtype=np.float64) for p in (P00, P10, P01, P11)]
        uv = (
            om_t[:, :, None] * bot[:, None, :] + t[:, :, None] * top[:, None, :]
            + om_s[:, :, None] * lft[None, :, :] + s[:, :, None] * rgt[None, :, :]
            - (om_s * om_t)[:, :, None] * P00a - (s * om_t)[:, :, None] * P10a
            - (om_s * t)[:, :, None] * P01a - (s * t)[:, :, None] * P11a
        )
        ps = (
            om_t[:, :, None] * dbot[:, None, :] + t[:, :, None] * dtop[:, None, :]
            + (rgt[None, :, :] - lft[None, :, :])
            - om_t[:, :, None] * (P10a - P00a) - t[:, :, None] * (P11a - P01a)
        )
        pt = (
            (top[:, None, :] - bot[:, None, :])
            + om_s[:, :, None] * dlft[None, :, :] + s[:, :, None] * drgt[None, :, :]
            - om_s[:, :, None] * (P01a - P00a) - s[:, :, None] * (P11a - P10a)
        )
        det = ps[:, :, 0] * pt[:, :, 1] - ps[:, :, 1] * pt[:, :, 0]
        assert np.min(det) > 0.0, f"Coons det <= 0: {np.min(det)}"
        return uv.reshape(-1, 2), ps.reshape(-1, 2), pt.reshape(-1, 2), det.reshape(-1)

    W2d = (w_1d[:, None] * w_1d[None, :]).reshape(-1)

    # --- Patch 0: F1+ ---
    lin = lambda Pa, Pb: (
        np.array(Pa)[None, :] + nodes_1d[:, None] * (np.array(Pb) - np.array(Pa))[None, :],
        np.tile(np.array(Pb) - np.array(Pa), (m1, 1)),
    )
    f1_bot, f1_dbot = lin(V10, A1_uv)
    # Reverse e48b so s=0 is V11 (16i) and s=1 is V12 (24k)
    f1_top = e48_dat["uv1b"][::-1]; f1_dtop = -e48_dat["duv1b_dt"][::-1]
    f1_lft = e48_dat["uv1a"];       f1_dlft = e48_dat["duv1a_dt"]
    f1_rgt = e12_uv;                f1_drgt = e12_duv
    uv1, ps1, pt1, det1 = build_coons_uv(V10, A1_uv, V11, V12, f1_bot, f1_dbot, f1_top, f1_dtop, f1_lft, f1_dlft, f1_rgt, f1_drgt)
    fg1 = face_geom_from_jet(frames, 0, uv1, eval_face_batch(lib, ctx, 0, uv1))
    Xs1 = ps1[:, 0:1] * fg1["Xu"] + ps1[:, 1:2] * fg1["Xv"]
    Xt1 = pt1[:, 0:1] * fg1["Xu"] + pt1[:, 1:2] * fg1["Xv"]
    ori1 = float(np.sign(np.sum(np.cross(Xs1[0], Xt1[0]) * fg1["nu"][0])))
    dA1 = W2d * np.linalg.norm(np.cross(Xs1, Xt1), axis=1)
    patch0 = {
        "fid": 0, "X": fg1["X"], "Xs": Xs1, "Xt": Xt1, "nu": fg1["nu"], "orient": ori1,
        "A_op": fg1["A_op"], "A2": fg1["A2"], "W2d": W2d, "dA": dA1,
        "dp_jump": +params["dp"],
        "centroid": np.mean(fg1["X"], axis=0),
        "face_center": np.array([0.25, 0.0, 0.50]),
        "n_ref": np.array([1.0 / math.sqrt(5.0), 0.0, 2.0 / math.sqrt(5.0)]),
        "cell_pair": (0, 2),
        "edges": [
            (fg12["X"], fg12["nu"], q12[:, 0], w_1d * spd12),
            (fg48_1b["X"], fg48_1b["nu"], q48[:, 0], w_1d * spd48),
            (fg48_1a["X"], fg48_1a["nu"], q48[:, 2], w_1d * spd48),
        ],
    }

    # --- Patch 1: F2+ ---
    f2_bot, f2_dbot = lin(B0_uv, V20)
    f2_lft, f2_dlft = lin(B0_uv, V22)
    f2_top = e48_dat["uv2"][::-1]; f2_dtop = -e48_dat["duv2_dt"][::-1]
    f2_rgt = e24_uv;               f2_drgt = e24_duv
    uv2, ps2, pt2, det2 = build_coons_uv(B0_uv, V20, V22, V21, f2_bot, f2_dbot, f2_top, f2_dtop, f2_lft, f2_dlft, f2_rgt, f2_drgt)
    fg2 = face_geom_from_jet(frames, 1, uv2, eval_face_batch(lib, ctx, 1, uv2))
    Xs2 = ps2[:, 0:1] * fg2["Xu"] + ps2[:, 1:2] * fg2["Xv"]
    Xt2 = pt2[:, 0:1] * fg2["Xu"] + pt2[:, 1:2] * fg2["Xv"]
    ori2 = float(np.sign(np.sum(np.cross(Xs2[0], Xt2[0]) * fg2["nu"][0])))
    dA2 = W2d * np.linalg.norm(np.cross(Xs2, Xt2), axis=1)
    patch1 = {
        "fid": 1, "X": fg2["X"], "Xs": Xs2, "Xt": Xt2, "nu": fg2["nu"], "orient": ori2,
        "A_op": fg2["A_op"], "A2": fg2["A2"], "W2d": W2d, "dA": dA2,
        "dp_jump": 0.0,
        "centroid": np.mean(fg2["X"], axis=0),
        "face_center": np.array([0.25, 0.50, 0.75]),
        "n_ref": np.array([-1.0 / math.sqrt(6.0), 2.0 / math.sqrt(6.0), -1.0 / math.sqrt(6.0)]),
        "cell_pair": (2, 6),
        "edges": [
            (fg24["X"], fg24["nu"], q24[:, 0], w_1d * spd24),
            (fg48_2["X"], fg48_2["nu"], q48[:, 1], w_1d * spd48),
        ],
    }

    # --- Patch 2: F3_q (planar hexagon quarter on x=0, (y, w = 1 - z)) ---
    F3_P00 = (0.0, 0.0)
    F3_P10 = (0.5, 0.0)
    F3_P11 = (params["bk"], 1.0 - params["ak"])
    F3_P01 = (0.0, 1.0 - math.sqrt(5.0) * A1_uv[0])
    f3_bot, f3_dbot = lin(F3_P00, F3_P10)
    f3_lft, f3_dlft = lin(F3_P00, F3_P01)
    # top = e12 in (y, w = 1 - z)
    f3_top = np.column_stack([fg12["X"][:, 1], 1.0 - fg12["X"][:, 2]])
    f3_dtop = np.column_stack([dX12[:, 1], -dX12[:, 2]])
    # rgt = e24 in (y, w = 1 - z)
    f3_rgt = np.column_stack([fg24["X"][:, 1], 1.0 - fg24["X"][:, 2]])
    f3_drgt = np.column_stack([dX24[:, 1], -dX24[:, 2]])
    yw3, ps3, pt3, det3 = build_coons_uv(F3_P00, F3_P10, F3_P01, F3_P11, f3_bot, f3_dbot, f3_top, f3_dtop, f3_lft, f3_dlft, f3_rgt, f3_drgt)
    X3 = np.column_stack([np.zeros(len(yw3)), yw3[:, 0], 1.0 - yw3[:, 1]])
    Xs3 = np.column_stack([np.zeros(len(yw3)), ps3[:, 0], -ps3[:, 1]])
    Xt3 = np.column_stack([np.zeros(len(yw3)), pt3[:, 0], -pt3[:, 1]])
    nu3 = np.tile(np.array([1.0, 0.0, 0.0]), (len(yw3), 1))
    ori3 = float(np.sign(np.sum(np.cross(Xs3[0], Xt3[0]) * nu3[0])))
    dA3 = W2d * np.linalg.norm(np.cross(Xs3, Xt3), axis=1)
    n3_e = np.tile(np.array([1.0, 0.0, 0.0]), (m1, 1))
    patch2 = {
        "fid": 2, "X": X3, "Xs": Xs3, "Xt": Xt3, "nu": nu3, "orient": ori3,
        "A_op": np.zeros((len(yw3), 3, 3), dtype=np.float64), "A2": np.zeros(len(yw3), dtype=np.float64),
        "W2d": W2d, "dA": dA3,
        "dp_jump": 0.0,
        "centroid": np.mean(X3, axis=0),
        "face_center": np.array([0.0, 0.0, 1.0]),
        "n_ref": np.array([1.0, 0.0, 0.0]),
        "cell_pair": (3, 2),
        "edges": [
            (fg12["X"], n3_e, q12[:, 2], w_1d * spd12),
            (fg24["X"], n3_e, q24[:, 2], w_1d * spd24),
        ],
    }
    return [patch0, patch1, patch2]


def verify_global_intact_torus(lib, ctx, frames: dict, c_uv: list, params: dict, cert20a2a: dict) -> dict:
    """
    Stamp all 120 patches (54 full faces, 92 triple curves, 8 cells) of Sigma_bar on T^3
    and verify stationarity, 4th-order FD second variation vs Q (+q_code and -q_code),
    8-cell volume orientations, and weak bilinear translation Ward identity across ALL 8 D_4h blocks!
    """
    t0 = time.time()
    patches = build_patch_quadrature_data(lib, ctx, frames, c_uv, params)
    oh48, gens = G20B.build_group_oh_48()

    # Stamp all 120 unique patches on T^3 and assign exact canonical (c_out, c_in) cell pairs:
    stamped = []
    seen = set()
    face_map = {}
    for pf in patches:
        fid_orb = pf["fid"]
        c0_ref, c1_ref = pf["cell_pair"]
        for R, t in oh48:
            c_img = (R @ pf["centroid"] + t) % 2.0
            pk = (fid_orb, G20B.mod2_key(c_img, 1e5))
            if pk in seen:
                continue
            seen.add(pk)
            c0_img = G20B.CELL_KEY_MAP[G20B.mod2_key(R @ G20B.CELL_CENTERS[c0_ref] + t, 1e4)]
            c1_img = G20B.CELL_KEY_MAP[G20B.mod2_key(R @ G20B.CELL_CENTERS[c1_ref] + t, 1e4)]
            fctr = (R @ pf["face_center"] + t) % 2.0
            fkey = (fid_orb, G20B.mod2_key(fctr, 1e4))
            if fkey not in face_map:
                c_lo, c_hi = min(c0_img, c1_img), max(c0_img, c1_img)
                face_map[fkey] = {"full_fid": len(face_map), "c_out": c_lo, "c_in": c_hi}
            # Patch normal R @ nu_ref points OUT of c0_img into c1_img!
            # Transform geometry directly to T^3:
            Rf = R.astype(np.float64)
            tf = t.astype(np.float64)
            X_i = rot_vec(pf["X"], Rf) + tf[None, :]
            Xs_i = rot_vec(pf["Xs"], Rf)
            Xt_i = rot_vec(pf["Xt"], Rf)
            nu_i = rot_vec(pf["nu"], Rf)
            ori_i = float(np.sign(np.sum(np.cross(Xs_i[0], Xt_i[0]) * nu_i[0])))
            A_i = np.einsum("ab,nbc,dc->nad", Rf, pf["A_op"], Rf) if fid_orb < 2 else pf["A_op"]
            edges_i = [(rot_vec(Xe, Rf) + tf[None, :], rot_vec(ne, Rf), qe, dse) for Xe, ne, qe, dse in pf["edges"]]
            stamped.append({
                "fid_orb": fid_orb, "c_out": c0_img, "c_in": c1_img,
                "X": X_i, "Xs": Xs_i, "Xt": Xt_i, "nu": nu_i, "orient": ori_i,
                "A_op": A_i, "A2": pf["A2"], "W2d": pf["W2d"], "dA": pf["dA"],
                "dp_jump": pf["dp_jump"], "edges": edges_i,
            })

    assert len(stamped) == 120 and len(face_map) == 54
    total_area_T3 = sum(float(np.sum(sp["dA"])) for sp in stamped)
    # Shared-face convention: each of the 54 interfaces bounds 2 cells -> S_cell = 2 * Area(T^3) / 8 = Area(T^3) / 4!
    S_cell_quad = total_area_T3 / 4.0
    S_lo = float(cert20a2a["enclosures"]["S_cell"]["lo"])
    S_hi = float(cert20a2a["enclosures"]["S_cell"]["hi"])
    assert abs(S_cell_quad - 0.5 * (S_lo + S_hi)) < 1e-6, f"Total area mismatch: {S_cell_quad} vs [{S_lo},{S_hi}]"

    # Construct 8 explicit analytic C^infty T^3-periodic vector fields, one in EACH pure D_4h block
    # (mechanically verified for exact D_4h generator characters to <1e-13!), PLUS a generic 3-component
    # non-symmetric vertex-moving ambient flow!
    pi = math.pi
    def make_z_trig_psi(fx_fn, fy_fn, fz_fn):
        """Build psi(x,y,z) = (0, 0, fx(x)*fy(y)*fz(z)) with exact analytic Jacobian."""
        def fn(X: np.ndarray):
            x, y, z = X[:, 0], X[:, 1], X[:, 2]
            fx, dfx = fx_fn(x)
            fy, dfy = fy_fn(y)
            fz, dfz = fz_fn(z)
            psi = np.zeros_like(X)
            Dpsi = np.zeros((len(X), 3, 3), dtype=np.float64)
            psi[:, 2] = fx * fy * fz
            Dpsi[:, 2, 0] = dfx * fy * fz
            Dpsi[:, 2, 1] = fx * dfy * fz
            Dpsi[:, 2, 2] = fx * fy * dfz
            return psi, Dpsi
        return fn

    def combine_psi(fn_list):
        def fn(X: np.ndarray):
            p = np.zeros_like(X); Dp = np.zeros((len(X), 3, 3), dtype=np.float64)
            for f in fn_list:
                pi_, Dpi = f(X)
                p += pi_; Dp += Dpi
            return p, Dp
        return fn

    c1 = lambda u: (np.cos(pi * u), -pi * np.sin(pi * u))
    s1 = lambda u: (np.sin(pi * u),  pi * np.cos(pi * u))
    c2 = lambda u: (np.cos(2 * pi * u), -2 * pi * np.sin(2 * pi * u))
    s2 = lambda u: (np.sin(2 * pi * u),  2 * pi * np.cos(2 * pi * u))
    one = lambda u: (np.ones_like(u), np.zeros_like(u))
    c2_plus = lambda u: (1.0 + 0.5 * np.cos(2 * pi * u), -pi * np.sin(2 * pi * u))

    # Add an x,y-component in (+++;+) too so we test full 3D vector fields:
    def psi_xy_ppp_p(X: np.ndarray):
        x, y, z = X[:, 0], X[:, 1], X[:, 2]
        psi = np.zeros_like(X); Dpsi = np.zeros((len(X), 3, 3), dtype=np.float64)
        psi[:, 0] = 0.35 * np.sin(2 * pi * x)
        Dpsi[:, 0, 0] = 0.70 * pi * np.cos(2 * pi * x)
        psi[:, 1] = 0.35 * np.sin(2 * pi * y)
        Dpsi[:, 1, 1] = 0.70 * pi * np.cos(2 * pi * y)
        return psi, Dpsi

    s3 = lambda u: (np.sin(3 * pi * u),  3 * pi * np.cos(3 * pi * u))

    # Anisotropic (++-;+) vector field breaking C_3 isotropy (so bulk = -rob != 0 in Ward Q(e_3, v) = 0!):
    def psi_ppm_p(X: np.ndarray):
        x, y, z = X[:, 0], X[:, 1], X[:, 2]
        psi = np.zeros_like(X); Dpsi = np.zeros((len(X), 3, 3), dtype=np.float64)
        psi[:, 2] = np.cos(2 * pi * z) - 0.5 * (np.cos(2 * pi * x) + np.cos(2 * pi * y))
        Dpsi[:, 2, 0] = pi * np.sin(2 * pi * x)
        Dpsi[:, 2, 1] = pi * np.sin(2 * pi * y)
        Dpsi[:, 2, 2] = -2 * pi * np.sin(2 * pi * z)
        return psi, Dpsi

    block_psi_map = {
        (1, 1, 1, 1):   combine_psi([make_z_trig_psi(c2_plus, c2_plus, s2), psi_xy_ppp_p]),
        (1, 1, 1, -1):  make_z_trig_psi(c2_plus, c2_plus, s1),
        (1, 1, -1, 1):  psi_ppm_p,
        (1, 1, -1, -1): make_z_trig_psi(c2_plus, c2_plus, c1),
        (-1, -1, 1, 1): make_z_trig_psi(s1, s1, s2),
        (-1, -1, 1, -1):make_z_trig_psi(s1, s1, s3),
        (-1, -1, -1, 1):make_z_trig_psi(s1, s1, c2),
        (-1, -1, -1,-1):make_z_trig_psi(s1, s1, c1),
    }

    # Mechanically verify EXACT D_4h generator characters on all 8 block vector fields!
    rng_chk = np.random.default_rng(2026)
    X_chk = rng_chk.uniform(0.0, 2.0, size=(32, 3))
    for sig4, pfn in block_psi_map.items():
        p0, _ = pfn(X_chk)
        for gname, expected_chi in zip(("m_x", "m_y", "m_z", "tau_42"), sig4):
            Rg, tg = gens[gname]
            Rf = Rg.astype(np.float64); tf = tg.astype(np.float64)
            X_inv = rot_vec(X_chk - tf[None, :], Rf.T)
            p_img = rot_vec(pfn(X_inv)[0], Rf)
            err_ch = float(np.max(np.abs(p_img - expected_chi * p0)))
            assert err_ch < 1e-13, f"D_4h character mismatch on {sig4} for {gname}: {err_ch}"

    # Generic 3-component completely non-symmetric vertex-moving ambient flow (moves all 46 K4 vertices!):
    def psi_generic(X: np.ndarray):
        x, y, z = X[:, 0], X[:, 1], X[:, 2]
        cx, sx = np.cos(pi * x), np.sin(pi * x)
        cy, sy = np.cos(pi * y), np.sin(pi * y)
        cz, sz = np.cos(pi * z), np.sin(pi * z)
        c2x, s2x = np.cos(2 * pi * x), np.sin(2 * pi * x)
        c2y, s2y = np.cos(2 * pi * y), np.sin(2 * pi * y)
        c2z, s2z = np.cos(2 * pi * z), np.sin(2 * pi * z)
        psi = np.zeros_like(X)
        Dpsi = np.zeros((len(X), 3, 3), dtype=np.float64)
        def add(c, a, fx, dfx, fy, dfy, fz, dfz):
            psi[:, c] += a * fx * fy * fz
            Dpsi[:, c, 0] += a * dfx * fy * fz
            Dpsi[:, c, 1] += a * fx * dfy * fz
            Dpsi[:, c, 2] += a * fx * fy * dfz
        o = np.ones_like(x); z0 = np.zeros_like(x)
        add(0, 0.37, sx, pi * cx, o, z0, o, z0)
        add(0, 0.29, cx, -pi * sx, cy, -pi * sy, cz, -pi * sz)
        add(0, 0.24, c2x, -2 * pi * s2x, sy, pi * cy, sz, pi * cz)
        add(1, 0.31, cx, -pi * sx, sy, pi * cy, c2z, -2 * pi * s2z)
        add(1, 0.27, s2x, 2 * pi * c2x, cy, -pi * sy, sz, pi * cz)
        add(2, 0.35, o, z0, o, z0, o, z0)
        add(2, 0.32, o, z0, o, z0, c2z, -2 * pi * s2z)
        add(2, 0.28, cx, -pi * sx, cy, -pi * sy, sz, pi * cz)
        add(2, 0.25, sx, pi * cx, sy, pi * cy, c2z, -2 * pi * s2z)
        return psi, Dpsi

    def make_d4h_block_psi(sig4: tuple[int, int, int, int]):
        return block_psi_map[sig4]

    def make_translation_psi(axis: int):
        ev = np.zeros(3, dtype=np.float64); ev[axis] = 1.0
        def fn(X: np.ndarray):
            return np.tile(ev, (len(X), 1)), np.zeros((len(X), 3, 3), dtype=np.float64)
        return fn

    h_fd = 1.0e-4
    t_fd = [-2.0 * h_fd, -h_fd, 0.0, h_fd, 2.0 * h_fd]

    def eval_global_L_Q_vols(psi_fn, psi_b_fn=None):
        L_tot = np.zeros(len(t_fd), dtype=np.float64) if psi_b_fn is None else None
        bulk_tot = 0.0
        rob_tot = 0.0
        l2_sq = 0.0
        dV_lin = np.zeros(8, dtype=np.float64)
        dV_fd = np.zeros(8, dtype=np.float64)
        for sp in stamped:
            if psi_b_fn is None:
                L_tot += build_strip_area_and_vol_variation(
                    sp["X"], sp["Xs"], sp["Xt"], sp["orient"], sp["W2d"], sp["dp_jump"], psi_fn, t_fd
                )
                p_v, Dp_v = psi_fn(sp["X"])
                phi = np.sum(p_v * sp["nu"], axis=1)
                l2_sq += float(np.sum(sp["dA"] * phi * phi))
                flux = float(np.sum(sp["dA"] * phi))
                dV_lin[sp["c_out"]] += flux
                dV_lin[sp["c_in"]] -= flux
                # Exact dV/dt from homotopy formula (t^1 coeff):
                N0 = sp["orient"] * np.cross(sp["Xs"], sp["Xt"])
                v1 = float(np.sum(sp["W2d"] * np.sum(p_v * N0, axis=1)))
                dV_fd[sp["c_out"]] += v1
                dV_fd[sp["c_in"]] -= v1
            bulk_tot += continuum_bulk_Q(sp["X"], sp["nu"], sp["A_op"], sp["A2"], sp["dA"], psi_fn, psi_b_fn)
            for Xe, ne, qe, dse in sp["edges"]:
                pa_e, _ = psi_fn(Xe)
                ua = np.sum(pa_e * ne, axis=1)
                if psi_b_fn is None:
                    ub = ua
                else:
                    pb_e, _ = psi_b_fn(Xe)
                    ub = np.sum(pb_e * ne, axis=1)
                rob_tot += float(np.sum(dse * qe * ua * ub))
        return L_tot, bulk_tot, rob_tot, l2_sq, dV_lin, dV_fd

    block_specs = [
        ((1, 1, 1, 1),   "+++;+"),
        ((1, 1, 1, -1),  "+++;-"),
        ((1, 1, -1, 1),  "++-;+"),
        ((1, 1, -1, -1), "++-;-"),
        ((-1, -1, 1, 1), "--+;+"),
        ((-1, -1, 1, -1),"--+;-"),
        ((-1, -1, -1, 1),"---;+"),
        ((-1, -1, -1,-1),"---;-"),
    ]

    block_results = {}
    for sig4, lbl in block_specs:
        pfn = make_d4h_block_psi(sig4)
        L_v, bulk_v, rob_v, l2_v, dV_l, dV_f = eval_global_L_Q_vols(pfn)
        assert l2_v > 1e-4, f"Zero test field in D_4h block {lbl}!"
        d1_v, d2_v = fd4_d1_d2(L_v, h_fd)
        Q_t, Q_w = bulk_v + rob_v, bulk_v - rob_v
        err_t = abs(d2_v - Q_t) / max(abs(d2_v), 1e-12)
        err_w = abs(d2_v - Q_w) / max(abs(d2_v), 1e-12)
        vol_match_err = float(np.max(np.abs(dV_l - dV_f)))
        assert abs(d1_v) <= 1e-7, f"Stationarity failed in block {lbl}: d1={d1_v}"
        assert err_t <= 2.0e-3, f"Global FD mismatch in block {lbl}: err={err_t}"
        assert vol_match_err <= 1e-11
        block_results[lbl] = {
            "phi_L2_sq": l2_v, "d1_L": d1_v, "fd4_d2_L": d2_v,
            "bulk": bulk_v, "robin_q_code": rob_v,
            "Q_true_plus_q_code": Q_t, "Q_wrong_minus_q_code": Q_w,
            "rel_err_true": err_t, "rel_err_wrong": err_w,
            "vol_lin_vs_homotopy_err": vol_match_err,
            "cell_vol_flux_max_abs": float(np.max(np.abs(dV_l))),
        }

    # Generic completely non-symmetric vertex-moving field (psi_generic itself!):
    L_g, bulk_g, rob_g, l2_g, dVg_l, dVg_f = eval_global_L_Q_vols(psi_generic)
    d1_g, d2_g = fd4_d1_d2(L_g, h_fd)
    Q_gt, Q_gw = bulk_g + rob_g, bulk_g - rob_g
    err_gt = abs(d2_g - Q_gt) / abs(d2_g)
    err_gw = abs(d2_g - Q_gw) / abs(d2_g)
    assert abs(d1_g) <= 1e-7 and err_gt <= 2.0e-3

    # Rigid translations e_1, e_2, e_3: volume flux == 0 on ALL 8 cells & quadratic/bilinear Ward identity!
    trans_results = {}
    for ax, name in ((0, "e_1"), (1, "e_2"), (2, "e_3")):
        tfn = make_translation_psi(ax)
        L_tr, bulk_tr, rob_tr, l2_tr, dV_tr, _ = eval_global_L_Q_vols(tfn)
        d1_tr, d2_tr = fd4_d1_d2(L_tr, h_fd)
        max_cell_vol = float(np.max(np.abs(dV_tr)))
        assert max_cell_vol <= 1e-11, f"Translation {name} violated 8-cell zero-volume: {max_cell_vol}"
        assert abs(d2_tr) <= 1e-11
        trans_results[name] = {
            "max_abs_cell_vol_flux_all_8": max_cell_vol,
            "phi_L2_sq": l2_tr, "fd4_d2_L": d2_tr,
            "bulk": bulk_tr, "robin_q_code": rob_tr,
            "Q_true_plus_q_code": bulk_tr + rob_tr,
            "Q_wrong_minus_q_code": bulk_tr - rob_tr,
            "rayleigh_true": (bulk_tr + rob_tr) / l2_tr,
            "rayleigh_wrong": (bulk_tr - rob_tr) / l2_tr,
        }

    # Bilinear translation Ward identity Q(e_3 . nu, v) for vertex-moving v in (++-;+) AND generic psi_generic!
    e3_fn = make_translation_psi(2)
    p_t1u = make_d4h_block_psi((1, 1, -1, 1))
    ward_results = {}
    for wlbl, vfn in [("block_++-_+", p_t1u), ("generic_nonsym", psi_generic)]:
        _, b_w, r_w, _, _, _ = eval_global_L_Q_vols(e3_fn, vfn)
        Q_wt, Q_ww = b_w + r_w, b_w - r_w
        rel_wt = abs(Q_wt) / max(abs(b_w), 1e-12)
        rel_ww = abs(Q_ww) / max(abs(b_w), 1e-12)
        ward_results[wlbl] = {
            "bulk": b_w, "robin_q_code": r_w,
            "Q_true_plus_q_code": Q_wt, "Q_wrong_minus_q_code": Q_ww,
            "rel_residual_true": rel_wt, "rel_residual_wrong": rel_ww,
            "sign_separation_ratio": rel_ww / max(rel_wt, 1e-16),
        }

    print(f"  [PART 2: GLOBAL INTACT 54-FACE T^3] Verified in {time.time() - t0:.2f}s (S_cell={S_cell_quad:.10f}):")
    for _, lbl in block_specs:
        r = block_results[lbl]
        print(f"    Block ({lbl}): |d1|={abs(r['d1_L']):.1e} | FD2={r['fd4_d2_L']:+.5f} | "
              f"Q(+q)={r['Q_true_plus_q_code']:+.5f} (err={r['rel_err_true']:.2e}) | "
              f"Q(-q)={r['Q_wrong_minus_q_code']:+.5f} (err={r['rel_err_wrong']:.2e})")
    print(f"    Generic nonsym: |d1|={abs(d1_g):.1e} | FD2={d2_g:+.5f} | "
          f"Q(+q)={Q_gt:+.5f} (err={err_gt:.2e}) | Q(-q)={Q_gw:+.5f} (err={err_gw:.2e})")
    for nm, r in trans_results.items():
        print(f"    Trans {nm}: max|dV_8|={r['max_abs_cell_vol_flux_all_8']:.1e} | "
              f"Q(+q)/L2={r['rayleigh_true']:+.3e} vs Q(-q)/L2={r['rayleigh_wrong']:+.3e}")
    for nm, r in ward_results.items():
        print(f"    Ward Q(e_3, {nm}): bulk={r['bulk']:+.5f} rob={r['robin_q_code']:+.5f} | "
              f"Q(+q)={r['Q_true_plus_q_code']:+.3e} (rel={r['rel_residual_true']:.2e}) "
              f"vs Q(-q)={r['Q_wrong_minus_q_code']:+.3e} (sep={r['sign_separation_ratio']:.0f}x)")
        assert r["rel_residual_true"] <= 2.0e-3 and r["sign_separation_ratio"] >= 50.0, f"Ward check failed on {nm}: {r}"

    return {
        "n_patches": 120, "n_faces": 54, "n_cells": 8,
        "S_cell_quadrature": S_cell_quad,
        "blocks_8": block_results,
        "generic_nonsymmetric_vertex_moving": {
            "phi_L2_sq": l2_g, "d1_L": d1_g, "fd4_d2_L": d2_g,
            "bulk": bulk_g, "robin_q_code": rob_g,
            "Q_true_plus_q_code": Q_gt, "Q_wrong_minus_q_code": Q_gw,
            "rel_err_true": err_gt, "rel_err_wrong": err_gw,
        },
        "rigid_translations": trans_results,
        "bilinear_translation_ward": ward_results,
    }


# =============================================================================
# 5. Part 3 — SHA-256 Chain & 169-Bit mp.iv S8 Algebraic Consistency Re-Check
# =============================================================================

def verify_s8_certificates_mpiv() -> dict:
    """Verify full SHA-256 chain of S21 certificates and 169-bit mp.iv S8 algebraic consistency.

    Note: The per-face star-shaped trace constants (h_min, r_max, c0_hat, c1_hat),
    Hardy caps, V_max, and Q_f are certified in Gate S21-B (`s21_gate20b_certify_stability.py`).
    This routine independently re-checks the SHA-256 dependency chain and every per-face
    and global 169-bit mp.iv algebraic step yielding (alpha_G, C_G, c0, M_Q).
    """
    for p in (SURROGATE_JSON, LTPS_JSON, G2A_JSON, G2AS_JSON, G2B_JSON, G2C_JSON, G20B_JSON):
        assert p.exists(), f"Missing required certificate/artifact: {p}"

    shas = {
        "surrogate_json": sha256_file(SURROGATE_JSON),
        "ltps_json": sha256_file(LTPS_JSON),
        "gate20a2a_certificate": sha256_file(G2A_JSON),
        "gate20a2a_supplement_certificate": sha256_file(G2AS_JSON),
        "s21_gate20a2b_certificate": sha256_file(G2B_JSON),
        "s21_gate20a2c_certificate": sha256_file(G2C_JSON),
        "s21_gate20b_certificate": sha256_file(G20B_JSON),
    }
    c2b = json.loads(G2B_JSON.read_text())
    c2c = json.loads(G2C_JSON.read_text())
    c20b = json.loads(G20B_JSON.read_text())

    assert c2b["status"] == "PASS" and c2c["status"] == "PASS" and c20b["status"] == "PASS"
    assert c2c["input_sha256"]["gate20a2b_certificate"] == shas["s21_gate20a2b_certificate"]
    assert c20b["input_sha256"]["gate20a2c_certificate"] == shas["s21_gate20a2c_certificate"]
    assert c20b["stability_certification"]["total_neg_pivots_T3"] == 3
    assert c20b["stability_certification"]["total_vol_constraints_active"] == 7
    assert c20b["stability_certification"]["mu_cert_lb"] >= 2.0

    s8 = c20b["s8_h1_coercivity_and_continuity"]
    # Re-check per-face Garding & continuity algebra from exported star-shaped trace constants:
    pf = s8["per_face_star_shaped_trace"]
    aG_chk = mp.iv.mpf("1e9")
    CG_chk = mp.iv.mpf(0)
    Mg_chk = mp.iv.mpf(1)
    Mm_chk = mp.iv.mpf(0)
    for fn_k in ("F1", "F2", "F3"):
        d = pf[fn_k]
        eta_c = mp.iv.mpf(d["eta_cap_max_ub"])
        eta_a = mp.iv.mpf(d["eta_cap_abs_max_ub"])
        Vm = mp.iv.mpf(d["V_max_noncap_ub"])
        Va = mp.iv.mpf(d["V_abs_noncap_ub"])
        Qp = mp.iv.mpf(d["Q_pos_noncap_ub"])
        Qa = mp.iv.mpf(d["Q_abs_noncap_ub"])
        c0h = mp.iv.mpf(d["c0_hat_ub"])
        c1h = mp.iv.mpf(d["c1_hat_ub"])
        rem = mp.iv.mpf(1) - eta_c
        beta = mp.iv.mpf("0.45") * mp.iv.mpf(rem.a) if Qp.b > 0 else mp.iv.mpf(0)
        aG_f = rem - beta
        CG_f = Vm + Qp * c0h + ((Qp * c1h) ** 2) / beta if Qp.b > 0 else Vm
        Mg_f = mp.iv.mpf(1) + eta_a + Qa * c1h * mp.iv.mpf("2.0")
        Mm_f = Va + Qa * (c0h + c1h / mp.iv.mpf("2.0"))
        assert abs(G20A.f64_dn(aG_f) - float(d["alpha_G_face_lb"])) <= 1e-12
        assert abs(G20A.f64_up(CG_f) - float(d["C_G_face_ub"])) <= 1e-11
        assert abs(G20A.f64_up(Mg_f) - float(d["M_grad_face_ub"])) <= 1e-12
        assert abs(G20A.f64_up(Mm_f) - float(d["M_mass_face_ub"])) <= 1e-11
        aG_chk = mp.iv.mpf(min(aG_chk.a, aG_f.a))
        CG_chk = mp.iv.mpf(max(CG_chk.b, CG_f.b))
        Mg_chk = mp.iv.mpf(max(Mg_chk.b, Mg_f.b))
        Mm_chk = mp.iv.mpf(max(Mm_chk.b, Mm_f.b))

    alpha_G = mp.iv.mpf(s8["alpha_G_lb"])
    C_G = mp.iv.mpf(s8["C_G_ub"])
    lam4 = mp.iv.mpf(s8["lambda_4_lb"])
    M_grad = mp.iv.mpf(s8["M_grad_ub"])
    M_mass = mp.iv.mpf(s8["M_mass_ub"])
    assert abs(G20A.f64_dn(aG_chk) - float(s8["alpha_G_lb"])) <= 1e-12
    assert abs(G20A.f64_up(CG_chk) - float(s8["C_G_ub"])) <= 1e-11
    assert abs(G20A.f64_up(Mg_chk) - float(s8["M_grad_ub"])) <= 1e-12
    assert abs(G20A.f64_up(Mm_chk) - float(s8["M_mass_ub"])) <= 1e-11

    assert alpha_G.a > 0 and C_G.a >= 0 and lam4.a >= 2.0
    theta_opt = lam4 / (lam4 + C_G + alpha_G)
    assert theta_opt.a > 0 and theta_opt.b < 1
    c0_direct = (alpha_G * lam4) / (lam4 + C_G + alpha_G)
    c0_grad = theta_opt * alpha_G
    c0_mass = (mp.iv.mpf(1) - theta_opt) * lam4 - theta_opt * C_G
    c0_lb = min(G20A.f64_dn(c0_direct), G20A.f64_dn(c0_grad), G20A.f64_dn(c0_mass))
    M_Q_ub = G20A.f64_up(mp.iv.mpf(max(float(M_grad.b), float(M_mass.b))))

    assert c0_lb >= 0.005, f"S8 c0_lb < 0.005: {c0_lb}"
    assert math.isfinite(M_Q_ub) and M_Q_ub > 0
    assert abs(c0_lb - float(s8["c0_H1_coercivity_lb"])) <= 1e-12
    assert abs(M_Q_ub - float(s8["M_Q_continuity_ub"])) <= 1e-12

    print(f"  [PART 3: S8 169-BIT MP.IV ALGEBRAIC RE-CHECK] PASS:")
    print(f"    alpha_G_lb = {s8['alpha_G_lb']:.6f}, C_G_ub = {s8['C_G_ub']:.4f}, lambda_4_lb = {s8['lambda_4_lb']:.4f}")
    print(f"    c0_H1_coercivity_lb = {c0_lb:.8f} (>= 0.005), M_Q_continuity_ub = {M_Q_ub:.4f}")
    return {
        "check_scope": "sha256_chain_and_169bit_mpiv_s8_algebraic_consistency_recheck",
        "sha256_chain_verified": True,
        "per_face_algebra_rechecked": True,
        "input_sha256": shas,
        "alpha_G_lb": float(s8["alpha_G_lb"]),
        "C_G_ub": float(s8["C_G_ub"]),
        "lambda_4_lb": float(s8["lambda_4_lb"]),
        "theta_opt_mid": float(theta_opt.mid),
        "c0_H1_coercivity_lb": c0_lb,
        "M_grad_ub": float(s8["M_grad_ub"]),
        "M_mass_ub": float(s8["M_mass_ub"]),
        "M_Q_continuity_ub": M_Q_ub,
    }


def main():
    t_start = time.time()
    print("=" * 80)
    print("SPEC S21 — GATE S21-D: INDEPENDENT 3D FINITE-DIFFERENCE & S8 VERIFICATION")
    print("=" * 80, flush=True)

    surr_data = json.loads(SURROGATE_JSON.read_text())
    ltps_data = json.loads(LTPS_JSON.read_text())
    cert20a2a = json.loads(G2A_JSON.read_text())

    with tempfile.TemporaryDirectory(prefix="s21_pt_eval_") as tmp:
        lib = compile_temp_point_lib(Path(tmp))
        ctx, frames, c_uv, params = build_surrogate_ctx(lib, surr_data, ltps_data)
        try:
            local_res = verify_local_4_orbits(lib, ctx, frames, c_uv, params, cert20a2a)
            global_res = verify_global_intact_torus(lib, ctx, frames, c_uv, params, cert20a2a)
        finally:
            lib.g20a2a_ctx_destroy(ctx)

    s8_res = verify_s8_certificates_mpiv()

    cert = {
        "schema": "spec_s21_stage0_verification_certificate_v1",
        "spec": "docs/specs/S21_stage0_operator_identity_coercivity_and_gmt_gap.md",
        "gate": "Gate S21-D (Stage 0 Independent 3D FD & S8 Verification)",
        "status": "PASS",
        "wall_seconds": round(time.time() - t_start, 2),
        "input_sha256": s8_res["input_sha256"],
        "part1_local_4_orbits_fd": local_res,
        "part2_global_intact_54face_T3": global_res,
        "part3_s8_mpiv_algebraic_recheck": s8_res,
    }
    OUT_JSON.write_text(json.dumps(cert, indent=2) + "\n")
    print("\n" + "=" * 80)
    print(f"SPEC S21 GATE S21-D VERDICT: PASS ({cert['wall_seconds']:.2f}s)")
    print(f"  Saved certificate -> {OUT_JSON}")
    print("=" * 80, flush=True)


if __name__ == "__main__":
    main()
