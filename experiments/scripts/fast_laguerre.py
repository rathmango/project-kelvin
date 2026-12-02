#!/usr/bin/env python3
"""
Python ctypes wrapper & Gate G3.0 certification for fast_laguerre.c.
"""
from __future__ import annotations

import ctypes
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
LIB_PATH = Path(__file__).resolve().parent / "libfastlaguerre.so"

_lib = ctypes.CDLL(str(LIB_PATH))
_dbl_p = ctypes.POINTER(ctypes.c_double)
_int_p = ctypes.POINTER(ctypes.c_int)

_lib.solve_equal_volume_laguerre_c.argtypes = [
    ctypes.c_int,    # N
    _dbl_p,          # frac_sites (N x 3)
    _dbl_p,          # P (3 x 3)
    _dbl_p,          # weights_inout (N)
    ctypes.c_double, # tol
    ctypes.c_int,    # max_iter
    _dbl_p,          # S_cell_out
    _dbl_p,          # max_vol_rel_err_out
    _int_p,          # newton_iters_out
    _dbl_p,          # vols_out
    _dbl_p,          # areas_out
    _int_p,          # fcounts_out
    _int_p,          # gon_hist16_out
]
_lib.solve_equal_volume_laguerre_c.restype = ctypes.c_int


def solve_equal_volume_fast(
    frac_sites: np.ndarray,
    periods: np.ndarray,
    init_weights: np.ndarray | None = None,
    tol: float = 1e-12,
    max_iter: int = 40,
) -> dict:
    u = np.ascontiguousarray(frac_sites, dtype=np.float64)
    P = np.ascontiguousarray(periods, dtype=np.float64)
    n = len(u)
    w = np.zeros(n, dtype=np.float64) if init_weights is None else np.ascontiguousarray(init_weights, dtype=np.float64).copy()
    s_out = ctypes.c_double(0.0)
    err_out = ctypes.c_double(0.0)
    it_out = ctypes.c_int(0)
    vols = np.zeros(n, dtype=np.float64)
    areas = np.zeros(n, dtype=np.float64)
    fcounts = np.zeros(n, dtype=np.int32)
    gon16 = np.zeros(16, dtype=np.int32)

    ok = _lib.solve_equal_volume_laguerre_c(
        n,
        u.ctypes.data_as(_dbl_p),
        P.ctypes.data_as(_dbl_p),
        w.ctypes.data_as(_dbl_p),
        tol,
        max_iter,
        ctypes.byref(s_out),
        ctypes.byref(err_out),
        ctypes.byref(it_out),
        vols.ctypes.data_as(_dbl_p),
        areas.ctypes.data_as(_dbl_p),
        fcounts.ctypes.data_as(_int_p),
        gon16.ctypes.data_as(_int_p),
    )
    gon_hist = {str(k): int(gon16[k]) for k in range(3, 16) if gon16[k] > 0}
    return {
        "converged": bool(ok),
        "S_cell": float(s_out.value),
        "max_vol_rel_err": float(err_out.value),
        "newton_iters": int(it_out.value),
        "weights": w,
        "volumes": vols,
        "areas": areas,
        "face_counts": fcounts.tolist(),
        "gon_hist": gon_hist,
    }


def certify_g30():
    """Certify Gate G3.0: C kernel exact parity (< 1e-12) against Python laguerre_periodic.py."""
    from laguerre_periodic import solve_equal_volume_laguerre
    from run_s2_fk_intergrowths import build_sigma_phase

    print("=== Gate G3.0 Certification: fast_laguerre.c vs laguerre_periodic.py ===")
    cases = []
    # BCC
    L_bcc = 2.0 ** (1.0 / 3.0)
    cases.append(("BCC", np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]]), np.eye(3) * L_bcc))
    # A15
    u_a15 = np.array([
        [0, 0, 0], [0.5, 0.5, 0.5], [0.25, 0, 0.5], [0.75, 0, 0.5],
        [0, 0.5, 0.25], [0, 0.5, 0.75], [0.5, 0.25, 0], [0.5, 0.75, 0],
    ], dtype=float)
    cases.append(("A15", u_a15, np.eye(3) * 2.0))
    # Sigma
    u_sig, P_sig = build_sigma_phase()
    cases.append(("sigma", u_sig, P_sig))
    # 20 random triclinic seeds across N = 4..16
    rng = np.random.default_rng(20261202)
    for idx in range(20):
        N = int(rng.integers(4, 17))
        # Generate well-separated random seeds via minimum distance rejection
        pts = []
        while len(pts) < N:
            cand = rng.random(3)
            if all(np.linalg.norm(((cand - p + 0.5) % 1.0) - 0.5) > 0.22 for p in pts):
                pts.append(cand)
        P = np.eye(3) + rng.uniform(-0.22, 0.22, size=(3, 3))
        P = np.triu(P)
        P = P * ((N / abs(float(np.linalg.det(P)))) ** (1.0 / 3.0))
        cases.append((f"rand_{idx}_N{N}", np.array(pts), P))

    max_s_diff = 0.0
    max_v_err = 0.0
    fc_mismatches = 0
    t_py = 0.0
    t_c = 0.0

    for label, u, P in cases:
        t0 = time.perf_counter()
        rp = solve_equal_volume_laguerre(u, P, tol=1e-12)
        t_py += time.perf_counter() - t0

        t0 = time.perf_counter()
        rc = solve_equal_volume_fast(u, P, tol=1e-12)
        t_c += time.perf_counter() - t0

        sdiff = abs(rp["S_cell"] - rc["S_cell"])
        fc_py = [len(c["faces"]) for c in rp["cells"]]
        fc_c = rc["face_counts"]
        max_s_diff = max(max_s_diff, sdiff)
        max_v_err = max(max_v_err, rc["max_vol_rel_err"])
        if fc_py != fc_c:
            fc_mismatches += 1
            print(f"  MISMATCH {label}: py={fc_py} vs c={fc_c}")
        if label in ("BCC", "A15", "sigma"):
            print(f"  [{label:5s}] S_Py={rp['S_cell']:.15f} | S_C={rc['S_cell']:.15f} | diff={sdiff:.2e} | maxVerr={rc['max_vol_rel_err']:.2e}")

    print(f"23/23 cases checked | max |S_C - S_Py| = {max_s_diff:.2e} | maxVerr = {max_v_err:.2e} | fc_mismatches = {fc_mismatches}")
    print(f"Timing: Python = {t_py*1000:.1f} ms | C = {t_c*1000:.1f} ms | Speedup = {t_py/t_c:.1f}x")
    assert max_s_diff < 1e-12, f"Gate G3.0 FAILED: max_s_diff={max_s_diff}"
    assert max_v_err < 1e-11, f"Gate G3.0 FAILED: max_v_err={max_v_err}"
    assert fc_mismatches == 0, f"Gate G3.0 FAILED: fc_mismatches={fc_mismatches}"
    print("GATE G3.0 PASSED!")


if __name__ == "__main__":
    certify_g30()
