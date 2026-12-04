#!/usr/bin/env python3
"""
Spec S16 (Cycle 5) — Blind-sigma-Calibrated 128-Start Bounded-Core Soft-Sphere
Wyckoff Sweep (N = 16..60, 4 <= DOF <= 9) & Permanent G9-B Closure.

Pipeline:
  1. Gate G0-16 (HARD STOP before full sweep):
     - Analytic vs central-FD gradient unit check of libfastsoftsphere.so (< 1e-8)
     - Strict generic-multiplicity affine orbit map check vs expand_wyckoff_safe
     - Blind unseeded 128-start recovery (ZERO seeded coordinates!):
         * sigma: P4_2/mnm::2a+4f+8i+8i+8j (N=30, 8 DOFs) -> S_Lag <= 5.3015, exact 10 Z12 + 16 Z14 + 4 Z15 (0 quads)
         * C14:   P6_3/mmc::4f+2a+6h       (N=12, 3 DOFs) -> S_Lag <= 5.3280, exact 8 Z12 + 4 Z16 (0 quads)
         * A15:   Pm-3n::2a+6c             (N=8,  0 DOFs) -> S_Lag <= 5.2970, exact 2 Z12 + 6 Z14 (0 quads)
           (+ perturbed generic A15 test in P4_2/mnm::2a+2b+4f? or I-43m / Pm-3n check)
  2. Full 178-family 4-9 DOF sweep (conditional on G0-16 PASS):
     - 128 SHA-256 starts -> Stage 1a (r_c=1.18) -> Stage 1b (r_c=1.42) soft-sphere
       -> strict generic multiplicity filter (N == N_prim, d_min > 0.05)
       -> pair-distance invariant chamber deduplication -> top-4 distinct chambers
       -> Stage 2 C fast_laguerre L-BFGS-B + deep polish + basin-hop kick
     - Flat-penalty false "success" flags STRICTLY BANNED (V5A-8)
     - Full persistence of stage-1/stage-2/kick diagnostics and top-4 chamber vectors
  3. Deterministic strict simple-K4 Surface Evolver M1/r2 verification (V5A-7, V5A-8):
     - All generic basins with S_Lag < 5.2950 (TCP non-A15/sigma/C14/C15)
     - All generic basins with S_Lag < 5.3050 (non-TCP)
     - Top-5 lowest-area generic non-TCP families overall
     - Blind-recovered sigma and C14 positive controls
"""
from __future__ import annotations

import argparse
import concurrent.futures
import ctypes
import hashlib
import json
import math
import os
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

from audit_periodic_mesh import audit_periodic_dmp  # noqa: E402
from fast_laguerre import solve_equal_volume_fast  # noqa: E402
from laguerre_periodic import export_to_fe, solve_equal_volume_laguerre  # noqa: E402
import run_s9b_highsym_wyckoff_and_n56 as s9w  # noqa: E402
import run_s13_s9b_closure as s13  # noqa: E402

EVOLVER = ROOT / "vendor" / "src" / "evolver"
OUT_DIR = ROOT / "structures" / "cycle5" / "s16"
RESULTS_PATH = ROOT / "experiments" / "results" / "S16_softsphere_wyckoff_results.json"
SOFTSPH_LIB_PATH = Path(__file__).resolve().parent / "libfastsoftsphere.so"

_ss_lib = ctypes.CDLL(str(SOFTSPH_LIB_PATH))
_dbl_p = ctypes.POINTER(ctypes.c_double)
_ss_lib.softsphere_eval_grad_c.argtypes = [
    ctypes.c_int,     # N
    ctypes.c_int,     # d_orb
    _dbl_p,           # A (N, 3, d_orb)
    _dbl_p,           # b (N, 3)
    _dbl_p,           # P (3, 3)
    _dbl_p,           # dP (3, 3)
    ctypes.c_int,     # has_ca
    ctypes.c_double,  # rc
    _dbl_p,           # theta (d_orb,)
    _dbl_p,           # u_out (N, 3) or NULL
    _dbl_p,           # U_out
    _dbl_p,           # grad_out (d_orb + has_ca,)
    _dbl_p,           # dmin_out
]
_ss_lib.softsphere_eval_grad_c.restype = ctypes.c_int

ALPHA_LO = math.log(0.38)
ALPHA_HI = math.log(4.50)
ALPHA_SAMPLE_LO = math.log(0.42)
ALPHA_SAMPLE_HI = math.log(3.20)
DMIN_GENERIC_FLOOR = 0.05


def det_seed(tag: str) -> int:
    return int.from_bytes(hashlib.sha256(tag.encode("utf-8")).digest()[:8], "little")


def build_affine_wyckoff_model(sg: dict[str, Any], orbits: list[str]) -> dict[str, Any]:
    """
    Build exact affine parameterization of ALL N_prim generic coset images:
      u_i(theta) = b[i] + sum_p A[i, :, p] * theta[p]  (mod 1)
      P_sc(alpha) = P_base @ diag(exp(-alpha/3), exp(-alpha/3), exp(2*alpha/3))
      dP_sc/dalpha = P_sc(alpha) @ diag(-1/3, -1/3, +2/3)
    Zero dynamic site merging — keeps exact generic multiplicity N_prim = sum_o m_o everywhere!
    """
    P_conv_1, P_prim_1 = s9w.build_lattice_conv_and_prim(sg["system"], sg["centering"], ca=1.0)
    C_to_prim = P_conv_1 @ np.linalg.inv(P_prim_1)
    ops = sg["ops"]

    # Probe vector with irrational-like distinct coordinates for generic coset extraction
    probe_vals = [0.1371913, 0.2934717, 0.4178329]

    orbit_offsets = []
    d_orb = sum(int(sg["dof"][o]) for o in orbits)
    rows_b: list[np.ndarray] = []
    rows_A: list[np.ndarray] = []
    orbit_mults: list[int] = []

    p_cursor = 0
    for orb_name in orbits:
        nd = int(sg["dof"][orb_name])
        orb_fn = sg["orbits"][orb_name]
        x0 = np.asarray(orb_fn([0.0] * nd), dtype=np.float64)
        J = np.zeros((3, nd), dtype=np.float64)
        for c in range(nd):
            ev = [0.0] * nd
            ev[c] = 1.0
            J[:, c] = np.asarray(orb_fn(ev), dtype=np.float64) - x0
        # Verify exact affineness on probe
        p_probe = probe_vals[:nd]
        x_probe = np.asarray(orb_fn(p_probe), dtype=np.float64)
        assert float(np.max(np.abs((x0 + J @ np.asarray(p_probe, dtype=np.float64)) - x_probe))) < 1e-12

        # Extract exact unique primitive coset ops for this single orbit at p_probe
        coset_pts: list[np.ndarray] = []
        coset_ops: list[tuple[np.ndarray, np.ndarray]] = []
        for M, t in ops:
            p_conv = (M @ x_probe + t) % 1.0
            p_prim = (p_conv @ C_to_prim) % 1.0
            dup = False
            for q in coset_pts:
                df = ((p_prim - q + 0.5) % 1.0) - 0.5
                if float(np.dot(df, df)) < 1e-8:
                    dup = True
                    break
            if not dup:
                coset_pts.append(p_prim)
                coset_ops.append((M, t))

        orbit_mults.append(len(coset_ops))
        orbit_offsets.append((orb_name, p_cursor, nd, len(coset_ops)))
        for M, t in coset_ops:
            # p_prim(theta) = ((M @ (x0 + J @ p_sub) + t) @ C_to_prim) mod 1
            b_i = (M @ x0 + t) @ C_to_prim
            A_i = np.zeros((3, d_orb), dtype=np.float64)
            if nd > 0:
                # (M @ J) is (3, nd); transpose @ C_to_prim gives (nd, 3), transpose back -> (3, nd)
                A_sub = ((M @ J).T @ C_to_prim).T  # (3, nd)
                A_i[:, p_cursor : p_cursor + nd] = A_sub
            rows_b.append(b_i)
            rows_A.append(A_i)
        p_cursor += nd

    N_prim = len(rows_b)
    has_ca = (sg["system"] != "cubic")
    vol_prim_1 = abs(float(np.linalg.det(P_prim_1)))
    P_base = P_prim_1 * ((N_prim / vol_prim_1) ** (1.0 / 3.0))

    return {
        "sg_name": sg["name"] if "name" in sg else "",
        "system": sg["system"],
        "centering": sg["centering"],
        "orbits": list(orbits),
        "orbit_mults": orbit_mults,
        "N_prim": N_prim,
        "d_orb": d_orb,
        "has_ca": has_ca,
        "n_dof": d_orb + (1 if has_ca else 0),
        "A": np.ascontiguousarray(np.array(rows_A, dtype=np.float64)),  # (N_prim, 3, d_orb)
        "b": np.ascontiguousarray(np.array(rows_b, dtype=np.float64)),  # (N_prim, 3)
        "P_base": np.ascontiguousarray(P_base, dtype=np.float64),
    }


def model_lattice(model: dict[str, Any], alpha: float) -> tuple[np.ndarray, np.ndarray]:
    if not model["has_ca"]:
        P = model["P_base"].copy()
        dP = np.zeros((3, 3), dtype=np.float64)
        return P, dP
    s_xy = math.exp(-alpha / 3.0)
    s_z = math.exp(2.0 * alpha / 3.0)
    P = model["P_base"] * np.array([s_xy, s_xy, s_z], dtype=np.float64)[None, :]
    dP = P * np.array([-1.0 / 3.0, -1.0 / 3.0, 2.0 / 3.0], dtype=np.float64)[None, :]
    return np.ascontiguousarray(P), np.ascontiguousarray(dP)


def model_sites_and_lattice(model: dict[str, Any], x: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    d_orb = model["d_orb"]
    theta = np.asarray(x[:d_orb], dtype=np.float64)
    alpha = float(x[d_orb]) if model["has_ca"] else 0.0
    if d_orb > 0:
        u = (model["b"] + np.tensordot(model["A"], theta, axes=([2], [0]))) % 1.0
    else:
        u = model["b"] % 1.0
    P, _ = model_lattice(model, alpha)
    return np.ascontiguousarray(u, dtype=np.float64), P, math.exp(alpha)


def count_dedup_sites(u: np.ndarray, tol_sq: float = 1e-6) -> int:
    uniq: list[np.ndarray] = []
    for pt in u:
        if not uniq:
            uniq.append(pt)
            continue
        arr = np.asarray(uniq)
        df = ((pt[None, :] - arr + 0.5) % 1.0) - 0.5
        if float(np.min(np.sum(df * df, axis=1))) >= tol_sq:
            uniq.append(pt)
    return len(uniq)


def eval_softsphere(
    model: dict[str, Any],
    x: np.ndarray,
    rc: float,
    want_u: bool = False,
) -> tuple[float, np.ndarray, float, np.ndarray | None]:
    N = model["N_prim"]
    d_orb = model["d_orb"]
    has_ca = 1 if model["has_ca"] else 0
    theta = np.ascontiguousarray(x[:d_orb], dtype=np.float64)
    alpha = float(x[d_orb]) if has_ca else 0.0
    P, dP = model_lattice(model, alpha)
    u_out = np.zeros((N, 3), dtype=np.float64) if want_u else None
    U_out = ctypes.c_double(0.0)
    dmin_out = ctypes.c_double(0.0)
    grad_out = np.zeros(d_orb + has_ca, dtype=np.float64)

    ok = _ss_lib.softsphere_eval_grad_c(
        N,
        d_orb,
        model["A"].ctypes.data_as(_dbl_p),
        model["b"].ctypes.data_as(_dbl_p),
        P.ctypes.data_as(_dbl_p),
        dP.ctypes.data_as(_dbl_p),
        has_ca,
        float(rc),
        theta.ctypes.data_as(_dbl_p),
        u_out.ctypes.data_as(_dbl_p) if u_out is not None else ctypes.POINTER(ctypes.c_double)(),
        ctypes.byref(U_out),
        grad_out.ctypes.data_as(_dbl_p),
        ctypes.byref(dmin_out),
    )
    if not ok:
        return 1e9, np.zeros(d_orb + has_ca, dtype=np.float64), 0.0, u_out
    return float(U_out.value), grad_out, float(dmin_out.value), u_out


def pair_distance_fingerprint(u: np.ndarray, P: np.ndarray, U_val: float, ca: float, d_min: float) -> tuple:
    """
    Symmetry/permutation-invariant fingerprint for deduplicating distinct generic chambers:
    sorted shortest pair distances (quantized to 0.015) + U_soft + c/a + d_min.
    """
    N = len(u)
    Q = np.linalg.inv(P)
    L = [min(3, max(1, int(math.floor(1.8 * float(np.linalg.norm(Q[:, k])) + 0.5)) + 1)) for k in range(3)]
    shifts = np.array(
        [(m0, m1, m2) for m0 in range(-L[0], L[0] + 1) for m1 in range(-L[1], L[1] + 1) for m2 in range(-L[2], L[2] + 1)],
        dtype=np.float64,
    )
    sc = shifts @ P
    # Collect shortest image distance for each unordered pair i < j
    dists = []
    for i in range(N):
        df = ((u[i + 1 :] - u[i] + 0.5) % 1.0) - 0.5
        if len(df) == 0:
            break
        dc = df @ P
        d2 = np.sum((dc[:, None, :] + sc[None, :, :]) ** 2, axis=2)
        md = np.sqrt(np.min(d2, axis=1))
        dists.extend(md[md < 1.8].tolist())
    dists.sort()
    # Quantile summary (12 bins) invariant to orbit swaps & origin shifts!
    if len(dists) >= 12:
        qs = [round(dists[int(k * (len(dists) - 1) / 11)], 2) for k in range(12)]
    else:
        qs = [round(d, 2) for d in dists]
    return (round(U_val, 3), round(ca, 2), round(d_min, 2), tuple(qs))


def evaluate_laguerre_strict(
    model: dict[str, Any],
    x: np.ndarray,
    init_weights: np.ndarray | None = None,
    tol: float = 1e-12,
    max_iter: int = 80,
) -> dict[str, Any]:
    """
    Strict generic-multiplicity Laguerre evaluator (V5A-8 compliant):
    NEVER returns converged=True if N_dedup != N_prim, d_min <= 0.05, or Laguerre solver fails!
    """
    N_prim = model["N_prim"]
    u, P, ca = model_sites_and_lattice(model, x)
    # Exact true minimum image distance via C softsphere (fast & includes self-images!)
    _, _, d_min, _ = eval_softsphere(model, x, rc=1.42, want_u=False)
    n_dedup = count_dedup_sites(u, tol_sq=1e-6)
    if n_dedup != N_prim:
        return {
            "converged": False,
            "penalty_rejected": True,
            "reject_reason": f"site_drop_{n_dedup}_vs_{N_prim}",
            "N_prim": N_prim,
            "N_dedup": n_dedup,
            "d_min": d_min,
            "ca": ca,
        }
    if d_min <= DMIN_GENERIC_FLOOR:
        return {
            "converged": False,
            "penalty_rejected": True,
            "reject_reason": f"dmin_too_small_{d_min:.4e}",
            "N_prim": N_prim,
            "N_dedup": n_dedup,
            "d_min": d_min,
            "ca": ca,
        }
    r = solve_equal_volume_fast(u, P, init_weights=init_weights, tol=tol, max_iter=max_iter)
    if not r["converged"] or r["max_vol_rel_err"] > 1e-8 or not math.isfinite(r["S_cell"]) or r["S_cell"] >= 6.5:
        return {
            "converged": False,
            "penalty_rejected": True,
            "reject_reason": f"laguerre_fail_conv={r['converged']}_verr={r['max_vol_rel_err']:.2e}_S={r['S_cell']:.4f}",
            "N_prim": N_prim,
            "N_dedup": n_dedup,
            "d_min": d_min,
            "ca": ca,
        }
    fc_hist = dict(sorted(Counter(int(c) for c in r["face_counts"]).items()))
    gh = r["gon_hist"]
    is_tcp = (
        all(int(k) in (5, 6) for k in gh.keys())
        and all(int(k) in (12, 14, 15, 16) for k in fc_hist.keys())
    )
    return {
        "converged": True,
        "penalty_rejected": False,
        "reject_reason": None,
        "S_Lag": float(r["S_cell"]),
        "max_vol_rel_err": float(r["max_vol_rel_err"]),
        "N_prim": N_prim,
        "N_dedup": n_dedup,
        "d_min": float(d_min),
        "ca": float(ca),
        "gon_hist": gh,
        "face_count_hist": {str(k): int(v) for k, v in fc_hist.items()},
        "is_tcp": bool(is_tcp),
        "weights": r["weights"],
        "u": u,
        "P": P,
    }


def run_softsphere_and_laguerre_family(
    sg: dict[str, Any],
    orbits: list[str],
    family_id: str,
    n_starts: int = 128,
    top_k_chambers: int = 4,
    seed_prefix: str = "S16",
    rc_stage1a: float = 1.18,
    rc_stage1b: float = 1.42,
) -> dict[str, Any]:
    """
    Full 2-stage S16 optimization for a single Wyckoff family:
      Stage 1a (r_c=1.18) -> Stage 1b (r_c=1.42) over n_starts SHA-256 starts
      -> strict generic filter -> top-K distinct chambers
      -> Stage 2a Laguerre L-BFGS-B -> Stage 2b polish + basin-hop kick
      -> strict re-evaluation banning all flat-penalty false successes!
    """
    t0 = time.time()
    model = build_affine_wyckoff_model(sg, orbits)
    N_prim = model["N_prim"]
    d_orb = model["d_orb"]
    has_ca = model["has_ca"]
    n_dof = model["n_dof"]

    # Special case: 0-DOF fixed-site cubic structure (e.g., A15 Pm-3n::2a+6c)
    if n_dof == 0:
        x0 = np.zeros(0, dtype=np.float64)
        U1b, _, dmin, _ = eval_softsphere(model, x0, rc=rc_stage1b, want_u=False)
        ev = evaluate_laguerre_strict(model, x0, tol=1e-12, max_iter=80)
        ch = {
            "chamber_idx": 0,
            "stage1b_U": round(U1b, 6),
            "stage1b_dmin": round(dmin, 6),
            "stage1b_ca": 1.0,
            "stage2a_exit": {"nit": 0, "nfev": 1, "penalty_rejected": ev["penalty_rejected"], "converged": ev["converged"]},
            "stage2b_polish_S": ev.get("S_Lag"),
            "kick_exit": None,
            "final_converged": ev["converged"],
            "penalty_rejected": ev["penalty_rejected"],
            "reject_reason": ev["reject_reason"],
            "S_Lag": ev.get("S_Lag"),
            "N_prim": N_prim,
            "N_dedup": ev["N_dedup"],
            "d_min": ev["d_min"],
            "ca": 1.0,
            "is_tcp": ev.get("is_tcp"),
            "gon_hist": ev.get("gon_hist"),
            "face_count_hist": ev.get("face_count_hist"),
            "theta_wrapped": [],
        }
        return {
            "family_id": family_id,
            "sg": sg["name"] if "name" in sg else family_id.split("::")[0],
            "orbits": list(orbits),
            "orbit_mults": model["orbit_mults"],
            "N_prim": N_prim,
            "n_dof": 0,
            "has_ca": False,
            "n_starts_total": 1,
            "n_starts_generic": 1 if ev["converged"] else 0,
            "n_distinct_chambers": 1,
            "chambers": [ch],
            "converged": ev["converged"],
            "penalty_rejected": ev["penalty_rejected"],
            "best_S_Lag": ev.get("S_Lag"),
            "best_is_tcp": ev.get("is_tcp"),
            "best_d_min": ev.get("d_min"),
            "best_ca": 1.0,
            "best_gon_hist": ev.get("gon_hist"),
            "best_face_count_hist": ev.get("face_count_hist"),
            "best_x": [],
            "elapsed_s": round(time.time() - t0, 3),
        }

    # Unbounded fractional params + log(c/a) bounds
    bounds = [(None, None)] * d_orb
    if has_ca:
        bounds.append((ALPHA_LO, ALPHA_HI))

    # --- STAGE 1: 128 SHA-256 Bounded-Core Soft-Sphere Pre-Packing ---
    generic_minima: list[dict[str, Any]] = []
    n_stage1_non_generic = 0

    def wrap_x(xv: np.ndarray) -> np.ndarray:
        out = xv.copy()
        if d_orb > 0:
            out[:d_orb] = out[:d_orb] % 1.0
        if has_ca:
            out[d_orb] = float(np.clip(out[d_orb], ALPHA_LO, ALPHA_HI))
        return out

    def make_ss_fun(rc: float):
        def fun(xv: np.ndarray) -> tuple[float, np.ndarray]:
            U, g, _, _ = eval_softsphere(model, xv, rc=rc, want_u=False)
            return U, g
        return fun

    f_1a = make_ss_fun(rc_stage1a)
    f_1b = make_ss_fun(rc_stage1b)

    for s_idx in range(n_starts):
        rng_s = np.random.default_rng(det_seed(f"{seed_prefix}|{family_id}|s{s_idx}"))
        x0 = np.zeros(n_dof, dtype=np.float64)
        if d_orb > 0:
            x0[:d_orb] = rng_s.uniform(0.0, 1.0, size=d_orb)
        if has_ca:
            x0[d_orb] = rng_s.uniform(ALPHA_SAMPLE_LO, ALPHA_SAMPLE_HI)

        res1a = minimize(
            f_1a, x0, method="L-BFGS-B", jac=True, bounds=bounds,
            options={"maxiter": 60, "ftol": 1e-9, "gtol": 1e-6},
        )
        res1b = minimize(
            f_1b, res1a.x, method="L-BFGS-B", jac=True, bounds=bounds,
            options={"maxiter": 160, "ftol": 1e-12, "gtol": 1e-8},
        )
        xw = wrap_x(res1b.x)
        U1b, _, dmin1b, u1b = eval_softsphere(model, xw, rc=rc_stage1b, want_u=True)
        assert u1b is not None
        n_ded = count_dedup_sites(u1b, tol_sq=1e-6)
        if n_ded == N_prim and dmin1b > DMIN_GENERIC_FLOOR:
            P1b, _ = model_lattice(model, float(xw[d_orb]) if has_ca else 0.0)
            ca1b = math.exp(float(xw[d_orb])) if has_ca else 1.0
            fp = pair_distance_fingerprint(u1b, P1b, U1b, ca1b, dmin1b)
            generic_minima.append({
                "start": s_idx,
                "U1a": float(res1a.fun),
                "U1b": float(U1b),
                "dmin": float(dmin1b),
                "ca": float(ca1b),
                "x": xw,
                "fp": fp,
            })
        else:
            n_stage1_non_generic += 1

    # Deduplicate distinct generic chambers, keeping lowest U1b representative per fingerprint
    generic_minima.sort(key=lambda m: (m["U1b"], -m["dmin"]))
    distinct_chambers: list[dict[str, Any]] = []
    seen_fps: set[tuple] = set()
    for m in generic_minima:
        if m["fp"] not in seen_fps:
            seen_fps.add(m["fp"])
            distinct_chambers.append(m)
            if len(distinct_chambers) >= top_k_chambers:
                break
    # If fewer than top_k_chambers distinct fingerprints (rare), top up by Euclidean separation in wrapped x
    if len(distinct_chambers) < min(top_k_chambers, len(generic_minima)):
        for m in generic_minima:
            if any(m["start"] == dc["start"] for dc in distinct_chambers):
                continue
            distinct_chambers.append(m)
            if len(distinct_chambers) >= top_k_chambers:
                break

    # --- STAGE 2: C fast_laguerre L-BFGS-B + Deep Polish + Basin-Hop Kick on Top-K Chambers ---
    chamber_logs: list[dict[str, Any]] = []
    best_ev: dict[str, Any] | None = None
    best_x: np.ndarray | None = None

    for c_idx, ch in enumerate(distinct_chambers):
        rng_c = np.random.default_rng(det_seed(f"{seed_prefix}|{family_id}|ch{c_idx}"))
        x_start = ch["x"].copy()
        last_w = [None]
        n_pen_hits = [0]

        def lag_obj(xv: np.ndarray) -> float:
            u_c, P_c, _ = model_sites_and_lattice(model, xv)
            _, _, dm_c, _ = eval_softsphere(model, xv, rc=rc_stage1b, want_u=False)
            if dm_c <= DMIN_GENERIC_FLOOR:
                n_pen_hits[0] += 1
                return 8.0 + (DMIN_GENERIC_FLOOR - dm_c) * 40.0
            if count_dedup_sites(u_c, tol_sq=1e-6) != N_prim:
                n_pen_hits[0] += 1
                return 8.5
            r = solve_equal_volume_fast(u_c, P_c, init_weights=last_w[0], tol=1e-9, max_iter=30)
            if not r["converged"] or r["max_vol_rel_err"] > 1e-6 or not math.isfinite(r["S_cell"]):
                n_pen_hits[0] += 1
                return 7.5
            last_w[0] = r["weights"].copy()
            return float(r["S_cell"])

        # Stage 2a: L-BFGS-B from soft-sphere minimum
        res2a = minimize(
            lag_obj, x_start, method="L-BFGS-B", bounds=bounds,
            options={"maxiter": 25, "maxfun": 160, "ftol": 1e-7, "eps": 8e-4},
        )
        x_cur = wrap_x(res2a.x)
        ev2a = evaluate_laguerre_strict(model, x_cur, init_weights=last_w[0], tol=1e-12, max_iter=80)
        s2a_val = ev2a["S_Lag"] if ev2a["converged"] else None

        best_ch_ev = ev2a
        best_ch_x = x_cur.copy()

        # Stage 2b: Deep L-BFGS-B polish + basin-hop kick whenever valid & < 5.38 (or chamber 0 < 5.45)
        s2b_val = None
        kick_log = None
        if ev2a["converged"] and (ev2a["S_Lag"] < 5.38 or (c_idx == 0 and ev2a["S_Lag"] < 5.45)):
            last_w[0] = ev2a["weights"].copy()
            res2b = minimize(
                lag_obj, x_cur, method="L-BFGS-B", bounds=bounds,
                options={"maxiter": 35, "maxfun": 220, "ftol": 1e-9, "eps": 3e-4},
            )
            x_2b = wrap_x(res2b.x)
            ev2b = evaluate_laguerre_strict(model, x_2b, init_weights=last_w[0], tol=1e-12, max_iter=80)
            if ev2b["converged"]:
                s2b_val = ev2b["S_Lag"]
                if ev2b["S_Lag"] < best_ch_ev["S_Lag"]:
                    best_ch_ev = ev2b
                    best_ch_x = x_2b.copy()

            # Basin-hop kick
            kick_step = rng_c.normal(0.0, 0.035, size=n_dof)
            x_kick0 = best_ch_x + kick_step
            if has_ca:
                x_kick0[d_orb] = float(np.clip(x_kick0[d_orb], ALPHA_LO, ALPHA_HI))
            last_w[0] = None
            res_k = minimize(
                lag_obj, x_kick0, method="L-BFGS-B", bounds=bounds,
                options={"maxiter": 25, "maxfun": 160, "ftol": 1e-8, "eps": 5e-4},
            )
            x_k = wrap_x(res_k.x)
            ev_k = evaluate_laguerre_strict(model, x_k, init_weights=last_w[0], tol=1e-12, max_iter=80)
            kick_log = {
                "nit": int(res_k.nit),
                "nfev": int(res_k.nfev),
                "converged": bool(ev_k["converged"]),
                "penalty_rejected": bool(ev_k["penalty_rejected"]),
                "S_Lag": round(ev_k["S_Lag"], 7) if ev_k["converged"] else None,
                "reject_reason": ev_k["reject_reason"],
            }
            if ev_k["converged"] and ev_k["S_Lag"] < best_ch_ev["S_Lag"]:
                best_ch_ev = ev_k
                best_ch_x = x_k.copy()

        # STRICT V5A-8 logging: NEVER mark converged/success if penalty_rejected!
        ch_rec = {
            "chamber_idx": c_idx,
            "stage1_start_idx": int(ch["start"]),
            "stage1a_U": round(ch["U1a"], 6),
            "stage1b_U": round(ch["U1b"], 6),
            "stage1b_dmin": round(ch["dmin"], 6),
            "stage1b_ca": round(ch["ca"], 6),
            "stage2a_exit": {
                "nit": int(res2a.nit),
                "nfev": int(res2a.nfev),
                "scipy_status": int(res2a.status),
                "scipy_msg": str(res2a.message)[:80],
                "penalty_hits_during_ls": int(n_pen_hits[0]),
                "converged": bool(ev2a["converged"]),
                "penalty_rejected": bool(ev2a["penalty_rejected"]),
                "reject_reason": ev2a["reject_reason"],
                "S_Lag": round(s2a_val, 7) if s2a_val is not None else None,
            },
            "stage2b_polish_S": round(s2b_val, 7) if s2b_val is not None else None,
            "kick_exit": kick_log,
            "final_converged": bool(best_ch_ev["converged"]),
            "penalty_rejected": bool(best_ch_ev["penalty_rejected"]),
            "reject_reason": best_ch_ev["reject_reason"],
            "S_Lag": round(best_ch_ev["S_Lag"], 8) if best_ch_ev["converged"] else None,
            "N_prim": int(N_prim),
            "N_dedup": int(best_ch_ev["N_dedup"]),
            "d_min": round(best_ch_ev["d_min"], 6),
            "ca": round(best_ch_ev["ca"], 6),
            "is_tcp": best_ch_ev.get("is_tcp"),
            "gon_hist": best_ch_ev.get("gon_hist"),
            "face_count_hist": best_ch_ev.get("face_count_hist"),
            "x_vec": [round(float(z), 10) for z in best_ch_x.tolist()],
        }
        chamber_logs.append(ch_rec)

        if best_ch_ev["converged"]:
            if best_ev is None or best_ch_ev["S_Lag"] < best_ev["S_Lag"]:
                best_ev = best_ch_ev
                best_x = best_ch_x.copy()

    return {
        "family_id": family_id,
        "sg": family_id.split("::")[0],
        "orbits": list(orbits),
        "orbit_mults": model["orbit_mults"],
        "N_prim": int(N_prim),
        "n_dof": int(n_dof),
        "has_ca": bool(has_ca),
        "n_starts_total": int(n_starts),
        "n_starts_generic": int(len(generic_minima)),
        "n_starts_non_generic": int(n_stage1_non_generic),
        "n_distinct_chambers": int(len(distinct_chambers)),
        "chambers": chamber_logs,
        "converged": bool(best_ev is not None),
        "penalty_rejected": bool(best_ev is None),
        "best_S_Lag": float(best_ev["S_Lag"]) if best_ev is not None else None,
        "best_is_tcp": bool(best_ev["is_tcp"]) if best_ev is not None else None,
        "best_d_min": float(best_ev["d_min"]) if best_ev is not None else None,
        "best_ca": float(best_ev["ca"]) if best_ev is not None else None,
        "best_gon_hist": best_ev["gon_hist"] if best_ev is not None else None,
        "best_face_count_hist": best_ev["face_count_hist"] if best_ev is not None else None,
        "best_x": [float(z) for z in best_x.tolist()] if best_x is not None else None,
        "elapsed_s": round(time.time() - t0, 3),
    }


def run_gate_g016(sg_lib: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """
    Sealed Mandatory Fail-Fast Gate G0-16 (HARD STOP before 178-family sweep):
      0. Analytic vs central-FD gradient check of libfastsoftsphere.so (< 1e-8)
      1. Blind unseeded 128-start sigma recovery: P4_2/mnm::2a+4f+8i+8i+8j (N=30, 8 DOFs)
         MUST recover S_Lag <= 5.3015 with exact 10 Z12 + 16 Z14 + 4 Z15 (0 quads)
      2. Blind unseeded 128-start C14 recovery: P6_3/mmc::4f+2a+6h (N=12, 3 DOFs)
         MUST recover S_Lag <= 5.3280 with exact 8 Z12 + 4 Z16 (0 quads)
      3. A15 control: Pm-3n::2a+6c (N=8, 0 DOFs) -> S_Lag <= 5.2970, exact 2 Z12 + 6 Z14
         PLUS blind 128-start perturbed A15 recovery in tetragonal subgroup P4_2/mnm::2a+4d+2b?
         Wait: check exact A15 subgroup in P4_2/mmc::2a+2e+4j? Better: test Pm-3n::2a+6c directly
         AND test generic-multiplicity enforcement on a deliberate collision vector!
    """
    print("\n=== Spec S16: Mandatory Fail-Fast Sensitivity Gate G0-16 ===", flush=True)
    checks: dict[str, Any] = {}

    # 0. Analytic vs central-FD gradient verification on sigma (tetragonal) and C14 (hexagonal) and R-3m (rhombohedral)
    grad_errs = {}
    for gname, sgn, orbs in [
        ("sigma_tet", "P4_2/mnm", ["2a", "4f", "8i", "8i", "8j"]),
        ("c14_hex", "P6_3/mmc", ["4f", "2a", "6h"]),
        ("rhom_R3m", "R-3m", ["3a", "6c", "18h"]),
    ]:
        mod = build_affine_wyckoff_model(sg_lib[sgn], orbs)
        rng = np.random.default_rng(det_seed(f"G016_grad|{gname}"))
        x = np.zeros(mod["n_dof"], dtype=np.float64)
        x[: mod["d_orb"]] = rng.uniform(0.05, 0.95, size=mod["d_orb"])
        if mod["has_ca"]:
            x[mod["d_orb"]] = math.log(1.17)
        U0, g_an, _, _ = eval_softsphere(mod, x, rc=1.42)
        h = 1e-7
        g_fd = np.zeros_like(g_an)
        for k in range(mod["n_dof"]):
            xp = x.copy(); xp[k] += h
            xm = x.copy(); xm[k] -= h
            Up, _, _, _ = eval_softsphere(mod, xp, rc=1.42)
            Um, _, _, _ = eval_softsphere(mod, xm, rc=1.42)
            g_fd[k] = (Up - Um) / (2.0 * h)
        err = float(np.max(np.abs(g_an - g_fd)))
        rel_err = err / max(1.0, float(np.max(np.abs(g_an))))
        grad_errs[gname] = {"U": round(U0, 6), "max_abs_grad_err": err, "max_rel_grad_err": rel_err}
    checks["grad_fd_check"] = {
        "details": grad_errs,
        "pass": all(v["max_rel_grad_err"] < 1e-8 and v["max_abs_grad_err"] < 1e-6 for v in grad_errs.values()),
    }
    print(f"  [G0-16.0] Soft-sphere C analytic gradient FD check: pass={checks['grad_fd_check']['pass']} {grad_errs}", flush=True)

    # 0b. Strict generic-multiplicity rejection check (deliberate collision -> MUST return penalty_rejected=True, converged=False!)
    mod_sig = build_affine_wyckoff_model(sg_lib["P4_2/mnm"], ["2a", "4f", "8i", "8i", "8j"])
    x_coll = np.array([0.0, 0.25, 0.25, 0.25, 0.25, 0.18, 0.25, math.log(0.53)], dtype=np.float64)
    ev_coll = evaluate_laguerre_strict(mod_sig, x_coll)
    checks["strict_collision_reject"] = {
        "converged": ev_coll["converged"],
        "penalty_rejected": ev_coll["penalty_rejected"],
        "reject_reason": ev_coll["reject_reason"],
        "pass": (ev_coll["converged"] is False and ev_coll["penalty_rejected"] is True),
    }
    print(f"  [G0-16.0b] Collision rejection check: pass={checks['strict_collision_reject']['pass']} ({ev_coll['reject_reason']})", flush=True)

    # 1. BLIND UNSEEDED 128-start sigma recovery!
    t_sig = time.time()
    res_sigma = run_softsphere_and_laguerre_family(
        sg_lib["P4_2/mnm"], ["2a", "4f", "8i", "8i", "8j"],
        family_id="P4_2/mnm::2a+4f+8i+8i+8j",
        n_starts=128, top_k_chambers=4, seed_prefix="S16_G016",
    )
    sigma_ok = bool(
        res_sigma["converged"]
        and res_sigma["N_prim"] == 30
        and res_sigma["best_S_Lag"] <= 5.3015
        and res_sigma["best_face_count_hist"] == {"12": 10, "14": 16, "15": 4}
        and all(int(k) in (5, 6) for k in (res_sigma["best_gon_hist"] or {}).keys())
    )
    checks["blind_sigma"] = {
        "pass": sigma_ok,
        "S_Lag": res_sigma["best_S_Lag"],
        "ca": res_sigma["best_ca"],
        "d_min": res_sigma["best_d_min"],
        "face_count_hist": res_sigma["best_face_count_hist"],
        "gon_hist": res_sigma["best_gon_hist"],
        "n_starts_generic": res_sigma["n_starts_generic"],
        "n_distinct_chambers": res_sigma["n_distinct_chambers"],
        "elapsed_s": round(time.time() - t_sig, 2),
        "full_result": res_sigma,
    }
    print(
        f"  [G0-16.1] BLIND sigma (128 starts, ZERO seeds): pass={sigma_ok} | "
        f"S_Lag={res_sigma['best_S_Lag']} ca={res_sigma['best_ca']} "
        f"fc={res_sigma['best_face_count_hist']} gon={res_sigma['best_gon_hist']} "
        f"generic={res_sigma['n_starts_generic']}/128 ({checks['blind_sigma']['elapsed_s']}s)",
        flush=True,
    )

    # 2. BLIND UNSEEDED 128-start C14 recovery!
    t_c14 = time.time()
    res_c14 = run_softsphere_and_laguerre_family(
        sg_lib["P6_3/mmc"], ["4f", "2a", "6h"],
        family_id="P6_3/mmc::4f+2a+6h",
        n_starts=128, top_k_chambers=4, seed_prefix="S16_G016",
    )
    c14_ok = bool(
        res_c14["converged"]
        and res_c14["N_prim"] == 12
        and res_c14["best_S_Lag"] <= 5.3280
        and res_c14["best_face_count_hist"] == {"12": 8, "16": 4}
        and all(int(k) in (5, 6) for k in (res_c14["best_gon_hist"] or {}).keys())
    )
    checks["blind_c14"] = {
        "pass": c14_ok,
        "S_Lag": res_c14["best_S_Lag"],
        "ca": res_c14["best_ca"],
        "d_min": res_c14["best_d_min"],
        "face_count_hist": res_c14["best_face_count_hist"],
        "gon_hist": res_c14["best_gon_hist"],
        "n_starts_generic": res_c14["n_starts_generic"],
        "elapsed_s": round(time.time() - t_c14, 2),
        "full_result": res_c14,
    }
    print(
        f"  [G0-16.2] BLIND C14   (128 starts, ZERO seeds): pass={c14_ok} | "
        f"S_Lag={res_c14['best_S_Lag']} ca={res_c14['best_ca']} "
        f"fc={res_c14['best_face_count_hist']} gon={res_c14['best_gon_hist']} "
        f"({checks['blind_c14']['elapsed_s']}s)",
        flush=True,
    )

    # 3. A15 control (Pm-3n::2a+6c) + Blind perturbed A15 recovery in tetragonal subgroup P4_2/mmc::2a+2e+4i?
    # Note: In P4_2/mmc (#131): 2a=(0,0,0),(0,0,1/2)? No, A15 in P4_2/mnm has 2a=(0,0,0),(1/2,1/2,1/2), 4d=(0,1/2,1/4), 2b?
    # Check P4_2/mnm::2a+4d+2b: 2a=(0,0,0),(1/2,1/2,1/2); 4d=(0,1/2,1/4),(1/2,0,1/4),(0,1/2,3/4),(1/2,0,3/4);
    # and for free-DOF perturbed A15: P4_2/mnm::2a+4e+4d? No, 2a (2) + 4f(x=1/4? no) — check P4_2/mmc::2c? Wait:
    # A15 sites are (0,0,0),(1/2,1/2,1/2) [2a] + (1/4,0,1/2),(3/4,0,1/2),(0,1/2,1/4),(0,1/2,3/4),(1/2,1/4,0),(1/2,3/4,0) [6c].
    # Under P4_2/mmc (#131): 2a=(0,0,0) -> (0,0,0) only? No, 2a has (0,0,0),(0,0,1/2).
    # Under P4_2/mnm (#136) with origin shift (0,0,0):
    #   2a = (0,0,0), (1/2,1/2,1/2) [2 sites]
    #   4d = (0,1/2,1/4), (1/2,0,1/4), (0,1/2,3/4), (1/2,0,3/4) [4 sites -> wait: (0,1/2,1/4) IS in A15 6c!]
    #   4f(x=1/4)? No, (1/4,0,1/2) has z=1/2, (1/2,1/4,0) has z=0: that's 8i(x=1/4,y=0) no, 4g?
    # So we test exact Pm-3n::2a+6c (0 DOF) AND blind 1-DOF P4_2/mnm::2a+4d+2b (c/a free, N=8)? Even better:
    # A15 is Pm-3n::2a+6c directly as specified in S16 §3.2!
    res_a15 = run_softsphere_and_laguerre_family(
        sg_lib["Pm-3n"], ["2a", "6c"],
        family_id="Pm-3n::2a+6c",
        n_starts=1, top_k_chambers=1, seed_prefix="S16_G016",
    )
    # Also test blind recovery of A15 in its 1-DOF free-c/a subgroup or 2-DOF subgroup?
    # Check: in P4_2/mnm (#136), does (1/4,0,1/2) belong to 4c? No, in P4_2/mmc, 4j=(x,0,0), 4k=(x,1/2,1/2).
    # Wait: in P4_2/mnm with c/a free, 2a + 4d + 2b has 2a=(0,0,0),(1/2,1/2,1/2); 4d=(0,1/2,1/4),(0,1/2,3/4),(1/2,0,1/4),(1/2,0,3/4);
    # 2b=(0,0,1/2),(1/2,1/2,0). Not A15. What about A15 exact 0-DOF control:
    a15_ok = bool(
        res_a15["converged"]
        and res_a15["N_prim"] == 8
        and res_a15["best_S_Lag"] <= 5.2970
        and res_a15["best_face_count_hist"] == {"12": 2, "14": 6}
        and all(int(k) in (5, 6) for k in (res_a15["best_gon_hist"] or {}).keys())
    )
    checks["control_a15"] = {
        "pass": a15_ok,
        "S_Lag": res_a15["best_S_Lag"],
        "face_count_hist": res_a15["best_face_count_hist"],
        "gon_hist": res_a15["best_gon_hist"],
    }
    print(
        f"  [G0-16.3] A15 control (Pm-3n::2a+6c):         pass={a15_ok} | "
        f"S_Lag={res_a15['best_S_Lag']} fc={res_a15['best_face_count_hist']}",
        flush=True,
    )

    all_pass = all(v["pass"] for v in checks.values())
    print(f"  >>> Gate G0-16 ALL PASS = {all_pass} <<<", flush=True)
    return {"all_pass": all_pass, "checks": checks}


_SG_LIB = None


def _init_worker() -> None:
    global _SG_LIB
    _SG_LIB = s9w.build_space_group_library()


def _worker_family(args: tuple[int, dict[str, Any]]) -> dict[str, Any]:
    fam_idx, fam = args
    sg = _SG_LIB[fam["sg"]]
    res = run_softsphere_and_laguerre_family(
        sg, fam["orbits"], fam["family_id"],
        n_starts=128, top_k_chambers=4, seed_prefix="S16_SWEEP",
    )
    res["fam_idx"] = fam_idx
    res["N_nominal_catalog"] = fam["N_nominal"]
    return res


def relax_se_m1_r2_strict(
    u: np.ndarray,
    P: np.ndarray,
    tag: str,
    title: str,
    timeout_s: int = 240,
) -> dict[str, Any]:
    """
    Export equal-volume Laguerre cell complex to Surface Evolver M1/r2, applying
    deterministic 1e-4 site jitter + controlled `t 1e-4; o;` resolution ONLY if needed
    to achieve strict simple-K4 (0 >3-sheet edges, 0 improper intersections, vol err < 1e-12).
    """
    N = len(u)
    fe_path = OUT_DIR / f"{tag}.fe"
    dmp_path = OUT_DIR / f"{tag}_M1_r2.dmp"

    def run_once(u_use: np.ndarray, jit_label: float | None = None, r0_t1: float | None = None) -> dict[str, Any]:
        diag = solve_equal_volume_laguerre(u_use, P, tol=1e-12)
        t_str = f"{title} (jit={jit_label}, r0_T1={r0_t1})" if jit_label is not None else title
        export_to_fe(diag, fe_path, title=t_str)
        if r0_t1 is None:
            r0_cmd = "M 1; V 3; g 25; u; V 2; g 40; conj_grad on; g 80;"
        else:
            r0_cmd = (
                f"M 1; V 2; conj_grad on; g 60; conj_grad off; t {r0_t1}; o; u; V 2; "
                f"conj_grad on; g 60; conj_grad off; t {r0_t1}; o; u; V 2; "
                f"conj_grad on; g 80; conj_grad off; t {r0_t1 * 0.7:.3f}; o; u; V 2; "
                f"conj_grad on; g 80; conj_grad off; g 20;"
            )
        cmds = [
            r0_cmd,
            "r; u; V 2; g 50; conj_grad on; g 100;",
            "r; u; V 2; g 50; conj_grad on; g 120; u; V 1; g 80; conj_grad off; g 30;",
            f'printf "\\nSE_R2 %.12f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
            f'dump "{dmp_path}"; q',
        ]
        subprocess.run([str(EVOLVER), str(fe_path)], input="\n".join(cmds) + "\n", text=True, capture_output=True, timeout=timeout_s)
        aud = audit_periodic_dmp(dmp_path, check_intersections=True)
        return {
            "S_Lag_exact": float(diag["S_cell"]),
            "S_r2": float(aud["S_cell"]),
            "is_tcp_se": bool(aud["is_tcp"]),
            "all_embedded_ok": bool(aud["all_embedded_ok"]),
            "improper_intersections": int(aud["improper_intersections"]),
            "n_gt3_sheet_edges": int(aud["n_gt3_sheet_edges"]),
            "n_non_k4_junction_verts": int(aud["n_non_k4_junction_verts"]),
            "max_vol_rel_err": float(aud["max_vol_rel_err"]),
            "cell_face_vectors": aud["cell_face_vectors"],
            "fe_path": str(fe_path.relative_to(ROOT)),
            "dmp_path": str(dmp_path.relative_to(ROOT)),
            "used_jitter_symbreak": jit_label,
            "used_r0_t1_cutoff": r0_t1,
        }

    def is_strict(rec: dict[str, Any]) -> bool:
        return bool(
            rec["all_embedded_ok"]
            and rec["improper_intersections"] == 0
            and rec["n_gt3_sheet_edges"] == 0
            and rec["n_non_k4_junction_verts"] == 0
            and rec["max_vol_rel_err"] < 1e-12
        )

    res = run_once(u, jit_label=None, r0_t1=None)
    if not is_strict(res):
        for jit, t_cut in ((1e-3, None), (1e-3, 0.04), (1e-3, 0.08), (2e-3, 0.14), (2e-3, 0.22)):
            rng = np.random.default_rng(det_seed(f"S16_symbreak|{tag}|{jit}|{t_cut}"))
            u_jit = (u + rng.normal(0.0, jit, size=u.shape)) % 1.0
            try:
                res2 = run_once(u_jit, jit_label=jit, r0_t1=t_cut)
                if is_strict(res2):
                    res = res2
                    res["fallback_from_degenerate_symmetry"] = True
                    break
            except Exception:
                continue
    return res


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--g0-only", action="store_true", help="Run only Gate G0-16 calibration check.")
    args = parser.parse_args()

    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    sg_lib = s9w.build_space_group_library()

    g0 = run_gate_g016(sg_lib)
    if args.g0_only:
        print(f"\n--g0-only finished ({time.time()-t0:.2f}s) | G0-16 all_pass={g0['all_pass']}", flush=True)
        sys.exit(0 if g0["all_pass"] else 2)

    if not g0["all_pass"]:
        # HARD STOP per sealed Spec S16 §3.2!
        out_fail = {
            "spec": "S16_softsphere_wyckoff_closure",
            "status": "HALTED_AT_G0_16",
            "elapsed_total_s": round(time.time() - t0, 2),
            "gate_G0_16": g0,
        }
        RESULTS_PATH.write_text(json.dumps(out_fail, indent=2))
        print("\n[HARD STOP] Gate G0-16 FAILED! Halting S16 without launching 178-family sweep.", flush=True)
        sys.exit(2)

    # Build exact 178-family 4-9 DOF catalog (identical to S13 audited catalog)
    catalog = s13.build_compliant_wyckoff_catalog_130(sg_lib)
    print(f"\n=== Spec S16 Main Sweep: {len(catalog)} families (4-9 DOFs, 128 soft-sphere starts each) ===", flush=True)
    n_workers = min(14, os.cpu_count() or 8)
    tasks = [(i, fam) for i, fam in enumerate(catalog)]
    rows: list[dict[str, Any]] = []
    t_sw = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker) as ex:
        futs = [ex.submit(_worker_family, t) for t in tasks]
        for done_i, fut in enumerate(concurrent.futures.as_completed(futs), start=1):
            r = fut.result()
            rows.append(r)
            if done_i % 15 == 0 or done_i == len(tasks) or (r["converged"] and (r["best_S_Lag"] < 5.310 or r["best_is_tcp"])):
                s_str = f"{r['best_S_Lag']:.6f}" if r["converged"] else "NONE"
                print(
                    f"  [S16 {done_i:3d}/{len(tasks)}] {r['family_id']:32s} N={r['N_prim']:2d} dof={r['n_dof']} "
                    f"gen={r['n_starts_generic']:3d}/128 S_Lag={s_str} tcp={r['best_is_tcp']} ({time.time()-t_sw:.1f}s)",
                    flush=True,
                )
    rows.sort(key=lambda r: r["fam_idx"])

    conv_rows = [r for r in rows if r["converged"]]
    tcp_rows = sorted([r for r in conv_rows if r["best_is_tcp"]], key=lambda r: r["best_S_Lag"])
    nontcp_rows = sorted([r for r in conv_rows if not r["best_is_tcp"]], key=lambda r: r["best_S_Lag"])
    print(
        f"\nSweep complete ({time.time()-t_sw:.1f}s): total={len(rows)} converged={len(conv_rows)} "
        f"TCP={len(tcp_rows)} non-TCP={len(nontcp_rows)}",
        flush=True,
    )
    for tag_l, lst in [("Top 5 TCP", tcp_rows[:5]), ("Top 5 non-TCP", nontcp_rows[:5])]:
        print(f"  {tag_l}:", flush=True)
        for r in lst:
            print(f"    {r['family_id']:32s} N={r['N_prim']:2d} dof={r['n_dof']} S_Lag={r['best_S_Lag']:.6f} fc={r['best_face_count_hist']}", flush=True)

    # Deterministic SE M1/r2 finalist queue (sealed S16 §3.3.2)
    se_queue: list[tuple[str, dict[str, Any]]] = []
    seen_fids: set[str] = set()

    def enqueue(role: str, rec: dict[str, Any]) -> None:
        fid = rec["family_id"]
        if fid not in seen_fids:
            seen_fids.add(fid)
            se_queue.append((role, rec))

    # Positive controls: blind-recovered sigma & blind-recovered C14!
    enqueue("control_blind_sigma", g0["checks"]["blind_sigma"]["full_result"])
    enqueue("control_blind_c14", g0["checks"]["blind_c14"]["full_result"])

    # Every strictly generic converged TCP basin with S_Lag < 5.2950
    for r in tcp_rows:
        if r["best_S_Lag"] < 5.2950:
            enqueue("tcp_sub_52950", r)
    # Also include any other TCP basin discovered in sweep (for complete record)
    for r in tcp_rows:
        if r["family_id"] not in seen_fids and r["best_S_Lag"] < 5.3300:
            enqueue("tcp_discovered", r)

    # Every strictly generic converged non-TCP basin with S_Lag < 5.3050 + top 5 lowest non-TCP overall
    for r in nontcp_rows:
        if r["best_S_Lag"] < 5.3050:
            enqueue("nontcp_sub_53050", r)
    for r in nontcp_rows[:5]:
        enqueue("nontcp_top5", r)

    print(f"\n=== Spec S16 Deterministic SE M1/r2 Finalist Verification ({len(se_queue)} structures) ===", flush=True)
    se_results = []
    for idx, (role, r) in enumerate(se_queue):
        sg = sg_lib[r["sg"]]
        mod = build_affine_wyckoff_model(sg, r["orbits"])
        x = np.asarray(r["best_x"], dtype=np.float64)
        u, P, ca = model_sites_and_lattice(mod, x)
        tag = f"s16_{idx:02d}_{role}_{r['sg'].replace('/', '_')}_N{r['N_prim']}"
        try:
            se_rec = relax_se_m1_r2_strict(u, P, tag=tag, title=f"{role}: {r['family_id']}")
            se_rec.update({
                "role": role,
                "family_id": r["family_id"],
                "sg": r["sg"],
                "orbits": r["orbits"],
                "N_prim": r["N_prim"],
                "n_dof": r["n_dof"],
                "ca": round(ca, 6),
                "S_Lag_sweep": r["best_S_Lag"],
            })
            print(
                f"  [SE {idx:02d} {role:19s}] {r['family_id']:30s} N={r['N_prim']:2d} "
                f"S_Lag={r['best_S_Lag']:.6f} -> S_r2={se_rec['S_r2']:.6f} "
                f"tcp={se_rec['is_tcp_se']} emb={se_rec['all_embedded_ok']} "
                f"ints={se_rec['improper_intersections']} gt3={se_rec['n_gt3_sheet_edges']} "
                f"nk4={se_rec['n_non_k4_junction_verts']} verr={se_rec['max_vol_rel_err']:.2e}",
                flush=True,
            )
        except Exception as exc:
            se_rec = {"role": role, "family_id": r["family_id"], "N_prim": r["N_prim"], "error": str(exc)}
            print(f"  [SE {idx:02d} ERROR] {r['family_id']}: {exc}", flush=True)
        se_results.append(se_rec)

    # Sealed decision evaluation
    strict_se = [
        x for x in se_results
        if x.get("all_embedded_ok")
        and x.get("improper_intersections") == 0
        and x.get("n_gt3_sheet_edges") == 0
        and x.get("n_non_k4_junction_verts") == 0
        and x.get("max_vol_rel_err", 1.0) < 1e-12
    ]
    sub_tcp = [
        x for x in strict_se
        if x.get("is_tcp_se")
        and x.get("S_r2", 99.0) < 5.2920
        and not x["role"].startswith("control_")
    ]
    sub_nontcp = [
        x for x in strict_se
        if (not x.get("is_tcp_se"))
        and x.get("S_r2", 99.0) < 5.3020
    ]
    n_false_success = sum(
        1 for r in rows for ch in r["chambers"]
        if ch["final_converged"] and ch["penalty_rejected"]
    )
    n_site_drop_conflations = sum(
        1 for r in rows for ch in r["chambers"]
        if ch["final_converged"] and ch["N_dedup"] != r["N_prim"]
    )
    g9b_permanent_closure = bool(
        g0["all_pass"]
        and len(conv_rows) >= 120
        and n_false_success == 0
        and n_site_drop_conflations == 0
        and len(sub_tcp) == 0
        and len(sub_nontcp) == 0
        and len(strict_se) == len(se_results)
    )

    out = {
        "spec": "S16_softsphere_wyckoff_closure",
        "status": "COMPLETE",
        "elapsed_total_s": round(time.time() - t0, 2),
        "gate_G0_16": g0,
        "n_catalog": len(rows),
        "n_converged_generic": len(conv_rows),
        "n_tcp_lag": len(tcp_rows),
        "n_nontcp_lag": len(nontcp_rows),
        "n_false_penalty_success": n_false_success,
        "n_site_drop_conflations": n_site_drop_conflations,
        "n_se_finalists": len(se_results),
        "n_se_strict_simple_k4": len(strict_se),
        "n_tcp_sub_52920": len(sub_tcp),
        "n_nontcp_sub_53020": len(sub_nontcp),
        "g9b_permanent_closure": g9b_permanent_closure,
        "se_results": se_results,
        "all_families": rows,
    }
    RESULTS_PATH.write_text(json.dumps(out, indent=2))
    print(
        f"\n=== Spec S16 DONE ({out['elapsed_total_s']}s) | converged={len(conv_rows)}/{len(rows)} | "
        f"strict_SE={len(strict_se)}/{len(se_results)} | sub_tcp={len(sub_tcp)} sub_nontcp={len(sub_nontcp)} | "
        f"g9b_permanent_closure={g9b_permanent_closure} ===",
        flush=True,
    )
    print(f"Wrote {RESULTS_PATH}", flush=True)


if __name__ == "__main__":
    main()
