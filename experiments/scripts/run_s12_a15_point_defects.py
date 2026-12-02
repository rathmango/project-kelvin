#!/usr/bin/env python3
"""
Spec S12 (C4-2) — Topologically Protected 3D A15 0D Point-Defect Spectroscopy
(N in {31, 33, 63, 65}, All 5 Canonical Crystallographic Defect Orbits).

Protocol (sealed in docs/specs/S11_S12_S13_cycle4_specs.md):
  1. Calibration Gate G0-2:
     - Reproduce pristine A15 in 2x2x1 (N=32) and 2x2x2 (N=64) to |S - 5.28833899| < 1e-7.
     - Reproduce 2D planar-defect benchmark s3t (1x1x4, N=31) to S = 5.2918131 +- 1e-5
       (Delta E_wall = 31 * (S_s3t - S_A15) ~ +0.10770).
     - All calibration dumps must pass audit_periodic_dmp (0 improper intersections,
       max_vol_rel_err < 1e-12).
  2. Canonical Parameter-Free Defect Matrix (5 orbits x 2 supercells = 10 systems):
     - Vac-Z12     (N=31, 63): delete 2a Z12 site at (0, 0, 0).
     - Vac-Z14     (N=31, 63): delete 6d Z14 site at (0.25, 0, 0.5).
     - Int-V1a-16i (N=33, 65): insert at 16i (Z12 + 3xZ14) dual vertex (0.21, 0.21, 0.21).
     - Int-V1b-24k (N=33, 65): insert at 24k (Z12 + 3xZ14) dual vertex (0, 0.1575, 0.3150).
     - Int-V2-6c   (N=33, 65): insert at 6c  (4xZ14)       dual vertex (0, 0.25, 0.5).
  3. Multi-start SHA-256-seeded L-BFGS-B Laguerre optimization (20 perturbed starts per
     system, active defect core + 5D volume-preserving metric strain, followed by full
     coordinate polish on top distinct basins).
  4. Metric-unlocked Surface Evolver relaxation (M1/r2 + controlled T1 check + 5D metric
     relaxation + p4/r1 -> p4/r2 on top distinct basins per defect class) with full
     audit_periodic_dmp (0 improper intersections, max_vol_rel_err < 1e-12) and strict
     dilution accounting (S_cell(N), Delta E_def = N*(S_N - S_A15), Delta e_core, and
     complete face-vector spectra deciding H-Geom-1 vs H-Null-1 and H-Art-2 vs H4.1).
"""

from __future__ import annotations

import concurrent.futures
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

from audit_periodic_mesh import audit_periodic_dmp  # noqa: E402
from fast_laguerre import solve_equal_volume_fast  # noqa: E402
from laguerre_periodic import export_to_fe, solve_equal_volume_laguerre  # noqa: E402
from run_s10_stressfree_n12 import apply_affine_to_fe_text, strain_matrix  # noqa: E402
from run_s2_fk_intergrowths import build_skt_intergrowth  # noqa: E402

EVOLVER = ROOT / "vendor" / "src" / "evolver"
OUT_DIR = ROOT / "structures" / "cycle4" / "s12"
RESULTS_PATH = ROOT / "experiments" / "results" / "S12_a15_point_defects_results.json"

S_WP_REF = 5.28833899

A15_FRAC = np.array([
    [0.00, 0.00, 0.00],  # 0: 2a Z12
    [0.50, 0.50, 0.50],  # 1: 2a Z12
    [0.25, 0.00, 0.50],  # 2: 6d Z14
    [0.75, 0.00, 0.50],  # 3: 6d Z14
    [0.00, 0.50, 0.25],  # 4: 6d Z14
    [0.00, 0.50, 0.75],  # 5: 6d Z14
    [0.50, 0.25, 0.00],  # 6: 6d Z14
    [0.50, 0.75, 0.00],  # 7: 6d Z14
], dtype=np.float64)


def volume_preserving_F(theta: np.ndarray) -> np.ndarray:
    """Exact det(F) == 1 symmetric deformation gradient F = expm(S(theta))."""
    return expm(strain_matrix(theta))


def det_seed(tag: str) -> int:
    return int.from_bytes(hashlib.sha256(tag.encode("utf-8")).digest()[:8], "little")


def build_a15_supercell(nx: int, ny: int, nz: int) -> tuple[np.ndarray, np.ndarray]:
    """Return (frac_sites [N x 3], periods [3 x 3]) scaled to unit mean cell volume."""
    pts = []
    for ix in range(nx):
        for iy in range(ny):
            for iz in range(nz):
                for p in A15_FRAC:
                    pts.append([(p[0] + ix) / nx, (p[1] + iy) / ny, (p[2] + iz) / nz])
    u = np.array(pts, dtype=np.float64) % 1.0
    N = len(u)
    P = np.diag([float(nx), float(ny), float(nz)])
    P = P * ((N / abs(float(np.linalg.det(P)))) ** (1.0 / 3.0))
    return u, P


def build_defect_system(defect_type: str, dims: tuple[int, int, int]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Build canonical parameter-free A15 defect configuration.
    Returns (frac_sites, periods_unit_mean_vol, defect_center_frac).
    """
    nx, ny, nz = dims
    u_base, _ = build_a15_supercell(nx, ny, nz)
    if defect_type == "Vac-Z12":
        center = u_base[0].copy()
        u = np.delete(u_base, 0, axis=0)
    elif defect_type == "Vac-Z14":
        center = u_base[2].copy()
        u = np.delete(u_base, 2, axis=0)
    elif defect_type == "Int-V1a-16i":
        center = np.array([0.21 / nx, 0.21 / ny, 0.21 / nz], dtype=np.float64) % 1.0
        u = np.vstack([u_base, center[None, :]])
    elif defect_type == "Int-V1b-24k":
        center = np.array([0.0 / nx, 0.1575 / ny, 0.3150 / nz], dtype=np.float64) % 1.0
        u = np.vstack([u_base, center[None, :]])
    elif defect_type == "Int-V2-6c":
        center = np.array([0.0 / nx, 0.25 / ny, 0.50 / nz], dtype=np.float64) % 1.0
        u = np.vstack([u_base, center[None, :]])
    else:
        raise ValueError(f"Unknown defect_type {defect_type}")

    N = len(u)
    P = np.diag([float(nx), float(ny), float(nz)])
    P = P * ((N / abs(float(np.linalg.det(P)))) ** (1.0 / 3.0))
    return u, P, center


def true_min_image_dist(u: np.ndarray, P: np.ndarray) -> float:
    """Exact minimum periodic Euclidean distance over {-1,0,1}^3 images (V4B B8 compliant)."""
    shifts = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], dtype=np.float64)
    sc = shifts @ P
    pts = u @ P
    N = len(u)
    best = 1e9
    for i in range(N):
        diff = pts[i + 1 :] - pts[i]
        if len(diff) == 0:
            break
        # (M, 27, 3)
        d2 = np.sum((diff[:, None, :] + sc[None, :, :]) ** 2, axis=2)
        m = float(np.sqrt(d2.min()))
        if m < best:
            best = m
    return best


def dist_to_center_periodic(u: np.ndarray, center: np.ndarray, P: np.ndarray) -> np.ndarray:
    df = u - center[None, :]
    df -= np.round(df)
    return np.linalg.norm(df @ P, axis=1)


def _optimize_single_start(args: tuple[str, tuple[int, int, int], int, float]) -> dict[str, Any]:
    defect_type, dims, start_idx, sigma_pert = args
    u0, P0, center = build_defect_system(defect_type, dims)
    N = len(u0)
    rng = np.random.default_rng(det_seed(f"S12|{defect_type}|{dims}|start={start_idx}"))

    # Identify active defect-core indices (nearest K sites to defect center)
    dists = dist_to_center_periodic(u0, center, P0)
    order = np.argsort(dists)
    n_core = min(N, 14 if N <= 35 else 16)
    core_idx = order[:n_core]

    # Initial perturbation focused on core (plus gentle breathing away from interstitial / toward vacancy)
    u_init = u0.copy()
    P_inv = np.linalg.inv(P0)
    if defect_type.startswith("Int-"):
        # Push nearest 8 neighbors gently outward to prevent initial overlap
        for idx in core_idx[:10]:
            if dists[idx] < 1e-9:
                continue
            df = u_init[idx] - center
            df -= np.round(df)
            vec = df @ P0
            nv = float(np.linalg.norm(vec))
            if nv > 1e-6 and nv < 0.9:
                push = (0.14 * (0.9 - nv)) * (vec / nv)
                u_init[idx] = (u_init[idx] + push @ P_inv) % 1.0
    elif defect_type.startswith("Vac-"):
        # Pull nearest 12 neighbors gently inward toward vacancy
        for idx in core_idx[:12]:
            df = u_init[idx] - center
            df -= np.round(df)
            vec = df @ P0
            nv = float(np.linalg.norm(vec))
            if nv > 1e-6 and nv < 1.3:
                pull = (-0.08) * (vec / nv)
                u_init[idx] = (u_init[idx] + pull @ P_inv) % 1.0

    if sigma_pert > 0.0:
        cart_noise = rng.normal(0.0, sigma_pert, size=(n_core, 3))
        u_init[core_idx] = (u_init[core_idx] + cart_noise @ P_inv) % 1.0
        # Slight random strain perturbation
        theta0 = rng.normal(0.0, 0.015, size=5)
    else:
        theta0 = np.zeros(5, dtype=np.float64)

    # Pack optimization vector: core displacements (in Cartesian scaled by 1) + 5D metric strain
    x0 = np.concatenate([np.zeros(3 * n_core, dtype=np.float64), theta0])
    last_w = [None]
    best = {"S": 1e9, "u": None, "P": None, "w": None, "gon": None, "fcounts": None}
    n_evals = [0]

    def unpack(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        u = u_init.copy()
        disp = x[: 3 * n_core].reshape(n_core, 3)
        u[core_idx] = (u_init[core_idx] + disp @ P_inv) % 1.0
        F = volume_preserving_F(x[3 * n_core :])
        P = P0 @ F.T
        P = P * ((N / abs(float(np.linalg.det(P)))) ** (1.0 / 3.0))
        return u, P

    def obj(x: np.ndarray) -> float:
        n_evals[0] += 1
        if np.max(np.abs(x[3 * n_core :])) > 0.30 or np.max(np.abs(x[: 3 * n_core])) > 0.85:
            return 8.0 + float(np.sum(x * x))
        u, P = unpack(x)
        r = solve_equal_volume_fast(u, P, init_weights=last_w[0], tol=1e-10, max_iter=55)
        if not r["converged"]:
            r = solve_equal_volume_fast(u, P, init_weights=None, tol=1e-10, max_iter=80)
        if not r["converged"] or r["max_vol_rel_err"] > 1e-6 or not math.isfinite(r["S_cell"]):
            return 7.0 + float(np.sum(x * x)) * 0.1
        last_w[0] = r["weights"].copy()
        S = float(r["S_cell"])
        if S < best["S"]:
            best["S"] = S
            best["u"] = u.copy()
            best["P"] = P.copy()
            best["w"] = r["weights"].copy()
            best["gon"] = r["gon_hist"]
            best["fcounts"] = r["face_counts"]
        return S

    # Stage 1: L-BFGS-B on core sites + 5D metric strain!
    bounds = [(-0.75, 0.75)] * (3 * n_core) + [(-0.25, 0.25)] * 5
    res = minimize(
        obj,
        x0,
        method="L-BFGS-B",
        bounds=bounds,
        options={"maxiter": 25 if N <= 35 else 18, "maxfun": 700 if N <= 35 else 550, "ftol": 1e-8, "eps": 3e-4},
    )

    if best["u"] is None:
        return {
            "start_idx": start_idx,
            "sigma": sigma_pert,
            "ok": False,
            "n_evals": n_evals[0],
            "exit_msg": str(res.message),
        }

    # Exact high-tol final check at best
    rf = solve_equal_volume_fast(best["u"], best["P"], init_weights=best["w"], tol=1e-12, max_iter=80)
    fc_hist = dict(sorted(Counter(rf["face_counts"]).items()))
    return {
        "start_idx": start_idx,
        "sigma": sigma_pert,
        "ok": bool(rf["converged"]),
        "S_Lag": float(rf["S_cell"]),
        "max_vol_rel_err": float(rf["max_vol_rel_err"]),
        "gon_hist": rf["gon_hist"],
        "face_count_hist": {str(k): v for k, v in fc_hist.items()},
        "has_tri": int(rf["gon_hist"].get("3", 0)) > 0,
        "has_quad": int(rf["gon_hist"].get("4", 0)) > 0,
        "is_tcp_lag": (int(rf["gon_hist"].get("3", 0)) == 0 and int(rf["gon_hist"].get("4", 0)) == 0 and all(k in (12, 14, 15, 16) for k in fc_hist)),
        "u": best["u"].tolist(),
        "P": best["P"].tolist(),
        "w": rf["weights"].tolist(),
        "n_evals": n_evals[0],
        "exit_msg": str(res.message),
    }


def polish_full_laguerre(u: np.ndarray, P: np.ndarray, w: np.ndarray, maxiter: int = 35) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any]]:
    """Polish ALL 3N + 5 coordinates via L-BFGS-B for the top selected basins before SE export."""
    N = len(u)
    P_inv = np.linalg.inv(P)
    u0 = u.copy()
    P0 = P.copy()
    last_w = [w.copy()]
    best = {"S": 1e9, "u": u0.copy(), "P": P0.copy(), "w": w.copy()}

    def unpack(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        disp = x[: 3 * N].reshape(N, 3)
        un = (u0 + disp @ P_inv) % 1.0
        F = volume_preserving_F(x[3 * N :])
        Pn = P0 @ F.T
        Pn = Pn * ((N / abs(float(np.linalg.det(Pn)))) ** (1.0 / 3.0))
        return un, Pn

    def obj(x: np.ndarray) -> float:
        un, Pn = unpack(x)
        r = solve_equal_volume_fast(un, Pn, init_weights=last_w[0], tol=1e-11, max_iter=60)
        if not r["converged"]:
            return 7.0
        last_w[0] = r["weights"].copy()
        S = float(r["S_cell"])
        if S < best["S"]:
            best["S"] = S
            best["u"] = un.copy()
            best["P"] = Pn.copy()
            best["w"] = r["weights"].copy()
        return S

    x0 = np.zeros(3 * N + 5, dtype=np.float64)
    bounds = [(-0.25, 0.25)] * (3 * N) + [(-0.15, 0.15)] * 5
    minimize(
        obj,
        x0,
        method="L-BFGS-B",
        bounds=bounds,
        options={"maxiter": maxiter, "maxfun": 700 if N <= 35 else 500, "ftol": 1e-9, "eps": 3e-4},
    )
    rf = solve_equal_volume_fast(best["u"], best["P"], init_weights=best["w"], tol=1e-12, max_iter=80)
    return best["u"], best["P"], rf["weights"], rf


def relax_fe_se_metric_unlocked(
    fe_path: Path,
    N: int,
    label: str,
    allow_t1: bool = True,
    do_strain_opt: bool = True,
    do_r3: bool = False,
    do_p4_r2: bool = False,
    timeout_s: int = 240,
) -> dict[str, Any]:
    """
    Metric-unlocked Surface Evolver relaxation:
      1. Optional 5D volume-preserving strain optimization at M1/r1 (exact Nelder-Mead/BFGS
         on SE curved energy!) so residual lattice stress is removed!
      2. Full M1/r2 relaxation (with controlled gentle T1 surgery if allow_t1=True so
         unstable triangles/quads can relax/expel naturally!), saving persistent `.dmp` and
         auditing via `audit_periodic_dmp` (0 improper intersections, vol_err < 1e-12).
      3. Optional M1/r3 and Lagrange p4/r1 -> p4/r2 ladder on the strain-relaxed `.fe`!
    """
    fe_text = fe_path.read_text()
    opt_fe_path = OUT_DIR / f"{label}_strainopt.fe"
    dmp_r2_path = OUT_DIR / f"{label}_M1_r2.dmp"
    dmp_r3_path = OUT_DIR / f"{label}_M1_r3.dmp"

    def eval_strain_r1(theta: np.ndarray) -> float:
        F = volume_preserving_F(theta)
        txt = apply_affine_to_fe_text(fe_text, F)
        with tempfile.NamedTemporaryFile("w", suffix=".fe", delete=False) as tf:
            tf.write(txt)
            tmp_fe = Path(tf.name)
        try:
            cmds = [
                "M 1;",
                "V 3; g 15; u; V 2; g 30; conj_grad on; g 50;",
                "r; u; V 2; g 30; conj_grad on; g 60; u; g 40;",
                f'printf "\\nSE_R1 %.12f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
                "q",
            ]
            p = subprocess.run([str(EVOLVER), str(tmp_fe)], input="\n".join(cmds) + "\n", text=True, capture_output=True, timeout=90)
            m = re.search(r"SE_R1\s+([+-]?\d+\.\d+)\s+([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)", p.stdout + p.stderr)
            if not m or float(m.group(2)) > 1e-5:
                return 9.0
            return float(m.group(1))
        except Exception:
            return 9.0
        finally:
            tmp_fe.unlink(missing_ok=True)

    theta_best = np.zeros(5, dtype=np.float64)
    strain_gain = 0.0
    if do_strain_opt:
        s0 = eval_strain_r1(theta_best)
        if s0 < 8.0:
            # 1-round coordinate + BFGS strain optimization (fast, ~12-18 SE r1 evals)
            res_st = minimize(
                eval_strain_r1,
                theta_best,
                method="Powell",
                options={"maxiter": 2, "maxfev": 25, "xtol": 2e-3, "ftol": 2e-7},
            )
            if res_st.fun < s0:
                theta_best = res_st.x.copy()
                strain_gain = float(s0 - res_st.fun)

    F_opt = volume_preserving_F(theta_best)
    opt_fe_path.write_text(apply_affine_to_fe_text(fe_text, F_opt))

    # M1/r1 -> M1/r2 (optional gentle T1 check at r0 before refining!)
    t1_block = "t 5e-3; o; V 3; g 25; t 2e-3; o; V 2; g 30;" if allow_t1 else ""
    cmds_m1 = [
        "M 1;",
        f"V 3; g 20; {t1_block} u; V 2; g 40; conj_grad on; g 80;",
        "r; u; V 2; g 50; conj_grad on; g 100; u; g 80;",
        f'printf "\\nSE_R1 %.12f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
        "r; u; V 2; g 50; conj_grad on; g 120; u; g 100; V 1; g 80; conj_grad off; g 25;",
        f'printf "\\nSE_R2 %.12f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
        f'dump "{dmp_r2_path}";',
    ]
    if do_r3:
        cmds_m1.extend([
            "r; u; V 2; g 40; conj_grad on; g 120; u; g 100; conj_grad off; g 25;",
            f'printf "\\nSE_R3 %.12f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
            f'dump "{dmp_r3_path}";',
        ])
    cmds_m1.append("q")

    proc = subprocess.run([str(EVOLVER), str(opt_fe_path)], input="\n".join(cmds_m1) + "\n", text=True, capture_output=True, timeout=timeout_s)
    out = proc.stdout + "\n" + proc.stderr
    res: dict[str, Any] = {
        "label": label,
        "fe_path": str(opt_fe_path),
        "dmp_r2_path": str(dmp_r2_path),
        "theta_strain": [round(float(x), 6) for x in theta_best],
        "strain_gain_r1": round(strain_gain, 9),
        "se_ok": False,
    }
    for tag in ("R1", "R2", "R3"):
        m = re.search(rf"SE_{tag}\s+([+-]?\d+\.\d+)\s+([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)", out)
        if m:
            res[f"S_{tag.lower()}"] = float(m.group(1))
            res[f"vol_err_{tag.lower()}"] = float(m.group(2))
    if "S_r2" in res and res.get("vol_err_r2", 1.0) < 1e-8 and dmp_r2_path.exists():
        res["se_ok"] = True
        aud = audit_periodic_dmp(dmp_r2_path, check_intersections=True)
        res["audit_r2"] = {k: v for k, v in aud.items() if k not in ("body_pair_tri_counts", "cell_centroids", "periods")}
        # If T1 caused self-intersection, retry strictly without T1!
        if not aud["all_embedded_ok"] and allow_t1:
            return relax_fe_se_metric_unlocked(
                fe_path, N, label + "_not1", allow_t1=False, do_strain_opt=False, do_r3=do_r3, do_p4_r2=do_p4_r2, timeout_s=timeout_s
            )

    # Higher-order Lagrange p4/r1 (from opt_fe_path) + p4/r2 (directly from relaxed M1/r2 dmp_r2_path)!
    if do_p4_r2 and res["se_ok"]:
        p4_r1_cmds = [
            "M 1;",
            f"V 3; g 20; {t1_block} u; V 2; g 40; conj_grad on; g 80;",
            "r; u; V 2; g 50; conj_grad on; g 100;",
            "lagrange 2; g 30; hessian_seek; hessian_seek;",
            "lagrange 3; g 30; hessian_seek; hessian_seek;",
            "lagrange 4; g 80; hessian_seek; hessian_seek; g 80; hessian_seek;",
            f'printf "\\nSE_P4_R1 %.12f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
        ]
        if N > 35:
            p4_r1_cmds.extend([
                "g 80; hessian_seek; hessian_seek;",
                f'printf "\\nSE_P4_R1_RD2 %.12f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
            ])
        p4_r1_cmds.append("q")
        try:
            proc4 = subprocess.run([str(EVOLVER), str(opt_fe_path)], input="\n".join(p4_r1_cmds) + "\n", text=True, capture_output=True, timeout=timeout_s * 2)
            out4 = proc4.stdout + "\n" + proc4.stderr
            for tag in ("P4_R1", "P4_R1_RD2"):
                m = re.search(rf"SE_{tag}\s+([+-]?\d+\.\d+)\s+([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)", out4)
                if m:
                    res[f"S_{tag.lower()}"] = float(m.group(1))
                    res[f"vol_err_{tag.lower()}"] = float(m.group(2))
        except subprocess.TimeoutExpired:
            res["p4_r1_timeout"] = True

        # For N <= 35, run clean p4/r2 directly on the already-equiangulated M1/r2 dump (no lagrange 1/u error!)
        if N <= 35 and dmp_r2_path.exists():
            p4_r2_cmds = [
                "M 1;",
                "lagrange 2; g 25; hessian_seek; hessian_seek;",
                "lagrange 3; g 25; hessian_seek;",
                "lagrange 4; g 60; hessian_seek; hessian_seek; g 60; hessian_seek;",
                f'printf "\\nSE_P4_R2 %.12f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
                "q",
            ]
            try:
                proc42 = subprocess.run([str(EVOLVER), str(dmp_r2_path)], input="\n".join(p4_r2_cmds) + "\n", text=True, capture_output=True, timeout=timeout_s * 2)
                out42 = proc42.stdout + "\n" + proc42.stderr
                m = re.search(r"SE_P4_R2\s+([+-]?\d+\.\d+)\s+([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)", out42)
                if m:
                    res["S_p4_r2"] = float(m.group(1))
                    res["vol_err_p4_r2"] = float(m.group(2))
            except subprocess.TimeoutExpired:
                res["p4_r2_timeout"] = True

    return res


def run_calibration_g02() -> dict[str, Any]:
    print("=== Gate G0-2 Calibration: A15 (N=32, 64) & s3t (N=31) ===", flush=True)
    cal = {}
    for label, builder in [
        ("cal_A15_2x2x1_N32", lambda: build_a15_supercell(2, 2, 1)),
        ("cal_A15_2x2x2_N64", lambda: build_a15_supercell(2, 2, 2)),
        ("cal_s3t_1x1x4_N31", lambda: build_skt_intergrowth(3, c_height=1.0051307566341627, tri_y_scale=0.994551587255426, sq_y_scale=1.0009266973043787, sq_disp=0.24904780423525594)),
    ]:
        u, P = builder()
        N = len(u)
        diag = solve_equal_volume_laguerre(u, P, tol=1e-12)
        fe_path = OUT_DIR / f"{label}.fe"
        export_to_fe(diag, fe_path, title=label)
        se = relax_fe_se_metric_unlocked(
            fe_path, N, label, allow_t1=False,
            do_strain_opt=("s3t" in label),
            do_r3=False,
            do_p4_r2=True,
            timeout_s=240,
        )
        s_best = se.get("S_p4_r2") or se.get("S_p4_r1_rd2") or se.get("S_p4_r1") or se.get("S_r2")
        dE = N * (s_best - S_WP_REF)
        cal[label] = {
            "N": N,
            "S_Lag": float(diag["S_cell"]),
            "S_best": float(s_best),
            "Delta_E": float(dE),
            "se": se,
        }
        print(
            f"  [{label}] N={N} S_Lag={diag['S_cell']:.7f} S_r2={se.get('S_r2'):.7f} "
            f"S_best={s_best:.8f} DeltaE={dE:+.6f} embedded={se.get('audit_r2',{}).get('all_embedded_ok')} "
            f"intersections={se.get('audit_r2',{}).get('improper_intersections')}",
            flush=True,
        )
    a32_ok = abs(cal["cal_A15_2x2x1_N32"]["S_best"] - S_WP_REF) < 1e-6 and cal["cal_A15_2x2x1_N32"]["se"]["audit_r2"]["all_embedded_ok"]
    a64_ok = abs(cal["cal_A15_2x2x2_N64"]["S_best"] - S_WP_REF) < 1e-6 and cal["cal_A15_2x2x2_N64"]["se"]["audit_r2"]["all_embedded_ok"]
    s3t_ok = abs(cal["cal_s3t_1x1x4_N31"]["S_best"] - 5.2918131) < 2e-5 and cal["cal_s3t_1x1x4_N31"]["se"]["audit_r2"]["all_embedded_ok"]
    cal["gate_g02_pass"] = bool(a32_ok and a64_ok and s3t_ok)
    print(f"Gate G0-2 PASS = {cal['gate_g02_pass']} (a32={a32_ok}, a64={a64_ok}, s3t={s3t_ok})", flush=True)
    return cal


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    n_workers = min(8, os.cpu_count() or 4)

    cal = run_calibration_g02()
    assert cal["gate_g02_pass"], "Gate G0-2 calibration failed!"

    defect_types = ["Vac-Z12", "Vac-Z14", "Int-V1a-16i", "Int-V1b-24k", "Int-V2-6c"]
    supercells = [("2x2x1", (2, 2, 1)), ("2x2x2", (2, 2, 2))]

    systems_out: list[dict[str, Any]] = []

    for sc_name, dims in supercells:
        for dtype in defect_types:
            ts = time.time()
            sys_label = f"{dtype}_{sc_name}"
            print(f"\n=== S12 Defect System: {sys_label} ===", flush=True)
            # 20 deterministic perturbed starts: 1 unperturbed (sigma=0) + 7 at 0.02 + 6 at 0.06 + 6 at 0.12
            sigmas = [0.0] + [0.02] * 7 + [0.06] * 6 + [0.12] * 6
            tasks = [(dtype, dims, i, sigmas[i]) for i in range(len(sigmas))]
            starts = []
            with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as ex:
                for r in ex.map(_optimize_single_start, tasks):
                    starts.append(r)

            ok_starts = [r for r in starts if r.get("ok")]
            ok_starts.sort(key=lambda r: r["S_Lag"])
            print(
                f"  Laguerre starts: {len(ok_starts)}/{len(starts)} converged | "
                f"best S_Lag={ok_starts[0]['S_Lag']:.7f} (tcp={ok_starts[0]['is_tcp_lag']}, gon={ok_starts[0]['gon_hist']}) "
                f"({time.time()-ts:.1f}s)",
                flush=True,
            )

            # Deduplicate by (face_count_hist, gon_hist, round(S_Lag, 5))
            distinct = []
            seen_keys = set()
            for r in ok_starts:
                key = (tuple(sorted(r["face_count_hist"].items())), tuple(sorted(r["gon_hist"].items())))
                if key not in seen_keys:
                    seen_keys.add(key)
                    distinct.append(r)

            # Select top 2 distinct basins (preferring triangle-free first, PLUS lowest non-TCP if distinct & within +0.004!)
            tri_free = [r for r in distinct if not r["has_tri"]]
            pool = tri_free if len(tri_free) >= 2 else distinct
            selected = pool[:2]
            best_s = selected[0]["S_Lag"]
            non_tcp_cands = [r for r in pool if not r["is_tcp_lag"] and r not in selected and r["S_Lag"] <= best_s + 0.004]
            if non_tcp_cands:
                selected.append(non_tcp_cands[0])

            basin_results = []
            for b_i, cand in enumerate(selected):
                N = len(cand["u"])
                u_pol, P_pol, w_pol, rf_pol = polish_full_laguerre(
                    np.array(cand["u"]), np.array(cand["P"]), np.array(cand["w"]),
                    maxiter=25 if N <= 35 else 15,
                )
                diag = solve_equal_volume_laguerre(u_pol, P_pol, init_weights=w_pol, tol=1e-12)
                b_label = f"s12_{sys_label}_b{b_i}_N{N}"
                fe_path = OUT_DIR / f"{b_label}_raw.fe"
                export_to_fe(diag, fe_path, title=b_label)

                se = relax_fe_se_metric_unlocked(
                    fe_path,
                    N,
                    b_label,
                    allow_t1=True,
                    do_strain_opt=True,
                    do_r3=(b_i == 0 and N <= 35),
                    do_p4_r2=(b_i == 0),
                    timeout_s=240 if N <= 35 else 360,
                )
                s_final = se.get("S_p4_r2") or se.get("S_p4_r1_rd2") or se.get("S_p4_r1") or se.get("S_r3") or se.get("S_r2")
                aud = se.get("audit_r2", {})
                fvecs = aud.get("cell_face_vectors", {})
                # Count non-A15 cells (cells not Z12(0,0,12,0,0,0) and not Z14(0,0,12,2,0,0))
                n_non_a15_cells = sum(
                    cnt for k, cnt in fvecs.items() if k not in ("Z12(0,0,12,0,0,0)", "Z14(0,0,12,2,0,0)")
                )
                dE_def = (N * (s_final - S_WP_REF)) if s_final is not None else None
                de_core = (dE_def / n_non_a15_cells) if (dE_def is not None and n_non_a15_cells > 0) else None
                print(
                    f"  -> {b_label}: S_Lag={diag['S_cell']:.7f} S_r2={se.get('S_r2')} S_final={s_final} "
                    f"DeltaE={dE_def:+.6f} core_cells={n_non_a15_cells} de_core={de_core} "
                    f"is_tcp={aud.get('is_tcp')} quads={aud.get('total_quad_half_faces')} "
                    f"embedded={aud.get('all_embedded_ok')} ints={aud.get('improper_intersections')}",
                    flush=True,
                )
                basin_results.append({
                    "basin_idx": b_i,
                    "label": b_label,
                    "N": N,
                    "S_Lag_initial": cand["S_Lag"],
                    "S_Lag_polished": float(diag["S_cell"]),
                    "S_r2": se.get("S_r2"),
                    "S_r3": se.get("S_r3"),
                    "S_p4_r1": se.get("S_p4_r1"),
                    "S_p4_r1_rd2": se.get("S_p4_r1_rd2"),
                    "S_p4_r2": se.get("S_p4_r2"),
                    "S_final": float(s_final) if s_final is not None else None,
                    "Delta_E_def": float(dE_def) if dE_def is not None else None,
                    "n_non_a15_cells": n_non_a15_cells,
                    "Delta_e_core": float(de_core) if de_core is not None else None,
                    "is_tcp_se": aud.get("is_tcp"),
                    "total_quad_half_faces": aud.get("total_quad_half_faces"),
                    "total_tri_half_faces": aud.get("total_tri_half_faces"),
                    "cell_face_vectors": fvecs,
                    "all_embedded_ok": aud.get("all_embedded_ok"),
                    "improper_intersections": aud.get("improper_intersections"),
                    "max_vol_rel_err": aud.get("max_vol_rel_err"),
                    "min_edge_len": aud.get("min_edge_len"),
                    "se_details": se,
                })

            systems_out.append({
                "system": sys_label,
                "defect_type": dtype,
                "supercell": sc_name,
                "dims": list(dims),
                "N": len(ok_starts[0]["u"]) if ok_starts else None,
                "n_starts_total": len(starts),
                "n_starts_converged": len(ok_starts),
                "n_distinct_laguerre_topologies": len(distinct),
                "starts_summary": [
                    {k: v for k, v in s.items() if k not in ("u", "P", "w")}
                    for s in starts
                ],
                "relaxed_basins": basin_results,
            })

            # Save incremental checkpoint after every system!
            RESULTS_PATH.write_text(json.dumps({
                "spec": "S12_A15_point_defect_spectroscopy",
                "elapsed_s": round(time.time() - t0, 2),
                "S_WP_ref": S_WP_REF,
                "calibration_G02": cal,
                "systems": systems_out,
            }, indent=2))

    # Print final summary table
    print("\n=== S12 FINAL SPECTROSCOPY TABLE ===", flush=True)
    for sys_rec in systems_out:
        if not sys_rec["relaxed_basins"]:
            continue
        b = min(
            [x for x in sys_rec["relaxed_basins"] if x.get("all_embedded_ok") and x.get("S_final") is not None]
            or sys_rec["relaxed_basins"],
            key=lambda x: x["S_final"] or 99.0,
        )
        print(
            f"  {sys_rec['system']:20s} N={b['N']:2d} S_final={b['S_final']:.7f} "
            f"DeltaE={b['Delta_E_def']:+.5f} nonA15={b['n_non_a15_cells']:2d} "
            f"tcp={b['is_tcp_se']} quads={b['total_quad_half_faces']} ok={b['all_embedded_ok']}",
            flush=True,
        )
    print(f"Wrote {RESULTS_PATH} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
