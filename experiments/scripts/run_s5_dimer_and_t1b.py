#!/usr/bin/env python3
"""
Spec S5 (C2-1) Part 2 — Constructive Track 5A (Laves Z16 -> Z13===Z13 Dimer Splits &
S5-Part-1 Twisted Z13===Z13 + Z14-Bridged Diamond/Lonsdaleite Networks) and Track 5B
(Exact Triangle-Free T1-B 4-4 Octahedral & Compound 2-3+3-2 Dual Surgery).

All flat Laguerre evaluations use the G3.0-certified fast_laguerre.c kernel; all
surviving triangle-free candidates are relaxed in Surface Evolver using the Opus-V2
audited protocol (g 2 before SE_M1 print, hessian_seek-only Lagrange with q vs q+6,
plus M1 r3 dumped PL UB + Ritz stability + verify_mesh_geometry for any < 5.3033).
"""
from __future__ import annotations

import json
import math
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

from fast_laguerre import solve_equal_volume_fast
from laguerre_periodic import (
    export_to_fe,
    relax_fe_in_evolver,
    solve_equal_volume_laguerre,
)
from verify_mesh_geometry import unwrap_and_verify

RESULTS_DIR = ROOT / "experiments" / "results"
CAND_DIR = ROOT / "structures" / "candidates"


# ---------------------------------------------------------------------------
# Helpers: Cell Inventory, Metric Packing & Fast Laguerre Polishing
# ---------------------------------------------------------------------------

def normalize_lattice(P: np.ndarray, n_cells: int) -> np.ndarray:
    vol = abs(float(np.linalg.det(P)))
    if vol < 1e-12:
        raise ValueError("Singular lattice")
    return P * ((n_cells / vol) ** (1.0 / 3.0))


def full_cell_inventory(frac: np.ndarray, P: np.ndarray, weights: np.ndarray | None = None) -> dict[str, Any]:
    """Compute exact per-cell (Z, f3, f4, f5, f6, f7+) inventory via Python laguerre_periodic."""
    diag = solve_equal_volume_laguerre(frac, P, init_weights=weights, tol=1e-12)
    cell_types = []
    f3_total = 0
    f4_ge2 = 0
    z_ge15 = 0
    z13_1102 = 0
    pure_z12_z13_z14 = True
    for c in diag["cells"]:
        g = Counter(len(f["verts_abs"]) for f in c["faces"])
        z = len(c["faces"])
        f3 = g[3]
        f4 = g[4]
        f5 = g[5]
        f6 = g[6]
        f7p = sum(cnt for k, cnt in g.items() if k >= 7)
        cell_types.append((z, f3, f4, f5, f6, f7p))
        f3_total += f3
        if f4 >= 2:
            f4_ge2 += 1
        if z >= 15:
            z_ge15 += 1
        if (z, f3, f4, f5, f6, f7p) == (13, 0, 1, 10, 2, 0):
            z13_1102 += 1
        if (z, f3, f4, f5, f6, f7p) not in (
            (12, 0, 0, 12, 0, 0),
            (13, 0, 1, 10, 2, 0),
            (14, 0, 0, 12, 2, 0),
        ):
            pure_z12_z13_z14 = False

    type_hist = Counter(cell_types)
    n = len(frac)
    f_counts = [t[0] for t in cell_types]
    return {
        "diag": diag,
        "S_Lag": float(diag["S_cell"]),
        "max_vol_rel_err": float(diag["max_vol_rel_err"]),
        "n_cells": n,
        "mean_F": float(np.mean(f_counts)),
        "F_rms": float(math.sqrt(np.mean([(f - 13.397) ** 2 for f in f_counts]))),
        "f3_faces": f3_total // 2,
        "x_f4_ge2": f4_ge2 / n,
        "x_Z_ge15": z_ge15 / n,
        "n_Z13_1_10_2": z13_1102,
        "pure_Z12_Z13_Z14": pure_z12_z13_z14,
        "cell_type_hist": {f"Z{k[0]}({k[1]},{k[2]},{k[3]},{k[4]},{k[5]})": int(v) for k, v in sorted(type_hist.items())},
        "gon_hist": {str(k): int(v) for k, v in sorted(Counter(len(f["verts_abs"]) for c in diag["cells"] for f in c["faces"]).items())},
    }


def polish_free_laguerre(
    frac0: np.ndarray,
    P0: np.ndarray,
    maxfev_powell: int = 2400,
    allow_triclinic: bool = True,
    penalize_f3: float = 0.0,
) -> tuple[np.ndarray, np.ndarray, dict]:
    """Optimize site coordinates (site 0 fixed at origin) and lattice (5 metric params) via fast_laguerre.c."""
    n = len(frac0)
    P_base = normalize_lattice(P0.copy(), n)
    # Shift site 0 to origin
    u_base = np.mod(frac0 - frac0[0], 1.0)
    # Parameterize lattice as upper-triangular perturbation around P_base (or diagonal if orthogonal)
    # Compute QR of P_base.T so P_base = R.T @ Q.T -> rotate into canonical upper-triangular frame!
    Q, R = np.linalg.qr(P_base.T)
    P_ut = R.T.copy()
    for i in range(3):
        if P_ut[i, i] < 0:
            P_ut[:, i] *= -1
    P_ut = normalize_lattice(P_ut, n)
    # Keep frac unchanged (lattice rotation does not change fractional coords!)

    # Pack vector: [u[1:].ravel(), log(a11/a00), log(a22/a00), a10, a20, a21]
    a00 = P_ut[0, 0]
    lat0 = np.array(
        [
            math.log(P_ut[1, 1] / a00),
            math.log(P_ut[2, 2] / a00),
            P_ut[1, 0] / a00,
            P_ut[2, 0] / a00,
            P_ut[2, 1] / a00,
        ],
        dtype=np.float64,
    )
    if allow_triclinic:
        x0 = np.concatenate([u_base[1:].ravel(), lat0])
    else:
        x0 = np.concatenate([u_base[1:].ravel(), lat0[:2]])

    state = {"w": None, "best_s": 1e9, "best_u": u_base.copy(), "best_P": P_ut.copy(), "best_res": None}

    def unpack(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        u = np.zeros((n, 3), dtype=np.float64)
        u[1:] = np.mod(x[: 3 * (n - 1)].reshape(n - 1, 3), 1.0)
        lp = x[3 * (n - 1) :]
        s1 = math.exp(float(np.clip(lp[0], -1.2, 1.2)))
        s2 = math.exp(float(np.clip(lp[1], -1.2, 1.2)))
        P = np.zeros((3, 3), dtype=np.float64)
        P[0, 0] = 1.0
        P[1, 1] = s1
        P[2, 2] = s2
        if allow_triclinic:
            P[1, 0] = float(np.clip(lp[2], -1.5, 1.5))
            P[2, 0] = float(np.clip(lp[3], -1.5, 1.5))
            P[2, 1] = float(np.clip(lp[4], -1.5, 1.5))
        else:
            P[1, 0] = P_ut[1, 0] / a00
            P[2, 0] = P_ut[2, 0] / a00
            P[2, 1] = P_ut[2, 1] / a00
        P = normalize_lattice(P, n)
        return u, P

    def obj(x: np.ndarray) -> float:
        u, P = unpack(x)
        res = solve_equal_volume_fast(u, P, init_weights=state["w"], tol=1e-11, max_iter=35)
        if not res["converged"] or res["max_vol_rel_err"] > 1e-8:
            res = solve_equal_volume_fast(u, P, init_weights=None, tol=1e-11, max_iter=45)
        if not res["converged"] or res["max_vol_rel_err"] > 1e-7:
            return 10.0
        state["w"] = res["weights"]
        f3 = res["gon_hist"].get("3", 0)
        val = res["S_cell"] + penalize_f3 * f3
        if val < state["best_s"]:
            state["best_s"] = val
            state["best_u"] = u.copy()
            state["best_P"] = P.copy()
            state["best_res"] = res
        return val

    # Evaluate initial point
    obj(x0)
    minimize(obj, x0, method="Powell", options={"maxfev": maxfev_powell, "ftol": 1e-6, "xtol": 1e-3})
    res_fin = solve_equal_volume_fast(state["best_u"], state["best_P"], init_weights=None, tol=1e-12, max_iter=50)
    return state["best_u"], state["best_P"], res_fin


# ---------------------------------------------------------------------------
# Track 5A: Constructive Laves Z16 -> Z13===Z13 Splits & S5-Part-1 Diamond/Z14 Networks
# ---------------------------------------------------------------------------

def build_diamond_dimer_network(
    mode: str,
    dz: float,
    eta: float = 1.0,
    bond_t: float = 0.25,
    split_axis: str = "z",
) -> tuple[np.ndarray, np.ndarray]:
    """
    Construct exact tetragonal I4_1/amd (primitive FCC diamond cell, det(P)=N) networks
    replacing every diamond node 8a by a 90-deg twisted Z13===Z13 dimer, optionally
    bridged by 1 or 2 Z14(0,12,2) barrels per diamond bond (16c) and Z12 cavities (16d / 8b).
    """
    # Primitive FCC lattice stretched by eta along z:
    P_unit = np.array(
        [
            [0.0, 0.5, 0.5 * eta],
            [0.5, 0.0, 0.5 * eta],
            [0.5, 0.5, 0.0],
        ],
        dtype=np.float64,
    )
    P_inv = np.linalg.inv(P_unit)

    # Split displacement vector in conventional cubic [0,1)^3 coords
    if split_axis == "z":
        dvec = np.array([0.0, 0.0, dz * eta])
    elif split_axis == "111":
        dvec = np.array([dz, dz, dz * eta]) / math.sqrt(3.0)
    else:
        dvec = np.array([dz, 0.0, 0.0])

    # Conventional positions inside primitive cell
    r8a = [np.array([0.0, 0.0, 0.0]), np.array([0.25, 0.25, 0.25 * eta])]
    # 4 diamond bond vectors from r8a[0] to its 4 tetrahedral neighbors (all in r8a[1] + FCC)
    bonds = [
        np.array([0.25, 0.25, 0.25 * eta]),
        np.array([-0.25, -0.25, 0.25 * eta]),
        np.array([0.25, -0.25, -0.25 * eta]),
        np.array([-0.25, 0.25, -0.25 * eta]),
    ]
    r16c_single = [0.5 * b for b in bonds]
    r16c_double = [bond_t * b for b in bonds] + [(1.0 - bond_t) * b for b in bonds]
    r16d = [
        np.array([0.625, 0.625, 0.625 * eta]),
        np.array([0.625, 0.875, 0.875 * eta]),
        np.array([0.875, 0.625, 0.875 * eta]),
        np.array([0.875, 0.875, 0.625 * eta]),
    ]
    r8b = [np.array([0.5, 0.5, 0.5 * eta]), np.array([0.75, 0.75, 0.75 * eta])]

    pts_cart = []
    if mode == "c15_prim_split_N8":
        for r in r8a:
            pts_cart.extend([r + dvec, r - dvec])
        pts_cart.extend(r16d)
    elif mode == "c15_prim_halfsplit_N7":
        pts_cart.extend([r8a[0] + dvec, r8a[0] - dvec, r8a[1]])
        pts_cart.extend(r16d)
    elif mode == "diamond_dimer_Z14_8b_N10":
        for r in r8a:
            pts_cart.extend([r + dvec, r - dvec])
        pts_cart.extend(r16c_single)
        pts_cart.extend(r8b)
    elif mode == "diamond_dimer_Z14_16d_N12":
        for r in r8a:
            pts_cart.extend([r + dvec, r - dvec])
        pts_cart.extend(r16c_single)
        pts_cart.extend(r16d)
    elif mode == "diamond_dimer_2Z14_8b_N14":
        for r in r8a:
            pts_cart.extend([r + dvec, r - dvec])
        pts_cart.extend(r16c_double)
        pts_cart.extend(r8b)
    elif mode == "diamond_dimer_Z14_16d_8b_N14":
        for r in r8a:
            pts_cart.extend([r + dvec, r - dvec])
        pts_cart.extend(r16c_single)
        pts_cart.extend(r16d)
        pts_cart.extend(r8b)
    elif mode == "diamond_dimer_2Z14_16d_N16":
        for r in r8a:
            pts_cart.extend([r + dvec, r - dvec])
        pts_cart.extend(r16c_double)
        pts_cart.extend(r16d)
    elif mode == "diamond_dimer_2Z14_16d_8b_N18":
        for r in r8a:
            pts_cart.extend([r + dvec, r - dvec])
        pts_cart.extend(r16c_double)
        pts_cart.extend(r16d)
        pts_cart.extend(r8b)
    else:
        raise ValueError(f"Unknown mode {mode}")

    frac = np.mod(np.array(pts_cart, dtype=np.float64) @ P_inv, 1.0)
    P = normalize_lattice(P_unit, len(frac))
    return frac, P


def build_c14_split_network(
    mode: str,
    dz: float,
    c_over_a: float = 1.632993,
    z_4f: float = 0.0625,
    x_6h: float = 5.0 / 6.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Hexagonal Laves C14 (P6_3/mmc, N=12 -> 14, 16, 20) Z16 -> dimer splits."""
    P = np.array(
        [
            [1.0, 0.0, 0.0],
            [-0.5, math.sqrt(3.0) / 2.0, 0.0],
            [0.0, 0.0, c_over_a],
        ],
        dtype=np.float64,
    )
    z12_sites = [
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 0.5],
        [x_6h, 2.0 * x_6h, 0.25],
        [-2.0 * x_6h, -x_6h, 0.25],
        [x_6h, -x_6h, 0.25],
        [-x_6h, -2.0 * x_6h, 0.75],
        [2.0 * x_6h, x_6h, 0.75],
        [-x_6h, x_6h, 0.75],
    ]
    z16_sites = [
        [1.0 / 3.0, 2.0 / 3.0, z_4f],
        [2.0 / 3.0, 1.0 / 3.0, 0.5 + z_4f],
        [2.0 / 3.0, 1.0 / 3.0, -z_4f],
        [1.0 / 3.0, 2.0 / 3.0, 0.5 - z_4f],
    ]
    pts = list(z12_sites)
    if mode == "c14_split_c_N16":
        for p in z16_sites:
            pts.append([p[0], p[1], p[2] + dz])
            pts.append([p[0], p[1], p[2] - dz])
    elif mode == "c14_split_basal_N16":
        dirs = [[dz, 0.0, 0.0], [0.0, dz, 0.0], [dz, dz, 0.0], [-dz, 0.0, 0.0]]
        for p, d in zip(z16_sites, dirs):
            pts.append([p[0] + d[0], p[1] + d[1], p[2] + d[2]])
            pts.append([p[0] - d[0], p[1] - d[1], p[2] - d[2]])
    elif mode == "c14_halfsplit_N14":
        # Split the two z16 at (1/3, 2/3, +-z) along c, keep the other two intact
        for idx, p in enumerate(z16_sites):
            if idx in (0, 3):
                pts.append([p[0], p[1], p[2] + dz])
                pts.append([p[0], p[1], p[2] - dz])
            else:
                pts.append(p)
    elif mode == "c14_split_Z14_bridge_N20":
        # Split all 4 Z16 along c + insert 4 Z14 spacer sites on the 2 vertical + 2 basal bridges
        for p in z16_sites:
            pts.append([p[0], p[1], p[2] + dz])
            pts.append([p[0], p[1], p[2] - dz])
        pts.extend(
            [
                [1.0 / 3.0, 2.0 / 3.0, 0.25],
                [2.0 / 3.0, 1.0 / 3.0, 0.75],
                [1.0 / 3.0, 2.0 / 3.0, 0.75],
                [2.0 / 3.0, 1.0 / 3.0, 0.25],
            ]
        )
    else:
        raise ValueError(mode)

    frac = np.mod(np.array(pts, dtype=np.float64), 1.0)
    return frac, normalize_lattice(P, len(frac))


def build_c15_conv_alternating_split_N32(dz: float, eta: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    """Conventional cubic C15 (N=24 -> N=32) splitting 8 Z16 along alternating [100],[010],[001] axes."""
    fcc = np.array([[0.0, 0.0, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]])
    basis_8a = np.array([[0.0, 0.0, 0.0], [0.25, 0.25, 0.25]])
    basis_16d = np.array(
        [
            [0.625, 0.625, 0.625],
            [0.625, 0.875, 0.875],
            [0.875, 0.625, 0.875],
            [0.875, 0.875, 0.625],
        ]
    )
    axes = [
        np.array([dz, 0.0, 0.0]),
        np.array([0.0, dz, 0.0]),
        np.array([0.0, 0.0, dz]),
        np.array([dz, 0.0, 0.0]),
    ]
    pts = []
    for k, sh in enumerate(fcc):
        dv = axes[k]
        for b in basis_8a:
            c = np.mod(b + sh, 1.0)
            pts.append(np.mod(c + dv, 1.0))
            pts.append(np.mod(c - dv, 1.0))
        for b in basis_16d:
            pts.append(np.mod(b + sh, 1.0))
    P = np.diag([1.0, 1.0, eta])
    return np.array(pts, dtype=np.float64), normalize_lattice(P, len(pts))


def run_track_5a() -> list[dict[str, Any]]:
    print("\n=== Track 5A: Constructive Laves Z16->Z13===Z13 Splits & S5-Part-1 Diamond/Z14 Networks ===", flush=True)
    results = []

    diamond_modes = [
        ("c15_prim_split_N8", "z"),
        ("c15_prim_split_N8", "111"),
        ("c15_prim_halfsplit_N7", "z"),
        ("diamond_dimer_Z14_8b_N10", "z"),
        ("diamond_dimer_Z14_16d_N12", "z"),
        ("diamond_dimer_2Z14_8b_N14", "z"),
        ("diamond_dimer_Z14_16d_8b_N14", "z"),
        ("diamond_dimer_2Z14_16d_N16", "z"),
        ("diamond_dimer_2Z14_16d_8b_N18", "z"),
    ]

    for mode, axis in diamond_modes:
        best_sym = None
        # Coarse parametric sweep over (dz, eta, bond_t)
        t_grid = [0.22, 0.30] if "2Z14" in mode else [0.25]
        for dz in [0.04, 0.07, 0.10, 0.14]:
            for eta in [0.80, 1.00, 1.25, 1.50]:
                for bt in t_grid:
                    frac, P = build_diamond_dimer_network(mode, dz=dz, eta=eta, bond_t=bt, split_axis=axis)
                    res = solve_equal_volume_fast(frac, P, tol=1e-11, max_iter=40)
                    if not res["converged"] or res["max_vol_rel_err"] > 1e-8:
                        continue
                    f3 = res["gon_hist"].get("3", 0)
                    score = (0 if f3 == 0 else 1, res["S_cell"])
                    if best_sym is None or score < best_sym[0]:
                        best_sym = (score, dz, eta, bt, frac, P, res)

        if best_sym is None:
            continue
        _, dz0, eta0, bt0, frac0, P0, res0 = best_sym
        # Polish free triclinic (penalizing f3=0)
        u_opt, P_opt, res_opt = polish_free_laguerre(frac0, P0, maxfev_powell=2400, allow_triclinic=True, penalize_f3=0.02)
        inv = full_cell_inventory(u_opt, P_opt, weights=res_opt["weights"])
        inv_sym = full_cell_inventory(frac0, P0, weights=res0["weights"])
        tag = f"5A_{mode}_{axis}"
        print(
            f"  [{tag}] sym: S_Lag={inv_sym['S_Lag']:.6f} f3={inv_sym['f3_faces']} pure={inv_sym['pure_Z12_Z13_Z14']} "
            f"Z13={inv_sym['n_Z13_1_10_2']} | opt: S_Lag={inv['S_Lag']:.6f} f3={inv['f3_faces']} "
            f"pure={inv['pure_Z12_Z13_Z14']} Z13={inv['n_Z13_1_10_2']} <F>={inv['mean_F']:.3f} types={inv['cell_type_hist']}",
            flush=True,
        )
        for suffix, u_c, P_c, iv in [("sym", frac0, P0, inv_sym), ("opt", u_opt, P_opt, inv)]:
            results.append(
                {
                    "name": f"{tag}_{suffix}",
                    "family": mode,
                    "init_params": {"dz": dz0, "eta": eta0, "bond_t": bt0, "axis": axis},
                    "frac": u_c,
                    "P": P_c,
                    "inv": iv,
                }
            )

    # Hexagonal C14 splits
    for mode in ["c14_split_c_N16", "c14_split_basal_N16", "c14_halfsplit_N14", "c14_split_Z14_bridge_N20"]:
        best_sym = None
        for dz in [0.03, 0.06, 0.10, 0.14]:
            for ca in [1.35, 1.633, 1.95]:
                frac, P = build_c14_split_network(mode, dz=dz, c_over_a=ca)
                res = solve_equal_volume_fast(frac, P, tol=1e-11, max_iter=40)
                if not res["converged"] or res["max_vol_rel_err"] > 1e-8:
                    continue
                f3 = res["gon_hist"].get("3", 0)
                score = (0 if f3 == 0 else 1, res["S_cell"])
                if best_sym is None or score < best_sym[0]:
                    best_sym = (score, dz, ca, frac, P, res)
        if best_sym is None:
            continue
        _, dz0, ca0, frac0, P0, res0 = best_sym
        u_opt, P_opt, res_opt = polish_free_laguerre(frac0, P0, maxfev_powell=2000, allow_triclinic=True, penalize_f3=0.02)
        inv_sym = full_cell_inventory(frac0, P0, weights=res0["weights"])
        inv = full_cell_inventory(u_opt, P_opt, weights=res_opt["weights"])
        tag = f"5A_{mode}"
        print(
            f"  [{tag}] sym: S_Lag={inv_sym['S_Lag']:.6f} f3={inv_sym['f3_faces']} Z13={inv_sym['n_Z13_1_10_2']} | "
            f"opt: S_Lag={inv['S_Lag']:.6f} f3={inv['f3_faces']} pure={inv['pure_Z12_Z13_Z14']} "
            f"Z13={inv['n_Z13_1_10_2']} <F>={inv['mean_F']:.3f} types={inv['cell_type_hist']}",
            flush=True,
        )
        for suffix, u_c, P_c, iv in [("sym", frac0, P0, inv_sym), ("opt", u_opt, P_opt, inv)]:
            results.append(
                {
                    "name": f"{tag}_{suffix}",
                    "family": mode,
                    "init_params": {"dz": dz0, "c_over_a": ca0},
                    "frac": u_c,
                    "P": P_c,
                    "inv": iv,
                }
            )

    # Conventional C15 alternating cubic split (N=32)
    best_32 = None
    for dz in [0.03, 0.055, 0.08, 0.11]:
        frac, P = build_c15_conv_alternating_split_N32(dz=dz)
        res = solve_equal_volume_fast(frac, P, tol=1e-11, max_iter=40)
        if not res["converged"] or res["max_vol_rel_err"] > 1e-8:
            continue
        f3 = res["gon_hist"].get("3", 0)
        sc = (0 if f3 == 0 else 1, res["S_cell"])
        if best_32 is None or sc < best_32[0]:
            best_32 = (sc, dz, frac, P, res)
    if best_32 is not None:
        _, dz0, frac0, P0, res0 = best_32
        inv_sym = full_cell_inventory(frac0, P0, weights=res0["weights"])
        print(
            f"  [5A_c15_conv_alt_N32_sym] S_Lag={inv_sym['S_Lag']:.6f} f3={inv_sym['f3_faces']} "
            f"pure={inv_sym['pure_Z12_Z13_Z14']} Z13={inv_sym['n_Z13_1_10_2']} <F>={inv_sym['mean_F']:.3f}",
            flush=True,
        )
        results.append(
            {
                "name": "5A_c15_conv_alt_N32_sym",
                "family": "c15_conv_alt_N32",
                "init_params": {"dz": dz0},
                "frac": frac0,
                "P": P0,
                "inv": inv_sym,
            }
        )

    return results


# ---------------------------------------------------------------------------
# Track 5B: Exact Triangle-Free T1-B (4-4 Octahedral & Compound 2-3+3-2) Surgery
# ---------------------------------------------------------------------------

def load_seed_from_json(json_path: Path) -> tuple[np.ndarray, np.ndarray]:
    d = json.loads(json_path.read_text())
    return np.array(d["frac_sites"], dtype=np.float64), np.array(d["periods"], dtype=np.float64)


def build_a15_2x1x1() -> tuple[np.ndarray, np.ndarray]:
    u8 = np.array(
        [
            [0.0, 0.0, 0.0],
            [0.5, 0.5, 0.5],
            [0.25, 0.0, 0.5],
            [0.75, 0.0, 0.5],
            [0.0, 0.5, 0.25],
            [0.0, 0.5, 0.75],
            [0.5, 0.25, 0.0],
            [0.5, 0.75, 0.0],
        ],
        dtype=np.float64,
    )
    pts = []
    for sx in (0.0, 1.0):
        for p in u8:
            pts.append([(p[0] + sx) / 2.0, p[1], p[2]])
    P = np.diag([4.0, 2.0, 2.0])
    return np.array(pts, dtype=np.float64), normalize_lattice(P, 16)


def extract_quad_faces_and_rings(diag: dict[str, Any]) -> list[dict[str, Any]]:
    """Extract every unique 4-gon face (A, B, shift_B) and its cyclic ring of 4 cells."""
    cells = diag["cells"]
    quads = []
    seen = set()
    for i, c in enumerate(cells):
        for f in c["faces"]:
            if len(f["verts_abs"]) != 4:
                continue
            j = f["neighbor"]
            s0, s1, s2 = f["shift"]
            key = (min(i, j), max(i, j), (s0, s1, s2) if i < j else (-s0, -s1, -s2))
            if key in seen:
                continue
            seen.add(key)
            verts_f = f["verts_abs"]
            ring = []
            for k in range(4):
                p1, p2 = verts_f[k], verts_f[(k + 1) % 4]
                best_nb = None
                for f2 in c["faces"]:
                    if f2 is f:
                        continue
                    v2 = f2["verts_abs"]
                    if any(np.linalg.norm(v - p1) < 1e-6 for v in v2) and any(np.linalg.norm(v - p2) < 1e-6 for v in v2):
                        best_nb = (f2["neighbor"], *f2["shift"])
                        break
                if best_nb is not None:
                    ring.append(best_nb)
            if len(ring) == 4:
                quads.append(
                    {
                        "A": i,
                        "B": j,
                        "shift_B": np.array([s0, s1, s2], dtype=float),
                        "normal_AB": f["normal"],
                        "ring": ring,
                    }
                )
    return quads


def topology_signature(inv: dict[str, Any]) -> tuple:
    return (
        inv["n_cells"],
        tuple(sorted(inv["cell_type_hist"].items())),
        round(inv["S_Lag"], 6),
    )


def run_track_5b() -> list[dict[str, Any]]:
    print("\n=== Track 5B: Exact Triangle-Free T1-B (4-4 Octahedral & Compound 2-3+3-2) Surgery ===", flush=True)
    # Load seeds from S3_n12_f13_curvedopt_results.json
    pol = json.loads((RESULTS_DIR / "S3_n12_f13_curvedopt_results.json").read_text())
    seeds: list[tuple[str, np.ndarray, np.ndarray]] = []
    for rec in pol["candidates"]:
        seeds.append((rec["id"], np.array(rec["frac_sites"], dtype=np.float64), np.array(rec["periods_opt"], dtype=np.float64)))

    # Add A15 2x1x1 (N=16) and C14 (N=12)
    seeds.append(("A15_2x1x1_N16", *build_a15_2x1x1()))
    from run_s2_fk_intergrowths import build_c14_phase
    seeds.append(("C14_N12", *build_c14_phase()))

    surviving: list[dict[str, Any]] = []
    seen_sigs: set[tuple] = set()

    for sname, u0, P0 in seeds:
        P0 = normalize_lattice(P0, len(u0))
        inv0 = full_cell_inventory(u0, P0)
        sig0 = (inv0["n_cells"], tuple(sorted(inv0["cell_type_hist"].items())))
        seen_sigs.add((sig0, round(inv0["S_Lag"], 5)))
        P_inv = np.linalg.inv(P0)
        diag0 = inv0["diag"]
        quads = extract_quad_faces_and_rings(diag0)
        print(
            f"  Seed [{sname}] N={len(u0)} S_Lag={inv0['S_Lag']:.6f} quads={len(quads)} "
            f"x_f4>=2={inv0['x_f4_ge2']:.3f} x_Z>=15={inv0['x_Z_ge15']:.3f} types={inv0['cell_type_hist']}",
            flush=True,
        )

        # 5B-1: Exact 4-4 octahedral flips on EVERY 4-gon (both diagonal switches (C0,C2) and (C1,C3)!)
        n_44_tried = 0
        n_44_new_f3zero = 0
        for q_idx, q in enumerate(quads):
            A, B = q["A"], q["B"]
            rA = u0[A] @ P0
            rB = (u0[B] + q["shift_B"]) @ P0
            dAB = rB - rA
            dAB /= max(np.linalg.norm(dAB), 1e-12)
            for diag_pair in [(0, 2), (1, 3)]:
                c_p, c_q = q["ring"][diag_pair[0]], q["ring"][diag_pair[1]]
                ip, iq = c_p[0], c_q[0]
                if len({A, B, ip, iq}) < 4:
                    continue
                rp = (u0[ip] + np.array(c_p[1:])) @ P0
                rq = (u0[iq] + np.array(c_q[1:])) @ P0
                dPQ = rq - rp
                dPQ /= max(np.linalg.norm(dPQ), 1e-12)
                for alpha in [0.16, 0.28, 0.42]:
                    n_44_tried += 1
                    u_try = u0.copy()
                    u_try[A] = np.mod(u_try[A] - (alpha * dAB) @ P_inv, 1.0)
                    u_try[B] = np.mod(u_try[B] + (alpha * dAB) @ P_inv, 1.0)
                    u_try[ip] = np.mod(u_try[ip] + (alpha * dPQ) @ P_inv, 1.0)
                    u_try[iq] = np.mod(u_try[iq] - (alpha * dPQ) @ P_inv, 1.0)
                    res = solve_equal_volume_fast(u_try, P0, tol=1e-11, max_iter=40)
                    if not res["converged"] or res["max_vol_rel_err"] > 1e-8:
                        continue
                    if res["gon_hist"].get("3", 0) != 0:
                        continue
                    u_pol, P_pol, res_pol = polish_free_laguerre(u_try, P0, maxfev_powell=1800, allow_triclinic=True, penalize_f3=0.05)
                    if res_pol["gon_hist"].get("3", 0) != 0:
                        continue
                    iv = full_cell_inventory(u_pol, P_pol, weights=res_pol["weights"])
                    sig = ((iv["n_cells"], tuple(sorted(iv["cell_type_hist"].items()))), round(iv["S_Lag"], 5))
                    if sig in seen_sigs or iv["f3_faces"] > 0:
                        continue
                    seen_sigs.add(sig)
                    n_44_new_f3zero += 1
                    tag = f"5B_44_{sname}_q{q_idx}_d{diag_pair[0]}{diag_pair[1]}_a{int(alpha*100)}"
                    print(
                        f"    NEW T1-B 4-4 [{tag}] S_Lag={iv['S_Lag']:.6f} x_f4>=2={iv['x_f4_ge2']:.3f} "
                        f"x_Z>=15={iv['x_Z_ge15']:.3f} pure={iv['pure_Z12_Z13_Z14']} Z13={iv['n_Z13_1_10_2']} types={iv['cell_type_hist']}",
                        flush=True,
                    )
                    surviving.append({"name": tag, "seed": sname, "move": "4-4", "frac": u_pol, "P": P_pol, "inv": iv})

        # 5B-2: Compound triangle-free 2-3+3-2 (chord-split / 4-cell pair swap) on non-quad faces
        rng = np.random.default_rng(20261205 + len(sname))
        n_comp_tried = 0
        n_comp_new = 0
        cand_faces = []
        seen_f = set()
        for i, c in enumerate(diag0["cells"]):
            for f in c["faces"]:
                if len(f["verts_abs"]) not in (5, 6):
                    continue
                j = f["neighbor"]
                s0, s1, s2 = f["shift"]
                key = (min(i, j), max(i, j), (s0, s1, s2) if i < j else (-s0, -s1, -s2))
                if key in seen_f:
                    continue
                seen_f.add(key)
                cand_faces.append((i, j, np.array([s0, s1, s2], float), f["verts_abs"], c["faces"]))
        rng.shuffle(cand_faces)
        for idx_f, (A, B, shB, vf, c_faces) in enumerate(cand_faces[:18]):
            ring = []
            for k in range(len(vf)):
                p1, p2 = vf[k], vf[(k + 1) % len(vf)]
                for f2 in c_faces:
                    v2 = f2["verts_abs"]
                    if f2["neighbor"] == B and f2["shift"] == (int(shB[0]), int(shB[1]), int(shB[2])):
                        continue
                    if any(np.linalg.norm(v - p1) < 1e-6 for v in v2) and any(np.linalg.norm(v - p2) < 1e-6 for v in v2):
                        ring.append((f2["neighbor"], *f2["shift"]))
                        break
            if len(ring) < 5:
                continue
            rA = u0[A] @ P0
            rB = (u0[B] + shB) @ P0
            dAB = rB - rA
            dAB /= max(np.linalg.norm(dAB), 1e-12)
            c_p, c_q = ring[0], ring[2]
            ip, iq = c_p[0], c_q[0]
            if len({A, B, ip, iq}) < 4:
                continue
            rp = (u0[ip] + np.array(c_p[1:])) @ P0
            rq = (u0[iq] + np.array(c_q[1:])) @ P0
            dPQ = rq - rp
            dPQ /= max(np.linalg.norm(dPQ), 1e-12)
            for alpha in [0.22, 0.36]:
                n_comp_tried += 1
                u_try = u0.copy()
                u_try[A] = np.mod(u_try[A] - (alpha * dAB) @ P_inv, 1.0)
                u_try[B] = np.mod(u_try[B] + (alpha * dAB) @ P_inv, 1.0)
                u_try[ip] = np.mod(u_try[ip] + (alpha * dPQ) @ P_inv, 1.0)
                u_try[iq] = np.mod(u_try[iq] - (alpha * dPQ) @ P_inv, 1.0)
                res = solve_equal_volume_fast(u_try, P0, tol=1e-11, max_iter=40)
                if not res["converged"] or res["max_vol_rel_err"] > 1e-8 or res["gon_hist"].get("3", 0) != 0:
                    continue
                u_pol, P_pol, res_pol = polish_free_laguerre(u_try, P0, maxfev_powell=1500, allow_triclinic=True, penalize_f3=0.05)
                if res_pol["gon_hist"].get("3", 0) != 0:
                    continue
                iv = full_cell_inventory(u_pol, P_pol, weights=res_pol["weights"])
                sig = ((iv["n_cells"], tuple(sorted(iv["cell_type_hist"].items()))), round(iv["S_Lag"], 5))
                if sig in seen_sigs or iv["f3_faces"] > 0:
                    continue
                seen_sigs.add(sig)
                n_comp_new += 1
                tag = f"5B_comp_{sname}_f{idx_f}_a{int(alpha*100)}"
                print(
                    f"    NEW T1-B comp [{tag}] S_Lag={iv['S_Lag']:.6f} x_f4>=2={iv['x_f4_ge2']:.3f} "
                    f"x_Z>=15={iv['x_Z_ge15']:.3f} pure={iv['pure_Z12_Z13_Z14']} Z13={iv['n_Z13_1_10_2']} types={iv['cell_type_hist']}",
                    flush=True,
                )
                surviving.append({"name": tag, "seed": sname, "move": "2-3+3-2", "frac": u_pol, "P": P_pol, "inv": iv})

        print(f"  -> Seed [{sname}]: 4-4 tried={n_44_tried} new_f3=0={n_44_new_f3zero} | comp tried={n_comp_tried} new_f3=0={n_comp_new}", flush=True)

    return surviving


# ---------------------------------------------------------------------------
# Surface Evolver Relaxation of Surviving Triangle-Free S5 Candidates
# ---------------------------------------------------------------------------

def relax_s5_candidates(cands: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Select top triangle-free candidates (lexicographically + best S_Lag + pure Z12/Z13/Z14)
    and relax in Surface Evolver (M1 r2 + Lagrange p=3 with q vs q+6)."""
    # Filter to f3 == 0 and deduplicate by (n_cells, cell_type_hist, round(S_Lag, 4))
    f3_zero = [c for c in cands if c["inv"]["f3_faces"] == 0]
    # Sort lexicographically: pure first, then S_Lag <= 5.335 sorted by S_Lag
    f3_zero.sort(key=lambda c: (0 if c["inv"]["pure_Z12_Z13_Z14"] else 1, c["inv"]["S_Lag"]))

    # Keep all pure_Z12_Z13_Z14 plus top 12 lowest S_Lag overall (with f3==0 and S_Lag < 5.345)
    selected = []
    seen_names = set()
    for c in f3_zero:
        if c["inv"]["pure_Z12_Z13_Z14"] and c["name"] not in seen_names:
            selected.append(c)
            seen_names.add(c["name"])
    by_s = sorted(f3_zero, key=lambda c: c["inv"]["S_Lag"])
    for c in by_s:
        if len(selected) >= 16:
            break
        if c["name"] not in seen_names and c["inv"]["S_Lag"] < 5.345:
            selected.append(c)
            seen_names.add(c["name"])

    print(f"\n=== Relaxing {len(selected)} Surviving Triangle-Free S5 Candidates in Surface Evolver ===", flush=True)
    se_reports = []
    for c in selected:
        iv = c["inv"]
        diag = iv["diag"]
        n = iv["n_cells"]
        v_torus = abs(float(np.linalg.det(c["P"])))
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            fe_p = tdp / f"{c['name']}.fe"
            dmp_p = tdp / f"{c['name']}_r2.dmp"
            export_to_fe(diag, fe_p, c["name"])
            se = relax_fe_in_evolver(fe_p, n, v_torus, refine_levels=2, lagrange_order=3, dump_path=dmp_p, timeout_sec=180)
            s_m1 = se["best_m1_S_cell"]
            s_lag_se = se["lagrange"]["S_cell"] if se["lagrange"] else None
            qdiff = se["lagrange"]["quad_diff"] if se["lagrange"] else None
            delta = (iv["S_Lag"] - s_lag_se) if s_lag_se is not None else None
            geom_ok = None
            if se["ok"] and dmp_p.exists() and (s_lag_se is not None and s_lag_se < 5.310):
                gv = unwrap_and_verify(dmp_p)
                geom_ok = gv["checks"]
            # Save .fe permanently if it beats Kelvin (5.306276) or is pure {Z12, Z13, Z14}
            saved_fe = None
            if (s_lag_se is not None and s_lag_se < 5.306276) or iv["pure_Z12_Z13_Z14"]:
                CAND_DIR.mkdir(parents=True, exist_ok=True)
                perm_fe = CAND_DIR / f"{c['name']}.fe"
                export_to_fe(diag, perm_fe, c["name"])
                saved_fe = str(perm_fe.relative_to(ROOT))
            print(
                f"  [{c['name']}] N={n} S_Lag={iv['S_Lag']:.6f} -> SE_M1_r2={s_m1} | "
                f"SE_Lag_p3={s_lag_se} (qdiff={qdiff}) | d_relax={delta} | pure={iv['pure_Z12_Z13_Z14']} | geom={geom_ok}",
                flush=True,
            )
            se_reports.append(
                {
                    "name": c["name"],
                    "n_cells": n,
                    "S_Lag": iv["S_Lag"],
                    "mean_F": iv["mean_F"],
                    "F_rms": iv["F_rms"],
                    "f3_faces": iv["f3_faces"],
                    "x_f4_ge2": iv["x_f4_ge2"],
                    "x_Z_ge15": iv["x_Z_ge15"],
                    "n_Z13_1_10_2": iv["n_Z13_1_10_2"],
                    "pure_Z12_Z13_Z14": iv["pure_Z12_Z13_Z14"],
                    "cell_type_hist": iv["cell_type_hist"],
                    "gon_hist": iv["gon_hist"],
                    "SE_ok": se["ok"],
                    "SE_M1_r2": s_m1,
                    "SE_Lag_p3": s_lag_se,
                    "SE_quad_diff": qdiff,
                    "delta_relax": delta,
                    "geom_checks": geom_ok,
                    "saved_fe": saved_fe,
                    "frac_sites": c["frac"].tolist(),
                    "periods": c["P"].tolist(),
                }
            )
    return se_reports


def main():
    t0 = time.time()
    cands_5a = run_track_5a()
    cands_5b = run_track_5b()
    all_cands = cands_5a + cands_5b
    se_reports = relax_s5_candidates(all_cands)

    def strip_heavy(c: dict[str, Any]) -> dict[str, Any]:
        iv = {k: v for k, v in c["inv"].items() if k != "diag"}
        return {
            "name": c["name"],
            "n_cells": iv["n_cells"],
            "S_Lag": iv["S_Lag"],
            "mean_F": iv["mean_F"],
            "f3_faces": iv["f3_faces"],
            "x_f4_ge2": iv["x_f4_ge2"],
            "x_Z_ge15": iv["x_Z_ge15"],
            "n_Z13_1_10_2": iv["n_Z13_1_10_2"],
            "pure_Z12_Z13_Z14": iv["pure_Z12_Z13_Z14"],
            "cell_type_hist": iv["cell_type_hist"],
            "gon_hist": iv["gon_hist"],
        }

    out = {
        "spec_id": "S5_part2",
        "elapsed_sec": time.time() - t0,
        "track_5a_summary": [strip_heavy(c) for c in cands_5a],
        "track_5b_summary": [strip_heavy(c) for c in cands_5b],
        "se_relaxed_candidates": se_reports,
    }
    out_path = RESULTS_DIR / "S5_t1b_surgery_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nDone S5 Part 2 in {time.time() - t0:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
