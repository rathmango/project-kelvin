#!/usr/bin/env python3
"""
Spec S3 (C1-2) — Anti-Glass Periodic Laguerre Global Discovery
  Regime A: Unconstrained triclinic multi-start basin-hopping for N in {3,4,5,6,7,8,9,10,12}
  Regime B: Crystallographic Wyckoff-orbit global search across 16 curated 3D space groups
            (cubic, chiral/gyroid, 1/1 icosahedral approximants, tetragonal, hexagonal,
            orthorhombic, plus multi-wave Swift-Hohenberg level-set seeds) for N in 4..32
  Handoff:  Wide SE handoff gate (S_Lag <= 5.3065, plus top F=13 basins up to 5.312,
            plus overall best per N in 3..12) using Opus-V1-safe M1 + Lagrange p=3
            quadrature-verified Surface Evolver relaxation and verify_mesh_geometry.py.
"""

from __future__ import annotations

import json
import math
import multiprocessing as mp
import time
from pathlib import Path
from typing import Any, Callable

import numpy as np
from scipy.optimize import minimize

from fast_laguerre import solve_equal_volume_fast
from laguerre_periodic import (
    SPHERE_AREA,
    export_to_fe,
    relax_fe_in_evolver,
    solve_equal_volume_laguerre,
)
from verify_mesh_geometry import unwrap_and_verify

ROOT = Path(__file__).resolve().parents[2]
CAND_STRUCT_DIR = ROOT / "structures" / "candidates"
RESULTS_DIR = ROOT / "experiments" / "results"
CAND_RES_DIR = RESULTS_DIR / "candidates"


# ---------------------------------------------------------------------------
# 1. Lattice Parametrization & Topological Fingerprinting
# ---------------------------------------------------------------------------

def params_to_lattice(lat_p: np.ndarray, n_cells: int) -> np.ndarray:
    """Map 5 unconstrained lattice parameters (s1, s2, g12, g13, g23) to P with det(P) = N."""
    s1 = float(np.clip(lat_p[0], -0.45, 0.45))
    s2 = float(np.clip(lat_p[1], -0.45, 0.45))
    g12 = float(np.clip(lat_p[2], -0.55, 0.55))
    g13 = float(np.clip(lat_p[3], -0.55, 0.55))
    g23 = float(np.clip(lat_p[4], -0.55, 0.55))
    L = float(n_cells) ** (1.0 / 3.0)
    P = np.array(
        [
            [math.exp(s1), g12, g13],
            [0.0, math.exp(s2), g23],
            [0.0, 0.0, math.exp(-s1 - s2)],
        ],
        dtype=np.float64,
    )
    return P * L


def topo_fingerprint(face_counts: list[int], gon_hist: dict[str, int]) -> str:
    fc_s = ",".join(str(x) for x in sorted(face_counts))
    gh_s = ",".join(f"{k}:{v}" for k, v in sorted(gon_hist.items(), key=lambda kv: int(kv[0])))
    return f"N{len(face_counts)}|Z[{fc_s}]|G[{gh_s}]"


def has_f13(face_counts: list[int]) -> bool:
    return 13 in face_counts


def zp_summary(face_counts: list[int]) -> dict[str, int]:
    d: dict[str, int] = {}
    for f in face_counts:
        k = f"Z{f}"
        d[k] = d.get(k, 0) + 1
    return d


def min_periodic_dist(frac: np.ndarray, P: np.ndarray) -> float:
    """Fast check of minimum pairwise distance between distinct sites modulo P."""
    u = np.mod(frac, 1.0)
    n = len(u)
    if n <= 1:
        return 1e9
    best = 1e9
    for i in range(n):
        for j in range(i + 1, n):
            du = u[j] - u[i]
            du -= np.round(du)
            d = float(np.linalg.norm(du @ P))
            if d < best:
                best = d
    return best


# ---------------------------------------------------------------------------
# 2. Regime A: Unconstrained Triclinic Multi-Start + Basin-Hopping Worker
# ---------------------------------------------------------------------------

def _unconstrained_worker(args: tuple[int, int, int]) -> list[dict[str, Any]]:
    """Run one unconstrained multi-start + basin-hopping trajectory for N cells."""
    N, seed, n_hops = args
    rng = np.random.default_rng(seed)

    # Generate well-separated random starting sites (site 0 fixed at origin)
    pts = [np.zeros(3, dtype=np.float64)]
    min_sep = 0.42 / (N ** (1.0 / 3.0))
    attempts = 0
    while len(pts) < N and attempts < 5000:
        cand = rng.random(3)
        if all(np.linalg.norm(((cand - p + 0.5) % 1.0) - 0.5) > min_sep for p in pts):
            pts.append(cand)
        attempts += 1
    while len(pts) < N:
        pts.append(rng.random(3))
    u0 = np.array(pts, dtype=np.float64)

    # Random mildly sheared starting lattice
    lat0 = np.array(
        [
            rng.uniform(-0.18, 0.18),
            rng.uniform(-0.18, 0.18),
            rng.uniform(-0.20, 0.20),
            rng.uniform(-0.20, 0.20),
            rng.uniform(-0.20, 0.20),
        ],
        dtype=np.float64,
    )

    x_cur = np.concatenate([u0[1:].ravel(), lat0])
    dim = len(x_cur)
    w_cache = [np.zeros(N, dtype=np.float64)]

    def unpack(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        u = np.zeros((N, 3), dtype=np.float64)
        u[1:] = np.mod(x[: 3 * (N - 1)].reshape(N - 1, 3), 1.0)
        P = params_to_lattice(x[3 * (N - 1) :], N)
        return u, P

    def eval_obj(x: np.ndarray) -> float:
        u, P = unpack(x)
        # Reject collapsed sites quickly
        if min_periodic_dist(u, P) < 0.30:
            return 8.0
        res = solve_equal_volume_fast(u, P, init_weights=w_cache[0], tol=1e-10, max_iter=30)
        if not res["converged"]:
            res = solve_equal_volume_fast(u, P, init_weights=None, tol=1e-10, max_iter=35)
        if not res["converged"] or not math.isfinite(res["S_cell"]) or res["S_cell"] < 4.8:
            return 8.0
        w_cache[0] = res["weights"]
        return res["S_cell"]

    # Bounds: sites free in [-2, 3] (wrapped mod 1), lattice params bounded
    bounds = [(-2.0, 3.0)] * (3 * (N - 1)) + [(-0.42, 0.42), (-0.42, 0.42), (-0.50, 0.50), (-0.50, 0.50), (-0.50, 0.50)]

    discovered = []
    best_x = x_cur.copy()
    best_s = 1e9

    for hop in range(n_hops):
        if hop == 0:
            x_start = x_cur.copy()
        else:
            # Topological kick from best_x (or current)
            kick = np.zeros(dim, dtype=np.float64)
            sigma_u = 0.055 if hop % 2 == 1 else 0.095
            kick[: 3 * (N - 1)] = rng.normal(0.0, sigma_u, size=3 * (N - 1))
            kick[3 * (N - 1) :] = rng.normal(0.0, 0.06, size=5)
            x_start = best_x + kick
            x_start[3 * (N - 1) :] = np.clip(x_start[3 * (N - 1) :], -0.40, 0.40)
            w_cache[0] = np.zeros(N, dtype=np.float64)

        # Stage 1: L-BFGS-B (fast smooth descent inside Laguerre chamber)
        r1 = minimize(
            eval_obj,
            x_start,
            method="L-BFGS-B",
            bounds=bounds,
            options={"maxiter": 65, "ftol": 1e-10, "eps": 2e-5},
        )
        x_mid = r1.x
        s_mid = float(r1.fun)

        # Stage 2: If promising (< 5.320), polish with tighter L-BFGS-B + Powell
        if s_mid < 5.320:
            r2 = minimize(
                eval_obj,
                x_mid,
                method="L-BFGS-B",
                bounds=bounds,
                options={"maxiter": 80, "ftol": 1e-12, "eps": 5e-6},
            )
            x_mid = r2.x
            s_mid = float(r2.fun)

        u_fin, P_fin = unpack(x_mid)
        res_fin = solve_equal_volume_fast(u_fin, P_fin, init_weights=None, tol=1e-12, max_iter=40)
        if res_fin["converged"] and res_fin["S_cell"] < 5.45:
            s_fin = res_fin["S_cell"]
            fc = res_fin["face_counts"]
            gh = res_fin["gon_hist"]
            rec = {
                "regime": "A_unconstrained",
                "N": N,
                "seed": seed,
                "hop": hop,
                "S_Lag": s_fin,
                "face_counts": fc,
                "gon_hist": gh,
                "fingerprint": topo_fingerprint(fc, gh),
                "has_f13": has_f13(fc),
                "mean_faces": float(np.mean(fc)),
                "F_rms": float(math.sqrt(np.mean([(f - 13.397) ** 2 for f in fc]))),
                "frac_sites": u_fin.tolist(),
                "periods": P_fin.tolist(),
            }
            discovered.append(rec)
            if s_fin < best_s:
                best_s = s_fin
                best_x = x_mid.copy()
                best_x[: 3 * (N - 1)] = u_fin[1:].ravel()

    return discovered


# ---------------------------------------------------------------------------
# 3. Regime B: Curated Crystallographic Space-Group Wyckoff Generators
# ---------------------------------------------------------------------------

def _dedup_frac(pts: list[list[float]], tol: float = 1e-4) -> np.ndarray:
    """Deduplicate fractional coordinates on [0,1)^3 torus."""
    out: list[np.ndarray] = []
    for p in pts:
        v = np.mod(np.asarray(p, dtype=np.float64), 1.0)
        v = np.where(v > 1.0 - 1e-9, 0.0, v)
        is_dup = False
        for q in out:
            d = v - q
            d -= np.round(d)
            if float(np.dot(d, d)) < tol * tol:
                is_dup = True
                break
        if not is_dup:
            out.append(v)
    return np.array(out, dtype=np.float64)


def _apply_ops(ops: list[Callable[[float, float, float], tuple[float, float, float]]], seeds: list[tuple[float, float, float]], centering: list[tuple[float, float, float]] | None = None) -> np.ndarray:
    cen = centering if centering is not None else [(0.0, 0.0, 0.0)]
    pts = []
    for x, y, z in seeds:
        for op in ops:
            ox, oy, oz = op(x, y, z)
            for cx, cy, cz in cen:
                pts.append([ox + cx, oy + cy, oz + cz])
    return _dedup_frac(pts)


# Exact space group symmetry operation tables (ITC Volume A)
def _cubic_rot24() -> list[Callable]:
    """24 proper rotations of octahedral group 432."""
    ops = []
    import itertools
    for perm in itertools.permutations([0, 1, 2]):
        # parity of perm
        inv = sum(1 for a in range(3) for b in range(a + 1, 3) if perm[a] > perm[b])
        p_sign = 1 if inv % 2 == 0 else -1
        for sx in (1, -1):
            for sy in (1, -1):
                for sz in (1, -1):
                    if sx * sy * sz * p_sign == 1:
                        def _make(pr=perm, s=(sx, sy, sz)):
                            return lambda x, y, z: (s[0] * (x, y, z)[pr[0]], s[1] * (x, y, z)[pr[1]], s[2] * (x, y, z)[pr[2]])
                        ops.append(_make())
    return ops


def _cubic_m3m48() -> list[Callable]:
    """48 point operations of m-3m."""
    ops = _cubic_rot24()
    inv_ops = [lambda x, y, z, f=op: (-f(x, y, z)[0], -f(x, y, z)[1], -f(x, y, z)[2]) for op in ops]
    return ops + inv_ops


def _cubic_m3_24() -> list[Callable]:
    """24 operations of m-3 (pyritohedral / 1/1 icosahedral approximant group!)."""
    ops = []
    for cyc in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        for sx in (1, -1):
            for sy in (1, -1):
                for sz in (1, -1):
                    def _make(c=cyc, s=(sx, sy, sz)):
                        return lambda x, y, z: (s[0] * (x, y, z)[c[0]], s[1] * (x, y, z)[c[1]], s[2] * (x, y, z)[c[2]])
                    ops.append(_make())
    return ops


def _pm3n_ops() -> list[Callable]:
    """48 operations of Pm-3n (#223): m-3 + (1/2,1/2,1/2)-shifted odd permutations."""
    ops = _cubic_m3_24()
    # Add odd permutations with +(1/2, 1/2, 1/2)
    for perm in [(1, 0, 2), (0, 2, 1), (2, 1, 0)]:
        for sx in (1, -1):
            for sy in (1, -1):
                for sz in (1, -1):
                    def _make(pr=perm, s=(sx, sy, sz)):
                        return lambda x, y, z: (
                            0.5 + s[0] * (x, y, z)[pr[0]],
                            0.5 + s[1] * (x, y, z)[pr[1]],
                            0.5 + s[2] * (x, y, z)[pr[2]],
                        )
                    ops.append(_make())
    return ops


def _p4132_ops() -> list[Callable]:
    """24 operations of chiral P4_132 (#213, beta-Mn!)."""
    # Exact ITC #213 generators:
    base = [
        lambda x, y, z: (x, y, z),
        lambda x, y, z: (-x + 0.5, -y, z + 0.5),
        lambda x, y, z: (-x, y + 0.5, -z + 0.5),
        lambda x, y, z: (x + 0.5, -y + 0.5, -z),
        lambda x, y, z: (z, x, y),
        lambda x, y, z: (z + 0.5, -x + 0.5, -y),
        lambda x, y, z: (-z + 0.5, -x, y + 0.5),
        lambda x, y, z: (-z, x + 0.5, -y + 0.5),
        lambda x, y, z: (y, z, x),
        lambda x, y, z: (-y, z + 0.5, -x + 0.5),
        lambda x, y, z: (y + 0.5, -z + 0.5, -x),
        lambda x, y, z: (-y + 0.5, -z, x + 0.5),
    ]
    # Compose with 2-fold screw (-y+3/4, -x+3/4, -z+3/4) -> wait: ITC #213 has (y+3/4, x+1/4, -z+1/4)
    def g2(x, y, z):
        return (y + 0.75, x + 0.25, -z + 0.25)
    ops = list(base)
    for f in base:
        ops.append(lambda x, y, z, ff=f: ff(*g2(x, y, z)))
    return ops


def _i4132_ops() -> list[Callable]:
    """24 coset reps of chiral I4_132 (#214, gyroid srs!) with I-centering."""
    base = [
        lambda x, y, z: (x, y, z),
        lambda x, y, z: (-x + 0.5, -y, z + 0.5),
        lambda x, y, z: (-x, y + 0.5, -z + 0.5),
        lambda x, y, z: (x + 0.5, -y + 0.5, -z),
        lambda x, y, z: (z, x, y),
        lambda x, y, z: (z + 0.5, -x + 0.5, -y),
        lambda x, y, z: (-z + 0.5, -x, y + 0.5),
        lambda x, y, z: (-z, x + 0.5, -y + 0.5),
        lambda x, y, z: (y, z, x),
        lambda x, y, z: (-y, z + 0.5, -x + 0.5),
        lambda x, y, z: (y + 0.5, -z + 0.5, -x),
        lambda x, y, z: (-y + 0.5, -z, x + 0.5),
    ]
    def g2(x, y, z):
        return (y + 0.25, x + 0.75, -z + 0.75)
    ops = list(base)
    for f in base:
        ops.append(lambda x, y, z, ff=f: ff(*g2(x, y, z)))
    return ops


def _i_43d_ops() -> list[Callable]:
    """24 coset reps of I-43d (#220) with I-centering."""
    base = [
        lambda x, y, z: (x, y, z),
        lambda x, y, z: (-x + 0.5, -y, z + 0.5),
        lambda x, y, z: (-x, y + 0.5, -z + 0.5),
        lambda x, y, z: (x + 0.5, -y + 0.5, -z),
        lambda x, y, z: (z, x, y),
        lambda x, y, z: (z + 0.5, -x + 0.5, -y),
        lambda x, y, z: (-z + 0.5, -x, y + 0.5),
        lambda x, y, z: (-z, x + 0.5, -y + 0.5),
        lambda x, y, z: (y, z, x),
        lambda x, y, z: (-y, z + 0.5, -x + 0.5),
        lambda x, y, z: (y + 0.5, -z + 0.5, -x),
        lambda x, y, z: (-y + 0.5, -z, x + 0.5),
    ]
    # Diamond glide (y+1/4, x+1/4, z+1/4)
    def gd(x, y, z):
        return (y + 0.25, x + 0.25, z + 0.25)
    ops = list(base)
    for f in base:
        ops.append(lambda x, y, z, ff=f: ff(*gd(x, y, z)))
    return ops


def _ia3d_ops() -> list[Callable]:
    """48 coset reps of Ia-3d (#230, double gyroid!) with I-centering: I4_132 + inversion."""
    ops = _i4132_ops()
    inv_ops = [lambda x, y, z, f=op: (-f(x, y, z)[0], -f(x, y, z)[1], -f(x, y, z)[2]) for op in ops]
    return ops + inv_ops


def _p42mnm_ops() -> list[Callable]:
    """16 operations of P4_2/mnm (#136, sigma tetragonal!)."""
    return [
        lambda x, y, z: (x, y, z),
        lambda x, y, z: (-x, -y, z),
        lambda x, y, z: (-y + 0.5, x + 0.5, z + 0.5),
        lambda x, y, z: (y + 0.5, -x + 0.5, z + 0.5),
        lambda x, y, z: (-x + 0.5, y + 0.5, -z + 0.5),
        lambda x, y, z: (x + 0.5, -y + 0.5, -z + 0.5),
        lambda x, y, z: (y, x, -z),
        lambda x, y, z: (-y, -x, -z),
        lambda x, y, z: (-x, -y, -z),
        lambda x, y, z: (x, y, -z),
        lambda x, y, z: (y + 0.5, -x + 0.5, -z + 0.5),
        lambda x, y, z: (-y + 0.5, x + 0.5, -z + 0.5),
        lambda x, y, z: (x + 0.5, -y + 0.5, z + 0.5),
        lambda x, y, z: (-x + 0.5, y + 0.5, z + 0.5),
        lambda x, y, z: (-y, -x, z),
        lambda x, y, z: (y, x, z),
    ]


def _i4mmm_ops() -> list[Callable]:
    """16 coset reps of I4/mmm (#139) with I-centering."""
    ops = []
    for sx in (1, -1):
        for sy in (1, -1):
            for sz in (1, -1):
                ops.append(lambda x, y, z, a=sx, b=sy, c=sz: (a * x, b * y, c * z))
                ops.append(lambda x, y, z, a=sx, b=sy, c=sz: (a * y, b * x, c * z))
    return ops


def _i_42d_ops() -> list[Callable]:
    """8 coset reps of I-42d (#122) with I-centering."""
    return [
        lambda x, y, z: (x, y, z),
        lambda x, y, z: (-x, -y, z),
        lambda x, y, z: (y, -x, -z),
        lambda x, y, z: (-y, x, -z),
        lambda x, y, z: (-x, y + 0.5, -z + 0.25),
        lambda x, y, z: (x, -y + 0.5, -z + 0.25),
        lambda x, y, z: (y, x + 0.5, z + 0.25),
        lambda x, y, z: (-y, -x + 0.5, z + 0.25),
    ]


def _p6mmm_ops() -> list[Callable]:
    """24 operations of P6/mmm (#191, hexagonal Z class)."""
    c6 = [
        lambda x, y, z: (x, y, z),
        lambda x, y, z: (-y, x - y, z),
        lambda x, y, z: (-x + y, -x, z),
        lambda x, y, z: (-x, -y, z),
        lambda x, y, z: (y, -x + y, z),
        lambda x, y, z: (x - y, x, z),
    ]
    ops = []
    for f in c6:
        ops.append(f)
        ops.append(lambda x, y, z, ff=f: (ff(x, y, z)[0], ff(x, y, z)[1], -ff(x, y, z)[2]))
        ops.append(lambda x, y, z, ff=f: (ff(y, x, z)[0], ff(y, x, z)[1], ff(y, x, z)[2]))
        ops.append(lambda x, y, z, ff=f: (ff(y, x, z)[0], ff(y, x, z)[1], -ff(y, x, z)[2]))
    return ops


def _p63mmc_ops() -> list[Callable]:
    """24 operations of P6_3/mmc (#194, hexagonal C14 class)."""
    base = [
        lambda x, y, z: (x, y, z),
        lambda x, y, z: (-y, x - y, z),
        lambda x, y, z: (-x + y, -x, z),
        lambda x, y, z: (-x, -y, z + 0.5),
        lambda x, y, z: (y, -x + y, z + 0.5),
        lambda x, y, z: (x - y, x, z + 0.5),
    ]
    ops = []
    for f in base:
        ops.append(f)
        ops.append(lambda x, y, z, ff=f: (-ff(x, y, z)[0], -ff(x, y, z)[1], -ff(x, y, z)[2]))
        ops.append(lambda x, y, z, ff=f: (ff(y, x, z)[0], ff(y, x, z)[1], -ff(y, x, z)[2]))
        ops.append(lambda x, y, z, ff=f: (-ff(y, x, z)[0], -ff(y, x, z)[1], ff(y, x, z)[2]))
    return ops


def _pbam_ops() -> list[Callable]:
    """8 operations of Pbam (#55, orthorhombic p-sigma / P-class)."""
    return [
        lambda x, y, z: (x, y, z),
        lambda x, y, z: (-x, -y, z),
        lambda x, y, z: (-x + 0.5, y + 0.5, -z),
        lambda x, y, z: (x + 0.5, -y + 0.5, -z),
        lambda x, y, z: (-x, -y, -z),
        lambda x, y, z: (x, y, -z),
        lambda x, y, z: (x + 0.5, -y + 0.5, z),
        lambda x, y, z: (-x + 0.5, y + 0.5, z),
    ]


I_CEN = [(0.0, 0.0, 0.0), (0.5, 0.5, 0.5)]
F_CEN = [(0.0, 0.0, 0.0), (0.0, 0.5, 0.5), (0.5, 0.0, 0.5), (0.5, 0.5, 0.0)]
P_CEN = [(0.0, 0.0, 0.0)]

OPS_M3M = _cubic_m3m48()
OPS_M3 = _cubic_m3_24()
OPS_PM3N = _pm3n_ops()
OPS_P4132 = _p4132_ops()
OPS_I4132 = _i4132_ops()
OPS_I_43D = _i_43d_ops()
OPS_IA3D = _ia3d_ops()
OPS_P42MNM = _p42mnm_ops()
OPS_I4MMM = _i4mmm_ops()
OPS_I_42D = _i_42d_ops()
OPS_P6MMM = _p6mmm_ops()
OPS_P63MMC = _p63mmc_ops()
OPS_PBAM = _pbam_ops()


def _cubic_P(N: int) -> np.ndarray:
    return np.eye(3, dtype=np.float64) * (float(N) ** (1.0 / 3.0))


def _tet_P(N: int, ca: float) -> np.ndarray:
    P = np.diag([1.0, 1.0, ca])
    return P * ((float(N) / ca) ** (1.0 / 3.0))


def _hex_P(N: int, ca: float) -> np.ndarray:
    P = np.array([[1.0, 0.0, 0.0], [-0.5, math.sqrt(3.0) / 2.0, 0.0], [0.0, 0.0, ca]], dtype=np.float64)
    return P * ((float(N) / abs(float(np.linalg.det(P)))) ** (1.0 / 3.0))


def _orth_P(N: int, ba: float, ca: float) -> np.ndarray:
    P = np.diag([1.0, ba, ca])
    return P * ((float(N) / (ba * ca)) ** (1.0 / 3.0))


def build_wyckoff_catalog() -> list[dict[str, Any]]:
    """Curated catalog of ~55 symmetry-constrained Wyckoff families across 14 3D space groups."""
    cat = []

    def add(wid: str, sg: str, bounds: list[tuple[float, float]], builder: Callable):
        cat.append({"id": wid, "sg": sg, "bounds": bounds, "builder": builder})

    # --- 1. Pm-3n (#223, A15 & extended) ---
    add("pm3n_2a_6c", "Pm-3n", [], lambda p: (_apply_ops(OPS_PM3N, [(0, 0, 0), (0.25, 0, 0.5)]), _cubic_P(8)))
    add("pm3n_2a_6c_8e", "Pm-3n", [], lambda p: (_apply_ops(OPS_PM3N, [(0, 0, 0), (0.25, 0, 0.5), (0.25, 0.25, 0.25)]), _cubic_P(16)))
    add("pm3n_2a_12g", "Pm-3n", [(0.12, 0.45)], lambda p: (_apply_ops(OPS_PM3N, [(0, 0, 0), (p[0], 0, 0.5)]), _cubic_P(14)))
    add("pm3n_6c_8e", "Pm-3n", [], lambda p: (_apply_ops(OPS_PM3N, [(0.25, 0, 0.5), (0.25, 0.25, 0.25)]), _cubic_P(14)))
    add("pm3n_2a_6c_12f", "Pm-3n", [(0.12, 0.45)], lambda p: (_apply_ops(OPS_PM3N, [(0, 0, 0), (0.25, 0, 0.5), (p[0], 0, 0)]), _cubic_P(20)))
    add("pm3n_2a_6c_16i", "Pm-3n", [(0.08, 0.42)], lambda p: (_apply_ops(OPS_PM3N, [(0, 0, 0), (0.25, 0, 0.5), (p[0], p[0], p[0])]), _cubic_P(24)))
    add("pm3n_6c_16i", "Pm-3n", [(0.08, 0.42)], lambda p: (_apply_ops(OPS_PM3N, [(0.25, 0, 0.5), (p[0], p[0], p[0])]), _cubic_P(22)))
    add("pm3n_2a_24k", "Pm-3n", [(0.08, 0.45), (0.08, 0.45)], lambda p: (_apply_ops(OPS_PM3N, [(0, 0, 0), (0.0, p[0], p[1])]), _cubic_P(26)))
    add("pm3n_6d_16i", "Pm-3n", [(0.08, 0.42)], lambda p: (_apply_ops(OPS_PM3N, [(0.25, 0.5, 0.0), (p[0], p[0], p[0])]), _cubic_P(22)))

    # --- 2. Im-3 (#204, 1/1 3D Icosahedral Bergman/Tsai Approximant Group!) ---
    add("im3_2a_12d", "Im-3", [(0.15, 0.45)], lambda p: (_apply_ops(OPS_M3, [(0, 0, 0), (p[0], 0, 0)], I_CEN), _cubic_P(14)))
    add("im3_2a_16f", "Im-3", [(0.10, 0.40)], lambda p: (_apply_ops(OPS_M3, [(0, 0, 0), (p[0], p[0], p[0])], I_CEN), _cubic_P(18)))
    add("im3_8c_12d", "Im-3", [(0.15, 0.45)], lambda p: (_apply_ops(OPS_M3, [(0.25, 0.25, 0.25), (p[0], 0, 0)], I_CEN), _cubic_P(20)))
    add("im3_2a_8c_12d", "Im-3", [(0.15, 0.45)], lambda p: (_apply_ops(OPS_M3, [(0, 0, 0), (0.25, 0.25, 0.25), (p[0], 0, 0)], I_CEN), _cubic_P(22)))
    add("im3_2a_24g_ico", "Im-3", [(0.10, 0.42), (0.15, 0.45)], lambda p: (_apply_ops(OPS_M3, [(0, 0, 0), (0.0, p[0], p[1])], I_CEN), _cubic_P(26)))
    add("im3_24g_ico", "Im-3", [(0.10, 0.42), (0.15, 0.45)], lambda p: (_apply_ops(OPS_M3, [(0.0, p[0], p[1])], I_CEN), _cubic_P(24)))
    add("im3_8c_24g_ico", "Im-3", [(0.10, 0.42), (0.15, 0.45)], lambda p: (_apply_ops(OPS_M3, [(0.25, 0.25, 0.25), (0.0, p[0], p[1])], I_CEN), _cubic_P(32)))
    add("im3_12d_16f", "Im-3", [(0.15, 0.45), (0.10, 0.40)], lambda p: (_apply_ops(OPS_M3, [(p[0], 0, 0), (p[1], p[1], p[1])], I_CEN), _cubic_P(28)))

    # --- 3. Pm-3 (#200, Primitive 1+12 Icosahedral Shell N=13, 14, 21!) ---
    add("pm3_1a_12j_ico13", "Pm-3", [(0.10, 0.42), (0.18, 0.46)], lambda p: (_apply_ops(OPS_M3, [(0, 0, 0), (0.0, p[0], p[1])], P_CEN), _cubic_P(13)))
    add("pm3_1a_1b_12j_ico14", "Pm-3", [(0.10, 0.42), (0.18, 0.46)], lambda p: (_apply_ops(OPS_M3, [(0, 0, 0), (0.5, 0.5, 0.5), (0.0, p[0], p[1])], P_CEN), _cubic_P(14)))
    add("pm3_1a_8i_12j_ico21", "Pm-3", [(0.12, 0.42), (0.10, 0.42), (0.18, 0.46)], lambda p: (_apply_ops(OPS_M3, [(0, 0, 0), (p[0], p[0], p[0]), (0.0, p[1], p[2])], P_CEN), _cubic_P(21)))
    add("pm3_1a_6f_8i", "Pm-3", [(0.15, 0.45), (0.12, 0.42)], lambda p: (_apply_ops(OPS_M3, [(0, 0, 0), (p[0], 0.0, 0.5), (p[1], p[1], p[1])], P_CEN), _cubic_P(15)))

    # --- 4. Chiral P4_132 (#213, beta-Mn N=20 & chiral foams!) ---
    add("p4132_8c", "P4_132", [(0.02, 0.24)], lambda p: (_apply_ops(OPS_P4132, [(p[0], p[0], p[0])], P_CEN), _cubic_P(8)))
    add("p4132_4a_8c", "P4_132", [(0.05, 0.45)], lambda p: (_apply_ops(OPS_P4132, [(0.125, 0.125, 0.125), (p[0], p[0], p[0])], P_CEN), _cubic_P(12)))
    add("p4132_12d", "P4_132", [(0.05, 0.45)], lambda p: (_apply_ops(OPS_P4132, [(0.125, p[0], p[0] + 0.25)], P_CEN), _cubic_P(12)))
    add("p4132_4a_12d", "P4_132", [(0.05, 0.45)], lambda p: (_apply_ops(OPS_P4132, [(0.125, 0.125, 0.125), (0.125, p[0], p[0] + 0.25)], P_CEN), _cubic_P(16)))
    add("p4132_8c_12d_betaMn", "P4_132", [(0.02, 0.48), (0.02, 0.48)], lambda p: (_apply_ops(OPS_P4132, [(p[0], p[0], p[0]), (0.125, p[1], p[1] + 0.25)], P_CEN), _cubic_P(20)))

    # --- 5. Chiral I4_132 (#214, Gyroid srs!) ---
    add("i4132_8a_srs", "I4_132", [], lambda p: (_apply_ops(OPS_I4132, [(0.125, 0.125, 0.125)], I_CEN), _cubic_P(8)))
    add("i4132_12c", "I4_132", [], lambda p: (_apply_ops(OPS_I4132, [(0.125, 0.0, 0.25)], I_CEN), _cubic_P(12)))
    add("i4132_8a_8b", "I4_132", [], lambda p: (_apply_ops(OPS_I4132, [(0.125, 0.125, 0.125), (0.875, 0.875, 0.875)], I_CEN), _cubic_P(16)))
    add("i4132_8a_12c", "I4_132", [], lambda p: (_apply_ops(OPS_I4132, [(0.125, 0.125, 0.125), (0.125, 0.0, 0.25)], I_CEN), _cubic_P(20)))
    add("i4132_8a_12d", "I4_132", [], lambda p: (_apply_ops(OPS_I4132, [(0.125, 0.125, 0.125), (0.625, 0.0, 0.25)], I_CEN), _cubic_P(20)))
    add("i4132_8a_16e", "I4_132", [(0.20, 0.48)], lambda p: (_apply_ops(OPS_I4132, [(0.125, 0.125, 0.125), (p[0], p[0], p[0])], I_CEN), _cubic_P(24)))
    add("i4132_12c_12d", "I4_132", [], lambda p: (_apply_ops(OPS_I4132, [(0.125, 0.0, 0.25), (0.625, 0.0, 0.25)], I_CEN), _cubic_P(24)))

    # --- 6. Chiral I-43d (#220) ---
    add("i_43d_12a", "I-43d", [], lambda p: (_apply_ops(OPS_I_43D, [(0.375, 0.0, 0.25)], I_CEN), _cubic_P(12)))
    add("i_43d_16c", "I-43d", [(0.02, 0.23)], lambda p: (_apply_ops(OPS_I_43D, [(p[0], p[0], p[0])], I_CEN), _cubic_P(16)))
    add("i_43d_24d", "I-43d", [(0.02, 0.48)], lambda p: (_apply_ops(OPS_I_43D, [(p[0], 0.0, 0.25)], I_CEN), _cubic_P(24)))
    add("i_43d_12a_16c", "I-43d", [(0.02, 0.23)], lambda p: (_apply_ops(OPS_I_43D, [(0.375, 0.0, 0.25), (p[0], p[0], p[0])], I_CEN), _cubic_P(28)))
    add("i_43d_12a_12b", "I-43d", [], lambda p: (_apply_ops(OPS_I_43D, [(0.375, 0.0, 0.25), (0.875, 0.0, 0.25)], I_CEN), _cubic_P(24)))

    # --- 7. Double Gyroid Ia-3d (#230) ---
    add("ia3d_16a", "Ia-3d", [], lambda p: (_apply_ops(OPS_IA3D, [(0.0, 0.0, 0.0)], I_CEN), _cubic_P(16)))
    add("ia3d_16b", "Ia-3d", [], lambda p: (_apply_ops(OPS_IA3D, [(0.125, 0.125, 0.125)], I_CEN), _cubic_P(16)))
    add("ia3d_24c", "Ia-3d", [], lambda p: (_apply_ops(OPS_IA3D, [(0.125, 0.0, 0.25)], I_CEN), _cubic_P(24)))
    add("ia3d_24d", "Ia-3d", [], lambda p: (_apply_ops(OPS_IA3D, [(0.375, 0.0, 0.25)], I_CEN), _cubic_P(24)))
    add("ia3d_16a_16b", "Ia-3d", [], lambda p: (_apply_ops(OPS_IA3D, [(0.0, 0.0, 0.0), (0.125, 0.125, 0.125)], I_CEN), _cubic_P(32)))

    # --- 8. Im-3m (#229) & Fm-3m (#225) ---
    add("im3m_2a_8c", "Im-3m", [], lambda p: (_apply_ops(OPS_M3M, [(0, 0, 0), (0.25, 0.25, 0.25)], I_CEN), _cubic_P(10)))
    add("im3m_2a_12d", "Im-3m", [], lambda p: (_apply_ops(OPS_M3M, [(0, 0, 0), (0.25, 0.0, 0.5)], I_CEN), _cubic_P(14)))
    add("im3m_6b_8c", "Im-3m", [], lambda p: (_apply_ops(OPS_M3M, [(0, 0.5, 0.5), (0.25, 0.25, 0.25)], I_CEN), _cubic_P(14)))
    add("im3m_8c_12d", "Im-3m", [], lambda p: (_apply_ops(OPS_M3M, [(0.25, 0.25, 0.25), (0.25, 0.0, 0.5)], I_CEN), _cubic_P(20)))
    add("im3m_2a_16f", "Im-3m", [(0.10, 0.40)], lambda p: (_apply_ops(OPS_M3M, [(0, 0, 0), (p[0], p[0], p[0])], I_CEN), _cubic_P(18)))
    add("im3m_2a_12e", "Im-3m", [(0.15, 0.42)], lambda p: (_apply_ops(OPS_M3M, [(0, 0, 0), (p[0], 0, 0)], I_CEN), _cubic_P(14)))

    # --- 9. Tetragonal P4_2/mnm (#136, sigma-class & lower-N relatives!) ---
    add("p42mnm_2a_4f_4g", "P4_2/mnm", [(0.12, 0.42), (0.12, 0.42), (0.40, 1.40)], lambda p: (_apply_ops(OPS_P42MNM, [(0, 0, 0), (p[0], p[0], 0), (p[1], -p[1], 0)]), _tet_P(10, p[2])))
    add("p42mnm_2a_4f_8i", "P4_2/mnm", [(0.15, 0.45), (0.05, 0.45), (0.05, 0.45), (0.35, 1.10)], lambda p: (_apply_ops(OPS_P42MNM, [(0, 0, 0), (p[0], p[0], 0), (p[1], p[2], 0)]), _tet_P(14, p[3])))
    add("p42mnm_2a_4f_8j", "P4_2/mnm", [(0.15, 0.45), (0.08, 0.45), (0.10, 0.40), (0.40, 1.20)], lambda p: (_apply_ops(OPS_P42MNM, [(0, 0, 0), (p[0], p[0], 0), (p[1], p[1], p[2])]), _tet_P(14, p[3])))
    add("p42mnm_4f_8i_8j", "P4_2/mnm", [(0.10, 0.45), (0.05, 0.45), (0.05, 0.45), (0.10, 0.42), (0.15, 0.35), (0.40, 0.90)], lambda p: (_apply_ops(OPS_P42MNM, [(p[0], p[0], 0), (p[1], p[2], 0), (p[3], p[3], p[4])]), _tet_P(20, p[5])))
    add("p42mnm_2a_4f_4g_8j", "P4_2/mnm", [(0.12, 0.44), (0.12, 0.44), (0.10, 0.42), (0.12, 0.38), (0.40, 1.10)], lambda p: (_apply_ops(OPS_P42MNM, [(0, 0, 0), (p[0], p[0], 0), (p[1], -p[1], 0), (p[2], p[2], p[3])]), _tet_P(18, p[4])))

    # --- 10. Tetragonal I4/mmm (#139) & Chiral I-42d (#122) ---
    add("i4mmm_2a_4d_8h", "I4/mmm", [(0.15, 0.42), (0.60, 1.80)], lambda p: (_apply_ops(OPS_I4MMM, [(0, 0, 0), (0, 0.5, 0.25), (p[0], p[0], 0)], I_CEN), _tet_P(14, p[1])))
    add("i4mmm_2a_4e_8f", "I4/mmm", [(0.12, 0.42), (0.70, 2.00)], lambda p: (_apply_ops(OPS_I4MMM, [(0, 0, 0), (0, 0, p[0]), (0.25, 0.25, 0.25)], I_CEN), _tet_P(14, p[1])))
    add("i_42d_4a_8d", "I-42d", [(0.10, 0.45), (0.60, 1.80)], lambda p: (_apply_ops(OPS_I_42D, [(0, 0, 0), (p[0], 0.25, 0.125)], I_CEN), _tet_P(12, p[1])))
    add("i_42d_4a_4b_8d", "I-42d", [(0.10, 0.45), (0.60, 1.80)], lambda p: (_apply_ops(OPS_I_42D, [(0, 0, 0), (0, 0, 0.5), (p[0], 0.25, 0.125)], I_CEN), _tet_P(16, p[1])))

    # --- 11. Hexagonal P6/mmm (#191) & P6_3/mmc (#194) ---
    add("p6mmm_1a_2c_6j", "P6/mmm", [(0.20, 0.48), (0.50, 1.40)], lambda p: (_apply_ops(OPS_P6MMM, [(0, 0, 0), (1/3, 2/3, 0), (p[0], 0, 0)]), _hex_P(9, p[1])))
    add("p6mmm_1a_2d_6k", "P6/mmm", [(0.20, 0.48), (0.50, 1.40)], lambda p: (_apply_ops(OPS_P6MMM, [(0, 0, 0), (1/3, 2/3, 0.5), (p[0], 0, 0.5)]), _hex_P(9, p[1])))
    add("p6mmm_1a_2c_2e_6k", "P6/mmm", [(0.15, 0.42), (0.20, 0.48), (0.60, 1.60)], lambda p: (_apply_ops(OPS_P6MMM, [(0, 0, 0), (1/3, 2/3, 0), (0, 0, p[0]), (p[1], 0, 0.5)]), _hex_P(11, p[2])))
    add("p6mmm_1a_2c_4h_6j", "P6/mmm", [(0.15, 0.42), (0.20, 0.48), (0.60, 1.60)], lambda p: (_apply_ops(OPS_P6MMM, [(0, 0, 0), (1/3, 2/3, 0), (1/3, 2/3, p[0]), (p[1], 0, 0)]), _hex_P(13, p[2])))
    add("p6mmm_1a_2d_4h_6j", "P6/mmm", [(0.10, 0.38), (0.20, 0.48), (0.60, 1.60)], lambda p: (_apply_ops(OPS_P6MMM, [(0, 0, 0), (1/3, 2/3, 0.5), (1/3, 2/3, p[0]), (p[1], 0, 0)]), _hex_P(13, p[2])))
    add("p63mmc_2a_2b_4f_6h", "P6_3/mmc", [(0.02, 0.22), (0.12, 0.45), (1.10, 2.20)], lambda p: (_apply_ops(OPS_P63MMC, [(0, 0, 0), (0, 0, 0.25), (1/3, 2/3, p[0]), (p[1], 2*p[1], 0.25)]), _hex_P(14, p[2])))
    add("p63mmc_2a_6g_6h", "P6_3/mmc", [(0.12, 0.45), (0.90, 2.00)], lambda p: (_apply_ops(OPS_P63MMC, [(0, 0, 0), (0.5, 0, 0), (p[0], 2*p[0], 0.25)]), _hex_P(14, p[1])))
    add("p63mmc_2a_4f_12k", "P6_3/mmc", [(0.02, 0.22), (0.12, 0.45), (0.04, 0.22), (1.10, 2.30)], lambda p: (_apply_ops(OPS_P63MMC, [(0, 0, 0), (1/3, 2/3, p[0]), (p[1], 2*p[1], p[2])]), _hex_P(18, p[3])))

    # --- 12. Orthorhombic Pbam (#55, Gabbrielli / P-phase relatives) ---
    add("pbam_2a_4g_4h", "Pbam", [(0.10, 0.45), (0.10, 0.45), (0.10, 0.45), (0.10, 0.45), (0.75, 1.45), (0.45, 1.20)], lambda p: (_apply_ops(OPS_PBAM, [(0, 0, 0), (p[0], p[1], 0), (p[2], p[3], 0.5)]), _orth_P(10, p[4], p[5])))
    add("pbam_4g_4g_4h", "Pbam", [(0.05, 0.45), (0.05, 0.45), (0.05, 0.45), (0.05, 0.45), (0.05, 0.45), (0.05, 0.45), (0.75, 1.45), (0.45, 1.15)], lambda p: (_apply_ops(OPS_PBAM, [(p[0], p[1], 0), (p[2], p[3], 0), (p[4], p[5], 0.5)]), _orth_P(12, p[6], p[7])))

    return cat


_WYCKOFF_CAT_CACHE: list[dict[str, Any]] | None = None


def _wyckoff_worker(idx: int) -> list[dict[str, Any]]:
    global _WYCKOFF_CAT_CACHE
    if _WYCKOFF_CAT_CACHE is None:
        _WYCKOFF_CAT_CACHE = build_wyckoff_catalog()
    item = _WYCKOFF_CAT_CACHE[idx]
    wid = item["id"]
    sg = item["sg"]
    bounds = item["bounds"]
    builder = item["builder"]
    dim = len(bounds)
    rng = np.random.default_rng(abs(hash(wid)) % (2**32))

    discovered_map: dict[str, dict[str, Any]] = {}

    def eval_vec(x: np.ndarray) -> tuple[float, dict | None]:
        for xi, (lo, hi) in zip(x, bounds):
            if xi < lo or xi > hi:
                return 9.0 + abs(xi - lo) + abs(xi - hi), None
        u, P = builder(x)
        N = len(u)
        if N < 2 or N > 48:
            return 9.0, None
        # Rescale P cleanly to |det P| = N in case orbit merged to a special position!
        det = abs(float(np.linalg.det(P)))
        P = P * ((N / det) ** (1.0 / 3.0))
        if min_periodic_dist(u, P) < 0.30:
            return 9.0, None
        res = solve_equal_volume_fast(u, P, init_weights=None, tol=1e-11, max_iter=35)
        if not res["converged"] or not math.isfinite(res["S_cell"]) or res["S_cell"] < 4.8:
            return 9.0, None
        return res["S_cell"], {"u": u, "P": P, "res": res, "x": [float(v) for v in x]}

    if dim == 0:
        s, info = eval_vec(np.array([], dtype=np.float64))
        if info is not None and s < 5.45:
            fc = info["res"]["face_counts"]
            gh = info["res"]["gon_hist"]
            fp = topo_fingerprint(fc, gh)
            discovered_map[fp] = {
                "regime": "B_wyckoff",
                "wyckoff_id": wid,
                "space_group": sg,
                "N": len(info["u"]),
                "S_Lag": s,
                "params": [],
                "face_counts": fc,
                "gon_hist": gh,
                "fingerprint": fp,
                "has_f13": has_f13(fc),
                "mean_faces": float(np.mean(fc)),
                "F_rms": float(math.sqrt(np.mean([(f - 13.397) ** 2 for f in fc]))),
                "frac_sites": info["u"].tolist(),
                "periods": info["P"].tolist(),
            }
        return list(discovered_map.values())

    # Sample random pool & pick top seeds for local optimization
    n_samples = min(350, max(60, 60 * dim))
    scored = []
    for _ in range(n_samples):
        x = np.array([rng.uniform(lo, hi) for lo, hi in bounds], dtype=np.float64)
        s, info = eval_vec(x)
        if s < 5.55:
            scored.append((s, x))
    scored.sort(key=lambda t: t[0])

    n_opt = min(10, len(scored))
    for k in range(n_opt):
        x0 = scored[k][1]
        r = minimize(
            lambda z: eval_vec(z)[0],
            x0,
            method="Nelder-Mead",
            options={"xatol": 1e-4, "fatol": 1e-8, "maxiter": 160 * dim},
        )
        s, info = eval_vec(r.x)
        if info is not None and s < 5.42:
            # Re-verify at tol=1e-12
            res12 = solve_equal_volume_fast(info["u"], info["P"], init_weights=info["res"]["weights"], tol=1e-12, max_iter=40)
            if res12["converged"]:
                s = res12["S_cell"]
                fc = res12["face_counts"]
                gh = res12["gon_hist"]
                fp = topo_fingerprint(fc, gh)
                prev = discovered_map.get(fp)
                if prev is None or s < prev["S_Lag"]:
                    discovered_map[fp] = {
                        "regime": "B_wyckoff",
                        "wyckoff_id": wid,
                        "space_group": sg,
                        "N": len(info["u"]),
                        "S_Lag": s,
                        "params": info["x"],
                        "face_counts": fc,
                        "gon_hist": gh,
                        "fingerprint": fp,
                        "has_f13": has_f13(fc),
                        "mean_faces": float(np.mean(fc)),
                        "F_rms": float(math.sqrt(np.mean([(f - 13.397) ** 2 for f in fc]))),
                        "frac_sites": info["u"].tolist(),
                        "periods": info["P"].tolist(),
                    }

    return list(discovered_map.values())


# ---------------------------------------------------------------------------
# 4. Surface Evolver Handoff Evaluation
# ---------------------------------------------------------------------------

def evaluate_in_evolver(sid: str, label: str, rec: dict[str, Any], refine_levels: int = 2, lagrange_order: int = 3) -> dict[str, Any]:
    t0 = time.time()
    frac = np.array(rec["frac_sites"], dtype=np.float64)
    P = np.array(rec["periods"], dtype=np.float64)
    d_eq = solve_equal_volume_laguerre(frac, P, tol=1e-12)
    if not d_eq["converged"]:
        raise RuntimeError(f"Python Laguerre failed to converge on {sid}")

    fe_path = CAND_STRUCT_DIR / f"{sid}.fe"
    fe_info = export_to_fe(d_eq, fe_path, title=f"Spec S3: {label}")
    dmp_path = CAND_STRUCT_DIR / "dumps" / f"{sid}_M1_r{refine_levels}.dmp"

    se_res = relax_fe_in_evolver(
        fe_path,
        n_cells=len(frac),
        v_torus=abs(float(np.linalg.det(P))),
        refine_levels=refine_levels,
        lagrange_order=lagrange_order,
        dump_path=dmp_path,
        timeout_sec=480,
    )

    cells_json = CAND_STRUCT_DIR / f"{sid}_cells.json"
    geom_report = unwrap_and_verify(dmp_path, export_cells_json=cells_json)
    geom_json = RESULTS_DIR / f"S3_{sid}_geom_audit.json"
    geom_json.write_text(json.dumps(geom_report, indent=2))

    s_best = se_res["lagrange"]["S_cell"] if (se_res["lagrange"] and se_res["lagrange"]["S_cell"]) else se_res["best_m1_S_cell"]
    d_relax = d_eq["S_cell"] - s_best
    zp = zp_summary(fe_info["cell_face_counts"])
    out = {
        "id": sid,
        "name": label,
        "regime": rec["regime"],
        "wyckoff_id": rec.get("wyckoff_id"),
        "space_group": rec.get("space_group", "P1 (unconstrained)"),
        "n_cells": len(frac),
        "fingerprint": rec["fingerprint"],
        "has_f13": rec["has_f13"],
        "S_Lag": d_eq["S_cell"],
        "S_M1_r2": se_res["best_m1_S_cell"],
        "S_Lag_p3": s_best,
        "A_sphere": s_best / SPHERE_AREA,
        "Q_iso": (36.0 * math.pi) / (s_best ** 3),
        "delta_relax": d_relax,
        "quad_diff": se_res["lagrange"]["quad_diff"] if se_res["lagrange"] else None,
        "zp_hist": zp,
        "face_gon_hist": fe_info["face_gon_hist"],
        "mean_faces": fe_info["mean_faces"],
        "F_rms": fe_info["F_rms"],
        "beats_kelvin": s_best < 5.30627602,
        "beats_wp": s_best < 5.28833898,
        "geom_all_ok": all(v for v in geom_report["checks"].values() if isinstance(v, bool)),
        "geom_checks": geom_report["checks"],
        "fe_file": str(fe_path.relative_to(ROOT)),
        "mesh_cells_json": str(cells_json.relative_to(ROOT)),
        "geom_audit_json": str(geom_json.relative_to(ROOT)),
        "evolver_m1_levels": se_res["m1_levels"],
        "runtime_sec": round(time.time() - t0, 2),
    }
    print(
        f"  [SE {sid}] N={len(frac):2d} {zp} gon={fe_info['face_gon_hist']} | "
        f"S_Lag={d_eq['S_cell']:.6f} -> M1={se_res['best_m1_S_cell']:.6f} -> p3={s_best:.7f} "
        f"(dRelax={d_relax:.6f}, qdiff={out['quad_diff']:.1e}, Kelvin={'BEAT' if out['beats_kelvin'] else 'no'}, geom={out['geom_all_ok']}) [{out['runtime_sec']}s]"
    )
    return out


def main():
    t_start = time.time()
    CAND_STRUCT_DIR.mkdir(parents=True, exist_ok=True)
    CAND_RES_DIR.mkdir(parents=True, exist_ok=True)
    n_workers = min(12, max(2, mp.cpu_count() - 4))
    print(f"=== Spec S3 (C1-2) Anti-Glass Periodic Laguerre Discovery (workers={n_workers}) ===")

    # --- REGIME B FIRST: Crystallographic Space-Group Wyckoff-Orbit Discovery (fast, ~20s!) ---
    t_b = time.time()
    print("\n--- Phase 1B: Crystallographic Space-Group Wyckoff-Orbit Discovery ---")
    cat = build_wyckoff_catalog()
    print(f"Scanning {len(cat)} curated Wyckoff families across 14 3D space groups...")
    with mp.Pool(processes=n_workers) as pool:
        res_lists_b = pool.map(_wyckoff_worker, list(range(len(cat))))

    basins_b: dict[str, dict[str, Any]] = {}
    for lst in res_lists_b:
        for rec in lst:
            fp = rec["fingerprint"]
            prev = basins_b.get(fp)
            if prev is None or rec["S_Lag"] < prev["S_Lag"]:
                basins_b[fp] = rec

    top_b = sorted(basins_b.values(), key=lambda r: r["S_Lag"])
    print(f"Phase 1B complete in {time.time() - t_b:.1f}s | {len(basins_b)} distinct Wyckoff topologies")
    for r in top_b[:25]:
        print(
            f"  [{r['wyckoff_id']:22s} | {r['space_group']:8s} | N={r['N']:2d}] "
            f"S_Lag={r['S_Lag']:.6f} | Z={zp_summary(r['face_counts'])} | gon={r['gon_hist']} | F13={r['has_f13']}"
        )

    # --- REGIME A: Unconstrained Triclinic Basin-Hopping ---
    t_a = time.time()
    print("\n--- Phase 1A: Unconstrained Triclinic Multi-Start Discovery (N = 3,4,5,6,7,8,9,10,12) ---")
    jobs_a = []
    ns_a = [3, 4, 5, 6, 7, 8, 9, 10, 12]
    for N in ns_a:
        n_starts = 36 if N <= 8 else (24 if N <= 10 else 18)
        n_hops = 3 if N <= 9 else 2
        for s in range(n_starts):
            jobs_a.append((N, 100000 * N + s * 37 + 13, n_hops))

    with mp.Pool(processes=n_workers) as pool:
        res_lists_a = pool.map(_unconstrained_worker, jobs_a)

    # Deduplicate Regime A by exact fingerprint
    basins_a: dict[str, dict[str, Any]] = {}
    total_a_evals = 0
    for lst in res_lists_a:
        for rec in lst:
            total_a_evals += 1
            fp = rec["fingerprint"]
            prev = basins_a.get(fp)
            if prev is None or rec["S_Lag"] < prev["S_Lag"]:
                basins_a[fp] = rec

    print(f"Phase 1A complete in {time.time() - t_a:.1f}s | {total_a_evals} local minima -> {len(basins_a)} distinct topologies")
    for N in ns_a:
        sub = sorted([r for r in basins_a.values() if r["N"] == N], key=lambda r: r["S_Lag"])
        sub_f13 = [r for r in sub if r["has_f13"]]
        if sub:
            b = sub[0]
            f13_str = f" | best F=13: {sub_f13[0]['S_Lag']:.6f} {zp_summary(sub_f13[0]['face_counts'])}" if sub_f13 else ""
            print(f"  N={N:2d}: {len(sub):3d} topologies | best S_Lag={b['S_Lag']:.6f} {zp_summary(b['face_counts'])} gon={b['gon_hist']}{f13_str}")

    # Save Phase 1A+1B checkpoint before SE handoffs
    ckpt = RESULTS_DIR / "S3_phase1_checkpoint.json"
    ckpt.write_text(json.dumps({"basins_a": list(basins_a.values()), "basins_b": top_b}, indent=2))
    print(f"Saved Phase 1 checkpoint -> {ckpt}")

    # --- PHASE 2: Wide Surface Evolver Handoff (Honoring Carbon High Stage 2 Guardrail 1) ---
    print("\n--- Phase 2: Wide Surface Evolver Handoff (S_Lag <= 5.3065 + top F=13 up to 5.312 + best per N) ---")
    handoff_queue: list[tuple[str, str, dict[str, Any]]] = []
    seen_fp: set[str] = set()

    def enqueue(sid: str, label: str, rec: dict[str, Any]):
        if rec["fingerprint"] in seen_fp:
            return
        seen_fp.add(rec["fingerprint"])
        handoff_queue.append((sid, label, rec))

    # 1. Best topology per N in Regime A (complete small-N Pareto frontier)
    for N in ns_a:
        sub = sorted([r for r in basins_a.values() if r["N"] == N], key=lambda r: r["S_Lag"])
        if sub:
            enqueue(f"s3_uncon_N{N}_best", f"Unconstrained N={N} Best", sub[0])
        # All distinct Regime A topologies <= 5.3065
        for idx, r in enumerate([x for x in sub if x["S_Lag"] <= 5.3065][:4]):
            enqueue(f"s3_uncon_N{N}_low{idx}", f"Unconstrained N={N} Low-{idx}", r)
        # Top-2 distinct F=13 topologies per N up to 5.335 (extra-wide Guardrail 1 so we measure F=13 dRelax even above 5.312!)
        f13_sub = [x for x in sub if x["has_f13"] and x["S_Lag"] <= 5.335]
        for idx, r in enumerate(f13_sub[:2]):
            enqueue(f"s3_uncon_N{N}_f13_{idx}", f"Unconstrained N={N} F=13 Basin-{idx}", r)

    # 2. All distinct Regime B Wyckoff topologies <= 5.320 (broad cut!) + top-8 F=13 up to 5.335
    for r in [x for x in top_b if x["S_Lag"] <= 5.320][:20]:
        enqueue(f"s3_wyck_{r['wyckoff_id']}", f"Wyckoff {r['space_group']} {r['wyckoff_id']} (N={r['N']})", r)
    f13_b = [x for x in top_b if x["has_f13"] and x["S_Lag"] <= 5.335]
    for idx, r in enumerate(f13_b[:8]):
        enqueue(f"s3_wyck_f13_{r['wyckoff_id']}", f"Wyckoff F=13 {r['space_group']} {r['wyckoff_id']} (N={r['N']})", r)

    print(f"Handing off {len(handoff_queue)} distinct topologies to Surface Evolver (M1 r2 + Lagrange p=3)...")
    se_results = []
    for sid, label, rec in handoff_queue:
        try:
            # Skip huge N > 32 if any slipped in
            if rec["N"] > 32:
                continue
            r_se = evaluate_in_evolver(sid, label, rec, refine_levels=2, lagrange_order=3)
            se_results.append(r_se)
        except Exception as e:
            print(f"  [SE {sid}] FAILED: {e}")

    se_results.sort(key=lambda r: r["S_Lag_p3"])

    # Export dashboard candidate JSONs for any novel Kelvin-beating or notable F=13 / small-N winners
    for r in se_results:
        if r["beats_kelvin"] or (r["has_f13"] and r["S_Lag_p3"] < 5.310):
            # Skip duplicating pure A15 (N=8, Z12:2, Z14:6)
            if r["n_cells"] == 8 and r["zp_hist"] == {"Z12": 2, "Z14": 6}:
                continue
            cand_meta = {
                "id": r["id"],
                "name": r["name"],
                "family": "S3 Discovery (" + r["regime"] + ")",
                "category": "candidate",
                "space_group": r["space_group"],
                "n_cells": r["n_cells"],
                "S_cell": r["S_Lag_p3"],
                "S_cell_linear_ub": r["S_M1_r2"],
                "A_sphere": r["A_sphere"],
                "Q_iso": r["Q_iso"],
                "mean_faces": r["mean_faces"],
                "cell_types_summary": ", ".join(f"{v} × {k}" for k, v in sorted(r["zp_hist"].items())),
                "opus_verified": False,
                "verification_doc": None,
                "mesh_cells_json": r["mesh_cells_json"],
                "geom_audit_json": r["geom_audit_json"],
                "convergence_m1": r["evolver_m1_levels"],
                "notes": f"Spec S3 candidate; S_Lag={r['S_Lag']:.6f}, dRelax={r['delta_relax']:.6f}, has_F13={r['has_f13']}, gon={r['face_gon_hist']}.",
            }
            (CAND_RES_DIR / f"{r['id']}.json").write_text(json.dumps(cand_meta, indent=2))

    # Summary JSON
    summary = {
        "spec_id": "S3",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "total_runtime_sec": round(time.time() - t_start, 2),
        "regime_a_distinct_topologies": len(basins_a),
        "regime_b_distinct_topologies": len(basins_b),
        "regime_a_small_n_frontier": {
            str(N): [
                {k: v for k, v in r.items() if k not in ("frac_sites", "periods")}
                for r in sorted([x for x in basins_a.values() if x["N"] == N], key=lambda x: x["S_Lag"])[:5]
            ]
            for N in ns_a
        },
        "regime_b_top_25": [
            {k: v for k, v in r.items() if k not in ("frac_sites", "periods")}
            for r in top_b[:25]
        ],
        "se_evaluated_candidates": se_results,
    }
    out_json = RESULTS_DIR / "S3_global_discovery_results.json"
    out_json.write_text(json.dumps(summary, indent=2))
    print(f"\n=== Spec S3 Complete in {summary['total_runtime_sec']}s | Results -> {out_json} ===")
    print("Top 10 SE-Evaluated Topologies:")
    for r in se_results[:10]:
        print(
            f"  {r['id']:28s} | N={r['n_cells']:2d} | S_Lag={r['S_Lag']:.6f} | S_p3={r['S_Lag_p3']:.7f} | "
            f"dRelax={r['delta_relax']:.6f} | F13={r['has_f13']} | Z={r['zp_hist']}"
        )


if __name__ == "__main__":
    main()
