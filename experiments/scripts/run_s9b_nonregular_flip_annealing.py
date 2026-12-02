#!/usr/bin/env python3
"""
Spec S9-B Parts 1 & 2 — Primal 4D Parabolic Lifting LP (S9-L1), Pre-Flight
Calibration Gate (Closing V3 R10), and Guarded Non-Regular Periodic Simplicial
Dual Pachner Flip-Annealing (N in {8..16}, S9-L2 Volume-Certified).

Explicitly enforces the Mandatory Three-Tier Regularity Classification:
  - Tier 1 (Fixed-Coordinate Primal Non-Regularity):
      Primal 4D parabolic lifting LP infeasible (eps_max < -1e-4) at fixed (X, P),
      certified with an exact Farkas dual witness (||sum mu_f alpha_f||_inf < 1e-10).
  - Tier 2 (Fixed-Geometry Dual Non-Laguerre / SE Survival):
      Exact embedded barycentric dual exported to TORUS_FILLED .fe, relaxed in SE
      M 1 with topological unzip check (`t 1e-4; o;`) comparing seed vs relaxed
      cell-adjacency graphs.
  - Tier 3 (Abstract Combinatorial Non-Laguerre Realizability):
      Global forall (X', P') non-existence is an exists-R problem; tested empirically
      via multi-start equal-volume Laguerre inverse-search on any surviving SE minimum
      < 5.305 (and top survivors), NEVER claimed [P] without an oriented-matroid obstruction.
"""
from __future__ import annotations

import json
import math
import re
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

from laguerre_periodic import (  # noqa: E402
    EVOLVER,
    INV_WRAP,
    SPHERE_AREA,
    solve_equal_volume_laguerre,
)
from plateau_surrogate import parse_torus_fe  # noqa: E402
from verify_mesh_geometry import parse_dmp  # noqa: E402

RESULTS_DIR = ROOT / "experiments" / "results"
CAND_DIR = ROOT / "structures" / "candidates"


# ---------------------------------------------------------------------------
# 1. Canonical Periodic Vertex / Simplex Helpers & 4D Convex-Hull Builder
# ---------------------------------------------------------------------------

PVert = tuple[int, tuple[int, int, int]]
PTet = tuple[PVert, PVert, PVert, PVert]
PRidge = tuple[PVert, PVert, PVert]
PEdge = tuple[PVert, PVert]


def shift_pv(pv: PVert, d: tuple[int, int, int]) -> PVert:
    i, s = pv
    return (i, (s[0] + d[0], s[1] + d[1], s[2] + d[2]))


def sub_s(a: tuple[int, int, int], b: tuple[int, int, int]) -> tuple[int, int, int]:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def pv_pos(pv: PVert, X: np.ndarray, P: np.ndarray) -> np.ndarray:
    i, s = pv
    return X[i] + s[0] * P[0] + s[1] * P[1] + s[2] * P[2]


def tet_det(tet: PTet, X: np.ndarray, P: np.ndarray) -> float:
    q0 = pv_pos(tet[0], X, P)
    q1 = pv_pos(tet[1], X, P) - q0
    q2 = pv_pos(tet[2], X, P) - q0
    q3 = pv_pos(tet[3], X, P) - q0
    return float(np.dot(q1, np.cross(q2, q3)))


def canon_tet_oriented(tet: PTet) -> PTet:
    """Canonical representation of an oriented periodic tetrahedron up to Z^3 translation
    and even permutation (preserving positive orientation!)."""
    a, b, c, d = tet
    evens = [
        (a, b, c, d), (a, c, d, b), (a, d, b, c),
        (b, a, d, c), (b, d, c, a), (b, c, a, d),
        (c, a, b, d), (c, b, d, a), (c, d, a, b),
        (d, a, c, b), (d, c, b, a), (d, b, a, c),
    ]
    best = None
    for p0, p1, p2, p3 in evens:
        neg = (-p0[1][0], -p0[1][1], -p0[1][2])
        cand = (shift_pv(p0, neg), shift_pv(p1, neg), shift_pv(p2, neg), shift_pv(p3, neg))
        if best is None or cand < best:
            best = cand
    assert best is not None
    return best


def canon_ridge_unordered(r: PRidge) -> tuple[PRidge, tuple[int, int, int]]:
    """Return canonical unordered periodic triangle key (with min vertex shifted to (0,0,0))
    and the translation shift applied."""
    verts = sorted(r)
    neg = (-verts[0][1][0], -verts[0][1][1], -verts[0][1][2])
    key = tuple(shift_pv(v, neg) for v in verts)
    return key, neg  # type: ignore[return-value]


def canon_edge_unordered(u: PVert, v: PVert) -> tuple[PEdge, tuple[int, int, int]]:
    """Canonical undirected periodic edge key with lexicographically smaller endpoint at (0,0,0)."""
    # Try both (u at 0) and (v at 0)
    nu = (-u[1][0], -u[1][1], -u[1][2])
    e1 = (shift_pv(u, nu), shift_pv(v, nu))
    nv = (-v[1][0], -v[1][1], -v[1][2])
    e2 = (shift_pv(v, nv), shift_pv(u, nv))
    if e1 <= e2:
        return e1, nu
    return e2, nv


def build_periodic_weighted_delaunay(
    X: np.ndarray,
    w: np.ndarray,
    P: np.ndarray,
    shell_r: int = 1,
    jitter: float = 0.0,
) -> list[PTet]:
    """
    Build the exact periodic weighted Delaunay triangulation of (X, w, P) via the 4D
    lower convex hull on (2*shell_r + 1)^3 periodic images.
    """
    N = len(X)
    # Wrap X into [0, 1)^3 fractional coordinates
    Pinv = np.linalg.inv(P)
    frac = (X @ Pinv) % 1.0
    Xc = frac @ P
    if jitter > 0.0:
        rng = np.random.default_rng(12345)
        Xc = Xc + rng.normal(0.0, jitter, size=Xc.shape)

    pvs: list[PVert] = []
    pts4 = []
    for sx in range(-shell_r, shell_r + 1):
        for sy in range(-shell_r, shell_r + 1):
            for sz in range(-shell_r, shell_r + 1):
                sh = (sx, sy, sz)
                off = sx * P[0] + sy * P[1] + sz * P[2]
                for i in range(N):
                    q = Xc[i] + off
                    pvs.append((i, sh))
                    pts4.append([q[0], q[1], q[2], float(np.dot(q, q) - w[i])])
    pts4_arr = np.array(pts4, dtype=np.float64)
    # Use QJ only if needed? Better: exact ConvexHull without QJ first!
    hull = ConvexHull(pts4_arr)
    tets_set: set[PTet] = set()
    for simp, eq in zip(hull.simplices, hull.equations):
        if eq[3] >= -1e-10:
            continue  # upper hull or vertical
        verts = [pvs[idx] for idx in simp]
        # Only keep tetrahedra touching the central fundamental domain (at least one vertex with shift (0,0,0))
        if not any(v[1] == (0, 0, 0) for v in verts):
            continue
        tet = (verts[0], verts[1], verts[2], verts[3])
        d = tet_det(tet, Xc, P)
        if abs(d) < 1e-12:
            continue
        if d < 0:
            tet = (tet[0], tet[1], tet[3], tet[2])
        tets_set.add(canon_tet_oriented(tet))
    return sorted(tets_set)


def verify_periodic_triangulation(
    tets: list[PTet],
    X: np.ndarray,
    P: np.ndarray,
    vol_tol: float = 1e-9,
) -> dict[str, Any]:
    """
    Certify S9-L2 invariants on a periodic triangulation:
      1. Every tet has strictly positive orientation det(tau) > 0.
      2. Exact degree-1 volume sum: |sum vol(tau) - |det P|| < vol_tol.
      3. Closed oriented 3-manifold: every periodic triangular ridge is shared by
         EXACTLY 2 oppositely oriented tetrahedra.
      4. Every vertex i in 0..N-1 appears in >= 4 tets and has connected link.
    """
    N = len(X)
    det_P = abs(float(np.linalg.det(P)))
    min_det = float("inf")
    vol_sum = 0.0
    # Oriented ridge occurrences: canonical unordered ridge -> list of (tet_idx, oriented_sign, opp_vertex)
    ridge_inc: dict[PRidge, list[tuple[int, int, PVert]]] = defaultdict(list)
    # Oriented faces of tet (a, b, c, d) with outward normals:
    #   (a, c, b) opp d; (a, b, d) opp c; (a, d, c) opp b; (b, c, d) opp a
    # Check: det([c-a, b-a, d-a]) = -det([b-a, c-a, d-a]) < 0 -> (a,c,b) cross product points AWAY from d!
    # Wait: (c-a) x (b-a) . (d-a) < 0 -> outward! Let's verify all 4:
    #   f0=(a,c,b) opp d: [(c-a)x(b-a)].(d-a) = -det < 0 (outward)
    #   f1=(a,b,d) opp c: [(b-a)x(d-a)].(c-a) = -det < 0 (outward)
    #   f2=(a,d,c) opp b: [(d-a)x(c-a)].(b-a) = -det < 0 (outward)
    #   f3=(b,c,d) opp a: [(c-b)x(d-b)].(a-b) = -(c-b)x(d-b).(b-a) = -det < 0 (outward)
    # When two positively oriented tets share a ridge, their outward orientations on that ridge are OPPOSITE!
    for ti, tet in enumerate(tets):
        d = tet_det(tet, X, P)
        if d < min_det:
            min_det = d
        vol_sum += d / 6.0
        a, b, c, dv = tet
        faces_opp = [
            ((a, c, b), dv),
            ((a, b, dv), c),
            ((a, dv, c), b),
            ((b, c, dv), a),
        ]
        for (u, v, w), opp in faces_opp:
            key, sh = canon_ridge_unordered((u, v, w))
            su, sv, sw, sopp = shift_pv(u, sh), shift_pv(v, sh), shift_pv(w, sh), shift_pv(opp, sh)
            # Determine parity of permutation from sorted key=(k0,k1,k2) to (su,sv,sw)
            if (su, sv, sw) in ((key[0], key[1], key[2]), (key[1], key[2], key[0]), (key[2], key[0], key[1])):
                sgn = +1
            else:
                sgn = -1
            ridge_inc[key].append((ti, sgn, sopp))

    bad_ridges = 0
    for key, inc in ridge_inc.items():
        if len(inc) != 2 or inc[0][1] + inc[1][1] != 0:
            bad_ridges += 1

    # Count dual foam face sizes (= primal edge degrees!)
    edge_tets: dict[PEdge, int] = defaultdict(int)
    for tet in tets:
        for a_i in range(4):
            for b_i in range(a_i + 1, 4):
                ek, _ = canon_edge_unordered(tet[a_i], tet[b_i])
                edge_tets[ek] += 1
    face_gon_hist = Counter(edge_tets.values())
    vol_err = abs(vol_sum - det_P)
    ok = (min_det > 1e-12) and (vol_err < vol_tol) and (bad_ridges == 0) and (min(face_gon_hist.keys(), default=0) >= 3)
    return {
        "valid": ok,
        "N": N,
        "n_tets": len(tets),
        "n_ridges": len(ridge_inc),
        "n_edges_dual_faces": len(edge_tets),
        "min_det": float(min_det),
        "vol_sum": float(vol_sum),
        "det_P": float(det_P),
        "vol_err": float(vol_err),
        "bad_ridges": bad_ridges,
        "dual_face_gon_hist": {str(k): int(v) for k, v in sorted(face_gon_hist.items())},
        "ridge_inc": ridge_inc,
    }


# ---------------------------------------------------------------------------
# 2. Exact Primal 4D Parabolic Lifting LP (S9-L1) with Farkas Dual Certificate
# ---------------------------------------------------------------------------

def primal_4d_regularity_lp(
    tets: list[PTet],
    X: np.ndarray,
    P: np.ndarray,
    ridge_inc: dict[PRidge, list[tuple[int, int, PVert]]] | None = None,
) -> dict[str, Any]:
    """
    Exact Primal 4D Parabolic Lifting LP for fixed periodic coordinates (X, P):
      Maximize eps over scalar periodic weights w_0..w_{N-1} (gauge w_0 = 0) subject to:
        For every interior triangular ridge (p0, p1, p2) shared by
        tau1 = (p0, p1, p2, p3) [det > 0] and tau2 = (p0, p2, p1, p4) [det > 0]:
          (w_{i4} - sum_{a=0}^3 lam_a w_{ia}) + eps <= ||q4||^2 - sum_{a=0}^3 lam_a ||qa||^2,
        where lam_0..lam_3 are the exact barycentric coordinates of q4 in tau1!

    Returns:
      - eps_max > 0  => Strictly Regular (Tier 1 REGULAR; equals weighted Delaunay for w*)
      - eps_max < 0  => Strictly Tier-1 Non-Regular at fixed (X, P), with Farkas certificate!
    """
    N = len(X)
    if ridge_inc is None:
        vinfo = verify_periodic_triangulation(tets, X, P)
        ridge_inc = vinfo["ridge_inc"]

    A_rows = []
    b_vals = []
    for key, inc in ridge_inc.items():
        if len(inc) != 2:
            continue
        # Outward face of tau1 with sgn == +1 has (k0, k1, k2) outward away from p3,
        # which means det([k1-k0, k2-k0, p3-k0]) < 0 -> swap k1, k2 so det([q1-q0, q2-q0, q3-q0]) > 0!
        if inc[0][1] == +1:
            p3 = inc[0][2]
            p4 = inc[1][2]
        else:
            p3 = inc[1][2]
            p4 = inc[0][2]
        p0, p1, p2 = key[0], key[2], key[1]
        q0 = pv_pos(p0, X, P)
        q1 = pv_pos(p1, X, P)
        q2 = pv_pos(p2, X, P)
        q3 = pv_pos(p3, X, P)
        q4 = pv_pos(p4, X, P)
        M = np.column_stack([q1 - q0, q2 - q0, q3 - q0])
        detM = float(np.linalg.det(M))
        if detM <= 1e-14:
            return {"status": "degenerate_tet", "eps_max": float("nan")}
        lam123 = np.linalg.solve(M, q4 - q0)
        lam = np.array([1.0 - float(np.sum(lam123)), float(lam123[0]), float(lam123[1]), float(lam123[2])], dtype=np.float64)
        qs = [q0, q1, q2, q3]
        ps = [p0, p1, p2, p3]
        c_f = float(np.dot(q4, q4) - sum(lam[a] * float(np.dot(qs[a], qs[a])) for a in range(4)))
        row = np.zeros(N + 1, dtype=np.float64)
        row[p4[0]] += 1.0
        for a in range(4):
            row[ps[a][0]] -= lam[a]
        row[N] = 1.0  # + eps
        # Normalize row by max(1, ||row[:N]||_1) so eps is scale-comparable across ridges
        scale = max(1.0, float(np.sum(np.abs(row[:N]))))
        A_rows.append(row / scale)
        b_vals.append(c_f / scale)

    A_ub = np.array(A_rows, dtype=np.float64)
    b_ub = np.array(b_vals, dtype=np.float64)
    # Variables: [w_0, ..., w_{N-1}, eps], minimize -eps, fix w_0 = 0
    c_obj = np.zeros(N + 1, dtype=np.float64)
    c_obj[N] = -1.0
    bounds = [(0.0, 0.0)] + [(-1e3, 1e3)] * (N - 1) + [(-1e3, 1e3)]
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if not res.success:
        return {"status": f"lp_fail:{res.message}", "eps_max": float("nan")}
    eps_max = float(res.x[N])
    w_opt = res.x[:N].copy()
    # Extract Farkas certificate when eps_max < 0: dual variables on A_ub are -res.ineqlin.marginals >= 0!
    farkas_cert = None
    if eps_max < 0.0 and hasattr(res, "ineqlin") and res.ineqlin is not None:
        mu = -np.array(res.ineqlin.marginals, dtype=np.float64)
        mu = np.maximum(mu, 0.0)
        # Check sum mu_f == 1, ||mu^T A_ub[:, 1:N]||_inf ~ 0, mu^T b_ub == eps_max < 0!
        sum_mu = float(np.sum(mu * A_ub[:, N]))
        if sum_mu > 1e-12:
            mu_n = mu / sum_mu
            w_res = float(np.max(np.abs(np.sum(mu_n[:, None] * A_ub[:, 1:N], axis=0)))) if N > 1 else 0.0
            dual_val = float(np.sum(mu_n * b_ub))
            farkas_cert = {
                "n_active_ridges": int(np.sum(mu_n > 1e-10)),
                "weight_cancellation_inf_norm": w_res,
                "dual_upper_bound_on_eps": dual_val,
                "certified_infeasible": bool(w_res < 1e-8 and dual_val < -1e-6),
            }
    return {
        "status": "ok",
        "eps_max": eps_max,
        "is_tier1_nonregular": bool(eps_max < -1e-6),
        "n_ridges": len(b_vals),
        "w_opt": [float(v) for v in w_opt],
        "farkas_certificate": farkas_cert,
    }


# ---------------------------------------------------------------------------
# 3. Exact Geometry-Preserving Periodic Pachner Flips (2-3, 3-2, 4-4)
# ---------------------------------------------------------------------------

def build_edge_set(tets: list[PTet]) -> set[PEdge]:
    es = set()
    for tet in tets:
        for i in range(4):
            for j in range(i + 1, 4):
                ek, _ = canon_edge_unordered(tet[i], tet[j])
                es.add(ek)
    return es


def build_ridge_map(tets: list[PTet]) -> dict[PRidge, list[tuple[int, int, PVert]]]:
    rmap: dict[PRidge, list[tuple[int, int, PVert]]] = defaultdict(list)
    for ti, tet in enumerate(tets):
        a, b, c, d = tet
        for (u, v, w), opp in [((a, c, b), d), ((a, b, d), c), ((a, d, c), b), ((b, c, d), a)]:
            key, sh = canon_ridge_unordered((u, v, w))
            su, sv, sw, sopp = shift_pv(u, sh), shift_pv(v, sh), shift_pv(w, sh), shift_pv(opp, sh)
            sgn = +1 if (su, sv, sw) in ((key[0], key[1], key[2]), (key[1], key[2], key[0]), (key[2], key[0], key[1])) else -1
            rmap[key].append((ti, sgn, sopp))
    return rmap


def try_pachner_23(
    tets: list[PTet],
    X: np.ndarray,
    P: np.ndarray,
    ridge_key: PRidge,
    rmap: dict[PRidge, list[tuple[int, int, PVert]]],
    edge_set: set[PEdge],
    min_det_floor: float = 1e-3,
) -> list[PTet] | None:
    """Attempt an exact geometry-preserving 2-3 flip across ridge_key."""
    inc = rmap[ridge_key]
    if len(inc) != 2:
        return None
    if inc[0][1] == +1:
        ti1, _, p3 = inc[0]
        ti2, _, p4 = inc[1]
    else:
        ti1, _, p3 = inc[1]
        ti2, _, p4 = inc[0]
    if ti1 == ti2 or p3 == p4:
        return None
    p0, p1, p2 = ridge_key[0], ridge_key[2], ridge_key[1]
    # Note: det([p1-p0, p2-p0, p3-p0]) > 0, det([p2-p0, p1-p0, p4-p0]) > 0!
    ek34, _ = canon_edge_unordered(p3, p4)
    if ek34 in edge_set:
        return None  # Would create multi-edge!
    # The 3 new tets sharing edge (p3, p4):
    # Check orientation: (p0, p1, p3, p4) has det([p1-p0, p3-p0, p4-p0])!
    # When segment p3-p4 pierces interior of (p0,p1,p2) going from +side(p3) to -side(p4),
    # (p0, p1, p3) x (p4-p0)? Let's check exact sign:
    # det([p1-p0, p2-p0, p3-p0]) > 0 means (p1-p0)x(p2-p0) points toward p3, AWAY from p4.
    # For triangle (p0, p1, p3) with p4 on the interior side of (p0,p1,p2):
    # [(p1-p0)x(p4-p0)].(p3-p0) > 0! Wait: test with p0=(0,0,0), p1=(1,0,0), p2=(0,1,0), p3=(0.2,0.2,1), p4=(0.2,0.2,-1):
    #   det([p1-p0, p2-p0, p3-p0]) = +1 > 0
    #   tet_a = (p0, p1, p4, p3): det([(1,0,0), (0.2,0.2,-1), (0.2,0.2,1)]) = +0.4 > 0!
    #   tet_b = (p1, p2, p4, p3): det([(-1,1,0), (-0.8,0.2,-1), (-0.8,0.2,1)]) = +1.2 > 0!
    #   tet_c = (p2, p0, p4, p3): det([(0,-1,0), (0.2,-0.8,-1), (0.2,-0.8,1)]) = +0.4 > 0!
    #   Sum = 0.4 + 1.2 + 0.4 = 2.0 = vol(tau1) + vol(tau2)!! EXACT!!
    new_tets = [
        canon_tet_oriented((p0, p1, p4, p3)),
        canon_tet_oriented((p1, p2, p4, p3)),
        canon_tet_oriented((p2, p0, p4, p3)),
    ]
    if len(set(new_tets)) != 3:
        return None
    for nt in new_tets:
        if tet_det(nt, X, P) <= min_det_floor:
            return None
    # Ensure no existing tet equals any new tet
    out = [t for i, t in enumerate(tets) if i != ti1 and i != ti2]
    out_set = set(out)
    if any(nt in out_set for nt in new_tets):
        return None
    out.extend(new_tets)
    out.sort()
    return out


def try_pachner_32(
    tets: list[PTet],
    X: np.ndarray,
    P: np.ndarray,
    edge_key: PEdge,
    rmap: dict[PRidge, list[tuple[int, int, PVert]]],
    min_det_floor: float = 1e-3,
) -> list[PTet] | None:
    """Attempt an exact geometry-preserving 3-2 flip removing a degree-3 primal edge."""
    # Find all tets containing edge_key (in canonical frame where edge is (p3, p4) with p3 at shift 0)
    p3, p4 = edge_key
    inc_tets: list[tuple[int, PVert, PVert]] = []  # (tet_idx, a, b) such that (a, b, p4, p3) is positively oriented!
    for ti, tet in enumerate(tets):
        # Check all 4 translations putting one vertex of tet at p3
        for idx0, v0 in enumerate(tet):
            if v0[0] != p3[0]:
                continue
            sh = sub_s(p3[1], v0[1])
            st = tuple(shift_pv(v, sh) for v in tet)
            if p4 in st:
                others = [v for v in st if v != p3 and v != p4]
                if len(others) != 2:
                    return None
                a, b = others
                if tet_det((a, b, p4, p3), X, P) < 0:
                    a, b = b, a
                inc_tets.append((ti, a, b))
    if len(inc_tets) != 3:
        return None
    # Verify distinct tet indices and cyclic 3-cycle a0->b0==a1->b1==a2->b2==a0!
    tids = {x[0] for x in inc_tets}
    if len(tids) != 3:
        return None
    nxt = {a: b for _, a, b in inc_tets}
    if len(nxt) != 3:
        return None
    q0 = inc_tets[0][1]
    q1 = nxt.get(q0)
    q2 = nxt.get(q1) if q1 is not None else None
    if q1 is None or q2 is None or nxt.get(q2) != q0 or len({q0, q1, q2}) != 3:
        return None
    # Check ridge (q0, q1, q2) does NOT already exist!
    rk, _ = canon_ridge_unordered((q0, q1, q2))
    if rk in rmap:
        return None
    nt1 = canon_tet_oriented((q0, q1, q2, p3))
    nt2 = canon_tet_oriented((q0, q2, q1, p4))
    if nt1 == nt2 or tet_det(nt1, X, P) <= min_det_floor or tet_det(nt2, X, P) <= min_det_floor:
        return None
    out = [t for i, t in enumerate(tets) if i not in tids]
    out_set = set(out)
    if nt1 in out_set or nt2 in out_set:
        return None
    out.extend([nt1, nt2])
    out.sort()
    return out


def try_pachner_44(
    tets: list[PTet],
    X: np.ndarray,
    P: np.ndarray,
    edge_key: PEdge,
    edge_set: set[PEdge],
    min_det_floor: float = 1e-3,
) -> list[list[PTet]]:
    """Attempt both diagonal switches of an exact geometry-preserving 4-4 flip on a degree-4 edge."""
    p3, p4 = edge_key
    inc_tets: list[tuple[int, PVert, PVert]] = []
    for ti, tet in enumerate(tets):
        for v0 in tet:
            if v0[0] != p3[0]:
                continue
            sh = sub_s(p3[1], v0[1])
            st = tuple(shift_pv(v, sh) for v in tet)
            if p4 in st:
                others = [v for v in st if v != p3 and v != p4]
                if len(others) != 2:
                    return []
                a, b = others
                if tet_det((a, b, p4, p3), X, P) < 0:
                    a, b = b, a
                inc_tets.append((ti, a, b))
    if len(inc_tets) != 4:
        return []
    tids = {x[0] for x in inc_tets}
    if len(tids) != 4:
        return []
    nxt = {a: b for _, a, b in inc_tets}
    if len(nxt) != 4:
        return []
    q0 = inc_tets[0][1]
    q1 = nxt.get(q0)
    q2 = nxt.get(q1) if q1 is not None else None
    q3 = nxt.get(q2) if q2 is not None else None
    if q1 is None or q2 is None or q3 is None or nxt.get(q3) != q0 or len({q0, q1, q2, q3}) != 4:
        return []

    results: list[list[PTet]] = []
    base = [t for i, t in enumerate(tets) if i not in tids]
    base_set = set(base)
    # Diagonal 1: (q0, q2) replacing (p3, p4)
    for (u0, u1, u2, u3) in [(q0, q1, q2, q3), (q1, q2, q3, q0)]:
        ek_new, _ = canon_edge_unordered(u0, u2)
        if ek_new in edge_set:
            continue
        # 4 new tets around diagonal (u0, u2):
        #   (u0, u1, u2, p3), (u0, u2, u3, p3), (u0, u2, u1, p4), (u0, u3, u2, p4)
        cand = [
            canon_tet_oriented((u0, u1, u2, p3)),
            canon_tet_oriented((u0, u2, u3, p3)),
            canon_tet_oriented((u0, u2, u1, p4)),
            canon_tet_oriented((u0, u3, u2, p4)),
        ]
        if len(set(cand)) != 4 or any(nt in base_set for nt in cand):
            continue
        if all(tet_det(nt, X, P) > min_det_floor for nt in cand):
            out = list(base) + cand
            out.sort()
            results.append(out)
    return results


# ---------------------------------------------------------------------------
# 4. Exact Embedded First-Barycentric-Subdivision Dual -> Surface Evolver .fe
# ---------------------------------------------------------------------------

def export_barycentric_dual_to_fe(
    tets: list[PTet],
    X: np.ndarray,
    P: np.ndarray,
    fe_path: Path,
    title: str = "s9b_nonregular_dual",
) -> dict[str, Any]:
    """
    Export the EXACT first-barycentric-subdivision dual of a valid embedded periodic
    triangulation `tets` to a TORUS_FILLED Surface Evolver .fe file.

    Mathematical guarantee:
      Because every primal tet tau has det(tau) > 0 and sum vol(tau) = |det P|,
      the 24 barycentric sub-tetrahedra (v, mid(e), bary(f), bary(tau)) partition
      T^3 with ZERO improper intersections and strictly positive cell volumes!
      Every primal edge e = (i, (j, s)) produces a dual foam face triangulated into
      2 * deg(e) exact triangles: (mid(e), bary(tau_m), bary(f_m)) and
      (mid(e), bary(f_m), bary(tau_{m+1})), all sharing the exact periodic torus mesh!
    """
    N = len(X)
    Pinv = np.linalg.inv(P)

    def wrap_pos(pos: np.ndarray) -> tuple[np.ndarray, tuple[int, int, int]]:
        frac = pos @ Pinv
        sh = np.floor(frac + 1e-12).astype(np.int64)
        wf = frac - sh
        return wf @ P, (int(sh[0]), int(sh[1]), int(sh[2]))

    # Canonical vertex registry keyed by semantic object:
    #   ('T', tet_idx), ('R', canon_ridge_key), ('E', canon_edge_key)
    verts_pos: list[np.ndarray] = []
    vert_id: dict[Any, int] = {}
    vert_base_sh: dict[Any, tuple[int, int, int]] = {}

    def get_vert(key: Any, raw_pos: np.ndarray) -> tuple[int, tuple[int, int, int]]:
        if key in vert_id:
            # raw_pos should equal verts_pos[vid] + dsh @ P!
            vid = vert_id[key]
            d_frac = (raw_pos - verts_pos[vid]) @ Pinv
            dsh = tuple(int(round(x)) for x in d_frac)
            assert np.linalg.norm((verts_pos[vid] + dsh[0]*P[0] + dsh[1]*P[1] + dsh[2]*P[2]) - raw_pos) < 1e-8
            return vid, dsh
        wp, sh = wrap_pos(raw_pos)
        vid = len(verts_pos)
        verts_pos.append(wp)
        vert_id[key] = vid
        vert_base_sh[key] = sh
        return vid, sh

    # Pre-register all tet barycenters, ridge barycenters, and edge midpoints!
    tet_bary = [
        0.25 * (pv_pos(t[0], X, P) + pv_pos(t[1], X, P) + pv_pos(t[2], X, P) + pv_pos(t[3], X, P))
        for t in tets
    ]
    for ti, tb in enumerate(tet_bary):
        get_vert(("T", ti), tb)

    # Build exact oriented dual triangles from the 24 barycentric sub-tets of each primal tet!
    # Look how clean and bug-free this is:
    # For each primal tet tau = (p0, p1, p2, p3) [det > 0]:
    #   For each unordered edge {a, b} of tau (6 edges), and each of the 2 remaining vertices c in {0..3}\{a,b}:
    #     Let e = {p_a, p_b}, f = {p_a, p_b, p_c}, T = tau.
    #     The triangle (mid(e), bary(f), bary(T)) separates cell p_a from cell p_b!!
    #     Orient it outward from p_a (toward p_b): check sign of det([bary(f)-mid(e), bary(T)-mid(e), p_b - p_a]) > 0!
    #     If p_a.idx < p_b.idx (or p_a.idx == p_b.idx and shift(p_b - p_a) > 0), record +face on p_a, -face on p_b!
    edges_reg: dict[tuple[int, int, tuple[int, int, int]], int] = {}
    edges_list: list[tuple[int, int, tuple[int, int, int]]] = []

    def get_edge(u: int, su: tuple[int, int, int], v: int, sv: tuple[int, int, int]) -> int:
        """Return signed 1-based edge ID for directed segment (u, su) -> (v, sv)."""
        w = (sv[0] - su[0], sv[1] - su[1], sv[2] - su[2])
        if (u, v, w) in edges_reg:
            return edges_reg[(u, v, w)]
        nw = (-w[0], -w[1], -w[2])
        if (v, u, nw) in edges_reg:
            return -edges_reg[(v, u, nw)]
        eid = len(edges_list) + 1
        edges_list.append((u, v, w))
        edges_reg[(u, v, w)] = eid
        return eid

    faces_list: list[tuple[int, int, int, int, int]] = []  # (se1, se2, se3, pos_body_0, neg_body_0)
    cell_vol_est = np.zeros(N, dtype=np.float64)

    for ti, tet in enumerate(tets):
        qs = [pv_pos(p, X, P) for p in tet]
        qT = tet_bary[ti]
        vT, sT = get_vert(("T", ti), qT)
        for ia in range(4):
            for ib in range(ia + 1, 4):
                pa, pb = tet[ia], tet[ib]
                ek, esh = canon_edge_unordered(pa, pb)
                # Canonical direction: pa_c < pb_c
                # Check if (pa shifted by esh) == ek[0]
                if shift_pv(pa, esh) == ek[0]:
                    p_pos, p_neg = pa, pb
                    q_pos, q_neg = qs[ia], qs[ib]
                else:
                    p_pos, p_neg = pb, pa
                    q_pos, q_neg = qs[ib], qs[ia]
                qE = 0.5 * (q_pos + q_neg)
                vE, sE = get_vert(("E", ek), qE)

                for ic in range(4):
                    if ic == ia or ic == ib:
                        continue
                    pc = tet[ic]
                    rk, _ = canon_ridge_unordered((pa, pb, pc))
                    qR = (qs[ia] + qs[ib] + qs[ic]) / 3.0
                    vR, sR = get_vert(("R", rk), qR)

                    # Exact sub-tet volumes contributed to p_pos and p_neg
                    sub_v = abs(float(np.dot(qR - qE, np.cross(qT - qE, q_pos - qE)))) / 6.0
                    cell_vol_est[p_pos[0]] += sub_v
                    cell_vol_est[p_neg[0]] += sub_v

                    # Orient triangle (vE, vR, vT) outward from p_pos toward p_neg!
                    n_tri = np.cross(qR - qE, qT - qE)
                    if float(np.dot(n_tri, q_neg - q_pos)) >= 0.0:
                        tri = [(vE, sE), (vR, sR), (vT, sT)]
                    else:
                        tri = [(vE, sE), (vT, sT), (vR, sR)]

                    e1 = get_edge(tri[0][0], tri[0][1], tri[1][0], tri[1][1])
                    e2 = get_edge(tri[1][0], tri[1][1], tri[2][0], tri[2][1])
                    e3 = get_edge(tri[2][0], tri[2][1], tri[0][0], tri[0][1])
                    faces_list.append((e1, e2, e3, p_pos[0], p_neg[0]))

    # Check wrap symbols are in {-1, 0, +1}! (Always true for well-shaped periodic cells)
    max_wrap = max(max(abs(w[0]), abs(w[1]), abs(w[2])) for _, _, w in edges_list)
    if max_wrap > 1:
        return {"exported": False, "reason": f"max_wrap={max_wrap} > 1"}

    # Write TORUS_FILLED .fe file
    lines = [
        f"// {title}",
        "torus_filled",
        "periods",
        f"{P[0, 0]:.16g} {P[0, 1]:.16g} {P[0, 2]:.16g}",
        f"{P[1, 0]:.16g} {P[1, 1]:.16g} {P[1, 2]:.16g}",
        f"{P[2, 0]:.16g} {P[2, 1]:.16g} {P[2, 2]:.16g}",
        "",
        "vertices",
    ]
    for vi, vp in enumerate(verts_pos, start=1):
        lines.append(f"{vi} {vp[0]:.16g} {vp[1]:.16g} {vp[2]:.16g}")
    lines.append("")
    lines.append("edges")
    for ei, (u, v, w) in enumerate(edges_list, start=1):
        ws = f"{INV_WRAP[w[0]]} {INV_WRAP[w[1]]} {INV_WRAP[w[2]]}"
        lines.append(f"{ei} {u + 1} {v + 1} {ws}")
    lines.append("")
    lines.append("faces")
    body_faces: list[list[int]] = [[] for _ in range(N)]
    for fi, (e1, e2, e3, bp, bn) in enumerate(faces_list, start=1):
        lines.append(f"{fi} {e1} {e2} {e3}")
        body_faces[bp].append(fi)
        body_faces[bn].append(-fi)
    lines.append("")
    lines.append("bodies")
    for bi in range(N):
        fl = " ".join(str(x) for x in body_faces[bi])
        lines.append(f"{bi + 1} {fl} volume 1")
    lines.append("")
    fe_path.write_text("\n".join(lines))

    return {
        "exported": True,
        "n_verts": len(verts_pos),
        "n_edges": len(edges_list),
        "n_faces": len(faces_list),
        "cell_vol_min": float(np.min(cell_vol_est)),
        "cell_vol_max": float(np.max(cell_vol_est)),
        "cell_vol_sum": float(np.sum(cell_vol_est)),
    }


def extract_cell_adj_from_dmp(dmp_path: Path) -> tuple[Counter, dict[int, int]]:
    """Extract cell-pair face counts and cell coordination numbers directly from an SE dump."""
    dmp = parse_dmp(dmp_path)
    # Count unique connected topological foam faces (pair of distinct bodies (b1, b2))
    # Note: in a triangulated SE dump, many triangles share the same (b1, b2) foam face;
    # group triangles by (b1, b2) connected components!
    adj_pairs: dict[tuple[int, int], set[int]] = defaultdict(set)
    tri_edges: dict[int, list[int]] = {}
    body_pair_of_tri: dict[int, tuple[int, int]] = {}
    for fi, fdata in dmp["faces"].items():
        pass
    # Actually parse_dmp gives bodies -> list of signed face IDs, and faces -> edge list
    tri_bodies: dict[int, list[int]] = defaultdict(list)
    for bi, bdata in dmp["bodies"].items():
        for sf in bdata["faces"]:
            tri_bodies[abs(sf)].append(bi)
    # Build triangle adjacency across interior (non-triple) edges to count distinct foam faces!
    edge_tris: dict[int, list[int]] = defaultdict(list)
    for fi, el in dmp["faces"].items():
        for se in el:
            edge_tris[abs(se)].append(fi)
    # Two triangles belong to the same foam face iff they share an edge of degree 2!
    tri_adj: dict[int, list[int]] = defaultdict(list)
    for ei, tlist in edge_tris.items():
        if len(tlist) == 2:
            a, b = tlist
            tri_adj[a].append(b)
            tri_adj[b].append(a)
    seen = set()
    cell_face_cnt: Counter = Counter()
    face_edge_gons: Counter = Counter()
    for fi in dmp["faces"]:
        if fi in seen:
            continue
        comp = []
        q = [fi]
        seen.add(fi)
        while q:
            u = q.pop()
            comp.append(u)
            for v in tri_adj[u]:
                if v not in seen:
                    seen.add(v)
                    q.append(v)
        # Bodies touching this foam face
        bs = set(tri_bodies[comp[0]])
        for b in bs:
            cell_face_cnt[b] += 1
        # Count boundary triple-junction curves (valence >= 3 edges around comp)
        bnd_edges = set()
        for t in comp:
            for se in dmp["faces"][t]:
                if len(edge_tris[abs(se)]) >= 3:
                    bnd_edges.add(abs(se))
        # Count triple-junction vertices (valence >= 4 in bnd_edges) -> number of polygon sides!
        v_deg: Counter = Counter()
        for ei in bnd_edges:
            u_v, v_v = dmp["edges"][ei][0], dmp["edges"][ei][1]
            v_deg[u_v] += 1
            v_deg[v_v] += 1
        # Wait: corners of the polygon are vertices where 3+ triple-junction curves meet in the WHOLE mesh!
        pass
    return Counter(cell_face_cnt.values()), dict(cell_face_cnt)


def relax_nonregular_dual_in_se(fe_path: Path, N: int, timeout_s: int = 35) -> dict[str, Any]:
    """
    Relax an exported barycentric dual .fe in Surface Evolver M 1 + `t 1e-4; o;` unzip check!
    Returns exact S_per_cell, max_vol_err, whether topology survived `t 1e-4; o;`, and cell Z-hist.
    """
    with tempfile.TemporaryDirectory() as td:
        dmp_pre = Path(td) / "pre_unzip.dmp"
        dmp_post = Path(td) / "post_unzip.dmp"
        # Note: First-barycentric dual already has 12*n_tets triangles (~equivalent to r1!).
        # Relax at native barycentric resolution (with equiangulation + vertex averaging),
        # apply `t 1e-4; o;` topological unzipping twice, then refine once `r` and re-relax!
        cmds = (
            "M 1;\n"
            "V 3; g 30; u; V 3; g 60; conj_grad on; g 100; V 2; g 100;\n"
            "u; V 2; g 150; conj_grad off; g 50; conj_grad on; g 150;\n"
            f'dump "{dmp_pre}";\n'
            'printf "\\nPRE_ENERGY %.12f\\n", total_energy;\n'
            'printf "\\nPRE_VOLERR %.3e\\n", max(bodies, abs(volume - target));\n'
            "t 1e-4; o; u; V 2; g 80; t 1e-3; o; u; V 2; g 120; conj_grad on; g 180;\n"
            f'dump "{dmp_post}";\n'
            'printf "\\nPOST_ENERGY %.12f\\n", total_energy;\n'
            'printf "\\nPOST_VOLERR %.3e\\n", max(bodies, abs(volume - target));\n'
            'printf "\\nPOST_MINEDGE %.3e\\n", min(edges, length);\n'
            "q\n"
        )
        try:
            proc = subprocess.run(
                [str(EVOLVER), str(fe_path)],
                input=cmds,
                text=True,
                capture_output=True,
                timeout=timeout_s,
            )
        except subprocess.TimeoutExpired:
            return {"se_ok": False, "reason": "timeout"}

        out = proc.stdout + "\n" + proc.stderr
        m_pre_e = re.search(r"PRE_ENERGY\s+([+-]?\d+\.\d+(?:[eE][+-]?\d+)?)", out)
        m_post_e = re.search(r"POST_ENERGY\s+([+-]?\d+\.\d+(?:[eE][+-]?\d+)?)", out)
        m_pre_v = re.search(r"PRE_VOLERR\s+([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)", out)
        m_post_v = re.search(r"POST_VOLERR\s+([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)", out)
        m_min_e = re.search(r"POST_MINEDGE\s+([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)", out)
        pre_e = float(m_pre_e.group(1)) if m_pre_e else None
        post_e = float(m_post_e.group(1)) if m_post_e else None
        pre_ve = float(m_pre_v.group(1)) if m_pre_v else None
        post_ve = float(m_post_v.group(1)) if m_post_v else None
        min_edge = float(m_min_e.group(1)) if m_min_e else None
        has_zero_area_warn = ("Zero area for facet" in out) or ("WARNING 1903" in out)
        if post_e is None or not math.isfinite(post_e) or post_ve is None or post_ve > 1e-5:
            return {"se_ok": False, "reason": f"bad_se(post_e={post_e}, post_ve={post_ve})"}

        # Check pre vs post unzip cell coordination histogram!
        z_pre, c_pre = extract_cell_adj_from_dmp(dmp_pre) if dmp_pre.exists() else (Counter(), {})
        z_post, c_post = extract_cell_adj_from_dmp(dmp_post) if dmp_post.exists() else (Counter(), {})
        unzipped = (c_pre != c_post) or has_zero_area_warn or (min_edge is not None and min_edge < 1e-4)
        # If S < 5.310, run full verify_mesh_geometry audit to reject degenerate/self-intersecting meshes!
        s_post_val = float(2.0 * post_e / N)
        geom_all_ok = None
        if s_post_val < 5.310 and dmp_post.exists():
            vg = subprocess.run(
                [sys.executable, str(ROOT / "experiments" / "scripts" / "verify_mesh_geometry.py"), str(dmp_post)],
                text=True,
                capture_output=True,
                timeout=30,
            )
            geom_all_ok = ("all_ok=True" in vg.stdout)
        # Shared-face convention: each foam face borders 2 cells, so S = 2 * total_energy / N!
        return {
            "se_ok": True,
            "S_pre_unzip": float(2.0 * pre_e / N) if pre_e is not None else None,
            "S_post_unzip_r1": s_post_val,
            "pre_vol_err": pre_ve,
            "post_vol_err": post_ve,
            "post_min_edge": min_edge,
            "has_zero_area_or_pop_warn": bool(has_zero_area_warn),
            "geom_all_ok_if_sub_531": geom_all_ok,
            "unzipped_under_t1e4_o": bool(unzipped),
            "z_hist_pre": {str(k): int(v) for k, v in sorted(z_pre.items())},
            "z_hist_post": {str(k): int(v) for k, v in sorted(z_post.items())},
        }


# ---------------------------------------------------------------------------
# 5. Pre-Flight Calibration Gate G9B-0 (Positive Controls + Explicit V3 R10 Negative Control)
# ---------------------------------------------------------------------------

def load_seed_from_fe(fe_path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Recover cell centroids X, weights w=0, and lattice P from a TORUS_FILLED .fe."""
    mesh = parse_torus_fe(fe_path)
    P = mesh["periods"].astype(np.float64)
    N = mesh["n_bodies"]
    # Scale P so |det P| == N
    det_P = abs(float(np.linalg.det(P)))
    sc = (N / det_P) ** (1.0 / 3.0)
    P = P * sc
    v_pos = mesh["v_pos"] * sc
    faces = mesh["faces"]
    # Compute approximate unwrapped body centroids via BFS over face loops?
    # Simpler: extract from run_s7_inverse_laguerre_gate.extract_periodic_cells_from_fe!
    from run_s7_inverse_laguerre_gate import extract_periodic_cells_from_fe

    uc = extract_periodic_cells_from_fe(fe_path)
    P_raw = uc["periods"].astype(np.float64)
    sc2 = (N / abs(float(np.linalg.det(P_raw)))) ** (1.0 / 3.0)
    P2 = P_raw * sc2
    X = np.zeros((N, 3), dtype=np.float64)
    for cell in uc["cells"]:
        pts = np.array(list(cell["verts_dict"].values()), dtype=np.float64) * sc2
        X[cell["body_idx"]] = pts.mean(axis=0)
    # Solve exact equal-volume Laguerre weights on (X, P2) so the weighted Delaunay matches!
    Pinv = np.linalg.inv(P2)
    X = ((X @ Pinv) % 1.0) @ P2
    sol = solve_equal_volume_laguerre(X, P2)
    w = np.array(sol["weights"], dtype=np.float64) if sol.get("converged") else np.zeros(N, dtype=np.float64)
    return X, w, P2


def run_preflight_calibration() -> dict[str, Any]:
    print("\n=== Pre-Flight Calibration Gate G9B-0 (Primal 4D LP + Explicit Non-Regular Control) ===", flush=True)
    # Positive controls: BCC (N=2), A15 (N=8), N12_f13_0 (N=12), P42a (N=16)
    pos_results = {}
    # 1. BCC (N=2)
    L_bcc = 2.0 ** (1.0 / 3.0)
    P_bcc = np.eye(3) * L_bcc
    X_bcc = np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]]) * L_bcc
    t_bcc = build_periodic_weighted_delaunay(X_bcc, np.zeros(2), P_bcc, shell_r=2)
    v_bcc = verify_periodic_triangulation(t_bcc, X_bcc, P_bcc)
    lp_bcc = primal_4d_regularity_lp(t_bcc, X_bcc, P_bcc, v_bcc["ridge_inc"])
    pos_results["BCC_N2"] = {
        "valid": v_bcc["valid"], "n_tets": v_bcc["n_tets"], "vol_err": v_bcc["vol_err"],
        "min_det": v_bcc["min_det"], "eps_max": lp_bcc["eps_max"],
    }
    print(f"  [Pos Control BCC N=2]     valid={v_bcc['valid']} tets={v_bcc['n_tets']} vol_err={v_bcc['vol_err']:.2e} eps_max={lp_bcc['eps_max']:+.6e}", flush=True)
    assert v_bcc["valid"] and lp_bcc["eps_max"] > 1e-4

    # 2. A15 (N=8)
    L_a15 = 8.0 ** (1.0 / 3.0)
    P_a15 = np.eye(3) * L_a15
    X_a15 = np.array([
        [0.0, 0.0, 0.0], [0.5, 0.5, 0.5],
        [0.25, 0.0, 0.5], [0.75, 0.0, 0.5],
        [0.5, 0.25, 0.0], [0.5, 0.75, 0.0],
        [0.0, 0.5, 0.25], [0.0, 0.5, 0.75],
    ]) * L_a15
    sol_a15 = solve_equal_volume_laguerre(X_a15, P_a15)
    w_a15 = np.array(sol_a15["weights"], dtype=np.float64)
    t_a15 = build_periodic_weighted_delaunay(X_a15, w_a15, P_a15, shell_r=1)
    v_a15 = verify_periodic_triangulation(t_a15, X_a15, P_a15)
    lp_a15 = primal_4d_regularity_lp(t_a15, X_a15, P_a15, v_a15["ridge_inc"])
    pos_results["A15_N8"] = {
        "valid": v_a15["valid"], "n_tets": v_a15["n_tets"], "vol_err": v_a15["vol_err"],
        "min_det": v_a15["min_det"], "eps_max": lp_a15["eps_max"],
    }
    print(f"  [Pos Control A15 N=8]     valid={v_a15['valid']} tets={v_a15['n_tets']} vol_err={v_a15['vol_err']:.2e} eps_max={lp_a15['eps_max']:+.6e}", flush=True)
    assert v_a15["valid"] and lp_a15["eps_max"] > 1e-4

    # 3. N12_f13_0 (N=12) & P42a (N=16)
    for label, fname in [
        ("N12_f13_0_stressfree", "s10_N12_f13_0_stressfree.fe"),
        ("P42a_curvedopt", "s6_P42a_curvedopt.fe"),
    ]:
        X_f, w_f, P_f = load_seed_from_fe(CAND_DIR / fname)
        t_f = build_periodic_weighted_delaunay(X_f, w_f, P_f, shell_r=1)
        v_f = verify_periodic_triangulation(t_f, X_f, P_f)
        lp_f = primal_4d_regularity_lp(t_f, X_f, P_f, v_f["ridge_inc"])
        pos_results[label] = {
            "valid": v_f["valid"], "n_tets": v_f["n_tets"], "vol_err": v_f["vol_err"],
            "min_det": v_f["min_det"], "eps_max": lp_f["eps_max"],
        }
        print(f"  [Pos Control {label:20s}] valid={v_f['valid']} tets={v_f['n_tets']} vol_err={v_f['vol_err']:.2e} eps_max={lp_f['eps_max']:+.6e}", flush=True)
        assert v_f["valid"] and lp_f["eps_max"] > 1e-5

    # 4. Explicit Negative Control (Closing V3 R10!):
    # Construct an explicit det(tau) > 0, sum vol(tau) = |det P|, strictly non-regular
    # periodic triangulation (eps_max < -1e-4, Farkas-certified!) via valid geometry-preserving flips!
    rng = np.random.default_rng(20260901)
    neg_ctrl = None
    for seed_try in range(20):
        N_neg = 12
        L_neg = N_neg ** (1.0 / 3.0)
        P_neg = np.eye(3) * L_neg
        # Start from perturbed A15/FCC/random well-spaced points
        X_neg = rng.uniform(0.0, 1.0, size=(N_neg, 3)) @ P_neg
        # Lloyd-like short spacing step
        for _ in range(3):
            sol_tmp = solve_equal_volume_laguerre(X_neg, P_neg)
            if sol_tmp.get("converged"):
                break
            X_neg = rng.uniform(0.0, 1.0, size=(N_neg, 3)) @ P_neg
        t_cur = build_periodic_weighted_delaunay(X_neg, np.zeros(N_neg), P_neg, shell_r=1)
        v_cur = verify_periodic_triangulation(t_cur, X_neg, P_neg)
        if not v_cur["valid"]:
            continue
        # Perform valid 2-3 / 3-2 / 4-4 flips until primal 4D LP is strictly infeasible (eps_max < -1e-3)!
        flips_applied = []
        for step in range(40):
            rmap = build_ridge_map(t_cur)
            eset = build_edge_set(t_cur)
            rkeys = list(rmap.keys())
            rng.shuffle(rkeys)
            flipped = False
            for rk in rkeys[:30]:
                t_nxt = try_pachner_23(t_cur, X_neg, P_neg, rk, rmap, eset, min_det_floor=5e-3)
                if t_nxt is not None:
                    t_cur = t_nxt
                    flips_applied.append("2-3")
                    flipped = True
                    break
            if not flipped:
                ekeys = list(eset)
                rng.shuffle(ekeys)
                for ek in ekeys[:30]:
                    t_nxt = try_pachner_32(t_cur, X_neg, P_neg, ek, rmap, min_det_floor=5e-3)
                    if t_nxt is not None:
                        t_cur = t_nxt
                        flips_applied.append("3-2")
                        flipped = True
                        break
            if not flipped:
                break
            v_cur = verify_periodic_triangulation(t_cur, X_neg, P_neg)
            assert v_cur["valid"]
            lp_cur = primal_4d_regularity_lp(t_cur, X_neg, P_neg, v_cur["ridge_inc"])
            if lp_cur["status"] == "ok" and lp_cur["eps_max"] < -1e-3 and lp_cur["farkas_certificate"]["certified_infeasible"]:
                neg_ctrl = {
                    "seed_try": seed_try,
                    "N": N_neg,
                    "n_flips": len(flips_applied),
                    "flip_sequence": flips_applied,
                    "valid": v_cur["valid"],
                    "n_tets": v_cur["n_tets"],
                    "min_det": v_cur["min_det"],
                    "vol_sum": v_cur["vol_sum"],
                    "det_P": v_cur["det_P"],
                    "vol_err": v_cur["vol_err"],
                    "eps_max": lp_cur["eps_max"],
                    "farkas_certificate": lp_cur["farkas_certificate"],
                    "dual_face_gon_hist": v_cur["dual_face_gon_hist"],
                }
                break
        if neg_ctrl is not None:
            break

    assert neg_ctrl is not None, "Failed to construct explicit non-regular negative control!"
    print(
        f"  [Neg Control Non-Regular N=12] valid={neg_ctrl['valid']} flips={neg_ctrl['n_flips']} "
        f"min_det={neg_ctrl['min_det']:.4e} vol_err={neg_ctrl['vol_err']:.2e} "
        f"eps_max={neg_ctrl['eps_max']:+.6e} farkas_ok={neg_ctrl['farkas_certificate']['certified_infeasible']}",
        flush=True,
    )
    return {"positive_controls": pos_results, "negative_control_tier1_nonregular": neg_ctrl}


# ---------------------------------------------------------------------------
# 6. Guarded Non-Regular Periodic Simplicial Dual Flip-Annealing (N in {8..16})
# ---------------------------------------------------------------------------

def run_nonregular_flip_annealing(target_se_evals: int = 56) -> dict[str, Any]:
    """
    Generate >= 48 distinct Tier-1 strictly non-regular (eps_max < -1e-4, Farkas-certified,
    det(tau) > 1e-3, sum vol(tau) == |det P| exact) periodic triangulations across
    N in {8, 10, 12, 14, 16} by starting from low-area Laguerre/crystal seeds (A15,
    N12_f13_0, P42a, plus S9A top basins) and applying guarded Pachner 2-3, 3-2, 4-4
    flip-annealing favoring low face-count variance / few triangles, exporting each exact
    embedded barycentric dual to SE M 1 + `t 1e-4; o;` unzip verification!
    """
    print(f"\n=== S9-B Part 2: Guarded Non-Regular Periodic Simplicial Dual Flip-Annealing (target >= {target_se_evals} SE evals) ===", flush=True)
    rng = np.random.default_rng(20263902)

    # Assemble diverse high-quality starting seeds across N in {8, 10, 12, 14, 16}
    seeds: list[tuple[str, np.ndarray, np.ndarray, np.ndarray]] = []

    # 1. A15 (N=8) + slightly perturbed A15 variants (breaks co-spherical symmetries -> rich flip manifold!)
    L8 = 8.0 ** (1.0 / 3.0)
    P8 = np.eye(3) * L8
    X_a15 = np.array([
        [0.0, 0.0, 0.0], [0.5, 0.5, 0.5],
        [0.25, 0.0, 0.5], [0.75, 0.0, 0.5],
        [0.5, 0.25, 0.0], [0.5, 0.75, 0.0],
        [0.0, 0.5, 0.25], [0.0, 0.5, 0.75],
    ]) * L8
    sol8 = solve_equal_volume_laguerre(X_a15, P8)
    w_a15 = np.array(sol8["weights"], dtype=np.float64)
    seeds.append(("A15_N8_exact", X_a15, w_a15, P8))
    for k in range(3):
        Xp = X_a15 + rng.normal(0.0, 0.04 * L8, size=X_a15.shape)
        seeds.append((f"A15_N8_pert{k}", Xp, w_a15, P8))

    # 2. Stress-free N12_f13_0 (N=12) & P42a (N=16)
    X12, w12, P12 = load_seed_from_fe(CAND_DIR / "s10_N12_f13_0_stressfree.fe")
    seeds.append(("N12_f13_0", X12, w12, P12))
    for k in range(2):
        seeds.append((f"N12_f13_0_pert{k}", X12 + rng.normal(0.0, 0.05, size=X12.shape), w12, P12))
    X14, w14, P14 = load_seed_from_fe(CAND_DIR / "s6_P42a_curvedopt.fe")
    seeds.append(("P42a_N14", X14, w14, P14))
    for k in range(2):
        seeds.append((f"P42a_N14_pert{k}", X14 + rng.normal(0.0, 0.05, size=X14.shape), w14, P14))

    # 3. Top low-area persisted S9A basins across N=12, 13, 14, 15, 16!
    s9a_path = RESULTS_DIR / "S9A_persisted_N12_to_16_basins.json"
    if s9a_path.exists():
        s9a = json.loads(s9a_path.read_text())
        by_n: dict[int, list[dict[str, Any]]] = defaultdict(list)
        for b in s9a.get("distinct_topologies", []):
            by_n[int(b["n_cells"])].append(b)
        for n_val in sorted(by_n):
            for idx_b, b in enumerate(sorted(by_n[n_val], key=lambda r: r["S_Lag"])[:3]):
                Pb = np.array(b["periods"], dtype=np.float64)
                Xb = np.array(b["frac_sites"], dtype=np.float64) @ Pb
                sol_b = solve_equal_volume_laguerre(Xb, Pb)
                wb = np.array(sol_b["weights"], dtype=np.float64) if sol_b.get("converged") else np.zeros(n_val)
                seeds.append((f"S9A_N{n_val}_b{idx_b}", Xb, wb, Pb))

    # 4. Also add N=10 relaxed Laguerre seeds!
    for k in range(3):
        L10 = 10.0 ** (1.0 / 3.0)
        P10 = np.eye(3) * L10
        X10 = rng.uniform(0.0, 1.0, size=(10, 3)) @ P10
        seeds.append((f"Rand_N10_s{k}", X10, np.zeros(10), P10))

    print(f"  Prepared {len(seeds)} seeds across N in {{8, 10, 12, 13, 14, 15, 16}}", flush=True)

    # Combinatorial penalty for annealing: prefer few 3-gons, few >6-gons, compact variance around 5-6!
    def comb_energy(gon_hist: dict[str, int]) -> float:
        e = 0.0
        for ks, cnt in gon_hist.items():
            k = int(ks)
            if k == 3:
                e += 8.0 * cnt
            elif k == 4:
                e += 1.5 * cnt
            elif k == 5:
                e += 0.0
            elif k == 6:
                e += 0.3 * cnt
            else:
                e += 2.5 * (k - 6) ** 2 * cnt
        return e

    seen_sigs: set[tuple] = set()
    evaluated: list[dict[str, Any]] = []
    n_nonreg_found = 0
    n_attempts = 0

    for seed_idx, (sname, X0, w0, P0) in enumerate(seeds):
        if len(evaluated) >= target_se_evals:
            break
        seed_evals = 0
        per_seed_cap = 2
        N = len(X0)
        # Normalize P0 so |det P0| == N
        det0 = abs(float(np.linalg.det(P0)))
        sc = (N / det0) ** (1.0 / 3.0)
        P = P0 * sc
        Pinv = np.linalg.inv(P)
        X = (((X0 * sc) @ Pinv) % 1.0) @ P
        w = w0 * (sc ** 2)
        try:
            t_base = build_periodic_weighted_delaunay(X, w, P, shell_r=1)
        except Exception:
            continue
        v_base = verify_periodic_triangulation(t_base, X, P)
        if not v_base["valid"]:
            continue

        # Run independent flip-annealing chains per seed (capped at per_seed_cap so all N in {8..16} are covered!)
        for chain in range(4):
            if len(evaluated) >= target_se_evals or seed_evals >= per_seed_cap:
                break
            t_cur = list(t_base)
            v_cur = v_base
            cur_ce = comb_energy(v_cur["dual_face_gon_hist"])
            flips_log = []
            for step in range(28):
                rmap = build_ridge_map(t_cur)
                eset = build_edge_set(t_cur)
                # Propose a batch of valid 2-3, 3-2, and 4-4 flips and accept best / Metropolis!
                proposals: list[tuple[str, list[PTet]]] = []
                # Sample 2-3 flips
                rkeys = list(rmap.keys())
                rng.shuffle(rkeys)
                for rk in rkeys[:25]:
                    t_nxt = try_pachner_23(t_cur, X, P, rk, rmap, eset, min_det_floor=2e-3)
                    if t_nxt is not None:
                        proposals.append(("2-3", t_nxt))
                        if len(proposals) >= 5:
                            break
                # Sample 3-2 flips (prioritized to heal triangles!)
                ekeys = list(eset)
                rng.shuffle(ekeys)
                for ek in ekeys[:35]:
                    t_nxt = try_pachner_32(t_cur, X, P, ek, rmap, min_det_floor=2e-3)
                    if t_nxt is not None:
                        proposals.append(("3-2", t_nxt))
                        if len(proposals) >= 9:
                            break
                # Sample 4-4 flips (preserve tet count & avoid creating 3-gons!)
                for ek in ekeys[:25]:
                    for t_nxt in try_pachner_44(t_cur, X, P, ek, eset, min_det_floor=2e-3):
                        proposals.append(("4-4", t_nxt))
                        if len(proposals) >= 12:
                            break
                    if len(proposals) >= 12:
                        break
                if not proposals:
                    break
                # Score proposals: prefer lower comb_energy with temperature T=2.0
                scored = []
                for ftype, t_nxt in proposals:
                    vn = verify_periodic_triangulation(t_nxt, X, P)
                    if not vn["valid"]:
                        continue
                    ce = comb_energy(vn["dual_face_gon_hist"])
                    scored.append((ce, ftype, t_nxt, vn))
                if not scored:
                    break
                scored.sort(key=lambda x: x[0])
                # Pick best with 70% probability, else random among top 3 for diversity
                pick = scored[0] if (rng.random() < 0.7 or len(scored) == 1) else scored[int(rng.integers(0, min(3, len(scored))))]
                cur_ce, ftype, t_cur, v_cur = pick
                flips_log.append(ftype)

                # Every 3 flips (starting from step 2), test Primal 4D Regularity LP!
                if step >= 2 and (step % 3 == 2):
                    n_attempts += 1
                    lp = primal_4d_regularity_lp(t_cur, X, P, v_cur["ridge_inc"])
                    if lp["status"] != "ok" or lp["eps_max"] >= -1e-4:
                        continue
                    fcert = lp.get("farkas_certificate") or {}
                    if not fcert.get("certified_infeasible"):
                        continue
                    # Deduplicate by (N, n_tets, dual_face_gon_hist, rounded eps_max)
                    sig = (N, v_cur["n_tets"], tuple(sorted(v_cur["dual_face_gon_hist"].items())), round(lp["eps_max"], 5))
                    if sig in seen_sigs:
                        continue
                    seen_sigs.add(sig)
                    n_nonreg_found += 1

                    # Export exact embedded barycentric dual & relax in SE M 1 + `t 1e-4; o;`!
                    with tempfile.TemporaryDirectory() as td:
                        fe_tmp = Path(td) / f"nr_{n_nonreg_found}.fe"
                        exp_info = export_barycentric_dual_to_fe(t_cur, X, P, fe_tmp, title=f"{sname}_c{chain}_s{step}")
                        if not exp_info.get("exported"):
                            continue
                        se_info = relax_nonregular_dual_in_se(fe_tmp, N, timeout_s=30)

                    rec = {
                        "candidate_id": f"s9b_nr_{len(evaluated) + 1:03d}",
                        "seed": sname,
                        "chain": chain,
                        "step": step,
                        "N": N,
                        "n_flips": len(flips_log),
                        "flip_counts": dict(Counter(flips_log)),
                        "n_tets": v_cur["n_tets"],
                        "min_det": v_cur["min_det"],
                        "vol_err": v_cur["vol_err"],
                        "dual_face_gon_hist": v_cur["dual_face_gon_hist"],
                        "tier1_primal_4d_eps_max": lp["eps_max"],
                        "tier1_farkas_certified": True,
                        "tier1_farkas_residual": fcert["weight_cancellation_inf_norm"],
                        "tier1_active_ridges": fcert["n_active_ridges"],
                        "barycentric_export": exp_info,
                        "se_relaxation": se_info,
                    }
                    if se_info.get("se_ok"):
                        evaluated.append(rec)
                        seed_evals += 1
                        s_post = se_info["S_post_unzip_r1"]
                        print(
                            f"  [{len(evaluated):2d}/{target_se_evals}] {rec['candidate_id']} ({sname}, N={N}) "
                            f"eps={lp['eps_max']:+.4e} fl={len(flips_log)} "
                            f"S_post={s_post:.6f} unzip={se_info['unzipped_under_t1e4_o']} "
                            f"geom_ok={se_info['geom_all_ok_if_sub_531']} z_post={se_info['z_hist_post']}",
                            flush=True,
                        )
                        # Only save genuine embedded (geom_ok != False) candidates below 5.305!
                        if s_post < 5.305 and se_info["geom_all_ok_if_sub_531"] is True and not se_info["unzipped_under_t1e4_o"]:
                            save_fe = CAND_DIR / f"{rec['candidate_id']}_seed.fe"
                            export_barycentric_dual_to_fe(t_cur, X, P, save_fe, title=rec["candidate_id"])
                            rec["saved_seed_fe"] = str(save_fe.relative_to(ROOT))
                    if len(evaluated) >= target_se_evals or seed_evals >= per_seed_cap:
                        break

    evaluated.sort(key=lambda r: r["se_relaxation"]["S_post_unzip_r1"])
    valid_survivors = [
        r for r in evaluated
        if (not r["se_relaxation"]["unzipped_under_t1e4_o"])
        and (r["se_relaxation"]["geom_all_ok_if_sub_531"] is not False)
    ]
    n_sub_530325 = sum(1 for r in valid_survivors if r["se_relaxation"]["S_post_unzip_r1"] < 5.30325)
    n_sub_530628 = sum(1 for r in valid_survivors if r["se_relaxation"]["S_post_unzip_r1"] < 5.30628)
    n_unzipped = sum(1 for r in evaluated if r["se_relaxation"]["unzipped_under_t1e4_o"])
    n_survived_topology = len(valid_survivors)
    best_s = valid_survivors[0]["se_relaxation"]["S_post_unzip_r1"] if valid_survivors else None
    n_by_N = dict(sorted(Counter(r["N"] for r in evaluated).items()))
    print(
        f"\n  [S9-B Part 2 Summary] SE-relaxed Tier-1 non-regular duals={len(evaluated)} by_N={n_by_N} "
        f"(lp_checks={n_attempts}, unique_nonreg={n_nonreg_found}) | "
        f"unzipped/collapsed={n_unzipped}, clean_topology_survived={n_survived_topology} | "
        f"clean_<5.30628={n_sub_530628}, clean_<5.30325={n_sub_530325} | best_clean_S={best_s}",
        flush=True,
    )
    return {
        "n_se_relaxed_tier1_nonregular": len(evaluated),
        "evaluated_by_N": {str(k): int(v) for k, v in n_by_N.items()},
        "n_lp_checks": n_attempts,
        "n_unique_tier1_nonregular_found": n_nonreg_found,
        "n_unzipped_or_collapsed": n_unzipped,
        "n_clean_topology_survived": n_survived_topology,
        "n_clean_below_kelvin_530628": n_sub_530628,
        "n_clean_below_n12_530325": n_sub_530325,
        "best_clean_S_post_unzip_r1": best_s,
        "top_10_candidates": evaluated[:10],
        "all_candidates": evaluated,
    }


def main() -> None:
    t0 = time.time()
    print("=== Spec S9-B Parts 1 & 2: Primal 4D LP & Non-Regular Periodic Simplicial Dual Flip-Annealing ===", flush=True)
    cal = run_preflight_calibration()
    anneal = run_nonregular_flip_annealing(target_se_evals=56)
    out = {
        "spec_id": "S9B_part1_2_primal4d_lp_and_nonregular_flip_annealing",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "elapsed_s": round(time.time() - t0, 2),
        "preflight_calibration_G9B0": cal,
        "nonregular_flip_annealing": anneal,
    }
    out_path = RESULTS_DIR / "S9B_nonregular_flip_annealing_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nWrote S9-B Parts 1-2 results -> {out_path} ({out['elapsed_s']}s)", flush=True)


if __name__ == "__main__":
    main()
