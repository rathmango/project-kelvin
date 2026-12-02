#!/usr/bin/env python3
"""
Exact 3D Periodic Equal-Volume Laguerre (Power Diagram) Solver &
Surface Evolver TORUS_FILLED (.fe) Exporter.

Features:
- Works for arbitrary triclinic 3D periodic lattices P (rows = lattice vectors a0, a1, a2).
- Exact 3D halfspace convex-polyhedron clipping with Voro++-style early termination.
- Exact semi-discrete optimal transport damped Newton solver on Laguerre weights w_i
  using the analytical volume Jacobian J_ij = -A_ij / (2 d_ij), enforcing V_i = V_0
  to < 1e-12.
- Exports exact TORUS_FILLED Surface Evolver .fe datafiles with canonical torus vertex/edge
  deduplication, exact wrap symbols (*, +, -), and outward-oriented body face lists.
- Also provides fast Surface Evolver evaluation wrappers (M1 linear PL upper bound +
  high-order Lagrange quadrature-verified continuum estimate).
"""

from __future__ import annotations

import math
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
EVOLVER = ROOT / "vendor" / "src" / "evolver"
SPHERE_AREA = (36.0 * math.pi) ** (1.0 / 3.0)
INV_WRAP = {0: "*", 1: "+", -1: "-"}


def _clip_polygon_by_halfspace(poly: np.ndarray, n: np.ndarray, h: float, eps: float = 1e-12) -> tuple[np.ndarray, list[np.ndarray]]:
    """
    Clip a CCW 3D convex polygon `poly` (M x 3) against halfspace n . z <= h.
    Returns (new_poly, cut_segment_endpoints) where cut_segment_endpoints has 0 or 2 points
    lying on the plane n . z == h if the plane properly cuts the polygon.
    """
    m = len(poly)
    if m == 0:
        return poly, []
    dists = poly @ n - h
    if np.all(dists <= eps):
        return poly, []
    if np.all(dists >= -eps):
        return np.empty((0, 3), dtype=np.float64), []

    out = []
    cut_pts = []
    for k in range(m):
        p1 = poly[k]
        p2 = poly[(k + 1) % m]
        d1 = dists[k]
        d2 = dists[(k + 1) % m]
        in1 = d1 <= eps
        in2 = d2 <= eps
        if in1:
            out.append(p1)
        if (d1 < -eps and d2 > eps) or (d1 > eps and d2 < -eps):
            t = d1 / (d1 - d2)
            inter = p1 + t * (p2 - p1)
            out.append(inter)
            cut_pts.append(inter)
        elif abs(d1) <= eps and d2 > eps:
            cut_pts.append(p1)
        elif d1 > eps and abs(d2) <= eps:
            cut_pts.append(p2)

    if len(out) < 3:
        return np.empty((0, 3), dtype=np.float64), []

    # Deduplicate consecutive near-identical vertices
    cleaned = [out[0]]
    for pt in out[1:]:
        if np.linalg.norm(pt - cleaned[-1]) > 1e-11:
            cleaned.append(pt)
    if len(cleaned) >= 2 and np.linalg.norm(cleaned[0] - cleaned[-1]) <= 1e-11:
        cleaned.pop()
    if len(cleaned) < 3:
        return np.empty((0, 3), dtype=np.float64), []

    # Deduplicate cut points
    unique_cuts = []
    for cp in cut_pts:
        if all(np.linalg.norm(cp - u) > 1e-10 for u in unique_cuts):
            unique_cuts.append(cp)

    return np.array(cleaned, dtype=np.float64), unique_cuts


def _initial_cube_faces(R: float) -> list[tuple[tuple[int, int, int, int], np.ndarray, np.ndarray, float]]:
    """Initial bounding cube [-R, R]^3 as list of (label, verts_ccw, normal, dist_scalar)."""
    c = R
    # Each face ordered CCW when viewed from outside
    faces_spec = [
        ((-1, 1, 0, 0), np.array([[c, -c, -c], [c, c, -c], [c, c, c], [c, -c, c]], float), np.array([1.0, 0.0, 0.0])),
        ((-1, -1, 0, 0), np.array([[-c, -c, -c], [-c, -c, c], [-c, c, c], [-c, c, -c]], float), np.array([-1.0, 0.0, 0.0])),
        ((-1, 0, 1, 0), np.array([[-c, c, -c], [-c, c, c], [c, c, c], [c, c, -c]], float), np.array([0.0, 1.0, 0.0])),
        ((-1, 0, -1, 0), np.array([[-c, -c, -c], [c, -c, -c], [c, -c, c], [-c, -c, c]], float), np.array([0.0, -1.0, 0.0])),
        ((-1, 0, 0, 1), np.array([[-c, -c, c], [c, -c, c], [c, c, c], [-c, c, c]], float), np.array([0.0, 0.0, 1.0])),
        ((-1, 0, 0, -1), np.array([[-c, -c, -c], [-c, c, -c], [c, c, -c], [c, -c, -c]], float), np.array([0.0, 0.0, -1.0])),
    ]
    return [(lbl, verts, n, c) for lbl, verts, n in faces_spec]


def _order_polygon_ccw(pts: list[np.ndarray], normal: np.ndarray) -> np.ndarray:
    arr = np.array(pts, dtype=np.float64)
    center = arr.mean(axis=0)
    tmp = np.array([1.0, 0.0, 0.0]) if abs(normal[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = np.cross(normal, tmp)
    u /= np.linalg.norm(u)
    v = np.cross(normal, u)
    rel = arr - center
    angles = np.arctan2(rel @ v, rel @ u)
    order = np.argsort(angles)
    return arr[order]


def build_power_cell(
    i: int,
    sites: np.ndarray,
    weights: np.ndarray,
    periods: np.ndarray,
    shell_shifts: np.ndarray,
    init_radius: float,
    eps: float = 1e-11,
) -> dict[str, Any]:
    """
    Construct exact 3D power cell for site i in periodic lattice `periods`.
    Returns volume, surface_area, faces list [(j, nx, ny, nz, verts_abs, area, d_ij)],
    and bounding_box_touched flag.
    """
    xi = sites[i]
    wi = weights[i]
    n_sites = len(sites)

    # Generate all periodic neighbor vectors d = (x_j + shift @ P) - x_i
    # Vectorized over all j and shifts
    shift_vecs = shell_shifts @ periods  # (S, 3)
    # Broadcast: (N, S, 3)
    diff = sites[:, None, :] + shift_vecs[None, :, :] - xi[None, None, :]
    d2 = np.sum(diff * diff, axis=2)  # (N, S)
    # Exclude self (j == i and shift == 0) cleanly without inf/inf NaN warnings
    zero_shift_idx = int(np.where(np.all(shell_shifts == 0, axis=1))[0][0])
    d2_safe = d2.copy()
    d2_safe[i, zero_shift_idx] = 1.0
    dist = np.sqrt(d2_safe)
    h_vals = (d2_safe + (wi - weights[:, None])) / (2.0 * dist)  # (N, S)
    dist[i, zero_shift_idx] = np.inf
    h_vals[i, zero_shift_idx] = np.inf

    # Sort all candidate halfspaces by h_vals ascending
    flat_h = h_vals.ravel()
    order = np.argsort(flat_h)
    n_shifts = len(shell_shifts)

    faces = _initial_cube_faces(init_radius)
    max_r = init_radius * math.sqrt(3.0)

    for idx in order:
        h = float(flat_h[idx])
        if h > max_r + 1e-10:
            break
        j = int(idx // n_shifts)
        s_idx = int(idx % n_shifts)
        d_ij = float(dist[j, s_idx])
        if not math.isfinite(d_ij) or d_ij < 1e-12:
            continue
        n_vec = diff[j, s_idx] / d_ij

        # Fast check if any existing vertex violates n . z <= h
        violated = False
        for _, fverts, _, _ in faces:
            if np.any(fverts @ n_vec > h + 1e-12):
                violated = True
                break
        if not violated:
            continue

        new_faces = []
        cap_pts = []
        for lbl, fverts, fn, fd in faces:
            clipped, cuts = _clip_polygon_by_halfspace(fverts, n_vec, h, eps=1e-12)
            if len(clipped) >= 3:
                new_faces.append((lbl, clipped, fn, fd))
            for cp in cuts:
                if all(np.linalg.norm(cp - u) > 1e-9 for u in cap_pts):
                    cap_pts.append(cp)

        if len(cap_pts) >= 3:
            cap_poly = _order_polygon_ccw(cap_pts, n_vec)
            # Check non-degenerate area
            v0 = cap_poly[0]
            cross_sum = np.zeros(3, dtype=np.float64)
            for k in range(1, len(cap_poly) - 1):
                cross_sum += np.cross(cap_poly[k] - v0, cap_poly[k + 1] - v0)
            if 0.5 * float(np.linalg.norm(cross_sum)) > 1e-13:
                sh = shell_shifts[s_idx]
                lbl_new = (j, int(sh[0]), int(sh[1]), int(sh[2]))
                new_faces.append((lbl_new, cap_poly, n_vec, d_ij))

        faces = new_faces
        if not faces:
            return {"volume": 0.0, "area": 0.0, "faces": [], "empty": True, "box_touched": False}

        # Update max_r cleanly
        max_r = max(float(np.max(np.linalg.norm(fv, axis=1))) for _, fv, _, _ in faces)

    # Compute exact volume, surface area, and face table
    volume = 0.0
    area = 0.0
    out_faces = []
    box_touched = False
    for lbl, fverts, fn, d_ij in faces:
        if lbl[0] < 0:
            box_touched = True
        v0 = fverts[0]
        f_area = 0.0
        f_vol6 = 0.0
        for k in range(1, len(fverts) - 1):
            p1, p2 = fverts[k], fverts[k + 1]
            c = np.cross(p1 - v0, p2 - v0)
            f_area += 0.5 * float(np.linalg.norm(c))
            f_vol6 += float(np.dot(v0, np.cross(p1, p2)))
        if f_area < 1e-13:
            continue
        area += f_area
        volume += f_vol6 / 6.0
        out_faces.append(
            {
                "neighbor": lbl[0],
                "shift": (lbl[1], lbl[2], lbl[3]),
                "verts_abs": fverts + xi[None, :],
                "normal": fn,
                "area": f_area,
                "dist": d_ij,
            }
        )

    return {
        "volume": volume,
        "area": area,
        "faces": out_faces,
        "empty": False,
        "box_touched": box_touched,
    }


def make_shell_shifts(periods: np.ndarray, r_cut: float) -> np.ndarray:
    """Enumerate all integer lattice shifts n such that ||n @ P|| <= r_cut (with generous margin)."""
    # Compute reciprocal heights to bound integer ranges along each lattice axis
    P = np.asarray(periods, dtype=np.float64)
    Pinv = np.linalg.inv(P)
    # Maximum |n_k| for ||n @ P|| <= r_cut is r_cut * ||col_k(P^{-1})||
    bounds = [max(2, int(math.ceil(r_cut * float(np.linalg.norm(Pinv[:, k])))) + 1) for k in range(3)]
    ranges = [np.arange(-b, b + 1, dtype=np.int64) for b in bounds]
    grid = np.stack(np.meshgrid(*ranges, indexing="ij"), axis=-1).reshape(-1, 3)
    vecs = np.einsum("ij,jk->ik", grid.astype(np.float64), P)
    norms = np.sqrt(np.sum(vecs * vecs, axis=1))
    keep = norms <= r_cut + 1e-9
    shifts = grid[keep]
    # Guarantee (0,0,0) is present
    if not np.any(np.all(shifts == 0, axis=1)):
        shifts = np.vstack([np.zeros((1, 3), dtype=np.int64), shifts])
    return shifts


def compute_power_diagram(
    frac_sites: np.ndarray,
    periods: np.ndarray,
    weights: np.ndarray | None = None,
    shell_radius: float | None = None,
) -> dict[str, Any]:
    """Build full 3D periodic power diagram for N sites in lattice `periods`."""
    P = np.asarray(periods, dtype=np.float64)
    u = np.mod(np.asarray(frac_sites, dtype=np.float64), 1.0)
    sites = u @ P
    n_sites = len(sites)
    if weights is None:
        w = np.zeros(n_sites, dtype=np.float64)
    else:
        w = np.asarray(weights, dtype=np.float64) - float(np.mean(weights))

    v_torus = abs(float(np.linalg.det(P)))
    v_cell = v_torus / n_sites
    char_len = v_cell ** (1.0 / 3.0)
    # Covering radius of fundamental domain + safety margin for power-weight shifts
    diag_len = float(np.linalg.norm(P[0]) + np.linalg.norm(P[1]) + np.linalg.norm(P[2]))
    w_span = float(np.max(w) - np.min(w)) if n_sites > 1 else 0.0
    if shell_radius is None:
        shell_radius = max(3.6 * char_len, diag_len + 1.5 * char_len, 2.5 * math.sqrt(max(w_span, 0.0) + 4.0 * char_len**2))
    init_radius = max(2.2 * char_len, 0.55 * shell_radius)
    shifts = make_shell_shifts(P, shell_radius)

    cells = []
    any_empty = False
    any_box = False
    for i in range(n_sites):
        c = build_power_cell(i, sites, w, P, shifts, init_radius)
        if c["empty"]:
            any_empty = True
        if c["box_touched"]:
            any_box = True
        cells.append(c)

    # Retry once with larger shell if bounding box was touched
    if any_box and not any_empty:
        shell_radius *= 1.6
        init_radius *= 1.6
        shifts = make_shell_shifts(P, shell_radius)
        cells = []
        any_empty = False
        any_box = False
        for i in range(n_sites):
            c = build_power_cell(i, sites, w, P, shifts, init_radius)
            if c["empty"]:
                any_empty = True
            if c["box_touched"]:
                any_box = True
            cells.append(c)

    vols = np.array([c["volume"] for c in cells], dtype=np.float64)
    areas = np.array([c["area"] for c in cells], dtype=np.float64)
    s_cell = float(np.mean(areas) / (v_cell ** (2.0 / 3.0)))

    return {
        "periods": P,
        "frac_sites": u,
        "sites": sites,
        "weights": w,
        "v_torus": v_torus,
        "v_cell": v_cell,
        "volumes": vols,
        "areas": areas,
        "S_cell": s_cell,
        "A_sphere": s_cell / SPHERE_AREA,
        "Q_iso": (36.0 * math.pi) / (s_cell ** 3) if s_cell > 0 else 0.0,
        "cells": cells,
        "any_empty": any_empty,
        "any_box": any_box,
    }


def solve_equal_volume_laguerre(
    frac_sites: np.ndarray,
    periods: np.ndarray,
    init_weights: np.ndarray | None = None,
    tol: float = 1e-12,
    max_iter: int = 40,
) -> dict[str, Any]:
    """
    Solve V_i(w) = V_torus / N for all i=1..N via exact analytical-Jacobian damped Newton
    (semi-discrete optimal transport).
    """
    P = np.asarray(periods, dtype=np.float64)
    u = np.mod(np.asarray(frac_sites, dtype=np.float64), 1.0)
    n = len(u)
    w = np.zeros(n, dtype=np.float64) if init_weights is None else (np.asarray(init_weights, float) - float(np.mean(init_weights)))

    diag = compute_power_diagram(u, P, w)
    v_target = diag["v_cell"]

    if n == 1:
        diag["converged"] = True
        diag["max_vol_rel_err"] = abs(diag["volumes"][0] - v_target) / v_target
        diag["newton_iters"] = 0
        return diag

    for it in range(max_iter):
        err = diag["volumes"] - v_target
        max_rel = float(np.max(np.abs(err))) / v_target
        if max_rel < tol and not diag["any_empty"]:
            diag["converged"] = True
            diag["max_vol_rel_err"] = max_rel
            diag["newton_iters"] = it
            return diag

        # Assemble exact analytical Jacobian dV_i / dw_j:
        #   dV_i / dw_j = -sum_{faces i<->j} A_f / (2 d_f)  (i != j)
        #   dV_i / dw_i = +sum_{faces of i with j != i} A_f / (2 d_f)
        # Note: self-adjacent faces (j == i) have d(w_i - w_i) = 0, so they contribute 0 to J!
        J = np.zeros((n, n), dtype=np.float64)
        for i, cell in enumerate(diag["cells"]):
            for f in cell["faces"]:
                j = f["neighbor"]
                if j >= 0 and j != i and f["dist"] > 0:
                    val = f["area"] / (2.0 * f["dist"])
                    J[i, i] += val
                    J[i, j] -= val

        # Solve J dw = -err in subspace sum(dw) = 0 via tiny rank-1 projection
        J_reg = J + (1.0 / n) * np.ones((n, n), dtype=np.float64)
        try:
            dw = np.linalg.solve(J_reg, -err)
        except np.linalg.LinAlgError:
            dw, *_ = np.linalg.lstsq(J, -err, rcond=1e-12)
        dw -= float(np.mean(dw))

        # Backtracking line search keeping all cells non-empty and reducing ||err||_2
        norm0 = float(np.linalg.norm(err))
        alpha = 1.0
        accepted = False
        for _ in range(25):
            w_try = w + alpha * dw
            diag_try = compute_power_diagram(u, P, w_try)
            if not diag_try["any_empty"] and np.all(diag_try["volumes"] > 1e-6 * v_target):
                norm_try = float(np.linalg.norm(diag_try["volumes"] - v_target))
                if norm_try < norm0 * (1.0 - 1e-4 * alpha) or norm_try < tol * v_target:
                    w = w_try
                    diag = diag_try
                    accepted = True
                    break
            alpha *= 0.5
        if not accepted:
            break

    err = diag["volumes"] - v_target
    max_rel = float(np.max(np.abs(err))) / v_target
    diag["converged"] = (max_rel < tol) and (not diag["any_empty"])
    diag["max_vol_rel_err"] = max_rel
    diag["newton_iters"] = max_iter
    return diag


def export_to_fe(diag: dict[str, Any], out_fe: Path, title: str = "Generated Periodic Laguerre Foam", v_merge_tol: float = 1e-6) -> dict[str, Any]:
    """
    Export a verified 3D periodic power diagram `diag` to a Surface Evolver TORUS_FILLED .fe file.
    Handles arbitrary triclinic lattices and periodic self-adjacency cleanly.
    """
    P = diag["periods"]
    Pinv = np.linalg.inv(P)
    n_cells = len(diag["cells"])
    v_target = diag["v_cell"]

    # Step 1: Deduplicate unique foam faces across the torus.
    # Each face between cell i and (j, shift) appears on cell i as (i, j, shift)
    # and on cell j as (j, i, -shift). Keep canonical orientation:
    #   i < j, OR (i == j and shift > (0, 0, 0) lexicographically).
    unique_faces = []  # list of (fid_1based, body_pos_1based, body_neg_1based, verts_abs)
    for i, cell in enumerate(diag["cells"]):
        for f in cell["faces"]:
            j = f["neighbor"]
            sh = f["shift"]
            if j < 0:
                raise ValueError("Cannot export power cell that touched bounding box!")
            if (i < j) or (i == j and sh > (0, 0, 0)):
                fid = len(unique_faces) + 1
                unique_faces.append((fid, i + 1, j + 1, f["verts_abs"]))

    # Step 2: Cluster vertices modulo torus lattice P into canonical vertex IDs 1..M
    canon_fracs = []  # fractional coordinates in [0, 1)
    canon_carts = []  # Cartesian coords in fundamental domain

    def lookup_or_add_vertex(pt: np.ndarray) -> tuple[int, np.ndarray]:
        frac = pt @ Pinv
        # Search existing canonical vertices using periodic fractional difference
        for vid0, cf in enumerate(canon_fracs):
            df = frac - cf
            shift_int = np.round(df).astype(np.int64)
            rem = df - shift_int
            dist = float(np.linalg.norm(rem @ P))
            if dist < v_merge_tol:
                return vid0 + 1, shift_int
        # New canonical vertex: fold into [0, 1)
        shift_int = np.floor(frac).astype(np.int64)
        cf = frac - shift_int
        # Clamp tiny negative float artifacts
        cf = np.where(cf >= 1.0 - 1e-12, 0.0, cf)
        shift_int = np.round(frac - cf).astype(np.int64)
        canon_fracs.append(cf)
        canon_carts.append(cf @ P)
        return len(canon_fracs), shift_int

    face_vert_loops = []
    for fid, b_pos, b_neg, verts_abs in unique_faces:
        loop = []
        for pt in verts_abs:
            vid, sh = lookup_or_add_vertex(pt)
            if not loop or loop[-1] != (vid, tuple(sh.tolist())):
                loop.append((vid, tuple(sh.tolist())))
        if len(loop) >= 2 and loop[0] == loop[-1]:
            loop.pop()
        if len(loop) < 3:
            raise ValueError(f"Degenerate face {fid} collapsed to <3 vertices under merge tol {v_merge_tol}!")
        face_vert_loops.append((fid, b_pos, b_neg, loop))

    # Step 3: Canonicalize undirected torus edges (v1, v2, wrap)
    edge_map: dict[tuple[int, int, int, int, int], int] = {}
    edges_list: list[tuple[int, int, int, tuple[int, int, int]]] = []  # (eid, v1, v2, w)
    faces_edges: list[tuple[int, int, int, list[int]]] = []

    for fid, b_pos, b_neg, loop in face_vert_loops:
        m = len(loop)
        e_signed = []
        for k in range(m):
            v1, s1 = loop[k]
            v2, s2 = loop[(k + 1) % m]
            w = (s2[0] - s1[0], s2[1] - s1[1], s2[2] - s1[2])
            if any(abs(c) > 1 for c in w):
                raise ValueError(f"Edge wrap {w} exceeds +/-1 on face {fid} (cell spans >1 torus period)!")
            fwd = (v1, v2, w[0], w[1], w[2])
            rev = (v2, v1, -w[0], -w[1], -w[2])
            if fwd in edge_map:
                e_signed.append(edge_map[fwd])
            elif rev in edge_map:
                e_signed.append(-edge_map[rev])
            else:
                eid = len(edges_list) + 1
                if fwd <= rev:
                    edge_map[fwd] = eid
                    edges_list.append((eid, v1, v2, w))
                    e_signed.append(eid)
                else:
                    edge_map[rev] = eid
                    edges_list.append((eid, v2, v1, (-w[0], -w[1], -w[2])))
                    e_signed.append(-eid)
        faces_edges.append((fid, b_pos, b_neg, e_signed))

    # Step 4: Assemble bodies
    body_faces = defaultdict(list)
    for fid, b_pos, b_neg, _ in faces_edges:
        body_faces[b_pos].append(fid)
        body_faces[b_neg].append(-fid)

    # Step 5: Write clean Surface Evolver .fe file
    out_fe.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        f"// {title}",
        f"// Auto-generated by laguerre_periodic.py | N={n_cells} | S_Lag={diag['S_cell']:.12f}",
        "",
        "TORUS_FILLED",
        "",
        "periods",
    ]
    for row in P:
        lines.append(f"{row[0]:.16f} {row[1]:.16f} {row[2]:.16f}")
    lines.append("")
    lines.append("vertices")
    for vid, cart in enumerate(canon_carts, start=1):
        lines.append(f"{vid} {cart[0]:.16f} {cart[1]:.16f} {cart[2]:.16f}")
    lines.append("")
    lines.append("edges")
    for eid, v1, v2, w in edges_list:
        lines.append(f"{eid} {v1} {v2} {INV_WRAP[w[0]]} {INV_WRAP[w[1]]} {INV_WRAP[w[2]]}")
    lines.append("")
    lines.append("faces")
    for fid, _, _, e_signed in faces_edges:
        lines.append(f"{fid} " + " ".join(str(e) for e in e_signed))
    lines.append("")
    lines.append("bodies")
    for bid in range(1, n_cells + 1):
        flist = " ".join(str(sf) for sf in body_faces[bid])
        lines.append(f"{bid} {flist} volume {v_target:.16f}")
    lines.append("")
    lines.append("read")
    lines.append(f"set body target {v_target:.16f};")
    lines.append("")

    out_fe.write_text("\n".join(lines))

    # Compute topological face histogram summary
    cell_face_counts = [len(c["faces"]) for c in diag["cells"]]
    gon_hist = defaultdict(int)
    for _, _, _, loop in face_vert_loops:
        gon_hist[len(loop)] += 1

    return {
        "fe_path": str(out_fe),
        "n_vertices": len(canon_carts),
        "n_edges": len(edges_list),
        "n_faces": len(faces_edges),
        "n_bodies": n_cells,
        "cell_face_counts": cell_face_counts,
        "mean_faces": float(np.mean(cell_face_counts)),
        "F_rms": float(math.sqrt(np.mean([(f - 13.397) ** 2 for f in cell_face_counts]))),
        "face_gon_hist": {str(k): int(v) for k, v in sorted(gon_hist.items())},
    }


def relax_fe_in_evolver(
    fe_path: Path,
    n_cells: int,
    v_torus: float,
    refine_levels: int = 2,
    lagrange_order: int = 0,
    dump_path: Path | None = None,
    timeout_sec: int = 180,
) -> dict[str, Any]:
    """
    Relax a TORUS_FILLED .fe file in Surface Evolver using the Opus-V1 audited safe
    normal-Newton line-search protocol (M1 linear ladder + optional high-quadrature
    Lagrange check). Always uses check_increase on + hessian_seek (never unguarded
    raw hessian on translation-null-mode periodic foams, and NEVER uses default-quadrature
    M2 as a bound).
    """
    v_target = v_torus / n_cells
    cmds = [
        f"set body target {v_target:.16f};",
        "hessian_normal on;",
        "conj_grad on;",
        "check_increase on;",
        "g 40; hessian_seek; hessian_seek; hessian_seek;",
        'printf "SE_M1 r=0 F=%d A=%.16f maxVerr=%.3e\\n", facet_count, total_area, max(body, abs(volume - target));',
    ]
    for r in range(1, refine_levels + 1):
        g_n = 40 if r <= 2 else 25
        tail_proj = " g 2;" if (r == refine_levels and dump_path is not None) else ""
        cmds.append(f"r; g {g_n}; u; V; g {g_n}; hessian_seek; hessian_seek; hessian_seek;{tail_proj}")
        cmds.append(
            f'printf "SE_M1 r={r} F=%d A=%.16f maxVerr=%.3e\\n", '
            "facet_count, total_area, max(body, abs(volume - target));"
        )
    if dump_path is not None:
        dump_path.parent.mkdir(parents=True, exist_ok=True)
        cmds.append(f'dump "{dump_path}";')

    if lagrange_order >= 2:
        q_ord = max(12, 2 * lagrange_order + 8)
        q_chk = q_ord + 6
        cmds.append(f"lagrange {lagrange_order}; integral_order_2d := {q_ord};")
        cmds.append("g 15; hessian_seek; hessian_seek; hessian_seek;")
        cmds.append(
            f'printf "SE_LAG p={lagrange_order} q={q_ord} A=%.16f maxVerr=%.3e\\n", '
            "total_area, max(body, abs(volume - target));"
        )
        cmds.append(f"integral_order_2d := {q_chk}; recalc;")
        cmds.append(f'printf "SE_LAG_CHK p={lagrange_order} q={q_chk} A=%.16f\\n", total_area;')

    cmds.append("q")
    script = "\n".join(cmds) + "\n"

    proc = subprocess.run(
        [str(EVOLVER), str(fe_path)],
        input=script,
        text=True,
        capture_output=True,
        timeout=timeout_sec,
        check=False,
    )
    out = proc.stdout + "\n" + proc.stderr
    v_cell = v_torus / n_cells
    factor = 2.0 / (n_cells * (v_cell ** (2.0 / 3.0)))

    import re
    m1_levels = []
    for m in re.finditer(r"SE_M1 r=(\d+) F=(\d+) A=([0-9eE.+\-]+) maxVerr=([0-9eE.+\-]+)", out):
        area = float(m.group(3))
        m1_levels.append(
            {
                "level": int(m.group(1)),
                "facets": int(m.group(2)),
                "total_area": area,
                "S_cell": area * factor,
                "A_sphere": (area * factor) / SPHERE_AREA,
                "max_vol_err": float(m.group(4)),
            }
        )

    lag_res = None
    ml = re.search(r"SE_LAG p=(\d+) q=(\d+) A=([0-9eE.+\-]+) maxVerr=([0-9eE.+\-]+)", out)
    if ml:
        a_l = float(ml.group(3))
        lag_res = {
            "order": int(ml.group(1)),
            "quad_order": int(ml.group(2)),
            "total_area": a_l,
            "S_cell": a_l * factor,
            "A_sphere": (a_l * factor) / SPHERE_AREA,
            "max_vol_err": float(ml.group(4)),
        }
        mc = re.search(r"SE_LAG_CHK p=(\d+) q=(\d+) A=([0-9eE.+\-]+)", out)
        if mc:
            a_c = float(mc.group(3))
            lag_res["quad_check_order"] = int(mc.group(2))
            lag_res["quad_check_S_cell"] = a_c * factor
            lag_res["quad_diff"] = abs(a_c - a_l) * factor

    # Count warnings/errors
    n_warn = out.count("WARNING")
    n_err = out.count("ERROR")

    return {
        "ok": (proc.returncode == 0 and len(m1_levels) == refine_levels + 1 and n_err == 0),
        "n_warnings": n_warn,
        "n_errors": n_err,
        "m1_levels": m1_levels,
        "best_m1_S_cell": m1_levels[-1]["S_cell"] if m1_levels else None,
        "lagrange": lag_res,
        "log_tail": out[-1200:] if (n_err > 0 or len(m1_levels) != refine_levels + 1) else "",
    }


def _self_test_g20():
    """Certify Gate G2.0 on BCC and A15 against Opus-V1 locked baselines."""
    print("=== Gate G2.0 Certification: BCC & A15 ===")
    # 1. BCC: N=2 in cubic box of volume 2 (side 2^(1/3))
    L_bcc = 2.0 ** (1.0 / 3.0)
    P_bcc = np.eye(3) * L_bcc
    u_bcc = np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]])
    d_bcc = solve_equal_volume_laguerre(u_bcc, P_bcc)
    flat_bcc_exact = 3.0 * (1.0 + 2.0 * math.sqrt(3.0)) / (4.0 ** (2.0 / 3.0))
    print(f"BCC flat S_Lag = {d_bcc['S_cell']:.15f} | exact = {flat_bcc_exact:.15f} | diff = {abs(d_bcc['S_cell'] - flat_bcc_exact):.2e}")

    # 2. A15 (Weaire-Phelan): N=8 in 2x2x2 cubic box
    P_a15 = np.eye(3) * 2.0
    u_a15 = np.array(
        [
            [0.0, 0.0, 0.0],
            [0.5, 0.5, 0.5],
            [0.25, 0.0, 0.5],
            [0.75, 0.0, 0.5],
            [0.0, 0.5, 0.25],
            [0.0, 0.5, 0.75],
            [0.5, 0.25, 0.0],
            [0.5, 0.75, 0.0],
        ]
    )
    d_a15_vor = compute_power_diagram(u_a15, P_a15)
    print(f"A15 unweighted Voronoi vols: min={d_a15_vor['volumes'].min():.6f}, max={d_a15_vor['volumes'].max():.6f}, S_vor={d_a15_vor['S_cell']:.9f}")
    d_a15 = solve_equal_volume_laguerre(u_a15, P_a15)
    c_eq = 2.0 ** (1.0 / 3.0)
    flat_wp_exact = 1.5 + 1.5 * math.sqrt(6.0) + (6.0 * math.sqrt(5.0) - 4.0 * math.sqrt(6.0) - 3.0) * (c_eq ** 2) / 8.0
    print(f"A15 equal-vol S_Lag = {d_a15['S_cell']:.15f} | exact = {flat_wp_exact:.15f} | diff = {abs(d_a15['S_cell'] - flat_wp_exact):.2e} (iters={d_a15['newton_iters']}, maxVerr={d_a15['max_vol_rel_err']:.2e})")

    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        fe_bcc = td_p / "cert_bcc.fe"
        fe_a15 = td_p / "cert_a15.fe"
        info_bcc = export_to_fe(d_bcc, fe_bcc, "Cert BCC")
        info_a15 = export_to_fe(d_a15, fe_a15, "Cert A15")
        print("BCC exported:", info_bcc)
        print("A15 exported:", info_a15)
        res_bcc = relax_fe_in_evolver(fe_bcc, 2, 2.0, refine_levels=3, lagrange_order=4, dump_path=td_p / "bcc_r3.dmp")
        res_a15 = relax_fe_in_evolver(fe_a15, 8, 8.0, refine_levels=2, lagrange_order=4, dump_path=td_p / "a15_r2.dmp")
        print(f"BCC SE: M1 r3={res_bcc['best_m1_S_cell']:.12f} | Lag p4={res_bcc['lagrange']['S_cell']:.12f} (qdiff={res_bcc['lagrange']['quad_diff']:.2e})")
        print(f"A15 SE: M1 r2={res_a15['best_m1_S_cell']:.12f} | Lag p4={res_a15['lagrange']['S_cell']:.12f} (qdiff={res_a15['lagrange']['quad_diff']:.2e})")
        # Run verify_mesh_geometry.py on both exported dumps!
        from verify_mesh_geometry import unwrap_and_verify
        vb = unwrap_and_verify(td_p / "bcc_r3.dmp")
        va = unwrap_and_verify(td_p / "a15_r2.dmp")
        print("BCC independent geom verify:", vb["checks"], "doubling=", vb["shared_face_doubling_ratio"])
        print("A15 independent geom verify:", va["checks"], "doubling=", va["shared_face_doubling_ratio"])


if __name__ == "__main__":
    _self_test_g20()
