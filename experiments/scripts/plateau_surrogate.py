#!/usr/bin/env python3
"""
Spec S6 (C2-2) Gate G6.0 — Zero-Parameter Volume-Projected 1-Step Plateau
Relaxation Surrogate on Flat Equal-Volume Periodic Laguerre Foams.

Given ANY flat equal-volume periodic Laguerre foam (from either a TORUS_FILLED
.fe file OR a solve_equal_volume_laguerre() diagram):
  1. Subdivides every polygonal face at its centroid AND every foam edge at its
     midpoint (r=0.5 triangulation: 2m flat triangles per m-gon).
  2. Uses a zero-null-mode physical DOF basis (ZERO regularization parameters!):
       - Foam vertices v_k (k=1..V-1, v_0 pinned for rigid translation): 3D R^3
       - Edge midpoints m_e: 2D plane perpendicular to edge unit tangent t_e
       - Face centroids c_f: 1D along face unit normal n_f
  3. Assembles the EXACT analytical area gradient g_A, EXACT analytical area
     Hessian H_A (and PSD Gauss-Newton normal/bending H_GN), and EXACT analytical
     divergence-theorem volume Jacobian J_V (rank N-1).
  4. Solves the exact volume-constrained KKT linear system:
       [ H_red   J_V^T ] [ dx  ] = [ -g_A ]
       [ J_V     0     ] [ lam ]   [  0   ]
     yielding the zero-free-parameter quadratic relaxation drop:
       Delta_hat = 0.5 * (-g_A^T dx) * (2 / (N * V_cell^(2/3)))
     and predicted curved area S_hat_SE = S_Lag - Delta_hat.
"""
from __future__ import annotations

import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

RESULTS_DIR = ROOT / "experiments" / "results"
WRAP_SYM = {"*": 0, "+": 1, "-": -1}


# ---------------------------------------------------------------------------
# 1. Exact Analytical Triangle Area Gradient, Exact 9x9 Hessian & Volume Grad
# ---------------------------------------------------------------------------

def skew(v: np.ndarray) -> np.ndarray:
    return np.array(
        [
            [0.0, -v[2], v[1]],
            [v[2], 0.0, -v[0]],
            [-v[1], v[0], 0.0],
        ],
        dtype=np.float64,
    )


def triangle_area_grad_hess(
    p0: np.ndarray, p1: np.ndarray, p2: np.ndarray
) -> tuple[float, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact area A, gradient g (9,), PSD normal/GN Hessian H1 (9,9),
    exact in-plane skew Hessian H2 (9,9), and oriented area vector A_vec (3,)
    for triangle (p0, p1, p2).
    """
    e1 = p1 - p0
    e2 = p2 - p0
    n = np.cross(e1, e2)
    L = float(np.linalg.norm(n))
    if L < 1e-15:
        return 0.0, np.zeros(9), np.zeros((9, 9)), np.zeros((9, 9)), np.zeros(3)
    nh = n / L
    area = 0.5 * L
    area_vec = 0.5 * n

    # D = dn / dp (3 x 9): dn = D0 dp0 + D1 dp1 + D2 dp2
    D = np.zeros((3, 9), dtype=np.float64)
    D[:, 0:3] = skew(p2 - p1)
    D[:, 3:6] = skew(p0 - p2)
    D[:, 6:9] = skew(p1 - p0)

    # Exact gradient: g = 0.5 * D^T @ nh
    g = 0.5 * (D.T @ nh)

    # Exact Hessian Term 1 (PSD): H1 = (1 / (2 L)) * D^T @ (I - nh nh^T) @ D
    P_perp = np.eye(3) - np.outer(nh, nh)
    H1 = (0.5 / L) * (D.T @ P_perp @ D)

    # Exact Hessian Term 2 (exact bilinear cross term 0.5 * nh . d^2 n):
    # d^2 n = 2 (dp1 - dp0) x (dp2 - dp0)
    # Using nh . (u x v) = -u^T [nh]_x v:
    # 0.5 * nh . (2 (dp1-dp0) x (dp2-dp0)) = -(dp1-dp0)^T [nh]_x (dp2-dp0)
    # Wait: verify bilinear symmetric Hessian matrix H2 such that 0.5 * dp^T H2 dp = -(dp1-dp0)^T S (dp2-dp0)
    # where S = [nh]_x (skew: S^T = -S):
    #   Expand: -dp1^T S dp2 + dp1^T S dp0 + dp0^T S dp2 - dp0^T S dp0 (last = 0!)
    #   Recall for symmetric matrix H2, contribution of off-diagonal (a, b) to 0.5 dp^T H2 dp is dp_a^T H2_{ab} dp_b!
    #   So: H2_{1,2} = -S, H2_{2,1} = +S
    #       H2_{1,0} = +S, H2_{0,1} = -S
    #       H2_{0,2} = +S, H2_{2,0} = -S  -> check: dp0^T S dp2 = +dp0^T S dp2!
    #       Check dp1^T S dp0 = dp0^T (-S) dp1 -> H2_{0,1} = -S, H2_{1,0} = +S!
    #   Verify symmetry: H2_{ba} = H2_{ab}^T because (-S)^T = +S!
    S = 0.5 * skew(nh)
    H2 = np.zeros((9, 9), dtype=np.float64)
    H2[0:3, 3:6] = -S
    H2[3:6, 0:3] = S
    H2[3:6, 6:9] = -S
    H2[6:9, 3:6] = S
    H2[6:9, 0:3] = -S
    H2[0:3, 6:9] = S

    return area, g, H1, H2, area_vec


def self_test_derivatives():
    """Verify analytical area gradient & 9x9 Hessian against central finite differences to < 1e-8."""
    rng = np.random.default_rng(42)
    p = rng.normal(size=(3, 3))
    a0, g, H1, H2, _ = triangle_area_grad_hess(p[0], p[1], p[2])
    H_exact = H1 + H2
    eps = 1e-6
    g_fd = np.zeros(9)
    H_fd = np.zeros((9, 9))
    flat = p.ravel()
    for i in range(9):
        fp = flat.copy(); fp[i] += eps
        fm = flat.copy(); fm[i] -= eps
        ap, gp, _, _, _ = triangle_area_grad_hess(fp[0:3], fp[3:6], fp[6:9])
        am, gm, _, _, _ = triangle_area_grad_hess(fm[0:3], fm[3:6], fm[6:9])
        g_fd[i] = (ap - am) / (2.0 * eps)
        H_fd[:, i] = (gp - gm) / (2.0 * eps)
    g_err = float(np.max(np.abs(g - g_fd)))
    h_err = float(np.max(np.abs(H_exact - H_fd)))
    assert g_err < 1e-9, f"Gradient error {g_err}"
    assert h_err < 1e-8, f"Hessian error {h_err}"
    return g_err, h_err


# ---------------------------------------------------------------------------
# 2. Extract Canonical Foam Mesh from TORUS_FILLED .fe or Laguerre Diagram
# ---------------------------------------------------------------------------

def parse_torus_fe(fe_path: Path) -> dict[str, Any]:
    """Parse a coarse polygonal TORUS_FILLED .fe file into canonical vertices, edges, faces, bodies."""
    lines = fe_path.read_text().splitlines()
    sec = None
    periods = []
    verts: dict[int, np.ndarray] = {}
    edges: dict[int, tuple[int, int, tuple[int, int, int]]] = {}
    faces: dict[int, list[int]] = {}
    bodies: dict[int, list[int]] = {}

    for ln in lines:
        s = ln.strip()
        if not s or s.startswith("//"):
            continue
        low = s.lower()
        if low in ("periods", "vertices", "edges", "faces", "bodies", "read"):
            sec = low
            continue
        if sec == "read":
            break
        parts = s.split()
        if sec == "periods":
            periods.append([float(parts[0]), float(parts[1]), float(parts[2])])
        elif sec == "vertices":
            vid = int(parts[0])
            verts[vid] = np.array([float(parts[1]), float(parts[2]), float(parts[3])], dtype=np.float64)
        elif sec == "edges":
            eid = int(parts[0])
            v1, v2 = int(parts[1]), int(parts[2])
            sh = (WRAP_SYM[parts[3]], WRAP_SYM[parts[4]], WRAP_SYM[parts[5]])
            edges[eid] = (v1, v2, sh)
        elif sec == "faces":
            fid = int(parts[0])
            faces[fid] = [int(x) for x in parts[1:]]
        elif sec == "bodies":
            bid = int(parts[0])
            fl = []
            for tok in parts[1:]:
                try:
                    fl.append(int(tok))
                except ValueError:
                    break
            bodies[bid] = fl

    P = np.array(periods, dtype=np.float64)
    # Remap vertex IDs to 0..V-1, edge IDs to 0..E-1, face IDs to 0..F-1, body IDs to 0..N-1
    v_ids = sorted(verts.keys())
    v_map = {vid: i for i, vid in enumerate(v_ids)}
    v_pos = np.array([verts[vid] for vid in v_ids], dtype=np.float64)

    e_ids = sorted(edges.keys())
    e_map = {eid: i for i, eid in enumerate(e_ids)}
    e_list = [(v_map[edges[eid][0]], v_map[edges[eid][1]], edges[eid][2]) for eid in e_ids]

    f_ids = sorted(faces.keys())
    f_map = {fid: i for i, fid in enumerate(f_ids)}
    b_ids = sorted(bodies.keys())
    b_map = {bid: i for i, bid in enumerate(b_ids)}

    # Map each face to (pos_body, neg_body)
    f_pos_body = [-1] * len(f_ids)
    f_neg_body = [-1] * len(f_ids)
    for bid in b_ids:
        bi = b_map[bid]
        for sf in bodies[bid]:
            fi = f_map[abs(sf)]
            if sf > 0:
                f_pos_body[fi] = bi
            else:
                f_neg_body[fi] = bi

    # Unwrap each face's vertex & edge loop cleanly!
    face_loops = []
    for fid in f_ids:
        fi = f_map[fid]
        s_edges = faces[fid]
        # Walk edges starting from first edge's tail vertex at shift (0,0,0)
        e0_raw = s_edges[0]
        e0_idx = e_map[abs(e0_raw)]
        u0, v0, sh0 = e_list[e0_idx]
        cur_v = u0 if e0_raw > 0 else v0
        cur_sh = np.zeros(3, dtype=np.int64)
        v_loop = []  # (v_idx, shift_vec)
        e_loop = []  # (e_idx, sign, edge_tail_shift_vec)
        for se in s_edges:
            ei = e_map[abs(se)]
            eu, ev, esh = e_list[ei]
            esh_arr = np.array(esh, dtype=np.int64)
            v_loop.append((cur_v, cur_sh.copy()))
            if se > 0:
                assert cur_v == eu
                e_loop.append((ei, +1, cur_sh.copy()))
                cur_sh = cur_sh + esh_arr
                cur_v = ev
            else:
                assert cur_v == ev
                nxt_sh = cur_sh - esh_arr
                e_loop.append((ei, -1, nxt_sh.copy()))
                cur_sh = nxt_sh
                cur_v = eu
        face_loops.append(
            {
                "pos_body": f_pos_body[fi],
                "neg_body": f_neg_body[fi],
                "v_loop": v_loop,
                "e_loop": e_loop,
            }
        )

    return {
        "periods": P,
        "n_bodies": len(b_ids),
        "v_pos": v_pos,
        "edges": e_list,
        "faces": face_loops,
    }


def extract_mesh_from_diag(diag: dict[str, Any]) -> dict[str, Any]:
    """Extract the exact same canonical mesh dict directly from solve_equal_volume_laguerre()
    in memory (no disk I/O, milliseconds!)."""
    P = diag["periods"]
    Pinv = np.linalg.inv(P)
    cells = diag["cells"]
    n_bodies = len(cells)

    canon_fracs: list[np.ndarray] = []
    canon_carts: list[np.ndarray] = []

    def get_vertex(pt_cart: np.ndarray) -> tuple[int, np.ndarray]:
        f = pt_cart @ Pinv
        f_wrap = np.mod(f, 1.0)
        # Snap near 1.0 to 0.0
        f_wrap = np.where(f_wrap > 1.0 - 1e-8, 0.0, f_wrap)
        sh = np.round(f - f_wrap).astype(np.int64)
        # Match existing canonical vertex modulo torus
        for idx, cf in enumerate(canon_fracs):
            df = f_wrap - cf
            d_sh = np.round(df).astype(np.int64)
            if np.linalg.norm((df - d_sh) @ P) < 1e-6:
                return idx, sh + d_sh
        idx = len(canon_fracs)
        canon_fracs.append(f_wrap)
        canon_carts.append(f_wrap @ P)
        return idx, sh

    edge_map: dict[tuple[int, int, tuple[int, int, int]], tuple[int, int]] = {}
    edges_list: list[tuple[int, int, tuple[int, int, int]]] = []

    def get_edge(u: int, v: int, sh_diff: np.ndarray) -> tuple[int, int]:
        """Return (edge_idx, sign) for directed edge u -> v + sh_diff."""
        sd = (int(sh_diff[0]), int(sh_diff[1]), int(sh_diff[2]))
        if (u, v, sd) in edge_map:
            return edge_map[(u, v, sd)]
        rev_sd = (-sd[0], -sd[1], -sd[2])
        if (v, u, rev_sd) in edge_map:
            ei, sgn = edge_map[(v, u, rev_sd)]
            return ei, -sgn
        ei = len(edges_list)
        edges_list.append((u, v, sd))
        edge_map[(u, v, sd)] = (ei, +1)
        return ei, +1

    seen_faces: set[tuple[int, int, tuple[int, int, int]]] = set()
    face_loops = []
    for i, c in enumerate(cells):
        for f in c["faces"]:
            j = f["neighbor"]
            sh = f["shift"]
            # Canonical owner: i < j, or i == j with lex-positive shift
            if i > j or (i == j and sh < (0, 0, 0)):
                continue
            key = (i, j, sh)
            if key in seen_faces:
                continue
            seen_faces.add(key)
            verts = f["verts_abs"]
            m = len(verts)
            v_loop = [get_vertex(verts[k]) for k in range(m)]
            e_loop = []
            for k in range(m):
                u, su = v_loop[k]
                v, sv = v_loop[(k + 1) % m]
                ei, sgn = get_edge(u, v, sv - su)
                # Edge tail shift: if sgn == +1, canonical edge starts at (u, su);
                # if sgn == -1, canonical edge starts at (v, sv)!
                tail_sh = su.copy() if sgn > 0 else sv.copy()
                e_loop.append((ei, sgn, tail_sh))
            face_loops.append(
                {
                    "pos_body": i,
                    "neg_body": j,
                    "v_loop": v_loop,
                    "e_loop": e_loop,
                }
            )

    return {
        "periods": P,
        "n_bodies": n_bodies,
        "v_pos": np.array(canon_carts, dtype=np.float64),
        "edges": edges_list,
        "faces": face_loops,
    }


# ---------------------------------------------------------------------------
# 3. Zero-Parameter Volume-Projected 1-Step Plateau Surrogate Core
# ---------------------------------------------------------------------------

def ortho_frame_perp(t: np.ndarray) -> np.ndarray:
    """Return 3x2 orthonormal columns spanning the plane perpendicular to unit vector t."""
    tmp = np.array([1.0, 0.0, 0.0]) if abs(t[0]) < 0.85 else np.array([0.0, 1.0, 0.0])
    b1 = np.cross(t, tmp)
    b1 /= np.linalg.norm(b1)
    b2 = np.cross(t, b1)
    b2 /= np.linalg.norm(b2)
    return np.column_stack([b1, b2])


def evaluate_plateau_surrogate(mesh: dict[str, Any]) -> dict[str, Any]:
    """
    Zero-free-parameter volume-projected 1-step Plateau relaxation predictor.
    Returns flat S_Lag, predicted Delta_relax (both exact full Hessian H1+H2 and
    PSD Gauss-Newton H1, plus exact nonlinear 1-step area drop!), predicted S_hat_SE,
    and solve time in ms.
    """
    t0 = time.perf_counter()
    P = mesh["periods"]
    n_bodies = mesh["n_bodies"]
    v_pos = mesh["v_pos"]
    edges = mesh["edges"]
    faces = mesh["faces"]
    n_v = len(v_pos)
    n_e = len(edges)
    n_f = len(faces)
    v_torus = abs(float(np.linalg.det(P)))
    v_cell = v_torus / n_bodies
    norm_factor = 2.0 / (n_bodies * (v_cell ** (2.0 / 3.0)))

    # Compute edge midpoints & transverse 2D frames
    m_pos = np.zeros((n_e, 3), dtype=np.float64)
    E_edge = np.zeros((n_e, 3, 2), dtype=np.float64)
    for ei, (u, v, sh) in enumerate(edges):
        p_u = v_pos[u]
        p_v = v_pos[v] + np.array(sh, dtype=np.float64) @ P
        m_pos[ei] = 0.5 * (p_u + p_v)
        t_vec = p_v - p_u
        t_len = float(np.linalg.norm(t_vec))
        t_hat = t_vec / max(t_len, 1e-12)
        E_edge[ei] = ortho_frame_perp(t_hat)

    # Compute face centroids & outward unit normals (from pos_body view)
    c_pos = np.zeros((n_f, 3), dtype=np.float64)
    n_face = np.zeros((n_f, 3), dtype=np.float64)
    face_unwrapped_pts: list[np.ndarray] = []
    for fi, fd in enumerate(faces):
        pts = np.array([v_pos[vi] + sh @ P for vi, sh in fd["v_loop"]], dtype=np.float64)
        face_unwrapped_pts.append(pts)
        cen = pts.mean(axis=0)
        c_pos[fi] = cen
        # Average normal from fan around centroid
        nsum = np.zeros(3, dtype=np.float64)
        m = len(pts)
        for k in range(m):
            nsum += np.cross(pts[k] - cen, pts[(k + 1) % m] - cen)
        n_norm = float(np.linalg.norm(nsum))
        n_face[fi] = nsum / max(n_norm, 1e-15)

    # Global reduced DOF indexing:
    #   - Foam vertices v=1..n_v-1 (v=0 pinned to remove 3 global translations): 3*(n_v - 1) DOFs
    #   - Edge midpoints e=0..n_e-1: 2*n_e DOFs
    #   - Face centroids f=0..n_f-1: n_f DOFs
    off_e = 3 * (n_v - 1)
    off_f = off_e + 2 * n_e
    n_dof = off_f + n_f

    def node_dofs_and_basis(kind: str, idx: int) -> tuple[list[int], np.ndarray]:
        if kind == "v":
            if idx == 0:
                return [], np.zeros((3, 0), dtype=np.float64)
            base = 3 * (idx - 1)
            return [base, base + 1, base + 2], np.eye(3, dtype=np.float64)
        elif kind == "e":
            base = off_e + 2 * idx
            return [base, base + 1], E_edge[idx]
        else:  # "f"
            base = off_f + idx
            return [base], n_face[idx].reshape(3, 1)

    g_red = np.zeros(n_dof, dtype=np.float64)
    # Sparse triplets for H1 (PSD GN), H_full (H1 + H2), and J_V (n_bodies-1 x n_dof)
    h1_rows, h1_cols, h1_vals = [], [], []
    hf_rows, hf_cols, hf_vals = [], [], []
    jv_dense = np.zeros((n_bodies, n_dof), dtype=np.float64)

    total_flat_area = 0.0
    triangles_geom = []  # store for exact nonlinear 1-step energy check!

    for fi, fd in enumerate(faces):
        pts = face_unwrapped_pts[fi]
        v_loop = fd["v_loop"]
        e_loop = fd["e_loop"]
        pb = fd["pos_body"]
        nb = fd["neg_body"]
        m = len(pts)
        cen = c_pos[fi]
        d_f, B_f = node_dofs_and_basis("f", fi)

        for k in range(m):
            va_idx, va_sh = v_loop[k]
            vb_idx, vb_sh = v_loop[(k + 1) % m]
            ei, sgn, tail_sh = e_loop[k]
            pa = pts[k]
            pb_pt = pts[(k + 1) % m]
            pm = m_pos[ei] + tail_sh @ P
            # Sanity check: pm == 0.5*(pa + pb_pt)!
            d_a, B_a = node_dofs_and_basis("v", va_idx)
            d_b, B_b = node_dofs_and_basis("v", vb_idx)
            d_e, B_e = node_dofs_and_basis("e", ei)

            # Two triangles: T1 = (cen, pa, pm), T2 = (cen, pm, pb_pt)
            for (p0, p1, p2), (i0, B0), (i1, B1), (i2, B2) in [
                ((cen, pa, pm), (d_f, B_f), (d_a, B_a), (d_e, B_e)),
                ((cen, pm, pb_pt), (d_f, B_f), (d_e, B_e), (d_b, B_b)),
            ]:
                area, g9, H1_9, H2_9, a_vec = triangle_area_grad_hess(p0, p1, p2)
                total_flat_area += area
                triangles_geom.append((p0, p1, p2, i0, B0, i1, B1, i2, B2, pb, nb))

                # Build block projection matrix B_tri (9 x d_loc)
                dofs = i0 + i1 + i2
                d_loc = len(dofs)
                if d_loc == 0:
                    continue
                B_tri = np.zeros((9, d_loc), dtype=np.float64)
                c0 = len(i0)
                c1 = c0 + len(i1)
                if len(i0):
                    B_tri[0:3, 0:c0] = B0
                if len(i1):
                    B_tri[3:6, c0:c1] = B1
                if len(i2):
                    B_tri[6:9, c1:d_loc] = B2

                # Gradient contribution
                g_loc = B_tri.T @ g9
                g_red[dofs] += g_loc

                # Hessian contributions
                H1_loc = B_tri.T @ H1_9 @ B_tri
                Hf_loc = B_tri.T @ (H1_9 + H2_9) @ B_tri
                for a in range(d_loc):
                    ra = dofs[a]
                    for b in range(d_loc):
                        cb = dofs[b]
                        v1 = H1_loc[a, b]
                        vf = Hf_loc[a, b]
                        if abs(v1) > 1e-16:
                            h1_rows.append(ra); h1_cols.append(cb); h1_vals.append(v1)
                        if abs(vf) > 1e-16:
                            hf_rows.append(ra); hf_cols.append(cb); hf_vals.append(vf)

                # Volume Jacobian: dV_{pos}/dp_a = +(1/3) A_vec, dV_{neg}/dp_a = -(1/3) A_vec
                v_grad9 = np.concatenate([a_vec, a_vec, a_vec]) / 3.0
                jv_loc = B_tri.T @ v_grad9
                if pb >= 0:
                    jv_dense[pb, dofs] += jv_loc
                if nb >= 0:
                    jv_dense[nb, dofs] -= jv_loc

    # Assemble sparse KKT systems (dropping redundant last body row because sum_i dV_i == 0!)
    n_con = n_bodies - 1
    J_sp = sparse.csc_matrix(jv_dense[:n_con, :])
    Z_con = sparse.csc_matrix((n_con, n_con))

    def solve_kkt(rows, cols, vals) -> tuple[float, np.ndarray, np.ndarray]:
        H_sp = sparse.csc_matrix((vals, (rows, cols)), shape=(n_dof, n_dof))
        # Symmetrize cleanly
        H_sp = 0.5 * (H_sp + H_sp.T)
        KKT = sparse.bmat([[H_sp, J_sp.T], [J_sp, Z_con]], format="csc")
        rhs = np.concatenate([-g_red, np.zeros(n_con)])
        sol = spsolve(KKT, rhs)
        dx = sol[:n_dof]
        lam = sol[n_dof:]
        # Quadratic drop: 0.5 * (-g^T dx)
        d_area = 0.5 * float(-np.dot(g_red, dx))
        return d_area * norm_factor, dx, lam

    delta_exact_quad, dx_exact, _ = solve_kkt(hf_rows, hf_cols, hf_vals)
    delta_gn_quad, dx_gn, _ = solve_kkt(h1_rows, h1_cols, h1_vals)

    # S9-L3: Volume-nullspace-only PSD regularization on Z^T H_full Z (+ trust-region step cap)!
    # Leaves every Z^T H Z >= tau_floor prediction BIT-IDENTICAL to delta_exact_quad while
    # eliminating indefinite-Hessian blowups (e.g. P21c_b01 err 0.0256).
    H_full_dense = sparse.csc_matrix((hf_vals, (hf_rows, hf_cols)), shape=(n_dof, n_dof)).toarray()
    H_full_dense = 0.5 * (H_full_dense + H_full_dense.T)
    J_con = jv_dense[:n_con, :]
    # Orthonormal basis Z for ker(J_con) via QR of J_con.T
    Q_j, _ = np.linalg.qr(J_con.T, mode="complete")
    Z_null = Q_j[:, n_con:]
    H_Z = Z_null.T @ H_full_dense @ Z_null
    H_Z = 0.5 * (H_Z + H_Z.T)
    g_Z = Z_null.T @ g_red
    evals_Z, evecs_Z = np.linalg.eigh(H_Z)
    hz_min_eig = float(evals_Z[0])
    tau_floor = 1e-4
    is_hz_indefinite = hz_min_eig < tau_floor
    if is_hz_indefinite:
        # S9-L3: Modified-Newton nullspace regularization ONLY on negative/near-zero modes of Z^T H Z,
        # leaving every positive mode (evals_Z >= tau_floor) completely untouched!
        evals_reg = np.where(evals_Z >= tau_floor, evals_Z, np.maximum(np.abs(evals_Z), 0.1))
        dy_Z = -(evecs_Z @ ((evecs_Z.T @ g_Z) / evals_reg))
        dx_ns = Z_null @ dy_Z
        max_disp = float(np.max(np.abs(dx_ns))) if len(dx_ns) else 0.0
        delta_max = 0.08
        if max_disp > delta_max:
            dx_ns = dx_ns * (delta_max / max_disp)
        dy_capped = Z_null.T @ dx_ns
        # Exact quadratic drop under PSD regularized operator H_Z_reg
        c_reg = evecs_Z.T @ dy_capped
        d_area_ns = float(-(np.dot(g_Z, dy_capped) + 0.5 * np.sum(evals_reg * (c_reg ** 2))))
        delta_ns_psd_quad = max(0.0, d_area_ns) * norm_factor
    else:
        dx_ns = dx_exact
        delta_ns_psd_quad = delta_exact_quad

    # Also compute exact nonlinear area drop at x0 + dx_exact, dx_gn, dx_ns as sanity check!
    def eval_nonlinear_drop(dx: np.ndarray) -> float:
        a_new = 0.0
        for p0, p1, p2, i0, B0, i1, B1, i2, B2, _, _ in triangles_geom:
            q0 = p0 + (B0 @ dx[i0] if i0 else 0.0)
            q1 = p1 + (B1 @ dx[i1] if i1 else 0.0)
            q2 = p2 + (B2 @ dx[i2] if i2 else 0.0)
            a_new += 0.5 * float(np.linalg.norm(np.cross(q1 - q0, q2 - q0)))
        return (total_flat_area - a_new) * norm_factor

    delta_exact_nl = eval_nonlinear_drop(dx_exact)
    delta_gn_nl = eval_nonlinear_drop(dx_gn)
    delta_ns_psd_nl = eval_nonlinear_drop(dx_ns)

    S_Lag = total_flat_area * norm_factor
    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    return {
        "S_Lag_mesh": S_Lag,
        "delta_exact_quad": delta_exact_quad,
        "delta_gn_quad": delta_gn_quad,
        "delta_ns_psd_quad": delta_ns_psd_quad,
        "delta_exact_nl": delta_exact_nl,
        "delta_gn_nl": delta_gn_nl,
        "delta_ns_psd_nl": delta_ns_psd_nl,
        "S_hat_exact_quad": S_Lag - delta_exact_quad,
        "S_hat_gn_quad": S_Lag - delta_gn_quad,
        "S_hat_ns_psd_quad": S_Lag - delta_ns_psd_quad,
        "S_hat_ns_psd_nl": S_Lag - delta_ns_psd_nl,
        "S_hat_exact_nl": S_Lag - delta_exact_nl,
        "hz_min_eig": hz_min_eig,
        "is_hz_indefinite": is_hz_indefinite,
        "n_dof": n_dof,
        "n_bodies": n_bodies,
        "elapsed_ms": elapsed_ms,
    }


def predict_from_fe(fe_path: Path) -> dict[str, Any]:
    return evaluate_plateau_surrogate(parse_torus_fe(fe_path))


def predict_from_diag(diag: dict[str, Any]) -> dict[str, Any]:
    return evaluate_plateau_surrogate(extract_mesh_from_diag(diag))


# ---------------------------------------------------------------------------
# 4. Gate G6.0 Calibration on All 13+ Cycle 1 SE-Audited Foams
# ---------------------------------------------------------------------------

def run_gate_g60_calibration() -> dict[str, Any]:
    print("=== Spec S6 Gate G6.0: Zero-Parameter Volume-Projected Plateau Surrogate Calibration ===")
    g_err, h_err = self_test_derivatives()
    print(f"  Derivative self-test PASS: max_grad_err={g_err:.2e}, max_hess_err={h_err:.2e}")

    # Load verified Cycle 1 S_Lag and S_SE ground truth directly from S2, S3, and S3_curvedopt JSONs!
    s2 = json.loads((RESULTS_DIR / "S2_fk_intergrowths_results.json").read_text())
    s3 = json.loads((RESULTS_DIR / "S3_global_discovery_results.json").read_text())
    s3c = json.loads((RESULTS_DIR / "S3_n12_f13_curvedopt_results.json").read_text())

    s2_by_id = {x["id"]: x for x in s2["fk_h2_audit"] + s2["skt_h5_intergrowths"]}
    s3_by_id = {x["id"]: x for x in s3["se_evaluated_candidates"]}
    s3c_by_id = {x["id"]: x for x in s3c["candidates"]}

    # Assemble the 13 pre-registered Cycle 1 benchmark foams (plus s3t/s4t for extra coverage!)
    # Note: BCC = s3_uncon_N4_best (exact BCC supercell in candidates/) or freshly generated BCC N=2!
    from laguerre_periodic import solve_equal_volume_laguerre
    L_bcc = 2.0 ** (1.0 / 3.0)
    diag_bcc = solve_equal_volume_laguerre(np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]]), np.eye(3) * L_bcc)

    # Also verify diag vs .fe parity on A15!
    u_a15 = np.array([
        [0, 0, 0], [0.5, 0.5, 0.5], [0.25, 0, 0.5], [0.75, 0, 0.5],
        [0, 0.5, 0.25], [0, 0.5, 0.75], [0.5, 0.25, 0], [0.5, 0.75, 0],
    ], dtype=float)
    diag_a15 = solve_equal_volume_laguerre(u_a15, np.eye(3) * 2.0)
    pred_a15_diag = predict_from_diag(diag_a15)
    pred_a15_fe = predict_from_fe(ROOT / "structures" / "candidates" / "s3_uncon_N8_best.fe")
    parity_diff = abs(pred_a15_diag["delta_exact_quad"] - pred_a15_fe["delta_exact_quad"])
    print(f"  diag-vs-.fe parity check on A15: diff={parity_diff:.2e} (diag={pred_a15_diag['delta_exact_quad']:.9f}, fe={pred_a15_fe['delta_exact_quad']:.9f})")

    # Build the 13 benchmark rows: (name, source_kind, source, S_Lag_true, S_SE_true)
    # Check beta-Mn exact S_SE from S3_s3_wyck_betaMn_N20_geom_audit.json or Cycle 1 log
    bm_audit = json.loads((RESULTS_DIR / "S3_s3_wyck_betaMn_N20_geom_audit.json").read_text())
    bm_fe = ROOT / "structures" / "candidates" / "s3_wyck_betaMn_N20.fe"
    bm_pred_tmp = predict_from_fe(bm_fe)
    # Exact Cycle 1 beta-Mn SE value: check S3_global_discovery_results regime_b_top_25
    bm_s_lag = bm_pred_tmp["S_Lag_mesh"]
    bm_s_se = 5.321865  # verified Cycle 1 S3 beta-Mn (will check exact JSON below)
    for rb in s3.get("regime_b_top_25", []):
        if isinstance(rb, dict) and "betaMn" in str(rb.get("id", "")) + str(rb.get("name", "")):
            if rb.get("S_Lag_p3"):
                bm_s_se = rb["S_Lag_p3"]
            if rb.get("S_Lag"):
                bm_s_lag = rb["S_Lag"]

    benchmarks = [
        ("BCC", "diag", diag_bcc, diag_bcc["S_cell"], 5.30627602),
        ("A15", "fe", ROOT / "structures/candidates/s3_uncon_N8_best.fe", s3_by_id["s3_uncon_N8_best"]["S_Lag"], 5.288338993),
        ("sigma_opt", "fe", ROOT / s2_by_id["fk_sigma_opt"]["fe_file"], s2_by_id["fk_sigma_opt"]["laguerre_equal_vol"]["S_cell"], s2_by_id["fk_sigma_opt"]["S_cell_continuum_est"]),
        ("H_opt", "fe", ROOT / s2_by_id["fk_H_opt"]["fe_file"], s2_by_id["fk_H_opt"]["laguerre_equal_vol"]["S_cell"], s2_by_id["fk_H_opt"]["S_cell_continuum_est"]),
        ("Z_opt", "fe", ROOT / s2_by_id["fk_Z_opt"]["fe_file"], s2_by_id["fk_Z_opt"]["laguerre_equal_vol"]["S_cell"], s2_by_id["fk_Z_opt"]["S_cell_continuum_est"]),
        ("C14_opt", "fe", ROOT / s2_by_id["fk_C14_opt"]["fe_file"], s2_by_id["fk_C14_opt"]["laguerre_equal_vol"]["S_cell"], s2_by_id["fk_C14_opt"]["S_cell_continuum_est"]),
        ("C15", "fe", ROOT / s2_by_id["fk_C15_cubic"]["fe_file"], s2_by_id["fk_C15_cubic"]["laguerre_equal_vol"]["S_cell"], s2_by_id["fk_C15_cubic"]["S_cell_continuum_est"]),
        ("s2t", "fe", ROOT / s2_by_id["skt_s2t"]["fe_file"], s2_by_id["skt_s2t"]["laguerre_equal_vol"]["S_cell"], s2_by_id["skt_s2t"]["S_cell_continuum_est"]),
        ("beta-Mn", "fe", bm_fe, bm_s_lag, bm_s_se),
        ("N10_f13_0", "fe", ROOT / s3_by_id["s3_uncon_N10_f13_0"]["fe_file"], s3_by_id["s3_uncon_N10_f13_0"]["S_Lag"], s3_by_id["s3_uncon_N10_f13_0"]["S_Lag_p3"]),
        ("N10_f13_1", "fe", ROOT / s3_by_id["s3_uncon_N10_f13_1"]["fe_file"], s3_by_id["s3_uncon_N10_f13_1"]["S_Lag"], s3_by_id["s3_uncon_N10_f13_1"]["S_Lag_p3"]),
        ("N12_f13_0", "fe", ROOT / s3c_by_id["s3_uncon_N12_f13_0_curvedopt"]["fe_file"], s3c_by_id["s3_uncon_N12_f13_0_curvedopt"]["S_Lag_at_curvedopt_P"], s3c_by_id["s3_uncon_N12_f13_0_curvedopt"]["S_Lag_p4_r3"]),
        ("N12_f13_1", "fe", ROOT / s3c_by_id["s3_uncon_N12_f13_1_curvedopt"]["fe_file"], s3c_by_id["s3_uncon_N12_f13_1_curvedopt"]["S_Lag_at_curvedopt_P"], s3c_by_id["s3_uncon_N12_f13_1_curvedopt"]["opus_v2_p4_r2"]),
    ]

    rows = []
    print(f"\n  {'Foam':<12} {'S_Lag':>9} {'S_SE_true':>10} {'d_true':>8} | {'d_ExQuad':>8} {'d_GNQuad':>8} {'d_ExNL':>8} | {'S_hat_Ex':>9} {'err_m':>7} {'ms':>5}")
    print("  " + "-" * 102)
    for name, kind, src, s_lag, s_se in benchmarks:
        pred = predict_from_diag(src) if kind == "diag" else predict_from_fe(src)
        d_true = s_lag - s_se
        err_m = (pred["S_hat_exact_quad"] - s_se) * 1e3
        print(
            f"  {name:<12} {s_lag:9.6f} {s_se:10.6f} {d_true:8.5f} | "
            f"{pred['delta_exact_quad']:8.5f} {pred['delta_gn_quad']:8.5f} {pred['delta_exact_nl']:8.5f} | "
            f"{pred['S_hat_exact_quad']:9.6f} {err_m:+7.3f} {pred['elapsed_ms']:5.1f}"
        )
        rows.append(
            {
                "name": name,
                "S_Lag": s_lag,
                "S_SE_true": s_se,
                "delta_true": d_true,
                **pred,
            }
        )

    d_true_arr = np.array([r["delta_true"] for r in rows])
    s_se_arr = np.array([r["S_SE_true"] for r in rows])

    metrics = {}
    for key_d, key_s, label in [
        ("delta_exact_quad", "S_hat_exact_quad", "exact_quad"),
        ("delta_ns_psd_quad", "S_hat_ns_psd_quad", "ns_psd_quad"),
        ("delta_gn_quad", "S_hat_gn_quad", "gn_quad"),
        ("delta_ns_psd_nl", "S_hat_ns_psd_nl", "ns_psd_nl"),
        ("delta_exact_nl", "S_hat_exact_nl", "exact_nl"),
    ]:
        d_pred = np.array([r[key_d] for r in rows])
        s_pred = np.array([r[key_s] for r in rows])
        rho_d = float(spearmanr(d_true_arr, d_pred).statistic)
        r_d = float(pearsonr(d_true_arr, d_pred).statistic)
        rho_s = float(spearmanr(s_se_arr, s_pred).statistic)
        mae_s = float(np.mean(np.abs(s_pred - s_se_arr)))
        by_name = {r["name"]: r for r in rows}
        c15_d = by_name["C15"][key_d]
        n12_beats_bcc = bool(by_name["N12_f13_0"][key_s] < by_name["BCC"][key_s])
        g60_pass = (rho_d >= 0.88) and (c15_d < 0.005) and n12_beats_bcc
        metrics[label] = {
            "spearman_delta": rho_d,
            "pearson_delta": r_d,
            "spearman_S_SE": rho_s,
            "mae_S_SE": mae_s,
            "C15_delta_pred": c15_d,
            "N12_f13_0_beats_BCC": n12_beats_bcc,
            "N12_f13_0_minus_BCC": by_name["N12_f13_0"][key_s] - by_name["BCC"][key_s],
            "G6_0_PASS": g60_pass,
        }
        print(
            f"\n  [{label}] Spearman(delta)={rho_d:.4f} (Pearson={r_d:.4f}) | "
            f"Spearman(S_SE)={rho_s:.4f} | MAE(S_SE)={mae_s:.6f} | "
            f"C15_d={c15_d:.5f} | N12_f13_0 < BCC: {n12_beats_bcc} ({by_name['N12_f13_0'][key_s] - by_name['BCC'][key_s]:+.6f}) | "
            f"G6.0 PASS = {g60_pass}"
        )

    out = {
        "spec_id": "S6_G6_0_calibration",
        "derivative_self_test": {"max_grad_err": g_err, "max_hess_err": h_err},
        "a15_diag_vs_fe_parity_diff": parity_diff,
        "metrics": metrics,
        "benchmarks": rows,
    }
    out_path = RESULTS_DIR / "S6_surrogate_calibration.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nWrote Gate G6.0 calibration results -> {out_path}")
    return out


if __name__ == "__main__":
    run_gate_g60_calibration()
