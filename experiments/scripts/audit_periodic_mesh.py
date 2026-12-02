#!/usr/bin/env python3
"""
Standalone Periodic Torus Mesh Auditor (V4B B6/B8 Compliant) for Cycle 4.

Given any Surface Evolver TORUS_FILLED linear-model (.fe or .dmp) file:
  1. Independently parses periods, vertices, wrapped edges, faces, and bodies.
  2. Recomputes exact cell volumes (via closed-cell unwrapping in R^3), exact
     shared-face area S_cell = (2 * A_interfaces / N) * (N / V_box)^(2/3),
     and exact minimum edge length min_e L_e.
  3. Performs an explicit periodic triangle-triangle improper-intersection test:
     - Unwraps every triangle into R^3 relative to its first vertex.
     - Computes exact fractional-span AABB bounds for every triangle so all
       integer lattice shifts s in Z^3 that can cause AABB overlap are covered.
     - For every AABB-overlapping shifted pair (T_i, T_j + s) (including
       self-shifts s != 0), distinguishes proper shared vertices/edges (exact
       match of vertex ID + shift) from improper interior/edge/coplanar
       intersections (both non-coplanar plane-section and coplanar 2D tests).
  4. Extracts exact topological face-level inventory:
     - (V, E, F_tris, N_bodies),
     - Labeled body-pair physical-interface face-size histograms (merging
       co-owned triangles across interior degree-2 mesh edges, separated by
       triple-junction edges of degree >= 3!),
     - Exact per-cell face-vector inventory (Z, f_3, f_4, f_5, f_6, f_7, ...).
"""

from __future__ import annotations

import json
import math
import re
import sys
from collections import Counter, defaultdict, deque
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))
from verify_mesh_geometry import edge_tail_head_wrap, face_loop_vertices_and_shifts, parse_dmp  # noqa: E402


# ---------------------------------------------------------------------------
# Exact 3D Triangle-Triangle Improper Intersection Test (Non-Coplanar + Coplanar)
# ---------------------------------------------------------------------------

def _seg_tri_intersect_3d(p0: np.ndarray, p1: np.ndarray, a: np.ndarray, b: np.ndarray, c: np.ndarray, tol: float = 1e-11) -> bool:
    """Test if open/closed segment [p0, p1] intersects triangle (a, b, c) transversely."""
    d = p1 - p0
    e1 = b - a
    e2 = c - a
    h = np.cross(d, e2)
    det = float(np.dot(e1, h))
    if abs(det) < 1e-15:
        return False
    inv_det = 1.0 / det
    s = p0 - a
    u = float(np.dot(s, h)) * inv_det
    if u < -tol or u > 1.0 + tol:
        return False
    q = np.cross(s, e1)
    v = float(np.dot(d, q)) * inv_det
    if v < -tol or u + v > 1.0 + tol:
        return False
    t = float(np.dot(e2, q)) * inv_det
    return -tol <= t <= 1.0 + tol


def _orient2d(a: tuple[float, float], b: tuple[float, float], c: tuple[float, float]) -> float:
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def _point_in_tri_2d(p: tuple[float, float], a: tuple[float, float], b: tuple[float, float], c: tuple[float, float], tol: float = 1e-11) -> bool:
    o1 = _orient2d(a, b, p)
    o2 = _orient2d(b, c, p)
    o3 = _orient2d(c, a, p)
    has_neg = (o1 < -tol) or (o2 < -tol) or (o3 < -tol)
    has_pos = (o1 > tol) or (o2 > tol) or (o3 > tol)
    return not (has_neg and has_pos)


def _point_strictly_in_tri_2d(p: tuple[float, float], a: tuple[float, float], b: tuple[float, float], c: tuple[float, float], tol: float = 1e-11) -> bool:
    o1 = _orient2d(a, b, p)
    o2 = _orient2d(b, c, p)
    o3 = _orient2d(c, a, p)
    return (o1 > tol and o2 > tol and o3 > tol) or (o1 < -tol and o2 < -tol and o3 < -tol)


def _segs_intersect_2d_strict(p1, p2, q1, q2, tol: float = 1e-11) -> bool:
    """True if open segments (p1,p2) and (q1,q2) cross strictly, or overlap with positive length."""
    o1 = _orient2d(p1, p2, q1)
    o2 = _orient2d(p1, p2, q2)
    o3 = _orient2d(q1, q2, p1)
    o4 = _orient2d(q1, q2, p2)
    if (o1 * o2 < -tol * tol) and (o3 * o4 < -tol * tol):
        return True
    # Collinear overlap check
    if abs(o1) <= tol and abs(o2) <= tol and abs(o3) <= tol and abs(o4) <= tol:
        dx = p2[0] - p1[0]
        dy = p2[1] - p1[1]
        denom = dx * dx + dy * dy
        if denom < 1e-24:
            return False
        t1 = ((q1[0] - p1[0]) * dx + (q1[1] - p1[1]) * dy) / denom
        t2 = ((q2[0] - p1[0]) * dx + (q2[1] - p1[1]) * dy) / denom
        lo, hi = min(t1, t2), max(t1, t2)
        return min(1.0, hi) - max(0.0, lo) > tol
    return False


def triangles_improperly_intersect(
    T1: np.ndarray,
    T2: np.ndarray,
    shared_v_pairs: list[tuple[int, int]],
    tol: float = 1e-10,
) -> bool:
    """
    Test whether two 3D triangles T1=(a0,a1,a2) and T2=(b0,b1,b2) have an IMPROPER
    intersection, given the list of topologically identical shared vertex pairs
    (idx_in_T1, idx_in_T2).
    """
    n_shared = len(shared_v_pairs)
    if n_shared >= 3:
        return True  # duplicate / overlapping triangles with identical vertices!

    n1 = np.cross(T1[1] - T1[0], T1[2] - T1[0])
    n2 = np.cross(T2[1] - T2[0], T2[2] - T2[0])
    l1 = float(np.linalg.norm(n1))
    l2 = float(np.linalg.norm(n2))
    if l1 < 1e-15 or l2 < 1e-15:
        return True  # degenerate near-zero-area triangle!
    n1 /= l1
    n2 /= l2

    # Signed distances of T2 vertices to plane(T1)
    d2 = (T2 - T1[0]) @ n1
    if np.all(d2 > tol) or np.all(d2 < -tol):
        return False
    # Signed distances of T1 vertices to plane(T2)
    d1 = (T1 - T2[0]) @ n2
    if np.all(d1 > tol) or np.all(d1 < -tol):
        return False

    # Check coplanar case
    if np.max(np.abs(d2)) <= tol and np.max(np.abs(d1)) <= tol:
        # Project onto the 2 coordinate axes dropping largest |n1| component
        drop = int(np.argmax(np.abs(n1)))
        keep = [i for i in range(3) if i != drop]
        p = [(float(T1[i, keep[0]]), float(T1[i, keep[1]])) for i in range(3)]
        q = [(float(T2[i, keep[0]]), float(T2[i, keep[1]])) for i in range(3)]
        if n_shared == 2:
            # Shared edge: improper iff the two opposite vertices lie on the SAME side of the shared edge!
            s1 = {i for i, _ in shared_v_pairs}
            s2 = {j for _, j in shared_v_pairs}
            opp1 = (set(range(3)) - s1).pop()
            opp2 = (set(range(3)) - s2).pop()
            e_a, e_b = [p[i] for i in sorted(s1)]
            o1 = _orient2d(e_a, e_b, p[opp1])
            o2 = _orient2d(e_a, e_b, q[opp2])
            return (o1 * o2) > tol * tol
        if n_shared == 1:
            # Shared single vertex: check if opposite edge of one intersects the other, or interior overlap
            i0, j0 = shared_v_pairs[0]
            o1_idx = [i for i in range(3) if i != i0]
            o2_idx = [j for j in range(3) if j != j0]
            # Check strict interior point or crossing of non-adjacent edges
            c1 = ((p[0][0] + p[1][0] + p[2][0]) / 3.0, (p[0][1] + p[1][1] + p[2][1]) / 3.0)
            c2 = ((q[0][0] + q[1][0] + q[2][0]) / 3.0, (q[0][1] + q[1][1] + q[2][1]) / 3.0)
            if _point_strictly_in_tri_2d(c1, q[0], q[1], q[2], tol) or _point_strictly_in_tri_2d(c2, p[0], p[1], p[2], tol):
                return True
            for k1 in range(3):
                e1a, e1b = p[k1], p[(k1 + 1) % 3]
                for k2 in range(3):
                    e2a, e2b = q[k2], q[(k2 + 1) % 3]
                    if _segs_intersect_2d_strict(e1a, e1b, e2a, e2b, tol):
                        return True
            for i in o1_idx:
                if _point_strictly_in_tri_2d(p[i], q[0], q[1], q[2], tol):
                    return True
            for j in o2_idx:
                if _point_strictly_in_tri_2d(q[j], p[0], p[1], p[2], tol):
                    return True
            return False
        # Disjoint vertices coplanar: any vertex inside other tri or any edge crossing
        for i in range(3):
            if _point_in_tri_2d(p[i], q[0], q[1], q[2], tol) or _point_in_tri_2d(q[i], p[0], p[1], p[2], tol):
                return True
        for k1 in range(3):
            for k2 in range(3):
                if _segs_intersect_2d_strict(p[k1], p[(k1 + 1) % 3], q[k2], q[(k2 + 1) % 3], tol):
                    return True
        return False

    # Non-coplanar case
    if n_shared == 2:
        # Non-coplanar triangles sharing a full edge intersect ONLY along that shared edge -> PROPER!
        return False

    if n_shared == 1:
        # Shared single vertex: improper iff the opposite edge of T1 pierces T2 OR opposite edge of T2 pierces T1!
        i0, j0 = shared_v_pairs[0]
        o1 = [i for i in range(3) if i != i0]
        o2 = [j for j in range(3) if j != j0]
        if _seg_tri_intersect_3d(T1[o1[0]], T1[o1[1]], T2[0], T2[1], T2[2], tol):
            return True
        if _seg_tri_intersect_3d(T2[o2[0]], T2[o2[1]], T1[0], T1[1], T1[2], tol):
            return True
        return False

    # Disjoint vertices, non-coplanar: Möller interval overlap along line of intersection
    L = np.cross(n1, n2)
    l_norm = float(np.linalg.norm(L))
    if l_norm < 1e-14:
        return False  # parallel non-coplanar
    axis = int(np.argmax(np.abs(L)))

    def interval_on_line(T: np.ndarray, d: np.ndarray) -> tuple[float, float] | None:
        pts_t = []
        for idx_a, idx_b in ((0, 1), (1, 2), (2, 0)):
            da, db = float(d[idx_a]), float(d[idx_b])
            if abs(da) <= tol:
                pts_t.append(float(T[idx_a, axis]))
            if (da > tol and db < -tol) or (da < -tol and db > tol):
                alpha = da / (da - db)
                pts_t.append(float(T[idx_a, axis] + alpha * (T[idx_b, axis] - T[idx_a, axis])))
        if not pts_t:
            return None
        return (min(pts_t), max(pts_t))

    iv1 = interval_on_line(T1, d1)
    iv2 = interval_on_line(T2, d2)
    if iv1 is None or iv2 is None:
        return False
    return max(iv1[0], iv2[0]) <= min(iv1[1], iv2[1]) + tol


def audit_periodic_dmp(dmp_path: Path, check_intersections: bool = True, max_report_hits: int = 10) -> dict[str, Any]:
    """Full V4B-compliant independent audit of a periodic linear Surface Evolver .dmp/.fe mesh."""
    data = parse_dmp(dmp_path)
    P = data["periods"]  # rows p0, p1, p2
    P_inv = np.linalg.inv(P)
    vertices = data["vertices"]
    edges = data["edges"]
    faces = data["faces"]
    bodies = data["bodies"]

    v_torus = abs(float(np.linalg.det(P)))
    n_cells = len(bodies)
    if n_cells == 0:
        raise ValueError(f"No bodies found in {dmp_path}")
    v_expected = v_torus / n_cells

    # 1. Edge lengths
    edge_lengths = []
    for eid, (v1, v2, w) in edges.items():
        vec = (vertices[v2] + w @ P) - vertices[v1]
        edge_lengths.append(float(np.linalg.norm(vec)))
    min_edge_len = min(edge_lengths) if edge_lengths else 0.0

    # 2. Unwrap every face (triangulate any >3-gon via fan from v0 for area/intersection checks)
    # Also track signed body incidences per face
    face_body_pos: dict[int, list[int]] = defaultdict(list)
    face_body_neg: dict[int, list[int]] = defaultdict(list)
    for bid, binfo in bodies.items():
        for sf in binfo["faces"]:
            if sf > 0:
                face_body_pos[sf].append(bid)
            else:
                face_body_neg[-sf].append(bid)

    total_interface_area = 0.0
    bad_incidence_faces = 0
    tri_coords: list[np.ndarray] = []
    tri_vids: list[tuple[int, int, int]] = []
    tri_vshifts: list[tuple[tuple[int, int, int], tuple[int, int, int], tuple[int, int, int]]] = []
    tri_fids: list[int] = []
    tri_body_pairs: list[tuple[int, int]] = []

    face_area_map: dict[int, float] = {}
    face_loops_pos: dict[int, list[tuple[int, np.ndarray]]] = {}

    for fid, eids in sorted(faces.items()):
        n_pos = len(face_body_pos[fid])
        n_neg = len(face_body_neg[fid])
        if n_pos != 1 or n_neg != 1:
            bad_incidence_faces += 1
        b_pos = face_body_pos[fid][0] if n_pos >= 1 else -1
        b_neg = face_body_neg[fid][0] if n_neg >= 1 else -1

        loop = face_loop_vertices_and_shifts(edges, eids, +1)
        face_loops_pos[fid] = loop
        pts = [vertices[vid] + sh @ P for vid, sh in loop]
        # Shift entire face so vertex 0 lies in [0,1)^3 fractional box
        f0_frac = pts[0] @ P_inv
        base_shift = np.floor(f0_frac).astype(np.int64)
        base_cart = base_shift @ P

        f_area = 0.0
        v0_id, sh0 = loop[0]
        p0 = pts[0] - base_cart
        s0 = tuple(int(x) for x in (sh0 - base_shift))
        for k in range(1, len(loop) - 1):
            vk_id, shk = loop[k]
            vk1_id, shk1 = loop[k + 1]
            pk = pts[k] - base_cart
            pk1 = pts[k + 1] - base_cart
            sk = tuple(int(x) for x in (shk - base_shift))
            sk1 = tuple(int(x) for x in (shk1 - base_shift))
            tri_a = 0.5 * float(np.linalg.norm(np.cross(pk - p0, pk1 - p0)))
            f_area += tri_a
            tri_coords.append(np.array([p0, pk, pk1], dtype=np.float64))
            tri_vids.append((v0_id, vk_id, vk1_id))
            tri_vshifts.append((s0, sk, sk1))
            tri_fids.append(fid)
            tri_body_pairs.append((min(b_pos, b_neg), max(b_pos, b_neg)))
        face_area_map[fid] = f_area
        total_interface_area += f_area

    S_cell = (2.0 * total_interface_area / n_cells) * ((n_cells / v_torus) ** (2.0 / 3.0))

    # 3. Unwrap every body independently in R^3 to compute exact signed volume, holonomy, Euler chi, and cell face spectrum!
    cell_vols = {}
    cell_areas = {}
    cell_centroids = {}
    cell_chi_ok = True
    cell_holonomy_ok = True
    cell_watertight_ok = True
    cell_face_vectors = Counter()
    body_pair_tri_counts = Counter()

    for fid, bp in zip(tri_fids, tri_body_pairs):
        body_pair_tri_counts[bp] += 1

    # Map each edge -> incident physical faces (for triple-junction & exact K4 vertex-link detection, V5A-7 / V5B-6)
    edge_incident_faces: dict[int, set[int]] = defaultdict(set)
    for fid, eids in faces.items():
        for se in eids:
            edge_incident_faces[abs(se)].add(fid)
    edge_sheet_deg_hist: Counter[int] = Counter(len(fset) for fset in edge_incident_faces.values())
    max_edge_sheet_degree = max(edge_sheet_deg_hist.keys()) if edge_sheet_deg_hist else 0
    n_gt3_sheet_edges = sum(cnt for deg, cnt in edge_sheet_deg_hist.items() if deg > 3)

    # Exact reduced vertex-link check around every vertex (V5B-6):
    # Each face corner at v contributes an edge between the two incident directed edges (eid, +1/-1) at v.
    vert_link_adj: dict[int, dict[tuple[int, int], set[tuple[int, int]]]] = defaultdict(lambda: defaultdict(set))
    vert_triple_arms: dict[int, set[tuple[int, int]]] = defaultdict(set)
    for fid, eids in faces.items():
        k_len = len(eids)
        for idx_e in range(k_len):
            se_prev = eids[idx_e - 1]
            se_next = eids[idx_e]
            # se_prev enters v, se_next leaves v!
            v_from_p, v_to_p, _ = edge_tail_head_wrap(edges, se_prev)
            v_from_n, v_to_n, _ = edge_tail_head_wrap(edges, se_next)
            v = v_from_n
            # Arm labels at v: outgoing from v -> (eid, +1) if se_next > 0 else (eid, -1);
            # incoming to v -> opposite sign of se_prev!
            arm_prev = (abs(se_prev), -1 if se_prev > 0 else 1)
            arm_next = (abs(se_next), 1 if se_next > 0 else -1)
            if arm_prev != arm_next:
                vert_link_adj[v][arm_prev].add(arm_next)
                vert_link_adj[v][arm_next].add(arm_prev)
            if len(edge_incident_faces[abs(se_next)]) >= 3:
                vert_triple_arms[v].add(arm_next)
            if len(edge_incident_faces[abs(se_prev)]) >= 3:
                vert_triple_arms[v].add(arm_prev)

    n_k4_junction_verts = 0
    n_non_k4_junction_verts = 0
    for v, arms3 in vert_triple_arms.items():
        if len(arms3) < 3:
            continue
        # Contract all degree-2 vertices in vert_link_adj[v] to obtain the reduced junction link graph!
        adj_v = {u: set(ns) for u, ns in vert_link_adj[v].items()}
        changed = True
        while changed:
            changed = False
            for u in list(adj_v.keys()):
                if u not in adj_v:
                    continue
                if len(adj_v[u]) == 2 and u not in arms3:
                    a, b = tuple(adj_v[u])
                    adj_v[a].discard(u)
                    adj_v[b].discard(u)
                    if a != b:
                        adj_v[a].add(b)
                        adj_v[b].add(a)
                    del adj_v[u]
                    changed = True
        # Check exact simple K4: 4 vertices, each adjacent to the other 3 (6 distinct undirected edges)!
        is_k4 = (
            len(adj_v) == 4
            and all(len(ns) == 3 and (u not in ns) for u, ns in adj_v.items())
        )
        if is_k4:
            n_k4_junction_verts += 1
        else:
            n_non_k4_junction_verts += 1
    is_simple_plateau_complex = (n_gt3_sheet_edges == 0 and n_non_k4_junction_verts == 0)

    for bid, binfo in sorted(bodies.items()):
        # Build oriented half-edges of this body's boundary (each body face with its sign)
        # Note: a body can have self-contacts (+fid and -fid), so index faces by slot idx!
        bf_list = binfo["faces"]
        n_bf = len(bf_list)
        bf_loops = []
        for sf in bf_list:
            fid = abs(sf)
            ori = 1 if sf > 0 else -1
            loop = face_loop_vertices_and_shifts(edges, faces[fid], ori)
            bf_loops.append((sf, loop))

        # Match opposite directed edges (u -> v with shift w) across slots to unwrap cell in R^3
        # Key: (eid, ori_sign) -> list of (slot_idx, pos_in_loop, shift_of_u_rel_to_face0)
        dir_edge_map: dict[tuple[int, int], list[tuple[int, np.ndarray]]] = defaultdict(list)
        slot_edges: list[list[tuple[int, int, np.ndarray]]] = []
        for s_idx, (sf, loop) in enumerate(bf_loops):
            fid = abs(sf)
            eids = faces[fid]
            seq = eids if sf > 0 else [-e for e in reversed(eids)]
            el = []
            for pos, se in enumerate(seq):
                eid = abs(se)
                sgn = 1 if se > 0 else -1
                _, sh_u = loop[pos]
                dir_edge_map[(eid, sgn)].append((s_idx, sh_u))
                el.append((eid, sgn, sh_u))
            slot_edges.append(el)

        # Verify watertightness: every directed edge (eid, +1) appears same # times as (eid, -1)
        # (for non-self-contact edges, count == 1; for self-contact edges, careful matching!)
        # Build adjacency between slots
        slot_shift: dict[int, np.ndarray] = {}
        # BFS over connected components of cell boundary (a single cell must be 1 component!)
        slot_shift[0] = np.zeros(3, dtype=np.int64)
        q = deque([0])
        while q:
            u_slot = q.popleft()
            sh_u_slot = slot_shift[u_slot]
            for eid, sgn, sh_v0 in slot_edges[u_slot]:
                # Partner slot must carry (eid, -sgn)
                # Wait: if directed edge on u_slot is v_from -> v_to with wrap w,
                # its vertex v_from is at global shift (sh_u_slot + sh_v0).
                # On partner slot v_slot, reversed edge goes v_to -> v_from, so its HEAD is v_from!
                # Its tail v_to is at global shift (sh_u_slot + sh_v0 + w_signed).
                v_from, v_to, w_s = edge_tail_head_wrap(edges, eid if sgn > 0 else -eid)
                partners = dir_edge_map.get((eid, -sgn), [])
                if len(partners) != 1:
                    if len(partners) == 0:
                        cell_watertight_ok = False
                    continue
                v_slot, sh_v_tail = partners[0]
                # Partner's tail is v_to at global shift (sh_v_slot + sh_v_tail) == (sh_u_slot + sh_v0 + w_s)
                req_shift = sh_u_slot + sh_v0 + w_s - sh_v_tail
                if v_slot not in slot_shift:
                    slot_shift[v_slot] = req_shift
                    q.append(v_slot)
                else:
                    if not np.all(slot_shift[v_slot] == req_shift):
                        cell_holonomy_ok = False

        if len(slot_shift) != n_bf:
            cell_watertight_ok = False

        # Compute exact signed volume, area, centroid, Euler chi, and polygonal cell faces (grouping across non-triple edges!)
        vol6 = 0.0
        c_area = 0.0
        cent_num = np.zeros(3, dtype=np.float64)
        u_verts = set()
        u_edges = set()
        # Group mesh triangles into topological foam faces by flooding across degree-2 edges (edges with only 2 incident faces in whole mesh?
        # Wait: an edge interior to a foam interface has ONLY 2 incident faces in the ENTIRE mesh;
        # a Plateau triple-junction edge has >= 3 incident faces in the ENTIRE mesh!).
        slot_adj_same_face: dict[int, list[int]] = defaultdict(list)
        for s_idx, (sf, loop) in enumerate(bf_loops):
            if s_idx not in slot_shift:
                continue
            s_sh = slot_shift[s_idx]
            pts = [vertices[vid] + (sh + s_sh) @ P for vid, sh in loop]
            vkeys = [(vid, tuple(int(x) for x in (sh + s_sh))) for vid, sh in loop]
            for vk in vkeys:
                u_verts.add(vk)
            for k in range(len(vkeys)):
                a, b = vkeys[k], vkeys[(k + 1) % len(vkeys)]
                u_edges.add((a, b) if a < b else (b, a))
            p0 = pts[0]
            for k in range(1, len(pts) - 1):
                pk, pk1 = pts[k], pts[k + 1]
                cr = np.cross(pk, pk1)
                v6 = float(np.dot(p0, cr))
                vol6 += v6
                cent_num += v6 * (p0 + pk + pk1) / 4.0
                c_area += 0.5 * float(np.linalg.norm(np.cross(pk - p0, pk1 - p0)))
            # Face grouping across interior edges (degree == 2 in whole foam!)
            for eid, sgn, _ in slot_edges[s_idx]:
                if len(edge_incident_faces[eid]) == 2:
                    partners = dir_edge_map.get((eid, -sgn), [])
                    if len(partners) == 1:
                        slot_adj_same_face[s_idx].append(partners[0][0])

        vol = vol6 / 6.0
        if vol < 0:
            vol = -vol
            cent_num = -cent_num
        cell_vols[bid] = vol
        cell_areas[bid] = c_area
        cell_centroids[bid] = (cent_num / (6.0 * vol)) if vol > 1e-15 else np.zeros(3)
        chi = len(u_verts) - len(u_edges) + n_bf
        if chi != 2:
            cell_chi_ok = False

        # Count topological faces & polygon sizes (sides = number of distinct neighboring triple-junction boundaries)
        vis_s = [False] * n_bf
        gon_counts = Counter()
        for s0 in range(n_bf):
            if vis_s[s0] or s0 not in slot_shift:
                continue
            comp = []
            qq = deque([s0])
            vis_s[s0] = True
            while qq:
                u = qq.popleft()
                comp.append(u)
                for w in slot_adj_same_face[u]:
                    if not vis_s[w]:
                        vis_s[w] = True
                        qq.append(w)
            # Boundary edges of this topological face are triple-junction edges (incident to >= 3 faces in mesh)
            # Count distinct foam vertices (vertices incident to >= 3 topological faces, i.e., >= 4 cells in mesh!)
            # Simpler & exact: trace boundary cycle of comp; corners are vertices where neighbor body changes OR mesh vertex degree in triple graph >= 3!
            # Even simpler: count distinct (other_body, other_shift) neighbors OR triple-junction vertices!
            bnd_verts = Counter()
            for u in comp:
                sf_u, loop_u = bf_loops[u]
                s_sh = slot_shift[u]
                vkeys = [(vid, tuple(int(x) for x in (sh + s_sh))) for vid, sh in loop_u]
                for pos, (eid, sgn, _) in enumerate(slot_edges[u]):
                    if len(edge_incident_faces[eid]) >= 3:
                        # Triple junction edge! Check both endpoints for foam vertex status (incident to >= 3 triple-junction edges in mesh)
                        va = vkeys[pos]
                        vb = vkeys[(pos + 1) % len(vkeys)]
                        bnd_verts[va] += 1
                        bnd_verts[vb] += 1
            # A foam vertex on this cell boundary is any boundary vertex incident to >= 3 triple-junction edges on THIS cell!
            # Wait: let's count triple-junction edges on this cell incident to each unwrapped vertex!
            gon_counts["_pending_"] += 0  # placeholder handled below

        # Exact topological face-side count per cell via triple-edge graph on unwrapped cell!
        tj_v_deg = Counter()
        comp_id_of = [-1] * n_bf
        n_comps = 0
        for s0 in range(n_bf):
            if comp_id_of[s0] != -1 or s0 not in slot_shift:
                continue
            qq = deque([s0])
            comp_id_of[s0] = n_comps
            while qq:
                u = qq.popleft()
                for w in slot_adj_same_face[u]:
                    if comp_id_of[w] == -1:
                        comp_id_of[w] = n_comps
                        qq.append(w)
            n_comps += 1

        comp_verts: list[set] = [set() for _ in range(n_comps)]
        tj_edges_seen = set()
        for u in range(n_bf):
            if u not in slot_shift:
                continue
            cid = comp_id_of[u]
            _, loop_u = bf_loops[u]
            s_sh = slot_shift[u]
            vkeys = [(vid, tuple(int(x) for x in (sh + s_sh))) for vid, sh in loop_u]
            for pos, (eid, sgn, _) in enumerate(slot_edges[u]):
                if len(edge_incident_faces[eid]) >= 3:
                    va = vkeys[pos]
                    vb = vkeys[(pos + 1) % len(vkeys)]
                    ek = (va, vb) if va < vb else (vb, va)
                    comp_verts[cid].add(va)
                    comp_verts[cid].add(vb)
                    if ek not in tj_edges_seen:
                        tj_edges_seen.add(ek)
                        tj_v_deg[va] += 1
                        tj_v_deg[vb] += 1

        fgons = Counter()
        for cid in range(n_comps):
            # Foam corners of this topological face are vertices with triple-junction degree >= 3 on this cell!
            n_corners = sum(1 for vk in comp_verts[cid] if tj_v_deg[vk] >= 3)
            fgons[n_corners] += 1
        fv = (
            sum(fgons.values()),
            fgons.get(3, 0),
            fgons.get(4, 0),
            fgons.get(5, 0),
            fgons.get(6, 0),
            fgons.get(7, 0),
            sum(v for k, v in fgons.items() if k >= 8 or k <= 2),
        )
        cell_face_vectors[fv] += 1

    max_vol_rel_err = max(abs(v - v_expected) / v_expected for v in cell_vols.values())
    vol_sum_rel_err = abs(sum(cell_vols.values()) - v_torus) / v_torus

    # 4. Explicit Periodic Triangle-Triangle Intersection Check!
    n_tris = len(tri_coords)
    improper_count = 0
    aabb_pairs_tested = 0
    hit_samples = []

    if check_intersections and n_tris > 0:
        T_arr = np.array(tri_coords, dtype=np.float64)  # (n_tris, 3, 3)
        # Compute fractional bounding boxes for exact shift coverage!
        F_arr = T_arr @ P_inv  # (n_tris, 3, 3)
        fmin = F_arr.min(axis=1)  # (n_tris, 3)
        fmax = F_arr.max(axis=1)  # (n_tris, 3)
        # Cartesian bounding boxes
        cmin = T_arr.min(axis=1)
        cmax = T_arr.max(axis=1)

        # Max possible integer shift difference in each axis across all pairs:
        # T_j + s overlaps T_i in fractional coords iff fmin_j + s <= fmax_i + eps and fmax_j + s >= fmin_i - eps
        # => ceil(fmin_i - fmax_j - eps) <= s <= floor(fmax_i - fmin_j + eps)
        eps_f = 1e-6
        s_lo_global = np.floor(fmin.min(axis=0) - fmax.max(axis=0) - eps_f).astype(int)
        s_hi_global = np.ceil(fmax.max(axis=0) - fmin.min(axis=0) + eps_f).astype(int)
        # Enumerate shifts s with lexicographic canonicalization for i == j (s > 0) and all s for i < j
        shifts = []
        for sx in range(int(s_lo_global[0]), int(s_hi_global[0]) + 1):
            for sy in range(int(s_lo_global[1]), int(s_hi_global[1]) + 1):
                for sz in range(int(s_lo_global[2]), int(s_hi_global[2]) + 1):
                    shifts.append((sx, sy, sz))

        eps_c = 1e-9
        # Vectorized AABB screening per shift!
        for sx, sy, sz in shifts:
            s_vec = np.array([sx, sy, sz], dtype=np.float64)
            s_cart = s_vec @ P
            cmin_s = cmin + s_cart
            cmax_s = cmax + s_cart
            # Overlap matrix between i (unshifted) and j (shifted by s):
            # For large n_tris (> 4000), sweep by sorted x-interval to stay O(n log n) instead of O(n^2) RAM!
            if n_tris <= 3000:
                ov = (
                    (cmin[:, None, 0] <= cmax_s[None, :, 0] + eps_c)
                    & (cmax[:, None, 0] >= cmin_s[None, :, 0] - eps_c)
                    & (cmin[:, None, 1] <= cmax_s[None, :, 1] + eps_c)
                    & (cmax[:, None, 1] >= cmin_s[None, :, 1] - eps_c)
                    & (cmin[:, None, 2] <= cmax_s[None, :, 2] + eps_c)
                    & (cmax[:, None, 2] >= cmin_s[None, :, 2] - eps_c)
                )
                is_zero = (sx == 0 and sy == 0 and sz == 0)
                if is_zero:
                    ii, jj = np.where(np.triu(ov, k=1))
                elif (sx, sy, sz) > (0, 0, 0):
                    ii, jj = np.where(np.triu(ov, k=0))
                else:
                    ii, jj = np.where(np.triu(ov, k=1))
                pairs = zip(ii.tolist(), jj.tolist())
            else:
                # Sweep-line on Cartesian x coordinate!
                order_j = np.argsort(cmin_s[:, 0])
                cmin_sx_sorted = cmin_s[order_j, 0]
                is_zero = (sx == 0 and sy == 0 and sz == 0)
                pos_shift = (sx, sy, sz) > (0, 0, 0)
                pairs_list = []
                # Prefix max of cmax_s[:, 0] isn't needed if we bound via max width
                max_w = float((cmax_s[:, 0] - cmin_s[:, 0]).max()) + eps_c
                for i in range(n_tris):
                    lo_idx = int(np.searchsorted(cmin_sx_sorted, cmin[i, 0] - max_w, side="left"))
                    hi_idx = int(np.searchsorted(cmin_sx_sorted, cmax[i, 0] + eps_c, side="right"))
                    if hi_idx <= lo_idx:
                        continue
                    js = order_j[lo_idx:hi_idx]
                    # Filter j >= i (or j > i)
                    if is_zero or not pos_shift:
                        js = js[js > i]
                    else:
                        js = js[js >= i]
                    if len(js) == 0:
                        continue
                    mask = (
                        (cmax_s[js, 0] >= cmin[i, 0] - eps_c)
                        & (cmin_s[js, 1] <= cmax[i, 1] + eps_c)
                        & (cmax_s[js, 1] >= cmin[i, 1] - eps_c)
                        & (cmin_s[js, 2] <= cmax[i, 2] + eps_c)
                        & (cmax_s[js, 2] >= cmin[i, 2] - eps_c)
                    )
                    for j in js[mask].tolist():
                        pairs_list.append((i, j))
                pairs = pairs_list

            for i, j in pairs:
                aabb_pairs_tested += 1
                # Identify topologically shared vertices (same vid AND same shifted lattice coords!)
                vi = tri_vids[i]
                vj = tri_vids[j]
                si = tri_vshifts[i]
                sj = tri_vshifts[j]
                shared = []
                for a_idx in range(3):
                    for b_idx in range(3):
                        if vi[a_idx] == vj[b_idx]:
                            if (
                                si[a_idx][0] == sj[b_idx][0] + sx
                                and si[a_idx][1] == sj[b_idx][1] + sy
                                and si[a_idx][2] == sj[b_idx][2] + sz
                            ):
                                shared.append((a_idx, b_idx))
                if triangles_improperly_intersect(T_arr[i], T_arr[j] + s_cart, shared):
                    improper_count += 1
                    if len(hit_samples) < max_report_hits:
                        hit_samples.append({
                            "tri_i": i,
                            "tri_j": j,
                            "fid_i": tri_fids[i],
                            "fid_j": tri_fids[j],
                            "shift": [sx, sy, sz],
                            "n_shared": len(shared),
                        })

    is_tcp = all(fv[1] == 0 and fv[2] == 0 and fv[5] == 0 and fv[6] == 0 and fv[0] in (12, 14, 15, 16) for fv in cell_face_vectors)
    total_quad_half_faces = sum(fv[2] * cnt for fv, cnt in cell_face_vectors.items())
    total_tri_half_faces = sum(fv[1] * cnt for fv, cnt in cell_face_vectors.items())

    return {
        "dmp_path": str(dmp_path),
        "N": n_cells,
        "V_verts": len(vertices),
        "E_edges": len(edges),
        "F_faces": len(faces),
        "n_tris": n_tris,
        "V_box": v_torus,
        "S_cell": S_cell,
        "min_edge_len": min_edge_len,
        "max_vol_rel_err": max_vol_rel_err,
        "vol_sum_rel_err": vol_sum_rel_err,
        "bad_incidence_faces": bad_incidence_faces,
        "cell_chi_ok": cell_chi_ok,
        "cell_holonomy_ok": cell_holonomy_ok,
        "cell_watertight_ok": cell_watertight_ok,
        "check_intersections_ran": check_intersections,
        "aabb_pairs_tested": aabb_pairs_tested,
        "improper_intersections": improper_count,
        "hit_samples": hit_samples,
        "is_tcp": is_tcp,
        "total_tri_half_faces": total_tri_half_faces,
        "total_quad_half_faces": total_quad_half_faces,
        "max_edge_sheet_degree": max_edge_sheet_degree,
        "n_gt3_sheet_edges": n_gt3_sheet_edges,
        "n_k4_junction_verts": n_k4_junction_verts,
        "n_non_k4_junction_verts": n_non_k4_junction_verts,
        "is_simple_plateau_complex": is_simple_plateau_complex,
        "cell_face_vectors": {
            f"Z{fv[0]}({fv[1]},{fv[2]},{fv[3]},{fv[4]},{fv[5]},{fv[6]})": cnt
            for fv, cnt in sorted(cell_face_vectors.items())
        },
        "body_pair_tri_counts": {f"{a}-{b}": cnt for (a, b), cnt in sorted(body_pair_tri_counts.items())},
        "cell_centroids": {str(b): [float(x) for x in c] for b, c in sorted(cell_centroids.items())},
        "periods": P.tolist(),
        "all_embedded_ok": (
            bad_incidence_faces == 0
            and cell_chi_ok
            and cell_holonomy_ok
            and cell_watertight_ok
            and max_vol_rel_err < 1e-12
            and (improper_count == 0 if check_intersections else True)
        ),
    }


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: audit_periodic_mesh.py <path.dmp>")
        sys.exit(1)
    res = audit_periodic_dmp(Path(sys.argv[1]))
    res_print = {k: v for k, v in res.items() if k not in ("body_pair_tri_counts", "cell_centroids")}
    print(json.dumps(res_print, indent=2))
