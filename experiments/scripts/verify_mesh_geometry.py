#!/usr/bin/env python3
"""
Standalone pure-Python geometric admissibility verifier & cell-unwrapper for
Surface Evolver TORUS_FILLED linear-model (.dmp) foam meshes.

Independently parses periods, vertices, wrapped edges, oriented triangles,
and body incidences from a .dmp file (ignoring SE's cached area/volume values),
unwraps every cell in R^3 via BFS across its boundary graph, and verifies:
  1. Zero holonomy around every cell boundary cycle (cells are closed in R^3)
  2. Closed watertight 2-manifold boundary per cell (0 open edges)
  3. Euler characteristic chi = V - E + F = 2 per cell
  4. Exact divergence-theorem signed volume V_i and sum(V_i) == |det(P)|
  5. Exact triangle area A_i and shared-face doubling factor sum(A_i)/A_int == 2
  6. Plateau border dihedral angles (~120 deg) and tetrahedral vertex angles (~109.47 deg)
  7. Topological face counts F_i and face-edge histograms directly from triple junctions

Also optionally exports unwrapped individual cells as JSON (for interactive 3D viewer)
and watertight binary STL (for 3D printing).
"""

import argparse
import json
import math
import re
import struct
from collections import defaultdict, deque
from pathlib import Path

import numpy as np

WRAP_MAP = {"*": 0, "+": 1, "-": -1}
SPHERE_AREA = (36.0 * math.pi) ** (1.0 / 3.0)


def parse_dmp(dmp_path: Path) -> dict:
    """Parse TORUS_FILLED Surface Evolver .dmp file."""
    text = dmp_path.read_text()
    lines = text.splitlines()

    periods = []
    vertices = {}
    edges = {}
    faces = {}
    bodies = {}

    section = None
    i = 0
    n = len(lines)
    while i < n:
        raw = lines[i]
        # Strip inline // comments
        if "//" in raw:
            raw = raw.split("//", 1)[0]
        # Strip /* ... */ comments on same line
        raw = re.sub(r"/\*.*?\*/", "", raw)
        line = raw.strip()
        i += 1
        if not line:
            continue

        low = line.lower()
        if low.startswith("read"):
            break
        if low == "periods":
            section = "periods"
            continue
        if low == "vertices":
            section = "vertices"
            continue
        if low == "edges":
            section = "edges"
            continue
        if low == "faces":
            section = "faces"
            continue
        if low == "bodies":
            section = "bodies"
            continue
        if any(
            low.startswith(k)
            for k in (
                "view_transform",
                "display_periods",
                "view_matrix",
                "parameter",
                "quantity",
                "constraint",
                "boundary",
                "define",
                "symmetric_content",
                "torus",
                "space_dimension",
                "surface_dimension",
            )
        ):
            if section != "periods" or low.startswith("view_"):
                section = None
            continue

        # Handle line continuations with trailing backslash
        while line.endswith("\\") and i < n:
            nxt = lines[i]
            if "//" in nxt:
                nxt = nxt.split("//", 1)[0]
            nxt = re.sub(r"/\*.*?\*/", "", nxt).strip()
            line = line[:-1].strip() + " " + nxt
            i += 1

        if section == "periods":
            toks = line.split()
            if len(toks) >= 3:
                try:
                    periods.append([float(toks[0]), float(toks[1]), float(toks[2])])
                    if len(periods) == 3:
                        section = None
                except ValueError:
                    section = None
        elif section == "vertices":
            toks = line.split()
            if len(toks) >= 4 and toks[0].isdigit():
                vid = int(toks[0])
                vertices[vid] = np.array([float(toks[1]), float(toks[2]), float(toks[3])], dtype=np.float64)
        elif section == "edges":
            toks = line.split()
            if len(toks) >= 6 and toks[0].isdigit():
                eid = int(toks[0])
                v1, v2 = int(toks[1]), int(toks[2])
                w = np.array([WRAP_MAP[toks[3]], WRAP_MAP[toks[4]], WRAP_MAP[toks[5]]], dtype=np.int64)
                edges[eid] = (v1, v2, w)
        elif section == "faces":
            toks = line.split()
            if len(toks) >= 4 and toks[0].isdigit():
                fid = int(toks[0])
                eids = []
                for t in toks[1:]:
                    if re.fullmatch(r"-?\d+", t):
                        eids.append(int(t))
                    else:
                        break
                faces[fid] = eids
        elif section == "bodies":
            toks = line.split()
            if len(toks) >= 2 and toks[0].isdigit():
                bid = int(toks[0])
                fids = []
                target_vol = None
                j = 1
                reading_faces = True
                while j < len(toks):
                    t = toks[j]
                    if reading_faces and re.fullmatch(r"-?\d+", t):
                        fids.append(int(t))
                        j += 1
                    else:
                        reading_faces = False
                        if t.lower() == "volume" and j + 1 < len(toks):
                            target_vol = float(toks[j + 1])
                            j += 2
                        else:
                            j += 1
                bodies[bid] = {"faces": fids, "target_volume": target_vol}

    if len(periods) != 3:
        raise ValueError(f"Expected 3 period rows, found {len(periods)} in {dmp_path}")

    return {
        "periods": np.array(periods, dtype=np.float64),  # rows are lattice vectors p0, p1, p2
        "vertices": vertices,
        "edges": edges,
        "faces": faces,
        "bodies": bodies,
    }


def edge_tail_head_wrap(edges: dict, signed_eid: int) -> tuple[int, int, np.ndarray]:
    if signed_eid > 0:
        v1, v2, w = edges[signed_eid]
        return v1, v2, w
    v1, v2, w = edges[-signed_eid]
    return v2, v1, -w


def face_loop_vertices_and_shifts(edges: dict, face_eids: list[int], orientation: int) -> list[tuple[int, np.ndarray]]:
    """
    Return ordered vertices (vid, lattice_shift_from_first_vertex) around a face.
    Also checks that the loop closes with zero net torus wrap!
    """
    seq = face_eids if orientation > 0 else [-e for e in reversed(face_eids)]
    verts = []
    cur_shift = np.zeros(3, dtype=np.int64)
    start_v = None
    for idx, se in enumerate(seq):
        v_from, v_to, w = edge_tail_head_wrap(edges, se)
        if idx == 0:
            start_v = v_from
        else:
            if v_from != prev_to:
                raise ValueError(f"Broken edge loop in face: expected {prev_to}, got {v_from}")
        verts.append((v_from, cur_shift.copy()))
        cur_shift = cur_shift + w
        prev_to = v_to
    if prev_to != start_v:
        raise ValueError(f"Face loop did not close on vertex: {prev_to} != {start_v}")
    if not np.all(cur_shift == 0):
        raise ValueError(f"Face loop has nonzero torus wrap {cur_shift.tolist()}!")
    return verts


def unwrap_and_verify(dmp_path: Path, export_cells_json: Path | None = None, export_stl_dir: Path | None = None) -> dict:
    data = parse_dmp(dmp_path)
    P = data["periods"]  # row i is lattice vector i; shift s maps to s @ P
    vertices = data["vertices"]
    edges = data["edges"]
    faces = data["faces"]
    bodies = data["bodies"]

    v_torus = abs(float(np.linalg.det(P)))
    n_cells = len(bodies)
    v_expected = v_torus / n_cells

    # Check every face is a triangle and compute unshared interfacial area directly
    face_areas = {}
    face_edge_map = defaultdict(list)  # abs(eid) -> list of (fid, sign)
    for fid, eids in faces.items():
        if len(eids) != 3:
            raise ValueError(f"Face {fid} is not triangular (has {len(eids)} edges); only triangulated M1 meshes supported.")
        loop = face_loop_vertices_and_shifts(edges, eids, +1)
        pts = [vertices[vid] + shift @ P for vid, shift in loop]
        area = 0.5 * float(np.linalg.norm(np.cross(pts[1] - pts[0], pts[2] - pts[0])))
        face_areas[fid] = area
        for se in eids:
            face_edge_map[abs(se)].append((fid, 1 if se > 0 else -1))

    total_unshared_area = sum(face_areas.values())

    # Identify foam triple-junction edges (valence 3 faces) and compute Plateau dihedral angles
    edge_valences = defaultdict(int)
    triple_dihedral_angles = []
    triple_edges = set()
    for eid, inc in face_edge_map.items():
        edge_valences[len(inc)] += 1
        if len(inc) == 3:
            triple_edges.add(eid)
            v1, v2, w = edges[eid]
            p1 = vertices[v1]
            p2 = vertices[v2] + w @ P
            e_vec = p2 - p1
            e_len = float(np.linalg.norm(e_vec))
            if e_len == 0:
                continue
            e_hat = e_vec / e_len
            # Compute outward tangent vector in each of the 3 triangles perpendicular to edge
            tangents = []
            for fid, sgn in inc:
                eids = faces[fid]
                loop = face_loop_vertices_and_shifts(edges, eids, +1)
                # Find vertex of triangle not equal to v1, v2 along this edge
                pts = [vertices[vid] + shift @ P for vid, shift in loop]
                # Shift triangle so edge starts at p1
                idx_pos = [k for k, se in enumerate(eids) if abs(se) == eid][0]
                se = eids[idx_pos]
                # Tail of se is loop[idx_pos], head is loop[(idx_pos+1)%3], third vertex is loop[(idx_pos+2)%3]
                a = pts[idx_pos]
                b = pts[(idx_pos + 1) % 3]
                c = pts[(idx_pos + 2) % 3]
                if se < 0:
                    a, b = b, a
                # Vector from a to c projected perpendicular to e_hat
                ac = c - a
                perp = ac - np.dot(ac, e_hat) * e_hat
                norm_p = float(np.linalg.norm(perp))
                if norm_p > 0:
                    tangents.append(perp / norm_p)
            if len(tangents) == 3:
                for i1 in range(3):
                    for i2 in range(i1 + 1, 3):
                        cos_th = float(np.clip(np.dot(tangents[i1], tangents[i2]), -1.0, 1.0))
                        triple_dihedral_angles.append(math.degrees(math.acos(cos_th)))

    # Identify 4-fold Plateau vertices (vertices incident to >= 3 triple-junction edges)
    vert_triple_inc = defaultdict(list)  # vid -> list of unit outgoing direction vectors along triple edges
    for eid in triple_edges:
        v1, v2, w = edges[eid]
        p1 = vertices[v1]
        p2 = vertices[v2] + w @ P
        d = p2 - p1
        dn = float(np.linalg.norm(d))
        if dn > 0:
            u = d / dn
            vert_triple_inc[v1].append(u)
            vert_triple_inc[v2].append(-u)

    plateau_vertex_valences = defaultdict(int)
    tetrahedral_angles = []
    for vid, vecs in vert_triple_inc.items():
        plateau_vertex_valences[len(vecs)] += 1
        if len(vecs) == 4:
            for i1 in range(4):
                for i2 in range(i1 + 1, 4):
                    cos_th = float(np.clip(np.dot(vecs[i1], vecs[i2]), -1.0, 1.0))
                    tetrahedral_angles.append(math.degrees(math.acos(cos_th)))

    # Check every face appears in exactly 2 bodies with opposite orientation (space-filling & no double counting)
    face_body_inc = defaultdict(list)
    for bid, binfo in bodies.items():
        for sf in binfo["faces"]:
            face_body_inc[abs(sf)].append((bid, 1 if sf > 0 else -1))

    shared_face_ok = True
    for fid in faces:
        inc = face_body_inc[fid]
        if len(inc) != 2 or inc[0][1] + inc[1][1] != 0:
            shared_face_ok = False

    # Build canonical dihedral-wedge adjacency around every edge in the foam.
    # For any oriented face (fid, orient) traversing signed edge se (in direction e_hat),
    # compute its outward tangent perpendicular to e_hat and its face normal.
    # Around any edge, sorting sheets cyclically by angle around e_hat pairs each oriented
    # face side (fid, orient) with the unique adjacent sheet enclosing the same cell wedge!
    # Convention: SE body face list has consistent orientation (either all outward or all inward
    # per body; we handle cyclic pairing cleanly via exact signed angle around e_hat).
    # Specifically, for a triangle (p0, p1, p2) with directed edge p0->p1 = e_vec:
    #   n = (p1 - p0) x (p2 - p0) = e_vec x (p2 - p0) = e_vec x t_perp
    # So (e_hat, t_perp, n_hat) is a right-handed frame!
    # Rotating around +e_hat in the right-hand sense moves FROM t_perp TOWARD +n_hat!
    # Thus if face u traverses +e_hat with tangent t_u, its +n_hat side faces the sheet immediately
    # AFTER t_u in counter-clockwise (right-hand) order around +e_hat! And that next sheet v,
    # bounding the SAME wedge with consistent orientation (so its +n_v points into the same wedge),
    # must traverse -e_hat (since for -e_hat, right-hand normal points clockwise around +e_hat, i.e., back into the wedge!).
    # Wait: verify! If u has +e_hat, its +n_u points CCW (+theta) around +e_hat.
    # For the next sheet v at angle theta_v > theta_u, if v traverses -e_hat, its tangent is t_v and its edge is -e_hat,
    # so n_v = (-e_hat) x t_v points CW (-theta) around +e_hat — i.e., DIRECTLY BACK TOWARD u (into the same wedge)!
    # Therefore, around any edge eid (directed along +eid):
    #   Sort all incident faces fid_k by angle theta_k in [0, 2*pi) around +eid.
    #   Let sheet k have signed edge s_k in {+eid, -eid} in its positive face definition.
    #   For an oriented face (fid_k, orient_k):
    #     - If orient_k * sign(s_k) == +1 (traverses +eid): its +normal points CCW -> pairs with sheet (k+1)%m traversing -eid!
    #     - If orient_k * sign(s_k) == -1 (traverses -eid): its +normal points CW  -> pairs with sheet (k-1)%m traversing +eid!
    # This works identically for BOTH valence-2 smooth edges AND valence-3 triple junctions, EVEN under periodic self-adjacency!
    edge_wedge_partner = {}  # (fid, orient, abs_eid) -> (partner_fid, partner_orient)
    for eid, inc in face_edge_map.items():
        v1, v2, w = edges[eid]
        p1 = vertices[v1]
        p2 = vertices[v2] + w @ P
        e_vec = p2 - p1
        e_len = float(np.linalg.norm(e_vec))
        e_hat = e_vec / e_len
        # Build orthonormal basis (u_ref, v_ref) perpendicular to e_hat
        tmp = np.array([1.0, 0.0, 0.0]) if abs(e_hat[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        u_ref = np.cross(e_hat, tmp)
        u_ref /= np.linalg.norm(u_ref)
        v_ref = np.cross(e_hat, u_ref)

        sheets = []
        for fid, sgn in inc:
            eids = faces[fid]
            loop = face_loop_vertices_and_shifts(edges, eids, +1)
            pts = [vertices[vid] + shift @ P for vid, shift in loop]
            idx_pos = [k for k, se in enumerate(eids) if abs(se) == eid][0]
            se = eids[idx_pos]
            a = pts[idx_pos]
            b = pts[(idx_pos + 1) % 3]
            c = pts[(idx_pos + 2) % 3]
            if se < 0:
                a, b = b, a
            ac = c - a
            perp = ac - np.dot(ac, e_hat) * e_hat
            perp /= np.linalg.norm(perp)
            theta = math.atan2(float(np.dot(perp, v_ref)), float(np.dot(perp, u_ref)))
            sheets.append((theta, fid, sgn))  # sgn = +1 if +fid traverses +eid, else -1
        sheets.sort(key=lambda x: x[0])
        m = len(sheets)
        for idx_s, (_, fid_a, sgn_a) in enumerate(sheets):
            # Surface Evolver convention: positive body-face orientation has OUTWARD normal n = e_hat x t_perp.
            # Thus the body INTERIOR lies on the -n_hat (clockwise) side of t_perp around +eid!
            # Case 1: oriented face traverses +eid (orient_a = sgn_a) -> interior is CW -> pairs with (idx_s - 1) % m traversing -eid.
            orient_a_plus = sgn_a
            _, fid_prev, sgn_prev = sheets[(idx_s - 1) % m]
            edge_wedge_partner[(fid_a, orient_a_plus, eid)] = (fid_prev, -sgn_prev)
            # Case 2: oriented face traverses -eid (orient_a = -sgn_a) -> outward normal is CW, interior is CCW -> pairs with (idx_s + 1) % m traversing +eid.
            orient_a_minus = -sgn_a
            _, fid_next, sgn_next = sheets[(idx_s + 1) % m]
            edge_wedge_partner[(fid_a, orient_a_minus, eid)] = (fid_next, sgn_next)

    # Unwrap each body in R^3 via BFS using exact dihedral-wedge neighbor pairing
    cells_report = []
    cells_export = []
    total_signed_vol = 0.0
    total_cell_area = 0.0
    all_holonomy_ok = True
    all_watertight_ok = True
    all_euler_ok = True

    for bid in sorted(bodies.keys()):
        signed_fids = bodies[bid]["faces"]
        local_tris = []
        tri_lookup = {}  # (fid, orient) -> tri_idx
        for ti, sf in enumerate(signed_fids):
            fid = abs(sf)
            orient = 1 if sf > 0 else -1
            eids = faces[fid]
            seq = eids if orient > 0 else [-e for e in reversed(eids)]
            loop = face_loop_vertices_and_shifts(edges, eids, orient)
            local_tris.append((fid, orient, seq, loop))
            tri_lookup[(fid, orient)] = ti

        # BFS to assign integer lattice shift T_ti to each triangle in body bid
        tri_shift = {}
        holonomy_errors = 0
        tri_adj_smooth = defaultdict(list)

        for start_ti in range(len(local_tris)):
            if start_ti in tri_shift:
                continue
            tri_shift[start_ti] = np.zeros(3, dtype=np.int64)
            q = deque([start_ti])
            while q:
                u = q.popleft()
                fid_u, orient_u, seq_u, loop_u = local_tris[u]
                shift_u = tri_shift[u]
                for ku, se_u in enumerate(seq_u):
                    eid_abs = abs(se_u)
                    partner_key = edge_wedge_partner.get((fid_u, orient_u, eid_abs))
                    if partner_key is None or partner_key not in tri_lookup:
                        continue
                    v = tri_lookup[partner_key]
                    if eid_abs not in triple_edges:
                        tri_adj_smooth[u].append(v)
                    _, _, seq_v, loop_v = local_tris[v]
                    # Find index kv in seq_v where se_v == -se_u
                    kv_list = [idx for idx, sv in enumerate(seq_v) if sv == -se_u]
                    if not kv_list:
                        holonomy_errors += 1
                        continue
                    kv = kv_list[0]
                    _, s_tail_u = loop_u[ku]
                    _, _, w_u = edge_tail_head_wrap(edges, se_u)
                    head_abs_shift_u = shift_u + s_tail_u + w_u
                    needed_shift_v = head_abs_shift_u - loop_v[kv][1]
                    if v not in tri_shift:
                        tri_shift[v] = needed_shift_v
                        q.append(v)
                    else:
                        if not np.all(tri_shift[v] == needed_shift_v):
                            holonomy_errors += 1

        if holonomy_errors > 0:
            all_holonomy_ok = False

        # Build unwrapped vertex list & triangle indices in R^3
        unwrapped_vert_idx = {}
        unwrapped_pts = []
        tri_indices = []
        directed_edges = defaultdict(int)
        cell_area = 0.0
        signed_vol_6 = 0.0

        # Group triangles into topological foam faces (connected components not crossing triple_edges)
        visited_t = set()
        foam_faces = []
        for ti in range(len(local_tris)):
            if ti in visited_t:
                continue
            comp = []
            dq = deque([ti])
            visited_t.add(ti)
            while dq:
                cur = dq.popleft()
                comp.append(cur)
                for nb in tri_adj_smooth[cur]:
                    if nb not in visited_t:
                        visited_t.add(nb)
                        dq.append(nb)
            b_unwrapped_pverts = set()
            for c_ti in comp:
                _, _, seq_c, loop_c = local_tris[c_ti]
                sh_c = tri_shift[c_ti]
                for k, se_c in enumerate(seq_c):
                    if abs(se_c) in triple_edges:
                        va, sa = loop_c[k]
                        _, _, wc = edge_tail_head_wrap(edges, se_c)
                        vb, _ = loop_c[(k + 1) % 3]
                        sb = sa + wc
                        if len(vert_triple_inc[va]) == 4:
                            b_unwrapped_pverts.add((va, tuple((sh_c + sa).tolist())))
                        if len(vert_triple_inc[vb]) == 4:
                            b_unwrapped_pverts.add((vb, tuple((sh_c + sb).tolist())))
            foam_faces.append(len(b_unwrapped_pverts))

        for ti, (fid, orient, seq, loop) in enumerate(local_tris):
            sh = tri_shift[ti]
            t_idx = []
            t_pts = []
            for k in range(3):
                vid, lsh = loop[k]
                abs_sh = sh + lsh
                key = (vid, int(abs_sh[0]), int(abs_sh[1]), int(abs_sh[2]))
                if key not in unwrapped_vert_idx:
                    unwrapped_vert_idx[key] = len(unwrapped_pts)
                    unwrapped_pts.append(vertices[vid] + abs_sh @ P)
                t_idx.append(unwrapped_vert_idx[key])
                t_pts.append(unwrapped_pts[unwrapped_vert_idx[key]])
            tri_indices.append(t_idx)
            for k in range(3):
                directed_edges[(t_idx[k], t_idx[(k + 1) % 3])] += 1

            p0, p1, p2 = t_pts[0], t_pts[1], t_pts[2]
            cell_area += 0.5 * float(np.linalg.norm(np.cross(p1 - p0, p2 - p0)))
            signed_vol_6 += float(np.dot(p0, np.cross(p1, p2)))

        # Check watertightness (every directed edge (a,b) matched by exactly one (b,a))
        open_edges = 0
        undirected_edges = set()
        for (a, b), cnt in directed_edges.items():
            if cnt != 1 or directed_edges.get((b, a), 0) != 1:
                open_edges += 1
            undirected_edges.add((min(a, b), max(a, b)))

        if open_edges > 0:
            all_watertight_ok = False

        V_c = len(unwrapped_pts)
        E_c = len(undirected_edges)
        F_c = len(tri_indices)
        chi = V_c - E_c + F_c
        if chi != 2:
            all_euler_ok = False

        # Orient volume positively (in SE body face signs can be inward or outward consistently)
        vol_signed = signed_vol_6 / 6.0
        if vol_signed < 0:
            # Flip triangle winding for consistent outward normals in exports
            tri_indices = [[a, c, b] for a, b, c in tri_indices]
            vol_abs = -vol_signed
        else:
            vol_abs = vol_signed

        # Shift cell so its centroid sits inside the primary fundamental domain [0, P)
        pts_arr = np.array(unwrapped_pts, dtype=np.float64)
        centroid = pts_arr.mean(axis=0)
        frac = np.linalg.solve(P.T, centroid)
        int_shift = np.floor(frac).astype(np.int64)
        pts_arr = pts_arr - int_shift @ P
        centroid = pts_arr.mean(axis=0)

        total_signed_vol += vol_abs
        total_cell_area += cell_area

        face_hist = defaultdict(int)
        for nf in foam_faces:
            face_hist[nf] += 1

        cells_report.append(
            {
                "id": bid,
                "volume": vol_abs,
                "volume_rel_err": abs(vol_abs - v_expected) / v_expected,
                "surface_area": cell_area,
                "normalized_S_cell": cell_area / (vol_abs ** (2.0 / 3.0)),
                "euler_chi": chi,
                "holonomy_errors": holonomy_errors,
                "open_edges": open_edges,
                "mesh_V": V_c,
                "mesh_E": E_c,
                "mesh_F": F_c,
                "foam_face_count": len(foam_faces),
                "foam_face_gon_hist": {str(k): int(v) for k, v in sorted(face_hist.items())},
                "centroid": centroid.tolist(),
            }
        )

        cells_export.append(
            {
                "id": bid,
                "foam_face_count": len(foam_faces),
                "foam_face_gon_hist": {str(k): int(v) for k, v in sorted(face_hist.items())},
                "volume": vol_abs,
                "surface_area": cell_area,
                "centroid": centroid.tolist(),
                "vertices": np.round(pts_arr, 7).tolist(),
                "triangles": tri_indices,
            }
        )

    s_cell = (2.0 * total_unshared_area) / (n_cells * (v_expected ** (2.0 / 3.0)))
    doubling_ratio = total_cell_area / total_unshared_area
    max_vol_rel_err = max(c["volume_rel_err"] for c in cells_report)
    sum_vol_rel_err = abs(total_signed_vol - v_torus) / v_torus

    dihedral_arr = np.array(triple_dihedral_angles, dtype=np.float64) if triple_dihedral_angles else np.array([])
    tet_arr = np.array(tetrahedral_angles, dtype=np.float64) if tetrahedral_angles else np.array([])
    ideal_tet = math.degrees(math.acos(-1.0 / 3.0))

    report = {
        "dmp_file": str(dmp_path),
        "periods": P.tolist(),
        "v_torus": v_torus,
        "n_cells": n_cells,
        "v_expected_per_cell": v_expected,
        "total_unshared_area": total_unshared_area,
        "total_cell_boundary_area": total_cell_area,
        "shared_face_doubling_ratio": doubling_ratio,
        "S_cell": s_cell,
        "S_int": 0.5 * s_cell,
        "A_sphere": s_cell / SPHERE_AREA,
        "Q_iso": (36.0 * math.pi) / (s_cell ** 3),
        "checks": {
            "shared_face_exact_2occ_opposite_orient": shared_face_ok,
            "all_holonomy_zero": all_holonomy_ok,
            "all_watertight_zero_open_edges": all_watertight_ok,
            "all_euler_chi_eq_2": all_euler_ok,
            "max_cell_volume_rel_err": max_vol_rel_err,
            "sum_volume_vs_torus_rel_err": sum_vol_rel_err,
            "space_filling_volume_exact": sum_vol_rel_err < 1e-11 and max_vol_rel_err < 1e-11,
        },
        "plateau_diagnostics": {
            "edge_valence_counts": {str(k): int(v) for k, v in sorted(edge_valences.items())},
            "plateau_vertex_valence_counts": {str(k): int(v) for k, v in sorted(plateau_vertex_valences.items())},
            "triple_junction_dihedral_deg": {
                "count": int(len(dihedral_arr)),
                "mean": float(dihedral_arr.mean()) if len(dihedral_arr) else None,
                "max_dev_from_120": float(np.max(np.abs(dihedral_arr - 120.0))) if len(dihedral_arr) else None,
            },
            "tetrahedral_vertex_angle_deg": {
                "count": int(len(tet_arr)),
                "ideal": ideal_tet,
                "mean": float(tet_arr.mean()) if len(tet_arr) else None,
                "max_dev_from_ideal": float(np.max(np.abs(tet_arr - ideal_tet))) if len(tet_arr) else None,
            },
        },
        "cells": cells_report,
    }

    if export_cells_json is not None:
        export_cells_json.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "meta": {
                "periods": P.tolist(),
                "v_torus": v_torus,
                "n_cells": n_cells,
                "S_cell": s_cell,
                "A_sphere": s_cell / SPHERE_AREA,
                "Q_iso": (36.0 * math.pi) / (s_cell ** 3),
            },
            "cells": cells_export,
        }
        export_cells_json.write_text(json.dumps(payload))

    if export_stl_dir is not None:
        export_stl_dir.mkdir(parents=True, exist_ok=True)
        # Write combined unit cell binary STL
        all_tris = []
        for c in cells_export:
            pts = np.array(c["vertices"], dtype=np.float32)
            for a, b, d in c["triangles"]:
                all_tris.append((pts[a], pts[b], pts[d]))
        write_binary_stl(export_stl_dir / f"{dmp_path.stem}.stl", all_tris)

    return report


def write_binary_stl(path: Path, triangles: list[tuple[np.ndarray, np.ndarray, np.ndarray]]) -> None:
    header = b"PROJECT KELVIN VERIFIED FOAM MESH".ljust(80, b" ")
    with path.open("wb") as f:
        f.write(header)
        f.write(struct.pack("<I", len(triangles)))
        for p0, p1, p2 in triangles:
            n = np.cross(p1 - p0, p2 - p0)
            norm = float(np.linalg.norm(n))
            if norm > 0:
                n = n / norm
            else:
                n = np.zeros(3, dtype=np.float32)
            f.write(
                struct.pack(
                    "<12fH",
                    float(n[0]), float(n[1]), float(n[2]),
                    float(p0[0]), float(p0[1]), float(p0[2]),
                    float(p1[0]), float(p1[1]), float(p1[2]),
                    float(p2[0]), float(p2[1]), float(p2[2]),
                    0,
                )
            )


def main():
    parser = argparse.ArgumentParser(description="Independent geometric verification of Surface Evolver TORUS_FILLED .dmp mesh")
    parser.add_argument("dmp", type=Path, help="Path to .dmp file")
    parser.add_argument("--report-json", type=Path, default=None)
    parser.add_argument("--export-cells-json", type=Path, default=None)
    parser.add_argument("--export-stl-dir", type=Path, default=None)
    args = parser.parse_args()

    report = unwrap_and_verify(args.dmp, args.export_cells_json, args.export_stl_dir)
    if args.report_json:
        args.report_json.parent.mkdir(parents=True, exist_ok=True)
        args.report_json.write_text(json.dumps(report, indent=2))
    print(
        f"VERIFIED {args.dmp.name}: S_cell={report['S_cell']:.12f} A_sphere={report['A_sphere']:.9f} "
        f"doubling={report['shared_face_doubling_ratio']:.15f} "
        f"maxVerr={report['checks']['max_cell_volume_rel_err']:.3e} "
        f"sumVerr={report['checks']['sum_volume_vs_torus_rel_err']:.3e} "
        f"all_ok={all(v for k, v in report['checks'].items() if isinstance(v, bool))}"
    )


if __name__ == "__main__":
    main()
