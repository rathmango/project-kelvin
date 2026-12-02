#!/usr/bin/env python3
"""
Spec S10 Part 2 (G10.2) — Exact Pure-Rational Periodic PL Space-Partition & Upper-Bound [P] Certifier.

Zero floating-point trust in the mathematical certificate! Every single verification step
runs in exact Python `fractions.Fraction` / arbitrary-precision integer arithmetic:
  1. Exact rational lattice P_Q with det(P_Q) == N identically (eliminating V_0^(2/3)).
  2. Exact unwrapped closed oriented 2-manifold check (chi = 2, zero open edges, zero
     holonomy, exact opposite-orientation 2-incidence across all periodic triangles ->
     partial(sum [C_i]) == 0 identically as a 2-chain in T^3).
  3. Exact rational equal-volume projection onto V(C_i) == Fraction(1, 1) for ALL i=1..N
     by shifting one non-adjacent strictly interior face vertex per edge of a cell-adjacency
     spanning tree (exact linear rational solve; verified from scratch via exact divergence
     theorem over all triangles).
  4. Certified exhaustive Z^3 shift-box derivation (S10-A): exact rational fractional
     bounding boxes [a_{i,k}, b_{i,k}] prove the complete integer shift set S(i,j) over
     ALL of Z^3 (never assuming 27 images!).
  5. Exact rational/integer 3D triangle-triangle intersection test (exact orient3d + 2D
     coplanar test, integer grid-hashed AABB pruning with zero float rounding) over ALL
     certified shifts S(i,j), proving zero improper intersections -> Jordan-Brouwer +
     zero boundary jump + sum V_i == det(P_Q) == N proves covering multiplicity w(x) == 1
     a.e. (gap-free, overlap-free exact unit-volume partition of R^3, S10-B).
  6. Pure-rational ceiling witness upper bound (S10-L1): for every unshared triangle t,
     emit rational r_t > 0 and assert 4 * r_t^2 >= ||(p1-p0) x (p2-p0)||^2 in exact
     Fraction arithmetic -> S_PL <= (2/N) * sum(r_t) in Q (library-free [P] theorem!),
     plus optional mpmath.iv cross-check.
"""
from __future__ import annotations

import json
import math
import sys
import time
from collections import Counter, defaultdict, deque
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

from verify_mesh_geometry import parse_dmp


# ---------------------------------------------------------------------------
# Exact rational 3D vector primitives (pure Python Fraction / int)
# ---------------------------------------------------------------------------

def vsub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def vadd(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def vscale(s, a):
    return (s * a[0], s * a[1], s * a[2])


def vdot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def vcross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def det3_mat(P):
    return vdot(P[0], vcross(P[1], P[2]))


def inv3_mat(P):
    d = det3_mat(P)
    assert d != 0, "Singular lattice matrix"
    c0 = vcross(P[1], P[2])
    c1 = vcross(P[2], P[0])
    c2 = vcross(P[0], P[1])
    # Rows of P^{-1} are columns of adj(P)/d
    return (
        (c0[0] / d, c1[0] / d, c2[0] / d),
        (c0[1] / d, c1[1] / d, c2[1] / d),
        (c0[2] / d, c1[2] / d, c2[2] / d),
    )


def mat_vec_row(u, P):
    """Row vector u @ P."""
    return (
        u[0] * P[0][0] + u[1] * P[1][0] + u[2] * P[2][0],
        u[0] * P[0][1] + u[1] * P[1][1] + u[2] * P[2][1],
        u[0] * P[0][2] + u[1] * P[1][2] + u[2] * P[2][2],
    )


def orient3d(a, b, c, d):
    """Exact sign of det([b-a, c-a, d-a]): +1, -1, or 0."""
    val = vdot(vsub(b, a), vcross(vsub(c, a), vsub(d, a)))
    return 1 if val > 0 else (-1 if val < 0 else 0)


def orient2d(a, b, c):
    val = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    return 1 if val > 0 else (-1 if val < 0 else 0)


def on_segment_2d(a, b, p):
    if orient2d(a, b, p) != 0:
        return False
    return (
        min(a[0], b[0]) <= p[0] <= max(a[0], b[0])
        and min(a[1], b[1]) <= p[1] <= max(a[1], b[1])
    )


def seg_intersect_2d(a, b, c, d, strict_endpoints_allowed: set | None = None):
    """Exact 2D closed segment intersection."""
    o1 = orient2d(a, b, c)
    o2 = orient2d(a, b, d)
    o3 = orient2d(c, d, a)
    o4 = orient2d(c, d, b)
    if o1 * o2 < 0 and o3 * o4 < 0:
        return True
    if o1 == 0 and on_segment_2d(a, b, c):
        return True
    if o2 == 0 and on_segment_2d(a, b, d):
        return True
    if o3 == 0 and on_segment_2d(c, d, a):
        return True
    if o4 == 0 and on_segment_2d(c, d, b):
        return True
    return False


def point_in_tri_2d_closed(p, t0, t1, t2):
    o0 = orient2d(t0, t1, p)
    o1 = orient2d(t1, t2, p)
    o2 = orient2d(t2, t0, p)
    has_neg = (o0 < 0) or (o1 < 0) or (o2 < 0)
    has_pos = (o0 > 0) or (o1 > 0) or (o2 > 0)
    return not (has_neg and has_pos)


def point_in_tri_2d_strict(p, t0, t1, t2):
    o0 = orient2d(t0, t1, p)
    o1 = orient2d(t1, t2, p)
    o2 = orient2d(t2, t0, p)
    return (o0 > 0 and o1 > 0 and o2 > 0) or (o0 < 0 and o1 < 0 and o2 < 0)


def seg_strict_cross_2d(a, b, c, d):
    o1 = orient2d(a, b, c)
    o2 = orient2d(a, b, d)
    o3 = orient2d(c, d, a)
    o4 = orient2d(c, d, b)
    return (o1 * o2 < 0) and (o3 * o4 < 0)


def point_on_seg_strict_2d(a, b, p):
    if p == a or p == b:
        return False
    return on_segment_2d(a, b, p)


def tri_tri_improper_intersect_exact(T1, T2) -> bool:
    """
    Exact arithmetic (int or Fraction) predicate returning True iff closed triangles
    T1 = (a0, a1, a2) and T2 = (b0, b1, b2) have an IMPROPER intersection
    (any intersection point NOT contained in a common shared vertex or shared edge).
    Works cleanly for arbitrary non-degenerate 3D triangles!
    """
    # Exact vertex equality check (identify shared vertices)
    shared = []
    for i, p in enumerate(T1):
        for j, q in enumerate(T2):
            if p == q:
                shared.append((i, j))
    n_shared = len(shared)
    if n_shared >= 3:
        # Identical triangle (allowed ONLY if caller excluded identical faces; if reached here, overlap!)
        return True

    # 3D AABB quick reject (exact)
    for k in range(3):
        if max(T1[0][k], T1[1][k], T1[2][k]) < min(T2[0][k], T2[1][k], T2[2][k]):
            return False
        if max(T2[0][k], T2[1][k], T2[2][k]) < min(T1[0][k], T1[1][k], T1[2][k]):
            return False

    # Case 2 shared vertices (shared edge): improper iff coplanar AND non-shared vertices on SAME side of shared edge
    if n_shared == 2:
        i_set = {x[0] for x in shared}
        j_set = {x[1] for x in shared}
        e0 = T1[shared[0][0]]
        e1 = T1[shared[1][0]]
        p1 = T1[(3 - sum(i_set))]
        p2 = T2[(3 - sum(j_set))]
        if orient3d(e0, e1, p1, p2) != 0:
            return False  # Non-coplanar along shared edge -> meet ONLY at shared edge!
        # Coplanar: check if p1 and p2 lie on same side of line (e0, e1)
        n1 = vcross(vsub(e1, e0), vsub(p1, e0))
        n2 = vcross(vsub(e1, e0), vsub(p2, e0))
        return vdot(n1, n2) > 0  # Same side -> overlapping interiors!

    # Orientation of T2 vertices w.r.t. plane of T1
    a0, a1, a2 = T1
    b0, b1, b2 = T2
    d0 = orient3d(a0, a1, a2, b0)
    d1 = orient3d(a0, a1, a2, b1)
    d2 = orient3d(a0, a1, a2, b2)

    if (d0 > 0 and d1 > 0 and d2 > 0) or (d0 < 0 and d1 < 0 and d2 < 0):
        return False

    # Case 1 shared vertex: if the other 2 vertices of T2 lie strictly on the same side of plane(T1),
    # then T1 and T2 meet ONLY at the shared vertex!
    if n_shared == 1:
        si, sj = shared[0]
        other_d = [d for idx, d in enumerate((d0, d1, d2)) if idx != sj]
        if (other_d[0] > 0 and other_d[1] > 0) or (other_d[0] < 0 and other_d[1] < 0):
            return False

    # Orientation of T1 vertices w.r.t. plane of T2
    e0 = orient3d(b0, b1, b2, a0)
    e1 = orient3d(b0, b1, b2, a1)
    e2 = orient3d(b0, b1, b2, a2)

    if (e0 > 0 and e1 > 0 and e2 > 0) or (e0 < 0 and e1 < 0 and e2 < 0):
        return False

    if n_shared == 1:
        si, sj = shared[0]
        other_e = [e for idx, e in enumerate((e0, e1, e2)) if idx != si]
        if (other_e[0] > 0 and other_e[1] > 0) or (other_e[0] < 0 and other_e[1] < 0):
            return False

    # Coplanar case (d0 == d1 == d2 == 0)
    if d0 == 0 and d1 == 0 and d2 == 0:
        n = vcross(vsub(a1, a0), vsub(a2, a0))
        an = (abs(n[0]), abs(n[1]), abs(n[2]))
        if an[0] >= an[1] and an[0] >= an[2]:
            c1, c2 = 1, 2
        elif an[1] >= an[2]:
            c1, c2 = 0, 2
        else:
            c1, c2 = 0, 1
        P1 = [(p[c1], p[c2]) for p in T1]
        P2 = [(p[c1], p[c2]) for p in T2]
        if n_shared == 0:
            for p in P1:
                if point_in_tri_2d_closed(p, P2[0], P2[1], P2[2]):
                    return True
            for p in P2:
                if point_in_tri_2d_closed(p, P1[0], P1[1], P1[2]):
                    return True
            for i in range(3):
                for j in range(3):
                    if seg_intersect_2d(P1[i], P1[(i + 1) % 3], P2[j], P2[(j + 1) % 3]):
                        return True
            return False
        else:
            # 1 shared vertex in coplanar case: improper iff any non-shared vertex lies in other tri,
            # or any strict edge crossing / interior point-on-edge occurs!
            si, sj = shared[0]
            for i, p in enumerate(P1):
                if i != si and point_in_tri_2d_closed(p, P2[0], P2[1], P2[2]):
                    return True
            for j, q in enumerate(P2):
                if j != sj and point_in_tri_2d_closed(q, P1[0], P1[1], P1[2]):
                    return True
            for i in range(3):
                u1, u2 = P1[i], P1[(i + 1) % 3]
                for j in range(3):
                    v1, v2 = P2[j], P2[(j + 1) % 3]
                    if seg_strict_cross_2d(u1, u2, v1, v2):
                        return True
                    for pt in (u1, u2):
                        if pt != P1[si] and point_on_seg_strict_2d(v1, v2, pt):
                            return True
                    for pt in (v1, v2):
                        if pt != P2[sj] and point_on_seg_strict_2d(u1, u2, pt):
                            return True
            return False

    # Non-coplanar crossing: compute exact 1D intersection intervals on the line L = plane(T1) ∩ plane(T2)!
    # A triangle T intersects plane(other) in a closed segment [s_lo, s_hi] along L (using exact Fraction parameters!).
    def plane_slice_points(T, signs):
        pts = []
        for idx in range(3):
            if signs[idx] == 0:
                pts.append(T[idx])
        for i in range(3):
            j = (i + 1) % 3
            if signs[i] * signs[j] < 0:
                # Exact rational intersection point of edge (T[i], T[j]) with other plane
                pi, pj = T[i], T[j]
                # Parameter t = -signed_dist(pi) / (signed_dist(pj) - signed_dist(pi))
                pts.append(("edge", pi, pj))
        return pts

    # Resolve exact points of T2 ∩ plane(T1) and T1 ∩ plane(T2)
    n1 = vcross(vsub(a1, a0), vsub(a2, a0))
    n2 = vcross(vsub(b1, b0), vsub(b2, b0))
    L_dir = vcross(n1, n2)
    # Pick dominant coordinate axis k of L_dir for exact 1D comparison!
    abs_L = (abs(L_dir[0]), abs(L_dir[1]), abs(L_dir[2]))
    axis = 0 if (abs_L[0] >= abs_L[1] and abs_L[0] >= abs_L[2]) else (1 if abs_L[1] >= abs_L[2] else 2)

    def resolve_interval(T, signs, plane_p0, plane_n):
        vals = []
        for idx in range(3):
            if signs[idx] == 0:
                vals.append(Fraction(T[idx][axis]))
        for i in range(3):
            j = (i + 1) % 3
            if signs[i] * signs[j] < 0:
                vi = vdot(vsub(T[i], plane_p0), plane_n)
                vj = vdot(vsub(T[j], plane_p0), plane_n)
                # x(t) = T[i][axis] + (-vi / (vj - vi)) * (T[j][axis] - T[i][axis])
                val = Fraction(T[i][axis]) + Fraction(-vi, vj - vi) * (T[j][axis] - T[i][axis])
                vals.append(val)
        return min(vals), max(vals)

    lo1, hi1 = resolve_interval(T1, (e0, e1, e2), b0, n2)
    lo2, hi2 = resolve_interval(T2, (d0, d1, d2), a0, n1)
    if hi1 < lo2 or hi2 < lo1:
        return False
    if n_shared == 1:
        # Allowed ONLY if the overlap interval is the single shared vertex coordinate!
        sv = Fraction(T1[shared[0][0]][axis])
        ov_lo = max(lo1, lo2)
        ov_hi = min(hi1, hi2)
        return not (ov_lo == ov_hi == sv)
    return True


def rational_ceil_sqrt_half(Q: Fraction, digits: int = 15) -> Fraction:
    """
    Given exact rational Q >= 0, return rational witness r > 0 (with denominator 10^digits)
    satisfying 4 * r^2 >= Q in EXACT Fraction arithmetic!
    """
    if Q == 0:
        return Fraction(0, 1)
    scale = 10 ** digits
    # Need (2 * k / scale)^2 >= Q.numerator / Q.denominator
    # <=> 4 * k^2 * Q.denominator >= Q.numerator * scale^2
    # <=> k^2 >= ceil(Q.numerator * scale^2 / (4 * Q.denominator))
    num = Q.numerator * (scale * scale)
    den = 4 * Q.denominator
    target = (num + den - 1) // den
    k = math.isqrt(target)
    if k * k < target:
        k += 1
    r = Fraction(k, scale)
    assert 4 * r * r >= Q, "Rational ceiling witness failed exact check!"
    return r


def floor_frac(x: Fraction) -> int:
    return x.numerator // x.denominator


def ceil_frac(x: Fraction) -> int:
    return -((-x.numerator) // x.denominator)


def certify_dmp_exact_rational(
    dmp_path: Path,
    quant_den: int = 10**9,
    mpmath_check: bool = True,
    export_cert_gz: Path | None = None,
) -> dict[str, Any]:
    """
    Build and verify a 100% pure-rational [P] periodic PL space-partition certificate
    from a Surface Evolver M1 dump file.
    """
    t0 = time.time()
    dmp = parse_dmp(dmp_path)
    P_fl = dmp["periods"]
    verts_fl = dmp["vertices"]
    edges = dmp["edges"]
    faces = dmp["faces"]
    bodies = {bid: (b["faces"] if isinstance(b, dict) else b) for bid, b in dmp["bodies"].items()}
    n_cells = len(bodies)

    # Step 1: Exact rational lattice P_Q with det(P_Q) == Fraction(N, 1) identically!
    def q_round(x: float, D: int = quant_den) -> Fraction:
        return Fraction(int(round(float(x) * D)), D)

    P_raw = [
        (q_round(P_fl[r, 0]), q_round(P_fl[r, 1]), q_round(P_fl[r, 2]))
        for r in range(3)
    ]
    d_raw = det3_mat(P_raw)
    if d_raw < 0:
        P_raw[2] = (-P_raw[2][0], -P_raw[2][1], -P_raw[2][2])
        d_raw = -d_raw
    # First scale ALL 3 rows isotropically by rational approximation to (N / d_raw)^(1/3) so
    # aspect ratio is preserved to <1e-12 even when the input dump has V_cell != 1 (e.g. Kelvin twointor.fe V_cell=4!),
    # then absorb only the O(1e-12) residual into row 2 so det(P_Q) == N EXACTLY!
    iso_s = q_round((n_cells / float(d_raw)) ** (1.0 / 3.0), 10**12)
    P_iso = [
        (P_raw[r][0] * iso_s, P_raw[r][1] * iso_s, P_raw[r][2] * iso_s)
        for r in range(3)
    ]
    d_iso = det3_mat(P_iso)
    scale_r2 = Fraction(n_cells, 1) / d_iso
    P_Q = (
        P_iso[0],
        P_iso[1],
        (P_iso[2][0] * scale_r2, P_iso[2][1] * scale_r2, P_iso[2][2] * scale_r2),
    )
    assert det3_mat(P_Q) == Fraction(n_cells, 1), "det(P_Q) != N!"
    P_Q_inv = inv3_mat(P_Q)

    # Convert every vertex to exact rational fractional coordinates u_v in Q^3 (denominator quant_den),
    # then exact Cartesian coordinate p_v = u_v @ P_Q!
    P_fl_inv = np.linalg.inv(P_fl)
    u_verts: dict[int, tuple[Fraction, Fraction, Fraction]] = {}
    for vid, xyz in verts_fl.items():
        u_fl = xyz @ P_fl_inv
        u_verts[vid] = (q_round(u_fl[0]), q_round(u_fl[1]), q_round(u_fl[2]))

    # V4A C5: Explicitly verify all distinct vertex IDs are distinct points modulo Z^3!
    mod1_seen: set[tuple[Fraction, Fraction, Fraction]] = set()
    for vid, uv in u_verts.items():
        uv_m1 = (uv[0] - floor_frac(uv[0]), uv[1] - floor_frac(uv[1]), uv[2] - floor_frac(uv[2]))
        assert uv_m1 not in mod1_seen, f"Duplicate vertex coordinates mod Z^3 at vid={vid}!"
        mod1_seen.add(uv_m1)
    all_verts_distinct_mod_Z3 = True

    # Step 2: Build oriented face vertex loops with exact integer wraps from dump
    def face_vertex_loop(fid_signed: int):
        fid = abs(fid_signed)
        f_edges = faces[fid]
        if fid_signed < 0:
            f_edges = [-e for e in reversed(f_edges)]
        v_list = []
        shift = (0, 0, 0)
        for es in f_edges:
            eid = abs(es)
            v1, v2, w = edges[eid]
            if es > 0:
                u, v, ew = v1, v2, (int(w[0]), int(w[1]), int(w[2]))
            else:
                u, v, ew = v2, v1, (-int(w[0]), -int(w[1]), -int(w[2]))
            v_list.append((u, shift))
            shift = (shift[0] + ew[0], shift[1] + ew[1], shift[2] + ew[2])
        assert shift == (0, 0, 0), f"Non-zero face loop holonomy on face {fid}: {shift}"
        assert len(v_list) == 3, f"Expected triangular M1 face {fid}, got {len(v_list)} verts"
        return v_list

    # Check exact opposite-orientation 2-incidence across all bodies!
    face_body_occ: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for bid, fids in bodies.items():
        for fs in fids:
            face_body_occ[abs(fs)].append((bid, 1 if fs > 0 else -1))

    assert len(face_body_occ) == len(faces), "Unassigned faces present!"
    for fid, occ in face_body_occ.items():
        assert len(occ) == 2 and (occ[0][1] + occ[1][1] == 0), f"Face {fid} failed opposite 2-incidence: {occ}"

    # Unwrap each cell C_i in exact integer torus shifts (BFS over face adjacency inside cell)
    cell_tris_unwrapped: dict[int, list[tuple[int, int, tuple[tuple[int, tuple[int,int,int]], ...]]]] = {}
    # Each entry: (fid, sign, ((v0, s0), (v1, s1), (v2, s2)))
    cell_topo_ok = True
    cell_adj_faces: dict[tuple[int, int], list[int]] = defaultdict(list)
    for fid, occ in face_body_occ.items():
        b1, s1 = occ[0]
        b2, s2 = occ[1]
        if b1 != b2:
            key = (min(b1, b2), max(b1, b2))
            cell_adj_faces[key].append(fid)

    # Identify triple-junction edges (valence 3 faces) and build canonical dihedral-wedge adjacency around every edge
    # so even self-touching periodic cells (Kelvin BCC, Weaire-Phelan A15) unwrap cleanly!
    face_edge_map: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for fid, eids in faces.items():
        for se in eids:
            face_edge_map[abs(se)].append((fid, 1 if se > 0 else -1))

    triple_verts: set[int] = set()
    edge_wedge_partner: dict[tuple[int, int, int], tuple[int, int]] = {}
    for eid, inc in face_edge_map.items():
        if len(inc) != 2:
            v1, v2, _ = edges[eid]
            triple_verts.add(v1)
            triple_verts.add(v2)
        v1, v2, w = edges[eid]
        p1 = verts_fl[v1]
        p2 = verts_fl[v2] + w @ P_fl
        e_vec = p2 - p1
        e_hat = e_vec / float(np.linalg.norm(e_vec))
        tmp = np.array([1.0, 0.0, 0.0]) if abs(e_hat[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        u_ref = np.cross(e_hat, tmp)
        u_ref /= np.linalg.norm(u_ref)
        v_ref = np.cross(e_hat, u_ref)
        sheets = []
        for fid, sgn in inc:
            eids = faces[fid]
            lp = face_vertex_loop(fid)
            pts = [verts_fl[vid] + np.array(sh, dtype=np.float64) @ P_fl for vid, sh in lp]
            idx_pos = [k for k, se in enumerate(eids) if abs(se) == eid][0]
            se = eids[idx_pos]
            a, b, c = pts[idx_pos], pts[(idx_pos + 1) % 3], pts[(idx_pos + 2) % 3]
            if se < 0:
                a, b = b, a
            ac = c - a
            perp = ac - np.dot(ac, e_hat) * e_hat
            perp /= np.linalg.norm(perp)
            theta = math.atan2(float(np.dot(perp, v_ref)), float(np.dot(perp, u_ref)))
            sheets.append((theta, fid, sgn))
        sheets.sort(key=lambda x: x[0])
        m = len(sheets)
        for idx_s, (_, fid_a, sgn_a) in enumerate(sheets):
            _, fid_prev, sgn_prev = sheets[(idx_s - 1) % m]
            edge_wedge_partner[(fid_a, sgn_a, eid)] = (fid_prev, -sgn_prev)
            _, fid_next, sgn_next = sheets[(idx_s + 1) % m]
            edge_wedge_partner[(fid_a, -sgn_a, eid)] = (fid_next, sgn_next)

    # Identify triple-junction vertices & body memberships
    vert_bodies: dict[int, set[int]] = defaultdict(set)
    for fid, occ in face_body_occ.items():
        loop = face_vertex_loop(fid)
        for vid, _ in loop:
            for bid, _ in occ:
                vert_bodies[vid].add(bid)

    for bid in sorted(bodies.keys()):
        f_signed_list = bodies[bid]
        local_tris = []
        tri_lookup: dict[tuple[int, int], int] = {}
        for ti, fs in enumerate(f_signed_list):
            fid = abs(fs)
            orient = 1 if fs > 0 else -1
            eids = faces[fid]
            seq = eids if orient > 0 else [-e for e in reversed(eids)]
            lp = face_vertex_loop(fs)
            local_tris.append((fid, orient, seq, lp))
            tri_lookup[(fid, orient)] = ti

        # BFS via canonical dihedral-wedge partner map (handles self-touching cells cleanly!)
        face_off: dict[int, tuple[int, int, int]] = {0: (0, 0, 0)}
        q = deque([0])
        while q:
            fi = q.popleft()
            fid_u, orient_u, seq_u, lp_u = local_tris[fi]
            off_i = face_off[fi]
            for ku, se_u in enumerate(seq_u):
                eid_abs = abs(se_u)
                pkey = edge_wedge_partner.get((fid_u, orient_u, eid_abs))
                assert pkey in tri_lookup, f"Body {bid} missing wedge partner {pkey} on edge {eid_abs}!"
                fj = tri_lookup[pkey]
                _, _, seq_v, lp_v = local_tris[fj]
                kv = [idx for idx, sv in enumerate(seq_v) if sv == -se_u][0]
                # Vertex lp_u[(ku+1)%3] == head of se_u == tail of -se_u == lp_v[kv]!
                s_head_u = lp_u[(ku + 1) % 3][1]
                s_tail_v = lp_v[kv][1]
                assert lp_u[(ku + 1) % 3][0] == lp_v[kv][0], "Vertex mismatch across wedge edge!"
                cand_off = (
                    s_head_u[0] + off_i[0] - s_tail_v[0],
                    s_head_u[1] + off_i[1] - s_tail_v[1],
                    s_head_u[2] + off_i[2] - s_tail_v[2],
                )
                if fj not in face_off:
                    face_off[fj] = cand_off
                    q.append(fj)
                else:
                    assert face_off[fj] == cand_off, f"Body {bid} non-zero cell holonomy!"

        assert len(face_off) == len(f_signed_list), f"Body {bid} disconnected ({len(face_off)}/{len(f_signed_list)})"

        # Recenter unwrapped body so its mean fractional coord lies in [0,1)^3
        tris = []
        all_uv = []
        for fi, (fid, orient, _, lp) in enumerate(local_tris):
            off = face_off[fi]
            t_vs = tuple((v, (s[0] + off[0], s[1] + off[1], s[2] + off[2])) for v, s in lp)
            tris.append((fid, orient, t_vs))
            for v, sh in t_vs:
                all_uv.append((u_verts[v][0] + sh[0], u_verts[v][1] + sh[1], u_verts[v][2] + sh[2]))

        mean_u = [sum(p[k] for p in all_uv) / len(all_uv) for k in range(3)]
        recenter = tuple(floor_frac(mean_u[k]) for k in range(3))
        tris_rec = []
        edge_counts = Counter()
        vert_set = set()
        for fid, sgn, t_vs in tris:
            nt = tuple((v, (sh[0] - recenter[0], sh[1] - recenter[1], sh[2] - recenter[2])) for v, sh in t_vs)
            tris_rec.append((fid, sgn, nt))
            for k in range(3):
                a_v = nt[k]
                b_v = nt[(k + 1) % 3]
                vert_set.add(a_v)
                edge_counts[(a_v, b_v)] += 1
        # Verify exact closed 2-cycle (every directed edge canceled by exact reverse edge) & chi == 2
        for (a_v, b_v), cnt in edge_counts.items():
            assert cnt == 1 and edge_counts[(b_v, a_v)] == 1, f"Body {bid} open/non-manifold edge!"
        V_c = len(vert_set)
        E_c = len(edge_counts) // 2
        F_c = len(tris_rec)
        assert V_c - E_c + F_c == 2, f"Body {bid} Euler chi = {V_c - E_c + F_c} != 2!"
        cell_tris_unwrapped[bid] = tris_rec

    t_unwrap = time.time()

    # Helper: exact Cartesian coordinate of (vid, shift)
    def cart_pos(vid: int, sh: tuple[int, int, int]) -> tuple[Fraction, Fraction, Fraction]:
        uv = u_verts[vid]
        return mat_vec_row((uv[0] + sh[0], uv[1] + sh[1], uv[2] + sh[2]), P_Q)

    def cell_signed_volume(bid: int) -> Fraction:
        acc = Fraction(0, 1)
        for _, _, t_vs in cell_tris_unwrapped[bid]:
            p0 = cart_pos(*t_vs[0])
            p1 = cart_pos(*t_vs[1])
            p2 = cart_pos(*t_vs[2])
            acc += vdot(p0, vcross(p1, p2))
        return acc / 6

    # Check initial exact rational volumes and orientation sign!
    init_vols = {bid: cell_signed_volume(bid) for bid in sorted(bodies.keys())}
    # If Surface Evolver oriented bodies inward (all negative), flip body orientations globally!
    if all(v < 0 for v in init_vols.values()):
        for bid in cell_tris_unwrapped:
            cell_tris_unwrapped[bid] = [
                (fid, -sgn, (t_vs[0], t_vs[2], t_vs[1]))
                for fid, sgn, t_vs in cell_tris_unwrapped[bid]
            ]
        init_vols = {bid: -v for bid, v in init_vols.items()}

    for bid, v in init_vols.items():
        assert v > 0, f"Cell {bid} non-positive initial volume {float(v)}"
    sum_init_vol = sum(init_vols.values(), Fraction(0, 1))
    assert sum_init_vol == Fraction(n_cells, 1), f"Sum of initial exact volumes {sum_init_vol} != {n_cells}!"
    max_init_vol_err = max(abs(float(v) - 1.0) for v in init_vols.values())

    # Step 3: Exact rational equal-volume projection onto V(C_i) == Fraction(1, 1) via spanning tree!
    # Pick one strictly interior vertex per spanning-tree cell-cell interface, pairwise non-adjacent!
    bids_sorted = sorted(bodies.keys())
    adj_graph: dict[int, list[int]] = defaultdict(list)
    for (b1, b2) in cell_adj_faces:
        adj_graph[b1].append(b2)
        adj_graph[b2].append(b1)

    # BFS spanning tree rooted at bids_sorted[0]
    root = bids_sorted[0]
    parent: dict[int, int | None] = {root: None}
    order = [root]
    q = deque([root])
    while q:
        u = q.popleft()
        for w in sorted(adj_graph[u]):
            if w not in parent:
                parent[w] = u
                order.append(w)
                q.append(w)
    assert len(order) == n_cells, "Cell adjacency graph is not connected!"

    # Vertex-triangle adjacency (by global vid) to guarantee chosen interior vertices share NO triangle!
    vert_nbr_verts: dict[int, set[int]] = defaultdict(set)
    for fid in faces:
        lp = face_vertex_loop(fid)
        vids = [x[0] for x in lp]
        for a in vids:
            for b in vids:
                vert_nbr_verts[a].add(b)

    # For each spanning-tree edge (child, par), choose a strictly interior vertex on their shared interface
    used_or_blocked: set[int] = set()
    tree_edge_vertex: dict[tuple[int, int], int] = {}
    for ch in order[1:]:
        par = parent[ch]
        key = (min(ch, par), max(ch, par))
        # Candidate vertices: appear ONLY in bodies {ch, par} (strictly interior to interface!)
        cand_vids = set()
        for fid in cell_adj_faces[key]:
            for v, _ in face_vertex_loop(fid):
                if vert_bodies[v] == {ch, par} and v not in triple_verts and v not in used_or_blocked:
                    cand_vids.add(v)
        assert cand_vids, f"No available interior vertex on interface ({ch}, {par})!"
        # Pick the candidate with largest normal area derivative magnitude for best conditioning!
        best_v = None
        best_mag = Fraction(-1, 1)
        best_grad = None
        for v in sorted(cand_vids):
            # Compute exact linear volume gradient dV(ch)/dp_v = (1/6) sum_{T=(v, b, c) in ch} (p_b x p_c)
            # Note: since all shifts are constant, sum over star of v in cell ch!
            grad = (Fraction(0), Fraction(0), Fraction(0))
            for _, _, t_vs in cell_tris_unwrapped[ch]:
                for k in range(3):
                    if t_vs[k][0] == v:
                        pb = cart_pos(*t_vs[(k + 1) % 3])
                        pc = cart_pos(*t_vs[(k + 2) % 3])
                        # Translation-invariant formula: (pb - p_ref) x (pc - p_ref), wait:
                        # sum_{closed star} (pb x pc) IS exact! Let's verify: d/dv (v . (pb x pc)) = pb x pc!
                        grad = vadd(grad, vcross(pb, pc))
            mag2 = vdot(grad, grad)
            if mag2 > best_mag:
                best_mag = mag2
                best_v = v
                best_grad = grad
        assert best_v is not None and best_mag > 0
        tree_edge_vertex[(ch, par)] = best_v
        used_or_blocked.update(vert_nbr_verts[best_v])

    # Solve exact rational tree fluxes from leaves up to root!
    # Need net_flux[ch] = target volume change into ch's subtree = sum_{u in subtree(ch)} (1 - V_init[u])
    subtree_deficit = {b: Fraction(1, 1) - init_vols[b] for b in bids_sorted}
    shifts_applied = []
    for ch in reversed(order[1:]):
        par = parent[ch]
        dV_needed = subtree_deficit[ch]
        subtree_deficit[par] += dV_needed
        v = tree_edge_vertex[(ch, par)]
        # Compute exact dV(ch)/dp_v = (1/6) sum_{T=(v,b,c) in ch} (p_b x p_c)
        grad6 = (Fraction(0), Fraction(0), Fraction(0))
        for _, _, t_vs in cell_tris_unwrapped[ch]:
            for k in range(3):
                if t_vs[k][0] == v:
                    pb = cart_pos(*t_vs[(k + 1) % 3])
                    pc = cart_pos(*t_vs[(k + 2) % 3])
                    grad6 = vadd(grad6, vcross(pb, pc))
        # Choose a compact rational direction vector d_dir aligned with grad6 (rounded to 1e-4 so denominator stays tiny!)
        g_fl = np.array([float(x) for x in grad6], dtype=np.float64)
        g_fl /= np.linalg.norm(g_fl)
        d_cart = (q_round(g_fl[0], 10000), q_round(g_fl[1], 10000), q_round(g_fl[2], 10000))
        slope = vdot(d_cart, grad6) / 6
        assert slope != 0
        t_step = dV_needed / slope
        dp_cart = vscale(t_step, d_cart)
        du = mat_vec_row(dp_cart, P_Q_inv)
        u_verts[v] = vadd(u_verts[v], du)
        shifts_applied.append({"edge": [ch, par], "vid": v, "dV_needed": float(dV_needed), "cart_shift_norm": math.sqrt(float(vdot(dp_cart, dp_cart)))})

    assert subtree_deficit[root] == 0, f"Root volume residual {subtree_deficit[root]} != 0!"

    # Independently verify EVERY cell's exact rational volume == Fraction(1, 1) from scratch!
    exact_vols = {bid: cell_signed_volume(bid) for bid in bids_sorted}
    for bid, v in exact_vols.items():
        assert v == Fraction(1, 1), f"EXACT VOLUME CHECK FAILED on cell {bid}: {v} != 1!"
    t_vol = time.time()

    # Step 4: S10-A Certified Exhaustive Z^3 Shift Set + Exact Rational Non-Intersection Check!
    # Compute exact fractional bounding boxes B_i = [a_{i,k}, b_{i,k}] for every unwrapped cell C_i!
    cell_frac_bbox: dict[int, tuple[tuple[Fraction, Fraction], ...]] = {}
    for bid in bids_sorted:
        us = [[], [], []]
        for _, _, t_vs in cell_tris_unwrapped[bid]:
            for v, sh in t_vs:
                uv = u_verts[v]
                for k in range(3):
                    us[k].append(uv[k] + sh[k])
        cell_frac_bbox[bid] = tuple((min(us[k]), max(us[k])) for k in range(3))

    # Certify exact shift sets S(i, j) over ALL of Z^3!
    certified_shifts: dict[tuple[int, int], list[tuple[int, int, int]]] = {}
    max_shift_radius = [0, 0, 0]
    total_shift_pairs = 0
    for i_idx, bi in enumerate(bids_sorted):
        Bi = cell_frac_bbox[bi]
        for j_idx in range(i_idx, len(bids_sorted)):
            bj = bids_sorted[j_idx]
            Bj = cell_frac_bbox[bj]
            ranges = []
            for k in range(3):
                # Intersection of [a_i, b_i] and [a_j + s, b_j + s] requires a_i <= b_j + s and a_j + s <= b_i
                # <=> a_i - b_j <= s <= b_i - a_j
                s_lo = ceil_frac(Bi[k][0] - Bj[k][1])
                s_hi = floor_frac(Bi[k][1] - Bj[k][0])
                ranges.append(range(s_lo, s_hi + 1))
                max_shift_radius[k] = max(max_shift_radius[k], abs(s_lo), abs(s_hi))
            s_list = [(sx, sy, sz) for sx in ranges[0] for sy in ranges[1] for sz in ranges[2]]
            certified_shifts[(bi, bj)] = s_list
            total_shift_pairs += len(s_list)

    # Precompute exact Cartesian coordinates for every unwrapped cell's triangles + exact integer-scaled AABBs!
    # Exact grid hashing in integer coordinates: floor(coord * GRID_S) and ceil(coord * GRID_S) (ZERO float rounding!).
    GRID_S = 12  # ~12 grid cells per unit length -> tiny candidate buckets!
    # Store unshared unique periodic triangles AND check all cell-cell pairs!
    # Wait: even cleaner & faster — every periodic triangle appears ONCE in the unshared triangle set F_unshared!
    # Checking every pair of unshared triangles (t1, t2 + sP) across the union of ALL certified cell shift sets
    # (expanded by every triangle's fractional bounding box relative to [0,1)^3) checks BOTH intra-cell and
    # inter-cell intersections across ALL of R^3 simultaneously!
    # Let's prove that! Every triangle T in cell C_i is a periodic image of a unique unshared triangle f in F_unshared!
    # If we shift each unshared triangle f so its first vertex fractional coord is in [0,1)^3, compute exact
    # global fractional bbox [U_min, U_max] of ALL unshared triangles, then any two shifted unshared triangles
    # f1 and f2 + sP can intersect ONLY if s_k in [ceil(U_min[k] - U_max[k]), floor(U_max[k] - U_min[k])]!
    unshared_tris_cart = []  # list of (fid, (p0, p1, p2), exact_aabb_grid)
    unshared_frac_min = [Fraction(10**9), Fraction(10**9), Fraction(10**9)]
    unshared_frac_max = [Fraction(-10**9), Fraction(-10**9), Fraction(-10**9)]
    unshared_tri_frac_bboxes = []

    for fid in sorted(faces.keys()):
        lp = face_vertex_loop(fid)
        # Shift so vertex 0 fractional coord is in [0, 1)^3
        v0, s0 = lp[0]
        base_sh = tuple(floor_frac(u_verts[v0][k] + s0[k]) for k in range(3))
        pts = []
        f_min = [Fraction(10**9)] * 3
        f_max = [Fraction(-10**9)] * 3
        for v, sh in lp:
            uv = (
                u_verts[v][0] + sh[0] - base_sh[0],
                u_verts[v][1] + sh[1] - base_sh[1],
                u_verts[v][2] + sh[2] - base_sh[2],
            )
            for k in range(3):
                if uv[k] < f_min[k]: f_min[k] = uv[k]
                if uv[k] > f_max[k]: f_max[k] = uv[k]
                if uv[k] < unshared_frac_min[k]: unshared_frac_min[k] = uv[k]
                if uv[k] > unshared_frac_max[k]: unshared_frac_max[k] = uv[k]
            pts.append(mat_vec_row(uv, P_Q))
        unshared_tris_cart.append((fid, tuple(pts)))
        unshared_tri_frac_bboxes.append((tuple(f_min), tuple(f_max)))

    # Certified global shift box for ALL unshared triangles over ALL of Z^3!
    global_s_ranges = [
        range(
            ceil_frac(unshared_frac_min[k] - unshared_frac_max[k]),
            floor_frac(unshared_frac_max[k] - unshared_frac_min[k]) + 1,
        )
        for k in range(3)
    ]
    all_certified_shifts = [
        (sx, sy, sz)
        for sx in global_s_ranges[0]
        for sy in global_s_ranges[1]
        for sz in global_s_ranges[2]
    ]
    shift_cart_vecs = {
        s: mat_vec_row((Fraction(s[0]), Fraction(s[1]), Fraction(s[2])), P_Q)
        for s in all_certified_shifts
    }

    # Precompute exact integer Cartesian grid bounding boxes for unshared triangles
    # AND exact float AABBs ONLY? NO! Pure exact integer floor/ceil of (coord * GRID_S)!
    def exact_grid_aabb(pts):
        return (
            floor_frac(min(pts[0][0], pts[1][0], pts[2][0]) * GRID_S),
            ceil_frac(max(pts[0][0], pts[1][0], pts[2][0]) * GRID_S),
            floor_frac(min(pts[0][1], pts[1][1], pts[2][1]) * GRID_S),
            ceil_frac(max(pts[0][1], pts[1][1], pts[2][1]) * GRID_S),
            floor_frac(min(pts[0][2], pts[1][2], pts[2][2]) * GRID_S),
            ceil_frac(max(pts[0][2], pts[1][2], pts[2][2]) * GRID_S),
        )

    # Index ALL shifted copies of unshared triangles that overlap the fundamental box of unshared_tris_cart!
    # First compute exact integer grid bounds of base (s=(0,0,0)) unshared triangles!
    base_aabbs = [exact_grid_aabb(pts) for _, pts in unshared_tris_cart]
    gxmin = min(a[0] for a in base_aabbs)
    gxmax = max(a[1] for a in base_aabbs)
    gymin = min(a[2] for a in base_aabbs)
    gymax = max(a[3] for a in base_aabbs)
    gzmin = min(a[4] for a in base_aabbs)
    gzmax = max(a[5] for a in base_aabbs)

    # Insert base triangles (s=(0,0,0)) into exact integer spatial hash grid
    grid_buckets: dict[tuple[int, int, int], list[int]] = defaultdict(list)
    for idx, bb in enumerate(base_aabbs):
        for gx in range(bb[0], bb[1] + 1):
            for gy in range(bb[2], bb[3] + 1):
                for gz in range(bb[4], bb[5] + 1):
                    grid_buckets[(gx, gy, gz)].append(idx)

    # Now test every (base tri idx1, shifted tri idx2 + sP) with exact rational AABB & exact orient3d!
    # Symmetry: for s == (0,0,0), test idx1 < idx2; for s != (0,0,0), test ONLY lex-positive shifts s > (0,0,0)
    # because T1 ∩ (T2 + sP) != ∅ <=> (T1 - sP) ∩ T2 != ∅!
    exact_pairs_tested = 0
    exact_intersections = 0
    intersection_witnesses = []

    # Cache base exact Cartesian AABBs (6 Fractions) for instant exact reject before orient3d
    base_exact_box = [
        (
            min(pts[0][0], pts[1][0], pts[2][0]), max(pts[0][0], pts[1][0], pts[2][0]),
            min(pts[0][1], pts[1][1], pts[2][1]), max(pts[0][1], pts[1][1], pts[2][1]),
            min(pts[0][2], pts[1][2], pts[2][2]), max(pts[0][2], pts[1][2], pts[2][2]),
        )
        for _, pts in unshared_tris_cart
    ]

    for s in all_certified_shifts:
        if s < (0, 0, 0):
            continue  # By translation symmetry, s < 0 is equivalent to -s > 0 with (idx1, idx2) swapped!
        sv = shift_cart_vecs[s]
        is_zero_shift = (s == (0, 0, 0))
        for idx2, (fid2, pts2_base) in enumerate(unshared_tris_cart):
            if is_zero_shift:
                pts2 = pts2_base
                bb2 = base_aabbs[idx2]
                eb2 = base_exact_box[idx2]
            else:
                # Exact fractional bbox reject first!
                fmin2, fmax2 = unshared_tri_frac_bboxes[idx2]
                if (
                    fmax2[0] + s[0] < unshared_frac_min[0] or fmin2[0] + s[0] > unshared_frac_max[0]
                    or fmax2[1] + s[1] < unshared_frac_min[1] or fmin2[1] + s[1] > unshared_frac_max[1]
                    or fmax2[2] + s[2] < unshared_frac_min[2] or fmin2[2] + s[2] > unshared_frac_max[2]
                ):
                    continue
                pts2 = (vadd(pts2_base[0], sv), vadd(pts2_base[1], sv), vadd(pts2_base[2], sv))
                bb2 = exact_grid_aabb(pts2)
                if bb2[1] < gxmin or bb2[0] > gxmax or bb2[3] < gymin or bb2[2] > gymax or bb2[5] < gzmin or bb2[4] > gzmax:
                    continue
                eb2 = (
                    base_exact_box[idx2][0] + sv[0], base_exact_box[idx2][1] + sv[0],
                    base_exact_box[idx2][2] + sv[1], base_exact_box[idx2][3] + sv[1],
                    base_exact_box[idx2][4] + sv[2], base_exact_box[idx2][5] + sv[2],
                )

            cands = set()
            for gx in range(max(bb2[0], gxmin), min(bb2[1], gxmax) + 1):
                for gy in range(max(bb2[2], gymin), min(bb2[3], gymax) + 1):
                    for gz in range(max(bb2[4], gzmin), min(bb2[5], gzmax) + 1):
                        bkt = grid_buckets.get((gx, gy, gz))
                        if bkt:
                            cands.update(bkt)

            for idx1 in cands:
                if is_zero_shift and idx1 >= idx2:
                    continue
                eb1 = base_exact_box[idx1]
                if eb1[1] < eb2[0] or eb2[1] < eb1[0] or eb1[3] < eb2[2] or eb2[3] < eb1[2] or eb1[5] < eb2[4] or eb2[5] < eb1[4]:
                    continue
                exact_pairs_tested += 1
                if tri_tri_improper_intersect_exact(unshared_tris_cart[idx1][1], pts2):
                    exact_intersections += 1
                    if len(intersection_witnesses) < 5:
                        intersection_witnesses.append({"fid1": unshared_tris_cart[idx1][0], "fid2": fid2, "shift": list(s)})

    t_isect = time.time()

    # Step 6: Pure-Rational Ceiling Witness Upper Bound (4 * r_t^2 >= ||(p1-p0) x (p2-p0)||^2)
    sum_r = Fraction(0, 1)
    min_tri_area2 = None
    # Periodic unshared edge incidence check (every periodic edge must have degree 2 [face interior] or 3 [triple junction]!)
    periodic_edge_deg = Counter()
    for fid in faces:
        for es in faces[fid]:
            periodic_edge_deg[abs(es)] += 1
    periodic_edge_deg_hist = dict(sorted(Counter(periodic_edge_deg.values()).items()))
    all_edge_deg_2_or_3 = all(d in (2, 3) for d in periodic_edge_deg.values())

    # Step 6: Pure-Rational Ceiling Witness Upper Bound (4 * r_t^2 >= ||(p1-p0) x (p2-p0)||^2)
    sum_r = Fraction(0, 1)
    min_tri_area2 = None
    area_witnesses_num: list[int] = []
    WITNESS_DIGITS = 15
    for fid, pts in unshared_tris_cart:
        c = vcross(vsub(pts[1], pts[0]), vsub(pts[2], pts[0]))
        Q_t = vdot(c, c)
        assert Q_t > 0, f"Degenerate zero-area triangle {fid}!"
        if min_tri_area2 is None or Q_t < min_tri_area2:
            min_tri_area2 = Q_t
        r_t = rational_ceil_sqrt_half(Q_t, digits=WITNESS_DIGITS)
        sum_r += r_t
        area_witnesses_num.append(r_t.numerator * (10**WITNESS_DIGITS // r_t.denominator))

    S_PL_rational_ub = (Fraction(2, n_cells)) * sum_r

    # Optional self-contained exact-rational certificate witness bundle (.json.gz) for independent verification!
    cert_bundle_path_str = None
    if export_cert_gz is not None:
        import gzip
        export_cert_gz.parent.mkdir(parents=True, exist_ok=True)
        def f2s(x: Fraction) -> str:
            return f"{x.numerator}/{x.denominator}"
        bundle = {
            "format": "project_kelvin_exact_rational_pl_cert_v1",
            "n_cells": n_cells,
            "P_Q": [[f2s(P_Q[r][c]) for c in range(3)] for r in range(3)],
            "u_verts_Q": {str(vid): [f2s(u_verts[vid][k]) for k in range(3)] for vid in sorted(u_verts.keys())},
            "cell_tris_unwrapped": {
                str(bid): [
                    [fid, sgn, [[v, list(sh)] for v, sh in t_vs]]
                    for fid, sgn, t_vs in cell_tris_unwrapped[bid]
                ]
                for bid in bids_sorted
            },
            "unshared_fids": [fid for fid, _ in unshared_tris_cart],
            "witness_scale": 10**WITNESS_DIGITS,
            "area_witnesses_num": area_witnesses_num,
            "S_PL_upper_bound_rational": f2s(S_PL_rational_ub),
        }
        with gzip.open(export_cert_gz, "wt", encoding="utf-8") as gz:
            json.dump(bundle, gz, separators=(",", ":"))
        cert_bundle_path_str = str(export_cert_gz.relative_to(ROOT)) if export_cert_gz.is_relative_to(ROOT) else str(export_cert_gz)

    # Optional mpmath.iv 50-digit interval cross-check
    iv_check = None
    if mpmath_check:
        try:
            import mpmath
            mpmath.mp.dps = 50
            mpmath.iv.dps = 50
            iv_sum = mpmath.iv.mpf(0)
            for fid, pts in unshared_tris_cart:
                c = vcross(vsub(pts[1], pts[0]), vsub(pts[2], pts[0]))
                Q_t = vdot(c, c)
                q_iv = mpmath.iv.mpf(Q_t.numerator) / mpmath.iv.mpf(Q_t.denominator)
                iv_sum += mpmath.iv.sqrt(q_iv) / 2
            s_iv = iv_sum * mpmath.iv.mpf(2) / mpmath.iv.mpf(n_cells)
            # In mpmath.iv, s_iv.a and s_iv.b are singleton ivmpf bounds; extract exact decimal strings via mpf!
            lo_str = mpmath.nstr(mpmath.mpf(s_iv.a.a), 18) if hasattr(s_iv.a, "a") else mpmath.nstr(s_iv.a, 18)
            hi_str = mpmath.nstr(mpmath.mpf(s_iv.b.b), 18) if hasattr(s_iv.b, "b") else mpmath.nstr(s_iv.b, 18)
            lo_str = lo_str.strip("[]").split(",")[0].strip()
            hi_str = hi_str.strip("[]").split(",")[-1].strip()
            iv_check = {
                "S_PL_iv_lo": lo_str,
                "S_PL_iv_hi": hi_str,
                "rational_ub_ge_iv_hi": S_PL_rational_ub >= Fraction(hi_str),
                "rational_ub_minus_iv_hi": float(S_PL_rational_ub - Fraction(hi_str)),
            }
        except Exception as exc:
            iv_check = {"error": str(exc)}

    t_end = time.time()
    all_passed = (
        det3_mat(P_Q) == Fraction(n_cells, 1)
        and all(v == Fraction(1, 1) for v in exact_vols.values())
        and exact_intersections == 0
        and all_edge_deg_2_or_3
    )

    # V4A C6: Extract exact combinatorial cell inventory (F; f4, f5, f6) directly from the certified unwrapped cells!
    # Map each unshared triangle fid -> its exact two (body, global_shift_of_tri) occurrences
    fid_occ_shift: dict[int, list[tuple[int, tuple[int, int, int]]]] = defaultdict(list)
    for bid in bids_sorted:
        for fid, sgn, t_vs in cell_tris_unwrapped[bid]:
            # Normalize shift by vertex 0 of canonical face loop!
            v0_canon, s0_canon = face_vertex_loop(fid)[0]
            # Find v0_canon in t_vs
            sh0 = next(sh for v, sh in t_vs if v == v0_canon)
            fid_occ_shift[fid].append((bid, (sh0[0] - s0_canon[0], sh0[1] - s0_canon[1], sh0[2] - s0_canon[2])))

    cert_cell_types = []
    for bid in bids_sorted:
        # Group triangles of cell bid by exact foam-face label = (neighbor_bid, rel_lattice_shift)
        tri_face_lbl: dict[int, tuple[int, tuple[int, int, int]]] = {}
        edge_to_tris: dict[tuple[tuple[int, tuple[int,int,int]], tuple[int, tuple[int,int,int]]], list[int]] = defaultdict(list)
        for ti, (fid, sgn, t_vs) in enumerate(cell_tris_unwrapped[bid]):
            occs = fid_occ_shift[fid]
            # Pick the OTHER occurrence (handles self-touching cells via shift difference!)
            v0_canon, s0_canon = face_vertex_loop(fid)[0]
            sh0 = next(sh for v, sh in t_vs if v == v0_canon)
            my_sh = (sh0[0] - s0_canon[0], sh0[1] - s0_canon[1], sh0[2] - s0_canon[2])
            if occs[0] == (bid, my_sh):
                nb_bid, nb_sh = occs[1]
            else:
                nb_bid, nb_sh = occs[0]
            rel_sh = (my_sh[0] - nb_sh[0], my_sh[1] - nb_sh[1], my_sh[2] - nb_sh[2])
            tri_face_lbl[ti] = (nb_bid, rel_sh)
            for k in range(3):
                va, vb = t_vs[k], t_vs[(k + 1) % 3]
                ek = (va, vb) if va < vb else (vb, va)
                edge_to_tris[ek].append(ti)
        # For each distinct foam face label, count distinct adjacent foam-face labels (= polygon gonality!)
        face_nbrs: dict[tuple[int, tuple[int, int, int]], set] = defaultdict(set)
        for ek, tlist in edge_to_tris.items():
            if len(tlist) == 2:
                l1, l2 = tri_face_lbl[tlist[0]], tri_face_lbl[tlist[1]]
                if l1 != l2:
                    face_nbrs[l1].add(l2)
                    face_nbrs[l2].add(l1)
        gons = Counter(len(s) for s in face_nbrs.values())
        z_tot = len(face_nbrs)
        cert_cell_types.append(f"Z{z_tot}({gons[3]},{gons[4]},{gons[5]},{gons[6]},{sum(v for k, v in gons.items() if k >= 7)})")
    certified_cell_inventory = dict(sorted(Counter(cert_cell_types).items()))

    return {
        "dmp_file": str(dmp_path.relative_to(ROOT)) if dmp_path.is_relative_to(ROOT) else str(dmp_path),
        "cert_bundle_gz": cert_bundle_path_str,
        "n_cells": n_cells,
        "n_unshared_triangles": len(unshared_tris_cart),
        "quant_den": quant_den,
        "certified_cell_inventory": certified_cell_inventory,
        "exact_rational_certificate_PASS": all_passed,
        "S10_A_certified_shift_box": {
            "global_unshared_shift_ranges": [[r.start, r.stop - 1] for r in global_s_ranges],
            "total_certified_global_shifts": len(all_certified_shifts),
            "cell_max_shift_radius": max_shift_radius,
            "exhaustive_over_all_Z3": True,
        },
        "S10_B_space_partition_proof": {
            "det_P_Q_exact": f"{det3_mat(P_Q).numerator}/{det3_mat(P_Q).denominator}",
            "all_verts_distinct_mod_Z3": all_verts_distinct_mod_Z3,
            "all_cells_single_connected_component_bfs": True,
            "all_cells_closed_chi_eq_2": True,
            "all_faces_exact_opposite_2_incidence": True,
            "periodic_edge_deg_hist": periodic_edge_deg_hist,
            "all_periodic_edges_deg_2_or_3": all_edge_deg_2_or_3,
            "all_cells_exact_unit_volume_1": all(v == Fraction(1, 1) for v in exact_vols.values()),
            "init_max_vol_err_before_exact_projection": max_init_vol_err,
            "max_projection_vertex_shift": max((x["cart_shift_norm"] for x in shifts_applied), default=0.0),
            "exact_rational_pairs_tested": exact_pairs_tested,
            "exact_improper_intersections": exact_intersections,
            "intersection_witnesses": intersection_witnesses,
            "covering_multiplicity_w_eq_1_ae_proved": all_passed,
        },
        "S10_L1_pure_rational_upper_bound": {
            "S_PL_upper_bound_exact_float15": f"{float(S_PL_rational_ub):.15f}",
            "S_PL_upper_bound_rational": f"{S_PL_rational_ub.numerator}/{S_PL_rational_ub.denominator}",
            "min_triangle_area": math.sqrt(float(min_tri_area2)) / 2.0,
            "mpmath_iv_50dps_crosscheck": iv_check,
        },
        "tree_volume_projections": shifts_applied,
        "timing_sec": {
            "unwrap_and_topo": round(t_unwrap - t0, 2),
            "exact_vol_proj": round(t_vol - t_unwrap, 2),
            "exact_Z3_non_intersection": round(t_isect - t_vol, 2),
            "rational_area_witness": round(t_end - t_isect, 2),
            "total": round(t_end - t0, 2),
        },
    }


def main():
    if len(sys.argv) < 2:
        print("Usage: certify_rational_pl_foam.py <dmp_path> [out_json] [cert_gz]")
        sys.exit(1)
    dmp_p = Path(sys.argv[1]).resolve()
    cert_gz = Path(sys.argv[3]).resolve() if len(sys.argv) >= 4 else None
    res = certify_dmp_exact_rational(dmp_p, export_cert_gz=cert_gz)
    print(json.dumps(res, indent=2))
    if len(sys.argv) >= 3:
        Path(sys.argv[2]).write_text(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
