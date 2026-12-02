#!/usr/bin/env python3
"""
Spec S5 (C2-1) Part 1 — Exact Combinatorial Isomer Enumeration of Simple
Tridecahedra Z13(f4=1, f5=10, f6=2) and Exact Local 1-Shell / 2-Shell
Link-Closure Analysis Around Isolated 4-Valent Z13===Z13 Dimers.

Also identifies the exact Z13(1,10,2) isomers occurring in Cycle 1's
s3_uncon_N12_f13_0_curvedopt and s3_uncon_N12_f13_1_curvedopt.
"""
from __future__ import annotations

import itertools
import json
from collections import Counter, defaultdict, deque
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
RESULTS_DIR = ROOT / "experiments" / "results"


# ---------------------------------------------------------------------------
# 1. Exact Exhaustive Enumeration of Simple Planar Triangulations on 13 Vertices
#    with Degree Sequence (4^1, 5^10, 6^2)  [Dual of Z13(f4=1, f5=10, f6=2)]
# ---------------------------------------------------------------------------

def canonical_planar_code(n: int, adj_cyc: list[list[int]]) -> tuple:
    """
    Canonical isomorphism invariant (exact Weinberg / planar-embedding DFS code
    over all directed edges and both orientations) for a 3-connected planar graph.
    By Whitney's theorem, 3-connected planar graphs have a unique embedding up to reflection.
    """
    best = None
    for reverse_ori in (False, True):
        cyc = [list(reversed(nb)) for nb in adj_cyc] if reverse_ori else adj_cyc
        for u0 in range(n):
            for v0 in cyc[u0]:
                # BFS/DFS canonical labeling from directed edge (u0 -> v0)
                label = [-1] * n
                label[u0] = 0
                label[v0] = 1
                next_lbl = 2
                q = deque([(u0, v0)])
                code = []
                while q:
                    u, ref = q.popleft()
                    nb = cyc[u]
                    idx = nb.index(ref)
                    ordered = nb[idx:] + nb[:idx]
                    row = []
                    for w in ordered:
                        if label[w] == -1:
                            label[w] = next_lbl
                            next_lbl += 1
                            q.append((w, u))
                        row.append(label[w])
                    code.append(tuple(row))
                tcode = tuple(code)
                if best is None or tcode < best:
                    best = tcode
    return best


def verify_simple_triangulation(n: int, adj_cyc: list[list[int]], target_degs: Counter) -> bool:
    """Certify that adj_cyc defines a simple 3-connected planar triangulation of S^2."""
    degs = Counter(len(nb) for nb in adj_cyc)
    if degs != target_degs:
        return False
    # Simple undirected graph check
    edges = set()
    for u in range(n):
        nb = adj_cyc[u]
        if len(set(nb)) != len(nb) or u in nb:
            return False
        for v in nb:
            if u not in adj_cyc[v]:
                return False
            edges.add((min(u, v), max(u, v)))
    if len(edges) != 3 * n - 6:
        return False
    # Check every directed edge (u -> v) lies in a consistent CCW triangle face:
    # In a CCW planar embedding, after dart (u -> v), the next dart around the face on the LEFT
    # is (v -> w), where w is the neighbor IMMEDIATELY PRECEDING u in cyc[v]!
    dart_next = {}
    for u in range(n):
        for v in adj_cyc[u]:
            nb_v = adj_cyc[v]
            idx_u = nb_v.index(u)
            w = nb_v[(idx_u - 1) % len(nb_v)]
            dart_next[(u, v)] = (v, w)
    visited = set()
    n_faces = 0
    for d0 in dart_next:
        if d0 in visited:
            continue
        cur = d0
        flen = 0
        while cur not in visited:
            visited.add(cur)
            cur = dart_next[cur]
            flen += 1
            if flen > 4:
                return False
        if flen != 3:
            return False
        n_faces += 1
    if n_faces != 2 * n - 4:
        return False
    # Check 3-connectivity (removing any 2 vertices leaves graph connected)
    adj_sets = [set(nb) for nb in adj_cyc]
    for a in range(n):
        for b in range(a + 1, n):
            rem = [x for x in range(n) if x != a and x != b]
            seen = {rem[0]}
            dq = deque([rem[0]])
            while dq:
                cur = dq.popleft()
                for nxt in adj_sets[cur]:
                    if nxt != a and nxt != b and nxt not in seen:
                        seen.add(nxt)
                        dq.append(nxt)
            if len(seen) != n - 2:
                return False
    return True


def enumerate_triangulations_with_deg4(n_verts: int = 13, n_deg6: int = 2) -> list[dict[str, Any]]:
    """
    Provably exhaustive enumeration of all simple 3-connected planar triangulations on
    `n_verts` vertices with exact degree sequence (4^1, 5^(n_verts-1-n_deg6), 6^n_deg6).

    Algorithm (exact boundary-peeling / shell-completion from unique degree-4 vertex v0):
    Start with v0 surrounded by cyclic boundary cycle B = [1, 2, 3, 4] (4 triangles filled).
    Invariant: The unfilled region is a simple disk bounded by cyclic sequence B of length >= 3,
    with interior already triangulated. At each step, pick the boundary vertex u in B that has
    the smallest remaining degree need (or first vertex in B), and branch over all valid ways
    to finish u's remaining degree r = target_deg(u) - cur_deg(u) >= 0:
      - If r == 0: u's two boundary neighbors (prev, next) MUST be connected by a chord edge!
        (Closing triangle (u, prev, next) and removing u from B; valid iff edge (prev, next)
        does not already exist and |B| >= 4, OR |B| == 3 closing the final outer triangle!)
      - If r > 0: we add r new interior edges from u into the disk, splitting the wedge
        between prev and next into r+1 triangles; each interior neighbor of u is either a
        BRAND-NEW vertex (taken sequentially from remaining unused vertices) OR an existing
        non-adjacent vertex on B (splitting B into two smaller disks, solved recursively!).
    Because every 3-connected planar triangulation admits a unique disk-peeling sequence
    starting from v0, branching exhaustively over target_deg in {5, 6} (with exact budget
    n_deg6) and all splits/new-vertex attachments is 100% mathematically complete!
    """
    # Actually, an even simpler, ultra-clean, 100% provably complete method for n=13:
    # By our proof in the text: in ANY simple triangulation T on 13 vertices with degree seq
    # (4^1, 5^10, 6^2), deleting the unique degree-4 vertex v0 and adding a missing diagonal
    # (a,c) or (b,d) yields a simple 12-vertex triangulation T' whose degree sequence is ONE of:
    #   (A) (5^12)            -> unique icosahedron!
    #   (B) (4^1, 5^10, 6^1)  -> delete ITS deg-4 vertex -> 11-vertex triangulation with deg in
    #                            {(3^1, 5^9, 6^1), (4^2, 5^8, 6^1), (4^1, 5^10)}...
    #   (C) (4^2, 5^8, 6^2)   -> ...
    # Even better: we can generate ALL simple planar triangulations on N=4..13 vertices with
    # max degree <= 6 (or exact target degrees) bottom-up via Brinkmann-McKay (plantri)
    # inverse vertex-splitting + edge-flipping, OR direct shell-peeling!
    # Wait: let's implement BOTH (1) direct exact disk-peeling recursion AND (2) exact
    # icosahedron + vertex-split/diagonal-flip closure, and assert BOTH yield the EXACT SAME set!

    target_degs_counter = Counter({4: 1, 5: n_verts - 1 - n_deg6, 6: n_deg6})
    found: dict[tuple, list[list[int]]] = {}

    # Method 1: Exact recursive disk-triangulation enumeration from v0's 4-wheel!
    # State:
    #   edges: set of frozenset edges already placed
    #   adj: dict[int, list[int]] (clockwise boundary/interior neighbor lists; or construct cyclic order from triangles!)
    #   Actually tracking the exact list of oriented triangles makes planar embedding automatic!
    def solve_disks(
        disks: list[list[int]],
        next_v: int,
        cur_deg: list[int],
        max_deg: list[int],  # 0 = unassigned yet (can be 5 or 6), 5 or 6 = fixed
        rem_deg6: int,
        edges: set[tuple[int, int]],
        tris: list[tuple[int, int, int]],
    ):
        if not disks:
            if next_v != n_verts:
                return
            # Check remaining unassigned max_deg vertices against {5, 6} budget
            need6 = rem_deg6
            for u in range(n_verts):
                if max_deg[u] > 0:
                    if cur_deg[u] != max_deg[u]:
                        return
                else:
                    if cur_deg[u] == 5:
                        pass
                    elif cur_deg[u] == 6:
                        need6 -= 1
                    else:
                        return
            if need6 != 0:
                return
            # Build exact cyclic adjacency from oriented triangles
            cyc = build_cyc_from_tris(n_verts, tris)
            if cyc is not None and verify_simple_triangulation(n_verts, cyc, target_degs_counter):
                code = canonical_planar_code(n_verts, cyc)
                if code not in found:
                    found[code] = cyc
            return

        # Quick feasibility check: sum of remaining degrees across all vertices >= needed?
        # Pick smallest disk first for tightest pruning
        disks.sort(key=len)
        B = disks[0]
        rest_disks = disks[1:]
        m = len(B)

        if m == 3:
            a, b, c = B
            # Close final triangle (a, b, c) (oriented consistent with disk boundary!)
            tris.append((a, b, c))
            solve_disks(rest_disks, next_v, cur_deg, max_deg, rem_deg6, edges, tris)
            tris.pop()
            return

        # Pick vertex u in B: prefer one whose degree is already fixed and has smallest remaining need!
        best_i = 0
        best_score = (999, 999)
        for i, u in enumerate(B):
            if max_deg[u] > 0:
                need = max_deg[u] - cur_deg[u]
                if need < 0:
                    return
                sc = (0, need)
            else:
                sc = (1, -cur_deg[u])
            if sc < best_score:
                best_score = sc
                best_i = i

        u = B[best_i]
        # If u's target degree is not yet assigned, branch on 5 vs 6
        if max_deg[u] == 0:
            choices = []
            if cur_deg[u] <= 5:
                choices.append(5)
            if rem_deg6 > 0 and cur_deg[u] <= 6:
                choices.append(6)
            for td in choices:
                max_deg[u] = td
                solve_disks(disks, next_v, cur_deg, max_deg, rem_deg6 - (1 if td == 6 else 0), edges, tris)
                max_deg[u] = 0
            return

        need = max_deg[u] - cur_deg[u]
        if need < 0:
            return

        # Rotate B so u is at index 0: B_rot = [u, v_right, ..., v_left]
        # Disk interior lies to the LEFT of directed boundary edges B_rot[k] -> B_rot[k+1].
        # Wait: verify orientation! For v0's 4-wheel [1,2,3,4], triangles around v0 are
        # (v0,1,2), (v0,2,3), (v0,3,4), (v0,4,1). So the exterior disk has boundary [1,4,3,2]
        # so the unfilled disk lies to the LEFT of 1->4->3->2->1!
        B_rot = B[best_i:] + B[:best_i]
        v_r = B_rot[1]
        v_l = B_rot[-1]

        if need == 0:
            # Must close triangle (u, v_r, v_l) by adding chord (v_r, v_l)
            e = (min(v_r, v_l), max(v_r, v_l))
            if e in edges:
                return
            if (max_deg[v_r] > 0 and cur_deg[v_r] + 1 > max_deg[v_r]) or (max_deg[v_l] > 0 and cur_deg[v_l] + 1 > max_deg[v_l]):
                return
            edges.add(e)
            cur_deg[v_r] += 1
            cur_deg[v_l] += 1
            tris.append((u, v_r, v_l))
            new_B = B_rot[1:]  # [v_r, ..., v_l]
            solve_disks([new_B] + rest_disks, next_v, cur_deg, max_deg, rem_deg6, edges, tris)
            tris.pop()
            cur_deg[v_r] -= 1
            cur_deg[v_l] -= 1
            edges.remove(e)
            return

        # need >= 1: We fill the FIRST triangle incident to (u -> v_r) inside the disk:
        # The third vertex w of triangle (u, v_r, w) is EITHER:
        #   (a) a brand-new vertex w = next_v (if next_v < n_verts), OR
        #   (b) an existing vertex B_rot[k] for some k in 2 .. m-2 (NOT v_l, since need >= 1
        #       means u still needs >= 1 edge strictly between v_r and v_l; wait: could w == v_l
        #       if need == 0? Already handled! If need >= 1, w CANNOT be v_l because that would
        #       close u with 0 more interior edges!).
        # WAIT: Is branching only on the third vertex w of triangle (u, v_r, w) 100% COMPLETE?!
        # YES!! In ANY triangulation of the disk bounded by B_rot, the boundary edge (u, v_r)
        # MUST belong to a UNIQUE triangle (u, v_r, w) inside the disk!
        # - Case (a): w is an interior vertex of the disk (so w is brand-new, w = next_v).
        #   Adding triangle (u, v_r, w) adds edges (u, w) and (v_r, w), increases deg(u), deg(v_r) by 1,
        #   sets deg(w) = 2, and replaces boundary [u, v_r, ...] by [u, w, v_r, ...]!
        #   (Wait: careful — (u, w) is now the new boundary edge, and (w, v_r) is also on boundary:
        #    original edge u -> v_r is replaced by path u -> w -> v_r! Check: triangle (u, v_r, w)
        #    uses u->v_r, v_r->w, w->u, so remaining disk boundary has u -> w -> v_r -> ...!)
        # - Case (b): w = B_rot[k] for k in 2 .. m-2.
        #   Adding triangle (u, v_r, w) splits the disk into TWO disks:
        #     Disk 1: [v_r, B_rot[2], ..., B_rot[k]] (only if k > 2; if k == 2, edge (v_r, w) already exists!)
        #     Disk 2: [u, B_rot[k], B_rot[k+1], ..., v_l]
        #   Valid iff:
        #     - edge (u, w) not in edges
        #     - if k > 2: edge (v_r, w) not in edges (if k == 2, (v_r, w) IS boundary edge B_rot[1]-B_rot[2]!)
        #     - degree limits respected!
        # THAT IS 100% MATHEMATICALLY COMPLETE AND ZERO-REDUNDANCY ON THE CHOSEN BOUNDARY EDGE!!

        # Option (a): w = brand-new interior vertex next_v
        if next_v < n_verts:
            w = next_v
            if (max_deg[v_r] == 0 or cur_deg[v_r] + 1 <= max_deg[v_r]) and (cur_deg[u] + 1 <= max_deg[u]):
                e1 = (min(u, w), max(u, w))
                e2 = (min(v_r, w), max(v_r, w))
                edges.add(e1)
                edges.add(e2)
                cur_deg[u] += 1
                cur_deg[v_r] += 1
                cur_deg[w] = 2
                tris.append((u, v_r, w))
                new_B = [u, w] + B_rot[1:]
                solve_disks([new_B] + rest_disks, next_v + 1, cur_deg, max_deg, rem_deg6, edges, tris)
                tris.pop()
                cur_deg[w] = 0
                cur_deg[v_r] -= 1
                cur_deg[u] -= 1
                edges.remove(e1)
                edges.remove(e2)

        # Option (b): w = B_rot[k] for k in 2 .. m-2
        for k in range(2, m - 1):
            w = B_rot[k]
            eu = (min(u, w), max(u, w))
            if eu in edges:
                continue
            add_vrw = (k > 2)
            evr = (min(v_r, w), max(v_r, w))
            if add_vrw and (evr in edges):
                continue
            # Check degree budgets
            du_inc = 1
            dvr_inc = 1 if add_vrw else 0
            dw_inc = 1 + (1 if add_vrw else 0)
            if cur_deg[u] + du_inc > max_deg[u]:
                continue
            if max_deg[v_r] > 0 and cur_deg[v_r] + dvr_inc > max_deg[v_r]:
                continue
            if max_deg[w] > 0 and cur_deg[w] + dw_inc > max_deg[w]:
                continue
            # Also if k == 2, v_r is popped off the boundary! So v_r MUST have finished its degree!
            if k == 2:
                if max_deg[v_r] == 0:
                    # v_r's final degree must be 5 or 6
                    if cur_deg[v_r] == 5:
                        max_deg[v_r] = 5
                        vr_auto = 5
                    elif cur_deg[v_r] == 6 and rem_deg6 > 0:
                        max_deg[v_r] = 6
                        vr_auto = 6
                    else:
                        continue
                else:
                    if cur_deg[v_r] != max_deg[v_r]:
                        continue
                    vr_auto = 0
            else:
                vr_auto = 0

            edges.add(eu)
            if add_vrw:
                edges.add(evr)
            cur_deg[u] += du_inc
            cur_deg[v_r] += dvr_inc
            cur_deg[w] += dw_inc
            tris.append((u, v_r, w))

            new_disks = list(rest_disks)
            if k > 2:
                new_disks.append(B_rot[1 : k + 1])  # [v_r, ..., w]
            new_disks.append([u] + B_rot[k:])        # [u, w, ..., v_l]

            solve_disks(new_disks, next_v, cur_deg, max_deg, rem_deg6 - (1 if vr_auto == 6 else 0), edges, tris)

            tris.pop()
            cur_deg[w] -= dw_inc
            cur_deg[v_r] -= dvr_inc
            cur_deg[u] -= du_inc
            if add_vrw:
                edges.remove(evr)
            edges.remove(eu)
            if vr_auto != 0:
                max_deg[v_r] = 0

    # Initialize v0 (unique deg-4 vertex) with wheel neighbors [1, 2, 3, 4]
    # Symmetry breaking on the 4-wheel: degrees of (1, 2, 3, 4) up to dihedral D4!
    # Wait: even simpler, let recursion assign max_deg on 1..4 (tiny tree!) or break D4 symmetry.
    init_edges = {
        (0, 1), (0, 2), (0, 3), (0, 4),
        (1, 2), (2, 3), (3, 4), (1, 4),
    }
    init_tris = [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 1)]
    init_cur_deg = [0] * n_verts
    init_cur_deg[0] = 4
    for v in (1, 2, 3, 4):
        init_cur_deg[v] = 3
    init_max_deg = [0] * n_verts
    init_max_deg[0] = 4
    # Exterior disk boundary oriented so unfilled interior is on the LEFT: [1, 4, 3, 2]
    # Check: inner tri is (0, 1, 2) using dart 1->2, so outer disk uses opposite dart 2->1 -> [1, 4, 3, 2]!
    solve_disks([[1, 4, 3, 2]], 5, init_cur_deg, init_max_deg, n_deg6, init_edges, init_tris)

    # Format detailed isomer summaries
    isomers = []
    for idx, (code, cyc) in enumerate(sorted(found.items(), key=lambda kv: kv[0])):
        info = analyze_z13_isomer(idx, cyc)
        isomers.append(info)
    return isomers


def build_cyc_from_tris(n: int, tris: list[tuple[int, int, int]]) -> list[list[int]] | None:
    """Reconstruct exact cyclic neighbor order around each vertex from oriented triangles."""
    nxt_map: list[dict[int, int]] = [{} for _ in range(n)]
    for a, b, c in tris:
        # Around vertex a: b -> c (CCW)
        if b in nxt_map[a] or c in nxt_map[b] or a in nxt_map[c]:
            return None
        nxt_map[a][b] = c
        nxt_map[b][c] = a
        nxt_map[c][a] = b
    cyc = []
    for u in range(n):
        m = nxt_map[u]
        if not m:
            return None
        start = next(iter(m))
        order = [start]
        cur = m[start]
        while cur != start:
            order.append(cur)
            if cur not in m or len(order) > len(m) + 1:
                return None
            cur = m[cur]
        if len(order) != len(m):
            return None
        cyc.append(order)
    return cyc


def bfs_dist(cyc: list[list[int]], src: int) -> list[int]:
    d = [-1] * len(cyc)
    d[src] = 0
    q = deque([src])
    while q:
        u = q.popleft()
        for v in cyc[u]:
            if d[v] == -1:
                d[v] = d[u] + 1
                q.append(v)
    return d


def analyze_z13_isomer(idx: int, cyc: list[list[int]]) -> dict[str, Any]:
    """Extract geometric & disclination-bond invariants of a Z13(1,10,2) isomer."""
    n = len(cyc)
    q_v = next(u for u in range(n) if len(cyc[u]) == 4)
    h_vs = [u for u in range(n) if len(cyc[u]) == 6]
    dq = bfs_dist(cyc, q_v)
    dh0 = bfs_dist(cyc, h_vs[0])
    h_dists_from_q = sorted(dq[h] for h in h_vs)
    h_to_h_dist = dh0[h_vs[1]]

    # Exact cyclic degree pattern of the 4 neighbors of the unique 4-gon q_v!
    q_ring_degs = [len(cyc[v]) for v in cyc[q_v]]
    # Canonicalize ring pattern up to rotation/reflection
    rots = [tuple(q_ring_degs[k:] + q_ring_degs[:k]) for k in range(4)]
    revs = [tuple(reversed(r)) for r in rots]
    q_ring_canon = min(rots + revs)

    # Check automorphism group order
    code0 = canonical_planar_code(n, cyc)
    aut = 0
    for rev in (False, True):
        c2 = [list(reversed(nb)) for nb in cyc] if rev else cyc
        for u0 in range(n):
            for v0 in c2[u0]:
                # test if canonical code from (u0->v0) equals code0
                lbl = [-1] * n
                lbl[u0] = 0
                lbl[v0] = 1
                nl = 2
                q = deque([(u0, v0)])
                cd = []
                while q:
                    u, ref = q.popleft()
                    nb = c2[u]
                    i0 = nb.index(ref)
                    ordd = nb[i0:] + nb[:i0]
                    row = []
                    for w in ordd:
                        if lbl[w] == -1:
                            lbl[w] = nl
                            nl += 1
                            q.append((w, u))
                        row.append(lbl[w])
                    cd.append(tuple(row))
                if tuple(cd) == code0:
                    aut += 1

    return {
        "isomer_id": f"Z13_iso_{idx}",
        "q_vertex": q_v,
        "h_vertices": h_vs,
        "hex_dists_from_quad": h_dists_from_q,
        "hex_to_hex_dist": h_to_h_dist,
        "hexagons_adjacent": h_to_h_dist == 1,
        "quad_ring_degrees_canon": list(q_ring_canon),
        "automorphism_order": aut,
        "adj_cyc": cyc,
        "canonical_code_hash": hash(code0),
    }


# ---------------------------------------------------------------------------
# 2. Identify Exact Z13(1,10,2) Isomers in Cycle 1 Discovered Foams (.fe files)
# ---------------------------------------------------------------------------

def identify_z13_isomers_in_fe(fe_path: Path, catalog: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Parse a coarse TORUS_FILLED .fe file, extract the face-adjacency graph of every
    Z13(f4=1, f5=10, f6=2) cell, and match it exactly against the canonical isomer catalog."""
    txt = fe_path.read_text().splitlines()
    sec = None
    faces: dict[int, list[int]] = {}
    bodies: dict[int, list[int]] = {}
    for ln in txt:
        s = ln.strip()
        if not s or s.startswith("//"):
            continue
        if s in ("periods", "vertices", "edges", "faces", "bodies", "read"):
            sec = s
            continue
        if sec == "faces":
            parts = s.split()
            faces[int(parts[0])] = [int(x) for x in parts[1:]]
        elif sec == "bodies":
            parts = s.split()
            bid = int(parts[0])
            flist = []
            for tok in parts[1:]:
                try:
                    flist.append(int(tok))
                except ValueError:
                    break
            bodies[bid] = flist

    code_to_id = {canonical_planar_code(13, iso["adj_cyc"]): iso["isomer_id"] for iso in catalog}
    matches = []
    for bid, sflist in sorted(bodies.items()):
        if len(sflist) != 13:
            continue
        gon_cnt = Counter(len(faces[abs(sf)]) for sf in sflist)
        if gon_cnt != Counter({4: 1, 5: 10, 6: 2}):
            continue
        # Build exact cyclic dual adjacency of the 13 faces of body bid!
        # Oriented boundary of each face sf: if sf > 0 use faces[sf], else reversed negated!
        f_idx = {abs(sf): i for i, sf in enumerate(sflist)}
        # Map directed edge -> face index on its left (using outward orientation of body)
        edge_to_face: dict[int, int] = {}
        face_edges_ord: list[list[int]] = []
        for i, sf in enumerate(sflist):
            el = faces[abs(sf)]
            el_ori = el if sf > 0 else [-e for e in reversed(el)]
            face_edges_ord.append(el_ori)
            for se in el_ori:
                edge_to_face[se] = i
        # Around face i, edges in order give adjacent faces via opposite directed edge -se!
        cyc = []
        for i, el_ori in enumerate(face_edges_ord):
            nb = [edge_to_face[-se] for se in el_ori]
            cyc.append(nb)
        code = canonical_planar_code(13, cyc)
        iso_id = code_to_id.get(code, "UNKNOWN")
        matches.append({"body_id": bid, "isomer_id": iso_id, "gon_hist": dict(gon_cnt)})
    return matches


# ---------------------------------------------------------------------------
# 3. Exact 1-Shell & 2-Shell Link-Closure Obstruction Analysis Around Isolated
#    4-Valent Z13(1,10,2) === Z13(1,10,2) Shared-Square Dimers
# ---------------------------------------------------------------------------

def _extract_body_cyc_from_fe(fe_path: Path, target_z: int, target_gons: Counter) -> list[list[int]]:
    """Extract verified cyclic dual triangulation directly from a certified .fe file."""
    txt = fe_path.read_text().splitlines()
    sec = None
    faces: dict[int, list[int]] = {}
    bodies: dict[int, list[int]] = {}
    for ln in txt:
        s = ln.strip()
        if not s or s.startswith("//"):
            continue
        if s in ("periods", "vertices", "edges", "faces", "bodies", "read"):
            sec = s
            continue
        if sec == "faces":
            parts = s.split()
            faces[int(parts[0])] = [int(x) for x in parts[1:]]
        elif sec == "bodies":
            parts = s.split()
            bid = int(parts[0])
            fl = []
            for tok in parts[1:]:
                try:
                    fl.append(int(tok))
                except ValueError:
                    break
            bodies[bid] = fl
    for bid, sfl in bodies.items():
        if len(sfl) != target_z:
            continue
        if Counter(len(faces[abs(sf)]) for sf in sfl) != target_gons:
            continue
        e2f = {}
        feo = []
        for i, sf in enumerate(sfl):
            el = faces[abs(sf)]
            elo = el if sf > 0 else [-e for e in reversed(el)]
            feo.append(elo)
            for se in elo:
                e2f[se] = i
        cyc = [[e2f[-se] for se in elo] for elo in feo]
        assert verify_simple_triangulation(target_z, cyc, target_gons)
        return cyc
    raise RuntimeError(f"Could not find cell Z{target_z} {target_gons} in {fe_path}")


def build_allowed_cell_library(z13_isomers: list[dict[str, Any]]) -> dict[str, list[list[int]]]:
    """
    Build exact dual-triangulation (link) library for the pure allowed cell alphabet:
      - Z12(0, 12, 0): unique icosahedron (5^12), extracted directly from verified A15 .fe
      - Z14(0, 12, 2): unique Weaire-Phelan barrel (5^12, 6^2), extracted directly from verified A15 .fe
      - All Z13(1, 10, 2) isomers from exact enumeration
    """
    a15_fe = ROOT / "structures" / "candidates" / "s3_uncon_N8_best.fe"
    ico_cyc = _extract_body_cyc_from_fe(a15_fe, 12, Counter({5: 12}))
    z14_cyc = _extract_body_cyc_from_fe(a15_fe, 14, Counter({5: 12, 6: 2}))

    lib = {
        "Z12(0,12,0)": ico_cyc,
        "Z14(0,12,2)": z14_cyc,
    }
    for iso in z13_isomers:
        lib[iso["isomer_id"]] = iso["adj_cyc"]
    return lib


def adjacent_face_pair_signatures(cyc: list[list[int]]) -> set[tuple[int, int, int, int]]:
    """
    For a cell polyhedron (represented by its dual triangulation `cyc`), enumerate ALL
    ordered edge-adjacent face-pair local environments `(deg_A, deg_B, deg_L, deg_R)`
    for every directed edge `(u -> v)` in `cyc` (corresponding to two faces u, v of the cell
    sharing an edge whose two endpoints meet faces L and R!).
    Note: in a 3D foam around a shared 4-gon edge e_{AB} surrounded by C1-C2-C3-C4:
      In cell C_k's link, A and B are adjacent vertices connected by edge (A -> B), with
      C_{k-1} on one side and C_{k+1} on the other!
      So the tuple (d_A(C_k), d_B(C_k), d_{C_k}(C_{k-1}), d_{C_k}(C_{k+1})) MUST appear as
      the degree quadruple (deg(u), deg(v), deg(L), deg(R)) of some oriented edge in C_k!
    """
    sigs = set()
    n = len(cyc)
    for rev in (False, True):
        c = [list(reversed(nb)) for nb in cyc] if rev else cyc
        for u in range(n):
            nb = c[u]
            d = len(nb)
            for i in range(d):
                v = nb[i]
                left_v = nb[(i + 1) % d]
                right_v = nb[(i - 1) % d]
                sigs.add((len(c[u]), len(c[v]), len(c[left_v]), len(c[right_v])))
    return sigs


def check_dimer_1shell_closure(z13_isomers: list[dict[str, Any]], lib: dict[str, list[list[int]]]) -> dict[str, Any]:
    """
    Exact 1-shell link-closure test around an isolated shared-square dimer A === B
    (A, B in z13_isomers) surrounded by ring cells C_0, C_1, C_2, C_3 restricted to:
      Alphabet 1 (Strict Pure FK-plus-Isolated-Dimer): {Z12(0,12,0), Z14(0,12,2)} ONLY
        (i.e. dimers strictly isolated — no third Z13 touching the shared 4-gon ring!)
      Alphabet 2 (Extended Pure Z12/Z13/Z14): {Z12(0,12,0), Z14(0,12,2)} U all Z13(1,10,2)
        (allowing adjacent Z13 cells in the ring, still ZERO Z14(2,8,4), ZERO Z>=15, ZERO f3/f7!)
    """
    cell_sigs = {name: adjacent_face_pair_signatures(cyc) for name, cyc in lib.items()}
    strict_names = ["Z12(0,12,0)", "Z14(0,12,2)"]
    all_names = list(lib.keys())

    # Note: In cell C_k, edge (C_k, C_{k+1}) is a SHARED face between C_k and C_{k+1},
    # so its face size d_{k,k+1} = deg_{C_k}(C_{k+1}) MUST EQUAL deg_{C_{k+1}}(C_k)!!
    # AND in Alphabet 1 (strictly isolated dimer), no ring cell has a 4-gon, so d_{k,k+1} in {5, 6}!
    # In Alphabet 2, d_{k,k+1} in {4, 5, 6}, with d_{k,k+1} == 4 ONLY if BOTH C_k and C_{k+1} are Z13!

    results = []
    strict_feasible_count = 0
    extended_feasible_count = 0

    for iA, isoA in enumerate(z13_isomers):
        qA = isoA["q_vertex"]
        ringA_degs = [len(isoA["adj_cyc"][v]) for v in isoA["adj_cyc"][qA]]  # length 4
        for iB in range(iA, len(z13_isomers)):
            isoB = z13_isomers[iB]
            qB = isoB["q_vertex"]
            ringB_raw = [len(isoB["adj_cyc"][v]) for v in isoB["adj_cyc"][qB]]
            # Opposite face orientation on B reverses cyclic order, plus 4 rotations (and mirror for chiral)
            alignments = set()
            for base in (ringB_raw, list(reversed(ringB_raw))):
                for rot in range(4):
                    alignments.add(tuple(base[rot:] + base[:rot]))

            for ringB_degs in sorted(alignments):
                # For each k=0..3, cell C_k sees adjacent faces of size (ringA_degs[k], ringB_degs[k])!
                # Check Alphabet 1 (strict isolated dimer: C_k in {Z12, Z14(0,12,2)})
                # AND Alphabet 2 (extended: C_k in {Z12, Z14(0,12,2), Z13})
                def find_ring_solutions(allowed_pool: list[str]) -> list[dict[str, Any]]:
                    # Pre-filter compatible (cell_type, d_left, d_right) at each slot k=0..3
                    slot_opts = []
                    for k in range(4):
                        da, db = ringA_degs[k], ringB_degs[k]
                        opts = []
                        for cname in allowed_pool:
                            for s_a, s_b, s_l, s_r in cell_sigs[cname]:
                                if s_a == da and s_b == db:
                                    opts.append((cname, s_l, s_r))
                        slot_opts.append(opts)

                    sols = []
                    # Cyclic consistency: d_right of slot k == d_left of slot (k+1)%4!
                    for c0, l0, r0 in slot_opts[0]:
                        for c1, l1, r1 in slot_opts[1]:
                            if r0 != l1:
                                continue
                            for c2, l2, r2 in slot_opts[2]:
                                if r1 != l2:
                                    continue
                                for c3, l3, r3 in slot_opts[3]:
                                    if r2 != l3 or r3 != l0:
                                        continue
                                    sols.append(
                                        {
                                            "ring_cells": [c0, c1, c2, c3],
                                            "ring_face_sizes": [r0, r1, r2, r3],
                                        }
                                    )
                    return sols

                sols_strict = find_ring_solutions(strict_names)
                sols_ext = find_ring_solutions(all_names)
                if sols_strict:
                    strict_feasible_count += 1
                if sols_ext:
                    extended_feasible_count += 1

                # Record exact obstruction reason if infeasible in strict alphabet!
                pair_degs = [(ringA_degs[k], ringB_degs[k]) for k in range(4)]
                has_66_collision = (6, 6) in pair_degs
                results.append(
                    {
                        "iso_A": isoA["isomer_id"],
                        "iso_B": isoB["isomer_id"],
                        "ringA_degs": ringA_degs,
                        "ringB_degs": list(ringB_degs),
                        "has_66_collision": has_66_collision,
                        "n_strict_1shell_solutions": len(sols_strict),
                        "n_extended_1shell_solutions": len(sols_ext),
                        "sample_strict": sols_strict[:3],
                        "sample_extended": sols_ext[:3],
                    }
                )

    return {
        "total_isomer_alignments_tested": len(results),
        "strict_isolated_dimer_feasible_alignments": strict_feasible_count,
        "extended_z13_ring_feasible_alignments": extended_feasible_count,
        "alignments": results,
    }


# ---------------------------------------------------------------------------
# 4. Exact 3D Link-Gluing & 2-Shell Closure Prover Around Z13 === Z13 Dimer
# ---------------------------------------------------------------------------

def is_cyclic_shift(seq1: list[Any], seq2: list[Any]) -> bool:
    if len(seq1) != len(seq2):
        return False
    n = len(seq1)
    if n == 0:
        return True
    for k in range(n):
        if seq1 == seq2[k:] + seq2[:k]:
            return True
    return False


def verify_fe_3d_link_orientation(fe_path: Path) -> dict[str, Any]:
    """Unit test: verify that outward-oriented cell dual triangulations extracted from a
    certified TORUS_FILLED .fe satisfy the exact 3D manifold gluing law:
      for every adjacent body pair (u, v), cyc_u[v] is a cyclic shift of reversed(cyc_v[u]).
    Also inspect what neighbors touch the unique 4-gon of every Z13(1,10,2) cell."""
    txt = fe_path.read_text().splitlines()
    sec = None
    faces: dict[int, list[int]] = {}
    bodies: dict[int, list[int]] = {}
    for ln in txt:
        s = ln.strip()
        if not s or s.startswith("//"):
            continue
        if s in ("periods", "vertices", "edges", "faces", "bodies", "read"):
            sec = s
            continue
        if sec == "faces":
            parts = s.split()
            faces[int(parts[0])] = [int(x) for x in parts[1:]]
        elif sec == "bodies":
            parts = s.split()
            bid = int(parts[0])
            fl = []
            for tok in parts[1:]:
                try:
                    fl.append(int(tok))
                except ValueError:
                    break
            bodies[bid] = fl

    # Map unsigned face -> (pos_body, neg_body)
    face_owner: dict[int, list[int]] = defaultdict(list)
    for bid, sfl in bodies.items():
        for sf in sfl:
            face_owner[abs(sf)].append(bid if sf > 0 else -bid)

    # Extract each body's face-level cyclic adjacency keyed by face ID (handles periodic multi-contacts!)
    body_gons: dict[int, tuple[int, ...]] = {}
    body_face_cyc: dict[int, dict[int, list[int]]] = {}
    for bid, sfl in bodies.items():
        g = Counter(len(faces[abs(sf)]) for sf in sfl)
        body_gons[bid] = (len(sfl), g[4], g[5], g[6])
        e2f: dict[int, int] = {}
        feo: dict[int, list[int]] = {}
        for sf in sfl:
            fid = abs(sf)
            el = faces[fid]
            elo = el if sf > 0 else [-e for e in reversed(el)]
            feo[fid] = elo
            for se in elo:
                e2f[se] = fid
        body_face_cyc[bid] = {fid: [e2f[-se] for se in elo] for fid, elo in feo.items()}

    # Check 3D manifold orientation law on every face shared by two bodies u (+fid) and v (-fid)
    # Two faces f_other1 on u and f_other2 on v share an edge of fid iff they correspond to the same
    # cell w across that edge (i.e., the third body touching that edge!).
    edge_bodies: dict[int, set[int]] = defaultdict(set)
    for bid, sfl in bodies.items():
        for sf in sfl:
            for se in faces[abs(sf)]:
                edge_bodies[abs(se)].add(bid)

    checked = 0
    passed = 0
    z13_quad_partners = []
    for fid, owners in face_owner.items():
        if len(owners) != 2:
            continue
        b1 = abs(owners[0])
        b2 = abs(owners[1])
        # Build sequence of 3rd-body labels around fid from b1's outward view and b2's outward view
        def third_bodies(bid: int, sf_sign: int) -> list[int]:
            el = faces[fid]
            elo = el if sf_sign > 0 else [-e for e in reversed(el)]
            seq = []
            for se in elo:
                cands = [x for x in edge_bodies[abs(se)] if x != b1 and x != b2]
                seq.append(cands[0] if len(cands) == 1 else -1)
            return seq

        s1 = third_bodies(b1, 1 if owners[0] > 0 else -1)
        s2 = third_bodies(b2, 1 if owners[1] > 0 else -1)
        checked += 1
        if is_cyclic_shift(s1, list(reversed(s2))):
            passed += 1

        if len(faces[fid]) == 4:
            if body_gons[b1] == (13, 1, 10, 2) or body_gons[b2] == (13, 1, 10, 2):
                z13_quad_partners.append(
                    {
                        "face_id": fid,
                        "body1": b1,
                        "type1": list(body_gons[b1]),
                        "body2": b2,
                        "type2": list(body_gons[b2]),
                        "ring_bodies": s1,
                        "ring_types": [list(body_gons[x]) if x > 0 else None for x in s1],
                    }
                )

    return {
        "fe_file": fe_path.name,
        "faces_checked": checked,
        "orientation_law_passed": passed,
        "z13_quad_contacts": z13_quad_partners,
    }


def all_oriented_isomorphisms(cyc: list[list[int]]) -> list[list[int]]:
    """Return all orientation-preserving and orientation-reversing embeddings of `cyc`:
    each returned cyc_variant is a list of cyclic neighbor lists (indexed 0..n-1) for
    the exact same graph with either original or reversed orientation."""
    return [cyc, [list(reversed(nb)) for nb in cyc]]


def match_partial_link_to_library(
    partial_tris: set[tuple[Any, Any, Any]],
    required_degs: dict[Any, int],
    lib: dict[str, list[list[int]]],
    allowed_types: list[str],
    return_all_maps: bool = False,
) -> list[dict[str, Any]]:
    """
    Given a set of oriented triangles `partial_tris` (each `(a, b, c)` CCW in the outward link of
    cell `U`, meaning in `L(U)`, `b -> c` around `a`, `c -> a` around `b`, `a -> b` around `c`)
    and known required vertex degrees `required_degs[x]` (= exact face size of `(U, x)` whenever
    `x`'s link is already known!), find whether there exists an injective map `phi: V_partial -> V(T)`
    into the oriented triangulation `T` of some cell type in `allowed_types` preserving:
      1. Every oriented triangle `(a, b, c)` in `partial_tris` is an oriented triangle of `T`.
      2. Every vertex `x` in `required_degs` maps to a vertex of exact degree `required_degs[x]` in `T`.
      3. Injective (distinct known neighbor cell IDs map to distinct vertices of `T` — wait: in a
         tiny periodic cell a cell COULD theoretically touch the same periodic image twice, so we
         only check strict local distinctness of distinct local cell symbols!).
    """
    verts = sorted({v for t in partial_tris for v in t}, key=str)
    if not verts:
        return [{"type": t, "map": {}} for t in allowed_types]

    # Build adjacency from partial_tris for fast DFS ordering
    tri_list = list(partial_tris)
    # Order vertices so each new vertex shares a triangle with already-placed vertices!
    v_tris: dict[Any, list[tuple[Any, Any, Any]]] = defaultdict(list)
    for t in tri_list:
        for v in t:
            v_tris[v].append(t)

    # Connected components of partial_tris (usually 1 connected patch!)
    matches: list[dict[str, Any]] = []
    for cname in allowed_types:
        base_cyc = lib[cname]
        n = len(base_cyc)
        if len(verts) > n:
            continue
        for ori_idx, cyc in enumerate(all_oriented_isomorphisms(base_cyc)):
            degs = [len(nb) for nb in cyc]
            # Precompute set of oriented triangles (a, b, c) and dart->third-vertex map (a,b)->c
            dart_third: dict[tuple[int, int], int] = {}
            ori_tris: set[tuple[int, int, int]] = set()
            for a in range(n):
                nb = cyc[a]
                d = len(nb)
                for i in range(d):
                    b = nb[i]
                    c = nb[(i + 1) % d]
                    dart_third[(a, b)] = c
                    ori_tris.add((a, b, c))

            # Pick an anchor triangle t0 = (x0, y0, z0)
            t0 = tri_list[0]
            # Build BFS propagation queue over triangles sharing a directed edge with already-mapped vertices
            found_for_type = False
            for a0, b0, c0 in ori_tris:
                if (t0[0] in required_degs and degs[a0] != required_degs[t0[0]]):
                    continue
                if (t0[1] in required_degs and degs[b0] != required_degs[t0[1]]):
                    continue
                if (t0[2] in required_degs and degs[c0] != required_degs[t0[2]]):
                    continue
                mapping = {t0[0]: a0, t0[1]: b0, t0[2]: c0}
                used = {a0, b0, c0}

                # Deterministic propagation along shared edges in partial_tris!
                ok = True
                changed = True
                while changed and ok:
                    changed = False
                    for ta, tb, tc in tri_list:
                        in_m = (ta in mapping, tb in mapping, tc in mapping)
                        cnt = sum(in_m)
                        if cnt == 3:
                            if (mapping[ta], mapping[tb], mapping[tc]) not in ori_tris:
                                ok = False
                                break
                        elif cnt == 2:
                            # Uniquely forces the 3rd vertex via dart_third!
                            if not in_m[2]:
                                u_i, v_i, unk = mapping[ta], mapping[tb], tc
                            elif not in_m[0]:
                                u_i, v_i, unk = mapping[tb], mapping[tc], ta
                            else:
                                u_i, v_i, unk = mapping[tc], mapping[ta], tb
                            w_i = dart_third.get((u_i, v_i))
                            if w_i is None or w_i in used:
                                ok = False
                                break
                            if unk in required_degs and degs[w_i] != required_degs[unk]:
                                ok = False
                                break
                            mapping[unk] = w_i
                            used.add(w_i)
                            changed = True
                if not ok:
                    continue

                # If partial_tris had disconnected components, recursively assign remaining components
                rem_tris = [t for t in tri_list if t[0] not in mapping or t[1] not in mapping or t[2] not in mapping]
                if not rem_tris:
                    matches.append({"type": cname, "ori": ori_idx, "map": dict(mapping), "cyc": cyc})
                    found_for_type = True
                    if not return_all_maps:
                        break
                else:
                    # Backtrack on disconnected component (rare)
                    def solve_rem(mp: dict[Any, int], us: set[int], rts: list[tuple[Any, Any, Any]]):
                        if not rts:
                            matches.append({"type": cname, "ori": ori_idx, "map": dict(mp), "cyc": cyc})
                            return True
                        rt0 = rts[0]
                        for aa, bb, cc in ori_tris:
                            if aa in us or bb in us or cc in us:
                                continue
                            if (rt0[0] in required_degs and degs[aa] != required_degs[rt0[0]]):
                                continue
                            if (rt0[1] in required_degs and degs[bb] != required_degs[rt0[1]]):
                                continue
                            if (rt0[2] in required_degs and degs[cc] != required_degs[rt0[2]]):
                                continue
                            mp2 = dict(mp)
                            us2 = set(us)
                            mp2[rt0[0]], mp2[rt0[1]], mp2[rt0[2]] = aa, bb, cc
                            us2.update((aa, bb, cc))
                            ok2 = True
                            ch2 = True
                            while ch2 and ok2:
                                ch2 = False
                                for ta, tb, tc in rts:
                                    im = (ta in mp2, tb in mp2, tc in mp2)
                                    c2 = sum(im)
                                    if c2 == 3:
                                        if (mp2[ta], mp2[tb], mp2[tc]) not in ori_tris:
                                            ok2 = False
                                            break
                                    elif c2 == 2:
                                        if not im[2]:
                                            ui, vi, unk = mp2[ta], mp2[tb], tc
                                        elif not im[0]:
                                            ui, vi, unk = mp2[tb], mp2[tc], ta
                                        else:
                                            ui, vi, unk = mp2[tc], mp2[ta], tb
                                        wi = dart_third.get((ui, vi))
                                        if wi is None or wi in us2:
                                            ok2 = False
                                            break
                                        if unk in required_degs and degs[wi] != required_degs[unk]:
                                            ok2 = False
                                            break
                                        mp2[unk] = wi
                                        us2.add(wi)
                                        ch2 = True
                            if ok2:
                                rts2 = [t for t in rts if t[0] not in mp2 or t[1] not in mp2 or t[2] not in mp2]
                                if solve_rem(mp2, us2, rts2) and not return_all_maps:
                                    return True
                        return False

                    if solve_rem(mapping, used, rem_tris):
                        found_for_type = True
                        if not return_all_maps:
                            break
            if found_for_type and not return_all_maps:
                break
    return matches


def oriented_tris_from_cyc(cyc: list[list[int]], labels: list[Any]) -> set[tuple[Any, Any, Any]]:
    """Return set of oriented CCW triangles (labels[u], labels[v], labels[w]) in `cyc`
    (deduplicated up to cyclic rotation of each triangle!)."""
    out = set()
    for u, nb in enumerate(cyc):
        d = len(nb)
        for i in range(d):
            v = nb[i]
            w = nb[(i + 1) % d]
            # Canonical cyclic rotation of triangle
            lu, lv, lw = labels[u], labels[v], labels[w]
            rots = [(lu, lv, lw), (lv, lw, lu), (lw, lu, lv)]
            out.add(min(rots, key=lambda t: tuple(str(x) for x in t)))
    return out


def check_dimer_2shell_strict_and_extended(z13_isomers: list[dict[str, Any]], lib: dict[str, list[list[int]]]) -> dict[str, Any]:
    """
    Exact 3D Simplicial Link-Gluing & 2-Shell Closure Analysis around the unique twisted
    Z13_iso_0 === Z13_iso_0 shared-square dimer:
      1. Glue L(A) and L(B) across the unique twisted 90-deg shared 4-gon (A, B) with ring [C0, C1, C2, C3]
         where deg_A(C0..C3) = [5, 6, 5, 6] and deg_B(C0..C3) = [6, 5, 6, 5].
      2. Enumerate EVERY consistent 3D gluing of L(C0), L(C1), L(C2), L(C3) for:
         - Strict isolated dimer: C_k in {Z12(0,12,0), Z14(0,12,2)} (known unique type [Z14]*4!)
         - Extended alphabet: C_k in {Z12(0,12,0), Z13_iso_0, Z14(0,12,2)}!
      3. For the unique strict 1-shell complex (A, B, C0, C1, C2, C3 all Z14), assemble ALL
         oriented 3D tetrahedra implied by L(A), L(B), L(C0), L(C1), L(C2), L(C3), project the
         EXACT induced partial links onto ALL 2nd-shell cells (A5..A12, B5..B12, X_01..X_30,
         Y_k_a, Y_k_b, H2_C0..H2_C3), and test:
         (a) Individual 2nd-shell cell link feasibility in {Z12, Z14(0,12,2)} and {Z12, Z13_iso_0, Z14(0,12,2)}!
         (b) Simultaneous joint 2-shell closure across ALL 8 cap cells A5..A12 (including their
             mutual adjacencies on the cap of A!) in {Z12, Z14(0,12,2)} and {Z12, Z13_iso_0, Z14(0,12,2)}!
    """
    iso = z13_isomers[0]
    cycA = iso["adj_cyc"]
    # Label A's 13 neighbors:
    # 0 -> "B", 1 -> "C0"(deg5), 2 -> "C1"(deg6), 3 -> "C2"(deg5), 4 -> "C3"(deg6), 5..12 -> "A5".."A12"
    labelsA = ["B", "C0", "C1", "C2", "C3"] + [f"A{i}" for i in range(5, 13)]
    assert [len(cycA[i]) for i in range(1, 5)] == [5, 6, 5, 6]

    # Build B's oriented link L(B):
    # By the exact 3D manifold orientation law verified on A15 & N12_f13_0:
    # In L(A), cyclic neighbors around B (vertex 0) are [C0, C1, C2, C3].
    # Therefore in L(B), cyclic neighbors around A (vertex 0) MUST be reversed: [C3, C2, C1, C0]
    # (up to cyclic shift!), with degrees in L(B) matching [deg_B(C3)=5, deg_B(C2)=6, deg_B(C1)=5, deg_B(C0)=6]!
    # Check cycA[0] = [1(deg5), 2(deg6), 3(deg5), 4(deg6)]!
    # So mapping B's vertices 0->"A", 1->"C3"(deg5), 2->"C2"(deg6), 3->"C1"(deg5), 4->"C0"(deg6), 5..12->"B5".."B12"
    # gives cycB["A"] = [C3, C2, C1, C0] = exact reverse of [C0, C1, C2, C3]!!
    cycB = cycA
    labelsB = ["A", "C3", "C2", "C1", "C0"] + [f"B{i}" for i in range(5, 13)]
    assert is_cyclic_shift([labelsA[i] for i in cycA[0]], list(reversed([labelsB[i] for i in cycB[0]])))

    # Collect oriented 3D tetrahedra from a cell link L(U):
    # Convention: if (a, b, c) is a CCW triangle in outward link L(U), then oriented tet is (U, a, b, c).
    # In an oriented 3-manifold, switching two vertices reverses orientation:
    #   (U, a, b, c) -> outward link of a has (U, c, b)! (Even permutation: (a, U, c, b) = same sign as (U, a, b, c)!)
    # Check! For A=(U), B=(a), C0=(b), C1=(c):
    #   In L(A), (B, C0, C1) is CCW (around B: C0 -> C1).
    #   Even permutation placing B first: (B, A, C1, C0) -> in L(B), (A, C1, C0) is CCW -> around A: C1 -> C0!
    #   Check our labelsB: around A (0), [C3, C2, C1, C0] has C1 -> C0! EXACT MATCH!!
    def tets_from_link(u_lbl: str, cyc: list[list[int]], lbls: list[str]) -> set[tuple[str, str, str, str]]:
        # Store each oriented tet in canonical even-permutation form
        tets = set()
        for a, b, c in oriented_tris_from_cyc(cyc, lbls):
            tets.add(canon_oriented_tet(u_lbl, a, b, c))
        return tets

    def canon_oriented_tet(a: str, b: str, c: str, d: str) -> tuple[str, str, str, str]:
        # All 12 even permutations of (a, b, c, d)
        evens = [
            (a, b, c, d), (a, c, d, b), (a, d, b, c),
            (b, a, d, c), (b, d, c, a), (b, c, a, d),
            (c, a, b, d), (c, b, d, a), (c, d, a, b),
            (d, a, c, b), (d, c, b, a), (d, b, a, c),
        ]
        return min(evens)

    def induced_tris_for_cell(tets: set[tuple[str, str, str, str]], target: str) -> set[tuple[str, str, str]]:
        """Extract all outward CCW triangles (x, y, z) in L(target) implied by oriented tets."""
        tris = set()
        for a, b, c, d in tets:
            if target == a:
                t = (b, c, d)
            elif target == b:
                t = (a, d, c)
            elif target == c:
                t = (a, b, d)
            elif target == d:
                t = (a, c, b)
            else:
                continue
            rots = [t, (t[1], t[2], t[0]), (t[2], t[0], t[1])]
            tris.add(min(rots))
        return tris

    base_tets = tets_from_link("A", cycA, labelsA) | tets_from_link("B", cycB, labelsB)
    # Verify A and B are 100% mutually consistent!
    assert induced_tris_for_cell(base_tets, "A") == oriented_tris_from_cyc(cycA, labelsA)
    assert induced_tris_for_cell(base_tets, "B") == oriented_tris_from_cyc(cycB, labelsB)

    # Known degrees (face sizes) from L(A) and L(B):
    known_face_deg: dict[tuple[str, str], int] = {}
    for u_lbl, cyc, lbls in [("A", cycA, labelsA), ("B", cycB, labelsB)]:
        for idx, nb in enumerate(cyc):
            v_lbl = lbls[idx]
            pair = (min(u_lbl, v_lbl), max(u_lbl, v_lbl))
            known_face_deg[pair] = len(nb)

    # Check exact 3D link assignment of C0, C1, C2, C3 for Strict ({Z12, Z14}) AND Extended ({Z12, Z13, Z14})!
    def check_ring_gluing(allowed_ring_types: list[str]) -> list[dict[str, Any]]:
        # For each C_k, find ALL exact embeddings of its induced partial link from (A, B) into allowed_ring_types!
        ck_opts = []
        for ck in ("C0", "C1", "C2", "C3"):
            ptris = induced_tris_for_cell(base_tets, ck)
            rdegs = {
                v: known_face_deg[(min(ck, v), max(ck, v))]
                for v in {x for t in ptris for x in t}
                if (min(ck, v), max(ck, v)) in known_face_deg
            }
            ms = match_partial_link_to_library(ptris, rdegs, lib, allowed_ring_types, return_all_maps=True)
            # Deduplicate up to automorphism of the unlabeled external vertices of C_k:
            # Signature of an embedding of C_k = (type, cyclic degrees around C_{k-1} and C_{k+1},
            # and degrees of all known vertices in ptris!).
            uniq = {}
            for m in ms:
                cyc = m["cyc"]
                mp = m["map"]
                inv = {vi: vn for vn, vi in mp.items()}
                # Canonical signature: type + exact degree and mapped cyclic neighbors for every mapped vertex!
                sig_items = []
                for vn in sorted(mp.keys()):
                    vi = mp[vn]
                    nb = cyc[vi]
                    # Rotate nb to start at lexicographically first mapped neighbor
                    labels_nb = [inv.get(w, f"_d{len(cyc[w])}") for w in nb]
                    rots = [tuple(labels_nb[r:] + labels_nb[:r]) for r in range(len(nb))]
                    sig_items.append((vn, len(nb), min(rots)))
                sig = (m["type"], tuple(sig_items))
                if sig not in uniq:
                    uniq[sig] = m
            ck_opts.append(list(uniq.values()))
        print(f"    [check_ring_gluing {allowed_ring_types}] ck_opts lens = {[len(x) for x in ck_opts]}", flush=True)

        # Combine (m0, m1, m2, m3) enforcing exact 3D mutual consistency across ALL 4 edges (C_k, C_{k+1})!
        # Specifically: deg_{C_k}(C_{k+1}) == deg_{C_{k+1}}(C_k), AND in the common edge-link cycle
        # around (C_k, C_{k+1}), every vertex ALREADY named in A/B matches in reverse cyclic order,
        # AND every newly identified shared neighbor X_{k,k+1} gets consistent cell identity!
        valid_glued = []
        for m0 in ck_opts[0]:
            for m1 in ck_opts[1]:
                # Check edge (C0, C1)
                if len(m0["cyc"][m0["map"]["C1"]]) != len(m1["cyc"][m1["map"]["C0"]]):
                    continue
                for m2 in ck_opts[2]:
                    if len(m1["cyc"][m1["map"]["C2"]]) != len(m2["cyc"][m2["map"]["C1"]]):
                        continue
                    for m3 in ck_opts[3]:
                        if len(m2["cyc"][m2["map"]["C3"]]) != len(m3["cyc"][m3["map"]["C2"]]):
                            continue
                        if len(m3["cyc"][m3["map"]["C0"]]) != len(m0["cyc"][m0["map"]["C3"]]):
                            continue

                        # Assemble full global labels for all 4 C_k links by unifying shared neighbors
                        # around each of the 4 edges (C_k, C_{k+1})!
                        ms_list = [m0, m1, m2, m3]
                        c_names = ["C0", "C1", "C2", "C3"]
                        # Assign fresh placeholder labels to unmapped vertices of each C_k, then union-find!
                        parent: dict[str, str] = {}

                        def find(x: str) -> str:
                            while parent.get(x, x) != x:
                                parent[x] = parent.get(parent[x], parent[x])
                                x = parent[x]
                            return x

                        def union(x: str, y: str) -> bool:
                            rx, ry = find(x), find(y)
                            if rx == ry:
                                return True
                            # Prefer canonical A/B/C names over local Ck_v placeholders;
                            # NEVER merge two distinct fixed names from {A, B, C0..C3, A5..A12, B5..B12}!
                            fixed_x = not rx.startswith("U_")
                            fixed_y = not ry.startswith("U_")
                            if fixed_x and fixed_y:
                                return False
                            if fixed_x:
                                parent[ry] = rx
                            else:
                                parent[rx] = ry
                            return True

                        local_lbls: list[list[str]] = []
                        for k in range(4):
                            m = ms_list[k]
                            inv = {vi: vn for vn, vi in m["map"].items()}
                            lbls = [inv.get(vi, f"U_C{k}_v{vi}") for vi in range(len(m["cyc"]))]
                            local_lbls.append(lbls)

                        # Match reversed cyclic sequences around every edge (C_k, C_{k+1}) anchored at A -> B!
                        ok_glue = True
                        for k in range(4):
                            kn = (k + 1) % 4
                            ck, ckn = c_names[k], c_names[kn]
                            mk, mkn = ms_list[k], ms_list[kn]
                            cyc_k = mk["cyc"]
                            cyc_kn = mkn["cyc"]
                            seq_k = [local_lbls[k][v] for v in cyc_k[mk["map"][ckn]]]
                            seq_kn_rev = list(reversed([local_lbls[kn][v] for v in cyc_kn[mkn["map"][ck]]]))
                            # Anchor alignment on "A"!
                            if "A" not in seq_k or "A" not in seq_kn_rev:
                                ok_glue = False
                                break
                            ia = seq_k.index("A")
                            ib = seq_kn_rev.index("A")
                            s1 = seq_k[ia:] + seq_k[:ia]
                            s2 = seq_kn_rev[ib:] + seq_kn_rev[:ib]
                            for x, y in zip(s1, s2):
                                if not union(x, y):
                                    ok_glue = False
                                    break
                            if not ok_glue:
                                break
                        if not ok_glue:
                            continue

                        # Resolve final unified labels and verify NO cell link contains duplicate global IDs!
                        final_lbls = [[find(x) for x in lbls] for lbls in local_lbls]
                        if any(len(set(fl)) != len(fl) for fl in final_lbls):
                            continue

                        # Build full 1-shell tet complex & verify ALL 6 links (A, B, C0..C3) match 100%!
                        tets = set(base_tets)
                        for k in range(4):
                            tets |= tets_from_link(c_names[k], ms_list[k]["cyc"], final_lbls[k])

                        # Re-verify mutual consistency across all 6 assigned links
                        all_links = [
                            ("A", cycA, labelsA),
                            ("B", cycB, labelsB),
                        ] + [(c_names[k], ms_list[k]["cyc"], final_lbls[k]) for k in range(4)]

                        # Build exact degree map from all 6 links and verify zero degree contradictions!
                        deg_map: dict[tuple[str, str], int] = {}
                        for ul, cy, fl in all_links:
                            if induced_tris_for_cell(tets, ul) != oriented_tris_from_cyc(cy, fl):
                                ok_glue = False
                                break
                            for idx, nb in enumerate(cy):
                                vl = fl[idx]
                                pair = (min(ul, vl), max(ul, vl))
                                if pair in deg_map and deg_map[pair] != len(nb):
                                    ok_glue = False
                                    break
                                deg_map[pair] = len(nb)
                            if not ok_glue:
                                break
                        if not ok_glue:
                            continue

                        valid_glued.append(
                            {
                                "ring_types": [m["type"] for m in ms_list],
                                "ring_face_sizes": [
                                    len(ms_list[k]["cyc"][ms_list[k]["map"][c_names[(k + 1) % 4]]])
                                    for k in range(4)
                                ],
                                "tets": tets,
                                "deg_map": deg_map,
                                "c_labels": final_lbls,
                                "c_cycs": [m["cyc"] for m in ms_list],
                            }
                        )
        return valid_glued

    strict_glued = check_ring_gluing(["Z12(0,12,0)", "Z14(0,12,2)"])
    ext_glued = check_ring_gluing(["Z12(0,12,0)", "Z13_iso_0", "Z14(0,12,2)"])

    # Now perform EXACT 2-SHELL LINK CLOSURE CHECK on EVERY valid glued 1-shell complex!
    def check_2shell_on_complex(comp: dict[str, Any], pool_2shell: list[str]) -> dict[str, Any]:
        tets = comp["tets"]
        deg_map = comp["deg_map"]
        # Collect ALL 2nd-shell cells (every cell in tets other than A, B, C0..C3)
        core = {"A", "B", "C0", "C1", "C2", "C3"}
        shell2_cells = sorted({v for tet in tets for v in tet if v not in core})

        per_cell_feas: dict[str, list[str]] = {}
        obstructed_cells = []
        for u in shell2_cells:
            ptris = induced_tris_for_cell(tets, u)
            rdegs = {
                v: deg_map[(min(u, v), max(u, v))]
                for v in {x for t in ptris for x in t}
                if (min(u, v), max(u, v)) in deg_map
            }
            ms = match_partial_link_to_library(ptris, rdegs, lib, pool_2shell, return_all_maps=False)
            allowed_here = sorted({m["type"] for m in ms})
            per_cell_feas[u] = allowed_here
            if not allowed_here:
                obstructed_cells.append(u)

        # Stronger test: JOINT simultaneous closure of the 8 cap cells A5..A12!
        # Every pair (Ai, Aj) adjacent on A's link shares a face whose degree must match AND
        # whose edge-link cycle around (Ai, Aj) must reverse-match!
        cap_cells = [f"A{i}" for i in range(5, 13)]
        cap_opts: dict[str, list[dict[str, Any]]] = {}
        for u in cap_cells:
            ptris = induced_tris_for_cell(tets, u)
            rdegs = {
                v: deg_map[(min(u, v), max(u, v))]
                for v in {x for t in ptris for x in t}
                if (min(u, v), max(u, v)) in deg_map
            }
            cap_opts[u] = match_partial_link_to_library(ptris, rdegs, lib, pool_2shell, return_all_maps=True)

        # Check pairwise compatibility between adjacent cap cells (A5,A6), (A5,A8), (A5,A11), (A6,A10),
        # (A6,A11), (A7,A8), (A7,A9), (A7,A12), (A8,A11), (A8,A12), (A9,A10), (A9,A12), (A10,A11), (A10,A12), (A11,A12)!
        cap_edges = []
        for i in range(5, 13):
            for j in cycA[i]:
                if j > i and j >= 5:
                    cap_edges.append((f"A{i}", f"A{j}"))

        def pair_compatible(u: str, mu: dict[str, Any], v: str, mv: dict[str, Any]) -> bool:
            if v not in mu["map"] or u not in mv["map"]:
                return False
            du = len(mu["cyc"][mu["map"][v]])
            dv = len(mv["cyc"][mv["map"][u]])
            if du != dv:
                return False
            # Also check reverse-cyclic match on ALL shared named vertices around edge (u, v)!
            inv_u = {vi: vn for vn, vi in mu["map"].items()}
            inv_v = {vi: vn for vn, vi in mv["map"].items()}
            seq_u = [inv_u.get(x) for x in mu["cyc"][mu["map"][v]]]
            seq_v_rev = list(reversed([inv_v.get(x) for x in mv["cyc"][mv["map"][u]]]))
            # Anchor at "A" (always present in both!)
            if "A" not in seq_u or "A" not in seq_v_rev:
                return False
            ia = seq_u.index("A")
            ib = seq_v_rev.index("A")
            s1 = seq_u[ia:] + seq_u[:ia]
            s2 = seq_v_rev[ib:] + seq_v_rev[:ib]
            for x, y in zip(s1, s2):
                if x is not None and y is not None and x != y:
                    return False
            return True

        # Backtrack over A5..A12 to find whether a JOINT cap closure exists (and record a witness!)
        adj_cap: dict[str, list[str]] = defaultdict(list)
        for u, v in cap_edges:
            adj_cap[u].append(v)
            adj_cap[v].append(u)

        # Deduplicate options per cap cell by (type, exact degrees & mapped neighbors of all cap neighbors)
        pruned_opts: dict[str, list[dict[str, Any]]] = {}
        for u in cap_cells:
            seen_sig = set()
            lst = []
            for m in cap_opts[u]:
                inv = {vi: vn for vn, vi in m["map"].items()}
                sig = (
                    m["type"],
                    tuple(
                        (v, len(m["cyc"][m["map"][v]]), tuple(inv.get(w) for w in m["cyc"][m["map"][v]]))
                        for v in sorted(adj_cap[u])
                        if v in m["map"]
                    ),
                )
                if sig not in seen_sig:
                    seen_sig.add(sig)
                    lst.append(m)
            pruned_opts[u] = lst

        # Precompute exact pairwise bitmask compatibility + AC-3 arc consistency + bitmask forward-checking!
        n_vars = len(cap_cells)
        c2i = {u: idx for idx, u in enumerate(cap_cells)}
        domains = [len(pruned_opts[u]) for u in cap_cells]
        if any(d == 0 for d in domains):
            return {
                "n_shell2_cells": len(shell2_cells),
                "obstructed_shell2_cells": obstructed_cells,
                "per_cell_feasible_types": per_cell_feas,
                "joint_A_cap_closure_feasible": False,
                "joint_A_cap_witness": None,
                "cap_domain_sizes": {u: len(pruned_opts[u]) for u in cap_cells},
            }

        # compat_mask[i][j][val_i] = bitmask of valid val_j in domain of j!
        compat_mask: list[dict[int, list[int]]] = [{} for _ in range(n_vars)]
        for u, v in cap_edges:
            iu, iv = c2i[u], c2i[v]
            mu_list, mv_list = pruned_opts[u], pruned_opts[v]
            m_uv = [0] * len(mu_list)
            m_vu = [0] * len(mv_list)
            for a_idx, ma in enumerate(mu_list):
                for b_idx, mb in enumerate(mv_list):
                    if pair_compatible(u, ma, v, mb):
                        m_uv[a_idx] |= (1 << b_idx)
                        m_vu[b_idx] |= (1 << a_idx)
            compat_mask[iu][iv] = m_uv
            compat_mask[iv][iu] = m_vu

        # AC-3 arc consistency propagation
        cur_masks = [(1 << d) - 1 for d in domains]
        q_ac = deque([(iu, iv) for iu in range(n_vars) for iv in compat_mask[iu]])
        in_q = set(q_ac)
        while q_ac:
            iu, iv = q_ac.popleft()
            in_q.discard((iu, iv))
            mv = cur_masks[iv]
            mu = cur_masks[iu]
            new_mu = 0
            tmp = mu
            while tmp:
                lsb = tmp & -tmp
                a_idx = lsb.bit_length() - 1
                if compat_mask[iu][iv][a_idx] & mv:
                    new_mu |= lsb
                tmp ^= lsb
            if new_mu != mu:
                cur_masks[iu] = new_mu
                if new_mu == 0:
                    break
                for iw in compat_mask[iu]:
                    if iw != iv and (iw, iu) not in in_q:
                        q_ac.append((iw, iu))
                        in_q.add((iw, iu))

        joint_witness: dict[str, str] | None = None
        if all(m != 0 for m in cur_masks):
            # Bitmask MRV forward-checking DFS (microseconds even for full UNSAT proof!)
            assigned: list[int] = [-1] * n_vars

            def dfs_bitmask(masks: list[int], n_done: int) -> bool:
                nonlocal joint_witness
                if n_done == n_vars:
                    joint_witness = {cap_cells[i]: pruned_opts[cap_cells[i]][assigned[i]]["type"] for i in range(n_vars)}
                    return True
                # Pick unassigned variable with smallest domain (MRV)
                best_i = -1
                best_cnt = 10**9
                for i in range(n_vars):
                    if assigned[i] == -1:
                        cnt = masks[i].bit_count()
                        if cnt == 0:
                            return False
                        if cnt < best_cnt:
                            best_cnt = cnt
                            best_i = i
                tmp = masks[best_i]
                while tmp:
                    lsb = tmp & -tmp
                    val = lsb.bit_length() - 1
                    tmp ^= lsb
                    assigned[best_i] = val
                    new_masks = list(masks)
                    new_masks[best_i] = lsb
                    ok = True
                    for nb, cm in compat_mask[best_i].items():
                        if assigned[nb] == -1:
                            nm = new_masks[nb] & cm[val]
                            if nm == 0:
                                ok = False
                                break
                            new_masks[nb] = nm
                    if ok and dfs_bitmask(new_masks, n_done + 1):
                        return True
                    assigned[best_i] = -1
                return False

            cap_joint_ok = (not obstructed_cells) and dfs_bitmask(cur_masks, 0)
        else:
            cap_joint_ok = False

        return {
            "n_shell2_cells": len(shell2_cells),
            "obstructed_shell2_cells": obstructed_cells,
            "per_cell_feasible_types": per_cell_feas,
            "joint_A_cap_closure_feasible": cap_joint_ok,
            "joint_A_cap_witness": joint_witness,
            "cap_domain_sizes_raw": {u: len(pruned_opts[u]) for u in cap_cells},
            "cap_domain_sizes_after_ac3": {cap_cells[i]: cur_masks[i].bit_count() for i in range(n_vars)},
        }

    print(f"    strict_glued={len(strict_glued)} | ext_glued={len(ext_glued)}", flush=True)
    strict_2shell_reports = []
    for comp in strict_glued:
        rep_strict_pool = check_2shell_on_complex(comp, ["Z12(0,12,0)", "Z14(0,12,2)"])
        rep_ext_pool = check_2shell_on_complex(comp, ["Z12(0,12,0)", "Z13_iso_0", "Z14(0,12,2)"])
        strict_2shell_reports.append(
            {
                "ring_types": comp["ring_types"],
                "ring_face_sizes": comp["ring_face_sizes"],
                "shell2_in_Z12_Z14_only": rep_strict_pool,
                "shell2_in_Z12_Z13_Z14": rep_ext_pool,
            }
        )

    # Summarize extended 1-shell glued solutions by ring type pattern & test 2-shell feasibility
    ext_by_pattern: dict[tuple, dict[str, Any]] = {}
    for comp in ext_glued:
        key = (tuple(comp["ring_types"]), tuple(comp["ring_face_sizes"]))
        if key not in ext_by_pattern:
            rep = check_2shell_on_complex(comp, ["Z12(0,12,0)", "Z13_iso_0", "Z14(0,12,2)"])
            ext_by_pattern[key] = {
                "ring_types": comp["ring_types"],
                "ring_face_sizes": comp["ring_face_sizes"],
                "shell2_obstructed_cells": rep["obstructed_shell2_cells"],
                "joint_A_cap_closure_feasible": rep["joint_A_cap_closure_feasible"],
                "joint_A_cap_witness": rep["joint_A_cap_witness"],
            }

    return {
        "n_strict_glued_3d_1shell": len(strict_glued),
        "n_extended_glued_3d_1shell": len(ext_glued),
        "strict_2shell_reports": strict_2shell_reports,
        "extended_patterns_summary": list(ext_by_pattern.values()),
    }


def main():
    print("=== Spec S5 Part 1: Exact Z13(f4=1, f5=10, f6=2) Isomer Enumeration & 1-/2-Shell Link-Closure ===")
    isomers = enumerate_triangulations_with_deg4(13, 2)
    print(f"Total distinct non-isomorphic simple Z13(1,10,2) polyhedra: {len(isomers)}")
    for iso in isomers:
        print(
            f"  {iso['isomer_id']}: hex_dists_from_quad={iso['hex_dists_from_quad']} | "
            f"hex_to_hex_dist={iso['hex_to_hex_dist']} (adj={iso['hexagons_adjacent']}) | "
            f"quad_ring={iso['quad_ring_degrees_canon']} | |Aut|={iso['automorphism_order']}"
        )

    # Unit-test 3D outward-link orientation law & inspect Cycle 1 Z13 quad environments
    fe_checks = {}
    c1_matches = {}
    for fname in ["s3_uncon_N8_best.fe", "s3_uncon_N12_f13_0_curvedopt.fe", "s3_uncon_N12_f13_1_curvedopt.fe"]:
        fp = ROOT / "structures" / "candidates" / fname
        if fp.exists():
            chk = verify_fe_3d_link_orientation(fp)
            fe_checks[fname] = chk
            print(
                f"  3D link orientation test [{fname}]: "
                f"{chk['orientation_law_passed']}/{chk['faces_checked']} faces PASS | "
                f"Z13 quad contacts={len(chk['z13_quad_contacts'])}"
            )
            for qc in chk["z13_quad_contacts"]:
                print(f"    quad face {qc['face_id']}: body {qc['body1']}{qc['type1']} === body {qc['body2']}{qc['type2']} | ring={qc['ring_types']}")
            if "N12" in fname:
                m = identify_z13_isomers_in_fe(fp, isomers)
                c1_matches[fname] = m
                print(f"    isomers: {m}")

    # Run exact 1-shell dimer link-closure test
    lib = build_allowed_cell_library(isomers)
    closure = check_dimer_1shell_closure(isomers, lib)
    print(
        f"\nExact 1-Shell Dimer Link-Closure ({closure['total_isomer_alignments_tested']} isomer alignments):\n"
        f"  Strict isolated dimer (ring in {{Z12, Z14(0,12,2)}}): {closure['strict_isolated_dimer_feasible_alignments']} feasible alignments\n"
        f"  Extended ring (ring in {{Z12, Z13(1,10,2), Z14(0,12,2)}}): {closure['extended_z13_ring_feasible_alignments']} feasible alignments"
    )

    # Run exact 3D simplicial gluing & 2-shell closure analysis!
    shell2 = check_dimer_2shell_strict_and_extended(isomers, lib)
    print(
        f"\nExact 3D Glued 1-Shell & 2-Shell Link-Closure Around Twisted Z13_iso_0 === Z13_iso_0:\n"
        f"  Strict glued 3D 1-shell complexes: {shell2['n_strict_glued_3d_1shell']}\n"
        f"  Extended glued 3D 1-shell complexes: {shell2['n_extended_glued_3d_1shell']} "
        f"({len(shell2['extended_patterns_summary'])} distinct ring-type patterns)"
    )
    for rep in shell2["strict_2shell_reports"]:
        r1 = rep["shell2_in_Z12_Z14_only"]
        r2 = rep["shell2_in_Z12_Z13_Z14"]
        print(
            f"  STRICT RING {rep['ring_types']} (faces={rep['ring_face_sizes']}):\n"
            f"    2-shell in {{Z12, Z14}} only: obstructed={r1['obstructed_shell2_cells']} | "
            f"joint_A_cap={r1['joint_A_cap_closure_feasible']} | witness={r1['joint_A_cap_witness']}\n"
            f"    2-shell in {{Z12, Z13, Z14}}: obstructed={r2['obstructed_shell2_cells']} | "
            f"joint_A_cap={r2['joint_A_cap_closure_feasible']} | witness={r2['joint_A_cap_witness']}"
        )
    n_ext_cap_ok = sum(1 for p in shell2["extended_patterns_summary"] if p["joint_A_cap_closure_feasible"])
    print(f"  EXTENDED patterns passing joint 2-shell A-cap closure: {n_ext_cap_ok}/{len(shell2['extended_patterns_summary'])}")
    for p in shell2["extended_patterns_summary"][:6]:
        print(f"    ring={p['ring_types']} faces={p['ring_face_sizes']} -> cap_ok={p['joint_A_cap_closure_feasible']} witness={p['joint_A_cap_witness']}")

    out = {
        "spec_id": "S5_part1",
        "n_z13_1_10_2_isomers": len(isomers),
        "isomers": [{k: v for k, v in iso.items() if k != "canonical_code_hash"} for iso in isomers],
        "fe_3d_link_verification": fe_checks,
        "cycle1_foam_isomer_identifications": c1_matches,
        "dimer_1shell_closure": closure,
        "dimer_2shell_closure": shell2,
    }
    out_path = RESULTS_DIR / "S5_dimer_obstruction_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nWrote exact S5 Part 1 results -> {out_path}")


if __name__ == "__main__":
    main()
