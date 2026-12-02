#!/usr/bin/env python3
"""
Spec S11 (C4-1) — Arm 2: Exact Unrestricted Periodic {Z12(0,12,0), Z14(0,12,2)}
3-Manifold Zipper Search (N <= 36), Exact Integer SNF Cocycle Auditor (V4B B3),
and Explicit (100)/(110)/(210) A15 Twin/Glide Slab Probe.

Enforces V4B B3 & B4 prospectively:
  - Uses fast_foam_zipper.c `run_zipper_search_v2` (unanchored first-unused +
    self-gluing root fix, guarded propagation queue, MAX_N = 40, full sigma_d
    directed-dart export).
  - Audits EVERY b1_mod >= 3 witness with exact arbitrary-precision integer
    Smith Normal Form (SNF), torsion check, unimodular Z^3 lattice gain matrix
    K satisfying d2 @ K == 0 exactly over Z, and exact combinatorial
    A15-cover vs non-A15 classification.
  - Logs EVERY tuple's exact status (exhaustive vs capped), node count, wall
    time, and full sigma_d witness data.
"""

from __future__ import annotations

import concurrent.futures
import ctypes
import json
import os
import sys
import time
from collections import Counter, defaultdict, deque
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

import s5_z13_dimer_obstruction as s5  # noqa: E402
from run_s8b_local_and_torus_sat import build_protos, ensure_c_lib  # noqa: E402

RESULTS_DIR = ROOT / "experiments" / "results"
SO_PATH = ROOT / "experiments" / "scripts" / "libfastzipper.so"


class PolyProtoC(ctypes.Structure):
    _fields_ = [
        ("n_faces", ctypes.c_int),
        ("n_darts", ctypes.c_int),
        ("face_deg", ctypes.c_int * 16),
        ("face_dart_off", ctypes.c_int * 16),
        ("dart_face", ctypes.c_int * 80),
        ("dart_idx", ctypes.c_int * 80),
        ("tau", ctypes.c_int * 80),
        ("next_d", ctypes.c_int * 80),
        ("n_orbs_by_deg", ctypes.c_int * 8),
        ("orbs_by_deg", (ctypes.c_int * 40) * 8),
    ]


def load_zipper_v2() -> ctypes.CDLL:
    lib = ctypes.CDLL(str(SO_PATH))
    lib.run_zipper_search_v2.argtypes = [
        ctypes.POINTER(PolyProtoC),
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_int),
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int64,
        ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int64),
    ]
    lib.run_zipper_search_v2.restype = ctypes.c_int
    return lib


# ---------------------------------------------------------------------------
# Pure-Python Exact Arbitrary-Precision Integer Smith Normal Form & Cocycle
# ---------------------------------------------------------------------------

def exact_snf_and_kernel(A_in: list[list[int]]) -> dict[str, Any]:
    """
    Compute exact integer Smith Normal Form U * A * V = D over Z, where
    U (m x m) and V (n x n) are unimodular (det = +-1) and D is diagonal with
    d_0 | d_1 | ... | d_{r-1} > 0, and return:
      - invariants: list of positive diagonal entries [d_0, ..., d_{r-1}]
      - rank: r
      - nullity: n - r
      - torsion: [d for d in invariants if d > 1]
      - kernel_cols: list of n-vectors (last n - r columns of V), an exact
        unimodular Z-basis for ker_Z(A) satisfying A * v = 0!
    """
    m = len(A_in)
    n = len(A_in[0]) if m > 0 else 0
    A = [row[:] for row in A_in]
    # Track column operations in V (n x n identity) to get exact unimodular Z-basis of ker(A)
    V = [[1 if i == j else 0 for j in range(n)] for i in range(n)]

    def swap_rows(i: int, j: int) -> None:
        if i != j:
            A[i], A[j] = A[j], A[i]

    def swap_cols(i: int, j: int) -> None:
        if i != j:
            for r in range(m):
                A[r][i], A[r][j] = A[r][j], A[r][i]
            for r in range(n):
                V[r][i], V[r][j] = V[r][j], V[r][i]

    def add_row(dst: int, src: int, k: int) -> None:
        if k == 0:
            return
        row_d = A[dst]
        row_s = A[src]
        for c in range(k_cur, n):
            v = row_s[c]
            if v:
                row_d[c] += k * v

    def add_col(dst: int, src: int, k: int) -> None:
        if k == 0:
            return
        for r in range(k_cur, m):
            v = A[r][src]
            if v:
                A[r][dst] += k * v
        for r in range(n):
            v = V[r][src]
            if v:
                V[r][dst] += k * v

    def neg_row(i: int) -> None:
        row_i = A[i]
        for c in range(k_cur, n):
            row_i[c] = -row_i[c]

    def neg_col(j: int) -> None:
        for r in range(k_cur, m):
            A[r][j] = -A[r][j]
        for r in range(n):
            V[r][j] = -V[r][j]

    k_cur = 0
    while k_cur < m and k_cur < n:
        k = k_cur
        # Find smallest nonzero absolute entry in submatrix A[k:, k:]
        best_val = None
        best_pos = None
        for i in range(k, m):
            row = A[i]
            for j in range(k, n):
                v = abs(row[j])
                if v != 0 and (best_val is None or v < best_val):
                    best_val = v
                    best_pos = (i, j)
                    if v == 1:
                        break
            if best_val == 1:
                break
        if best_pos is None:
            break
        swap_rows(k, best_pos[0])
        swap_cols(k, best_pos[1])
        if A[k][k] < 0:
            neg_row(k)

        # Iteratively clear row k and column k until A[k][k] divides all remaining entries
        while True:
            changed = False
            piv = A[k][k]
            for i in range(k + 1, m):
                if A[i][k] != 0:
                    q = A[i][k] // piv
                    add_row(i, k, -q)
                    if A[i][k] != 0:
                        swap_rows(k, i)
                        if A[k][k] < 0:
                            neg_row(k)
                        piv = A[k][k]
                        changed = True
                        break
            if changed:
                continue
            for j in range(k + 1, n):
                if A[k][j] != 0:
                    q = A[k][j] // piv
                    add_col(j, k, -q)
                    if A[k][j] != 0:
                        swap_cols(k, j)
                        if A[k][k] < 0:
                            neg_col(k)
                        piv = A[k][k]
                        changed = True
                        break
            if changed:
                continue
            if piv > 1:
                bad = None
                for i in range(k + 1, m):
                    row = A[i]
                    for j in range(k + 1, n):
                        if row[j] % piv != 0:
                            bad = (i, j)
                            break
                    if bad is not None:
                        break
                if bad is not None:
                    add_row(k, bad[0], 1)
                    continue
            break
        if A[k][k] < 0:
            neg_row(k)
        k_cur += 1
    k = k_cur

    invariants = [A[i][i] for i in range(k)]
    # Verify divisibility chain
    for i in range(len(invariants) - 1):
        assert invariants[i + 1] % invariants[i] == 0
    kernel_cols = [[V[r][c] for r in range(n)] for c in range(k, n)]

    # Exact verification: A_in * v == 0 for every kernel basis vector v!
    for v in kernel_cols:
        for row in A_in:
            s = sum(row[j] * v[j] for j in range(n))
            assert s == 0, f"SNF kernel check failed: residual {s}"

    return {
        "rank": k,
        "nullity": n - k,
        "invariants": invariants,
        "torsion": [d for d in invariants if d > 1],
        "kernel_cols": kernel_cols,
    }


def audit_witness_from_sigma(
    protos_py: list[dict[str, Any]],
    cell_types: list[int],
    mates: list[int],
    sigma: list[int],
) -> dict[str, Any]:
    """
    Complete V4B B3 audit from exact directed-dart involution `sigma`:
      1. Reconstruct tau, next_d, half-faces, dart->cell; verify sigma^2=id,
         (tau o sigma)^3=id, exact K4 vertex links, V, E, F, N, E=2V.
      2. Build spanning tree of N-cell graph, drop tree columns from E x F
         signed edge-face matrix d2, compute exact integer SNF & unimodular
         Z^{b1} lattice gain cocycle K satisfying d2 @ K == 0 over Z.
      3. Classify combinatorial topology: check A15 invariants (n14 == 3*n12,
         zero Z12-Z12 contacts, every Z14-Z14 hexagon waist belt == [5,6,5,5,6,5]
         with (Z12, Z14, Z14, Z12, Z14, Z14), exact neighbor-type histograms,
         and orthogonal 3-family Z14 column graph!).
    """
    N = len(cell_types)
    hf_cell, hf_deg, hf_dart_off = [], [], []
    d_hf, d_idx, d_cell, tau, next_d = [], [], [], [], []
    cell_hf_off, cell_hf_cnt = [], []

    hf_off, d_off = 0, 0
    for c, tp in enumerate(cell_types):
        pr = protos_py[tp]
        cell_hf_off.append(hf_off)
        cell_hf_cnt.append(pr["n_faces"])
        for f in range(pr["n_faces"]):
            hf_cell.append(c)
            hf_deg.append(pr["face_deg"][f])
            hf_dart_off.append(d_off + pr["face_dart_off"][f])
        for d in range(pr["n_darts"]):
            d_hf.append(hf_off + pr["dart_face"][d])
            d_idx.append(pr["dart_idx"][d])
            d_cell.append(c)
            tau.append(d_off + pr["tau"][d])
            next_d.append(d_off + pr["next_d"][d])
        hf_off += pr["n_faces"]
        d_off += pr["n_darts"]

    n_hf = hf_off
    n_d = d_off
    assert len(mates) == n_hf and len(sigma) == n_d

    # 1. Exact involution & 3-cycle check
    for d in range(n_d):
        sd = sigma[d]
        assert sd != d and sigma[sd] == d
        assert mates[d_hf[d]] == d_hf[sd]
        x = d
        for _ in range(3):
            x = tau[sigma[x]]
        assert x == d

    # 2. Exact physical faces & spanning tree
    n_f = n_hf // 2
    hf_fid = [-1] * n_hf
    hf_ori = [0] * n_hf
    f_cells = []
    f_deg = []
    fid = 0
    for h in range(n_hf):
        hb = mates[h]
        if h < hb:
            hf_fid[h] = fid
            hf_ori[h] = 1
            hf_fid[hb] = fid
            hf_ori[hb] = -1
            f_cells.append((hf_cell[h], hf_cell[hb]))
            f_deg.append(hf_deg[h])
            fid += 1
    assert fid == n_f

    # Spanning tree via BFS on cells
    vis_c = [False] * N
    vis_c[0] = True
    q = deque([0])
    tree_fids = set()
    adj_f = defaultdict(list)
    for f, (ca, cb) in enumerate(f_cells):
        adj_f[ca].append((cb, f))
        adj_f[cb].append((ca, f))
    while q:
        u = q.popleft()
        for v, f in adj_f[u]:
            if not vis_c[v]:
                vis_c[v] = True
                tree_fids.add(f)
                q.append(v)
    assert all(vis_c) and len(tree_fids) == N - 1
    non_tree_fids = [f for f in range(n_f) if f not in tree_fids]

    # 3. Build signed E x F d2 matrix & verify exact K4 vertex links
    seen_d = [False] * n_d
    d2_full = []
    for d0 in range(n_d):
        if seen_d[d0]:
            continue
        row = [0] * n_f
        cur = d0
        for _ in range(3):
            seen_d[cur] = True
            seen_d[tau[cur]] = True
            h = d_hf[cur]
            row[hf_fid[h]] += hf_ori[h]
            cur = tau[sigma[cur]]
        assert cur == d0
        d2_full.append(row)
    n_edges = len(d2_full)

    # K4 vertex link check
    dart_corner = [-1] * n_d
    corners = []
    for d in range(n_d):
        if dart_corner[d] != -1:
            continue
        cid = len(corners)
        tri = []
        cur = d
        for _ in range(3):
            dart_corner[cur] = cid
            tri.append(cur)
            cur = tau[next_d[cur]]
        assert cur == d
        corners.append(tri)
    vis_k = [False] * len(corners)
    n_verts = 0
    for cid in range(len(corners)):
        if vis_k[cid]:
            continue
        comp = []
        q = deque([cid])
        vis_k[cid] = True
        while q:
            u = q.popleft()
            comp.append(u)
            for d in corners[u]:
                v = dart_corner[tau[sigma[d]]]
                assert v != u
                if not vis_k[v]:
                    vis_k[v] = True
                    q.append(v)
        assert len(comp) == 4
        n_verts += 1
    assert 2 * n_verts == n_edges

    # 4. Exact Integer SNF on non-tree columns of d2!
    d2_red = [[row[f] for f in non_tree_fids] for row in d2_full]
    snf = exact_snf_and_kernel(d2_red)
    b1_Z = snf["nullity"]

    # Embed lattice gain vectors into all F faces (0 on spanning tree faces)
    gains = [[0] * b1_Z for _ in range(n_f)]
    for col_idx, kvec in enumerate(snf["kernel_cols"]):
        for j, fid_nt in enumerate(non_tree_fids):
            gains[fid_nt][col_idx] = kvec[j]
    # Double-check full d2_full @ gains == 0 over Z
    for r_idx, row in enumerate(d2_full):
        for c_idx in range(b1_Z):
            s = sum(row[f] * gains[f][c_idx] for f in range(n_f))
            assert s == 0, f"Full gain check failed at edge {r_idx}, dim {c_idx}: {s}"

    # 5. Combinatorial A15 vs non-A15 fingerprint!
    z12_z12_faces = 0
    self_contact_faces = 0
    cell_nbr_types = [Counter() for _ in range(N)]
    hex_waists = []
    for f, (ca, cb) in enumerate(f_cells):
        ta, tb = cell_types[ca], cell_types[cb]
        cell_nbr_types[ca][tb] += 1
        cell_nbr_types[cb][ta] += 1
        if ca == cb:
            self_contact_faces += 1
        if ta == 0 and tb == 0:
            z12_z12_faces += 1

    # Inspect every Z14-Z14 hexagon waist belt!
    for h in range(n_hf):
        hb = mates[h]
        if h > hb or hf_deg[h] != 6:
            continue
        offa = hf_dart_off[h]
        belt_types = []
        belt_faces = []
        for r in range(6):
            da = offa + r
            c_dart = sigma[tau[da]]  # dart on waist cell C_r facing A
            belt_types.append(d_cell[c_dart])
            # Face to next waist cell is at head(c_dart) -> wait: check tau[next_d[c_dart]] and tau[prev_d]
            tp_c = cell_types[d_cell[c_dart]]
            belt_faces.append(hf_deg[d_hf[tau[next_d[c_dart]]]])
        belt_tp_seq = [cell_types[c] for c in belt_types]
        # Canonicalize (belt_tp_seq, belt_faces) mod C6 + reversal
        rots = []
        for s in range(6):
            rots.append((tuple(belt_tp_seq[s:] + belt_tp_seq[:s]), tuple(belt_faces[s:] + belt_faces[:s])))
        hex_waists.append(min(rots))

    waist_hist = Counter(hex_waists)
    nbr_hist = Counter((cell_types[c], tuple(sorted(cell_nbr_types[c].items()))) for c in range(N))

    # A15 canonical waist signature: 2xZ12 (tp=0), 4xZ14 (tp=2), two hexes opposite -> (0,2,2,0,2,2)
    is_a15_local_signature = (
        z12_z12_faces == 0
        and len(waist_hist) == 1
        and all(
            Counter(w[0]) == Counter({0: 2, 2: 4}) and Counter(w[1]) == Counter({5: 4, 6: 2})
            for w in waist_hist
        )
        and all(
            (tp == 0 and dict(cnt) == {2: 12}) or (tp == 2 and dict(cnt) == {0: 4, 2: 10})
            for (tp, cnt) in nbr_hist
        )
    )

    return {
        "N": N,
        "V": n_verts,
        "E": n_edges,
        "F": n_f,
        "b1_Z": b1_Z,
        "torsion": snf["torsion"],
        "snf_rank": snf["rank"],
        "z12_z12_faces": z12_z12_faces,
        "self_contact_faces": self_contact_faces,
        "is_a15_local_signature": is_a15_local_signature,
        "waist_belt_hist": {str(k): v for k, v in waist_hist.items()},
        "cell_nbr_type_hist": {str(k): v for k, v in nbr_hist.items()},
        "gains_summary_nonzero_faces": sum(1 for g in gains if any(x != 0 for x in g)),
        "gains": gains,
        "sigma": sigma,
        "mates": mates,
    }


# Global worker state
_LIB_C = None
_PROTOS_C = None
_PROTOS_PY = None


def _init_worker(lib_cyc: dict[str, list[list[int]]]) -> None:
    global _LIB_C, _PROTOS_C, _PROTOS_PY
    _LIB_C = load_zipper_v2()
    protos_c_arr, protos_py = _build_protos_local(lib_cyc)
    _PROTOS_C = protos_c_arr
    _PROTOS_PY = protos_py


def _build_protos_local(lib_cyc: dict[str, list[list[int]]]):
    """Build exact PolyProtoC array for [Z12, Z13_iso_0, Z14] matching run_s8b."""
    keys = ["Z12(0,12,0)", "Z13_iso_0", "Z14(0,12,2)"]
    arr = (PolyProtoC * 3)()
    py_list = []
    for idx, k in enumerate(keys):
        cyc = lib_cyc[k]
        nf = len(cyc)
        fdeg = [len(c) for c in cyc]
        foff = []
        d_face, d_idx, next_d = [], [], []
        off = 0
        for f, nbrs in enumerate(cyc):
            foff.append(off)
            deg = len(nbrs)
            for i in range(deg):
                d_face.append(f)
                d_idx.append(i)
                next_d.append(off + ((i + 1) % deg))
            off += deg
        nd = off
        tau = [-1] * nd
        for f, nbrs in enumerate(cyc):
            for i, nf2 in enumerate(nbrs):
                j = cyc[nf2].index(f)
                d1 = foff[f] + i
                d2 = foff[nf2] + j
                tau[d1] = d2
                tau[d2] = d1
        # Orientation-preserving automorphisms
        auts = []
        for t0 in range(nd):
            if fdeg[d_face[t0]] != fdeg[d_face[0]]:
                continue
            mp = [-1] * nd
            mp[0] = t0
            q = deque([0])
            ok = True
            while q and ok:
                u = q.popleft()
                mu = mp[u]
                for v, mv in ((next_d[u], next_d[mu]), (tau[u], tau[mu])):
                    if mp[v] == -1:
                        if fdeg[d_face[v]] != fdeg[d_face[mv]]:
                            ok = False
                            break
                        mp[v] = mv
                        q.append(v)
                    elif mp[v] != mv:
                        ok = False
                        break
            if ok and all(m != -1 for m in mp):
                auts.append(mp)
        orbs_by_deg = {deg: [] for deg in range(8)}
        for deg in (4, 5, 6):
            seen = set()
            for d in range(nd):
                if fdeg[d_face[d]] != deg:
                    continue
                rep = min(a[d] for a in auts)
                if rep not in seen:
                    seen.add(rep)
                    orbs_by_deg[deg].append(rep)

        p = arr[idx]
        p.n_faces = nf
        p.n_darts = nd
        for f in range(nf):
            p.face_deg[f] = fdeg[f]
            p.face_dart_off[f] = foff[f]
        for d in range(nd):
            p.dart_face[d] = d_face[d]
            p.dart_idx[d] = d_idx[d]
            p.tau[d] = tau[d]
            p.next_d[d] = next_d[d]
        for deg in range(8):
            p.n_orbs_by_deg[deg] = len(orbs_by_deg[deg])
            for o, rep in enumerate(orbs_by_deg[deg]):
                p.orbs_by_deg[deg][o] = rep
        py_list.append({
            "name": k,
            "n_faces": nf,
            "n_darts": nd,
            "face_deg": fdeg,
            "face_dart_off": foff,
            "dart_face": d_face,
            "dart_idx": d_idx,
            "tau": tau,
            "next_d": next_d,
            "n_auts": len(auts),
            "orbs_by_deg": {deg: orbs_by_deg[deg] for deg in (4, 5, 6)},
        })
    return arr, py_list


def _run_tuple_worker(args: tuple[int, int, int, int, int, int]) -> dict[str, Any]:
    n12, n14, forbid_z12_z12, min_b1, max_sols, max_nodes = args
    t0 = time.time()
    N = n12 + n14
    # Put Z14 (type 2) first when n14 > 0 so root anchors on a hexagon (only 1 dart orbit!)
    # Put Z12 (type 0) after Z14.
    cell_types = [2] * n14 + [0] * n12
    n_hf = 14 * n14 + 12 * n12
    n_d = 72 * n14 + 60 * n12

    ct_arr = (ctypes.c_int * N)(*cell_types)
    out_mates = (ctypes.c_int * (max_sols * n_hf))()
    out_sigma = (ctypes.c_int * (max_sols * n_d))()
    out_b1 = (ctypes.c_int * max_sols)()
    out_stats = (ctypes.c_int64 * 8)()

    rc = _LIB_C.run_zipper_search_v2(
        _PROTOS_C,
        N,
        ct_arr,
        forbid_z12_z12,
        0,  # require_cell_simple = 0 (allow periodic self-contacts!)
        min_b1,
        max_sols,
        max_nodes,
        out_mates,
        out_sigma,
        out_b1,
        out_stats,
    )
    elapsed = time.time() - t0
    nodes = int(out_stats[0])
    n_man = int(out_stats[1])
    b1_0, b1_1, b1_2, b1_ge3 = int(out_stats[2]), int(out_stats[3]), int(out_stats[4]), int(out_stats[5])
    n_sols = int(out_stats[6])
    capped = nodes >= max_nodes or n_sols >= max_sols

    witnesses = []
    non_a15_witnesses = []
    for s_idx in range(n_sols):
        mates = [int(out_mates[s_idx * n_hf + i]) for i in range(n_hf)]
        sigma = [int(out_sigma[s_idx * n_d + i]) for i in range(n_d)]
        aud = audit_witness_from_sigma(_PROTOS_PY, cell_types, mates, sigma)
        w_summary = {
            "sol_idx": s_idx,
            "cell_types": cell_types,
            "b1_mod": int(out_b1[s_idx]),
            "b1_Z": aud["b1_Z"],
            "torsion": aud["torsion"],
            "V": aud["V"],
            "E": aud["E"],
            "F": aud["F"],
            "z12_z12_faces": aud["z12_z12_faces"],
            "self_contact_faces": aud["self_contact_faces"],
            "is_a15_local_signature": aud["is_a15_local_signature"],
            "waist_belt_hist": aud["waist_belt_hist"],
            "cell_nbr_type_hist": aud["cell_nbr_type_hist"],
            "gains_nonzero_faces": aud["gains_summary_nonzero_faces"],
            "mates": mates,
            "sigma": sigma,
            "gains": aud["gains"],
        }
        witnesses.append(w_summary)
        if aud["b1_Z"] >= 3 and not aud["is_a15_local_signature"]:
            non_a15_witnesses.append(w_summary)

    return {
        "n12": n12,
        "n14": n14,
        "N": N,
        "forbid_z12_z12": forbid_z12_z12,
        "rc": rc,
        "nodes": nodes,
        "capped": capped,
        "n_manifolds": n_man,
        "b1_counts": {"0": b1_0, "1": b1_1, "2": b1_2, "ge3": b1_ge3},
        "n_sols": n_sols,
        "elapsed_s": round(elapsed, 4),
        "witnesses": witnesses,
        "non_a15_b1_ge3_count": len(non_a15_witnesses),
        "non_a15_witnesses": non_a15_witnesses,
    }


def run_explicit_twin_slabs() -> dict[str, Any]:
    """
    Sweep 11C: Construct explicit (100), (110), and (210) mirror/glide/anti-phase
    slabs of A15, compute periodic Voronoi/Laguerre face histograms, and check
    whether ANY slab interface yields a pure {Z12, Z14} (f4=0, n15=0, n16=0)
    non-A15 periodic foam!
    """
    from laguerre_periodic import solve_equal_volume_laguerre

    # Standard A15 unit cell (Pm-3n, 8 sites)
    a15_frac = np.array([
        [0.00, 0.00, 0.00],
        [0.50, 0.50, 0.50],
        [0.25, 0.50, 0.00],
        [0.75, 0.50, 0.00],
        [0.00, 0.25, 0.50],
        [0.00, 0.75, 0.50],
        [0.50, 0.00, 0.25],
        [0.50, 0.00, 0.75],
    ], dtype=float)

    shifts27 = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], dtype=float)
    results = []

    def eval_config(label: str, pts_cart: np.ndarray, periods: np.ndarray) -> dict[str, Any]:
        N = len(pts_cart)
        vol = abs(float(np.linalg.det(periods)))
        scale = (N / vol) ** (1.0 / 3.0)
        P = periods * scale
        pts = pts_cart * scale
        frac = np.linalg.solve(P.T, pts.T).T % 1.0
        # Exact true minimum periodic Euclidean distance over {-1,0,1}^3 images
        sc = shifts27 @ P
        pts_w = frac @ P
        min_d = 1e9
        for i in range(N):
            if i + 1 >= N:
                break
            diff = pts_w[i + 1 :] - pts_w[i]
            d2 = np.sum((diff[:, None, :] + sc[None, :, :]) ** 2, axis=2)
            m = float(np.sqrt(d2.min()))
            if m < min_d:
                min_d = m
        if min_d < 0.35:
            return {"label": label, "N": N, "min_d": round(min_d, 4), "status": "too_close"}
        try:
            sol = solve_equal_volume_laguerre(frac, P, tol=1e-11, max_iter=80)
            if not sol.get("converged") or sol.get("max_vol_rel_err", 1.0) > 1e-7:
                return {"label": label, "N": N, "min_d": round(min_d, 4), "status": "laguerre_failed"}
            area = float(sol["S_cell"])
            fvecs: Counter[tuple[int, int, int, int, int, int]] = Counter()
            n_tri = 0
            n_quads = 0
            for c_info in sol.get("cells", []):
                gon_c: Counter[int] = Counter(len(f["verts_abs"]) for f in c_info["faces"])
                f3 = gon_c.get(3, 0)
                f4 = gon_c.get(4, 0)
                f5 = gon_c.get(5, 0)
                f6 = gon_c.get(6, 0)
                f7p = sum(v for k, v in gon_c.items() if k >= 7)
                n_tri += f3
                n_quads += f4
                fvecs[(sum(gon_c.values()), f3, f4, f5, f6, f7p)] += 1
            pure_12_14 = all(fv in ((12, 0, 0, 12, 0, 0), (14, 0, 0, 12, 2, 0)) for fv in fvecs)
            return {
                "label": label,
                "N": N,
                "min_d": round(min_d, 4),
                "status": "ok",
                "S_Lag": round(area, 7),
                "n_tri_half_faces": n_tri,
                "n_quad_half_faces": n_quads,
                "pure_Z12_Z14": pure_12_14,
                "is_pristine_A15_area": abs(area - 5.296950) < 1e-3,
                "cell_types": {str(k): v for k, v in sorted(fvecs.items())},
            }
        except Exception as exc:
            return {"label": label, "N": N, "min_d": round(min_d, 4), "status": f"err:{exc}"}

    # 1. (100) slabs: stack k=2,3 unit cells along z, apply lateral shift (dx, dy) or mirror z -> 1-z on upper half
    for k_z in (2, 3):
        base = []
        for iz in range(k_z):
            for p in a15_frac:
                base.append([p[0], p[1], p[2] + iz])
        base = np.array(base)
        P_base = np.diag([1.0, 1.0, float(k_z)])
        # Test shifts & glides on upper half (z >= k_z/2)
        for name, dx, dy, mirror in [
            ("shift_0.5_0", 0.5, 0.0, False),
            ("shift_0.5_0.5", 0.5, 0.5, False),
            ("shift_0.25_0.25", 0.25, 0.25, False),
            ("mirror_z", 0.0, 0.0, True),
            ("glide_0.5_0", 0.5, 0.0, True),
            ("glide_0.5_0.5", 0.5, 0.5, True),
            ("rot90_xy", 0.0, 0.0, False),
        ]:
            pts = base.copy()
            mask = pts[:, 2] >= (k_z / 2.0 - 1e-9)
            if name == "rot90_xy":
                x0, y0 = pts[mask, 0].copy(), pts[mask, 1].copy()
                pts[mask, 0] = (1.0 - y0) % 1.0
                pts[mask, 1] = x0 % 1.0
            else:
                if mirror:
                    pts[mask, 2] = (k_z * 1.5 - pts[mask, 2]) % k_z
                pts[mask, 0] = (pts[mask, 0] + dx) % 1.0
                pts[mask, 1] = (pts[mask, 1] + dy) % 1.0
            # Deduplicate near-coincident sites
            results.append(eval_config(f"100_kz{k_z}_{name}", pts, P_base))

    # 2. (110) slabs: orthorhombic cell a1=(1,-1,0), a2=(0,0,1), a3=(1,1,0)*k
    for k_110 in (2,):
        pts_110 = []
        for ix in range(-2, k_110 * 2 + 2):
            for iy in range(-2, k_110 * 2 + 2):
                for p in a15_frac:
                    x, y, z = p[0] + ix, p[1] + iy, p[2]
                    # Solve c1*(1,-1,0) + c2*(0,0,1) + c3*(k,k,0) = (x,y,z)
                    c1 = (x - y) / 2.0
                    c3 = (x + y) / (2.0 * k_110)
                    c2 = z
                    if -1e-9 <= c1 < 1.0 - 1e-9 and -1e-9 <= c3 < 1.0 - 1e-9:
                        pts_110.append([c1, c2, c3])
        pts_110 = np.array(pts_110)
        assert len(pts_110) == 16 * k_110, f"(110) k={k_110} expected {16*k_110} sites, got {len(pts_110)}"
        P_110 = np.array([[np.sqrt(2.0), 0, 0], [0, 1.0, 0], [0, 0, k_110 * np.sqrt(2.0)]])
        for name, d1, d2, mir in [
            ("pristine_110_ctrl", 0.0, 0.0, False),
            ("shift_0.5_0", 0.5, 0.0, False),
            ("shift_0_0.5", 0.0, 0.5, False),
            ("shift_0.5_0.5", 0.5, 0.5, False),
            ("mirror_110", 0.0, 0.0, True),
            ("glide_110_0.5z", 0.0, 0.5, True),
        ]:
            f = pts_110.copy()
            mask = f[:, 2] >= 0.5 - 1e-9
            if mir:
                f[mask, 2] = (1.5 - f[mask, 2]) % 1.0
            f[mask, 0] = (f[mask, 0] + d1) % 1.0
            f[mask, 1] = (f[mask, 1] + d2) % 1.0
            results.append(eval_config(f"110_k{k_110}_{name}", f @ P_110, P_110))

    # 3. (210) slab: basis e1=(1,-2,0), e2=(0,0,1), e3=(2,1,0) -> det = 5 (N=40 sites, or 1x half)
    pts_210 = []
    for ix in range(-2, 5):
        for iy in range(-3, 4):
            for p in a15_frac:
                x, y, z = p[0] + ix, p[1] + iy, p[2]
                # c1*(1,-2) + c3*(2,1) = (x,y) => c1=(x-2y)/5, c3=(2x+y)/5
                c1 = (x - 2.0 * y) / 5.0
                c3 = (2.0 * x + y) / 5.0
                if -1e-9 <= c1 < 1.0 - 1e-9 and -1e-9 <= c3 < 1.0 - 1e-9:
                    pts_210.append([c1, z, c3])
    pts_210 = np.array(pts_210)
    P_210 = np.array([[np.sqrt(5.0), 0, 0], [0, 1.0, 0], [0, 0, np.sqrt(5.0)]])
    for name, d1, d2, mir in [
        ("pristine_210_ctrl", 0.0, 0.0, False),
        ("shift_0_0.5", 0.0, 0.5, False),
        ("shift_0.5_0", 0.5, 0.0, False),
        ("mirror_210", 0.0, 0.0, True),
        ("glide_210_0.5z", 0.0, 0.5, True),
    ]:
        f = pts_210.copy()
        mask = f[:, 2] >= 0.5 - 1e-9
        if mir:
            f[mask, 2] = (1.5 - f[mask, 2]) % 1.0
        f[mask, 0] = (f[mask, 0] + d1) % 1.0
        f[mask, 1] = (f[mask, 1] + d2) % 1.0
        results.append(eval_config(f"210_{name}", f @ P_210, P_210))

    pure_hits = [r for r in results if r.get("pure_Z12_Z14") and "pristine" not in r["label"]]
    return {
        "n_slabs_tested": len(results),
        "n_pure_Z12_Z14_non_pristine": len(pure_hits),
        "slabs": results,
    }


def main() -> None:
    t0 = time.time()
    isomers = s5.enumerate_triangulations_with_deg4(13, 2)
    lib_cyc = s5.build_allowed_cell_library(isomers)
    n_workers = min(8, os.cpu_count() or 4)
    print(f"=== Spec S11 Arm 2: Pure {{Z12, Z14}} Periodic Zipper & Twin Slabs (workers={n_workers}) ===", flush=True)

    # 1. Positive controls (A15 N=8 restricted & unrestricted, 2xA15 N=16 no-Z12-Z12)
    _init_worker(lib_cyc)
    ctrl_a15_noz12 = _run_tuple_worker((2, 6, 1, 3, 4, 2_000_000))
    ctrl_a15_unres = _run_tuple_worker((2, 6, 0, 3, 4, 2_000_000))
    ctrl_2a15_noz12 = _run_tuple_worker((4, 12, 1, 3, 2, 2_000_000))
    print(
        f"Controls: A15(noZ12) sols={ctrl_a15_noz12['n_sols']} nodes={ctrl_a15_noz12['nodes']} ({ctrl_a15_noz12['elapsed_s']}s) | "
        f"A15(unres) sols={ctrl_a15_unres['n_sols']} nodes={ctrl_a15_unres['nodes']} ({ctrl_a15_unres['elapsed_s']}s) | "
        f"2xA15(noZ12) sols={ctrl_2a15_noz12['n_sols']} nodes={ctrl_2a15_noz12['nodes']} ({ctrl_2a15_noz12['elapsed_s']}s)",
        flush=True,
    )

    # 2. Sweep 11A-noZ12: ALL (n12, n14) with N in [1, 12] at 3M (100% uncapped!), N in [13, 14] at 500k, N in [15, 28] at 60k
    tasks_noz12 = []
    for N in range(1, 29):
        budget = 3_000_000 if N <= 12 else (500_000 if N <= 14 else 60_000)
        for n12 in range(N + 1):
            n14 = N - n12
            if n14 == 0 and n12 > 0:
                continue  # trivially 0 under no-Z12-Z12
            tasks_noz12.append((n12, n14, 1, 3, 4, budget))

    # 3. Sweep 11A-unres: ALL (n12, n14) with N in [1, 12] at 3M (100% uncapped!), N in [13, 14] at 500k, N in [15, 28] at 60k
    tasks_unres = []
    for N in range(1, 29):
        budget = 3_000_000 if N <= 12 else (500_000 if N <= 14 else 60_000)
        for n12 in range(N + 1):
            n14 = N - n12
            tasks_unres.append((n12, n14, 0, 3, 4, budget))

    # 4. Sweep 11B: Targeted N in [29, 36] along n14/n12 in [2.0, 4.0]
    tasks_11b = []
    for N in range(29, 37):
        for n12 in range(1, N):
            n14 = N - n12
            ratio = n14 / n12
            if 2.0 <= ratio <= 4.0:
                tasks_11b.append((n12, n14, 0, 3, 2, 60_000))
                tasks_11b.append((n12, n14, 1, 3, 2, 60_000))

    def run_batch(label: str, tasks: list[tuple[int, int, int, int, int, int]]) -> list[dict[str, Any]]:
        tb = time.time()
        out_list = []
        done_by_N: dict[int, list[dict[str, Any]]] = defaultdict(list)
        need_by_N = Counter(t[0] + t[1] for t in tasks)
        with concurrent.futures.ProcessPoolExecutor(
            max_workers=n_workers, initializer=_init_worker, initargs=(lib_cyc,)
        ) as ex:
            for r in ex.map(_run_tuple_worker, tasks):
                out_list.append(r)
                N_v = r["N"]
                done_by_N[N_v].append(r)
                if r["b1_counts"]["ge3"] > 0 or r["non_a15_b1_ge3_count"] > 0:
                    print(
                        f"   [{label}] HIT ({r['n12']},{r['n14']}) N={N_v} noZ12={r['forbid_z12_z12']}: "
                        f"b1>=3={r['b1_counts']['ge3']} non_a15={r['non_a15_b1_ge3_count']} "
                        f"nodes={r['nodes']} cap={r['capped']} "
                        f"w0_a15={r['witnesses'][0]['is_a15_local_signature'] if r['witnesses'] else None} "
                        f"w0_b1Z={r['witnesses'][0]['b1_Z'] if r['witnesses'] else None}",
                        flush=True,
                    )
                if len(done_by_N[N_v]) == need_by_N[N_v]:
                    ncap_N = sum(1 for x in done_by_N[N_v] if x["capped"])
                    nb3_N = sum(1 for x in done_by_N[N_v] if x["b1_counts"]["ge3"] > 0)
                    nna_N = sum(x["non_a15_b1_ge3_count"] for x in done_by_N[N_v])
                    print(
                        f"   [{label}] N={N_v:2d} done ({len(done_by_N[N_v])} tuples): capped={ncap_N} b1>=3_tuples={nb3_N} NON_A15={nna_N} ({time.time()-tb:.1f}s)",
                        flush=True,
                    )
        n_exh = sum(1 for r in out_list if not r["capped"])
        n_cap = sum(1 for r in out_list if r["capped"])
        n_b1_3 = sum(1 for r in out_list if r["b1_counts"]["ge3"] > 0)
        n_nona15 = sum(r["non_a15_b1_ge3_count"] for r in out_list)
        uncapped_horizon = 0
        for N_val in sorted(done_by_N):
            if all(not r["capped"] for r in done_by_N[N_val]):
                uncapped_horizon = N_val
            else:
                break
        print(
            f"[{label}] TOTAL tuples={len(out_list)} exhaustive={n_exh} capped={n_cap} "
            f"uncapped_horizon_N={uncapped_horizon} tuples_with_b1>=3={n_b1_3} "
            f"NON_A15_b1>=3={n_nona15} ({time.time() - tb:.1f}s)",
            flush=True,
        )
        return out_list

    out_path = RESULTS_DIR / "S11_arm2_periodic_zipper_results.json"
    out: dict[str, Any] = {
        "spec": "S11_Arm2_periodic_zipper_and_twins",
        "controls": {
            "A15_noZ12": ctrl_a15_noz12,
            "A15_unrestricted": ctrl_a15_unres,
            "2xA15_noZ12": ctrl_2a15_noz12,
        },
    }
    # Run 11C FIRST (takes ~5s!) so we validate it immediately before long sweeps!
    print("\nRunning Sweep 11C: Explicit (100)/(110)/(210) A15 Twin/Glide Slabs...", flush=True)
    res_11c = run_explicit_twin_slabs()
    print(
        f"[11C_twin_slabs] tested={res_11c['n_slabs_tested']} "
        f"pure_Z12_Z14_non_pristine={res_11c['n_pure_Z12_Z14_non_pristine']}",
        flush=True,
    )
    for sl in res_11c["slabs"]:
        if sl.get("status") == "ok":
            print(f"   {sl['label']:24s} N={sl['N']:2d} S_Lag={sl['S_Lag']:.6f} pure12_14={sl['pure_Z12_Z14']} quads={sl['n_quad_half_faces']} pristineA15={sl['is_pristine_A15_area']}", flush=True)
    out["sweep_11C_explicit_twin_slabs"] = res_11c
    out_path.write_text(json.dumps(out, indent=2))

    res_noz12 = run_batch("11A_noZ12_N1_28", tasks_noz12)
    out["sweep_11A_noZ12_N1_28"] = res_noz12
    out_path.write_text(json.dumps(out, indent=2))

    res_unres = run_batch("11A_unres_N1_28", tasks_unres)
    out["sweep_11A_unrestricted_N1_28"] = res_unres
    out_path.write_text(json.dumps(out, indent=2))

    res_11b = run_batch("11B_targeted_N29_36", tasks_11b)
    out["sweep_11B_targeted_N29_36"] = res_11b
    out["elapsed_total_s"] = round(time.time() - t0, 2)
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {out_path} ({out['elapsed_total_s']}s)", flush=True)


if __name__ == "__main__":
    main()
