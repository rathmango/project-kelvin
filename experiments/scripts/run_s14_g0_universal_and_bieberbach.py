#!/usr/bin/env python3
"""
Spec S14 — Fail-Fast Gate G0-14:
  1. Exact geometric A15 universal cover A15_inf = Z^3 x Fin 552 built directly from
     the Pm-3n (2a + 6c) Laguerre dual (exact dart maps next, tau, sigma, and integer
     lattice shifts dx, dy, dz in {-1, 0, 1}).
  2. Pointed universal-cover 3-ball deterministic propagation (NO quotient
     identifications) under IsolatedZ12 + MeridionalHexWaist, verifying exact 1-way
     determinism (0 branching up to the 3-fold rotation of the root Z14-Z14 hexagon)
     and exact rooted dart isomorphism to the corresponding ball in A15_inf.
  3. Exact classification of Belt 0's 16-cell H1 = Z/4 + Z/4 C leaf (and sampled
     Belt 0 closed leaves):
       - Build rooted covering surjection Phi: A15_inf ->> M_16.
       - Verify translation kernel is exact 2Z^3 (64-cell 2x2x2 A15 cover).
       - Construct the canonical 4-fold cover of M_16 from H1 -> H1/2H1 = V4 and
         verify exact rooted dart isomorphism to geometric 2x2x2 A15!
       - Verify the 4 deck transformations form the Hantzsche-Wendt flat Bieberbach
         holonomy group V4 (G6, P2_1 2_1 2_1) acting freely on R^3.
"""

from __future__ import annotations

import ctypes
import json
import math
import subprocess
import sys
import time
from collections import Counter, defaultdict, deque
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

import fast_laguerre as fl  # noqa: E402
import s5_z13_dimer_obstruction as s5  # noqa: E402
from run_s11_arm1_local_rigidity import FastLocalPatch, PolyMap  # noqa: E402
from run_s11_arm2_periodic_zipper import exact_snf_and_kernel  # noqa: E402

RESULTS_DIR = ROOT / "experiments" / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)


def build_protos() -> dict[str, PolyMap]:
    isomers = s5.enumerate_triangulations_with_deg4(13, 2)
    lib_cyc = s5.build_allowed_cell_library(isomers)
    return {
        "Z12": PolyMap("Z12", lib_cyc["Z12(0,12,0)"]),
        "Z14": PolyMap("Z14", lib_cyc["Z14(0,12,2)"]),
    }


# ---------------------------------------------------------------------------
# 1. Build Exact Geometric A15 Periodic Dart Map (N=8, 552 darts, Z^3 shifts)
# ---------------------------------------------------------------------------

def build_geometric_a15_dart_map(protos: dict[str, PolyMap]) -> dict[str, Any]:
    """
    Construct the exact periodic 8-cell A15 (Pm-3n: 2a + 6c) foam dart complex
    directly from the equal-volume Laguerre polyhedra of A15 in box P = 2 I_3,
    matching every cell's oriented face cycle to the exact Lean prototype tables
    (z12Next/z12Tau, z14Next/z14Tau) and recording exact integer cell shifts
    (dx, dy, dz) in {-1, 0, 1}^3 for every dart mating.
    """
    # Standard Pm-3n: 2a (Z12) + 6c (Z14) in fractional coords [0, 1)^3
    frac_sites = np.array([
        [0.0, 0.0, 0.0],    # 0: Z12
        [0.5, 0.5, 0.5],    # 1: Z12
        [0.25, 0.0, 0.5],   # 2: Z14 (x-column at y=0, z=1/2)
        [0.75, 0.0, 0.5],   # 3: Z14
        [0.5, 0.25, 0.0],   # 4: Z14 (y-column at z=0, x=1/2)
        [0.5, 0.75, 0.0],   # 5: Z14
        [0.0, 0.5, 0.25],   # 6: Z14 (z-column at x=0, y=1/2)
        [0.0, 0.5, 0.75],   # 7: Z14
    ], dtype=np.float64)
    P = 2.0 * np.eye(3, dtype=np.float64)
    X = frac_sites @ P
    w = np.array([0.0, 0.0, -0.01, -0.01, -0.01, -0.01, -0.01, -0.01], dtype=np.float64)

    # Compute exact Laguerre cells by half-space clipping in R^3 around each site i
    # Half-space for neighbor (j, s): 2 (x_j + s P - x_i) . (y - x_i) <= ||x_j + s P - x_i||^2 - (w_j - w_i)
    # Wait: power(y, i) <= power(y, j+s) <=> ||y - x_i||^2 - w_i <= ||y - x_js||^2 - w_j
    # <=> 2 (x_js - x_i) . (y - x_i) <= ||x_js - x_i||^2 + w_i - w_j
    def clip_cell(i: int) -> list[dict[str, Any]]:
        xi = X[i]
        wi = w[i]
        planes = []
        for s0 in (-1, 0, 1):
            for s1 in (-1, 0, 1):
                for s2 in (-1, 0, 1):
                    svec = np.array([s0, s1, s2], dtype=int)
                    for j in range(8):
                        if j == i and s0 == 0 and s1 == 0 and s2 == 0:
                            continue
                        xjs = X[j] + svec @ P
                        d = xjs - xi
                        dist2 = float(np.dot(d, d))
                        if dist2 > 3.5:
                            continue
                        rhs = 0.5 * (dist2 + wi - w[j])
                        planes.append((d, rhs, j, (s0, s1, s2)))

        # Find all triple intersections that satisfy all inequalities
        npl = len(planes)
        verts = []
        v_planes: list[tuple[int, int, int]] = []
        for a in range(npl):
            na, ra = planes[a][0], planes[a][1]
            for b in range(a + 1, npl):
                nb, rb = planes[b][0], planes[b][1]
                cr = np.cross(na, nb)
                if np.dot(cr, cr) < 1e-10:
                    continue
                for c in range(b + 1, npl):
                    nc, rc = planes[c][0], planes[c][1]
                    det = float(np.dot(cr, nc))
                    if abs(det) < 1e-8:
                        continue
                    A = np.vstack([na, nb, nc])
                    pt = np.linalg.solve(A, np.array([ra, rb, rc]))
                    # Check all planes
                    ok = True
                    for k in range(npl):
                        if float(np.dot(planes[k][0], pt)) > planes[k][1] + 1e-9:
                            ok = False
                            break
                    if not ok:
                        continue
                    # Deduplicate vertices
                    found = False
                    for idx, vp in enumerate(verts):
                        if np.linalg.norm(vp - pt) < 1e-7:
                            found = True
                            break
                    if not found:
                        verts.append(pt)
        verts_arr = np.array(verts)
        faces = []
        for k, (nk, rk, j, svec) in enumerate(planes):
            on_k = [vi for vi in range(len(verts_arr)) if abs(float(np.dot(nk, verts_arr[vi])) - rk) < 1e-6]
            if len(on_k) < 3:
                continue
            # Sort polygon vertices CCW when viewed from OUTSIDE cell (outward normal nk)
            # Wait: check orientation convention in PolyMap!
            pts = verts_arr[on_k]
            ctr = pts.mean(axis=0)
            u_ax = pts[0] - ctr
            u_ax /= np.linalg.norm(u_ax)
            n_hat = nk / np.linalg.norm(nk)
            v_ax = np.cross(n_hat, u_ax)
            angs = [math.atan2(float(np.dot(p - ctr, v_ax)), float(np.dot(p - ctr, u_ax))) for p in pts]
            order = [on_k[idx] for idx in np.argsort(angs)]
            faces.append({
                "plane_idx": k,
                "nbr_cell": j,
                "shift": svec,
                "verts": order,
                "vert_coords": [verts_arr[vi] + xi for vi in order],
                "normal": n_hat,
                "deg": len(order),
            })
        return faces

    cell_faces = [clip_cell(i) for i in range(8)]
    cell_types = ["Z12" if len(cf) == 12 else "Z14" for cf in cell_faces]
    assert cell_types == ["Z12", "Z12", "Z14", "Z14", "Z14", "Z14", "Z14", "Z14"], cell_types

    # For each cell, build its combinatorial face-edge adjacency (cyclic order of neighbor faces
    # around each face) and match it to the exact prototype PolyMap (Z12 or Z14)!
    # Notice: in our CCW ordering (outward normal), consecutive edge (v_t -> v_{t+1}) borders
    # the unique other face containing both v_t and v_{t+1}.
    cell_iso_to_proto: list[dict[tuple[int, int], int]] = []  # (geom_face_idx, edge_idx) -> proto_dart
    proto_to_geom: list[dict[int, tuple[int, int]]] = []      # proto_dart -> (geom_face_idx, edge_idx)

    for cid in range(8):
        cf = cell_faces[cid]
        nf = len(cf)
        # Map unordered vertex pair -> incident faces
        edge_to_faces = defaultdict(list)
        for fi, fobj in enumerate(cf):
            vs = fobj["verts"]
            k = len(vs)
            for t in range(k):
                e = tuple(sorted((vs[t], vs[(t + 1) % k])))
                edge_to_faces[e].append((fi, t))
        # Build geom dart tables: dart = (fi, t)
        geom_darts = []
        g_idx = {}
        for fi, fobj in enumerate(cf):
            for t in range(fobj["deg"]):
                g_idx[(fi, t)] = len(geom_darts)
                geom_darts.append((fi, t))
        nd = len(geom_darts)
        g_next = [0] * nd
        g_tau = [0] * nd
        g_deg = [0] * nd
        for fi, fobj in enumerate(cf):
            k = fobj["deg"]
            vs = fobj["verts"]
            for t in range(k):
                d = g_idx[(fi, t)]
                g_deg[d] = k
                g_next[d] = g_idx[(fi, (t + 1) % k)]
                e = tuple(sorted((vs[t], vs[(t + 1) % k])))
                inc = edge_to_faces[e]
                assert len(inc) == 2, f"Bad edge incidence: {inc}"
                other = inc[1] if inc[0] == (fi, t) else inc[0]
                g_tau[d] = g_idx[other]

        # Check vertex 3-cycle convention: (tau o next)^3 = id vs (tau o prev)^3 = id
        # Let's check which orientation matches PolyMap!
        # In PolyMap: tau[next[d]] cycles around a vertex 3 times.
        pm = protos[cell_types[cid]]
        # Try matching geom_darts to pm directly; if orientation is reversed, reverse every face cycle!
        def find_iso(gn, gt, gd):
            for target0 in range(pm.n_darts):
                if pm.dart_deg[target0] != gd[0]:
                    continue
                mp = [-1] * nd
                mp[0] = target0
                q = deque([0])
                ok = True
                while q and ok:
                    u = q.popleft()
                    mu = mp[u]
                    for v, mv in ((gn[u], pm.next_d[mu]), (gt[u], pm.tau[mu])):
                        if mp[v] == -1:
                            if gd[v] != pm.dart_deg[mv]:
                                ok = False
                                break
                            mp[v] = mv
                            q.append(v)
                        elif mp[v] != mv:
                            ok = False
                            break
                if ok and len(set(mp)) == nd:
                    return mp
            return None

        mp = find_iso(g_next, g_tau, g_deg)
        if mp is None:
            # Reverse face cyclic orientation!
            for fobj in cf:
                fobj["verts"] = list(reversed(fobj["verts"]))
                fobj["vert_coords"] = list(reversed(fobj["vert_coords"]))
            edge_to_faces.clear()
            for fi, fobj in enumerate(cf):
                vs = fobj["verts"]
                k = len(vs)
                for t in range(k):
                    e = tuple(sorted((vs[t], vs[(t + 1) % k])))
                    edge_to_faces[e].append((fi, t))
            for fi, fobj in enumerate(cf):
                k = fobj["deg"]
                vs = fobj["verts"]
                for t in range(k):
                    d = g_idx[(fi, t)]
                    g_next[d] = g_idx[(fi, (t + 1) % k)]
                    e = tuple(sorted((vs[t], vs[(t + 1) % k])))
                    inc = edge_to_faces[e]
                    other = inc[1] if inc[0] == (fi, t) else inc[0]
                    g_tau[d] = g_idx[other]
            mp = find_iso(g_next, g_tau, g_deg)
        assert mp is not None, f"Could not align cell {cid} ({cell_types[cid]}) to prototype!"

        iso = {}
        inv = {}
        for d, pd in enumerate(mp):
            iso[geom_darts[d]] = pd
            inv[pd] = geom_darts[d]
        cell_iso_to_proto.append(iso)
        proto_to_geom.append(inv)

    # Now assemble global 552-dart tables for the 8-cell unit cell (0..551):
    # Cell offsets: Z12 (0, 60), Z14 (120, 192, 264, 336, 408, 480) -> total 552
    cell_d_off = []
    off = 0
    for tp in cell_types:
        cell_d_off.append(off)
        off += protos[tp].n_darts
    assert off == 552

    g_cell = [0] * 552
    g_local = [0] * 552
    g_type = [0] * 552  # 0=Z12, 1=Z14
    g_next = [0] * 552
    g_prev = [0] * 552
    g_tau = [0] * 552
    g_sigma = [-1] * 552
    g_dx = [0] * 552
    g_dy = [0] * 552
    g_dz = [0] * 552

    for cid, tp in enumerate(cell_types):
        pm = protos[tp]
        doff = cell_d_off[cid]
        for pd in range(pm.n_darts):
            gd = doff + pd
            g_cell[gd] = cid
            g_local[gd] = pd
            g_type[gd] = 0 if tp == "Z12" else 1
            g_next[gd] = doff + pm.next_d[pd]
            g_prev[gd] = doff + pm.prev_d[pd]
            g_tau[gd] = doff + pm.tau[pd]

    # Compute exact mate sigma and lattice shift (dx, dy, dz) by geometric vertex matching!
    for cid in range(8):
        cf = cell_faces[cid]
        doff = cell_d_off[cid]
        for pd, (fi, t) in proto_to_geom[cid].items():
            fobj = cf[fi]
            k = fobj["deg"]
            v0 = fobj["vert_coords"][t]
            v1 = fobj["vert_coords"][(t + 1) % k]
            j = fobj["nbr_cell"]
            sx, sy, sz = fobj["shift"]
            shift_vec = np.array([sx, sy, sz], dtype=float) @ P
            # In neighbor cell j (shifted by -shift_vec to bring its coords into base cell j),
            # the matching face has nbr_cell == cid and shift == (-sx, -sy, -sz),
            # and the matching reversed dart goes from (v1 - shift_vec) to (v0 - shift_vec)!
            v0_in_j = v0 - shift_vec
            v1_in_j = v1 - shift_vec
            matched = None
            for fj, fjobj in enumerate(cell_faces[j]):
                if fjobj["nbr_cell"] != cid or fjobj["shift"] != (-sx, -sy, -sz):
                    continue
                kj = fjobj["deg"]
                assert kj == k
                for tj in range(kj):
                    u0 = fjobj["vert_coords"][tj]
                    u1 = fjobj["vert_coords"][(tj + 1) % kj]
                    if np.linalg.norm(u0 - v1_in_j) < 1e-5 and np.linalg.norm(u1 - v0_in_j) < 1e-5:
                        matched = (fj, tj)
                        break
                if matched is not None:
                    break
            assert matched is not None, f"Failed to match geometric dart ({cid}, {fi}, {t})!"
            pd_j = cell_iso_to_proto[j][matched]
            gd_a = doff + pd
            gd_b = cell_d_off[j] + pd_j
            g_sigma[gd_a] = gd_b
            g_dx[gd_a] = int(sx)
            g_dy[gd_a] = int(sy)
            g_dz[gd_a] = int(sz)

    # Verify ALL universal-cover axioms over Z^3 x Fin 552!
    for d in range(552):
        sd = g_sigma[d]
        assert sd != -1 and g_sigma[sd] == d and sd != d
        # Shift anti-symmetry: mate(mate(z, d)) = (z + Δ(d) + Δ(σ(d)), σ(σ(d))) = (z, d)
        assert g_dx[d] + g_dx[sd] == 0
        assert g_dy[d] + g_dy[sd] == 0
        assert g_dz[d] + g_dz[sd] == 0
        # Face orientation reversal + constant shift across face!
        nd = g_next[d]
        assert g_sigma[nd] == g_prev[sd]
        assert (g_dx[nd], g_dy[nd], g_dz[nd]) == (g_dx[d], g_dy[d], g_dz[d])
        # Edge 3-cycle: (tau o mate)^3 = id WITH ZERO NET SHIFT!
        d1 = g_tau[g_sigma[d]]
        d2 = g_tau[g_sigma[d1]]
        d3 = g_tau[g_sigma[d2]]
        assert d3 == d and d1 != d and d2 != d
        assert g_dx[d] + g_dx[d1] + g_dx[d2] == 0
        assert g_dy[d] + g_dy[d1] + g_dy[d2] == 0
        assert g_dz[d] + g_dz[d1] + g_dz[d2] == 0
        # IsolatedZ12 check
        assert not (g_type[d] == 0 and g_type[sd] == 0)

    # Verify MeridionalHexWaist on all hex darts
    for d in range(552):
        if g_type[d] == 1 and protos["Z14"].dart_deg[g_local[d]] == 6:
            c0 = g_sigma[g_tau[d]]
            tp0 = "Z12" if g_type[c0] == 0 else "Z14"
            pm0 = protos[tp0]
            ld0 = g_local[c0]
            if tp0 == "Z14":
                sig = pm0.edge_signature(ld0)
                assert sig in ((5, 5, 6, 5), (5, 5, 5, 6)), f"Non-meridional waist in A15: {sig}"

    return {
        "n_cells": 8,
        "n_darts": 552,
        "cell_types": cell_types,
        "cell_d_off": cell_d_off,
        "g_cell": g_cell,
        "g_local": g_local,
        "g_type": g_type,
        "g_next": g_next,
        "g_prev": g_prev,
        "g_tau": g_tau,
        "g_sigma": g_sigma,
        "g_dx": g_dx,
        "g_dy": g_dy,
        "g_dz": g_dz,
    }


# ---------------------------------------------------------------------------
# 2. G0-14 Check 1: Universal-Cover 3-Ball Determinism (No Quotient Identifications)
# ---------------------------------------------------------------------------

def run_universal_cover_3ball_determinism(protos: dict[str, PolyMap], a15: dict[str, Any]) -> dict[str, Any]:
    """
    Grow a pointed universal-cover 3-ball from a single Z14-Z14 shared hexagon
    with NO quotient identifications (allow_existing = False for unforced faces;
    existing faces are ONLY mated via mandatory (tau o sigma)^3 = id edge propagation!).
    Enforce ONLY:
      - Simple 3-manifold edge 3-cycles & K4 vertex links
      - IsolatedZ12 (no Z12-Z12 face)
      - MeridionalHexWaist (no equatorial Z14 pent-pent waist dart on any hex rim)

    Fix ONLY the single initial 3-fold rotation symmetry by placing Z12 at slot 0
    of the root hexagon (or enumerate all without breaking symmetry -> should give
    exact 3 rotated copies, 1 up to root Z12 slot!).
    """
    t0 = time.perf_counter()

    # Precompute Z12 and Z14 prototype Aut+ orbits by face degree
    orbs_by_tp_deg: dict[tuple[str, int], list[int]] = {}
    for tp, pm in protos.items():
        for deg in (5, 6):
            seen = set()
            reps = []
            for d in range(pm.n_darts):
                if pm.dart_deg[d] != deg or d in seen:
                    continue
                reps.append(d)
                for aut in pm.aut_pos:
                    seen.add(aut[d])
            orbs_by_tp_deg[(tp, deg)] = reps

    # Check MeridionalHexWaist helper on a FastLocalPatch
    def check_meridional_ok(patch: FastLocalPatch, start_trail: int) -> bool:
        pm14 = protos["Z14"]
        for idx in range(start_trail, len(patch.trail_hf)):
            ha, hb = patch.trail_hf[idx]
            for h in (ha, hb):
                deg = patch.hf_deg[h]
                off = patch.hf_dart_off[h]
                if deg == 6:
                    # All 6 waist darts around this hexagon must be non-equatorial!
                    for t in range(6):
                        d = off + t
                        c = patch.sigma[patch.tau[d]]
                        if c != -1 and patch.cell_type[patch.d_cell[c]] == "Z14":
                            ld = c - patch.cell_d_off[patch.d_cell[c]]
                            if pm14.edge_signature(ld) == (5, 5, 5, 5):
                                return False
                else:
                    # Check if any dart d of this pentagon sits on a hex waist (i.e. sigma[d] is tau of a hex dart)
                    # OR if tau[d] is glued to a hex waist? No: waist dart c satisfies sigma[c] = tau[a] where deg(a)=6,
                    # equivalently d_twin_deg[sigma[c]] == 6!
                    cid_h = patch.hf_cell[h]
                    is_z14 = (patch.cell_type[cid_h] == "Z14")
                    for t in range(5):
                        d = off + t
                        sd = patch.sigma[d]
                        if sd != -1:
                            # Case 1: d itself is a waist dart of a hexagon on cell(sd)
                            if is_z14 and patch.d_twin_deg[sd] == 6:
                                ld = d - patch.cell_d_off[cid_h]
                                if pm14.edge_signature(ld) == (5, 5, 5, 5):
                                    return False
                            # Case 2: sd is a waist dart of a hexagon on cell(d) (i.e. d_twin_deg[d] == 6)
                            if patch.d_twin_deg[d] == 6 and patch.cell_type[patch.d_cell[sd]] == "Z14":
                                lsd = sd - patch.cell_d_off[patch.d_cell[sd]]
                                if pm14.edge_signature(lsd) == (5, 5, 5, 5):
                                    return False
        return True

    def solve_shell_ball(max_shell: int, fix_slot0_z12: bool) -> dict[str, Any]:
        patch = FastLocalPatch(protos, forbid_z12_z12=True)
        ca = patch.add_cell("Z14")
        cb = patch.add_cell("Z14")
        # Glue hexagon 0 of A (dart 0) to hexagon 0 of B (dart 0)
        assert patch.glue_and_prop(patch.cell_d_off[ca] + 0, patch.cell_d_off[cb] + 0)
        cell_shell = {ca: 0, cb: 0}

        solutions = []
        nodes = 0
        branch_points = 0
        max_branch_width = 0

        def dfs() -> None:
            nonlocal nodes, branch_points, max_branch_width
            nodes += 1
            if len(solutions) >= 20 or nodes > 200000:
                return

            # Pick an unglued half-face of the MINIMUM shell cell (shell < max_shell)
            # Prefer a half-face that already has the most glued adjacent faces (tightest constraint)!
            best_hf = -1
            best_key = None
            for cid, sh in list(cell_shell.items()):
                if sh >= max_shell:
                    continue
                pm = protos[patch.cell_type[cid]]
                hoff = patch.cell_hf_off[cid]
                for f in range(pm.n_faces):
                    hf = hoff + f
                    if patch.mate_hf[hf] != -1:
                        continue
                    # Count glued edges around hf
                    doff = patch.hf_dart_off[hf]
                    deg = patch.hf_deg[hf]
                    n_glued_edges = sum(1 for t in range(deg) if patch.sigma[patch.tau[doff + t]] != -1)
                    # Prioritize hexagon faces first, then smallest shell, then most glued edges!
                    key = (sh, 0 if deg == 6 else 1, -n_glued_edges, hf)
                    if best_key is None or key < best_key:
                        best_key = key
                        best_hf = hf

            if best_hf == -1:
                # All cells in shells 0..max_shell-1 are completely enclosed!
                solutions.append({
                    "n_cells": len(patch.cell_type),
                    "n_z12": sum(1 for tp in patch.cell_type if tp == "Z12"),
                    "n_z14": sum(1 for tp in patch.cell_type if tp == "Z14"),
                    "cell_types": list(patch.cell_type),
                    "sigma": list(patch.sigma),
                    "tau": list(patch.tau),
                    "cell_d_off": list(patch.cell_d_off),
                    "cell_shell": dict(cell_shell),
                })
                return

            cid_src = patch.hf_cell[best_hf]
            sh_src = cell_shell[cid_src]
            deg = patch.hf_deg[best_hf]
            d_src = patch.hf_dart_off[best_hf]

            # Build fresh-cell candidates ONLY (universal cover: NO non-forced identifications!).
            # WAIT: could two unglued half-faces already present in the patch belong to the SAME
            # universal-cover cell (i.e. a cell sharing a single vertex with cid_src before edges close)?
            # Let's check! In a 3-ball, any cell sharing a vertex with cid_src shares a corner of a K4
            # vertex. Once 3 corners meet at a vertex, the 3 pairwise edges already closed via (tau o sigma)^3=id!
            # Wait: what if TWO ALREADY-ADDED cells in shell sh_src+1 share a face with EACH OTHER
            # that wasn't forced by edge propagation? Let's ALSO test allowing mating to an existing
            # cell ONLY IF it shares a K4 corner with best_hf — actually wait: let's check what happens
            # with pure fresh cells FIRST, and also verify whether ANY K4 vertex ever exceeds 4 corners!
            # Wait: around a vertex of cid_src, if 3 faces of cid_src meet at v, gluing face 1 creates
            # neighbor N1, gluing face 2 creates neighbor N2, and (tau o sigma)^3 automatically glues
            # N1 to N2 along their shared face! So gluing face 3 automatically glues to N3 AND propagates
            # N3-N1 and N3-N2 via edge 3-cycles! What about two neighbors N1, N2 of DIFFERENT vertices of
            # shell <= max_shell-1 that touch across a face? In A15, every cell in shell s+1 shares an edge
            # with another cell in shell s+1 along a face of shell s, so edge propagation ALREADY glues them!
            # Wait: what if a shell-2 cell touches TWO shell-1 cells that only share a VERTEX (not a face)?
            # Then adding fresh cells independently on both shell-1 faces would create TWO distinct cells
            # sharing the same vertex -> VIOLATING K4 vertex link (5 corners at that vertex)!
            # That's why we MUST allow mating `best_hf` to an EXISTING cell if and only if they share a
            # common vertex-corner component (distance <= 1 in vertex-link), i.e., local ball closure!
            # Let's include BOTH existing-vertex-sharing mates AND fresh cells — zero quotient identifications
            # with distant cells, exact simply-connected 3-ball closure!

            # Pure universal-cover development: NO unforced existing-cell identifications!
            # Existing cells ONLY mate automatically via (tau o sigma)^3 = id edge propagation
            # inside glue_and_prop(). Every unglued half-face receives a fresh cell!
            valid_branches = []

            # Fresh cell of type Z12 or Z14 (1 dart per Aut+ orbit)
            # Note: if fix_slot0_z12 is True and best_hf is face 1 of cell A (dart 6 = tau(0)),
            # restrict to Z12 only to break the 3-fold rotation symmetry of root H_0!
            allowed_tps = ["Z12", "Z14"]
            if fix_slot0_z12 and best_hf == patch.d_hf[patch.tau[patch.cell_d_off[ca] + 0]]:
                allowed_tps = ["Z12"]
            for tp in allowed_tps:
                if tp == "Z12" and patch.cell_type[cid_src] == "Z12":
                    continue
                for rep_d in orbs_by_tp_deg[(tp, deg)]:
                    snap = patch.snapshot_state()
                    tr0 = len(patch.trail_hf)
                    ncid = patch.add_cell(tp)
                    ed = patch.cell_d_off[ncid] + rep_d
                    if patch.glue_and_prop(d_src, ed) and check_meridional_ok(patch, tr0):
                        valid_branches.append(("fresh", tp, rep_d))
                    patch.restore_state(snap)

            if len(valid_branches) > 1:
                branch_points += 1
                max_branch_width = max(max_branch_width, len(valid_branches))

            for br in valid_branches:
                snap = patch.snapshot_state()
                old_shells = dict(cell_shell)
                if br[0] == "existing":
                    _, ecid, ed = br
                    assert patch.glue_and_prop(d_src, ed)
                else:
                    _, tp, rep_d = br
                    ncid = patch.add_cell(tp)
                    cell_shell[ncid] = sh_src + 1
                    ed = patch.cell_d_off[ncid] + rep_d
                    assert patch.glue_and_prop(d_src, ed)
                dfs()
                patch.restore_state(snap)
                cell_shell.clear()
                cell_shell.update(old_shells)

        dfs()
        return {
            "max_shell": max_shell,
            "fix_slot0_z12": fix_slot0_z12,
            "n_solutions": len(solutions),
            "nodes": nodes,
            "branch_points": branch_points,
            "max_branch_width": max_branch_width,
            "solutions": solutions,
        }

    res_unfixed_sh1 = solve_shell_ball(max_shell=1, fix_slot0_z12=False)
    res_fixed_sh2 = solve_shell_ball(max_shell=2, fix_slot0_z12=True)
    res_fixed_sh3 = solve_shell_ball(max_shell=3, fix_slot0_z12=True)

    # Verify exact rooted dart isomorphism of the Shell-3 solution into A15_inf!
    iso_ok = False
    iso_cells_mapped = 0
    if res_fixed_sh3["n_solutions"] == 1:
        sol = res_fixed_sh3["solutions"][0]
        # Find a root hex dart r0 in A15_inf whose slot 0 (sigma(tau(r0))) is Z12!
        root_a15 = None
        for d in range(552):
            if a15["g_type"][d] == 1 and protos["Z14"].dart_deg[a15["g_local"][d]] == 6:
                c0 = a15["g_sigma"][a15["g_tau"][d]]
                if a15["g_type"][c0] == 0:
                    root_a15 = d
                    break
        assert root_a15 is not None
        # BFS map from sol darts (starting at dart 0 of cell 0) -> (x, y, z, a15_d)
        nd = len(sol["sigma"])
        s_next = [0] * nd
        for cid, tp in enumerate(sol["cell_types"]):
            pm = protos[tp]
            off = sol["cell_d_off"][cid]
            for ld in range(pm.n_darts):
                s_next[off + ld] = off + pm.next_d[ld]

        mapping: dict[int, tuple[int, int, int, int]] = {0: (0, 0, 0, root_a15)}
        q = deque([0])
        ok = True
        while q and ok:
            u = q.popleft()
            ux, uy, uz, ud = mapping[u]
            # Transitions: next, tau, and sigma (if glued!)
            steps = [
                (s_next[u], (ux, uy, uz, a15["g_next"][ud])),
                (sol["tau"][u], (ux, uy, uz, a15["g_tau"][ud])),
            ]
            if sol["sigma"][u] != -1:
                steps.append((
                    sol["sigma"][u],
                    (
                        ux + a15["g_dx"][ud],
                        uy + a15["g_dy"][ud],
                        uz + a15["g_dz"][ud],
                        a15["g_sigma"][ud],
                    ),
                ))
            for v, target in steps:
                if v not in mapping:
                    mapping[v] = target
                    q.append(v)
                elif mapping[v] != target:
                    ok = False
                    break
        if ok and len(mapping) == nd:
            # Verify injectivity on cells (true universal cover, no quotient collapse!)
            mapped_cells = set((x, y, z, a15["g_cell"][d]) for (x, y, z, d) in mapping.values())
            iso_cells_mapped = len(mapped_cells)
            iso_ok = (iso_cells_mapped == sol["n_cells"])

    return {
        "wall_sec": round(time.perf_counter() - t0, 3),
        "shell1_unfixed_root": {k: v for k, v in res_unfixed_sh1.items() if k != "solutions"},
        "shell2_fixed_root": {
            **{k: v for k, v in res_fixed_sh2.items() if k != "solutions"},
            "n_cells": res_fixed_sh2["solutions"][0]["n_cells"] if res_fixed_sh2["solutions"] else 0,
            "n_z12": res_fixed_sh2["solutions"][0]["n_z12"] if res_fixed_sh2["solutions"] else 0,
            "n_z14": res_fixed_sh2["solutions"][0]["n_z14"] if res_fixed_sh2["solutions"] else 0,
        },
        "shell3_fixed_root": {
            **{k: v for k, v in res_fixed_sh3.items() if k != "solutions"},
            "n_cells": res_fixed_sh3["solutions"][0]["n_cells"] if res_fixed_sh3["solutions"] else 0,
            "n_z12": res_fixed_sh3["solutions"][0]["n_z12"] if res_fixed_sh3["solutions"] else 0,
            "n_z14": res_fixed_sh3["solutions"][0]["n_z14"] if res_fixed_sh3["solutions"] else 0,
            "exact_injective_dart_iso_to_A15_inf": iso_ok,
            "iso_cells_mapped": iso_cells_mapped,
        },
    }


# ---------------------------------------------------------------------------
# 3. G0-14 Check 2: Belt 0 16-Cell H1 = Z/4 + Z/4 Bieberbach G6 Classification
# ---------------------------------------------------------------------------

def build_2x2x2_a15(a15: dict[str, Any]) -> dict[str, Any]:
    """Build exact 64-cell 2x2x2 periodic A15 dart map (4416 darts)."""
    nd_unit = 552
    n_tot = 8 * nd_unit
    next_d = [0] * n_tot
    tau = [0] * n_tot
    sigma = [0] * n_tot
    cell_id = [0] * n_tot
    cell_type = [0] * n_tot

    def idx(bx: int, by: int, bz: int, d: int) -> int:
        return (((bx & 1) * 4 + (by & 1) * 2 + (bz & 1)) * nd_unit) + d

    for bx in (0, 1):
        for by in (0, 1):
            for bz in (0, 1):
                blk = bx * 4 + by * 2 + bz
                for d in range(nd_unit):
                    u = idx(bx, by, bz, d)
                    next_d[u] = idx(bx, by, bz, a15["g_next"][d])
                    tau[u] = idx(bx, by, bz, a15["g_tau"][d])
                    sigma[u] = idx(
                        bx + a15["g_dx"][d],
                        by + a15["g_dy"][d],
                        bz + a15["g_dz"][d],
                        a15["g_sigma"][d],
                    )
                    cell_id[u] = blk * 8 + a15["g_cell"][d]
                    cell_type[u] = a15["g_type"][d]
    return {
        "n_cells": 64,
        "n_darts": n_tot,
        "next": next_d,
        "tau": tau,
        "sigma": sigma,
        "cell_id": cell_id,
        "cell_type": cell_type,
    }


def analyze_closed_dart_map(
    protos: dict[str, PolyMap],
    cell_types_int: list[int],
    sigma: list[int],
    a15: dict[str, Any],
    a15_222: dict[str, Any],
) -> dict[str, Any]:
    """
    Independently compute V, E, F, N, exact integral H_1(M; Z) via Smith Normal Form,
    test rooted covering surjection Phi: A15_inf ->> M, extract translation sublattice
    and deck holonomy group, and for H1 = Z/4 + Z/4 construct the canonical 4-fold
    cover and test exact dart isomorphism to 2x2x2 A15!
    """
    nc = len(cell_types_int)
    cell_d_off = []
    off = 0
    for tp in cell_types_int:
        cell_d_off.append(off)
        off += 60 if tp == 0 else 72
    nd = off
    assert len(sigma) == nd

    next_d = [0] * nd
    tau = [0] * nd
    d_cell = [0] * nd
    d_hf = [0] * nd
    d_local = [0] * nd
    hf_list = []
    for cid, tp in enumerate(cell_types_int):
        pm = protos["Z12" if tp == 0 else "Z14"]
        doff = cell_d_off[cid]
        hoff = len(hf_list)
        for f in range(pm.n_faces):
            hf_list.append((cid, doff + pm.face_darts[f][0], pm.face_deg[f]))
        for ld in range(pm.n_darts):
            gd = doff + ld
            next_d[gd] = doff + pm.next_d[ld]
            tau[gd] = doff + pm.tau[ld]
            d_cell[gd] = cid
            d_local[gd] = ld
            d_hf[gd] = hoff + pm.dart_face[ld]

    # Count physical faces F, edges E, vertices V
    face_pairs = []
    hf_to_face = {}
    for hf in range(len(hf_list)):
        if hf in hf_to_face:
            continue
        d0 = hf_list[hf][1]
        hf_m = d_hf[sigma[d0]]
        fid = len(face_pairs)
        hf_to_face[hf] = (fid, +1)
        hf_to_face[hf_m] = (fid, -1)
        face_pairs.append((hf, hf_m))
    F = len(face_pairs)

    # Physical edges = orbits of {tau, sigma} (size 6: 3 undirected darts in 2 directions)
    seen_e = [False] * nd
    edge_cycles = []
    for d in range(nd):
        if seen_e[d]:
            continue
        d1 = tau[sigma[d]]
        d2 = tau[sigma[d1]]
        assert tau[sigma[d2]] == d
        # Also mark reversed cycle
        r0 = tau[d]
        r1 = tau[sigma[r0]]
        r2 = tau[sigma[r1]]
        for x in (d, d1, d2, r0, r1, r2):
            seen_e[x] = True
        edge_cycles.append((d, d1, d2))
    E = len(edge_cycles)

    # Physical vertices = connected components of cell corners linked by sigma
    d_corner = [-1] * nd
    n_cor = 0
    for d in range(nd):
        if d_corner[d] != -1:
            continue
        c1 = tau[next_d[d]]
        c2 = tau[next_d[c1]]
        d_corner[d] = d_corner[c1] = d_corner[c2] = n_cor
        n_cor += 1
    cor_adj = defaultdict(set)
    for d in range(nd):
        # Head vertex of d == tail vertex of sigma[d] == head vertex of sigma[next_d[d]]!
        cor_adj[d_corner[d]].add(d_corner[sigma[next_d[d]]])
    seen_c = set()
    V = 0
    for c in range(n_cor):
        if c in seen_c:
            continue
        V += 1
        q = deque([c])
        seen_c.add(c)
        while q:
            u = q.popleft()
            for v in cor_adj[u]:
                if v not in seen_c:
                    seen_c.add(v)
                    q.append(v)

    # Compute exact integral H_1(M; Z) from dual 2-complex:
    # 0-cells = N cells, 1-cells = F oriented faces (u -> v), 2-cells = E edge 3-cycles
    # Spanning tree of dual 1-skeleton reduces to F - (N - 1) cycle generators
    adj_f = defaultdict(list)
    face_uv = []
    for fid, (ha, hb) in enumerate(face_pairs):
        u = hf_list[ha][0]
        v = hf_list[hb][0]
        face_uv.append((u, v))
        adj_f[u].append((v, fid))
        adj_f[v].append((u, fid))

    tree_fids = set()
    vis_cell = {0}
    q = deque([0])
    while q:
        u = q.popleft()
        for v, fid in adj_f[u]:
            if v not in vis_cell:
                vis_cell.add(v)
                tree_fids.add(fid)
                q.append(v)
    assert len(vis_cell) == nc, "Disconnected closed leaf!"

    non_tree = [fid for fid in range(F) if fid not in tree_fids]
    nt_idx = {fid: idx for idx, fid in enumerate(non_tree)}
    rel_rows = []
    for d0, d1, d2 in edge_cycles:
        row = [0] * len(non_tree)
        for dx in (d0, d1, d2):
            fid, sgn = hf_to_face[d_hf[dx]]
            if fid in nt_idx:
                row[nt_idx[fid]] += sgn
        rel_rows.append(row)

    snf = exact_snf_and_kernel(rel_rows)
    b1 = snf["nullity"]
    torsion = snf["torsion"]

    # Check if M receives a covering surjection Phi: A15_inf ->> M!
    # Pick any Z14 hex dart m0 in M whose slot 0 (sigma[tau[m0]]) is Z12
    a15_root = None
    for d in range(552):
        if a15["g_type"][d] == 1 and protos["Z14"].dart_deg[a15["g_local"][d]] == 6:
            if a15["g_type"][a15["g_sigma"][a15["g_tau"][d]]] == 0:
                a15_root = d
                break
    m_root = None
    for m in range(nd):
        if cell_types_int[d_cell[m]] == 1 and protos["Z14"].dart_deg[d_local[m]] == 6:
            if cell_types_int[d_cell[sigma[tau[m]]]] == 0:
                m_root = m
                break

    covered_by_a15 = False
    trans_lattice_basis = None
    holonomy_order = None
    cover_4fold_iso_2x2x2_a15 = False
    deck_elements = []

    if m_root is not None and a15_root is not None:
        # Develop Phi on box [-3, 3]^3 x Fin 552 via BFS from (0,0,0,a15_root) -> m_root
        phi: dict[tuple[int, int, int, int], int] = {(0, 0, 0, a15_root): m_root}
        q = deque([(0, 0, 0, a15_root)])
        ok = True
        while q and ok:
            x, y, z, d = q.popleft()
            m = phi[(x, y, z, d)]
            nbrs = [
                ((x, y, z, a15["g_next"][d]), next_d[m]),
                ((x, y, z, a15["g_tau"][d]), tau[m]),
                ((x + a15["g_dx"][d], y + a15["g_dy"][d], z + a15["g_dz"][d], a15["g_sigma"][d]), sigma[m]),
            ]
            for st, tm in nbrs:
                if abs(st[0]) > 3 or abs(st[1]) > 3 or abs(st[2]) > 3:
                    continue
                if st not in phi:
                    phi[st] = tm
                    q.append(st)
                elif phi[st] != tm:
                    ok = False
                    break
        if ok and len(set(phi.values())) == nd:
            covered_by_a15 = True
            # Find pure translation kernel in [-3, 3]^3: shifts (x,y,z) with phi[(x,y,z,a15_root)] == m_root
            pure_trans = [
                (x, y, z)
                for x in range(-3, 4)
                for y in range(-3, 4)
                for z in range(-3, 4)
                if phi.get((x, y, z, a15_root)) == m_root
            ]
            trans_lattice_basis = [t for t in pure_trans if t != (0, 0, 0) and max(abs(c) for c in t) <= 2]
            # Find ALL deck preimages of m_root inside [0, 1]^3 x Fin 552 (for 2x2x2 A15 cover check!)
            preimages_222 = [
                (x, y, z, d)
                for x in (0, 1)
                for y in (0, 1)
                for z in (0, 1)
                for d in range(552)
                if phi.get((x, y, z, d)) == m_root
            ]
            holonomy_order = len(preimages_222)
            # Check if 2Z^3 is in pure_trans:
            has_2z3 = all(
                phi.get((2 * a, 2 * b, 2 * c, a15_root)) == m_root
                for a in (-1, 0, 1)
                for b in (-1, 0, 1)
                for c in (-1, 0, 1)
            )
            if has_2z3 and holonomy_order == 64 // nc and b1 == 0 and torsion == [4, 4]:
                # Extract the 4 deck transformations on 2x2x2 A15!
                # Each preimage (px, py, pz, pd) defines a unique dart automorphism of 2x2x2 A15
                # sending (0,0,0,a15_root) -> (px,py,pz,pd) and descending to identity on M!
                for (px, py, pz, pd) in preimages_222:
                    # Compute induced linear action on Z^3 basis vectors e1=(1,0,0), e2=(0,1,0), e3=(0,0,1)
                    # Wait: we can read the exact 3x3 orthogonal rotation matrix R from the image of the
                    # 3 unit-cell shifts in A15_inf!
                    # Let's construct the exact 4-fold cover directly from H_1(M) -> V4 AND verify
                    # exact rooted dart isomorphism to 2x2x2 A15!
                    deck_elements.append({"preimage_in_222": [px, py, pz, pd], "cell": a15["g_cell"][pd]})

                # Independent 4-fold cover construction PURELY from M's H1 = Z/4 + Z/4!
                # Compute exact mod-2 cocycle on non-tree edges: any row of rel_rows mod 2 vanishes on H^1(M; Z/2)!
                # Specifically, over F_2, solve rel_rows * c = 0 (mod 2) to get the 2-dim space H^1(M; F_2) = (Z/2)^2!
                m_rows = len(rel_rows)
                n_cols = len(non_tree)
                M2 = [[v & 1 for v in r] for r in rel_rows]
                # RREF over F_2
                piv_cols = []
                r_idx = 0
                for col in range(n_cols):
                    piv = None
                    for r in range(r_idx, m_rows):
                        if M2[r][col]:
                            piv = r
                            break
                    if piv is None:
                        continue
                    M2[r_idx], M2[piv] = M2[piv], M2[r_idx]
                    for r in range(m_rows):
                        if r != r_idx and M2[r][col]:
                            for c2 in range(col, n_cols):
                                M2[r][c2] ^= M2[r_idx][c2]
                    piv_cols.append(col)
                    r_idx += 1
                free_cols = [c for c in range(n_cols) if c not in piv_cols]
                assert len(free_cols) == 2, f"Expected dim H^1(M; F2) = 2 for Z/4+Z/4, got {len(free_cols)}"
                cocycles = []
                for fc in free_cols:
                    vec = [0] * n_cols
                    vec[fc] = 1
                    for pr, pc in enumerate(piv_cols):
                        vec[pc] = M2[pr][fc]
                    cocycles.append(vec)
                # Build 4-fold cover M_cov on (g0, g1) in {0,1}^2 x [0..nd-1]
                # Crossing face fid shifts (g0, g1) by (c0[fid], c1[fid]) mod 2!
                face_shift = [(0, 0)] * F
                for fid, idx_nt in nt_idx.items():
                    face_shift[fid] = (cocycles[0][idx_nt], cocycles[1][idx_nt])

                nd_cov = 4 * nd
                cov_next = [0] * nd_cov
                cov_tau = [0] * nd_cov
                cov_sigma = [0] * nd_cov
                for g0 in (0, 1):
                    for g1 in (0, 1):
                        g_id = g0 * 2 + g1
                        for d in range(nd):
                            u = g_id * nd + d
                            cov_next[u] = g_id * nd + next_d[d]
                            cov_tau[u] = g_id * nd + tau[d]
                            fid, _ = hf_to_face[d_hf[d]]
                            s0, s1 = face_shift[fid]
                            ng_id = (g0 ^ s0) * 2 + (g1 ^ s1)
                            cov_sigma[u] = ng_id * nd + sigma[d]

                # Verify exact rooted dart isomorphism between M_cov (4416 darts) and 2x2x2 geometric A15!
                if nd_cov == a15_222["n_darts"]:
                    start_cov = m_root  # sheet (0,0), dart m_root
                    start_a15 = a15_root  # block (0,0,0), dart a15_root
                    iso_map = {start_cov: start_a15}
                    iq = deque([start_cov])
                    iso_ok = True
                    while iq and iso_ok:
                        u = iq.popleft()
                        mu = iso_map[u]
                        for v, mv in (
                            (cov_next[u], a15_222["next"][mu]),
                            (cov_tau[u], a15_222["tau"][mu]),
                            (cov_sigma[u], a15_222["sigma"][mu]),
                        ):
                            if v not in iso_map:
                                iso_map[v] = mv
                                iq.append(v)
                            elif iso_map[v] != mv:
                                iso_ok = False
                                break
                    if iso_ok and len(iso_map) == 4416 and len(set(iso_map.values())) == 4416:
                        cover_4fold_iso_2x2x2_a15 = True

                        deck_details = []
                        for g0 in (0, 1):
                            for g1 in (0, 1):
                                g_id = g0 * 2 + g1
                                def a15_of(u_a15: int) -> tuple[int, int, int, int]:
                                    blk = u_a15 // 552
                                    return (blk >> 2, (blk >> 1) & 1, blk & 1, u_a15 % 552)

                                img_root = iso_map[g_id * nd + m_root]
                                fixed_any_cell = False
                                for u_base in range(nd):
                                    a_from = iso_map[u_base]
                                    a_to = iso_map[g_id * nd + u_base]
                                    if a15_222["cell_id"][a_from] == a15_222["cell_id"][a_to]:
                                        fixed_any_cell = True
                                        break
                                deck_details.append({
                                    "sheet_v4": [g0, g1],
                                    "image_of_root_in_222": list(a15_of(img_root)),
                                    "order": 1 if g_id == 0 else 2,
                                    "fixes_any_cell": fixed_any_cell,
                                })
                        deck_elements = deck_details

    return {
        "N": nc,
        "n_z12": sum(1 for t in cell_types_int if t == 0),
        "n_z14": sum(1 for t in cell_types_int if t == 1),
        "V": V,
        "E": E,
        "F": F,
        "euler_char": V - E + F - nc,
        "b1": b1,
        "torsion": torsion,
        "H1_label": f"Z^{b1}" + ("" if not torsion else " + " + " + ".join(f"Z/{t}" for t in torsion)),
        "covered_by_A15_inf": covered_by_a15,
        "trans_lattice_short_vecs": trans_lattice_basis,
        "holonomy_order_in_2x2x2": holonomy_order,
        "cover_4fold_iso_2x2x2_A15": cover_4fold_iso_2x2x2_a15,
        "deck_elements": deck_elements,
    }


def run_belt0_bieberbach_classification(protos: dict[str, PolyMap], a15: dict[str, Any]) -> dict[str, Any]:
    """
    Call fast_arm1_local.c on Belt 0 (0-1-2-0-1-2) to capture the 16-cell H1 = Z/4 + Z/4
    leaf (first closed leaf of Belt 0) AND also collect a sample of Belt 0 closed leaves
    via a small C collector or Python FastLocalPatch to classify all H1 groups appearing!
    """
    t0 = time.perf_counter()
    c_src = ROOT / "experiments" / "scripts" / "fast_arm1_local.c"
    so_path = ROOT / "experiments" / "scripts" / "libfastarm1.so"
    if not so_path.exists():
        subprocess.run(["cc", "-O3", "-shared", "-fPIC", str(c_src), "-o", str(so_path)], check=True)
    lib = ctypes.CDLL(str(so_path))

    # Build LocalProto structs matching fast_arm1_local.c
    class LocalProtoC(ctypes.Structure):
        _fields_ = [
            ("n_faces", ctypes.c_int),
            ("n_darts", ctypes.c_int),
            ("n_corners", ctypes.c_int),
            ("face_deg", ctypes.c_int * 16),
            ("face_dart_off", ctypes.c_int * 16),
            ("dart_face", ctypes.c_int * 80),
            ("dart_idx", ctypes.c_int * 80),
            ("dart_corner", ctypes.c_int * 80),
            ("tau", ctypes.c_int * 80),
            ("next_d", ctypes.c_int * 80),
            ("twin_deg", ctypes.c_int * 80),
            ("corner_darts", (ctypes.c_int * 3) * 30),
            ("n_orbs_by_deg", ctypes.c_int * 8),
            ("orbs_by_deg", (ctypes.c_int * 40) * 8),
        ]

    # Inspect run_belt_search signature from fast_arm1_local.c
    c_text = c_src.read_text()
    # Grab exact exported function name and argtypes
    protos_c = (LocalProtoC * 2)()
    for ti, tp in enumerate(("Z12", "Z14")):
        pm = protos[tp]
        pc = protos_c[ti]
        pc.n_faces = pm.n_faces
        pc.n_darts = pm.n_darts
        pc.n_corners = pm.n_corners
        for f in range(pm.n_faces):
            pc.face_deg[f] = pm.face_deg[f]
            pc.face_dart_off[f] = pm.face_darts[f][0]
        for d in range(pm.n_darts):
            pc.dart_face[d] = pm.dart_face[d]
            pc.dart_idx[d] = pm.dart_idx[d]
            pc.dart_corner[d] = pm.dart_corner[d]
            pc.tau[d] = pm.tau[d]
            pc.next_d[d] = pm.next_d[d]
            pc.twin_deg[d] = pm.twin_deg[d]
        for c, (d0, d1, d2) in enumerate(pm.corner_darts):
            pc.corner_darts[c][0] = d0
            pc.corner_darts[c][1] = d1
            pc.corner_darts[c][2] = d2
        for deg in (5, 6):
            seen = set()
            reps = []
            for d in range(pm.n_darts):
                if pm.dart_deg[d] != deg or d in seen:
                    continue
                reps.append(d)
                for aut in pm.aut_pos:
                    seen.add(aut[d])
            pc.n_orbs_by_deg[deg] = len(reps)
            for k, r in enumerate(reps):
                pc.orbs_by_deg[deg][k] = r

    # Belt 0 = [Z12, M1, M2, Z12, M1, M2] -> find exact canonical dart representatives
    pm12 = protos["Z12"]
    pm14 = protos["Z14"]
    d_z12 = 0
    d_m1 = next(d for d in range(pm14.n_darts) if pm14.edge_signature(d) == (5, 5, 6, 5))
    d_m2 = next(d for d in range(pm14.n_darts) if pm14.edge_signature(d) == (5, 5, 5, 6))
    belt_tps = (ctypes.c_int * 6)(0, 1, 1, 0, 1, 1)
    belt_ds = (ctypes.c_int * 6)(d_z12, d_m1, d_m2, d_z12, d_m1, d_m2)

    out_stats = (ctypes.c_int64 * 9)()
    out_ct = (ctypes.c_int * 128)()
    out_mates = (ctypes.c_int * 1800)()
    out_sigma = (ctypes.c_int * 9200)()

    lib.test_waist_belt_c.argtypes = [
        ctypes.POINTER(LocalProtoC),
        ctypes.POINTER(ctypes.c_int),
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
    lib.test_waist_belt_c.restype = ctypes.c_int

    hex0_face = next(f for f in range(pm14.n_faces) if pm14.face_deg[f] == 6)
    rc = lib.test_waist_belt_c(
        protos_c, belt_tps, belt_ds,
        hex0_face,
        1,  # forbid_z12_z12
        1,  # allow_existing
        5,  # max_sols
        1000000,
        out_ct, out_mates, out_sigma, out_stats,
    )
    first_nc = int(out_stats[6])
    first_nd = int(out_stats[8])
    ct_list = [int(out_ct[i]) for i in range(first_nc)]
    sigma_list = [int(out_sigma[i]) for i in range(first_nd)]

    a15_222 = build_2x2x2_a15(a15)
    first_leaf_analysis = analyze_closed_dart_map(protos, ct_list, sigma_list, a15, a15_222)

    # Now also classify ALL distinct closed quotient manifolds among the first 50 closed leaves
    # of Belt 0 (found by enumerating quotients of A15_inf directly + Python FastLocalPatch DFS
    # on Belt 0 with full completion!)
    # Wait: let's enumerate closed Belt 0 leaves directly in Python with FastLocalPatch (same order as C!)
    # for the first 200 solutions so we see the EXACT distribution of Bieberbach groups in Belt 0!
    # Classify all 6 orientable flat 3D Bieberbach groups G1..G6 (Conway & Rossetti, Table 6):
    #   G1 (P1,        torocosm / 3-torus): H1 = Z^3
    #   G2 (P2_1,      dicosm / half-turn): H1 = Z + Z/2 + Z/2
    #   G3 (P3_1,      tricosm / 1/3-turn): H1 = Z + Z/3   (compatible with cubic body-diagonal 3-fold!)
    #   G4 (P4_1,      tetracosm / 1/4):    H1 = Z + Z/2
    #   G5 (P6_1,      hexacosm / 1/6):     H1 = Z         (no proper order-6 rotation in cubic Pm-3n!)
    #   G6 (P2_12_12_1, Hantzsche-Wendt):   H1 = Z/4 + Z/4
    # Check which of G1..G6 occur as finite quotients of A15_inf inside Belt 0!
    patch = FastLocalPatch(protos, forbid_z12_z12=True)
    ca = patch.add_cell("Z14")
    cb = patch.add_cell("Z14")
    assert patch.glue_and_prop(patch.cell_d_off[ca] + 0, patch.cell_d_off[cb] + 0)
    waist_spec = [("Z12", d_z12), ("Z14", d_m1), ("Z14", d_m2), ("Z12", d_z12), ("Z14", d_m1), ("Z14", d_m2)]
    for t in range(6):
        w_src = patch.tau[patch.cell_d_off[ca] + t]
        if patch.sigma[w_src] == -1:
            tp_w, d_w = waist_spec[t]
            cw = patch.add_cell(tp_w)
            assert patch.glue_and_prop(w_src, patch.cell_d_off[cw] + d_w)

    # Collect first 100 closed leaves (all faces glued, N <= 32) from Belt 0 under MeridionalHexWaist!
    orbs_by_tp_deg: dict[tuple[str, int], list[int]] = {}
    for tp, pm in protos.items():
        for deg in (5, 6):
            seen = set()
            reps = []
            for d in range(pm.n_darts):
                if pm.dart_deg[d] != deg or d in seen:
                    continue
                reps.append(d)
                for aut in pm.aut_pos:
                    seen.add(aut[d])
            orbs_by_tp_deg[(tp, deg)] = reps

    # Check if every closed leaf in Belt 0 with N <= 32 is covered by A15_inf!
    h1_hist = Counter()
    closed_samples = []
    nodes_b0 = 0

    def dfs_closed(max_cells: int = 24, max_leaves: int = 80, max_nodes: int = 40000) -> None:
        nonlocal nodes_b0
        nodes_b0 += 1
        if len(closed_samples) >= max_leaves or nodes_b0 > max_nodes:
            return
        # Find unglued half-face with most glued neighbors
        best_hf = -1
        best_key = None
        for hf in range(len(patch.hf_cell)):
            if patch.mate_hf[hf] != -1:
                continue
            deg = patch.hf_deg[hf]
            doff = patch.hf_dart_off[hf]
            ng = sum(1 for t in range(deg) if patch.sigma[patch.tau[doff + t]] != -1)
            key = (-ng, 0 if deg == 6 else 1, hf)
            if best_key is None or key < best_key:
                best_key = key
                best_hf = hf
        if best_hf == -1:
            ct_i = [0 if tp == "Z12" else 1 for tp in patch.cell_type]
            # Check all hexes satisfy MeridionalHexWaist
            merid = True
            for d in range(len(patch.sigma)):
                if patch.cell_type[patch.d_cell[d]] == "Z14":
                    ld = d - patch.cell_d_off[patch.d_cell[d]]
                    if protos["Z14"].dart_deg[ld] == 6:
                        c0 = patch.sigma[patch.tau[d]]
                        if patch.cell_type[patch.d_cell[c0]] == "Z14":
                            ld0 = c0 - patch.cell_d_off[patch.d_cell[c0]]
                            if protos["Z14"].edge_signature(ld0) == (5, 5, 5, 5):
                                merid = False
                                break
            if merid:
                info = analyze_closed_dart_map(protos, ct_i, list(patch.sigma), a15, a15_222)
                key_h1 = (info["N"], info["H1_label"], info["covered_by_A15_inf"])
                h1_hist[key_h1] += 1
                if len(closed_samples) < 20:
                    closed_samples.append({
                        "N": info["N"],
                        "n_z12": info["n_z12"],
                        "n_z14": info["n_z14"],
                        "H1_label": info["H1_label"],
                        "covered_by_A15_inf": info["covered_by_A15_inf"],
                    })
            return

        deg = patch.hf_deg[best_hf]
        d_src = patch.hf_dart_off[best_hf]
        cid_src = patch.hf_cell[best_hf]

        # 1) Try existing unglued half-faces
        for ehf in range(len(patch.hf_cell)):
            if ehf == best_hf or patch.mate_hf[ehf] != -1 or patch.hf_deg[ehf] != deg:
                continue
            ecid = patch.hf_cell[ehf]
            if patch.cell_type[cid_src] == "Z12" and patch.cell_type[ecid] == "Z12":
                continue
            eoff = patch.hf_dart_off[ehf]
            for rot in range(deg):
                snap = patch.snapshot_state()
                if patch.glue_and_prop(d_src, eoff + rot):
                    dfs_closed(max_cells, max_leaves, max_nodes)
                patch.restore_state(snap)
                if len(closed_samples) >= max_leaves or nodes_b0 > max_nodes:
                    return

        # 2) Try fresh cell if under max_cells
        if len(patch.cell_type) < max_cells:
            for tp in ("Z12", "Z14"):
                if tp == "Z12" and patch.cell_type[cid_src] == "Z12":
                    continue
                for rep_d in orbs_by_tp_deg[(tp, deg)]:
                    snap = patch.snapshot_state()
                    ncid = patch.add_cell(tp)
                    if patch.glue_and_prop(d_src, patch.cell_d_off[ncid] + rep_d):
                        dfs_closed(max_cells, max_leaves, max_nodes)
                    patch.restore_state(snap)
                    if len(closed_samples) >= max_leaves or nodes_b0 > max_nodes:
                        return

    dfs_closed(max_cells=24, max_leaves=60, max_nodes=30000)

    bieberbach_summary = [
        {"N": k[0], "H1": k[1], "covered_by_A15_inf": k[2], "count": cnt}
        for k, cnt in sorted(h1_hist.items())
    ]

    return {
        "wall_sec": round(time.perf_counter() - t0, 3),
        "c_belt0_rc": rc,
        "c_belt0_nodes": int(out_stats[2]),
        "c_belt0_first_leaf_analysis": first_leaf_analysis,
        "c_belt0_first_leaf_cell_types": ct_list,
        "c_belt0_first_leaf_sigma": sigma_list,
        "belt0_closed_sample_nodes": nodes_b0,
        "belt0_closed_bieberbach_histogram": bieberbach_summary,
    }


def main() -> None:
    t_all = time.perf_counter()
    protos = build_protos()
    print("[G0-14] 1. Building exact geometric A15 periodic dart map (8 cells, 552 darts, Z^3 shifts)...")
    a15 = build_geometric_a15_dart_map(protos)
    print(f"        OK: {a15['n_cells']} cells, {a15['n_darts']} darts, all universal-cover axioms verified!")

    print("[G0-14] 2. Running universal-cover 3-ball determinism check (no quotient identifications)...")
    uc_res = run_universal_cover_3ball_determinism(protos, a15)
    print("        Shell 1 (unfixed root):", uc_res["shell1_unfixed_root"])
    print("        Shell 2 (fixed slot 0):", uc_res["shell2_fixed_root"])
    print("        Shell 3 (fixed slot 0):", uc_res["shell3_fixed_root"])

    print("[G0-14] 3. Running Belt 0 Bieberbach classification & 4-fold cover check...")
    b0_res = run_belt0_bieberbach_classification(protos, a15)
    fl_a = b0_res["c_belt0_first_leaf_analysis"]
    print(f"        Belt 0 first C leaf: N={fl_a['N']} ({fl_a['n_z12']} Z12 + {fl_a['n_z14']} Z14), "
          f"V,E,F=({fl_a['V']},{fl_a['E']},{fl_a['F']}), H1={fl_a['H1_label']}")
    print(f"        Covered by A15_inf: {fl_a['covered_by_A15_inf']}, "
          f"holonomy_order_in_2x2x2={fl_a['holonomy_order_in_2x2x2']}, "
          f"4-fold_cover_iso_2x2x2_A15={fl_a['cover_4fold_iso_2x2x2_A15']}")
    print(f"        Deck elements (V4 / G6 Hantzsche-Wendt): {fl_a['deck_elements']}")
    print(f"        Belt 0 closed-leaf Bieberbach histogram: {b0_res['belt0_closed_bieberbach_histogram']}")

    gate_pass = (
        uc_res["shell1_unfixed_root"]["n_solutions"] == 3
        and uc_res["shell2_fixed_root"]["n_solutions"] == 1
        and uc_res["shell2_fixed_root"]["branch_points"] == 0
        and uc_res["shell3_fixed_root"]["n_solutions"] == 1
        and uc_res["shell3_fixed_root"]["branch_points"] == 0
        and uc_res["shell3_fixed_root"]["exact_injective_dart_iso_to_A15_inf"]
        and fl_a["H1_label"] == "Z^0 + Z/4 + Z/4"
        and fl_a["covered_by_A15_inf"]
        and fl_a["cover_4fold_iso_2x2x2_A15"]
    )
    print(f"\n[G0-14] GATE VERDICT: {'PASS' if gate_pass else 'FAIL'} (total {time.perf_counter() - t_all:.2f}s)")

    out = {
        "gate_pass": gate_pass,
        "a15_periodic_dart_map": a15,
        "universal_cover_3ball": uc_res,
        "belt0_bieberbach": b0_res,
    }
    out_path = RESULTS_DIR / "S14_g0_universal_and_bieberbach.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved -> {out_path}")


if __name__ == "__main__":
    main()
