#!/usr/bin/env python3
"""
Generate the aligned A15_inf tables, Aut+(Z12)/Aut+(Z14) tables, and verified minimal
homotopy rewrite certificates (in Lean prototype dart numbering matching
`KelvinFoam/A15NoZ12Z12Rigidity.lean`), and write `experiments/results/S14_lean_tables.json`
plus `KelvinFoam/A15UniversalCover.lean`.
"""

from __future__ import annotations

import json
import re
import sys
from collections import defaultdict, deque
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

from run_s14_g0_universal_and_bieberbach import build_protos  # noqa: E402

DATA = json.loads((ROOT / "experiments" / "results" / "S14_g0_universal_and_bieberbach.json").read_text())
A15_RAW = DATA["a15_periodic_dart_map"]


def parse_lean_array(text: str, name: str) -> list[int]:
    m = re.search(rf"def {name}\s*:\s*Array Nat\s*:=\s*#\[([^\]]+)\]", text, re.S)
    assert m, f"Missing {name}"
    return [int(x.strip()) for x in m.group(1).replace("\n", " ").split(",") if x.strip()]


def load_lean_protos() -> dict[str, dict[str, list[int]]]:
    src = (ROOT / "KelvinFoam" / "A15NoZ12Z12Rigidity.lean").read_text()
    out = {}
    for name, pref in (("Z12", "z12"), ("Z14", "z14")):
        nxt = parse_lean_array(src, f"{pref}Next")
        prv = parse_lean_array(src, f"{pref}Prev")
        tau = parse_lean_array(src, f"{pref}Tau")
        deg = parse_lean_array(src, f"{pref}Deg")
        n = len(nxt)
        # Compute face IDs (orbits of nxt)
        d_face = [-1] * n
        faces = []
        for d in range(n):
            if d_face[d] != -1:
                continue
            fid = len(faces)
            cyc = []
            cur = d
            while d_face[cur] == -1:
                d_face[cur] = fid
                cyc.append(cur)
                cur = nxt[cur]
            faces.append(cyc)
        # Compute Aut+
        auts = []
        for t0 in range(n):
            if deg[t0] != deg[0]:
                continue
            mp = [-1] * n
            mp[0] = t0
            q = deque([0])
            ok = True
            while q and ok:
                u = q.popleft()
                mu = mp[u]
                for v, mv in ((nxt[u], nxt[mu]), (tau[u], tau[mu])):
                    if mp[v] == -1:
                        if deg[v] != deg[mv]:
                            ok = False
                            break
                        mp[v] = mv
                        q.append(v)
                    elif mp[v] != mv:
                        ok = False
                        break
            if ok and len(set(mp)) == n:
                auts.append(mp)
        out[name] = {
            "n": n, "next": nxt, "prev": prv, "tau": tau, "deg": deg,
            "d_face": d_face, "faces": faces, "auts": auts,
        }
    return out


def align_a15_to_lean_protos(lp: dict[str, Any]) -> dict[str, Any]:
    """
    Re-index every cell of A15_RAW (0..7) into the exact Lean prototype dart numbering
    (z12Next/z12Tau, z14Next/z14Tau) so that:
      - All 6 Z14 cells (2..7) have Face 0 slot 0 (tau(0)=6) mated to Z12!
      - Both Z12 cells (0, 1) have IDENTICAL 12 pyritohedral hex-rim darts!
    """
    protos_py = build_protos()
    # First find base isomorphism from py_proto -> lean_proto for Z12 and Z14
    base_iso = {}
    for name in ("Z12", "Z14"):
        pm = protos_py[name]
        l = lp[name]
        n = l["n"]
        found = None
        for t0 in range(n):
            if l["deg"][t0] != pm.dart_deg[0]:
                continue
            mp = [-1] * n
            mp[0] = t0
            q = deque([0])
            ok = True
            while q and ok:
                u = q.popleft()
                mu = mp[u]
                for v, mv in ((pm.next_d[u], l["next"][mu]), (pm.tau[u], l["tau"][mu])):
                    if mp[v] == -1:
                        if pm.dart_deg[v] != l["deg"][mv]:
                            ok = False
                            break
                        mp[v] = mv
                        q.append(v)
                    elif mp[v] != mv:
                        ok = False
                        break
            if ok and len(set(mp)) == n:
                found = mp
                break
        assert found is not None, f"Failed to align {name}"
        base_iso[name] = found

    # Map A15_RAW (0..551) -> temporary Lean-numbered table
    cell_types = A15_RAW["cell_types"]
    cell_off = A15_RAW["cell_d_off"]
    perm_old_to_new = [0] * 552
    for cid, tp in enumerate(cell_types):
        off = cell_off[cid]
        iso = base_iso[tp]
        for ld, new_ld in enumerate(iso):
            perm_old_to_new[off + ld] = off + new_ld

    def remap(perm):
        inv = [0] * 552
        for o, n in enumerate(perm):
            inv[n] = o
        g_next = [0] * 552
        g_prev = [0] * 552
        g_tau = [0] * 552
        g_sigma = [0] * 552
        g_dx = [0] * 552
        g_dy = [0] * 552
        g_dz = [0] * 552
        g_cell = [0] * 552
        g_local = [0] * 552
        g_type = [0] * 552
        for cid, tp in enumerate(cell_types):
            off = cell_off[cid]
            l = lp[tp]
            for ld in range(l["n"]):
                d = off + ld
                od = inv[d]
                g_cell[d] = cid
                g_local[d] = ld
                g_type[d] = 0 if tp == "Z12" else 1
                g_next[d] = off + l["next"][ld]
                g_prev[d] = off + l["prev"][ld]
                g_tau[d] = off + l["tau"][ld]
                g_sigma[d] = perm[A15_RAW["g_sigma"][od]]
                g_dx[d] = A15_RAW["g_dx"][od]
                g_dy[d] = A15_RAW["g_dy"][od]
                g_dz[d] = A15_RAW["g_dz"][od]
        return {
            "cell_types": cell_types, "cell_d_off": cell_off,
            "g_cell": g_cell, "g_local": g_local, "g_type": g_type,
            "g_next": g_next, "g_prev": g_prev, "g_tau": g_tau,
            "g_sigma": g_sigma, "g_dx": g_dx, "g_dy": g_dy, "g_dz": g_dz,
        }

    tbl = remap(perm_old_to_new)

    # Now choose per-cell Aut+ adjustments so:
    # 1) Every Z14 cell (2..7) has sigma(tau(0)) = sigma(6) on Z12!
    # 2) Both Z12 cells (0, 1) have IDENTICAL 12 hex-rim darts!
    cell_aut = {}
    for cid in range(2, 8):
        off = cell_off[cid]
        # Find aut in Aut+(Z14) so new dart 6 (old aut_inv[6]) has g_type[sigma] == 0!
        # If new_d = aut[old_d], then new dart 6 corresponds to old dart u with aut[u] == 6.
        chosen = None
        for aut in lp["Z14"]["auts"]:
            u6 = aut.index(6)
            if tbl["g_type"][tbl["g_sigma"][off + u6]] == 0:
                chosen = aut
                break
        assert chosen is not None
        cell_aut[cid] = chosen

    # First apply Z14 alignments
    perm2 = list(range(552))
    for cid in range(2, 8):
        off = cell_off[cid]
        for ld, nld in enumerate(cell_aut[cid]):
            perm2[off + ld] = off + nld
    comp_perm = [perm2[p] for p in perm_old_to_new]
    tbl = remap(comp_perm)

    # Now inspect Z12 cell 0's hex-rim darts (darts ld on cell 0 where sigma(ld) has twinDeg == 6 on Z14,
    # i.e. local dart of sigma(ld) is in {6,11,16,21,26,31,38,43,48,53,58,63} — wait: check tau(sigma(ld)) deg == 6!)
    def z12_hex_rims(t, cid):
        off = cell_off[cid]
        return sorted(
            ld for ld in range(60)
            if lp["Z14"]["deg"][lp["Z14"]["tau"][t["g_local"][t["g_sigma"][off + ld]]]] == 6
        )

    hr0 = z12_hex_rims(tbl, 0)
    assert len(hr0) == 12, hr0
    # Align Z12 cell 1 to have the EXACT SAME hex-rim dart set as Z12 cell 0!
    chosen1 = None
    for aut in lp["Z12"]["auts"]:
        hr1_mapped = sorted(aut[ld] for ld in z12_hex_rims(tbl, 1))
        if hr1_mapped == hr0:
            chosen1 = aut
            break
    assert chosen1 is not None, "Could not align Z12 cell 1 to cell 0!"
    # Also align Z12 cell 0 so dart 0 IS a hex-rim dart (super clean canonical choice!)
    chosen0 = None
    for aut in lp["Z12"]["auts"]:
        if 0 in [aut[ld] for ld in hr0]:
            chosen0 = aut
            break
    assert chosen0 is not None
    perm3 = list(range(552))
    for ld, nld in enumerate(chosen0):
        perm3[0 + ld] = 0 + nld
    for ld, nld in enumerate(chosen1):
        perm3[60 + ld] = 60 + chosen0[nld]
    comp_perm = [perm3[p] for p in comp_perm]
    tbl = remap(comp_perm)

    hr0_f = z12_hex_rims(tbl, 0)
    hr1_f = z12_hex_rims(tbl, 1)
    assert hr0_f == hr1_f and 0 in hr0_f, (hr0_f, hr1_f)
    print(f"Aligned A15 to Lean protos! Z12 hex-rim darts (both cells identical): {hr0_f}")

    # Verify ALL 6 Z14 cells have identical target-type profile AND exact 20 Z12 darts!
    z14_z12_mask = [tbl["g_type"][tbl["g_sigma"][cell_off[2] + ld]] == 0 for ld in range(72)]
    assert sum(z14_z12_mask) == 20
    for cid in range(2, 8):
        off = cell_off[cid]
        assert [tbl["g_type"][tbl["g_sigma"][off + ld]] == 0 for ld in range(72)] == z14_z12_mask
        # Also verify dart 6 is Z12, and all axioms!
        assert tbl["g_type"][tbl["g_sigma"][off + 6]] == 0

    # Verify all universal-cover axioms on tbl!
    for d in range(552):
        sd = tbl["g_sigma"][d]
        assert tbl["g_sigma"][sd] == d and sd != d and sd != tbl["g_tau"][d]
        assert tbl["g_dx"][d] + tbl["g_dx"][sd] == 0
        assert tbl["g_dy"][d] + tbl["g_dy"][sd] == 0
        assert tbl["g_dz"][d] + tbl["g_dz"][sd] == 0
        nd = tbl["g_next"][d]
        assert tbl["g_sigma"][nd] == tbl["g_prev"][sd]
        assert (tbl["g_dx"][nd], tbl["g_dy"][nd], tbl["g_dz"][nd]) == (tbl["g_dx"][d], tbl["g_dy"][d], tbl["g_dz"][d])
        d1 = tbl["g_tau"][tbl["g_sigma"][d]]
        d2 = tbl["g_tau"][tbl["g_sigma"][d1]]
        d3 = tbl["g_tau"][tbl["g_sigma"][d2]]
        assert d3 == d
        assert tbl["g_dx"][d] + tbl["g_dx"][d1] + tbl["g_dx"][d2] == 0
        assert tbl["g_dy"][d] + tbl["g_dy"][d1] + tbl["g_dy"][d2] == 0
        assert tbl["g_dz"][d] + tbl["g_dz"][d1] + tbl["g_dz"][d2] == 0
        assert not (tbl["g_type"][d] == 0 and tbl["g_type"][sd] == 0)

    tbl["z12_hex_rim_darts"] = hr0_f
    return tbl


# ---------------------------------------------------------------------------
# Build Explicit Elementary Rewrite Trace Certificates!
# ---------------------------------------------------------------------------
# Op alphabet: 0=N, 1=P, 2=T, 3=S
# Rewrite step at word `w` starting from local dart `d0 in 0..551`:
#   - ("cell", pos, len_old, new_sub): replace w[pos : pos+len_old] (no 'S') by new_sub (no 'S')
#                                      with identical action on prototype dart at d_mid!
#   - ("cancelSS", pos):               replace "SS" at pos by ""
#   - ("insertSS", pos):               replace "" at pos by "SS"
#   - ("slideSN", pos):                replace "SN" at pos by "PS"
#   - ("slideSP", pos):                replace "SP" at pos by "NS"
#   - ("slideNS", pos):                replace "NS" at pos by "SP"
#   - ("slidePS", pos):                replace "PS" at pos by "SN"
#   - ("expand3C", pos):               replace "S" at pos by "TSTST"
#   - ("collapse3C", pos):             replace "TSTST" at pos by "S"

def build_rewrite_certificates(tbl: dict[str, Any], lp: dict[str, Any]) -> dict[str, Any]:
    def step_st(st, op):
        x, y, z, d = st
        if op == "N": return (x, y, z, tbl["g_next"][d])
        if op == "P": return (x, y, z, tbl["g_prev"][d])
        if op == "T": return (x, y, z, tbl["g_tau"][d])
        if op == "S": return (x + tbl["g_dx"][d], y + tbl["g_dy"][d], z + tbl["g_dz"][d], tbl["g_sigma"][d])
        raise ValueError(op)

    def run_w(st, w):
        cur = st
        for op in w:
            cur = step_st(cur, op)
        return cur

    def inv_w(w):
        mp = {"N": "P", "P": "N", "T": "T", "S": "S"}
        return "".join(mp[c] for c in reversed(w))

    # Shortest pure cell moves
    cell_words = {}
    for tp, name in ((0, "Z12"), (1, "Z14")):
        l = lp[name]
        for a in range(l["n"]):
            dist = {a: ""}
            q = deque([a])
            while q:
                u = q.popleft()
                wu = dist[u]
                for op, v in (("N", l["next"][u]), ("P", l["prev"][u]), ("T", l["tau"][u])):
                    if v not in dist:
                        dist[v] = wu + op
                        q.append(v)
            for b, wb in dist.items():
                cell_words[(tp, a, b)] = wb

    def cmove(d_from: int, d_to: int) -> str:
        assert tbl["g_cell"][d_from] == tbl["g_cell"][d_to]
        return cell_words[(tbl["g_type"][d_from], tbl["g_local"][d_from], tbl["g_local"][d_to])]

    # Canonical root r0 = 120 (cell 2, local dart 0, hex Face 0 with slot 0 = Z12!)
    r0 = 120
    assert tbl["g_type"][r0] == 1 and tbl["g_local"][r0] == 0
    assert tbl["g_type"][tbl["g_sigma"][tbl["g_tau"][r0]]] == 0

    # Min-S words for wX, wY, wZ AND for reaching the 8 unit-cell representative darts (cell_off[cid])!
    start = (0, 0, 0, r0)
    distS = {start: 0}
    parS = {}
    dqS = deque([start])
    while dqS:
        u = dqS.popleft()
        du = distS[u]
        for op, cost in (("N", 1), ("P", 1), ("T", 1), ("S", 100)):
            v = step_st(u, op)
            if abs(v[0]) > 2 or abs(v[1]) > 2 or abs(v[2]) > 2:
                continue
            if v not in distS or du + cost < distS[v]:
                distS[v] = du + cost
                parS[v] = (u, op)
                if cost == 1:
                    dqS.appendleft(v)
                else:
                    dqS.append(v)

    def get_word(target):
        w = []
        cur = target
        while cur != start:
            p, op = parS[cur]
            w.append(op)
            cur = p
        w.reverse()
        s = "".join(w)
        assert run_w(start, s) == target
        return s

    wX = get_word((1, 0, 0, r0))
    wY = get_word((0, 1, 0, r0))
    wZ = get_word((0, 0, 1, r0))
    cell_rep_words = [get_word((0, 0, 0, tbl["cell_d_off"][cid])) for cid in range(8)]
    print(f"wX ({len(wX)}, S={wX.count('S')}): {wX}")
    print(f"wY ({len(wY)}, S={wY.count('S')}): {wY}")
    print(f"wZ ({len(wZ)}, S={wZ.count('S')}): {wZ}")

    # Build half-face map (0..107) and triangle-induction table in [-2, 2]^3
    hf_of_d = [0] * 552
    hf_rep = []
    hf_map = {}
    for d in range(552):
        tp = "Z12" if tbl["g_type"][d] == 0 else "Z14"
        key = (tbl["g_cell"][d], lp[tp]["d_face"][tbl["g_local"][d]])
        if key not in hf_map:
            hf_map[key] = len(hf_rep)
            hf_rep.append(d)
        hf_of_d[d] = hf_map[key]
    assert len(hf_rep) == 108

    def dual_edge_target(e):
        x, y, z, hf = e
        d = hf_rep[hf]
        sd = tbl["g_sigma"][d]
        return (x + tbl["g_dx"][d], y + tbl["g_dy"][d], z + tbl["g_dz"][d], hf_of_d[sd])

    def dual_edge_cell(e):
        return (e[0], e[1], e[2], tbl["g_cell"][hf_rep[e[3]]])

    frac_sites = [
        (0.0, 0.0, 0.0), (0.5, 0.5, 0.5),
        (0.25, 0.0, 0.5), (0.75, 0.0, 0.5),
        (0.5, 0.25, 0.0), (0.5, 0.75, 0.0),
        (0.0, 0.5, 0.25), (0.0, 0.5, 0.75),
    ]
    rpos = frac_sites[2]
    def cell_r2(c):
        px, py, pz = c[0] + frac_sites[c[3]][0], c[1] + frac_sites[c[3]][1], c[2] + frac_sites[c[3]][2]
        return (px - rpos[0])**2 + (py - rpos[1])**2 + (pz - rpos[2])**2

    box_cells = [(x, y, z, c) for x in range(-2, 3) for y in range(-2, 3) for z in range(-2, 3) for c in range(8)]
    box_set = set(box_cells)
    cid_hfs = defaultdict(list)
    for hf, d in enumerate(hf_rep):
        cid_hfs[tbl["g_cell"][d]].append(hf)

    tree_parent = {}
    root_cell = (0, 0, 0, 2)
    vis = {root_cell}
    q = deque([root_cell])
    while q:
        u = q.popleft()
        x, y, z, cid = u
        nbrs = []
        for hf in cid_hfs[cid]:
            e = (x, y, z, hf)
            e_inv = dual_edge_target(e)
            v = dual_edge_cell(e_inv)
            if v in box_set:
                nbrs.append((round(cell_r2(v), 9), v, e_inv))
        nbrs.sort()
        for _, v, e_up in nbrs:
            if v not in vis:
                vis.add(v)
                tree_parent[v] = e_up
                q.append(v)

    contracted = set()
    reduction = {}
    for v, e_up in tree_parent.items():
        e_dn = dual_edge_target(e_up)
        contracted.add(e_up)
        contracted.add(e_dn)
        reduction[e_up] = None
        reduction[e_dn] = None

    tris = defaultdict(list)
    for (x, y, z, cid) in box_cells:
        off = tbl["cell_d_off"][cid]
        nd_c = 60 if cid < 2 else 72
        for ld in range(nd_c):
            st0 = (x, y, z, off + ld)
            s0 = step_st(st0, "S")
            if dual_edge_cell((s0[0], s0[1], s0[2], hf_of_d[s0[3]])) not in box_set:
                continue
            st1 = step_st(s0, "T")
            s1 = step_st(st1, "S")
            if dual_edge_cell((s1[0], s1[1], s1[2], hf_of_d[s1[3]])) not in box_set:
                continue
            st_t0 = step_st(st0, "T")
            e_single = (x, y, z, hf_of_d[st_t0[3]])
            ea = (x, y, z, hf_of_d[st0[3]])
            eb = (st1[0], st1[1], st1[2], hf_of_d[st1[3]])
            tris[e_single].append((st0, ea, eb))

    changed = True
    while changed:
        changed = False
        for e, tlist in tris.items():
            if e in contracted:
                continue
            for (st0, ea, eb) in tlist:
                if ea in contracted and eb in contracted:
                    contracted.add(e)
                    reduction[e] = (st0, ea, eb)
                    changed = True
                    break

    # Trace-generating certified rewriter: reduces ANY closed loop `w` starting at `start` to `""`,
    # recording EVERY single elementary rewrite step AND verifying every step immediately!
    def apply_step_and_verify(d0_mod: int, w: str, step: tuple) -> str:
        kind = step[0]
        pos = step[1]
        # Compute local dart at pos
        d_cur = d0_mod
        for ch in w[:pos]:
            d_cur = step_st((0, 0, 0, d_cur), ch)[3]
        if kind == "cell":
            _, _, len_old, new_sub = step
            old_sub = w[pos:pos + len_old]
            assert "S" not in old_sub and "S" not in new_sub
            d_a = d_cur
            for ch in old_sub:
                d_a = step_st((0, 0, 0, d_a), ch)[3]
            d_b = d_cur
            for ch in new_sub:
                d_b = step_st((0, 0, 0, d_b), ch)[3]
            assert d_a == d_b, f"cellEq mismatch: {old_sub}->{d_a} vs {new_sub}->{d_b}"
            return w[:pos] + new_sub + w[pos + len_old:]
        elif kind == "cancelSS":
            assert w[pos:pos + 2] == "SS"
            return w[:pos] + w[pos + 2:]
        elif kind == "slideSN":
            assert w[pos:pos + 2] == "SN"
            return w[:pos] + "PS" + w[pos + 2:]
        elif kind == "slideSP":
            assert w[pos:pos + 2] == "SP"
            return w[:pos] + "NS" + w[pos + 2:]
        elif kind == "slideNS":
            assert w[pos:pos + 2] == "NS"
            return w[:pos] + "SP" + w[pos + 2:]
        elif kind == "slidePS":
            assert w[pos:pos + 2] == "PS"
            return w[:pos] + "SN" + w[pos + 2:]
        elif kind == "expand3C":
            assert w[pos:pos + 1] == "S"
            return w[:pos] + "TSTST" + w[pos + 1:]
        elif kind == "collapse3C":
            assert w[pos:pos + 5] == "TSTST"
            return w[:pos] + "S" + w[pos + 5:]
        else:
            raise ValueError(step)

    def prove_loop_trivial(st_start: tuple[int, int, int, int], w_init: str) -> list[tuple]:
        """Generate an elementary step-by-step rewrite certificate from w_init to ""!"""
        assert run_w(st_start, w_init) == st_start
        d0_mod = st_start[3]
        w = w_init
        steps = []

        def emit(step):
            nonlocal w
            w = apply_step_and_verify(d0_mod, w, step)
            steps.append(step)

        def simplify_all():
            nonlocal w
            while True:
                # 1. Compress any pure cell run if it's NOT already shortest (or empty!)
                did = False
                i = 0
                cur = st_start
                while i < len(w):
                    if w[i] == "S":
                        cur = step_st(cur, "S")
                        i += 1
                    else:
                        j = i
                        st_b = cur
                        while j < len(w) and w[j] != "S":
                            cur = step_st(cur, w[j])
                            j += 1
                        old_sub = w[i:j]
                        new_sub = cmove(st_b[3], cur[3])
                        if new_sub != old_sub:
                            emit(("cell", i, len(old_sub), new_sub))
                            did = True
                            break
                        i = j
                if did:
                    continue

                # 2. Check for backtrack `S (cell run on same face) S`!
                cur = st_start
                s_positions = []
                for idx, ch in enumerate(w):
                    if ch == "S":
                        s_positions.append((idx, cur, step_st(cur, "S")))
                    cur = step_st(cur, ch)
                for m in range(len(s_positions) - 1):
                    p1, st1_in, st1_out = s_positions[m]
                    p2, st2_in, st2_out = s_positions[m + 1]
                    if p2 == p1 + 1:
                        emit(("cancelSS", p1))
                        did = True
                        break
                    if hf_of_d[st1_out[3]] == hf_of_d[st2_in[3]]:
                        # Same face! Replace middle cell run with pure N^k (k <= 5),
                        # then slide all k N's across the second S (turning N S -> S P), then cancel S S!
                        # Find k in 0..5 with N^k(st1_out) == st2_in
                        c_tmp = st1_out
                        k = None
                        for kk in range(6):
                            if c_tmp == st2_in:
                                k = kk
                                break
                            c_tmp = step_st(c_tmp, "N")
                        assert k is not None
                        if w[p1 + 1:p2] != "N" * k:
                            emit(("cell", p1 + 1, p2 - (p1 + 1), "N" * k))
                        # Now w[p1 : p1+k+2] == "S" + "N"*k + "S"!
                        # Slide each N to the right across the second S: "NS" -> "SP"
                        for step_k in range(k):
                            # The second S is currently at p1 + 1 + (k - step_k)
                            s2_pos = p1 + 1 + (k - step_k)
                            emit(("slideNS", s2_pos - 1))
                        # Now w[p1 : p1+2] == "SS"!
                        emit(("cancelSS", p1))
                        did = True
                        break
                if not did:
                    break

        # Main loop: simplify, then pick the non-tree S-crossing with deepest triangle reduction and expand it!
        simplify_all()
        guard = 0
        while "S" in w:
            guard += 1
            assert guard < 400, f"Too many expansions on w={w}"
            # Find first non-tree S-crossing!
            cur = st_start
            target_idx = None
            target_st = None
            for idx, ch in enumerate(w):
                if ch == "S":
                    e = (cur[0], cur[1], cur[2], hf_of_d[cur[3]])
                    if reduction[e] is not None:
                        target_idx = idx
                        target_st = cur
                        break
                cur = step_st(cur, ch)
            assert target_idx is not None, f"Only tree edges remain in non-empty loop w={w}!"
            e = (target_st[0], target_st[1], target_st[2], hf_of_d[target_st[3]])
            st0, ea, eb = reduction[e]
            st_t0 = step_st(st0, "T")
            # Find k in 0..5 such that N^k(target_st) == st_t0
            c_tmp = target_st
            k = None
            for kk in range(6):
                if c_tmp == st_t0:
                    k = kk
                    break
                c_tmp = step_st(c_tmp, "N")
            assert k is not None
            # At target_idx, we want to replace S by N^k S N^k!
            # How using ONLY our elementary rules?
            # 1) cellEq: insert `N^k P^k` BEFORE S -> w has `N^k P^k S`
            if k > 0:
                emit(("cell", target_idx, 0, ("N" * k) + ("P" * k)))
                # 2) Slide the k P's across S (`PS` -> `SN`)!
                # The k P's are at target_idx + k .. target_idx + 2k - 1, S is at target_idx + 2k
                for sk in range(k):
                    s_pos = target_idx + 2 * k - sk
                    emit(("slidePS", s_pos - 1))
                # Now S is at target_idx + k (at dart st_t0!), followed by N^k!
                s_pos = target_idx + k
            else:
                s_pos = target_idx
            # 3) expand3C at s_pos: S -> TSTST!
            emit(("expand3C", s_pos))
            simplify_all()

        assert w == "", f"Residual word {w}"
        return steps

    certs = {}
    # 1. Three commutators!
    for name, loop in (
        ("commXY", wX + wY + inv_w(wX) + inv_w(wY)),
        ("commYZ", wY + wZ + inv_w(wY) + inv_w(wZ)),
        ("commZX", wZ + wX + inv_w(wZ) + inv_w(wX)),
    ):
        c = prove_loop_trivial(start, loop)
        certs[name] = {"word": loop, "steps": c}
        print(f"  Cert {name}: {len(c)} elementary steps")

    # 2. All 108 half-face sigma transitions!
    # For each half-face hf (0..107) on cell cid with canonical dart d = hf_rep[hf]:
    # Let d' = sigma(d) on cell cid' with shift (dx, dy, dz) in {-1, 0, 1}^3.
    # We need to prove:
    #   cell_rep_words[cid] + cmove(cell_off[cid], d) + "S"
    #   == wX^dx + wY^dy + wZ^dz + cell_rep_words[cid'] + cmove(cell_off[cid'], d')!
    # Equivalently, loop = LHS + inv(RHS) reduces to ""!
    # Wait: because sigma is an involution, we only need ONE direction per UNDIRECTED physical face
    # (54 faces!), OR doing all 108 is still tiny! Let's check how many total steps for all 54 faces vs 108!
    def shift_word(dx: int, dy: int, dz: int) -> str:
        def pow_w(w, e):
            if e == 0: return ""
            return (w * e) if e > 0 else (inv_w(w) * (-e))
        return pow_w(wX, dx) + pow_w(wY, dy) + pow_w(wZ, dz)

    hf_certs = []
    tot_hf_steps = 0
    for hf, d in enumerate(hf_rep):
        cid = tbl["g_cell"][d]
        sd = tbl["g_sigma"][d]
        cid2 = tbl["g_cell"][sd]
        dx, dy, dz = tbl["g_dx"][d], tbl["g_dy"][d], tbl["g_dz"][d]
        lhs = cell_rep_words[cid] + cmove(tbl["cell_d_off"][cid], d) + "S"
        rhs = shift_word(dx, dy, dz) + cell_rep_words[cid2] + cmove(tbl["cell_d_off"][cid2], sd)
        loop = lhs + inv_w(rhs)
        assert run_w(start, loop) == start
        c = prove_loop_trivial(start, loop)
        tot_hf_steps += len(c)
        hf_certs.append({
            "hf": hf, "d": d, "cid": cid, "sd": sd, "cid2": cid2,
            "shift": [dx, dy, dz], "lhs": lhs, "rhs": rhs, "steps": c,
        })
    print(f"  All 108 half-face sigma certs verified! Total steps = {tot_hf_steps} (avg {tot_hf_steps/108:.1f}/hf)")

    return {
        "r0": r0,
        "wX": wX, "wY": wY, "wZ": wZ,
        "cell_rep_words": cell_rep_words,
        "comm_certs": certs,
        "hf_certs": hf_certs,
    }


def main() -> None:
    lp = load_lean_protos()
    tbl = align_a15_to_lean_protos(lp)
    certs = build_rewrite_certificates(tbl, lp)
    out = {
        "a15_lean_aligned": tbl,
        "z12_auts": lp["Z12"]["auts"],
        "z14_auts": lp["Z14"]["auts"],
        "certs": certs,
    }
    out_path = ROOT / "experiments" / "results" / "S14_lean_tables.json"
    out_path.write_text(json.dumps(out))
    print(f"Saved Lean tables & verified certs -> {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
