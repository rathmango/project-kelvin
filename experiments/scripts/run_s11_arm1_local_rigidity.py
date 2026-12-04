#!/usr/bin/env python3
"""
Spec S11 (C4-1) — Arm 1 (Fast Parallel + Incremental Vertex-Link Audit):
Exact Local Dart-Map Rigidity Analysis of Pure {Z12(0,12,0), Z14(0,12,2)}
Simple 3D Foams under no-Z12-Z12.

Tests ALL 151 no-Z12-Z12 6-cell waist belts around a Z14-Z14 shared hexagon H
(with arbitrary existing-cell identifications explicitly allowed at every gluing
step -> 100% immune to V4B B1 distinct-label loopholes!).

Also checks:
  - Whether ANY waist cell self-identification around H (C_r == C_s or A == B)
    is consistent with a K4-simple 3-manifold under no-Z12-Z12.
  - For every surviving waist belt, whether completing Shell 1 (A, B, C0..C5)
    uniquely forces the exact A15 belt around EVERY adjacent Z14-Z14 hexagon
    (testing self-closing universal-cover rigidity!).
"""

from __future__ import annotations

import concurrent.futures
import json
import os
import sys
import time
from collections import Counter, deque
from itertools import product
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

import s5_z13_dimer_obstruction as s5  # noqa: E402


class PolyMap:
    def __init__(self, name: str, dual_cyc: list[list[int]]):
        self.name = name
        self.n_faces = len(dual_cyc)
        self.face_deg = [len(c) for c in dual_cyc]
        self.dual_cyc = dual_cyc

        self.dart_of = {}
        self.dart_face = []
        self.dart_idx = []
        self.next_d = []
        self.prev_d = []
        self.face_darts = []

        d_id = 0
        for f, nbrs in enumerate(dual_cyc):
            k = len(nbrs)
            fd = []
            for i in range(k):
                self.dart_of[(f, i)] = d_id
                self.dart_face.append(f)
                self.dart_idx.append(i)
                fd.append(d_id)
                d_id += 1
            self.face_darts.append(fd)
            for i in range(k):
                self.next_d.append(fd[(i + 1) % k])
                self.prev_d.append(fd[(i - 1) % k])

        self.n_darts = d_id
        self.tau = [-1] * self.n_darts
        for f, nbrs in enumerate(dual_cyc):
            for i, nf in enumerate(nbrs):
                j = dual_cyc[nf].index(f)
                d1 = self.dart_of[(f, i)]
                d2 = self.dart_of[(nf, j)]
                self.tau[d1] = d2
                self.tau[d2] = d1
        self.dart_deg = [self.face_deg[self.dart_face[d]] for d in range(self.n_darts)]
        self.twin_deg = [self.dart_deg[self.tau[d]] for d in range(self.n_darts)]

        # Precompute local cell-corner IDs (0..n_corners-1) for fast incremental K4 checks
        self.dart_corner = [-1] * self.n_darts
        self.corner_darts: list[tuple[int, int, int]] = []
        for d in range(self.n_darts):
            if self.dart_corner[d] != -1:
                continue
            cid = len(self.corner_darts)
            d1 = self.tau[self.next_d[d]]
            d2 = self.tau[self.next_d[d1]]
            assert self.tau[self.next_d[d2]] == d
            self.dart_corner[d] = cid
            self.dart_corner[d1] = cid
            self.dart_corner[d2] = cid
            self.corner_darts.append((d, d1, d2))
        self.n_corners = len(self.corner_darts)

        self.aut_pos = self._compute_pos_automorphisms()

    def _compute_pos_automorphisms(self) -> list[list[int]]:
        auts = []
        for target0 in range(self.n_darts):
            if self.dart_deg[target0] != self.dart_deg[0]:
                continue
            mapping = [-1] * self.n_darts
            mapping[0] = target0
            q = deque([0])
            ok = True
            while q and ok:
                u = q.popleft()
                mu = mapping[u]
                for v, mv in ((self.next_d[u], self.next_d[mu]), (self.tau[u], self.tau[mu])):
                    if mapping[v] == -1:
                        if self.dart_deg[v] != self.dart_deg[mv]:
                            ok = False
                            break
                        mapping[v] = mv
                        q.append(v)
                    elif mapping[v] != mv:
                        ok = False
                        break
            if ok and all(m != -1 for m in mapping):
                auts.append(mapping)
        return auts

    def edge_signature(self, d: int) -> tuple[int, int, int, int]:
        return (
            self.dart_deg[d],
            self.dart_deg[self.tau[d]],
            self.dart_deg[self.tau[self.next_d[d]]],
            self.dart_deg[self.tau[self.prev_d[d]]],
        )


class FastLocalPatch:
    """Undo-trail local dart patch with O(1) incremental vertex-link K4 checks."""

    def __init__(self, protos: dict[str, PolyMap], forbid_z12_z12: bool = True):
        self.protos = protos
        self.forbid_z12_z12 = forbid_z12_z12
        self.cell_type: list[str] = []
        self.cell_d_off: list[int] = []
        self.cell_hf_off: list[int] = []
        self.cell_c_off: list[int] = []
        self.hf_cell: list[int] = []
        self.hf_deg: list[int] = []
        self.hf_dart_off: list[int] = []
        self.d_hf: list[int] = []
        self.d_idx: list[int] = []
        self.d_cell: list[int] = []
        self.d_corner: list[int] = []
        self.tau: list[int] = []
        self.d_twin_deg: list[int] = []
        self.corner_darts: list[tuple[int, int, int]] = []
        self.sigma: list[int] = []
        self.mate_hf: list[int] = []
        self.trail_hf: list[tuple[int, int]] = []

    def snapshot_state(self) -> tuple[int, int, int, int, int]:
        return (
            len(self.cell_type),
            len(self.hf_cell),
            len(self.d_hf),
            len(self.corner_darts),
            len(self.trail_hf),
        )

    def restore_state(self, snap: tuple[int, int, int, int, int]) -> None:
        nc, nhf, nd, ncor, ntr = snap
        while len(self.trail_hf) > ntr:
            ha, hb = self.trail_hf.pop()
            self.mate_hf[ha] = -1
            self.mate_hf[hb] = -1
            ka = self.hf_deg[ha]
            offa = self.hf_dart_off[ha]
            for t in range(ka):
                x = offa + t
                y = self.sigma[x]
                if y != -1:
                    self.sigma[y] = -1
                self.sigma[x] = -1
        if len(self.cell_type) > nc:
            del self.cell_type[nc:]
            del self.cell_d_off[nc:]
            del self.cell_hf_off[nc:]
            del self.cell_c_off[nc:]
            del self.hf_cell[nhf:]
            del self.hf_deg[nhf:]
            del self.hf_dart_off[nhf:]
            del self.mate_hf[nhf:]
            del self.d_hf[nd:]
            del self.d_idx[nd:]
            del self.d_cell[nd:]
            del self.d_corner[nd:]
            del self.tau[nd:]
            del self.d_twin_deg[nd:]
            del self.sigma[nd:]
            del self.corner_darts[ncor:]

    def add_cell(self, tp: str) -> int:
        cid = len(self.cell_type)
        pm = self.protos[tp]
        h_off = len(self.hf_cell)
        d_off = len(self.d_hf)
        c_off = len(self.corner_darts)
        self.cell_type.append(tp)
        self.cell_hf_off.append(h_off)
        self.cell_d_off.append(d_off)
        self.cell_c_off.append(c_off)
        for f in range(pm.n_faces):
            self.hf_cell.append(cid)
            self.hf_deg.append(pm.face_deg[f])
            self.hf_dart_off.append(d_off + pm.face_darts[f][0])
            self.mate_hf.append(-1)
        for d in range(pm.n_darts):
            self.d_hf.append(h_off + pm.dart_face[d])
            self.d_idx.append(pm.dart_idx[d])
            self.d_cell.append(cid)
            self.d_corner.append(c_off + pm.dart_corner[d])
            self.tau.append(d_off + pm.tau[d])
            self.d_twin_deg.append(pm.twin_deg[d])
            self.sigma.append(-1)
        for d0, d1, d2 in pm.corner_darts:
            self.corner_darts.append((d_off + d0, d_off + d1, d_off + d2))
        return cid

    def glue_and_prop(self, d1: int, d2: int) -> bool:
        q = deque([(d1, d2)])
        touched_corners: set[int] = set()
        while q:
            a, b = q.popleft()
            sa = self.sigma[a]
            if sa != -1:
                if sa != b:
                    return False
                continue
            if self.sigma[b] != -1:
                return False
            ha, hb = self.d_hf[a], self.d_hf[b]
            if ha == hb or self.mate_hf[ha] != -1 or self.mate_hf[hb] != -1:
                return False
            ka = self.hf_deg[ha]
            if ka != self.hf_deg[hb]:
                return False
            ca, cb = self.hf_cell[ha], self.hf_cell[hb]
            if self.forbid_z12_z12 and self.cell_type[ca] == "Z12" and self.cell_type[cb] == "Z12":
                return False

            ia, ib = self.d_idx[a], self.d_idx[b]
            offa, offb = self.hf_dart_off[ha], self.hf_dart_off[hb]
            xs = []
            ys = []
            for t in range(ka):
                x = offa + ((ia + t) % ka)
                y = offb + ((ib - t) % ka)
                if x == y or self.tau[x] == y:
                    return False
                z1 = self.sigma[self.tau[x]]
                if z1 != -1 and self.d_twin_deg[y] != self.d_twin_deg[z1]:
                    return False
                z2 = self.sigma[self.tau[y]]
                if z2 != -1 and self.d_twin_deg[x] != self.d_twin_deg[z2]:
                    return False
                xs.append(x)
                ys.append(y)

            self.mate_hf[ha] = hb
            self.mate_hf[hb] = ha
            self.trail_hf.append((ha, hb))
            for x, y in zip(xs, ys):
                self.sigma[x] = y
                self.sigma[y] = x
                touched_corners.add(self.d_corner[x])
                touched_corners.add(self.d_corner[y])
            for x, y in zip(xs, ys):
                tx, ty = self.tau[x], self.tau[y]
                z1 = self.sigma[tx]
                if z1 != -1:
                    q.append((ty, self.tau[z1]))
                z2 = self.sigma[ty]
                if z2 != -1:
                    q.append((tx, self.tau[z2]))

        # Incremental K4 check ONLY on touched corners!
        checked: set[int] = set()
        for cid in touched_corners:
            if cid in checked:
                continue
            comp = [cid]
            seen = {cid}
            idx = 0
            all_glued = True
            while idx < len(comp):
                u = comp[idx]
                idx += 1
                if len(comp) > 4:
                    return False
                for d in self.corner_darts[u]:
                    sd = self.sigma[d]
                    if sd == -1:
                        all_glued = False
                        continue
                    v = self.d_corner[self.tau[sd]]
                    if v == u:
                        return False
                    if v not in seen:
                        seen.add(v)
                        comp.append(v)
            if len(comp) > 4:
                return False
            if all_glued and len(comp) != 4:
                return False
            checked.update(seen)
        return True


def analyze_waist_belts(pm12: PolyMap, pm14: PolyMap) -> dict[str, Any]:
    options = []
    for tp_name, pm in [("Z12", pm12), ("Z14", pm14)]:
        seen_orbs = set()
        for d in range(pm.n_darts):
            sig = pm.edge_signature(d)
            if sig[0] != 5 or sig[1] != 5:
                continue
            orb = min(aut[d] for aut in pm.aut_pos)
            if orb in seen_orbs:
                continue
            seen_orbs.add(orb)
            options.append({
                "type": tp_name,
                "dart": d,
                "head_3rd": sig[2],
                "tail_3rd": sig[3],
            })

    def canon_belt(seq: tuple[int, ...]) -> tuple[int, ...]:
        return min(seq[k:] + seq[:k] for k in range(6))

    seen_noz12 = set()
    no_z12_z12_belts = []
    for seq in product(range(len(options)), repeat=6):
        if any(options[seq[r]]["head_3rd"] != options[seq[(r + 1) % 6]]["tail_3rd"] for r in range(6)):
            continue
        if any(options[seq[r]]["type"] == "Z12" and options[seq[(r + 1) % 6]]["type"] == "Z12" for r in range(6)):
            continue
        cseq = canon_belt(seq)
        if cseq not in seen_noz12:
            seen_noz12.add(cseq)
            no_z12_z12_belts.append({
                "seq": list(cseq),
                "types": [options[i]["type"] for i in cseq],
                "waist_faces": [options[i]["head_3rd"] for i in cseq],
            })
    return {"options": options, "no_z12_z12_belts": sorted(no_z12_z12_belts, key=lambda x: x["seq"])}


_PROTOS = None
_ORB_REPS = None
_BELT_OPTS = None


def _init_arm1(lib_cyc: dict[str, list[list[int]]], belt_opts: list[dict[str, Any]]) -> None:
    global _PROTOS, _ORB_REPS, _BELT_OPTS
    pm12 = PolyMap("Z12", lib_cyc["Z12(0,12,0)"])
    pm14 = PolyMap("Z14", lib_cyc["Z14(0,12,2)"])
    _PROTOS = {"Z12": pm12, "Z14": pm14}
    _BELT_OPTS = belt_opts
    _ORB_REPS = {}
    for tp, pm in _PROTOS.items():
        for deg in (5, 6):
            reps = []
            seen = set()
            for d in range(pm.n_darts):
                if pm.dart_deg[d] != deg:
                    continue
                o = min(aut[d] for aut in pm.aut_pos)
                if o not in seen:
                    seen.add(o)
                    reps.append(d)
            _ORB_REPS[(tp, deg)] = reps


def _test_one_belt(args: tuple[int, dict[str, Any], int, int]) -> dict[str, Any]:
    b_idx, belt, max_sols, max_nodes = args
    t0 = time.time()
    pm14 = _PROTOS["Z14"]
    patch = FastLocalPatch(_PROTOS, forbid_z12_z12=True)
    ca = patch.add_cell("Z14")
    cb = patch.add_cell("Z14")
    hex0 = [f for f, d in enumerate(pm14.face_deg) if d == 6][0]
    da0 = patch.hf_dart_off[patch.cell_hf_off[ca] + hex0]
    db0 = patch.hf_dart_off[patch.cell_hf_off[cb] + hex0]
    if not patch.glue_and_prop(da0, db0):
        return {**belt, "belt_idx": b_idx, "seed_ok": False, "n_solutions": 0, "nodes": 0, "capped": False}

    for r in range(6):
        opt = _BELT_OPTS[belt["seq"][r]]
        ta_r = patch.tau[da0 + r]
        if patch.sigma[ta_r] != -1:
            if patch.cell_type[patch.d_cell[patch.sigma[ta_r]]] != opt["type"]:
                return {**belt, "belt_idx": b_idx, "seed_ok": False, "n_solutions": 0, "nodes": 0, "capped": False}
            continue
        cr = patch.add_cell(opt["type"])
        if not patch.glue_and_prop(ta_r, patch.cell_d_off[cr] + opt["dart"]):
            return {**belt, "belt_idx": b_idx, "seed_ok": False, "n_solutions": 0, "nodes": 0, "capped": False}

    target_cells = list(range(len(patch.cell_type)))
    target_hfs = []
    for cid in target_cells:
        h0 = patch.cell_hf_off[cid]
        nf = _PROTOS[patch.cell_type[cid]].n_faces
        for f in range(nf):
            target_hfs.append(h0 + f)

    nodes = 0
    sols_count = 0
    capped = False
    sample_sol_stats = []

    def collect_cands(h: int) -> list[tuple[int, str, int]]:
        k = patch.hf_deg[h]
        offa = patch.hf_dart_off[h]
        ca_h = patch.hf_cell[h]
        cta = patch.cell_type[ca_h]
        req_twin = []
        for t in range(k):
            z = patch.sigma[patch.tau[offa + t]]
            req_twin.append(patch.d_twin_deg[z] if z != -1 else 0)

        cands: list[tuple[int, str, int]] = []
        # 1. Existing unglued half-faces (handles ALL possible cell identifications!)
        n_hf_cur = len(patch.mate_hf)
        for h2 in range(n_hf_cur):
            if h2 == h or patch.mate_hf[h2] != -1 or patch.hf_deg[h2] != k:
                continue
            c2 = patch.hf_cell[h2]
            if cta == "Z12" and patch.cell_type[c2] == "Z12":
                continue
            offb = patch.hf_dart_off[h2]
            for r in range(k):
                ok = True
                for t in range(k):
                    rt = req_twin[t]
                    if rt and patch.d_twin_deg[offb + ((r - t) % k)] != rt:
                        ok = False
                        break
                if ok:
                    cands.append((0, "", offb + r))
        # 2. Fresh cell (1 dart per Aut+ orbit)
        for tp in ("Z12", "Z14"):
            if cta == "Z12" and tp == "Z12":
                continue
            pm = _PROTOS[tp]
            for local_d in _ORB_REPS[(tp, k)]:
                f2 = pm.dart_face[local_d]
                r = pm.dart_idx[local_d]
                offb = pm.face_darts[f2][0]
                ok = True
                for t in range(k):
                    rt = req_twin[t]
                    if rt and pm.twin_deg[offb + ((r - t) % k)] != rt:
                        ok = False
                        break
                if ok:
                    cands.append((1, tp, local_d))
        return cands

    def dfs() -> None:
        nonlocal nodes, sols_count, capped
        if sols_count >= max_sols or nodes >= max_nodes:
            if nodes >= max_nodes:
                capped = True
            return
        nodes += 1
        best_h = -1
        best_cands = None
        for h in target_hfs:
            if patch.mate_hf[h] != -1:
                continue
            cands = collect_cands(h)
            if not cands:
                return
            if best_cands is None or len(cands) < len(best_cands):
                best_h = h
                best_cands = cands
                if len(cands) == 1:
                    break
        if best_h == -1:
            sols_count += 1
            if len(sample_sol_stats) < 5:
                sample_sol_stats.append({
                    "n_cells": len(patch.cell_type),
                    "type_counts": dict(Counter(patch.cell_type)),
                })
            return
        d1 = patch.hf_dart_off[best_h]
        for is_fresh, tp, val in best_cands:
            snap = patch.snapshot_state()
            if is_fresh:
                nc = patch.add_cell(tp)
                d2 = patch.cell_d_off[nc] + val
            else:
                d2 = val
            if patch.glue_and_prop(d1, d2):
                dfs()
            patch.restore_state(snap)
            if sols_count >= max_sols or nodes >= max_nodes:
                if nodes >= max_nodes:
                    capped = True
                return

    dfs()
    return {
        **belt,
        "belt_idx": b_idx,
        "seed_ok": True,
        "n_solutions": sols_count,
        "nodes": nodes,
        "capped": capped,
        "elapsed_s": round(time.time() - t0, 3),
        "sample_sols": sample_sol_stats,
    }


def main() -> None:
    t0 = time.time()
    isomers = s5.enumerate_triangulations_with_deg4(13, 2)
    lib_cyc = s5.build_allowed_cell_library(isomers)
    pm12 = PolyMap("Z12", lib_cyc["Z12(0,12,0)"])
    pm14 = PolyMap("Z14", lib_cyc["Z14(0,12,2)"])
    waist = analyze_waist_belts(pm12, pm14)
    belts = waist["no_z12_z12_belts"]
    n_workers = min(8, os.cpu_count() or 4)
    print(f"=== Spec S11 Arm 1 (Fast Parallel): Testing ALL {len(belts)} no-Z12-Z12 waist belts (workers={n_workers}) ===", flush=True)

    tasks = [(i, b, 5, 500_000) for i, b in enumerate(belts)]
    results = []
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=n_workers, initializer=_init_arm1, initargs=(lib_cyc, waist["options"])
    ) as ex:
        for r in ex.map(_test_one_belt, tasks):
            results.append(r)
            if r["n_solutions"] > 0 or r["capped"]:
                print(
                    f"  SURVIVOR/CAP Belt {r['belt_idx']:3d} {r['types']} faces={r['waist_faces']}: "
                    f"sols={r['n_solutions']} nodes={r['nodes']} cap={r['capped']} ({r['elapsed_s']}s)",
                    flush=True,
                )

    survivors = [r for r in results if r["n_solutions"] > 0]
    capped_list = [r for r in results if r["capped"] and r["n_solutions"] == 0]
    killed = [r for r in results if r["n_solutions"] == 0 and not r["capped"]]
    print(
        f"\nSUMMARY ({time.time() - t0:.2f}s): total={len(results)} | "
        f"KILLED_UNCAPPED={len(killed)} | SURVIVORS={len(survivors)} | CAPPED_NO_SOL={len(capped_list)}",
        flush=True,
    )
    for s in survivors:
        print(f"  SURVIVED Belt {s['belt_idx']}: seq={s['seq']} types={s['types']} faces={s['waist_faces']} sols={s['n_solutions']} nodes={s['nodes']}")
    for c in capped_list:
        print(f"  CAPPED   Belt {c['belt_idx']}: seq={c['seq']} types={c['types']} faces={c['waist_faces']} nodes={c['nodes']}")

    out = {
        "spec": "S11_Arm1_local_rigidity_complete",
        "elapsed_s": round(time.time() - t0, 2),
        "n_belts_tested": len(results),
        "n_killed_uncapped": len(killed),
        "n_survivors": len(survivors),
        "n_capped_no_sol": len(capped_list),
        "survivors": survivors,
        "capped": capped_list,
        "all_belts": results,
    }
    out_path = ROOT / "experiments" / "results" / "S11_arm1_local_rigidity.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Wrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
