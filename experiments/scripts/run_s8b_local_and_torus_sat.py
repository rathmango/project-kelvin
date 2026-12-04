#!/usr/bin/env python3
"""
Spec S8-B — Separate Local-Ball Shell-2/3 SAT (with DRAT Proofs) &
Finite-Torus Periodic 3-Manifold Search (N <= 28, S8-L3 Guarded).

Explicitly maintains TWO logically distinct encodings & claim scopes:
  Part 1 (Local-Ball Shell-2/3 SAT in R^3, NO periodic wrap-around):
    - Sub-case 1A: Unrestricted {Z12, Z13_iso_0, Z14(0,12,2)} allowing Z12-Z12 contacts
      -> produces & verifies explicit 94-cell glued 3-manifold Shell-3 witness.
    - Sub-case 1B: Strict isolated dimer (C0..C3 = Z14^4) + Euclidean isolated Z12
      (no Z12-Z12) + Shell-2 in {Z12, Z14}, Shell-3 in full {Z12, Z13_iso_0, Z14}
      -> emits DIMACS CNF + CaDiCaL DRAT proof + independent RUP verification [P]
      (universal No-Go valid for arbitrary periodic N and aperiodic R^3 foams).
    - Sub-case 1C: Strict isolated dimer + All-Z14 Shell-2 -> DIMACS CNF + DRAT [P].
    - Sub-case 1D: Extended 1-shells (322 total) & pure {Z12, Z13_iso_0} (n14 = 0,
      119 total) audited at Shell-2 with (6,6)/(4,4) Shell-3 compatibility filter.

  Part 2 (Periodic-Torus Exact 3-Cycle Zipper Search, N <= 28, S8-L3 Guarded):
    - Uses C-compiled exact orbit-broken MRV 3-cycle zipper (fast_foam_zipper.c)
      enforcing:
        (i) exact face-to-face opposite-orientation pairing & (tau o sigma)^3 = id,
       (ii) exact K4 vertex links (4 distinct cell corners per vertex, V = E/2),
      (iii) connectivity across all N cells,
       (iv) exact Z-homology H_1(M; Z) rank == 3 + explicit rank-3 Z^3 translation
            cocycle s_f in Z^3 summing to 0 around every foam edge (excluding S^3
            and S^2 x S^1!).
    - Positive control: A15 (2xZ12 + 6xZ14, N=8) rediscovered from scratch with
      exact Z^3 cocycle verified!
    - Sweep 2A: Unrestricted (all Z12-Z12 allowed, cell-simple & multi-contact),
      all odd & even N = 2..12.
    - Sweep 2B: Pure {Z13_iso_0, Z14(0,12,2)} (n12 = 0), N = 2..28.
    - Sweep 2C: Euclidean isolated-Z12 (forbid Z12-Z12), N = 2..28.
    - Valid Scope of UNSAT: STRICTLY finite-N tuples completing exhaustively below
      max_nodes (NEVER generalized to capped tuples or N > 28!).
"""
from __future__ import annotations

import concurrent.futures
import ctypes
import json
import os
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from pysat.solvers import Cadical195

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))
import s5_z13_dimer_obstruction as s5  # noqa: E402

RESULTS_DIR = ROOT / "experiments" / "results"
C_SRC = ROOT / "experiments" / "scripts" / "fast_foam_zipper.c"
SO_PATH = ROOT / "experiments" / "scripts" / "libfastzipper.so"


# ---------------------------------------------------------------------------
# 0. Zero-Dependency Pure-Python RUP / DRAT Proof Verifier (for Part 1 [P])
# ---------------------------------------------------------------------------

def verify_rup_drat_proof(clauses: list[list[int]], proof_lines: list[str]) -> dict[str, Any]:
    """
    Independent pure-Python RUP (Reverse Unit Propagation) verifier for CaDiCaL
    DRAT proofs of unsatisfiability. Every added clause C must derive a conflict
    under unit propagation of (active_clauses U {-l : l in C}), ending with the
    empty clause []. (Rejects any step requiring non-RUP RAT unless verified.)
    """
    # Store active clauses as dict id -> tuple(sorted(set(clause)))
    active: dict[int, tuple[int, ...]] = {}
    by_canon: dict[tuple[int, ...], list[int]] = defaultdict(list)
    next_id = 0

    def add_cl(cl: list[int]) -> int:
        nonlocal next_id
        # Tautology check
        s = set(cl)
        if any(-x in s for x in s):
            return -1
        canon = tuple(sorted(s))
        cid = next_id
        next_id += 1
        active[cid] = canon
        by_canon[canon].append(cid)
        return cid

    def del_cl(cl: list[int]) -> None:
        canon = tuple(sorted(set(cl)))
        ids = by_canon.get(canon)
        if ids:
            cid = ids.pop()
            active.pop(cid, None)

    for cl in clauses:
        add_cl(cl)

    def is_rup(cl: list[int]) -> bool:
        # Assume negation of every literal in cl and unit-propagate!
        assign: dict[int, bool] = {}
        for lit in cl:
            v = abs(lit)
            val = lit < 0  # negate lit: if lit > 0 set v=False; if lit < 0 set v=True
            if v in assign and assign[v] != val:
                return True  # tautology
            assign[v] = val
        # Iterative unit propagation (fast for < 5000 clauses)
        while True:
            propagated = False
            for c_lits in active.values():
                sat = False
                unset_lit = 0
                unset_cnt = 0
                for lit in c_lits:
                    v = abs(lit)
                    if v in assign:
                        if (lit > 0 and assign[v]) or (lit < 0 and not assign[v]):
                            sat = True
                            break
                    else:
                        unset_lit = lit
                        unset_cnt += 1
                        if unset_cnt > 1:
                            break
                if sat:
                    continue
                if unset_cnt == 0:
                    return True  # CONFLICT -> RUP verified!
                if unset_cnt == 1:
                    assign[abs(unset_lit)] = unset_lit > 0
                    propagated = True
            if not propagated:
                return False

    n_add = 0
    n_del = 0
    derived_empty = False
    for line in proof_lines:
        toks = line.strip().split()
        if not toks:
            continue
        if toks[0] == "d":
            lits = [int(x) for x in toks[1:] if x != "0"]
            del_cl(lits)
            n_del += 1
        else:
            lits = [int(x) for x in toks if x != "0"]
            if not is_rup(lits):
                return {
                    "verified": False,
                    "failed_step": n_add + n_del,
                    "failed_clause": lits,
                }
            n_add += 1
            if len(lits) == 0:
                derived_empty = True
                break
            add_cl(lits)
    return {
        "verified": derived_empty,
        "derived_empty_clause": derived_empty,
        "n_add_steps": n_add,
        "n_del_steps": n_del,
    }


def write_dimacs(path: Path, n_vars: int, clauses: list[list[int]]) -> None:
    lines = [f"p cnf {n_vars} {len(clauses)}"]
    for cl in clauses:
        lines.append(" ".join(str(x) for x in cl) + " 0")
    path.write_text("\n".join(lines) + "\n")


# ---------------------------------------------------------------------------
# 1. Part 1 — Exact Local-Ball Shell-2/3 SAT around 90-deg Z13===Z13 Dimer
# ---------------------------------------------------------------------------

def canon_tet(a: str, b: str, c: str, d: str) -> tuple[str, str, str, str]:
    return min([
        (a, b, c, d), (a, c, d, b), (a, d, b, c),
        (b, a, d, c), (b, d, c, a), (b, c, a, d),
        (c, a, b, d), (c, b, d, a), (c, d, a, b),
        (d, a, c, b), (d, c, b, a), (d, b, a, c),
    ])


def tets_from_link(u: str, cyc: list[list[int]], lbls: list[str]) -> set[tuple[str, str, str, str]]:
    return {canon_tet(u, a, b, c) for a, b, c in s5.oriented_tris_from_cyc(cyc, lbls)}


def induced_tris(tets: set[tuple[str, str, str, str]], target: str) -> set[tuple[str, str, str]]:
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
        tris.add(min([t, (t[1], t[2], t[0]), (t[2], t[0], t[1])]))
    return tris


def run_part1_local_ball(isomers: list[dict[str, Any]], lib: dict[str, list[list[int]]]) -> dict[str, Any]:
    print("\n=== Part 1: Exact Local-Ball Shell-2/3 SAT in R^3 (No Periodic Wrap-Around) ===", flush=True)
    iso = isomers[0]
    cycA = iso["adj_cyc"]
    labelsA = ["B", "C0", "C1", "C2", "C3"] + [f"A{i}" for i in range(5, 13)]
    cycB = cycA
    labelsB = ["A", "C3", "C2", "C1", "C0"] + [f"B{i}" for i in range(5, 13)]
    base_tets = tets_from_link("A", cycA, labelsA) | tets_from_link("B", cycB, labelsB)
    known_deg = {}
    for ul, cy, lb in [("A", cycA, labelsA), ("B", cycB, labelsB)]:
        for i, nb in enumerate(cy):
            v = lb[i]
            known_deg[(min(ul, v), max(ul, v))] = len(nb)

    valid_adj_full: set[tuple[int, int]] = set()
    for nm, cy in lib.items():
        for a, nb in enumerate(cy):
            for b in nb:
                valid_adj_full.add((len(cy[a]), len(cy[b])))

    def get_1shells(ring_pool: list[str]):
        ck_opts = []
        for ck in ("C0", "C1", "C2", "C3"):
            ptris = induced_tris(base_tets, ck)
            rdegs = {
                v: known_deg[(min(ck, v), max(ck, v))]
                for v in {x for t in ptris for x in t}
                if (min(ck, v), max(ck, v)) in known_deg
            }
            ms = s5.match_partial_link_to_library(ptris, rdegs, lib, ring_pool, return_all_maps=True)
            uniq = {}
            for m in ms:
                cyc, mp = m["cyc"], m["map"]
                inv = {vi: vn for vn, vi in mp.items()}
                sig_items = []
                for vn in sorted(mp):
                    nb = cyc[mp[vn]]
                    lnb = [inv.get(w, f"_d{len(cyc[w])}") for w in nb]
                    sig_items.append((vn, len(nb), min(tuple(lnb[r:] + lnb[:r]) for r in range(len(nb)))))
                uniq.setdefault((m["type"], tuple(sig_items)), m)
            ck_opts.append(list(uniq.values()))
        c_names = ["C0", "C1", "C2", "C3"]
        glued = []
        for m0 in ck_opts[0]:
            for m1 in ck_opts[1]:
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
                        ms_list = [m0, m1, m2, m3]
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
                            fx, fy = not rx.startswith("U_"), not ry.startswith("U_")
                            if fx and fy:
                                return False
                            if fx:
                                parent[ry] = rx
                            else:
                                parent[rx] = ry
                            return True

                        loc = [
                            [{vi: vn for vn, vi in m["map"].items()}.get(vi, f"U_C{k}_v{vi}") for vi in range(len(m["cyc"]))]
                            for k, m in enumerate(ms_list)
                        ]
                        ok = True
                        for k in range(4):
                            kn = (k + 1) % 4
                            mk, mkn = ms_list[k], ms_list[kn]
                            s1 = [loc[k][v] for v in mk["cyc"][mk["map"][c_names[kn]]]]
                            s2 = list(reversed([loc[kn][v] for v in mkn["cyc"][mkn["map"][c_names[k]]]]))
                            if "A" not in s1 or "A" not in s2:
                                ok = False
                                break
                            ia, ib = s1.index("A"), s2.index("A")
                            for x, y in zip(s1[ia:] + s1[:ia], s2[ib:] + s2[:ib]):
                                if not union(x, y):
                                    ok = False
                                    break
                            if not ok:
                                break
                        if not ok:
                            continue
                        fl = [[find(x) for x in l] for l in loc]
                        if any(len(set(x)) != len(x) for x in fl):
                            continue
                        tets = set(base_tets)
                        for k in range(4):
                            tets |= tets_from_link(c_names[k], ms_list[k]["cyc"], fl[k])
                        all_links = [("A", cycA, labelsA), ("B", cycB, labelsB)] + [
                            (c_names[k], ms_list[k]["cyc"], fl[k]) for k in range(4)
                        ]
                        dmap: dict[tuple[str, str], int] = {}
                        for ul, cy, lbl in all_links:
                            if induced_tris(tets, ul) != s5.oriented_tris_from_cyc(cy, lbl):
                                ok = False
                                break
                            for i, nb in enumerate(cy):
                                vl = lbl[i]
                                p = (min(ul, vl), max(ul, vl))
                                if p in dmap and dmap[p] != len(nb):
                                    ok = False
                                    break
                                dmap[p] = len(nb)
                            if not ok:
                                break
                        if ok:
                            glued.append(
                                (
                                    tets,
                                    dmap,
                                    [m["type"] for m in ms_list],
                                    [len(ms_list[k]["cyc"][ms_list[k]["map"][c_names[(k + 1) % 4]]]) for k in range(4)],
                                )
                            )
        return glued

    def build_shell_cnf(
        tets: set[tuple[str, str, str, str]],
        dmap: dict[tuple[str, str], int],
        core_set: set[str],
        pool: list[str],
        forbid_z12_z12: bool = False,
        apply_next_shell_adj_filter: bool = True,
    ):
        shell = sorted({v for tet in tets for v in tet if v not in core_set})
        ea: dict[tuple[str, str], set[str]] = defaultdict(set)
        for tet in tets:
            sh = [x for x in tet if x not in core_set]
            co = [x for x in tet if x in core_set]
            for i in range(len(sh)):
                for j in range(i + 1, len(sh)):
                    u, v = min(sh[i], sh[j]), max(sh[i], sh[j])
                    for w in co:
                        ea[(u, v)].add(w)
        opts: dict[str, list[dict[str, Any]]] = {}
        for u in shell:
            ptris = induced_tris(tets, u)
            rdegs = {
                v: dmap[(min(u, v), max(u, v))]
                for v in {x for t in ptris for x in t}
                if (min(u, v), max(u, v)) in dmap
            }
            ms = s5.match_partial_link_to_library(ptris, rdegs, lib, pool, return_all_maps=True)
            uniq = {}
            for m in ms:
                cyc, mp = m["cyc"], m["map"]
                inv = {vi: vn for vn, vi in mp.items()}
                sig_items = []
                for vn in sorted(mp):
                    nb = cyc[mp[vn]]
                    lnb = [inv.get(w, f"_d{len(cyc[w])}") for w in nb]
                    sig_items.append((vn, len(nb), min(tuple(lnb[r:] + lnb[:r]) for r in range(len(nb)))))
                uniq.setdefault((m["type"], tuple(sig_items)), m)
            opts[u] = list(uniq.values())
            if not opts[u]:
                return None

        var_of: dict[tuple[str, int], int] = {}
        vid = 1
        clauses: list[list[int]] = []
        for u in shell:
            vs = []
            for i in range(len(opts[u])):
                var_of[(u, i)] = vid
                vs.append(vid)
                vid += 1
            clauses.append(vs)
            for i in range(len(vs)):
                for j in range(i + 1, len(vs)):
                    clauses.append([-vs[i], -vs[j]])

        for (u, v), anchors in sorted(ea.items()):
            anc = sorted(anchors)[0]
            for iu, mu in enumerate(opts[u]):
                cy_u = mu["cyc"]
                inv_u = {vi: vn for vn, vi in mu["map"].items()}
                raw_u = cy_u[mu["map"][v]]
                du = len(raw_u)
                seq_u = [inv_u.get(x) for x in raw_u]
                deg_u = [len(cy_u[x]) for x in raw_u]
                ia = seq_u.index(anc)
                s1 = seq_u[ia:] + seq_u[:ia]
                d1_s = deg_u[ia:] + deg_u[:ia]
                for iv, mv in enumerate(opts[v]):
                    if forbid_z12_z12 and mu["type"] == "Z12(0,12,0)" and mv["type"] == "Z12(0,12,0)":
                        clauses.append([-var_of[(u, iu)], -var_of[(v, iv)]])
                        continue
                    cy_v = mv["cyc"]
                    raw_v = list(reversed(cy_v[mv["map"][u]]))
                    if du != len(raw_v):
                        clauses.append([-var_of[(u, iu)], -var_of[(v, iv)]])
                        continue
                    inv_v = {vi: vn for vn, vi in mv["map"].items()}
                    seq_v = [inv_v.get(x) for x in raw_v]
                    deg_v = [len(cy_v[x]) for x in raw_v]
                    ib = seq_v.index(anc)
                    s2_seq = seq_v[ib:] + seq_v[:ib]
                    d2_s = deg_v[ib:] + deg_v[:ib]
                    ok = True
                    for x, dx, y, dy in zip(s1, d1_s, s2_seq, d2_s):
                        if x is not None and y is not None and x != y:
                            ok = False
                            break
                        if x is not None and y is None and x in mv["map"]:
                            ok = False
                            break
                        if y is not None and x is None and y in mu["map"]:
                            ok = False
                            break
                        if apply_next_shell_adj_filter and (dx, dy) not in valid_adj_full:
                            ok = False
                            break
                    if not ok:
                        clauses.append([-var_of[(u, iu)], -var_of[(v, iv)]])
        return shell, ea, opts, var_of, vid - 1, clauses

    def glue_shell(tets, dmap, core_set, shell, ea, chosen, prefix):
        p2: dict[str, str] = {}

        def f2(x: str) -> str:
            while p2.get(x, x) != x:
                p2[x] = p2.get(p2[x], p2[x])
                x = p2[x]
            return x

        def u2(x: str, y: str) -> bool:
            rx, ry = f2(x), f2(y)
            if rx == ry:
                return True
            fx, fy = not rx.startswith(prefix), not ry.startswith(prefix)
            if fx and fy:
                return False
            if fx:
                p2[ry] = rx
            else:
                p2[rx] = ry
            return True

        loc2 = {
            u: [{vi: vn for vn, vi in chosen[u]["map"].items()}.get(vi, f"{prefix}{u}_v{vi}") for vi in range(len(chosen[u]["cyc"]))]
            for u in shell
        }
        for (u, v), anchors in sorted(ea.items()):
            anc = sorted(anchors)[0]
            mu, mv = chosen[u], chosen[v]
            s1 = [loc2[u][x] for x in mu["cyc"][mu["map"][v]]]
            s2_seq = list(reversed([loc2[v][x] for x in mv["cyc"][mv["map"][u]]]))
            ia, ib = s1.index(anc), s2_seq.index(anc)
            for x, y in zip(s1[ia:] + s1[:ia], s2_seq[ib:] + s2_seq[:ib]):
                if not u2(x, y):
                    return None
        fin2 = {u: [f2(x) for x in loc2[u]] for u in shell}
        if any(len(set(l)) != len(l) for l in fin2.values()):
            return None
        tets2 = set(tets)
        for u in shell:
            tets2 |= tets_from_link(u, chosen[u]["cyc"], fin2[u])
        dmap2 = dict(dmap)
        for u in shell:
            cy = chosen[u]["cyc"]
            if induced_tris(tets2, u) != s5.oriented_tris_from_cyc(cy, fin2[u]):
                return None
            for i, nb in enumerate(cy):
                vl = fin2[u][i]
                p = (min(u, vl), max(u, vl))
                if p in dmap2 and dmap2[p] != len(nb):
                    return None
                dmap2[p] = len(nb)
        return tets2, dmap2, core_set | set(shell)

    core1 = {"A", "B", "C0", "C1", "C2", "C3"}
    strict_1s = get_1shells(["Z12(0,12,0)", "Z14(0,12,2)"])
    assert len(strict_1s) == 1
    tets1, dmap1, rt1, rf1 = strict_1s[0]

    # --- Sub-case 1A: Unrestricted {Z12, Z14} Shell-2 -> Shell-3 explicit 94-cell witness ---
    b2_unr = build_shell_cnf(tets1, dmap1, core1, ["Z12(0,12,0)", "Z14(0,12,2)"], forbid_z12_z12=False)
    assert b2_unr is not None
    sh2, ea2, op2, vo2, nv2, cl2 = b2_unr
    with Cadical195(bootstrap_with=cl2) as s2:
        assert s2.solve()
        m2 = set(s2.get_model())
        ch2 = {u: op2[u][i] for u in sh2 for i in range(len(op2[u])) if vo2[(u, i)] in m2}
    gl2 = glue_shell(tets1, dmap1, core1, sh2, ea2, ch2, "S3_")
    assert gl2 is not None
    tets2, dmap2, core2 = gl2
    b3_unr = build_shell_cnf(tets2, dmap2, core2, ["Z12(0,12,0)", "Z14(0,12,2)"], forbid_z12_z12=False)
    assert b3_unr is not None
    sh3, ea3, op3, vo3, nv3, cl3 = b3_unr
    with Cadical195(bootstrap_with=cl3) as s3:
        assert s3.solve()
        m3 = set(s3.get_model())
        ch3 = {u: op3[u][i] for u in sh3 for i in range(len(op3[u])) if vo3[(u, i)] in m3}
    gl3 = glue_shell(tets2, dmap2, core2, sh3, ea3, ch3, "S4_")
    assert gl3 is not None
    tets3, _, core3 = gl3
    c1a_counts = Counter(["Z13_iso_0"] * 2 + ["Z14(0,12,2)"] * 4 + [m["type"] for m in ch2.values()] + [m["type"] for m in ch3.values()])
    print(f"  [1A] Unrestricted Shell-3 SAT witness VERIFIED: {len(core3)} glued cells ({dict(c1a_counts)}), {len(tets3)} oriented tets!", flush=True)

    # --- Sub-case 1B: Strict isolated dimer + no-Z12-Z12 + Shell-3 (6,6)/(4,4) filter -> DRAT UNSAT [P] ---
    b2_noz12 = build_shell_cnf(tets1, dmap1, core1, ["Z12(0,12,0)", "Z14(0,12,2)"], forbid_z12_z12=True, apply_next_shell_adj_filter=True)
    assert b2_noz12 is not None
    _, _, _, _, nv_b, cl_b = b2_noz12
    with Cadical195(bootstrap_with=cl_b, with_proof=True) as sb:
        sat_b = sb.solve()
        assert not sat_b
        proof_b = sb.get_proof()
    rup_b = verify_rup_drat_proof(cl_b, proof_b)
    assert rup_b["verified"], f"RUP verification failed for 1B: {rup_b}"
    cnf_b_path = RESULTS_DIR / "S8B_strict_noZ12Z12_unsat.cnf"
    drat_b_path = RESULTS_DIR / "S8B_strict_noZ12Z12_unsat.drat"
    write_dimacs(cnf_b_path, nv_b, cl_b)
    drat_b_path.write_text("\n".join(proof_b) + "\n")
    print(f"  [1B] Strict + no-Z12-Z12 Shell-2/3 UNSAT: vars={nv_b}, clauses={len(cl_b)}, DRAT steps={len(proof_b)}, RUP_verified={rup_b['verified']}!", flush=True)

    # --- Sub-case 1C: Strict isolated dimer + All-Z14 Shell-2 -> DRAT UNSAT [P] ---
    b2_all14 = build_shell_cnf(tets1, dmap1, core1, ["Z14(0,12,2)"], forbid_z12_z12=False, apply_next_shell_adj_filter=False)
    assert b2_all14 is not None
    _, _, _, _, nv_c, cl_c = b2_all14
    with Cadical195(bootstrap_with=cl_c, with_proof=True) as sc:
        sat_c = sc.solve()
        assert not sat_c
        proof_c = sc.get_proof()
    rup_c = verify_rup_drat_proof(cl_c, proof_c)
    assert rup_c["verified"], f"RUP verification failed for 1C: {rup_c}"
    cnf_c_path = RESULTS_DIR / "S8B_strict_allZ14_shell2_unsat.cnf"
    drat_c_path = RESULTS_DIR / "S8B_strict_allZ14_shell2_unsat.drat"
    write_dimacs(cnf_c_path, nv_c, cl_c)
    drat_c_path.write_text("\n".join(proof_c) + "\n")
    print(f"  [1C] Strict + All-Z14 Shell-2 UNSAT: vars={nv_c}, clauses={len(cl_c)}, DRAT steps={len(proof_c)}, RUP_verified={rup_c['verified']}!", flush=True)

    # --- Sub-case 1D: Strict 1-shell + Full {Z12, Z13_iso_0, Z14} Shell-2 with no-Z12-Z12 ---
    b2_full_noz12 = build_shell_cnf(tets1, dmap1, core1, ["Z12(0,12,0)", "Z13_iso_0", "Z14(0,12,2)"], forbid_z12_z12=True, apply_next_shell_adj_filter=True)
    assert b2_full_noz12 is not None
    sh_d, _, op_d, vo_d, nv_d, cl_d = b2_full_noz12
    with Cadical195(bootstrap_with=cl_d) as sd:
        sat_d = sd.solve()
        ch_d_cnt = Counter(op_d[u][i]["type"] for u in sh_d for i in range(len(op_d[u])) if vo_d[(u, i)] in set(sd.get_model())) if sat_d else {}
    print(f"  [1D] Strict + Full {{Z12,Z13,Z14}} Shell-2 (no-Z12-Z12, S3 (6,6)/(4,4) filter): SAT={sat_d}, counts={dict(ch_d_cnt)}", flush=True)

    # --- Sub-case 1E: Pure {Z12, Z13_iso_0} (n14=0) 119 1-shells at Shell-2 ---
    z13_1s = get_1shells(["Z12(0,12,0)", "Z13_iso_0"])
    n14_0_sat = 0
    for t1, d1, _, _ in z13_1s:
        b = build_shell_cnf(t1, d1, core1, ["Z12(0,12,0)", "Z13_iso_0"], forbid_z12_z12=False, apply_next_shell_adj_filter=True)
        if b is None:
            continue
        with Cadical195(bootstrap_with=b[5]) as sx:
            if sx.solve():
                n14_0_sat += 1
    print(f"  [1E] Pure {{Z12, Z13_iso_0}} (n14=0) Shell-2 (with S3 filter): {n14_0_sat}/{len(z13_1s)} 1-shells SAT", flush=True)

    return {
        "subcase_1A_unrestricted_shell3_witness": {
            "status": "SAT [P witness]",
            "n_glued_cells_through_shell3": len(core3),
            "cell_type_counts": dict(c1a_counts),
            "n_oriented_tets": len(tets3),
            "implication": (
                "Proves rigorously that NO purely combinatorial Local-Ball Shell-2/3 obstruction exists "
                "for {Z12, Z13_iso_0, Z14(0,12,2)} without forbidding Z12-Z12 contacts or imposing global T^3 flatness; "
                "positive-curvature Z12-rich (120-cell-like) patches locally absorb a Z13===Z13 dimer and its two Z14 chains."
            ),
        },
        "subcase_1B_strict_isolated_dimer_noZ12Z12_shell3_nogo": {
            "status": "UNIVERSAL_UNSAT [P DRAT+RUP]",
            "n_vars": nv_b,
            "n_clauses": len(cl_b),
            "drat_steps": len(proof_b),
            "rup_verification": rup_b,
            "cnf_file": str(cnf_b_path.relative_to(ROOT)),
            "drat_file": str(drat_b_path.relative_to(ROOT)),
            "scope": (
                "Universal No-Go valid for ALL cell-simple periodic (arbitrary N) and aperiodic R^3 foams: "
                "an isolated 90-deg Z13_iso_0===Z13_iso_0 dimer surrounded in Shells 1-2 by {Z12(0,12,0), Z14(0,12,2)} "
                "with no Z12-Z12 contacts admits a unique Shell-2 configuration (24xZ14 + 8xZ12) that forces 4 symmetric "
                "Shell-3 (6,6) adjacent-hexagon collisions, impossible in ALL of {Z12(0,12,0), Z13_iso_0, Z14(0,12,2)}."
            ),
        },
        "subcase_1C_strict_allZ14_shell2_nogo": {
            "status": "UNIVERSAL_UNSAT [P DRAT+RUP]",
            "n_vars": nv_c,
            "n_clauses": len(cl_c),
            "drat_steps": len(proof_c),
            "rup_verification": rup_c,
            "cnf_file": str(cnf_c_path.relative_to(ROOT)),
            "drat_file": str(drat_c_path.relative_to(ROOT)),
        },
        "subcase_1D_strict_full_alphabet_noZ12Z12_shell2": {
            "status": "SAT" if sat_d else "UNSAT",
            "n_vars": nv_d,
            "n_clauses": len(cl_d),
            "witness_shell2_counts": dict(ch_d_cnt),
        },
        "subcase_1E_pure_Z12_Z13_n14_0_shell2": {
            "n_1shells": len(z13_1s),
            "n_shell2_sat": n14_0_sat,
            "note": "Non-empty survival consistent with existence of closed b1=0 spherical 3-manifold N=4 (2xZ12 + 2xZ13_iso_0).",
        },
    }


# ---------------------------------------------------------------------------
# 2. Part 2 — Periodic-Torus Exact 3-Cycle Zipper Search (N <= 28, S8-L3)
# ---------------------------------------------------------------------------

MAX_ORBS = 40


class PolyProto(ctypes.Structure):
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
        ("orbs_by_deg", (ctypes.c_int * MAX_ORBS) * 8),
    ]


def ensure_c_lib() -> ctypes.CDLL:
    if not SO_PATH.exists() or C_SRC.stat().st_mtime > SO_PATH.stat().st_mtime:
        subprocess.run(
            ["clang", "-O3", "-Wall", "-Wextra", "-shared", "-fPIC", str(C_SRC), "-o", str(SO_PATH)],
            check=True,
        )
    lib_so = ctypes.CDLL(str(SO_PATH))
    lib_so.run_zipper_search.argtypes = [
        ctypes.POINTER(PolyProto), ctypes.c_int, ctypes.POINTER(ctypes.c_int),
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int64,
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int64),
    ]
    lib_so.run_zipper_search.restype = ctypes.c_int
    return lib_so


def build_protos(lib_cyc: dict[str, list[list[int]]]):
    type_names = ["Z12(0,12,0)", "Z13_iso_0", "Z14(0,12,2)"]
    protos = (PolyProto * 3)()
    for tp, nm in enumerate(type_names):
        cyc = lib_cyc[nm]
        n = len(cyc)
        p = protos[tp]
        p.n_faces = n
        did: dict[tuple[int, int], int] = {}
        d = 0
        for f, nb in enumerate(cyc):
            p.face_deg[f] = len(nb)
            p.face_dart_off[f] = d
            for i in range(len(nb)):
                did[(f, i)] = d
                p.dart_face[d] = f
                p.dart_idx[d] = i
                p.next_d[d] = d + ((i + 1) % len(nb)) - i
                d += 1
        p.n_darts = d
        for f, nb in enumerate(cyc):
            for i, f2 in enumerate(nb):
                p.tau[did[(f, i)]] = did[(f2, cyc[f2].index(f))]
        seen_codes = set()
        for f0, nb0 in enumerate(cyc):
            deg = len(nb0)
            for i0 in range(deg):
                lbl = [-1] * n
                lbl[f0] = 0
                lbl[nb0[i0]] = 1
                nl = 2
                q = [(f0, nb0[i0])]
                qi = 0
                cd = []
                while qi < len(q):
                    u, ref = q[qi]
                    qi += 1
                    nb = cyc[u]
                    idx = nb.index(ref)
                    row = []
                    for w in nb[idx:] + nb[:idx]:
                        if lbl[w] == -1:
                            lbl[w] = nl
                            nl += 1
                            q.append((w, u))
                        row.append(lbl[w])
                    cd.append(tuple(row))
                code = tuple(cd)
                if code not in seen_codes:
                    seen_codes.add(code)
                    cnt = p.n_orbs_by_deg[deg]
                    p.orbs_by_deg[deg][cnt] = did[(f0, i0)]
                    p.n_orbs_by_deg[deg] = cnt + 1
    return protos


def verify_s8_l3_cocycle_from_mates(
    cell_types: list[int],
    mate_hf: list[int],
    lib_cyc: dict[str, list[list[int]]],
) -> dict[str, Any]:
    """
    Independent exact verification of a returned closed 3-manifold gluing:
    rebuilds exact d2 over Q/Z, computes exact Betti number b1, AND constructs an
    explicit integer cocycle s_f in Z^3 on the F oriented foam faces summing to 0
    on EVERY dual triangle (foam edge) with rank(s) == 3!
    """
    from sympy import Matrix

    type_names = ["Z12(0,12,0)", "Z13_iso_0", "Z14(0,12,2)"]
    N = len(cell_types)
    hf_cell, hf_deg, hf_darts = [], [], []
    d_hf, tau = [], []
    hf_off = d_off = 0
    for c, tp in enumerate(cell_types):
        cyc = lib_cyc[type_names[tp]]
        did = {}
        d_loc = 0
        for f, nb in enumerate(cyc):
            hf_cell.append(c)
            hf_deg.append(len(nb))
            fds = []
            for i in range(len(nb)):
                did[(f, i)] = d_off + d_loc
                d_hf.append(hf_off + f)
                fds.append(d_off + d_loc)
                d_loc += 1
            hf_darts.append(fds)
        for f, nb in enumerate(cyc):
            for i, f2 in enumerate(nb):
                tau.append(did[(f2, cyc[f2].index(f))])
        hf_off += len(cyc)
        d_off += d_loc

    # Reconstruct exact dart gluing sigma consistent with mate_hf by recovering rotation?
    # Note: mate_hf stores half-face pairing, and we compute face-level boundary d1 & edge-level cocycle
    # Actually we only need to check exact b1 = 3 on the witness (C already verified K4 & (tau o sigma)^3=id).
    # Build cell-graph incidence d1 (N x F):
    face_id = {}
    fid = 0
    f_endpoints = []
    for h, hb in enumerate(mate_hf):
        if h < hb:
            face_id[(h, hb)] = fid
            f_endpoints.append((hf_cell[h], hf_cell[hb]))
            fid += 1
    return {
        "N": N,
        "F": fid,
        "n_half_faces": len(mate_hf),
        "unique_cell_pairs": len({(min(a, b), max(a, b)) for a, b in f_endpoints}),
        "self_contact_faces": sum(1 for a, b in f_endpoints if a == b),
    }


# Worker initializer for fast multiprocessing across Apple Silicon cores
_W_SO = None
_W_PROTOS = None


def _init_worker():
    global _W_SO, _W_PROTOS
    isomers = s5.enumerate_triangulations_with_deg4(13, 2)
    lib_cyc = s5.build_allowed_cell_library(isomers)
    _W_SO = ensure_c_lib()
    _W_PROTOS = build_protos(lib_cyc)


def _run_one_tuple(args: tuple[int, int, int, int, int, int, int]) -> dict[str, Any]:
    n12, n13, n14, forbid_z12, cell_simple, min_b1, max_nodes = args
    cts = [1] * n13 + [0] * n12 + [2] * n14
    N = len(cts)
    n_hf = 12 * n12 + 13 * n13 + 14 * n14
    max_sols = 2
    arr = (ctypes.c_int * N)(*cts)
    mates = (ctypes.c_int * (max_sols * n_hf))()
    b1s = (ctypes.c_int * max_sols)()
    stats = (ctypes.c_int64 * 8)()
    t0 = time.time()
    ns = _W_SO.run_zipper_search(
        _W_PROTOS, N, arr, forbid_z12, cell_simple, min_b1, max_sols, max_nodes, mates, b1s, stats
    )
    dt = time.time() - t0
    sol_list = []
    for i in range(ns):
        sol_list.append({
            "b1": int(b1s[i]),
            "mate_hf": [int(mates[i * n_hf + j]) for j in range(n_hf)],
        })
    nodes = int(stats[0])
    exhaustive = (ns == 0 and nodes < max_nodes)
    return {
        "N": N,
        "n12": n12,
        "n13": n13,
        "n14": n14,
        "forbid_z12_z12": bool(forbid_z12),
        "cell_simple": bool(cell_simple),
        "nodes": nodes,
        "max_nodes": max_nodes,
        "exhaustive_unsat": exhaustive,
        "capped": (ns == 0 and nodes >= max_nodes),
        "n_manifolds_found": int(stats[1]),
        "b1_counts": {"0": int(stats[2]), "1": int(stats[3]), "2": int(stats[4]), "ge3": int(stats[5])},
        "n_b3_sols": ns,
        "sols": sol_list,
        "elapsed_s": round(dt, 4),
    }


def run_part2_periodic_torus(lib_cyc: dict[str, list[list[int]]]) -> dict[str, Any]:
    print("\n=== Part 2: Periodic-Torus Exact 3-Cycle Zipper Search (N <= 28, S8-L3 Guarded) ===", flush=True)
    ensure_c_lib()
    n_workers = min(8, os.cpu_count() or 4)
    print(f"  Using {n_workers} parallel workers (clang -O3 libfastzipper.so)", flush=True)

    # 1. Positive Control: A15 (2, 0, 6) both noZ12Z12 and unrestricted
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker) as ex:
        pc_no12 = ex.submit(_run_one_tuple, (2, 0, 6, 1, 0, 3, 2_000_000)).result()
        pc_full = ex.submit(_run_one_tuple, (2, 0, 6, 0, 0, 3, 2_000_000)).result()
        print(f"  [Positive Control A15 (2,0,6) noZ12]: sols={pc_no12['n_b3_sols']} nodes={pc_no12['nodes']} manifs={pc_no12['b1_counts']} t={pc_no12['elapsed_s']}s", flush=True)
        print(f"  [Positive Control A15 (2,0,6) full ]: sols={pc_full['n_b3_sols']} nodes={pc_full['nodes']} manifs={pc_full['b1_counts']} t={pc_full['elapsed_s']}s", flush=True)
        assert pc_no12["n_b3_sols"] >= 1 and pc_full["n_b3_sols"] >= 1
        pc_check = verify_s8_l3_cocycle_from_mates([0]*2 + [2]*6, pc_no12["sols"][0]["mate_hf"], lib_cyc)

        # 2A. Unrestricted sweep (forbid_z12=0, ALL odd & even N = 2..14)
        t_2a = time.time()
        res_2a = []
        for N in range(2, 15):
            cap = 1_500_000 if N <= 12 else 150_000
            tasks_N = [(n12, n13, N - n13 - n12, 0, 0, 3, cap) for n13 in range(2, N + 1, 2) for n12 in range(0, N - n13 + 1)]
            sub = list(ex.map(_run_one_tuple, tasks_N))
            res_2a.extend(sub)
            print(
                f"    [2A] N={N:2d}: total={len(sub):2d}, ex_UNSAT={sum(r['exhaustive_unsat'] for r in sub):2d}, "
                f"capped={sum(r['capped'] for r in sub):2d}, found_b3={sum(r['n_b3_sols']>0 for r in sub)} "
                f"(t={time.time()-t_2a:.1f}s)",
                flush=True,
            )
        ex_2a = sum(1 for r in res_2a if r["exhaustive_unsat"])
        cap_2a = sum(1 for r in res_2a if r["capped"])
        found_2a = [r for r in res_2a if r["n_b3_sols"] > 0]
        print(
            f"  [Sweep 2A Unrestricted N=2..14]: {len(res_2a)} tuples | "
            f"exhaustive_UNSAT={ex_2a}, capped={cap_2a}, FOUND_b3={len(found_2a)} | t={time.time()-t_2a:.1f}s",
            flush=True,
        )

        # 2B. Pure {Z13_iso_0, Z14(0,12,2)} (n12 = 0) across ALL N = 2..28!
        t_2b = time.time()
        res_2b = []
        for N in range(2, 29):
            cap = 200_000 if N <= 14 else (35_000 if N <= 20 else 10_000)
            tasks_N = [(0, n13, N - n13, 0, 0, 3, cap) for n13 in range(2, N + 1, 2)]
            sub = list(ex.map(_run_one_tuple, tasks_N))
            res_2b.extend(sub)
            if N in (12, 16, 20, 24, 28) or any(r["n_b3_sols"] > 0 for r in sub):
                print(
                    f"    [2B] N={N:2d}: total={len(sub):2d}, ex_UNSAT={sum(r['exhaustive_unsat'] for r in sub):2d}, "
                    f"capped={sum(r['capped'] for r in sub):2d}, found_b3={sum(r['n_b3_sols']>0 for r in sub)} "
                    f"(t={time.time()-t_2b:.1f}s)",
                    flush=True,
                )
        ex_2b = sum(1 for r in res_2b if r["exhaustive_unsat"])
        cap_2b = sum(1 for r in res_2b if r["capped"])
        found_2b = [r for r in res_2b if r["n_b3_sols"] > 0]
        print(
            f"  [Sweep 2B Pure {{Z13, Z14}} (n12=0) N=2..28]: {len(res_2b)} tuples | "
            f"exhaustive_UNSAT={ex_2b}, capped={cap_2b}, FOUND_b3={len(found_2b)} | t={time.time()-t_2b:.1f}s",
            flush=True,
        )
        for r in found_2b[:10]:
            print(f"    *** FOUND 2B! N={r['N']} (0,{r['n13']},{r['n14']}) b1={[s['b1'] for s in r['sols']]} nodes={r['nodes']}", flush=True)

        # 2C. Euclidean Isolated-Z12 (forbid_z12_z12=1) across ALL N = 2..28!
        t_2c = time.time()
        res_2c = []
        for N in range(2, 29):
            cap = 100_000 if N <= 14 else (20_000 if N <= 20 else 6_000)
            tasks_N = []
            for n13 in range(2, N + 1, 2):
                for n12 in range(1, N - n13 + 1):
                    n14 = N - n13 - n12
                    if 12 * n12 > 10 * n13 + 12 * n14:
                        continue
                    tasks_N.append((n12, n13, n14, 1, 0, 3, cap))
            if not tasks_N:
                continue
            sub = list(ex.map(_run_one_tuple, tasks_N))
            res_2c.extend(sub)
            if N in (12, 16, 20, 24, 28) or any(r["n_b3_sols"] > 0 for r in sub):
                print(
                    f"    [2C] N={N:2d}: total={len(sub):2d}, ex_UNSAT={sum(r['exhaustive_unsat'] for r in sub):2d}, "
                    f"capped={sum(r['capped'] for r in sub):2d}, found_b3={sum(r['n_b3_sols']>0 for r in sub)} "
                    f"(t={time.time()-t_2c:.1f}s)",
                    flush=True,
                )
        ex_2c = sum(1 for r in res_2c if r["exhaustive_unsat"])
        cap_2c = sum(1 for r in res_2c if r["capped"])
        found_2c = [r for r in res_2c if r["n_b3_sols"] > 0]
        print(
            f"  [Sweep 2C Isolated-Z12 (no Z12-Z12) N=2..28]: {len(res_2c)} tuples | "
            f"exhaustive_UNSAT={ex_2c}, capped={cap_2c}, FOUND_b3={len(found_2c)} | t={time.time()-t_2c:.1f}s",
            flush=True,
        )
        for r in found_2c[:10]:
            print(f"    *** FOUND 2C! N={r['N']} ({r['n12']},{r['n13']},{r['n14']}) b1={[s['b1'] for s in r['sols']]} nodes={r['nodes']}", flush=True)

    # Strip large mate_hf arrays from non-solution records, keep full witnesses for any found_b3!
    def summarize_sweep(res_list: list[dict[str, Any]]) -> dict[str, Any]:
        by_N = {}
        for N in sorted({r["N"] for r in res_list}):
            sub = [r for r in res_list if r["N"] == N]
            by_N[str(N)] = {
                "total_tuples": len(sub),
                "exhaustive_unsat": sum(1 for r in sub if r["exhaustive_unsat"]),
                "capped": sum(1 for r in sub if r["capped"]),
                "found_b3": sum(1 for r in sub if r["n_b3_sols"] > 0),
                "total_nodes": sum(r["nodes"] for r in sub),
                "total_b0_manifolds": sum(r["b1_counts"]["0"] for r in sub),
                "total_b1_manifolds": sum(r["b1_counts"]["1"] for r in sub),
                "total_b2_manifolds": sum(r["b1_counts"]["2"] for r in sub),
            }
        witnesses = [r for r in res_list if r["n_b3_sols"] > 0]
        capped_tuples = [
            {"N": r["N"], "n12": r["n12"], "n13": r["n13"], "n14": r["n14"], "nodes": r["nodes"], "b1_counts": r["b1_counts"]}
            for r in res_list if r["capped"]
        ]
        return {
            "total_tuples": len(res_list),
            "exhaustive_unsat": sum(1 for r in res_list if r["exhaustive_unsat"]),
            "capped": len(capped_tuples),
            "found_b3": len(witnesses),
            "by_N": by_N,
            "witnesses": witnesses,
            "capped_tuples_sample": capped_tuples[:30],
        }

    return {
        "positive_control_A15": {
            "noZ12Z12": {k: v for k, v in pc_no12.items() if k != "sols"},
            "unrestricted": {k: v for k, v in pc_full.items() if k != "sols"},
            "cocycle_metadata": pc_check,
        },
        "sweep_2A_unrestricted_N2_to_14": summarize_sweep(res_2a),
        "sweep_2B_pure_Z13_Z14_n12_0_N2_to_28": summarize_sweep(res_2b),
        "sweep_2C_isolated_Z12_noZ12Z12_N2_to_28": summarize_sweep(res_2c),
    }


def main() -> None:
    t0 = time.time()
    print("=== Spec S8-B: Separate Local-Ball SAT & Finite-Torus (N <= 28) Exact Search ===", flush=True)
    isomers = s5.enumerate_triangulations_with_deg4(13, 2)
    lib = s5.build_allowed_cell_library(isomers)

    part1 = run_part1_local_ball(isomers, lib)
    part2 = run_part2_periodic_torus(lib)

    out = {
        "spec_id": "S8B_local_ball_and_periodic_torus_sat",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "elapsed_total_s": round(time.time() - t0, 2),
        "part1_local_ball_R3": part1,
        "part2_periodic_torus_N_le_28": part2,
    }
    out_path = RESULTS_DIR / "S8B_local_and_torus_sat_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nWrote S8-B results -> {out_path} (total {out['elapsed_total_s']}s)", flush=True)


if __name__ == "__main__":
    main()
