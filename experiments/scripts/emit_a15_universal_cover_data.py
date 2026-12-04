#!/usr/bin/env python3
"""
Emit `KelvinFoam/A15UniversalCoverData.lean`:
  - Balanced binary-tree O(log n) kernel lookup tables for Z12 (60), Z14 (72),
    and aligned A15 (552) dart maps + integer lattice shifts (dx, dy, dz) in {-1, 0, 1}.
  - Explicit Aut+(Z12) (60 maps) and Aut+(Z14) (12 maps) tables + site-symmetry stabilizers.
  - Compact slideFace-compressed homotopy rewrite certificates for:
      * [wX, wY], [wY, wZ], [wZ, wX], and
      * all 54 undirected physical faces of the A15 unit cell (covering all 108 half-faces!).
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict, deque
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

from generate_s14_a15_universal_cover_lean import load_lean_protos  # noqa: E402

TDATA = json.loads((ROOT / "experiments" / "results" / "S14_lean_tables.json").read_text())
TBL = TDATA["a15_lean_aligned"]
AUTS12 = TDATA["z12_auts"]
AUTS14 = TDATA["z14_auts"]


def op_to_lean(ch: str) -> str:
    return {"N": ".N", "P": ".P", "T": ".T", "S": ".S"}[ch]


def word_to_lean(w: str) -> str:
    if not w:
        return "[]"
    return "[" + ", ".join(op_to_lean(c) for c in w) + "]"


def build_btree_expr(vals: list[str]) -> str:
    """Emit a balanced binary tree `BTree α` for O(log n) pure-kernel lookup."""
    n = len(vals)
    assert n >= 1
    if n == 1:
        return f"(.leaf {vals[0]})"
    mid = n // 2
    left = build_btree_expr(vals[:mid])
    right = build_btree_expr(vals[mid:])
    return f"(.node {mid} {left} {right})"


def build_compact_certs(lp: dict[str, Any]) -> dict[str, Any]:
    """
    Build compact certificates using ONLY 4 sound elementary rewrite steps:
      1. `cellEq (pos lenOld : Nat) (newSub : List FoamOp)`:
         replace pure {N,P,T} subword w[pos..pos+lenOld) by newSub (identical action on current cell!)
      2. `cancelFace (pos k : Nat)`:
         replace `S ++ N^k ++ S` at pos by `P^k` (for k <= 5; sound by sigma_rev_next + sigma_invol!)
      3. `expandFace3C (pos k : Nat)`:
         replace `S` at pos by `N^k ++ [T, S, T, S, T] ++ N^k` (for k <= 5; sound by sigma_rev_next + edge_3cycle!)
    Look how compact that is: ONLY 3 RULES TOTAL, and ZERO multi-step N-slide chains!
    """
    def step_st(st, op):
        x, y, z, d = st
        if op == "N": return (x, y, z, TBL["g_next"][d])
        if op == "P": return (x, y, z, TBL["g_prev"][d])
        if op == "T": return (x, y, z, TBL["g_tau"][d])
        if op == "S": return (x + TBL["g_dx"][d], y + TBL["g_dy"][d], z + TBL["g_dz"][d], TBL["g_sigma"][d])
        raise ValueError(op)

    def run_w(st, w):
        cur = st
        for op in w:
            cur = step_st(cur, op)
        return cur

    def inv_w(w):
        mp = {"N": "P", "P": "N", "T": "T", "S": "S"}
        return "".join(mp[c] for c in reversed(w))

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
        assert TBL["g_cell"][d_from] == TBL["g_cell"][d_to]
        return cell_words[(TBL["g_type"][d_from], TBL["g_local"][d_from], TBL["g_local"][d_to])]

    r0 = 120
    start = (0, 0, 0, r0)
    wX = TDATA["certs"]["wX"]
    wY = TDATA["certs"]["wY"]
    wZ = TDATA["certs"]["wZ"]
    cell_rep_words = TDATA["certs"]["cell_rep_words"]

    hf_of_d = [0] * 552
    hf_rep = []
    hf_map = {}
    for d in range(552):
        tp = "Z12" if TBL["g_type"][d] == 0 else "Z14"
        key = (TBL["g_cell"][d], lp[tp]["d_face"][TBL["g_local"][d]])
        if key not in hf_map:
            hf_map[key] = len(hf_rep)
            hf_rep.append(d)
        hf_of_d[d] = hf_map[key]
    assert len(hf_rep) == 108

    def dual_edge_target(e):
        x, y, z, hf = e
        d = hf_rep[hf]
        sd = TBL["g_sigma"][d]
        return (x + TBL["g_dx"][d], y + TBL["g_dy"][d], z + TBL["g_dz"][d], hf_of_d[sd])

    def dual_edge_cell(e):
        return (e[0], e[1], e[2], TBL["g_cell"][hf_rep[e[3]]])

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
        cid_hfs[TBL["g_cell"][d]].append(hf)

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
        off = TBL["cell_d_off"][cid]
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

    def apply_compact_step(d0_mod: int, w: str, step: tuple) -> str:
        kind = step[0]
        pos = step[1]
        d_cur = d0_mod
        for ch in w[:pos]:
            d_cur = step_st((0, 0, 0, d_cur), ch)[3]
        if kind == "cellEq":
            _, _, len_old, new_sub = step
            old_sub = w[pos:pos + len_old]
            assert "S" not in old_sub and "S" not in new_sub
            da = d_cur
            for ch in old_sub:
                da = step_st((0, 0, 0, da), ch)[3]
            db = d_cur
            for ch in new_sub:
                db = step_st((0, 0, 0, db), ch)[3]
            assert da == db
            return w[:pos] + new_sub + w[pos + len_old:]
        elif kind == "cancelFace":
            _, _, k = step
            pat = "S" + ("N" * k) + "S"
            assert w[pos:pos + len(pat)] == pat
            return w[:pos] + ("P" * k) + w[pos + len(pat):]
        elif kind == "expandFace3C":
            _, _, k = step
            assert w[pos:pos + 1] == "S"
            rep = ("N" * k) + "TSTST" + ("N" * k)
            return w[:pos] + rep + w[pos + 1:]
        raise ValueError(step)

    def prove_compact(st_start, w_init: str) -> list[tuple]:
        assert run_w(st_start, w_init) == st_start
        d0_mod = st_start[3]
        w = w_init
        steps = []

        def emit(step):
            nonlocal w
            w = apply_compact_step(d0_mod, w, step)
            steps.append(step)

        def simplify_all():
            while True:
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
                            emit(("cellEq", i, len(old_sub), new_sub))
                            did = True
                            break
                        i = j
                if did:
                    continue

                cur = st_start
                s_positions = []
                for idx, ch in enumerate(w):
                    if ch == "S":
                        s_positions.append((idx, cur, step_st(cur, "S")))
                    cur = step_st(cur, ch)
                for m in range(len(s_positions) - 1):
                    p1, st1_in, st1_out = s_positions[m]
                    p2, st2_in, st2_out = s_positions[m + 1]
                    if hf_of_d[st1_out[3]] == hf_of_d[st2_in[3]]:
                        c_tmp = st1_out
                        k = None
                        for kk in range(6):
                            if c_tmp == st2_in:
                                k = kk
                                break
                            c_tmp = step_st(c_tmp, "N")
                        assert k is not None
                        if w[p1 + 1:p2] != "N" * k:
                            emit(("cellEq", p1 + 1, p2 - (p1 + 1), "N" * k))
                        emit(("cancelFace", p1, k))
                        did = True
                        break
                if not did:
                    break

        simplify_all()
        guard = 0
        while "S" in w:
            guard += 1
            assert guard < 400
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
            assert target_idx is not None
            e = (target_st[0], target_st[1], target_st[2], hf_of_d[target_st[3]])
            st0, ea, eb = reduction[e]
            st_t0 = step_st(st0, "T")
            c_tmp = target_st
            k = None
            for kk in range(6):
                if c_tmp == st_t0:
                    k = kk
                    break
                c_tmp = step_st(c_tmp, "N")
            assert k is not None
            emit(("expandFace3C", target_idx, k))
            simplify_all()
        assert w == ""
        return steps

    def shift_word(dx: int, dy: int, dz: int) -> str:
        def pow_w(w, e):
            if e == 0: return ""
            return (w * e) if e > 0 else (inv_w(w) * (-e))
        return pow_w(wX, dx) + pow_w(wY, dy) + pow_w(wZ, dz)

    comm_certs = {}
    for name, loop in (
        ("commXY", wX + wY + inv_w(wX) + inv_w(wY)),
        ("commYZ", wY + wZ + inv_w(wY) + inv_w(wZ)),
        ("commZX", wZ + wX + inv_w(wZ) + inv_w(wX)),
    ):
        c = prove_compact(start, loop)
        comm_certs[name] = (loop, c)
        print(f"  Compact {name}: {len(c)} steps")

    # Select all 54 undirected faces (one canonical half-face per undirected pair, or check all 108!)
    # Wait: let's check how small ALL 54 undirected faces vs ALL 108 half-faces are!
    undir_hfs = []
    seen_hf = set()
    for hf, d in enumerate(hf_rep):
        sd = TBL["g_sigma"][d]
        hf2 = hf_of_d[sd]
        if hf in seen_hf:
            continue
        seen_hf.add(hf)
        seen_hf.add(hf2)
        undir_hfs.append((hf, d))
    assert len(undir_hfs) == 54

    # Actually let's also emit the 108 compact certs (or 54!) — let's check total step count of 54 vs 108!
    hf_certs_54 = []
    tot54 = 0
    for hf, d in undir_hfs:
        cid = TBL["g_cell"][d]
        sd = TBL["g_sigma"][d]
        cid2 = TBL["g_cell"][sd]
        dx, dy, dz = TBL["g_dx"][d], TBL["g_dy"][d], TBL["g_dz"][d]
        lhs = cell_rep_words[cid] + cmove(TBL["cell_d_off"][cid], d) + "S"
        rhs = shift_word(dx, dy, dz) + cell_rep_words[cid2] + cmove(TBL["cell_d_off"][cid2], sd)
        loop = lhs + inv_w(rhs)
        c = prove_compact(start, loop)
        tot54 += len(c)
        hf_certs_54.append((hf, d, cid, sd, cid2, (dx, dy, dz), lhs, rhs, loop, c))
    print(f"  Compact 54 undirected faces: total {tot54} steps (avg {tot54/54:.1f}/face)!")

    # Also build shortest cmove table for all 60 Z12 darts and 72 Z14 darts from local dart 0!
    z12_from0 = [cell_words[(0, 0, i)] for i in range(60)]
    z14_from0 = [cell_words[(1, 0, i)] for i in range(72)]

    return {
        "r0": r0, "wX": wX, "wY": wY, "wZ": wZ,
        "cell_rep_words": cell_rep_words,
        "z12_from0": z12_from0,
        "z14_from0": z14_from0,
        "hf_of_d": hf_of_d,
        "hf_rep": hf_rep,
        "comm_certs": comm_certs,
        "hf_certs_54": hf_certs_54,
    }


def step_to_lean(step: tuple) -> str:
    kind = step[0]
    if kind == "cellEq":
        _, pos, len_old, new_sub = step
        return f".cellEq {pos} {len_old} {word_to_lean(new_sub)}"
    elif kind == "cancelFace":
        _, pos, k = step
        return f".cancelFace {pos} {k}"
    elif kind == "expandFace3C":
        _, pos, k = step
        return f".expandFace3C {pos} {k}"
    raise ValueError(step)


def main() -> None:
    lp = load_lean_protos()
    cc = build_compact_certs(lp)

    lines = []
    lines.append("module")
    lines.append("")
    lines.append("public import KelvinFoam.A15NoZ12Z12Rigidity")
    lines.append("")
    lines.append("@[expose] public section")
    lines.append("")
    lines.append("/-!")
    lines.append("# Exact Geometric `A15` Universal-Cover Data & Compact Rewrite Certificates")
    lines.append("")
    lines.append("Auto-generated exact tables for `A15Inf` (`Int × Int × Int × Fin 8`, `552` darts per unit cell),")
    lines.append("balanced binary-tree `O(log n)` pure-kernel lookup structures, `Aut+(Z12)` (60 maps),")
    lines.append("`Aut+(Z14)` (12 maps), and verified compact homotopy rewrite certificates for the 3 translation")
    lines.append("commutators and all 54 undirected unit-cell faces.")
    lines.append("-/")
    lines.append("")
    lines.append("namespace KelvinFoam.A15UC")
    lines.append("")
    lines.append("/-- Balanced binary tree for `O(log n)` pure-kernel lookup (zero `native_decide`!). -/")
    lines.append("inductive BTree (α : Type) where")
    lines.append("  | leaf : α → BTree α")
    lines.append("  | node : Nat → BTree α → BTree α → BTree α")
    lines.append("")
    lines.append("def BTree.getD {α : Type} : BTree α → Nat → α → α")
    lines.append("  | .leaf v, _, _ => v")
    lines.append("  | .node m l r, i, d => if i < m then l.getD i d else r.getD (i - m) d")
    lines.append("")
    lines.append("/-- Elementary dart-graph operators: `N` (next), `P` (prev), `T` (tau), `S` (sigma). -/")
    lines.append("inductive FoamOp where")
    lines.append("  | N | P | T | S")
    lines.append("  deriving DecidableEq, Repr")
    lines.append("")
    lines.append("def FoamOp.inv : FoamOp → FoamOp")
    lines.append("  | .N => .P | .P => .N | .T => .T | .S => .S")
    lines.append("")
    lines.append("def invWord (w : List FoamOp) : List FoamOp :=")
    lines.append("  (w.reverse).map FoamOp.inv")
    lines.append("")
    lines.append("/-- Three sound elementary rewrite rules for universal-cover homotopy certificates. -/")
    lines.append("inductive RewriteStep where")
    lines.append("  | cellEq (pos lenOld : Nat) (newSub : List FoamOp)")
    lines.append("  | cancelFace (pos k : Nat)")
    lines.append("  | expandFace3C (pos k : Nat)")
    lines.append("  deriving DecidableEq, Repr")
    lines.append("")

    # Fast O(log n) lookup trees for Z12 and Z14 prototypes!
    for name, arr in (
        ("z12NextTree", lp["Z12"]["next"]),
        ("z12PrevTree", lp["Z12"]["prev"]),
        ("z12TauTree", lp["Z12"]["tau"]),
        ("z14NextTree", lp["Z14"]["next"]),
        ("z14PrevTree", lp["Z14"]["prev"]),
        ("z14TauTree", lp["Z14"]["tau"]),
        ("z14DegTree", lp["Z14"]["deg"]),
    ):
        lines.append(f"def {name} : BTree Nat :=")
        lines.append("  " + build_btree_expr([str(v) for v in arr]))
        lines.append("")

    # Fast O(log n) lookup trees for A15 552-dart periodic map!
    for name, key, typ in (
        ("a15CellTree", "g_cell", "Nat"),
        ("a15LocalTree", "g_local", "Nat"),
        ("a15TypeTree", "g_type", "Nat"),
        ("a15NextTree", "g_next", "Nat"),
        ("a15PrevTree", "g_prev", "Nat"),
        ("a15TauTree", "g_tau", "Nat"),
        ("a15SigmaTree", "g_sigma", "Nat"),
        ("a15DxTree", "g_dx", "Int"),
        ("a15DyTree", "g_dy", "Int"),
        ("a15DzTree", "g_dz", "Int"),
    ):
        vals = [f"({v} : Int)" if typ == "Int" else str(v) for v in TBL[key]]
        lines.append(f"def {name} : BTree {typ} :=")
        lines.append("  " + build_btree_expr(vals))
        lines.append("")

    # Cell dart offsets
    lines.append("def a15CellOff (c : Nat) : Nat :=")
    lines.append("  match c with")
    for cid, off in enumerate(TBL["cell_d_off"]):
        lines.append(f"  | {cid} => {off}")
    lines.append("  | _ => 0")
    lines.append("")

    # Aut+(Z14) (12 maps x 72 entries -> BTree of 12 BTrees) and Aut+(Z12) (60 maps x 60 entries)
    aut14_trees = [build_btree_expr([str(v) for v in a]) for a in AUTS14]
    lines.append("def z14AutTree : BTree (BTree Nat) :=")
    lines.append("  " + build_btree_expr(aut14_trees))
    lines.append("")
    lines.append("def z14AutFn (a i : Nat) : Nat := (z14AutTree.getD a (.leaf 0)).getD i 0")
    lines.append("")

    aut12_trees = [build_btree_expr([str(v) for v in a]) for a in AUTS12]
    lines.append("def z12AutTree : BTree (BTree Nat) :=")
    lines.append("  " + build_btree_expr(aut12_trees))
    lines.append("")
    lines.append("def z12AutFn (q i : Nat) : Nat := (z12AutTree.getD q (.leaf 0)).getD i 0")
    lines.append("")

    # Canonical Z12 hex-rim darts and words
    lines.append(f"def z12HexRimDarts : List Nat := {TBL['z12_hex_rim_darts']}")
    lines.append(f"def a15RootDart : Nat := {cc['r0']}")
    lines.append(f"def wordX : List FoamOp := {word_to_lean(cc['wX'])}")
    lines.append(f"def wordY : List FoamOp := {word_to_lean(cc['wY'])}")
    lines.append(f"def wordZ : List FoamOp := {word_to_lean(cc['wZ'])}")
    lines.append("")

    lines.append("def cellRepWord (c : Nat) : List FoamOp :=")
    lines.append("  match c with")
    for cid, w in enumerate(cc["cell_rep_words"]):
        lines.append(f"  | {cid} => {word_to_lean(w)}")
    lines.append("  | _ => []")
    lines.append("")

    lines.append("def z12From0Tree : BTree (List FoamOp) :=")
    lines.append("  " + build_btree_expr([word_to_lean(w) for w in cc["z12_from0"]]))
    lines.append("")
    lines.append("def z14From0Tree : BTree (List FoamOp) :=")
    lines.append("  " + build_btree_expr([word_to_lean(w) for w in cc["z14_from0"]]))
    lines.append("")
    lines.append("def inCellWord (tp ld : Nat) : List FoamOp :=")
    lines.append("  if tp == 0 then z12From0Tree.getD ld [] else z14From0Tree.getD ld []")
    lines.append("")
    lines.append("def localWordOf (d : Nat) : List FoamOp :=")
    lines.append("  cellRepWord (a15CellTree.getD d 0) ++ inCellWord (a15TypeTree.getD d 0) (a15LocalTree.getD d 0)")
    lines.append("")

    # Half-face representative lookup
    lines.append("def a15HfOfDartTree : BTree Nat :=")
    lines.append("  " + build_btree_expr([str(v) for v in cc["hf_of_d"]]))
    lines.append("")
    lines.append("def a15HfRepTree : BTree Nat :=")
    lines.append("  " + build_btree_expr([str(v) for v in cc["hf_rep"]]))
    lines.append("")

    # Commutator certificates
    for name in ("commXY", "commYZ", "commZX"):
        loop, steps = cc["comm_certs"][name]
        lines.append(f"def {name}Word : List FoamOp := {word_to_lean(loop)}")
        lines.append(f"def {name}Cert : List RewriteStep := [")
        for idx, st in enumerate(steps):
            sep = "," if idx + 1 < len(steps) else ""
            lines.append(f"  {step_to_lean(st)}{sep}")
        lines.append("]")
        lines.append("")

    # 54 undirected face certificates grouped cleanly into 6 chunks of 9 for fast parallel/low-heartbeat `decide`!
    lines.append("structure FaceCertEntry where")
    lines.append("  hf : Nat")
    lines.append("  d : Nat")
    lines.append("  dx : Int")
    lines.append("  dy : Int")
    lines.append("  dz : Int")
    lines.append("  steps : List RewriteStep")
    lines.append("")
    for grp in range(6):
        chunk = cc["hf_certs_54"][grp * 9 : (grp + 1) * 9]
        lines.append(f"def faceCertGroup{grp} : List FaceCertEntry := [")
        for idx, (hf, d, cid, sd, cid2, (dx, dy, dz), lhs, rhs, loop, steps) in enumerate(chunk):
            sep = "," if idx + 1 < len(chunk) else ""
            st_str = ", ".join(step_to_lean(s) for s in steps)
            lines.append(f"  ⟨{hf}, {d}, ({dx} : Int), ({dy} : Int), ({dz} : Int), [{st_str}]⟩{sep}")
        lines.append("]")
        lines.append("")

    lines.append("def allFaceCerts54 : List FaceCertEntry :=")
    lines.append("  faceCertGroup0 ++ faceCertGroup1 ++ faceCertGroup2 ++ faceCertGroup3 ++ faceCertGroup4 ++ faceCertGroup5")
    lines.append("")

    # Aut+(Z14) and Aut+(Z12) composition & sharp-transitivity finder tables + 552 canonical sigma decomposition!
    comp14 = [
        [next(k for k, a in enumerate(AUTS14) if a[0] == AUTS14[i][AUTS14[j][0]]) for j in range(12)]
        for i in range(12)
    ]
    comp12 = [
        [next(k for k, a in enumerate(AUTS12) if a[0] == AUTS12[i][AUTS12[j][0]]) for j in range(60)]
        for i in range(60)
    ]
    find14_6 = [next((a for a, aut in enumerate(AUTS14) if aut[6] == x), 0) for x in range(72)]
    find12_0 = [next(q for q, aut in enumerate(AUTS12) if aut[0] == x) for x in range(60)]

    lines.append("def z14CompTree : BTree (BTree Nat) :=")
    lines.append("  " + build_btree_expr([build_btree_expr([str(v) for v in row]) for row in comp14]))
    lines.append("def z14CompFn (a b : Nat) : Nat := (z14CompTree.getD a (.leaf 0)).getD b 0")
    lines.append("")
    lines.append("def z12CompTree : BTree (BTree Nat) :=")
    lines.append("  " + build_btree_expr([build_btree_expr([str(v) for v in row]) for row in comp12]))
    lines.append("def z12CompFn (a b : Nat) : Nat := (z12CompTree.getD a (.leaf 0)).getD b 0")
    lines.append("")
    lines.append("def z14Find6Tree : BTree Nat :=")
    lines.append("  " + build_btree_expr([str(v) for v in find14_6]))
    lines.append("def z12Find0Tree : BTree Nat :=")
    lines.append("  " + build_btree_expr([str(v) for v in find12_0]))
    lines.append("")

    # For each d in 0..551: (kind in 0..4, s1 in Stab_A15(tp1), s2 in Stab_A15(tp2), r in 0..5)
    # kind: 0=(1,1,0,0), 1=(1,0,6,0), 2=(1,1,11,30), 3=(1,1,16,32), 4=(0,1,0,6)
    stab14 = [0, 3, 8, 11]
    hr12 = set(TBL["z12_hex_rim_darts"])
    stab12 = [i for i, a in enumerate(AUTS12) if set(a[x] for x in hr12) == hr12]
    nx12 = [TBL["g_local"][TBL["g_next"][i]] for i in range(60)]
    pv12 = [TBL["g_local"][TBL["g_prev"][i]] for i in range(60)]
    nx14 = [TBL["g_local"][TBL["g_next"][120 + i]] for i in range(72)]
    pv14 = [TBL["g_local"][TBL["g_prev"][120 + i]] for i in range(72)]
    def step_n(tp, x, r):
        for _ in range(r): x = nx12[x] if tp == 0 else nx14[x]
        return x
    def step_p(tp, x, r):
        for _ in range(r): x = pv12[x] if tp == 0 else pv14[x]
        return x
    canon_list = [(1, 1, 0, 0), (1, 0, 6, 0), (1, 1, 11, 30), (1, 1, 16, 32), (0, 1, 0, 6)]
    canon_entries = []
    for d_i in range(552):
        sd_i = TBL["g_sigma"][d_i]
        t1, l1 = TBL["g_type"][d_i], TBL["g_local"][d_i]
        t2, l2 = TBL["g_type"][sd_i], TBL["g_local"][sd_i]
        st1 = stab12 if t1 == 0 else stab14
        st2 = stab12 if t2 == 0 else stab14
        au1 = AUTS12 if t1 == 0 else AUTS14
        au2 = AUTS12 if t2 == 0 else AUTS14
        found = None
        for kind, (ct1, ct2, c1, c2) in enumerate(canon_list):
            if ct1 != t1 or ct2 != t2:
                continue
            for s1 in st1:
                for s2 in st2:
                    for r in range(6):
                        if au1[s1][c1] == step_p(t1, l1, r) and au2[s2][c2] == step_n(t2, l2, r):
                            found = (kind, s1, s2, r)
                            break
                    if found: break
                if found: break
            if found: break
        assert found is not None, f"No canon decomp for d={d_i}"
        canon_entries.append(f"⟨{found[0]}, {found[1]}, {found[2]}, {found[3]}⟩")

    lines.append("structure SigmaCanon where")
    lines.append("  kind : Nat")
    lines.append("  s1 : Nat")
    lines.append("  s2 : Nat")
    lines.append("  rot : Nat")
    lines.append("")
    lines.append("def sigmaCanonTree : BTree SigmaCanon :=")
    lines.append("  " + build_btree_expr(canon_entries))
    lines.append("")
    lines.append("end KelvinFoam.A15UC")
    lines.append("")

    out_path = ROOT / "KelvinFoam" / "A15UniversalCoverData.lean"
    out_path.write_text("\n".join(lines))
    print(f"Wrote {out_path} ({len(lines)} lines, {out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
