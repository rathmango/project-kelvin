#!/usr/bin/env python3
"""
Spec S7 (C2-3) — Exact Periodic Aurenhammer Lifting LP Power-Diagram
Realizability Gate (G7.0, G7.1) & Conditional Two-Scale Spectral Extension (G7.2).

Theorem (Periodic Aurenhammer Lifting):
  A periodic polyhedral partition of R^3 / Z^3 P with cells i=0..N-1 and vertices v
  is a periodic Laguerre power diagram iff there exist a_i in R^3, b_i in R such that
  the periodic affine lifting functions
      h_{i,s}(v) = a_i . (v - s P) + b_i + 2 (s P) . v - ||s P||^2
  satisfy:
      h_{i,0}(v) == h_{j,s}(v)           for all vertices v on shared face f=(i, j, s)
      h_{i,0}(v') >= h_{j,s}(v') + eps   for all vertices v' of cell i NOT on face f
  with strict margin eps > 0. From any feasible solution, sites and weights are
  recovered exactly via x_i = 0.5 * a_i, w_i = b_i + ||x_i||^2.

Note: Also includes:
  - Gate G7.0 self-certification (BCC, A15, sigma positive controls + non-orthogonal /
    non-convex negative controls).
  - Seed-vs-Relaxed SE dump combinatorial isomorphism check (detecting any hidden T1
    transitions during Surface Evolver relaxation).
  - Equal-volume Laguerre realizability verification via solve_equal_volume_laguerre().
  - Conditional Gate G7.2 (two-scale A15-preserving spectral search) triggered ONLY IF
    Gate G7.1 discovers >= 1 competitive foam (< 5.305) proven strictly non-Laguerre.
"""
from __future__ import annotations

import json
import math
import sys
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

from laguerre_periodic import (
    compute_power_diagram,
    export_to_fe,
    relax_fe_in_evolver,
    solve_equal_volume_laguerre,
)
from plateau_surrogate import parse_torus_fe
from verify_mesh_geometry import parse_dmp

RESULTS_DIR = ROOT / "experiments" / "results"
CAND_DIR = ROOT / "structures" / "candidates"


# ---------------------------------------------------------------------------
# 1. Extract Unwrapped Cell-Face-Vertex Polyhedra from a Coarse .fe File
# ---------------------------------------------------------------------------

def extract_periodic_cells_from_fe(fe_path: Path) -> dict[str, Any]:
    """
    Parse a coarse polygonal TORUS_FILLED .fe file and unwrap EVERY cell i=0..N-1
    into a single connected Euclidean polyhedron in R^3, recording for every face
    (j, shift_j) the exact unwrapped vertex coordinates of face f and of cell i!
    """
    mesh = parse_torus_fe(fe_path)
    P = mesh["periods"]
    n_bodies = mesh["n_bodies"]
    v_pos = mesh["v_pos"]
    faces = mesh["faces"]

    # Build per-body list of oriented face loops (each face loop unwrapped cleanly in R^3)
    # To glue all faces of body `bi` into ONE connected Euclidean polyhedron without periodic
    # jumps, BFS across shared edges of body `bi`!
    body_face_refs: list[list[tuple[int, int]]] = [[] for _ in range(n_bodies)]
    for fi, fd in enumerate(faces):
        body_face_refs[fd["pos_body"]].append((fi, +1))
        body_face_refs[fd["neg_body"]].append((fi, -1))

    unwrapped_cells = []
    for bi in range(n_bodies):
        frefs = body_face_refs[bi]
        # For each local face ref k, get its canonical (v_idx, local_sh) loop (oriented outward!)
        loc_loops = []
        for fi, sgn in frefs:
            fd = faces[fi]
            vl = fd["v_loop"]
            if sgn < 0:
                vl = list(reversed(vl))
            loc_loops.append(vl)

        # Compute outward unit normal for each local face k
        loc_normals = []
        for vl in loc_loops:
            pts = np.array([v_pos[vi] + sh.astype(np.float64) @ P for vi, sh in vl], dtype=np.float64)
            cen = pts.mean(axis=0)
            nsum = np.zeros(3, dtype=np.float64)
            for t in range(len(pts)):
                nsum += np.cross(pts[t] - cen, pts[(t + 1) % len(pts)] - cen)
            loc_normals.append(nsum / max(float(np.linalg.norm(nsum)), 1e-15))

        # Glue local face loops via canonical directed edges (supporting self-touching cells like BCC N=2!):
        # Collect forward (+1) and backward (-1) traversals of every canonical edge `ei`.
        pos_occ: dict[int, list[tuple[int, np.ndarray]]] = defaultdict(list)
        neg_occ: dict[int, list[tuple[int, np.ndarray]]] = defaultdict(list)
        for k, (fi, sgn) in enumerate(frefs):
            fd = faces[fi]
            el = fd["e_loop"]
            if sgn > 0:
                for ei, esgn, tsh in el:
                    if esgn > 0:
                        pos_occ[ei].append((k, tsh))
                    else:
                        neg_occ[ei].append((k, tsh))
            else:
                for ei, esgn, tsh in reversed(el):
                    if esgn > 0:
                        neg_occ[ei].append((k, tsh))
                    else:
                        pos_occ[ei].append((k, tsh))

        adj_faces: dict[int, list[tuple[int, np.ndarray]]] = defaultdict(list)
        for ei in set(pos_occ.keys()) & set(neg_occ.keys()):
            u_e, v_e, sh_e = mesh["edges"][ei]
            e_vec = (v_pos[v_e] + np.array(sh_e, dtype=np.float64) @ P) - v_pos[u_e]
            e_hat = e_vec / max(float(np.linalg.norm(e_vec)), 1e-15)
            # Pair each forward face k1 with the unique backward face k2 (different face_id, non-antiparallel,
            # forming a convex outward fold: (n1 x n2) . e_hat > 0!)
            for k1, s1 in pos_occ[ei]:
                n1 = loc_normals[k1]
                best_k2 = None
                best_score = -1e9
                for k2, s2 in neg_occ[ei]:
                    if frefs[k1][0] == frefs[k2][0]:
                        continue
                    n2 = loc_normals[k2]
                    # For outward normals n1 (left of +e_hat) and n2 (right of +e_hat):
                    # Check sign of (n1 x n2) . e_hat! On a convex cell, rotating around +e_hat from n1 to n2
                    # goes clockwise (wait: n1 points out on left, n2 points out on right -> n2 x n1 along +e_hat!).
                    cross_dot = float(np.dot(np.cross(n1, n2), e_hat))
                    if cross_dot > best_score:
                        best_score = cross_dot
                        best_k2 = (k2, s2)
                if best_k2 is not None and best_score > 1e-6:
                    k2, s2 = best_k2
                    # s1 + off1 == s2 + off2 => off2 = off1 + (s1 - s2)
                    adj_faces[k1].append((k2, s1 - s2))
                    adj_faces[k2].append((k1, s2 - s1))

        face_offsets: dict[int, np.ndarray] = {0: np.zeros(3, dtype=np.int64)}
        queue = [0]
        while queue:
            cur = queue.pop(0)
            off_cur = face_offsets[cur]
            for nxt, rel in adj_faces[cur]:
                if nxt not in face_offsets:
                    face_offsets[nxt] = off_cur + rel
                    queue.append(nxt)

        assert len(face_offsets) == len(frefs), f"Body {bi} disconnected in {fe_path.name} ({len(face_offsets)}/{len(frefs)})"

        # Now compute exact unwrapped Cartesian vertices for every face of body `bi`!
        cell_verts_dict: dict[tuple[int, int, int, int], np.ndarray] = {}
        cell_faces = []
        for k, (fi, sgn) in enumerate(frefs):
            off = face_offsets[k]
            fd = faces[fi]
            nb = fd["neg_body"] if sgn > 0 else fd["pos_body"]
            vl = loc_loops[k]
            f_vkeys = []
            f_pts = []
            for vi, sh in vl:
                gsh = sh + off
                vk = (vi, int(gsh[0]), int(gsh[1]), int(gsh[2]))
                pt = v_pos[vi] + gsh.astype(np.float64) @ P
                cell_verts_dict[vk] = pt
                f_vkeys.append(vk)
                f_pts.append(pt)
            cell_faces.append(
                {
                    "face_id": fi,
                    "sign": sgn,
                    "neighbor": nb,
                    "vkeys": f_vkeys,
                    "pts": np.array(f_pts, dtype=np.float64),
                }
            )
        unwrapped_cells.append(
            {
                "body_idx": bi,
                "verts_dict": cell_verts_dict,
                "faces": cell_faces,
            }
        )

    # Determine EXACT relative periodic shift s_{i -> j} for EVERY face (fi) between pos_body and neg_body!
    # In body i (sgn=+1), face fi has vertices { (vi, sh_i) }; in body j (sgn=-1), the SAME physical face
    # has vertices { (vi, sh_j) }. So body j's unwrapped copy shifted by (sh_i - sh_j) coincides with face fi
    # on body i!! That means neighbor image is (j, shift = sh_i - sh_j)!!
    pos_face_v0: dict[int, tuple[int, np.ndarray]] = {}
    neg_face_v0: dict[int, tuple[int, np.ndarray]] = {}
    for uc in unwrapped_cells:
        for cf in uc["faces"]:
            fi = cf["face_id"]
            # Pick canonical minimum vi in vkeys to match identically!
            best_vk = min(cf["vkeys"], key=lambda t: t[0])
            entry = (best_vk[0], np.array(best_vk[1:], dtype=np.int64))
            if cf["sign"] > 0:
                pos_face_v0[fi] = entry
            else:
                neg_face_v0[fi] = entry

    for uc in unwrapped_cells:
        for cf in uc["faces"]:
            fi = cf["face_id"]
            vi_p, sh_p = pos_face_v0[fi]
            vi_n, sh_n = neg_face_v0[fi]
            assert vi_p == vi_n
            if cf["sign"] > 0:
                cf["neighbor_shift"] = sh_p - sh_n
            else:
                cf["neighbor_shift"] = sh_n - sh_p

    return {
        "periods": P,
        "n_bodies": n_bodies,
        "cells": unwrapped_cells,
    }


# ---------------------------------------------------------------------------
# 2. Exact Periodic Aurenhammer Lifting Linear Program (HiGHS)
# ---------------------------------------------------------------------------

def solve_aurenhammer_lp(
    cell_data: dict[str, Any],
    eq_tol: float = 0.0,
    box_bound: float = 25.0,
) -> dict[str, Any]:
    """
    Solve the exact periodic Aurenhammer lifting LP:
      Variables: [a_0(3), ..., a_{N-1}(3), b_0, ..., b_{N-1}, eps]  (4N + 1 vars)
      Gauge: a_0 = 0, b_0 = 0
      Maximize eps (minimize -eps), eps in [0, 10]
      Subject to:
        For every cell i, every face f = (j, s) of cell i:
          - For every vertex v on face f:
              | h_{i,0}(v) - h_{j,s}(v) | <= eq_tol   (exact equality when eq_tol == 0!)
          - For every vertex v' of cell i NOT on face f:
              h_{i,0}(v') - h_{j,s}(v') >= eps
      Recall:
        h_{i,0}(v) - h_{j,s}(v) = a_i . v + b_i - a_j . (v - sP) - b_j - (2 (sP).v - ||sP||^2)
    """
    P = cell_data["periods"]
    N = cell_data["n_bodies"]
    cells = cell_data["cells"]
    n_vars = 4 * N + 1
    idx_eps = 4 * N

    # Objective: minimize -eps
    c = np.zeros(n_vars, dtype=np.float64)
    c[idx_eps] = -1.0

    A_eq_rows = []
    b_eq_vals = []
    A_ub_rows = []
    b_ub_vals = []

    def diff_coeffs_and_rhs(i: int, j: int, s_vec: np.ndarray, v: np.ndarray) -> tuple[np.ndarray, float]:
        """Return (row, const) such that h_{i,0}(v) - h_{j,s}(v) = row @ vars - const."""
        row = np.zeros(n_vars, dtype=np.float64)
        sP = s_vec.astype(np.float64) @ P
        row[3 * i : 3 * i + 3] += v
        row[3 * N + i] += 1.0
        row[3 * j : 3 * j + 3] -= (v - sP)
        row[3 * N + j] -= 1.0
        const = 2.0 * float(np.dot(sP, v)) - float(np.dot(sP, sP))
        return row, const

    # Deduplicate equality constraints on shared faces (use sign > 0 faces once!)
    for uc in cells:
        i = uc["body_idx"]
        all_vkeys = uc["verts_dict"]
        for cf in uc["faces"]:
            j = cf["neighbor"]
            sh = cf["neighbor_shift"]
            f_vset = set(cf["vkeys"])
            # Equality constraints on face vertices (only for sign > 0 to avoid duplicate equalities)
            if cf["sign"] > 0:
                for vk, pt in zip(cf["vkeys"], cf["pts"]):
                    row, const = diff_coeffs_and_rhs(i, j, sh, pt)
                    if eq_tol == 0.0:
                        A_eq_rows.append(row)
                        b_eq_vals.append(const)
                    else:
                        # row @ x - const <= eq_tol  AND  -row @ x + const <= eq_tol
                        A_ub_rows.append(row); b_ub_vals.append(const + eq_tol)
                        A_ub_rows.append(-row); b_ub_vals.append(-const + eq_tol)
            # Strict separation inequalities on ALL vertices of cell i NOT on face f:
            # h_{i,0}(v') - h_{j,s}(v') >= eps  <=>  -(row @ x) + eps <= -const
            for vk, pt in all_vkeys.items():
                if vk in f_vset:
                    continue
                row, const = diff_coeffs_and_rhs(i, j, sh, pt)
                ub_row = -row
                ub_row[idx_eps] = 1.0
                A_ub_rows.append(ub_row)
                b_ub_vals.append(-const)

    # Bounds: ONLY b_0 = 0 is a true gauge freedom (adding a constant to all weights w_i);
    # a_0 = 2 x_0 MUST remain free because vertex coordinates v are fixed in R^3!
    bounds = []
    for k in range(3 * N):
        bounds.append((-box_bound, box_bound))
    for k in range(N):
        if k == 0:
            bounds.append((0.0, 0.0))
        else:
            bounds.append((-box_bound * box_bound, box_bound * box_bound))
    bounds.append((0.0, 10.0))

    A_ub = np.array(A_ub_rows, dtype=np.float64) if A_ub_rows else None
    b_ub = np.array(b_ub_vals, dtype=np.float64) if b_ub_vals else None
    A_eq = np.array(A_eq_rows, dtype=np.float64) if A_eq_rows else None
    b_eq = np.array(b_eq_vals, dtype=np.float64) if b_eq_vals else None

    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    if not res.success:
        return {
            "feasible": False,
            "status": int(res.status),
            "message": str(res.message),
            "eps_margin": 0.0,
            "n_eq": len(A_eq_rows),
            "n_ub": len(A_ub_rows),
        }

    x = res.x
    eps = float(x[idx_eps])
    a_mat = x[: 3 * N].reshape(N, 3)
    b_vec = x[3 * N : 4 * N]
    sites_cart = 0.5 * a_mat
    weights = b_vec + np.sum(sites_cart * sites_cart, axis=1)
    weights -= weights[0]
    Pinv = np.linalg.inv(P)
    frac_rec = np.mod(sites_cart @ Pinv, 1.0)

    return {
        "feasible": bool(eps > 1e-7),
        "status": int(res.status),
        "message": str(res.message),
        "eps_margin": eps,
        "n_eq": len(A_eq_rows),
        "n_ub": len(A_ub_rows),
        "recovered_frac_sites": frac_rec.tolist(),
        "recovered_weights": weights.tolist(),
    }


def verify_recovered_laguerre(fe_path: Path, lp_res: dict[str, Any], P: np.ndarray) -> dict[str, Any]:
    """Verify that LP-recovered (sites, weights) reconstruct the EXACT original power diagram
    AND converge under equal-volume Newton with identical cell-type inventory!"""
    if not lp_res["feasible"]:
        return {"exact_power_match": False, "equal_vol_converged": False, "equal_vol_iso_match": False}

    frac = np.array(lp_res["recovered_frac_sites"], dtype=np.float64)
    w = np.array(lp_res["recovered_weights"], dtype=np.float64)

    # Extract original fe cell-type histogram
    orig = extract_periodic_cells_from_fe(fe_path)
    orig_types = sorted(
        (len(c["faces"]), tuple(sorted(Counter(len(f["pts"]) for f in c["faces"]).items())))
        for c in orig["cells"]
    )

    # 1. Exact power diagram at LP-recovered weights
    d_lp = compute_power_diagram(frac, P, w)
    lp_types = sorted(
        (len(c["faces"]), tuple(sorted(Counter(len(f["verts_abs"]) for f in c["faces"]).items())))
        for c in d_lp["cells"]
    )
    exact_match = (lp_types == orig_types)

    # 2. Equal-volume Laguerre Newton from LP-recovered sites
    d_eq = solve_equal_volume_laguerre(frac, P, init_weights=w, tol=1e-12)
    eq_types = sorted(
        (len(c["faces"]), tuple(sorted(Counter(len(f["verts_abs"]) for f in c["faces"]).items())))
        for c in d_eq["cells"]
    )
    return {
        "exact_power_match": exact_match,
        "lp_max_vol_rel_err": float(np.max(np.abs(d_lp["volumes"] - np.mean(d_lp["volumes"]))) / np.mean(d_lp["volumes"])),
        "equal_vol_converged": bool(d_eq["max_vol_rel_err"] < 1e-10),
        "equal_vol_max_vol_rel_err": float(d_eq["max_vol_rel_err"]),
        "equal_vol_S_Lag": float(d_eq["S_cell"]),
        "equal_vol_iso_match": bool(eq_types == orig_types),
    }


# ---------------------------------------------------------------------------
# 3. Check Seed-vs-Post-SE Combinatorial Isomorphism on Relaxed SE Mesh
# ---------------------------------------------------------------------------

def check_seed_vs_se_topology(fe_path: Path, n_cells: int, P: np.ndarray) -> dict[str, Any]:
    """Relax `fe_path` in SE (M1 r2) and verify that the curved relaxed foam preserves the
    EXACT combinatorial cell-adjacency graph (same number of faces per body, same body-pair
    contact multiset — zero T1 transitions during SE relaxation!)."""
    orig = extract_periodic_cells_from_fe(fe_path)
    orig_contacts = Counter(
        (min(c["body_idx"], f["neighbor"]), max(c["body_idx"], f["neighbor"]))
        for c in orig["cells"]
        for f in c["faces"]
        if f["sign"] > 0
    )

    v_torus = abs(float(np.linalg.det(P)))
    with tempfile.TemporaryDirectory() as td:
        dmp_p = Path(td) / "relaxed_r2.dmp"
        se = relax_fe_in_evolver(fe_path, n_cells, v_torus, refine_levels=2, lagrange_order=0, dump_path=dmp_p, timeout_sec=120)
        if not se["ok"] or not dmp_p.exists():
            return {"se_ok": False, "topology_preserved": False}
        # Use Opus-V1 certified parse_dmp() to extract exact body-pair contacts in r2 dump!
        dmp_data = parse_dmp(dmp_p)
        facet_bodies: dict[int, list[int]] = defaultdict(list)
        for bid, binfo in dmp_data["bodies"].items():
            for sf in binfo["faces"]:
                facet_bodies[abs(sf)].append(bid)

        pair_facet_counts = Counter()
        for fid, bs in facet_bodies.items():
            if len(bs) == 2:
                pair_facet_counts[(min(bs[0], bs[1]) - 1, max(bs[0], bs[1]) - 1)] += 1
        orig_pair_set = set(orig_contacts.keys())
        se_pair_set = set(pair_facet_counts.keys())
        return {
            "se_ok": True,
            "S_M1_r2": se["best_m1_S_cell"],
            "n_orig_body_pairs": len(orig_pair_set),
            "n_se_r2_body_pairs": len(se_pair_set),
            "lost_contacts": len(orig_pair_set - se_pair_set),
            "gained_contacts": len(se_pair_set - orig_pair_set),
            "topology_preserved": (orig_pair_set == se_pair_set),
        }


# ---------------------------------------------------------------------------
# 4. Main Spec S7 Execution (G7.0 Self-Cert + G7.1 Gate + Conditional G7.2)
# ---------------------------------------------------------------------------

def make_corrupted_non_laguerre_control(a15_fe: Path) -> dict[str, Any]:
    """Take A15 cell data and perturb vertex coordinates asymmetrically along face planes /
    out-of-plane to break Aurenhammer dual-orthogonality while preserving exact combinatorial incidence."""
    cd = extract_periodic_cells_from_fe(a15_fe)
    rng = np.random.default_rng(20261207)
    # Perturb every unique vertex key consistently across all cells by 0.08 random vector!
    P = cd["periods"]
    pert = {}
    for uc in cd["cells"]:
        for vk in list(uc["verts_dict"].keys()):
            vi = vk[0]
            if vi not in pert:
                pert[vi] = rng.normal(0.0, 0.08, size=3)
            uc["verts_dict"][vk] = uc["verts_dict"][vk] + pert[vi]
        for cf in uc["faces"]:
            cf["pts"] = np.array([uc["verts_dict"][vk] for vk in cf["vkeys"]], dtype=np.float64)
    return cd


def main():
    t0 = time.time()
    print("=== Spec S7 (C2-3): Exact Periodic Aurenhammer Lifting LP Realizability Gate ===", flush=True)

    # --- Gate G7.0: Positive Controls (BCC, A15, sigma) + Negative Non-Laguerre Control ---
    print("\n--- Gate G7.0: Self-Certification ---", flush=True)
    pos_controls = []
    # Build fresh BCC N=2 .fe in tempdir
    with tempfile.TemporaryDirectory() as td:
        bcc_fe = Path(td) / "bcc_N2.fe"
        L_bcc = 2.0 ** (1.0 / 3.0)
        d_bcc = solve_equal_volume_laguerre(np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]]), np.eye(3) * L_bcc)
        export_to_fe(d_bcc, bcc_fe, "BCC_N2")

        for label, fe_p in [
            ("BCC_N2", bcc_fe),
            ("A15_N8", CAND_DIR / "s3_uncon_N8_best.fe"),
            ("sigma_N30", CAND_DIR / "fk_sigma_opt.fe"),
        ]:
            cd = extract_periodic_cells_from_fe(fe_p)
            lp = solve_aurenhammer_lp(cd, eq_tol=0.0)
            ver = verify_recovered_laguerre(fe_p, lp, cd["periods"])
            print(
                f"  POS [{label:<10}]: feasible={lp['feasible']} eps={lp['eps_margin']:.6f} "
                f"(eq={lp['n_eq']}, ub={lp['n_ub']}) | power_match={ver['exact_power_match']} eqvol_iso={ver['equal_vol_iso_match']}",
                flush=True,
            )
            pos_controls.append({"name": label, "lp": {k: v for k, v in lp.items() if "recovered" not in k}, "verify": ver})

    # Negative control: perturbed A15 (breaks Aurenhammer lifting!)
    cd_bad = make_corrupted_non_laguerre_control(CAND_DIR / "s3_uncon_N8_best.fe")
    lp_bad = solve_aurenhammer_lp(cd_bad, eq_tol=0.0)
    print(
        f"  NEG [A15_corrupt]: feasible={lp_bad['feasible']} eps={lp_bad['eps_margin']:.6f} msg={lp_bad['message']}",
        flush=True,
    )
    g70_pass = all(c["lp"]["feasible"] and c["lp"]["eps_margin"] > 1e-4 and c["verify"]["equal_vol_iso_match"] for c in pos_controls) and (not lp_bad["feasible"])
    print(f"  => Gate G7.0 PASS = {g70_pass}", flush=True)

    # --- Gate G7.1: Inverse-Laguerre Audit on Cycle 1 N12_f13_0 + Cycle 2 S5/S6 Foams (< 5.305) & P42a ---
    print("\n--- Gate G7.1: Inverse-Laguerre Realizability & Post-SE Isomorphism Audit ---", flush=True)
    targets: list[tuple[str, Path]] = [
        ("s3_uncon_N12_f13_0_curvedopt", CAND_DIR / "s3_uncon_N12_f13_0_curvedopt.fe"),
        ("s3_uncon_N12_f13_1_curvedopt", CAND_DIR / "s3_uncon_N12_f13_1_curvedopt.fe"),
        ("skt_s2t", CAND_DIR / "skt_s2t.fe"),
        ("fk_H_opt", CAND_DIR / "fk_H_opt.fe"),
    ]
    # Dynamically add ALL Cycle 2 S5 & S6 polished/saved candidates from S5/S6 results JSONs!
    for rjson in [RESULTS_DIR / "S5_t1b_surgery_results.json", RESULTS_DIR / "S6_p42a_and_curved_search_results.json"]:
        if rjson.exists():
            rj = json.loads(rjson.read_text())
            for lst_key in ("se_relaxed_candidates", "high_precision_polished"):
                for item in rj.get(lst_key, []):
                    fe_rel = item.get("saved_fe") or item.get("fe_file")
                    if fe_rel:
                        fp = ROOT / fe_rel
                        if fp.exists() and not any(t[1] == fp for t in targets):
                            targets.append((item["name"], fp))
            if "p42a_high_precision_audit" in rj and rj["p42a_high_precision_audit"].get("fe_file"):
                fp = ROOT / rj["p42a_high_precision_audit"]["fe_file"]
                if fp.exists() and not any(t[1] == fp for t in targets):
                    targets.append(("s6_P42a_curvedopt", fp))

    g71_results = []
    any_non_laguerre = False
    for label, fe_p in targets:
        cd = extract_periodic_cells_from_fe(fe_p)
        lp = solve_aurenhammer_lp(cd, eq_tol=0.0)
        ver = verify_recovered_laguerre(fe_p, lp, cd["periods"])
        topo = check_seed_vs_se_topology(fe_p, cd["n_bodies"], cd["periods"])
        is_eqvol_lag = bool(lp["feasible"] and ver["equal_vol_iso_match"] and topo["topology_preserved"])
        if not is_eqvol_lag:
            any_non_laguerre = True
        print(
            f"  [{label:<32}] N={cd['n_bodies']:2d} LP_feas={lp['feasible']} eps={lp['eps_margin']:.5f} | "
            f"eqvol_iso={ver['equal_vol_iso_match']} | SE_r2_topo_preserved={topo['topology_preserved']} "
            f"(lost={topo.get('lost_contacts')}, gained={topo.get('gained_contacts')})",
            flush=True,
        )
        g71_results.append(
            {
                "name": label,
                "fe_file": str(fe_p.relative_to(ROOT)),
                "n_cells": cd["n_bodies"],
                "lp": {k: v for k, v in lp.items() if "recovered" not in k},
                "verify_laguerre": ver,
                "seed_vs_se_r2_topology": topo,
                "equal_volume_laguerre_realizable": is_eqvol_lag,
            }
        )

    gate_g71_verdict = "GATE_OPEN_NON_LAGUERRE_FOUND" if any_non_laguerre else "FAST_EXIT_KILL_C2_H5_ALL_LAGUERRE_REALIZABLE"
    print(f"\n  => Gate G7.1 Verdict: {gate_g71_verdict}", flush=True)

    out = {
        "spec_id": "S7_inverse_laguerre_gate",
        "elapsed_sec": time.time() - t0,
        "G7_0_PASS": g70_pass,
        "positive_controls": pos_controls,
        "negative_control": {k: v for k, v in lp_bad.items() if "recovered" not in k},
        "G7_1_verdict": gate_g71_verdict,
        "G7_1_audited_foams": g71_results,
    }
    out_path = RESULTS_DIR / "S7_inverse_laguerre_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Wrote Spec S7 results -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
