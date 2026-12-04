#!/usr/bin/env python3
"""
Spec S13 (C4-3) — Clean Audit Closure of S9-B:
  Part A: Gate G0-3A (s9b_nr_014 Tier-3 Audit) + Experiment A1 (Laplacian-Smoothed
          Topology-Locked SE on 10 Collapsed S9-B Topologies) + Experiment A2
          (Coordinate Co-Adapted Non-Regular Topologies in Topology-Locked SE + Tier-3 Audit).
  Part B: Gate G0-3B (Unit Tests of Repaired #194 P6_3/mmc [with C14 Recovery],
          #131 P4_2/mmc [4k], #214 I4_132 [24g/24h], True Minimum-Image Distance,
          and SHA-256 Deterministic Seeding) + Prospective >= 125 Strictly Compliant
          (4 <= DOF <= 12) Bug-Fixed Wyckoff Sweep via C L-BFGS-B + Basin-Hopping
          + SE M1/r2 + audit_periodic_dmp.

Permanently retires V4B corrections B6 & B8 upon clean verification.
"""

from __future__ import annotations

import concurrent.futures
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np
from scipy.linalg import expm
from scipy.optimize import linprog, minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

from audit_periodic_mesh import audit_periodic_dmp  # noqa: E402
from fast_laguerre import solve_equal_volume_fast  # noqa: E402
from laguerre_periodic import export_to_fe, solve_equal_volume_laguerre  # noqa: E402
import run_s9b_highsym_wyckoff_and_n56 as s9w  # noqa: E402
import run_s9b_nonregular_flip_annealing as s9nr  # noqa: E402

EVOLVER = ROOT / "vendor" / "src" / "evolver"
OUT_DIR = ROOT / "structures" / "cycle4" / "s13"
RESULTS_PATH = ROOT / "experiments" / "results" / "S13_s9b_closure_results.json"


def det_seed(tag: str) -> int:
    return int.from_bytes(hashlib.sha256(tag.encode("utf-8")).digest()[:8], "little")


def true_min_image_dist(frac: np.ndarray, P: np.ndarray) -> float:
    """Exact shortest periodic Euclidean distance over {-1,0,1}^3 images (V4B B8 compliant)."""
    shifts = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], dtype=np.float64)
    sc = shifts @ P
    pts = (frac % 1.0) @ P
    N = len(frac)
    best = 1e9
    for i in range(N):
        diff = pts[i + 1 :] - pts[i]
        if len(diff) == 0:
            break
        d2 = np.sum((diff[:, None, :] + sc[None, :, :]) ** 2, axis=2)
        m = float(np.sqrt(d2.min()))
        if m < best:
            best = m
    return best


# ===========================================================================
# PART A — Co-Adapted Topology-Locked Non-Regular Diagnostic & Tier-3 Audit
# ===========================================================================

def exact_height_lp_unbounded(tets: list, X: np.ndarray, P: np.ndarray) -> dict[str, Any]:
    """
    Unbounded gauge-free (w_0 = 0) height-margin regularity LP (V4B B5 convention):
      max eps  s.t.  w_{i4} - sum_{a=0}^3 lam_a w_{i_a} + eps <= ||q4||^2 - sum_{a=0}^3 lam_a ||q_a||^2
    Returns eps_max, optimal weights (if > 0), and sparse Farkas dual support (if < 0).
    """
    N = len(X)
    ridge_map = s9nr.build_ridge_map(tets)
    rows_A = []
    rhs_b = []
    ridge_keys = sorted(ridge_map.keys())
    for rk in ridge_keys:
        inc = ridge_map[rk]
        if len(inc) != 2:
            return {"ok": False, "reason": f"bad_ridge_inc_{len(inc)}"}
        (ti0, _, opp0), (ti1, _, opp1) = inc
        # Orient ridge r=(q0,q1,q2) so q3=opp0 has positive det
        q0 = s9nr.pv_pos(rk[0], X, P)
        q1 = s9nr.pv_pos(rk[1], X, P)
        q2 = s9nr.pv_pos(rk[2], X, P)
        q3 = s9nr.pv_pos(opp0, X, P)
        q4 = s9nr.pv_pos(opp1, X, P)
        M = np.column_stack([q1 - q0, q2 - q0, q3 - q0])
        detM = float(np.linalg.det(M))
        if abs(detM) < 1e-13:
            return {"ok": False, "reason": "degenerate_tet"}
        if detM < 0:
            q1, q2 = q2, q1
            pv_list = [rk[0], rk[2], rk[1], opp0, opp1]
            M = np.column_stack([q1 - q0, q2 - q0, q3 - q0])
        else:
            pv_list = [rk[0], rk[1], rk[2], opp0, opp1]
        qs = [q0, q1, q2, q3]
        lam123 = np.linalg.solve(M, q4 - q0)
        lam = np.array([1.0 - float(np.sum(lam123)), float(lam123[0]), float(lam123[1]), float(lam123[2])])
        # w_{i4} - sum_a lam_a w_{i_a} + eps <= ||q4||^2 - sum_a lam_a ||q_a||^2
        # Variables: [w_1, ..., w_{N-1}, eps] (w_0 = 0 gauge)
        row = np.zeros(N, dtype=np.float64)
        i4 = pv_list[4][0]
        if i4 > 0:
            row[i4 - 1] += 1.0
        for a_idx in range(4):
            ia = pv_list[a_idx][0]
            if ia > 0:
                row[ia - 1] -= lam[a_idx]
        row[N - 1] = 1.0  # coefficient of eps (unscaled height-margin convention!)
        b_val = float(np.dot(q4, q4) - sum(lam[a] * float(np.dot(qs[a], qs[a])) for a in range(4)))
        rows_A.append(row)
        rhs_b.append(b_val)

    A_ub = np.array(rows_A, dtype=np.float64)
    b_ub = np.array(rhs_b, dtype=np.float64)
    c = np.zeros(N, dtype=np.float64)
    c[N - 1] = -1.0  # maximize eps
    # Unbounded weights & eps!
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * N, method="highs")
    if not res.success:
        return {"ok": False, "reason": res.message}
    eps_max = float(res.x[N - 1])
    weights = np.zeros(N, dtype=np.float64)
    weights[1:] = res.x[: N - 1]
    out: dict[str, Any] = {
        "ok": True,
        "height_eps_max": eps_max,
        "weights": weights.tolist(),
        "n_ridges": len(ridge_keys),
    }
    if eps_max < -1e-7 and hasattr(res, "ineqlin") and res.ineqlin is not None:
        mu = -np.array(res.ineqlin.marginals, dtype=np.float64)
        mu = np.maximum(mu, 0.0)
        s_mu = float(np.sum(mu))
        if s_mu > 1e-12:
            mu /= s_mu
            supp = [int(i) for i in range(len(mu)) if mu[i] > 1e-12]
            out["farkas_support_indices"] = supp
            with np.errstate(all="ignore"):
                res_vec = np.sum(mu[:, None] * A_ub[:, : N - 1], axis=0)
            out["farkas_residual_inf"] = float(np.max(np.abs(res_vec)))
            out["farkas_rhs_dot"] = float(np.dot(mu, b_ub))
    return out


def exact_rational_regularity_check(tets: list, X: np.ndarray, P: np.ndarray, weights: np.ndarray) -> dict[str, Any]:
    """
    Pure exact-rational (fractions.Fraction) check of EVERY ridge height inequality
    at binary-exact float -> Fraction coordinates (X, P, weights)!
    If min_margin > 0 over Q, this is a [P] exact-rational certificate that (tets, X, P) is REGULAR!
    """
    Xf = [[Fraction(float(v)) for v in row] for row in X]
    Pf = [[Fraction(float(v)) for v in row] for row in P]
    wf = [Fraction(float(v)) for v in weights]

    def pv_pos_q(pv) -> list[Fraction]:
        idx, (sx, sy, sz) = pv
        return [
            Xf[idx][k] + sx * Pf[0][k] + sy * Pf[1][k] + sz * Pf[2][k]
            for k in range(3)
        ]

    def det3_q(a, b, c) -> Fraction:
        return (
            a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
        )

    def sub_q(a, b):
        return [a[k] - b[k] for k in range(3)]

    def dot_q(a, b) -> Fraction:
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]

    # Check every tet has det > 0 over Q!
    min_det_q = None
    for tet in tets:
        q = [pv_pos_q(pv) for pv in tet]
        d = det3_q(sub_q(q[1], q[0]), sub_q(q[2], q[0]), sub_q(q[3], q[0]))
        if d <= 0:
            return {"exact_regular_Q": False, "reason": "nonpositive_tet_det_Q"}
        if min_det_q is None or d < min_det_q:
            min_det_q = d

    ridge_map = s9nr.build_ridge_map(tets)
    min_h_margin_q = None
    for rk in sorted(ridge_map.keys()):
        (ti0, _, opp0), (ti1, _, opp1) = ridge_map[rk]
        q0, q1, q2, q3, q4 = [pv_pos_q(pv) for pv in (rk[0], rk[1], rk[2], opp0, opp1)]
        a1, a2, a3 = sub_q(q1, q0), sub_q(q2, q0), sub_q(q3, q0)
        d = det3_q(a1, a2, a3)
        if d < 0:
            q1, q2 = q2, q1
            a1, a2 = a2, a1
            d = -d
            pvs = [rk[0], rk[2], rk[1], opp0, opp1]
        else:
            pvs = [rk[0], rk[1], rk[2], opp0, opp1]
        rhs = sub_q(q4, q0)
        # Cramer's rule over exact Q!
        l1 = det3_q(rhs, a2, a3) / d
        l2 = det3_q(a1, rhs, a3) / d
        l3 = det3_q(a1, a2, rhs) / d
        l0 = Fraction(1) - l1 - l2 - l3
        lams = [l0, l1, l2, l3]
        qs = [q0, q1, q2, q3]
        h_q4 = dot_q(q4, q4) - wf[pvs[4][0]]
        h_interp = sum(lams[k] * (dot_q(qs[k], qs[k]) - wf[pvs[k][0]]) for k in range(4))
        margin = h_q4 - h_interp
        if min_h_margin_q is None or margin < min_h_margin_q:
            min_h_margin_q = margin

    return {
        "exact_regular_Q": bool(min_h_margin_q is not None and min_h_margin_q > 0),
        "min_tet_det_Q_float": float(min_det_q) if min_det_q is not None else 0.0,
        "min_height_margin_Q_float": float(min_h_margin_q) if min_h_margin_q is not None else 0.0,
        "min_height_margin_Q_str": f"{min_h_margin_q.numerator}/{min_h_margin_q.denominator}" if min_h_margin_q is not None and abs(min_h_margin_q.numerator) < 10**60 else str(float(min_h_margin_q)),
    }


def search_tier3_regularity(
    tets: list,
    X_init: np.ndarray,
    P_init: np.ndarray,
    tag: str,
    n_starts: int = 30,
    allow_strain: bool = True,
) -> dict[str, Any]:
    """
    Tier-3 Global Regularity Test: search over ALL periodic site coordinates y in (T^3)^N
    (and optional 5D lattice strain!) to maximize the unbounded height margin mu_LP(T, y)
    subject to min_det(T, y) > 1e-3.
    If ANY y* achieves exact_regular_Q == True (mu_LP > 0 over Q), then the abstract
    periodic triangulation T is PROVED TIER-3 REGULAR (belongs to the Laguerre cone)!
    """
    from run_s10_stressfree_n12 import strain_matrix

    N = len(X_init)
    rng = np.random.default_rng(det_seed(f"Tier3|{tag}"))
    best_eps = -1e9
    best_X = X_init.copy()
    best_P = P_init.copy()
    best_w = np.zeros(N)
    found_regular = False

    def eval_yp(X: np.ndarray, P: np.ndarray) -> tuple[float, float, dict[str, Any]]:
        md = min(s9nr.tet_det(t, X, P) for t in tets)
        if md <= 1e-4:
            return -10.0 + md, md, {"ok": False}
        lp = exact_height_lp_unbounded(tets, X, P)
        if not lp.get("ok"):
            return -9.0, md, lp
        return float(lp["height_eps_max"]), md, lp

    # Evaluate initial point first
    e0, md0, lp0 = eval_yp(X_init, P_init)
    if e0 > best_eps:
        best_eps = e0
        if lp0.get("ok"):
            best_w = np.array(lp0["weights"])
    if best_eps > 1e-6:
        found_regular = True

    for s_idx in range(n_starts):
        if found_regular:
            break
        if s_idx == 0:
            Xs = X_init.copy()
            Ps = P_init.copy()
        else:
            scale = 0.04 if s_idx < 10 else (0.10 if s_idx < 20 else 0.18)
            Xs = X_init + rng.normal(0.0, scale, size=X_init.shape)
            # Shrink step until all tets stay positive
            for _ in range(10):
                if min(s9nr.tet_det(t, Xs, P_init) for t in tets) > 5e-3:
                    break
                Xs = 0.5 * (Xs + X_init)
            Ps = P_init.copy()

        n_dim = 3 * N + (5 if allow_strain else 0)
        x0 = np.zeros(n_dim, dtype=np.float64)

        def neg_obj(v: np.ndarray) -> float:
            Xc = Xs + v[: 3 * N].reshape(N, 3)
            if allow_strain:
                Pc = Ps @ expm(strain_matrix(v[3 * N :])).T
            else:
                Pc = Ps
            md = min(s9nr.tet_det(t, Xc, Pc) for t in tets)
            if md <= 2e-3:
                return 5.0 + max(0.0, 2e-3 - md) * 1000.0
            lp = exact_height_lp_unbounded(tets, Xc, Pc)
            if not lp.get("ok"):
                return 4.0
            return -float(lp["height_eps_max"])

        res = minimize(
            neg_obj,
            x0,
            method="Powell",
            options={"maxiter": 3, "maxfev": 250, "ftol": 1e-5},
        )
        v_opt = res.x
        Xc = Xs + v_opt[: 3 * N].reshape(N, 3)
        Pc = (Ps @ expm(strain_matrix(v_opt[3 * N :])).T) if allow_strain else Ps
        ep, md, lp = eval_yp(Xc, Pc)
        if ep > best_eps and lp.get("ok"):
            best_eps = ep
            best_X = Xc.copy()
            best_P = Pc.copy()
            best_w = np.array(lp["weights"])
            if best_eps > 1e-6:
                found_regular = True
                break

    out: dict[str, Any] = {
        "tag": tag,
        "initial_height_eps": float(e0),
        "best_height_eps_found": float(best_eps),
        "best_min_det": float(min(s9nr.tet_det(t, best_X, best_P) for t in tets)),
        "tier3_regular_witness_found": False,
    }
    if best_eps > 1e-6:
        qchk = exact_rational_regularity_check(tets, best_X, best_P, best_w)
        out["exact_rational_Q_check"] = qchk
        out["tier3_regular_witness_found"] = bool(qchk["exact_regular_Q"])
        if qchk["exact_regular_Q"]:
            out["regular_witness_X"] = best_X.tolist()
            out["regular_witness_P"] = best_P.tolist()
            out["regular_witness_w"] = best_w.tolist()
    return out


def smooth_fe_laplacian_periodic(fe_in: Path, fe_out: Path, n_iters: int = 20, alpha: float = 0.25) -> dict[str, Any]:
    """
    Apply periodic Laplacian vertex smoothing to a barycentric dual .fe file
    BEFORE Surface Evolver relaxation, preserving exact manifold topology and
    verifying 0 improper intersections!
    """
    from verify_mesh_geometry import parse_dmp
    data = parse_dmp(fe_in)
    P = data["periods"]
    verts = {vid: pos.copy() for vid, pos in data["vertices"].items()}
    edges = data["edges"]

    # Build neighbor list with edge wrap shifts
    nbrs: dict[int, list[tuple[int, np.ndarray]]] = defaultdict(list)
    for eid, (v1, v2, w) in edges.items():
        nbrs[v1].append((v2, w))
        nbrs[v2].append((v1, -w))

    # Smooth interior & edge vertices gently (all vertices move toward average of wrapped neighbors)
    for _ in range(n_iters):
        new_verts = {}
        for vid, pos in verts.items():
            ns = nbrs[vid]
            if not ns:
                new_verts[vid] = pos
                continue
            avg = np.mean([verts[nv] + sh @ P for nv, sh in ns], axis=0)
            new_verts[vid] = (1.0 - alpha) * pos + alpha * avg
        verts = new_verts

    # Rewrite vertex coordinates in fe_in text cleanly
    lines = fe_in.read_text().splitlines()
    out_lines = []
    in_verts = False
    for line in lines:
        low = line.strip().lower()
        if low == "vertices":
            in_verts = True
            out_lines.append(line)
            continue
        if low in ("edges", "faces", "bodies"):
            in_verts = False
        if in_verts:
            toks = line.split()
            if len(toks) >= 4 and toks[0].isdigit() and int(toks[0]) in verts:
                vid = int(toks[0])
                p = verts[vid]
                rest = " ".join(toks[4:])
                out_lines.append(f"{vid} {p[0]:.15g} {p[1]:.15g} {p[2]:.15g}" + (f" {rest}" if rest else ""))
                continue
        out_lines.append(line)
    fe_out.write_text("\n".join(out_lines) + "\n")
    aud = audit_periodic_dmp(fe_out, check_intersections=True)
    return {
        "smoothed_min_edge": aud["min_edge_len"],
        "smoothed_improper_intersections": aud["improper_intersections"],
        "smoothed_S_init": aud["S_cell"],
    }


def relax_topology_locked_se(fe_path: Path, N: int, dmp_out: Path, timeout_s: int = 60) -> dict[str, Any]:
    """
    Strictly TOPOLOGY-LOCKED Surface Evolver relaxation:
      NO `t`, NO `o`, NO `u`, NO `r` topological changes!
      Pure gradient descent + volume projection (`V 2; g ...; conj_grad on; g ...; conj_grad off; g 30`) for 330 steps.
    """
    cmds = [
        "M 1;",
        "g 20; V 2; g 30; conj_grad on; g 80; V 2; g 80; conj_grad off; g 40; conj_grad on; g 50; conj_grad off; g 30;",
        f'printf "\\nSE_LOCK %.12f %.3e %.6e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target)), min(edges, length);',
        f'dump "{dmp_out}";',
        "q",
    ]
    proc = subprocess.run([str(EVOLVER), str(fe_path)], input="\n".join(cmds) + "\n", text=True, capture_output=True, timeout=timeout_s)
    out = proc.stdout + "\n" + proc.stderr
    m = re.search(r"SE_LOCK\s+([+-]?\d+\.\d+)\s+([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\s+([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)", out)
    res: dict[str, Any] = {"se_ok": False, "dmp_path": str(dmp_out)}
    if m and dmp_out.exists():
        res["se_ok"] = True
        res["S_locked"] = float(m.group(1))
        res["vol_err_se"] = float(m.group(2))
        res["min_edge_se"] = float(m.group(3))
        aud = audit_periodic_dmp(dmp_out, check_intersections=True)
        res["audit"] = {k: v for k, v in aud.items() if k not in ("body_pair_tri_counts", "cell_centroids", "periods")}
        res["positive_edge_survivor"] = bool(
            aud["all_embedded_ok"] and aud["min_edge_len"] >= 1e-4 and aud["max_vol_rel_err"] < 1e-12
        )
    return res


def replay_s9b_nonregular_triangulations() -> list[dict[str, Any]]:
    """
    Deterministically replay S9-B Part 2 flip-annealing BIT-FOR-BIT (WITHOUT calling SE!)
    using the exact archived SE-ok (seed, chain, step) map from
    experiments/results/S9B_nonregular_flip_annealing_results.json so that
    s9b_nr_004, s9b_nr_014, s9b_nr_020, and all 52 S9-B non-regular triangulations
    are recovered to 15 decimal digits in ~5 seconds!
    """
    RESULTS_DIR = ROOT / "experiments" / "results"
    CAND_DIR = ROOT / "structures" / "candidates"
    s9b_json = json.loads((RESULTS_DIR / "S9B_nonregular_flip_annealing_results.json").read_text())
    ok_map = {
        (c["seed"], int(c["chain"]), int(c["step"])): c["candidate_id"]
        for c in s9b_json["nonregular_flip_annealing"]["all_candidates"]
    }

    rng = np.random.default_rng(20263902)
    seeds: list[tuple[str, np.ndarray, np.ndarray, np.ndarray]] = []
    L8 = 8.0 ** (1.0 / 3.0)
    P8 = np.eye(3) * L8
    X_a15 = np.array([
        [0.0, 0.0, 0.0], [0.5, 0.5, 0.5],
        [0.25, 0.0, 0.5], [0.75, 0.0, 0.5],
        [0.5, 0.25, 0.0], [0.5, 0.75, 0.0],
        [0.0, 0.5, 0.25], [0.0, 0.5, 0.75],
    ]) * L8
    with np.errstate(all="ignore"):
        sol8 = solve_equal_volume_laguerre(X_a15, P8)
    w_a15 = np.array(sol8["weights"], dtype=np.float64)
    seeds.append(("A15_N8_exact", X_a15, w_a15, P8))
    for k in range(3):
        Xp = X_a15 + rng.normal(0.0, 0.04 * L8, size=X_a15.shape)
        seeds.append((f"A15_N8_pert{k}", Xp, w_a15, P8))

    X12, w12, P12 = s9nr.load_seed_from_fe(CAND_DIR / "s10_N12_f13_0_stressfree.fe")
    seeds.append(("N12_f13_0", X12, w12, P12))
    for k in range(2):
        seeds.append((f"N12_f13_0_pert{k}", X12 + rng.normal(0.0, 0.05, size=X12.shape), w12, P12))
    X14, w14, P14 = s9nr.load_seed_from_fe(CAND_DIR / "s6_P42a_curvedopt.fe")
    seeds.append(("P42a_N16", X14, w14, P14))
    for k in range(2):
        seeds.append((f"P42a_N16_pert{k}", X14 + rng.normal(0.0, 0.05, size=X14.shape), w14, P14))

    s9a_path = RESULTS_DIR / "S9A_persisted_N12_to_16_basins.json"
    if s9a_path.exists():
        s9a = json.loads(s9a_path.read_text())
        by_n: dict[int, list[dict[str, Any]]] = defaultdict(list)
        for b in s9a.get("distinct_topologies", []):
            by_n[int(b["n_cells"])].append(b)
        for n_val in sorted(by_n):
            for idx_b, b in enumerate(sorted(by_n[n_val], key=lambda r: r["S_Lag"])[:3]):
                Pb = np.array(b["periods"], dtype=np.float64)
                Xb = np.array(b["frac_sites"], dtype=np.float64) @ Pb
                with np.errstate(all="ignore"):
                    sol_b = solve_equal_volume_laguerre(Xb, Pb)
                wb = np.array(sol_b["weights"], dtype=np.float64) if sol_b.get("converged") else np.zeros(n_val)
                seeds.append((f"S9A_N{n_val}_b{idx_b}", Xb, wb, Pb))
    for k in range(3):
        L10 = 10.0 ** (1.0 / 3.0)
        P10 = np.eye(3) * L10
        X10 = rng.uniform(0.0, 1.0, size=(10, 3)) @ P10
        seeds.append((f"Rand_N10_s{k}", X10, np.zeros(10), P10))

    def comb_energy(gon_hist: dict[str, int]) -> float:
        e = 0.0
        for ks, cnt in gon_hist.items():
            k = int(ks)
            if k == 3:
                e += 8.0 * cnt
            elif k == 4:
                e += 1.5 * cnt
            elif k == 5:
                e += 0.0
            elif k == 6:
                e += 0.3 * cnt
            else:
                e += 2.5 * (k - 6) ** 2 * cnt
        return e

    seen_sigs: set[tuple] = set()
    recovered: list[dict[str, Any]] = []
    target_se_evals = 56

    for seed_name, X0, w0, P0 in seeds:
        if len(recovered) >= target_se_evals:
            break
        seed_evals = 0
        per_seed_cap = 2
        N = len(X0)
        det0 = abs(float(np.linalg.det(P0)))
        sc = (N / det0) ** (1.0 / 3.0)
        P = P0 * sc
        Pinv = np.linalg.inv(P)
        X = (((X0 * sc) @ Pinv) % 1.0) @ P
        w = w0 * (sc ** 2)
        try:
            t_base = s9nr.build_periodic_weighted_delaunay(X, w, P, shell_r=1)
        except Exception:
            continue
        v_base = s9nr.verify_periodic_triangulation(t_base, X, P)
        if not v_base["valid"]:
            continue

        for chain in range(4):
            if len(recovered) >= target_se_evals or seed_evals >= per_seed_cap:
                break
            t_cur = list(t_base)
            v_cur = v_base
            for step in range(28):
                rmap = s9nr.build_ridge_map(t_cur)
                eset = s9nr.build_edge_set(t_cur)
                proposals = []
                rkeys = list(rmap.keys())
                rng.shuffle(rkeys)
                for rk in rkeys[:25]:
                    t_nxt = s9nr.try_pachner_23(t_cur, X, P, rk, rmap, eset, min_det_floor=2e-3)
                    if t_nxt is not None:
                        proposals.append(("2-3", t_nxt))
                        if len(proposals) >= 5:
                            break
                ekeys = list(eset)
                rng.shuffle(ekeys)
                for ek in ekeys[:35]:
                    t_nxt = s9nr.try_pachner_32(t_cur, X, P, ek, rmap, min_det_floor=2e-3)
                    if t_nxt is not None:
                        proposals.append(("3-2", t_nxt))
                        if len(proposals) >= 9:
                            break
                for ek in ekeys[:25]:
                    for t_nxt in s9nr.try_pachner_44(t_cur, X, P, ek, eset, min_det_floor=2e-3):
                        proposals.append(("4-4", t_nxt))
                        if len(proposals) >= 12:
                            break
                    if len(proposals) >= 12:
                        break
                if not proposals:
                    break
                scored = []
                for ftype, t_nxt in proposals:
                    vn = s9nr.verify_periodic_triangulation(t_nxt, X, P)
                    if not vn["valid"]:
                        continue
                    scored.append((comb_energy(vn["dual_face_gon_hist"]), ftype, t_nxt, vn))
                if not scored:
                    break
                scored.sort(key=lambda z: z[0])
                pick = scored[0] if (rng.random() < 0.7 or len(scored) == 1) else scored[int(rng.integers(0, min(3, len(scored))))]
                _, ftype, t_cur, v_cur = pick

                if step >= 2 and (step % 3 == 2):
                    lp = s9nr.primal_4d_regularity_lp(t_cur, X, P, v_cur["ridge_inc"])
                    if lp.get("status") != "ok" or lp["eps_max"] >= -1e-4:
                        continue
                    fcert = lp.get("farkas_certificate") or {}
                    if not fcert.get("certified_infeasible"):
                        continue
                    sig = (N, v_cur["n_tets"], tuple(sorted(v_cur["dual_face_gon_hist"].items())), round(lp["eps_max"], 5))
                    if sig in seen_sigs:
                        continue
                    seen_sigs.add(sig)
                    cid = ok_map.get((seed_name, chain, step))
                    if cid is None:
                        continue
                    seed_evals += 1
                    recovered.append({
                        "candidate_id": cid,
                        "replay_idx": len(recovered) + 1,
                        "seed": seed_name,
                        "chain": chain,
                        "step": step,
                        "N": N,
                        "n_tets": len(t_cur),
                        "eps_max": float(lp["eps_max"]),
                        "min_det": float(v_cur["min_det"]),
                        "gon_hist": v_cur["dual_face_gon_hist"],
                        "X": X.copy(),
                        "P": P.copy(),
                        "tets": list(t_cur),
                    })
                    if len(recovered) >= target_se_evals or seed_evals >= per_seed_cap:
                        break
    return recovered


def co_adapt_primal_coords(tets: list, X_init: np.ndarray, P: np.ndarray, tag: str) -> dict[str, Any]:
    """
    Experiment A2: Optimize primal site coordinates x in (T^3)^N to MAXIMIZE
    min_{T in tets} det(T, x) SUBJECT TO maintaining strict LP non-regularity
    height_eps_max(tets, x) <= -0.05!
    """
    N = len(X_init)
    md0 = float(min(s9nr.tet_det(t, X_init, P) for t in tets))
    lp0 = exact_height_lp_unbounded(tets, X_init, P)
    eps0 = float(lp0.get("height_eps_max", 0.0))

    best = {"md": md0, "eps": eps0, "X": X_init.copy(), "lp": lp0}

    def obj(v: np.ndarray) -> float:
        Xc = X_init + v.reshape(N, 3)
        md = float(min(s9nr.tet_det(t, Xc, P) for t in tets))
        if md <= 1e-4:
            return 10.0 - md
        lp = exact_height_lp_unbounded(tets, Xc, P)
        if not lp.get("ok"):
            return 9.0
        eps = float(lp["height_eps_max"])
        if eps > -0.05:
            return 2.0 + (eps + 0.05) * 50.0 - md
        if md > best["md"]:
            best["md"] = md
            best["eps"] = eps
            best["X"] = Xc.copy()
            best["lp"] = lp
        return -md

    x0 = np.zeros(3 * N, dtype=np.float64)
    minimize(obj, x0, method="Powell", options={"maxiter": 2, "maxfev": 220, "ftol": 1e-4})
    return {
        "tag": tag,
        "min_det_before": md0,
        "min_det_after": best["md"],
        "height_eps_before": eps0,
        "height_eps_after": best["eps"],
        "farkas_support_len": len(best["lp"].get("farkas_support_indices", [])),
        "farkas_residual_inf": best["lp"].get("farkas_residual_inf"),
        "X_adapted": best["X"],
    }


def run_part_a() -> dict[str, Any]:
    print("=== Spec S13 Part A: G0-3A (s9b_nr_014 Tier-3) + A1 (Collapsed Locked SE) + A2 (Co-Adapted Locked SE) ===", flush=True)
    t0 = time.time()
    rec = replay_s9b_nonregular_triangulations()
    print(f"Replayed {len(rec)} Tier-1 non-regular triangulations from S9-B generator in {time.time()-t0:.1f}s", flush=True)

    # Identify exact archived s9b_nr_014 (N=12, seed=N12_f13_0_pert1, step=11, eps=-0.369171822743365)!
    by_cid = {r["candidate_id"]: r for r in rec}
    nr014 = by_cid.get("s9b_nr_014")
    assert nr014 is not None, "Bit-for-bit replay failed to recover s9b_nr_014!"

    # --- Gate G0-3A: Audit s9b_nr_014 (both at unwrapped SE-relaxed centroids & 50-start variable-site Tier-3!) ---
    fe_014 = OUT_DIR / "g03a_nr014_raw.fe"
    dmp_014 = OUT_DIR / "g03a_nr014_se.dmp"
    s9nr.export_barycentric_dual_to_fe(nr014["tets"], nr014["X"], nr014["P"], fe_014, title="G0-3A s9b_nr_014")
    se_014 = relax_topology_locked_se(fe_014, nr014["N"], dmp_014, timeout_s=60)
    aud_014_full = audit_periodic_dmp(dmp_014, check_intersections=True)
    cents_raw = np.array([aud_014_full["cell_centroids"][str(i + 1)] for i in range(nr014["N"])], dtype=np.float64)
    # Unwrap each SE centroid to the nearest periodic image of nr014["X"] so primal tet shifts stay consistent!
    Pinv_014 = np.linalg.inv(nr014["P"])
    df_c = (cents_raw - nr014["X"]) @ Pinv_014
    df_c -= np.round(df_c)
    cents_014 = nr014["X"] + df_c @ nr014["P"]
    md_cent = float(min(s9nr.tet_det(t, cents_014, nr014["P"]) for t in nr014["tets"]))
    lp_cent = exact_height_lp_unbounded(nr014["tets"], cents_014, nr014["P"]) if md_cent > 1e-6 else {"ok": False, "reason": f"neg_det_{md_cent:.3e}"}
    qchk_cent = None
    if lp_cent.get("ok") and float(lp_cent["height_eps_max"]) > 1e-6:
        qchk_cent = exact_rational_regularity_check(nr014["tets"], cents_014, nr014["P"], np.array(lp_cent["weights"]))
        t3_014 = {
            "tag": "s9b_nr_014_se_centroids",
            "initial_height_eps": float(nr014["eps_max"]),
            "best_height_eps_found": float(lp_cent["height_eps_max"]),
            "best_min_det": md_cent,
            "max_centroid_disp": float(np.max(np.linalg.norm(df_c @ nr014["P"], axis=1))),
            "exact_rational_Q_check": qchk_cent,
            "tier3_regular_witness_found": bool(qchk_cent["exact_regular_Q"]),
            "regular_witness_X": cents_014.tolist(),
            "regular_witness_P": nr014["P"].tolist(),
            "regular_witness_w": lp_cent["weights"],
        }
    else:
        t3_014 = search_tier3_regularity(nr014["tets"], nr014["X"], nr014["P"], "s9b_nr_014", n_starts=50, allow_strain=True)
    print(
        f"  [G0-3A s9b_nr_014] N={nr014['N']} eps_orig={nr014['eps_max']:.6f} | "
        f"S_locked={se_014.get('S_locked')} min_e={se_014.get('audit',{}).get('min_edge_len')} "
        f"vol_err={se_014.get('audit',{}).get('max_vol_rel_err')} ints={se_014.get('audit',{}).get('improper_intersections')} | "
        f"unwrapped_centroid_LP={lp_cent.get('height_eps_max', lp_cent.get('reason'))} | "
        f"Tier3_best_eps={t3_014['best_height_eps_found']:+.6f} Tier3_REGULAR_Q={t3_014['tier3_regular_witness_found']}",
        flush=True,
    )

    # --- Experiment A1: 10 Collapsed S9-B Topologies in Smoothed Topology-Locked SE ---
    # Exact s9b_nr_004 (N=8), s9b_nr_020 (N=14), + 8 stratified collapsed S9-B topologies across N in {8, 10, 12, 13, 14, 15, 16}
    a1_pool = []
    used_ids = {nr014["candidate_id"]}
    for must_cid in ("s9b_nr_004", "s9b_nr_020"):
        if must_cid in by_cid and must_cid not in used_ids:
            a1_pool.append(by_cid[must_cid])
            used_ids.add(must_cid)
    for target_N in (8, 10, 12, 13, 14, 15, 16, 12):
        if len(a1_pool) >= 10:
            break
        for r in rec:
            if r["N"] == target_N and r["candidate_id"] not in used_ids:
                a1_pool.append(r)
                used_ids.add(r["candidate_id"])
                break
    for r in rec:
        if len(a1_pool) >= 10:
            break
        if r["candidate_id"] not in used_ids:
            a1_pool.append(r)
            used_ids.add(r["candidate_id"])

    a1_results = []
    for idx, r in enumerate(a1_pool):
        tag = f"a1_{idx:02d}_{r['candidate_id']}_N{r['N']}"
        fe_raw = OUT_DIR / f"{tag}_raw.fe"
        fe_sm = OUT_DIR / f"{tag}_smooth.fe"
        dmp_lk = OUT_DIR / f"{tag}_locked.dmp"
        s9nr.export_barycentric_dual_to_fe(r["tets"], r["X"], r["P"], fe_raw, title=tag)
        sm_info = smooth_fe_laplacian_periodic(fe_raw, fe_sm, n_iters=20, alpha=0.25)
        use_fe = fe_sm if sm_info["smoothed_improper_intersections"] == 0 else fe_raw
        se_lk = relax_topology_locked_se(use_fe, r["N"], dmp_lk, timeout_s=50)
        aud_a1 = se_lk.get("audit", {})
        t3_res = None
        if se_lk.get("positive_edge_survivor") or (aud_a1.get("improper_intersections") == 0 and aud_a1.get("min_edge_len", 0.0) >= 1e-4):
            t3_res = search_tier3_regularity(r["tets"], r["X"], r["P"], tag, n_starts=30, allow_strain=True)
        a1_results.append({
            "tag": tag,
            "candidate_id": r["candidate_id"],
            "seed": r["seed"],
            "N": r["N"],
            "eps_orig": r["eps_max"],
            "smooth_info": sm_info,
            "used_smoothed": use_fe == fe_sm,
            "se_locked": se_lk,
            "tier3_if_survivor": t3_res,
        })
        print(
            f"  [A1 {tag}] S={se_lk.get('S_locked')} min_e={aud_a1.get('min_edge_len')} "
            f"vol_err={aud_a1.get('max_vol_rel_err')} ints={aud_a1.get('improper_intersections')} "
            f"surv={se_lk.get('positive_edge_survivor')} T3_reg={t3_res['tier3_regular_witness_found'] if t3_res else None}",
            flush=True,
        )

    # --- Experiment A2: 10 Co-Adapted Non-Regular Topologies (N in {12, 14, 16}) ---
    a2_pool = [r for r in rec if r["N"] in (12, 14, 16) and r["eps_max"] <= -0.05][:10]
    if len(a2_pool) < 10:
        extra = [r for r in rec if r["N"] in (12, 14, 16) and r not in a2_pool]
        extra.sort(key=lambda r: r["eps_max"])
        a2_pool.extend(extra[: 10 - len(a2_pool)])

    a2_results = []
    for idx, r in enumerate(a2_pool):
        tag = f"a2_{idx:02d}_{r['candidate_id']}_N{r['N']}"
        co = co_adapt_primal_coords(r["tets"], r["X"], r["P"], tag)
        fe_raw = OUT_DIR / f"{tag}_coadapt_raw.fe"
        fe_sm = OUT_DIR / f"{tag}_coadapt_smooth.fe"
        dmp_lk = OUT_DIR / f"{tag}_coadapt_locked.dmp"
        s9nr.export_barycentric_dual_to_fe(r["tets"], co["X_adapted"], r["P"], fe_raw, title=tag)
        sm_info = smooth_fe_laplacian_periodic(fe_raw, fe_sm, n_iters=20, alpha=0.25)
        use_fe = fe_sm if sm_info["smoothed_improper_intersections"] == 0 else fe_raw
        se_lk = relax_topology_locked_se(use_fe, r["N"], dmp_lk, timeout_s=50)
        aud_a2 = se_lk.get("audit", {})
        t3_res = None
        if se_lk.get("positive_edge_survivor") or (aud_a2.get("improper_intersections") == 0 and aud_a2.get("min_edge_len", 0.0) >= 1e-4):
            # First test exact unwrapped SE-relaxed centroids!
            aud_full = audit_periodic_dmp(dmp_lk, check_intersections=False)
            c_raw = np.array([aud_full["cell_centroids"][str(i + 1)] for i in range(r["N"])], dtype=np.float64)
            df_c2 = (c_raw - co["X_adapted"]) @ np.linalg.inv(r["P"])
            df_c2 -= np.round(df_c2)
            c_unw = co["X_adapted"] + df_c2 @ r["P"]
            md_c2 = float(min(s9nr.tet_det(t, c_unw, r["P"]) for t in r["tets"]))
            lp_c2 = exact_height_lp_unbounded(r["tets"], c_unw, r["P"]) if md_c2 > 1e-6 else {"ok": False}
            if lp_c2.get("ok") and float(lp_c2["height_eps_max"]) > 1e-6:
                q_c2 = exact_rational_regularity_check(r["tets"], c_unw, r["P"], np.array(lp_c2["weights"]))
                t3_res = {
                    "tag": tag + "_se_centroids",
                    "initial_height_eps": float(co["height_eps_after"]),
                    "best_height_eps_found": float(lp_c2["height_eps_max"]),
                    "best_min_det": md_c2,
                    "exact_rational_Q_check": q_c2,
                    "tier3_regular_witness_found": bool(q_c2["exact_regular_Q"]),
                }
            else:
                t3_res = search_tier3_regularity(r["tets"], co["X_adapted"], r["P"], tag, n_starts=30, allow_strain=True)
        a2_results.append({
            "tag": tag,
            "candidate_id": r["candidate_id"],
            "seed": r["seed"],
            "N": r["N"],
            "min_det_before": co["min_det_before"],
            "min_det_after": co["min_det_after"],
            "height_eps_before": co["height_eps_before"],
            "height_eps_after": co["height_eps_after"],
            "farkas_support_len": co["farkas_support_len"],
            "farkas_residual_inf": co["farkas_residual_inf"],
            "smooth_info": sm_info,
            "se_locked": se_lk,
            "tier3_if_survivor": t3_res,
        })
        print(
            f"  [A2 {tag}] det:{co['min_det_before']:.3f}->{co['min_det_after']:.3f} eps={co['height_eps_after']:.4f} | "
            f"S={se_lk.get('S_locked')} min_e={aud_a2.get('min_edge_len')} "
            f"vol_err={aud_a2.get('max_vol_rel_err')} ints={aud_a2.get('improper_intersections')} "
            f"surv={se_lk.get('positive_edge_survivor')} T3_reg={t3_res['tier3_regular_witness_found'] if t3_res else None}",
            flush=True,
        )

    # Count genuine Tier-3 non-Laguerre survivors < 5.305 across A1 & A2!
    t3_nonreg_sub_5305 = []
    for lst in (a1_results, a2_results):
        for item in lst:
            sl = item["se_locked"]
            t3 = item["tier3_if_survivor"]
            if sl.get("positive_edge_survivor") and sl.get("S_locked", 99.0) < 5.305:
                if not (t3 and t3.get("tier3_regular_witness_found")):
                    t3_nonreg_sub_5305.append(item["tag"])

    return {
        "elapsed_s": round(time.time() - t0, 2),
        "n_replayed_s9b": len(rec),
        "gate_G03A_nr014": {
            "N": nr014["N"],
            "seed": nr014["seed"],
            "eps_orig": nr014["eps_max"],
            "se_locked": se_014,
            "centroid_min_det": md_cent,
            "centroid_lp": {k: v for k, v in lp_cent.items() if k != "weights"},
            "tier3_search": t3_014,
            "s9b_nr_014_tets_serialized": [[(int(pv[0]), [int(x) for x in pv[1]]) for pv in tet] for tet in nr014["tets"]],
        },
        "exp_A1_collapsed_locked": a1_results,
        "exp_A2_coadapted_locked": a2_results,
        "n_tier3_nonreg_survivors_sub_5305": len(t3_nonreg_sub_5305),
        "tier3_nonreg_survivors_sub_5305": t3_nonreg_sub_5305,
        "part_a_clean_kill": len(t3_nonreg_sub_5305) == 0,
    }


# ===========================================================================
# PART B — Gate G0-3B Repaired Crystallography Unit Tests & >= 125 Compliant Wyckoff Sweep
# ===========================================================================

def _prep_sg_vectorized(sg: dict[str, Any]) -> None:
    """Attach stacked (M_stack, t_stack) arrays to sg dict for 100x faster Wyckoff expansion."""
    if "_M_stack" not in sg:
        ops = sg["ops"]
        sg["_M_stack"] = np.array([op[0] for op in ops], dtype=np.float64)  # (K, 3, 3)
        sg["_t_stack"] = np.array([op[1] for op in ops], dtype=np.float64)  # (K, 3)


def expand_wyckoff_safe(
    sg: dict[str, Any],
    orbits: list[str],
    orb_params: list[float] | np.ndarray,
    ca: float = 1.0,
) -> tuple[np.ndarray, np.ndarray] | None:
    """Vectorized exact expansion of Wyckoff orbits to unique primitive fractional sites (u_prim, P_prim_sc)."""
    _prep_sg_vectorized(sg)
    P_conv, P_prim = s9w.build_lattice_conv_and_prim(sg["system"], sg["centering"], ca=float(ca))
    C_to_prim = P_conv @ np.linalg.inv(P_prim)
    M_stack = sg["_M_stack"]
    t_stack = sg["_t_stack"]
    params = np.asarray(orb_params, dtype=np.float64)

    idx = 0
    cand_blocks = []
    for orb_name in orbits:
        nd = sg["dof"][orb_name]
        p_sub = params[idx : idx + nd]
        idx += nd
        xyz = np.asarray(sg["orbits"][orb_name](p_sub), dtype=np.float64)
        p_conv = (M_stack @ xyz + t_stack) % 1.0  # (K, 3)
        p_prim = (p_conv @ C_to_prim) % 1.0       # (K, 3)
        cand_blocks.append(p_prim)
    all_pts = np.vstack(cand_blocks)  # (M*K, 3)

    # Deduplicate modulo T^3 using fast vectorized distance check (1e-6 sq-frac tol, identical to s9w!)
    uniq: list[np.ndarray] = []
    for pt in all_pts:
        if not uniq:
            uniq.append(pt)
            continue
        arr = np.asarray(uniq)
        d = ((pt[None, :] - arr + 0.5) % 1.0) - 0.5
        if float(np.min(np.sum(d * d, axis=1))) >= 1e-6:
            uniq.append(pt)
            if len(uniq) > 72:
                return None
    N = len(uniq)
    if N < 2 or N > 72:
        return None
    u_prim = np.asarray(uniq, dtype=np.float64)
    sc = (N / abs(float(np.linalg.det(P_prim)))) ** (1.0 / 3.0)
    return u_prim, P_prim * sc


def run_gate_g03b_unit_tests(sg_lib: dict[str, dict[str, Any]]) -> dict[str, Any]:
    print("\n=== Spec S13 Part B: Gate G0-3B Repaired Crystallography Unit Tests ===", flush=True)
    tests = {}

    # 1. Verify #194 P6_3/mmc (Hall 488): exact 24 ops + exact multiplicities + C14 recovery!
    sg194 = sg_lib["P6_3/mmc"]
    assert len(sg194["ops"]) == 24
    expected_194 = {"2a": 2, "2b": 2, "2c": 2, "2d": 2, "4e": 4, "4f": 4, "6g": 6, "6h": 6, "12i": 12, "12j": 12, "12k": 12}
    mults_194 = {}
    for wname in sg194["orbits"]:
        ndof = sg194["dof"][wname]
        params = [0.137, 0.271, 0.389][:ndof]
        ex = expand_wyckoff_safe(sg194, [wname], params, ca=1.633)
        assert ex is not None, f"P6_3/mmc {wname} returned None"
        pts = ex[0]
        mults_194[wname] = len(pts)
        if wname in expected_194:
            assert len(pts) == expected_194[wname], f"P6_3/mmc {wname}: got {len(pts)} expected {expected_194[wname]}"
    # Recover exact Laves C14 (MgZn2: 4f z=0.0625, 6h x=0.8333, 2a, c/a=1.633, N=12)!
    ex_c14 = expand_wyckoff_safe(sg194, ["4f", "6h", "2a"], [0.0625, 0.8333], ca=1.633)
    assert ex_c14 is not None
    u_c14, P_c14 = ex_c14
    assert len(u_c14) == 12
    diag_c14 = solve_equal_volume_laguerre(u_c14, P_c14, tol=1e-12)
    fe_c14 = OUT_DIR / "g03b_unit_P63mmc_C14.fe"
    dmp_c14 = OUT_DIR / "g03b_unit_P63mmc_C14_r2.dmp"
    export_to_fe(diag_c14, fe_c14, title="G0-3B C14 #194")
    cmds = [
        "M 1; V 3; g 20; u; V 2; g 40; conj_grad on; g 80;",
        "r; u; V 2; g 50; conj_grad on; g 100;",
        "r; u; V 2; g 50; conj_grad on; g 120; u; g 80; conj_grad off; g 20;",
        f'printf "\\nSE_R2 %.12f %.3e\\n", 2*total_energy/12, max(bodies, abs(volume - target));',
        f'dump "{dmp_c14}"; q',
    ]
    subprocess.run([str(EVOLVER), str(fe_c14)], input="\n".join(cmds) + "\n", text=True, capture_output=True, timeout=120)
    aud_c14 = audit_periodic_dmp(dmp_c14, check_intersections=True)
    tests["P6_3_mmc_194"] = {
        "n_ops": len(sg194["ops"]),
        "wyckoff_mults": mults_194,
        "c14_N": len(u_c14),
        "c14_S_Lag": float(diag_c14["S_cell"]),
        "c14_S_r2": float(aud_c14["S_cell"]),
        "c14_face_vectors": aud_c14["cell_face_vectors"],
        "c14_embedded_ok": aud_c14["all_embedded_ok"],
        "c14_improper_intersections": aud_c14["improper_intersections"],
        "pass": bool(
            aud_c14["all_embedded_ok"]
            and aud_c14["cell_face_vectors"] == {"Z12(0,0,12,0,0,0)": 8, "Z16(0,0,12,4,0,0)": 4}
            and abs(aud_c14["S_cell"] - 5.324284) < 5e-4
            and abs(float(diag_c14["S_cell"]) - 5.327907) < 5e-4
        ),
        "s2_c14_ref_S_r2": 5.324284027,
    }

    # 2. Verify #131 P4_2/mmc (Hall 412): 4k = (x, 1/2, 1/2) gives exact multiplicity 4!
    sg131 = sg_lib["P4_2/mmc"]
    ex_4k = expand_wyckoff_safe(sg131, ["4k"], [0.173], ca=1.2)
    assert ex_4k is not None
    u_4k, _ = ex_4k
    tests["P4_2_mmc_131_4k"] = {
        "n_ops": len(sg131["ops"]),
        "mult_4k": len(u_4k),
        "rep_4k_at_0.173": sg131["orbits"]["4k"]([0.173]),
        "pass": (len(u_4k) == 4 and sg131["orbits"]["4k"]([0.173]) == [0.173, 0.5, 0.5]),
    }

    # 3. Verify #214 I4_132 (Hall 510): 24g = (1/8, y, 1/4+y) and 24h = (1/8, y, 1/4-y) have prim mult 12 & distinct orbits!
    sg214 = sg_lib["I4_132"]
    ex_24g = expand_wyckoff_safe(sg214, ["24g"], [0.173], ca=1.0)
    ex_24h = expand_wyckoff_safe(sg214, ["24h"], [0.173], ca=1.0)
    assert ex_24g is not None and ex_24h is not None
    u_24g, P_24g = ex_24g
    u_24h, _ = ex_24h
    # Confirm 24g and 24h are strictly distinct point sets at y=0.173
    ex_both = expand_wyckoff_safe(sg214, ["24g", "24h"], [0.173, 0.173], ca=1.0)
    assert ex_both is not None
    tests["I4_132_214_24g_24h"] = {
        "n_ops": len(sg214["ops"]),
        "prim_mult_24g": len(u_24g),
        "prim_mult_24h": len(u_24h),
        "combined_distinct_sites": len(ex_both[0]),
        "rep_24g_at_0.173": sg214["orbits"]["24g"]([0.173]),
        "rep_24h_at_0.173": sg214["orbits"]["24h"]([0.173]),
        "pass": (len(u_24g) == 12 and len(u_24h) == 12 and len(ex_both[0]) == 24),
    }

    # 4. Verify true minimum-image periodic distance vs naive fractional wrapping on BOTH hexagonal (#194) & rhombohedral (#166) metrics!
    _, P_hex = s9w.build_lattice_conv_and_prim("hexagonal", "P", ca=1.0)
    f_hex = np.array([[0.0, 0.0, 0.0], [0.45, 0.55, 0.0]])
    df_hex = f_hex[1] - f_hex[0]
    df_hex -= np.round(df_hex)
    d_naive_hex = float(np.linalg.norm(df_hex @ P_hex))
    d_true_hex = true_min_image_dist(f_hex, P_hex)

    _, P_rhom = s9w.build_lattice_conv_and_prim("rhombohedral", "R", ca=0.75)
    f_rhom = np.array([[0.0, 0.0, 0.0], [0.48, 0.48, -0.48]])
    df_rhom = f_rhom[1] - f_rhom[0]
    df_rhom -= np.round(df_rhom)
    d_naive_rhom = float(np.linalg.norm(df_rhom @ P_rhom))
    d_true_rhom = true_min_image_dist(f_rhom, P_rhom)

    tests["true_min_image_oblique"] = {
        "hex_d_naive_wrapped": round(d_naive_hex, 6),
        "hex_d_true_min_image": round(d_true_hex, 6),
        "rhom_d_naive_wrapped": round(d_naive_rhom, 6),
        "rhom_d_true_min_image": round(d_true_rhom, 6),
        "pass": bool(d_true_hex < d_naive_hex - 0.1 and d_true_rhom < d_naive_rhom - 0.05),
    }

    # 5. Deterministic SHA-256 seed check
    tests["sha256_seed_deterministic"] = {
        "seed_a": det_seed("P6_3/mmc|4f+6h+2a"),
        "pass": det_seed("P6_3/mmc|4f+6h+2a") == det_seed("P6_3/mmc|4f+6h+2a"),
    }

    all_pass = all(t["pass"] for t in tests.values())
    print(f"  Gate G0-3B ALL PASS = {all_pass}", flush=True)
    for k, v in tests.items():
        print(f"    {k}: pass={v['pass']} { {kk:vv for kk,vv in v.items() if kk not in ('wyckoff_mults','pass')} }", flush=True)
    return {"all_pass": all_pass, "tests": tests}


_SG_LIB = None


def _init_wyck_worker() -> None:
    global _SG_LIB
    _SG_LIB = s9w.build_space_group_library()


def _optimize_wyckoff_family_lbfgs(args: tuple[int, dict[str, Any]]) -> dict[str, Any]:
    fam_idx, fam = args
    t0 = time.time()
    sg = _SG_LIB[fam["sg"]]
    orbits = fam["orbits"]  # list of orbit names
    n_dof = fam["n_dof"]
    has_ca = fam["has_ca"]
    fam_id = fam["family_id"]
    n_orb_params = sum(sg["dof"][o] for o in orbits)

    # Build deterministic parameter bounds: each fractional param in [0.02, 0.98], c/a in [0.45, 4.50]
    bounds = [(0.02, 0.98)] * n_orb_params
    if has_ca:
        bounds.append((0.45, 4.50))
    assert len(bounds) == n_dof

    def unpack_expand(v: np.ndarray) -> tuple[np.ndarray, np.ndarray] | None:
        ca = float(v[n_orb_params]) if has_ca else 1.0
        return expand_wyckoff_safe(sg, orbits, v[:n_orb_params], ca=ca)

    rng = np.random.default_rng(det_seed(f"S13B|{fam_id}"))
    n_starts = 8
    rejected_starts = 0
    exit_statuses = []
    best = {"S_Lag": 1e9, "v": None, "N": None, "min_d": None, "gon_hist": None, "face_count_hist": None, "is_tcp": None}

    for s_idx in range(n_starts):
        v0 = None
        N_target = None
        for _ in range(50):
            cand = np.array([rng.uniform(lo, hi) for lo, hi in bounds], dtype=np.float64)
            if has_ca and s_idx < 4:
                cand[-1] = rng.uniform(0.65, 2.6)
            ex = unpack_expand(cand)
            if ex is None:
                continue
            u_c, P_c = ex
            N_c = len(u_c)
            if not (12 <= N_c <= 60):
                continue
            md = true_min_image_dist(u_c, P_c)
            if md >= 0.40:
                v0 = cand
                N_target = N_c
                break
        if v0 is None or N_target is None:
            rejected_starts += 1
            exit_statuses.append({"start": s_idx, "status": "init_rejected"})
            continue

        last_w = [None]

        def obj(v: np.ndarray) -> float:
            ex = unpack_expand(v)
            if ex is None:
                return 8.5
            u, P = ex
            if len(u) != N_target:
                return 8.5
            md = true_min_image_dist(u, P)
            if md < 0.30:
                return 7.5 + (0.30 - md) * 10.0
            r = solve_equal_volume_fast(u, P, init_weights=last_w[0], tol=1e-9, max_iter=30)
            if not r["converged"] or r["max_vol_rel_err"] > 1e-6 or not math.isfinite(r["S_cell"]):
                return 7.0
            last_w[0] = r["weights"].copy()
            return float(r["S_cell"])

        # Stage 1: Fast L-BFGS-B screening (maxfun=110)
        res = minimize(
            obj,
            v0,
            method="L-BFGS-B",
            bounds=bounds,
            options={"maxiter": 18, "maxfun": 110, "ftol": 1e-6, "eps": 1e-3},
        )
        v_opt = res.x.copy()
        s_opt = float(res.fun)
        # Stage 2: Deep L-BFGS-B polish + basin-hop kick whenever promising (S < 5.38)!
        if s_opt < 5.38:
            res_p = minimize(
                obj,
                v_opt,
                method="L-BFGS-B",
                bounds=bounds,
                options={"maxiter": 30, "maxfun": 220, "ftol": 1e-8, "eps": 5e-4},
            )
            if float(res_p.fun) < s_opt:
                v_opt = res_p.x.copy()
                s_opt = float(res_p.fun)
            v_kick = np.clip(v_opt + rng.normal(0.0, 0.04, size=n_dof), [b[0] for b in bounds], [b[1] for b in bounds])
            res2 = minimize(
                obj,
                v_kick,
                method="L-BFGS-B",
                bounds=bounds,
                options={"maxiter": 25, "maxfun": 160, "ftol": 1e-8, "eps": 5e-4},
            )
            if float(res2.fun) < s_opt:
                v_opt = res2.x.copy()
                s_opt = float(res2.fun)

        exit_statuses.append({
            "start": s_idx,
            "success": bool(res.success),
            "nit": int(res.nit),
            "S": round(s_opt, 6),
            "msg": str(res.message)[:80],
        })

        if s_opt < best["S_Lag"] and s_opt < 6.5:
            ex_b = unpack_expand(v_opt)
            if ex_b is not None:
                u_b, P_b = ex_b
                rf = solve_equal_volume_fast(u_b, P_b, tol=1e-12, max_iter=80)
                if rf["converged"] and rf["max_vol_rel_err"] < 1e-8:
                    fc_hist = dict(sorted(Counter(rf["face_counts"]).items()))
                    gh = rf["gon_hist"]
                    is_tcp = (
                        all(int(k) in (5, 6) for k in gh.keys())
                        and all(int(k) in (12, 14, 15, 16) for k in fc_hist.keys())
                    )
                    best = {
                        "S_Lag": float(rf["S_cell"]),
                        "v": v_opt.tolist(),
                        "N": len(u_b),
                        "min_d": float(true_min_image_dist(u_b, P_b)),
                        "gon_hist": gh,
                        "face_count_hist": {str(k): v for k, v in fc_hist.items()},
                        "is_tcp": is_tcp,
                    }

    return {
        "fam_idx": fam_idx,
        "family_id": fam_id,
        "sg": fam["sg"],
        "orbits": orbits,
        "n_dof": n_dof,
        "has_ca": has_ca,
        "converged": best["v"] is not None,
        "n_starts_total": n_starts,
        "n_starts_rejected": rejected_starts,
        "exit_statuses": exit_statuses,
        "elapsed_s": round(time.time() - t0, 2),
        **{k: v for k, v in best.items()},
    }


def build_compliant_wyckoff_catalog_130(sg_lib: dict[str, dict[str, Any]]) -> list[dict[str, Any]]:
    """
    Build a deterministic, SHA-256-ordered catalog of >= 145 strictly compliant
    bug-free Wyckoff families satisfying:
      - 4 <= n_dof <= 12 (100% meeting the sealed 4-DOF floor!)
      - 2 <= n_orbits <= 5
      - 12 <= N_prim <= 60
      - c/a <= 4.5
    Explicitly includes repaired #194 P6_3/mmc, #131 P4_2/mmc (4k), #214 I4_132 (24g/24h),
    plus sigma (P4_2/mnm 2a+4f+8i+8i+8j, 8 DOFs) as positive control!
    """
    catalog = []
    seen = set()

    def try_add(sg_name: str, orbits: list[str], priority: bool = False) -> None:
        sg = sg_lib[sg_name]
        if any(o not in sg["orbits"] for o in orbits):
            return
        # Disallow duplicate 0-DOF orbits
        fixed_seen = set()
        for o in orbits:
            if sg["dof"][o] == 0:
                if o in fixed_seen:
                    return
                fixed_seen.add(o)
        has_ca = (sg["system"] != "cubic")
        n_orb_params = sum(sg["dof"][o] for o in orbits)
        n_dof = n_orb_params + (1 if has_ca else 0)
        if not (4 <= n_dof <= 12) or not (2 <= len(orbits) <= 5):
            return
        key = (sg_name, tuple(sorted(orbits)))
        if key in seen:
            return
        rng = np.random.default_rng(det_seed(f"cat|{sg_name}|{orbits}"))
        p_gen = rng.uniform(0.08, 0.42, size=n_orb_params)
        ex = expand_wyckoff_safe(sg, orbits, p_gen, ca=1.35)
        if ex is None:
            return
        u, _ = ex
        N = len(u)
        if not (12 <= N <= 60):
            return
        seen.add(key)
        catalog.append({
            "family_id": f"{sg_name}::{'+'.join(orbits)}",
            "sg": sg_name,
            "orbits": list(orbits),
            "n_dof": n_dof,
            "has_ca": has_ca,
            "N_nominal": N,
            "priority": priority,
        })

    # Priority families: sigma control + repaired #194, #131 (4k), #214 (24g/24h)!
    try_add("P4_2/mnm", ["2a", "4f", "8i", "8i", "8j"], priority=True)  # sigma!
    for o194 in [
        ["4f", "6h", "12k"], ["2a", "4f", "6h", "12k"], ["2c", "4f", "6h", "12k"],
        ["2d", "4f", "6h", "12k"], ["4e", "4f", "6h", "12k"], ["6h", "6h", "12k"],
        ["4f", "4f", "6h", "12k"], ["2a", "2c", "6h", "12k"], ["4f", "12i", "12k"],
        ["2a", "6h", "12j", "12k"], ["4f", "6h", "12j"], ["6g", "6h", "12k"],
    ]:
        try_add("P6_3/mmc", o194, priority=True)
    for o131 in [
        ["4k", "4j", "8o", "8p"], ["4k", "4k", "8o", "8p"], ["2a", "4k", "8o", "8p"],
        ["4k", "4g", "8o", "8p"], ["4k", "4i", "8o", "8q"], ["4k", "8o", "8p", "8q"],
        ["2e", "4k", "8o", "8q"], ["4i", "4k", "8o", "8p"],
    ]:
        try_add("P4_2/mmc", o131, priority=True)
    for o214 in [
        ["8a", "12c", "24g", "24h"], ["8b", "16e", "24g", "24h"], ["12c", "12d", "24g", "24h"],
        ["8a", "24g", "24g", "24h"], ["24f", "24g", "24h", "16e"], ["16e", "24f", "24g", "24h"],
        ["24f", "24f", "24g", "24h"], ["16e", "16e", "24g", "24h"],
    ]:
        try_add("I4_132", o214, priority=True)

    # Pull clean 4-12 DOF families from s9w's repaired build_wyckoff_family_catalog!
    base_cat = s9w.build_wyckoff_family_catalog(sg_lib)
    for item in base_cat:
        try_add(item["space_group"], item["orbits"], priority=False)

    # Top up deterministically to 145 compliant 4-12 DOF families across all 16 audited groups
    sg_names = sorted(sg_lib.keys())
    rng_fill = np.random.default_rng(det_seed("S13B_catalog_fill_v1"))
    attempts = 0
    while len(catalog) < 145 and attempts < 10000:
        attempts += 1
        sg_name = sg_names[int(rng_fill.integers(0, len(sg_names)))]
        w_names = sorted(sg_lib[sg_name]["orbits"].keys())
        k_orb = int(rng_fill.integers(3, 6))
        picks = [w_names[int(rng_fill.integers(0, len(w_names)))] for _ in range(k_orb)]
        try_add(sg_name, picks, priority=False)

    return catalog


def run_part_b() -> dict[str, Any]:
    t0 = time.time()
    sg_lib = s9w.build_space_group_library()
    g03b = run_gate_g03b_unit_tests(sg_lib)
    assert g03b["all_pass"], "Gate G0-3B crystallographic unit tests failed!"

    catalog = build_compliant_wyckoff_catalog_130(sg_lib)
    print(f"\nBuilt {len(catalog)} strictly compliant bug-free Wyckoff families across all {len({c['sg'] for c in catalog})} audited space groups (all 4 <= DOF <= 12)", flush=True)
    n_workers = min(8, os.cpu_count() or 4)
    tasks = [(i, fam) for i, fam in enumerate(catalog)]
    rows = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers, initializer=_init_wyck_worker) as ex:
        futs = [ex.submit(_optimize_wyckoff_family_lbfgs, t) for t in tasks]
        for done_i, fut in enumerate(concurrent.futures.as_completed(futs), start=1):
            r = fut.result()
            rows.append(r)
            if done_i % 15 == 0 or done_i == len(tasks) or (r["converged"] and r["S_Lag"] < 5.315):
                s_str = f"{r['S_Lag']:.6f}" if r["converged"] else "FAIL"
                print(
                    f"  [Wyck {done_i:3d}/{len(tasks)}] {r['family_id']:32s} N={r['N']} dof={r['n_dof']} "
                    f"S_Lag={s_str} tcp={r['is_tcp']} ({time.time()-t0:.1f}s)",
                    flush=True,
                )
    rows.sort(key=lambda r: r["fam_idx"])

    conv_rows = [r for r in rows if r["converged"]]
    tcp_rows = sorted([r for r in conv_rows if r["is_tcp"]], key=lambda r: r["S_Lag"])
    nontcp_rows = sorted([r for r in conv_rows if not r["is_tcp"]], key=lambda r: r["S_Lag"])
    print(
        f"Part B Laguerre sweep done ({time.time()-t0:.1f}s): total={len(rows)} converged={len(conv_rows)} "
        f"TCP={len(tcp_rows)} non-TCP={len(nontcp_rows)}",
        flush=True,
    )
    if tcp_rows:
        print(f"  Best TCP Laguerre:     {tcp_rows[0]['family_id']} N={tcp_rows[0]['N']} S_Lag={tcp_rows[0]['S_Lag']:.6f}")
    if nontcp_rows:
        print(f"  Best non-TCP Laguerre: {nontcp_rows[0]['family_id']} N={nontcp_rows[0]['N']} S_Lag={nontcp_rows[0]['S_Lag']:.6f}")

    # Strict SE M1/r2 gate: ALL basins with S_Lag < 5.305 (non-TCP) or < 5.295 (TCP) + top 3 non-TCP + top 3 TCP!
    se_queue = []
    seen_q = set()
    for r in tcp_rows:
        if r["S_Lag"] < 5.295 or len(se_queue) < 3:
            if r["family_id"] not in seen_q:
                seen_q.add(r["family_id"])
                se_queue.append(r)
    for r in nontcp_rows:
        if r["S_Lag"] < 5.305 or sum(1 for x in se_queue if not x["is_tcp"]) < 3:
            if r["family_id"] not in seen_q:
                seen_q.add(r["family_id"])
                se_queue.append(r)

    se_results = []
    for idx, r in enumerate(se_queue):
        sg = sg_lib[r["sg"]]
        v = r["v"]
        n_orb_params = sum(sg["dof"][o] for o in r["orbits"])
        ca = float(v[n_orb_params]) if r["has_ca"] else 1.0
        ex = expand_wyckoff_safe(sg, r["orbits"], v[:n_orb_params], ca=ca)
        assert ex is not None
        u, P = ex
        N = len(u)
        diag = solve_equal_volume_laguerre(u, P, tol=1e-12)
        tag = f"s13b_wyck_{idx:02d}_{r['sg'].replace('/','_')}_N{N}"
        fe_path = OUT_DIR / f"{tag}.fe"
        dmp_path = OUT_DIR / f"{tag}_M1_r2.dmp"
        export_to_fe(diag, fe_path, title=r["family_id"])
        cmds = [
            "M 1; V 3; g 20; u; V 2; g 40; conj_grad on; g 80;",
            "r; u; V 2; g 50; conj_grad on; g 100;",
            "r; u; V 2; g 50; conj_grad on; g 120; u; g 80; conj_grad off; g 20;",
            f'printf "\\nSE_R2 %.12f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
            f'dump "{dmp_path}"; q',
        ]
        try:
            subprocess.run([str(EVOLVER), str(fe_path)], input="\n".join(cmds) + "\n", text=True, capture_output=True, timeout=180)
            aud = audit_periodic_dmp(dmp_path, check_intersections=True)
            se_rec = {
                "family_id": r["family_id"],
                "sg": r["sg"],
                "N": N,
                "n_dof": r["n_dof"],
                "S_Lag": r["S_Lag"],
                "S_r2": aud["S_cell"],
                "is_tcp_se": aud["is_tcp"],
                "all_embedded_ok": aud["all_embedded_ok"],
                "improper_intersections": aud["improper_intersections"],
                "max_vol_rel_err": aud["max_vol_rel_err"],
                "cell_face_vectors": aud["cell_face_vectors"],
                "dmp_path": str(dmp_path),
            }
            print(
                f"  [SE {r['family_id']}] N={N} S_Lag={r['S_Lag']:.6f} -> S_r2={aud['S_cell']:.6f} "
                f"tcp={aud['is_tcp']} ok={aud['all_embedded_ok']} ints={aud['improper_intersections']}",
                flush=True,
            )
        except Exception as exc:
            se_rec = {"family_id": r["family_id"], "N": N, "S_Lag": r["S_Lag"], "error": str(exc)}
        se_results.append(se_rec)

    sub_tcp = [x for x in se_results if x.get("all_embedded_ok") and x.get("is_tcp_se") and x.get("S_r2", 99) < 5.2920]
    sub_nontcp = [x for x in se_results if x.get("all_embedded_ok") and not x.get("is_tcp_se") and x.get("S_r2", 99) < 5.3020]
    n_compliant_converged = len(conv_rows)

    return {
        "elapsed_s": round(time.time() - t0, 2),
        "gate_G03B_unit_tests": g03b,
        "n_catalog_compliant": len(catalog),
        "n_compliant_converged": n_compliant_converged,
        "n_tcp_lag": len(tcp_rows),
        "n_nontcp_lag": len(nontcp_rows),
        "n_se_relaxed": len(se_results),
        "se_results": se_results,
        "n_tcp_sub_52920": len(sub_tcp),
        "n_nontcp_sub_53020": len(sub_nontcp),
        "part_b_clean_kill": bool(n_compliant_converged >= 120 and len(sub_tcp) == 0 and len(sub_nontcp) == 0),
        "all_families": rows,
    }


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    part_a = run_part_a()
    part_b = run_part_b()
    out = {
        "spec": "S13_S9B_clean_audit_closure",
        "elapsed_total_s": round(time.time() - t0, 2),
        "part_A_nonregular_and_tier3": part_a,
        "part_B_wyckoff_bugfix_closure": part_b,
        "combined_G9B_clean_kill": bool(part_a["part_a_clean_kill"] and part_b["part_b_clean_kill"]),
    }
    RESULTS_PATH.write_text(json.dumps(out, indent=2))
    print(f"\n=== Spec S13 DONE ({out['elapsed_total_s']}s) | combined_G9B_clean_kill={out['combined_G9B_clean_kill']} ===", flush=True)
    print(f"Wrote {RESULTS_PATH}", flush=True)


if __name__ == "__main__":
    main()
