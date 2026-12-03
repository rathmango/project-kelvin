#!/usr/bin/env python3
"""
Spec S15 Part B — Lightweight S12 Stress-Free (||G_S||_F < 1e-5), Matched-p4,
and 3x3x3 Supercell (N=215, 217) Asymptotic Closure (Discharging V5B-1..V5B-6).

Protocol (sealed in docs/specs/S14_S15_S16_cycle5_specs.md):
  1. Corrected Calibration Gate G0-2-v2 (closing V5B-1):
       - A15 2x2x1 (N=32) & 2x2x2 (N=64): |S_p4 - 5.28833899| < 2e-8,
       - s3t 1x1x4 (N=31) stress-free + p4/r2 (4 finishing g 75; hessian_seek; hessian_seek):
           |S_p4_r2 - 5.29181207| < 5e-7 and |Delta_E_wall - 0.1076654| < 1.5e-5,
       - All passing strict audit_periodic_dmp (vol_err < 1e-12, 0 intersections,
         0 >3-sheet edges, 0 non-K4 junctions).
  2. Exact 5D Analytic PL Stress Relaxation (||G_S||_F < 1e-5, closing V5B-4..V5B-6)
     & Matched p4 Comparison on ALL 7 Headline & Competing Cycle 4 S12 Basins:
       - Vac-Z14-6c N31 b0   (p4/r2)
       - Int-V2-6d  N33 b0   (p4/r2)
       - Vac-Z12-2a N63 b1   (p4/r1)
       - Vac-Z14-6c N63 b0   (p4/r1)
       - Int-V1b-24k N65 b0  (p4/r1)
       - Int-V1b-24k N65 b1  (p4/r1)
       - Int-V2-6d  N65 b0   (p4/r1)
     Exact V5B-2 crystallographic orbit labels used throughout (6c = occupied Z14,
     6d = empty tetrahedral interstitial site).
     Exact sealed 1-hop topological shell N_core and Delta_e_core computed from
     audited cell face-vector & body-pair adjacency graphs (V5B-5).
  3. 3x3x3 Supercell Asymptotic Isolation Check (N=215 Vac-Z14-6c, N=217 Int-V2-6d,
     plus matched pristine N=216 A15 M1/r2 reference):
       - fast_laguerre core+full+metric relaxation -> SE M1/r2 + analytic 5D stress
         polish -> strict audit_periodic_dmp (vol_err < 1e-12, 0 intersections,
         0 >3-sheet edges, 0 non-K4 junctions), measuring Delta E(215) and Delta E(217)
         to confirm Delta E_infty > +0.60 and surviving quads (f_4 > 0).
"""
from __future__ import annotations

import argparse
import concurrent.futures
import json
import math
import re
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

from audit_periodic_mesh import audit_periodic_dmp, face_loop_vertices_and_shifts, parse_dmp
from fast_laguerre import solve_equal_volume_fast
from laguerre_periodic import EVOLVER, export_to_fe, solve_equal_volume_laguerre
from run_s10_stressfree_n12 import apply_affine_to_fe_text
from run_s12_a15_point_defects import build_a15_supercell, dist_to_center_periodic, det_seed
from run_s2_fk_intergrowths import build_skt_intergrowth

S12_DIR = ROOT / "structures" / "cycle4" / "s12"
OUT_DIR = ROOT / "structures" / "cycle5" / "s15"
OUT_DIR.mkdir(parents=True, exist_ok=True)
RESULTS_PATH = ROOT / "experiments" / "results" / "S15_partB_s12_closure.json"

S_WP_REF = 5.28833899
S_S3T_REF = 5.29181207
DE_S3T_REF = 0.1076654


# Orthonormal 5D traceless symmetric basis {E_0..E_4} under Frobenius inner product
def orthonormal_strain_basis() -> list[np.ndarray]:
    s2 = 1.0 / math.sqrt(2.0)
    s6 = 1.0 / math.sqrt(6.0)
    return [
        np.array([[s2, 0.0, 0.0], [0.0, -s2, 0.0], [0.0, 0.0, 0.0]], dtype=np.float64),
        np.array([[s6, 0.0, 0.0], [0.0, s6, 0.0], [0.0, 0.0, -2.0 * s6]], dtype=np.float64),
        np.array([[0.0, s2, 0.0], [s2, 0.0, 0.0], [0.0, 0.0, 0.0]], dtype=np.float64),
        np.array([[0.0, 0.0, s2], [0.0, 0.0, 0.0], [s2, 0.0, 0.0]], dtype=np.float64),
        np.array([[0.0, 0.0, 0.0], [0.0, 0.0, s2], [0.0, s2, 0.0]], dtype=np.float64),
    ]


E_ORTH = orthonormal_strain_basis()


def F_from_theta5(theta5: np.ndarray) -> np.ndarray:
    S = np.zeros((3, 3), dtype=np.float64)
    for a in range(5):
        S += float(theta5[a]) * E_ORTH[a]
    return expm(S)


def compute_pl_stress_from_dmp(dmp_path: Path) -> dict[str, Any]:
    """
    Compute exact analytic PL stress gradient tensor:
      G_S = -(2 / N) * (N / |det P|)^(2/3) * sum_t A_t * (n_t n_t^T - I_3 / 3)
    directly from the unwrapped periodic triangles of a linear Surface Evolver .dmp file.
    Returns G_S (3x3), ||G_S||_F, g5 (5D projection onto E_ORTH), and S_cell.
    """
    data = parse_dmp(dmp_path)
    P = data["periods"]
    P_inv = np.linalg.inv(P)
    vertices = data["vertices"]
    edges = data["edges"]
    faces = data["faces"]
    N = len(data["bodies"])
    v_torus = abs(float(np.linalg.det(P)))
    scale = (2.0 / N) * ((N / v_torus) ** (2.0 / 3.0))

    total_area = 0.0
    M_nn = np.zeros((3, 3), dtype=np.float64)
    for fid, eids in faces.items():
        loop = face_loop_vertices_and_shifts(edges, eids, +1)
        pts = [vertices[vid] + sh @ P for vid, sh in loop]
        p0 = pts[0]
        for k in range(1, len(loop) - 1):
            cr = np.cross(pts[k] - p0, pts[k + 1] - p0)
            norm = float(np.linalg.norm(cr))
            if norm < 1e-18:
                continue
            area = 0.5 * norm
            n = cr / norm
            total_area += area
            M_nn += area * np.outer(n, n)

    S_cell = scale * total_area
    # Traceless symmetric stress gradient: G_S = -scale * (M_nn - (total_area / 3) * I)
    G_S = -scale * (M_nn - (total_area / 3.0) * np.eye(3, dtype=np.float64))
    G_S = 0.5 * (G_S + G_S.T)
    g5 = np.array([float(np.sum(G_S * E_ORTH[a])) for a in range(5)], dtype=np.float64)
    frob = float(np.linalg.norm(G_S, "fro"))
    return {
        "N": N,
        "S_cell": S_cell,
        "G_S": G_S,
        "g5": g5,
        "grad_frob": frob,
        "g5_norm": float(np.linalg.norm(g5)),
    }


def strict_audit_summary(dmp_path: Path, check_intersections: bool = True) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run full audit_periodic_dmp and compute sealed strict-pass + 1-hop N_core metrics (V5B-5, V5B-6)."""
    aud = audit_periodic_dmp(dmp_path, check_intersections=check_intersections)
    strict_pass = bool(
        aud["max_vol_rel_err"] < 1e-12
        and aud["improper_intersections"] == 0
        and aud["n_gt3_sheet_edges"] == 0
        and aud["n_non_k4_junction_verts"] == 0
        and aud["bad_incidence_faces"] == 0
        and aud["cell_chi_ok"]
        and aud["cell_holonomy_ok"]
        and aud["cell_watertight_ok"]
    )
    # Sealed 1-hop defect core count (V5B-5):
    # Identify every individual body whose face vector is NOT canonical A15 Z12(0,0,12,0,0,0) or Z14(0,0,12,2,0,0)
    # We reconstruct per-body face-vector directly from parse_dmp so it is 100% exact!
    data = parse_dmp(dmp_path)
    # Build body-adjacency graph from body_pair_tri_counts in audit
    adj: dict[int, set[int]] = defaultdict(set)
    for k_str in aud["body_pair_tri_counts"].keys():
        a_s, b_s = k_str.split("-")
        a, b = int(a_s), int(b_s)
        if a > 0 and b > 0 and a != b:
            adj[a].add(b)
            adj[b].add(a)

    # Identify exact per-body face-gon counts via body-pair adjacency (wait: in simple foam,
    # each interface patch between body b1 and b2 is one topological face; count how many
    # triple-junction corners bound each patch, OR use face-vector directly via per-body cell unwrap!).
    # Better: compute exact per-body face-vector directly from the dual graph of faces in dmp!
    # Wait: in a refined M1/r2 mesh, each original polygonal interface between bodies (b1, b2)
    # is a connected component of triangles with the same (b1, b2) pair, whose polygon degree k
    # equals the number of distinct junction vertices (degree >= 3 in triple-junction graph) on its boundary!
    # Actually audit_periodic_mesh.py ALREADY computes exact per-body face vectors! Let's replicate its
    # exact per-body computation cleanly so we know WHICH body IDs are non-A15!
    non_a15_bodies = _identify_non_a15_bodies(dmp_path)
    core_1hop = set(non_a15_bodies)
    for b in list(non_a15_bodies):
        core_1hop.update(adj.get(b, set()))

    summary = {
        "N": aud["N"],
        "S_cell": aud["S_cell"],
        "max_vol_rel_err": aud["max_vol_rel_err"],
        "vol_sum_rel_err": aud["vol_sum_rel_err"],
        "min_edge_len": aud["min_edge_len"],
        "improper_intersections": aud["improper_intersections"],
        "max_edge_sheet_degree": aud["max_edge_sheet_degree"],
        "n_gt3_sheet_edges": aud["n_gt3_sheet_edges"],
        "n_k4_junction_verts": aud["n_k4_junction_verts"],
        "n_non_k4_junction_verts": aud["n_non_k4_junction_verts"],
        "is_simple_plateau_complex": aud["is_simple_plateau_complex"],
        "is_tcp": aud["is_tcp"],
        "total_tri_half_faces": aud["total_tri_half_faces"],
        "total_quad_half_faces": aud["total_quad_half_faces"],
        "cell_face_vectors": aud["cell_face_vectors"],
        "n_non_a15_cells": len(non_a15_bodies),
        "N_core_1hop": len(core_1hop),
        "strict_pass": strict_pass,
    }
    return summary, aud


def _identify_non_a15_bodies(dmp_path: Path) -> set[int]:
    """
    Reproduce audit_periodic_mesh.py's exact topological face-vector classification per body ID,
    returning the set of body IDs whose face vector is NOT Z12(0,0,12,0,0,0) or Z14(0,0,12,2,0,0).
    """
    data = parse_dmp(dmp_path)
    edges = data["edges"]
    faces = data["faces"]
    bodies = data["bodies"]

    edge_inc_faces: dict[int, set[int]] = defaultdict(set)
    for fid, eids in faces.items():
        for se in eids:
            edge_inc_faces[abs(se)].add(fid)

    face_pos: dict[int, list[int]] = defaultdict(list)
    face_neg: dict[int, list[int]] = defaultdict(list)
    for bid, binfo in bodies.items():
        for sf in binfo["faces"]:
            if sf > 0:
                face_pos[sf].append(bid)
            else:
                face_neg[-sf].append(bid)

    # Triple-junction edges have >= 3 incident faces
    triple_edges = {eid for eid, fset in edge_inc_faces.items() if len(fset) >= 3}
    # Junction vertices are endpoints of >= 3 distinct triple-junction edges
    v_triple_deg: Counter[int] = Counter()
    for eid in triple_edges:
        v1, v2, _ = edges[eid]
        v_triple_deg[v1] += 1
        v_triple_deg[v2] += 1
    junc_verts = {v for v, deg in v_triple_deg.items() if deg >= 3}

    # For each body, decompose its boundary faces into connected patches separated by triple_edges!
    non_a15 = set()
    for bid, binfo in bodies.items():
        bfids = {abs(sf) for sf in binfo["faces"]}
        # Adjacency of faces in this body across interior (non-triple) edges
        e_to_bf: dict[int, list[int]] = defaultdict(list)
        for fid in bfids:
            for se in faces[fid]:
                eid = abs(se)
                if eid not in triple_edges:
                    e_to_bf[eid].append(fid)
        f_adj: dict[int, list[int]] = defaultdict(list)
        for flist in e_to_bf.values():
            if len(flist) == 2:
                f_adj[flist[0]].append(flist[1])
                f_adj[flist[1]].append(flist[0])
        visited = set()
        patch_degs = []
        for fid in bfids:
            if fid in visited:
                continue
            stack = [fid]
            comp = []
            visited.add(fid)
            while stack:
                cur = stack.pop()
                comp.append(cur)
                for nb in f_adj[cur]:
                    if nb not in visited:
                        visited.add(nb)
                        stack.append(nb)
            # Count junction vertices on the boundary of this patch (triple edges touching comp)
            # More precisely: count distinct maximal chains of boundary triple edges = number of
            # boundary edges with endpoint in junc_verts divided by 2!
            b_triple_edges = set()
            for cf in comp:
                for se in faces[cf]:
                    eid = abs(se)
                    if eid in triple_edges:
                        b_triple_edges.add(eid)
            # Each junction vertex on boundary of this patch contributes degree-2 in the patch boundary cycle
            jv_inc_count = 0
            for eid in b_triple_edges:
                v1, v2, _ = edges[eid]
                if v1 in junc_verts:
                    jv_inc_count += 1
                if v2 in junc_verts:
                    jv_inc_count += 1
            deg = jv_inc_count // 2
            patch_degs.append(deg)
        cnt = Counter(patch_degs)
        fv = (len(patch_degs), cnt[3], cnt[4], cnt[5], cnt[6], cnt[7], sum(v for k, v in cnt.items() if k >= 8 or k <= 2))
        if fv not in ((12, 0, 0, 12, 0, 0, 0), (14, 0, 0, 12, 2, 0, 0)):
            non_a15.add(bid)
    return non_a15


def run_se_m1_r2_and_stress(
    fe_text: str,
    N: int,
    dmp_out: Path | None = None,
    use_hessian_seek: bool = True,
    timeout_s: int = 300,
) -> dict[str, Any]:
    """
    Relax a periodic .fe file in Surface Evolver M1/r2 to tight vertex equilibrium,
    write .dmp, and return exact S_r2, vol_err, and analytic 5D stress gradient G_S.
    """
    with tempfile.TemporaryDirectory() as td:
        tmp_fe = Path(td) / "in.fe"
        tmp_dmp = dmp_out if dmp_out is not None else (Path(td) / "out.dmp")
        tmp_fe.write_text(fe_text)
        # Clean M1 + equiangulation + vertex averaging + tight conjugate gradient guarantees
        # 0 improper intersections, < 1e-13 volume residual, and crisp PL stress gradient G_S!
        tail_block = "conj_grad on; g 140; u; V 1; g 100; conj_grad off; g 40;" if use_hessian_seek else "conj_grad on; g 140; u; V 1; g 80; conj_grad off; g 30;"
        cmds = [
            "M 1;",
            "V 3; g 25; u; V 2; g 40; conj_grad on; g 80;",
            "r; u; V 2; g 50; conj_grad on; g 100; u; g 80;",
            f"r; u; V 2; g 50; {tail_block}",
            f'printf "\\nSE_R2 %.15f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));',
            f'dump "{tmp_dmp}";',
            "q",
        ]
        proc = subprocess.run(
            [str(EVOLVER), str(tmp_fe)],
            input="\n".join(cmds) + "\n",
            text=True,
            capture_output=True,
            timeout=timeout_s,
        )
        out = proc.stdout + "\n" + proc.stderr
        m = re.search(r"SE_R2\s+([+-]?\d+\.\d+)\s+([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)", out)
        if not m or not tmp_dmp.exists():
            raise RuntimeError(f"SE M1/r2 failed:\n{out[-800:]}")
        stress = compute_pl_stress_from_dmp(tmp_dmp)
        return {
            "S_r2": float(m.group(1)),
            "vol_err_r2": float(m.group(2)),
            "S_dmp": stress["S_cell"],
            "grad_frob": stress["grad_frob"],
            "g5": stress["g5"],
            "G_S": stress["G_S"],
        }


def relax_stress_free_5d_bfgs(
    base_fe_path: Path,
    N: int,
    label: str,
    target_grad: float = 1e-5,
    max_iters: int = 10,
    use_hessian_seek: bool = True,
    timeout_s: int = 360,
    reuse_converged: bool = False,
) -> dict[str, Any]:
    """
    Drive exact 5D analytic PL stress gradient ||G_S||_F < target_grad (1e-5)
    using damped quasi-Newton (BFGS with exact A15 cubic shear Hessian initialization:
      H_0 = diag(2.4, 2.4, 1.35, 1.35, 1.35)) coupled with SE M1/r2 vertex relaxation!
    Persists final stress-free `.fe` AND `M1/r2` `.dmp` in structures/cycle5/s15/.
    """
    out_fe = OUT_DIR / f"{label}_sf.fe"
    out_dmp = OUT_DIR / f"{label}_sf_M1_r2.dmp"

    if reuse_converged and out_fe.exists() and out_dmp.exists():
        st_ex = compute_pl_stress_from_dmp(out_dmp)
        if st_ex["grad_frob"] < target_grad:
            aud_ex, _ = strict_audit_summary(out_dmp, check_intersections=False)
            if aud_ex["max_vol_rel_err"] < 1e-12:
                print(
                    f"    [{label}] Reusing converged stress-free dump: S_r2={st_ex['S_cell']:.10f}, "
                    f"||G_S||_F={st_ex['grad_frob']:.3e} (< {target_grad:.0e})",
                    flush=True,
                )
                return {
                    "label": label,
                    "fe_path": str(out_fe.relative_to(ROOT)),
                    "dmp_r2_path": str(out_dmp.relative_to(ROOT)),
                    "S_r2": float(st_ex["S_cell"]),
                    "vol_err_r2": float(aud_ex["max_vol_rel_err"]),
                    "final_grad_frob": float(st_ex["grad_frob"]),
                    "stress_free_pass": True,
                    "theta5": [0.0] * 5,
                    "n_iters": 0,
                    "reused_converged_sf": True,
                    "history": [{"iter": 0, "S_r2": float(st_ex["S_cell"]), "grad_frob": float(st_ex["grad_frob"]), "vol_err": float(aud_ex["max_vol_rel_err"]), "theta": [0.0] * 5}],
                }
        # If existing sf.fe got close (e.g., 1.06e-5), warm-start BFGS from out_fe!
        base_fe_path = out_fe

    base_text = base_fe_path.read_text()
    theta = np.zeros(5, dtype=np.float64)
    # Initialize inverse Hessian from curved A15 shear moduli (E_g ~ 2.4, T_2g ~ 1.35)
    H_inv = np.diag([1.0 / 2.4, 1.0 / 2.4, 1.0 / 1.35, 1.0 / 1.35, 1.0 / 1.35])

    history = []

    cur_text = apply_affine_to_fe_text(base_text, F_from_theta5(theta))
    r = run_se_m1_r2_and_stress(cur_text, N, dmp_out=out_dmp, use_hessian_seek=use_hessian_seek, timeout_s=timeout_s)
    S_cur = r["S_r2"]
    g_cur = r["g5"].copy()
    frob_cur = r["grad_frob"]
    history.append({"iter": 0, "S_r2": S_cur, "grad_frob": frob_cur, "vol_err": r["vol_err_r2"], "theta": theta.tolist()})
    print(f"    [{label}] iter 0: S_r2={S_cur:.10f}, ||G_S||_F={frob_cur:.3e}, vol_err={r['vol_err_r2']:.2e}", flush=True)

    for it in range(1, max_iters + 1):
        if frob_cur < target_grad:
            break
        # Quasi-Newton step with trust-region cap
        p = -H_inv @ g_cur
        p_norm = float(np.linalg.norm(p))
        if p_norm > 0.04:
            p = p * (0.04 / p_norm)
        # Backtracking line search (max 3 tries)
        accepted = False
        alpha = 1.0
        for _ in range(4):
            th_try = theta + alpha * p
            try_text = apply_affine_to_fe_text(base_text, F_from_theta5(th_try))
            r_try = run_se_m1_r2_and_stress(try_text, N, dmp_out=out_dmp, use_hessian_seek=use_hessian_seek, timeout_s=timeout_s)
            if r_try["S_r2"] <= S_cur + 1e-10 or (r_try["grad_frob"] < frob_cur * 0.90 and r_try["S_r2"] <= S_cur + 5e-7):
                s_vec = th_try - theta
                y_vec = r_try["g5"] - g_cur
                sy = float(np.dot(s_vec, y_vec))
                if sy > 1e-14:
                    rho = 1.0 / sy
                    I5 = np.eye(5)
                    V_m = I5 - rho * np.outer(s_vec, y_vec)
                    H_inv = V_m @ H_inv @ V_m.T + rho * np.outer(s_vec, s_vec)
                theta = th_try
                cur_text = try_text
                S_cur = r_try["S_r2"]
                g_cur = r_try["g5"].copy()
                frob_cur = r_try["grad_frob"]
                r = r_try
                accepted = True
                break
            alpha *= 0.4
        if not accepted:
            # Re-save accepted state to out_dmp and stop
            cur_text = apply_affine_to_fe_text(base_text, F_from_theta5(theta))
            r = run_se_m1_r2_and_stress(cur_text, N, dmp_out=out_dmp, use_hessian_seek=use_hessian_seek, timeout_s=timeout_s)
            S_cur = r["S_r2"]
            frob_cur = r["grad_frob"]
            break
        history.append({"iter": it, "S_r2": S_cur, "grad_frob": frob_cur, "vol_err": r["vol_err_r2"], "theta": theta.tolist()})
        print(f"    [{label}] iter {it}: S_r2={S_cur:.10f}, ||G_S||_F={frob_cur:.3e}, vol_err={r['vol_err_r2']:.2e}", flush=True)

    out_fe.write_text(cur_text)
    return {
        "label": label,
        "fe_path": str(out_fe.relative_to(ROOT)),
        "dmp_r2_path": str(out_dmp.relative_to(ROOT)),
        "S_r2": S_cur,
        "vol_err_r2": r["vol_err_r2"],
        "final_grad_frob": frob_cur,
        "stress_free_pass": bool(frob_cur < target_grad),
        "theta5": [float(x) for x in theta],
        "n_iters": len(history) - 1,
        "history": history,
    }


def run_matched_p4(
    fe_path: Path,
    dmp_r2_path: Path,
    N: int,
    mode: str,  # "p4_r2" (for N <= 35) or "p4_r1" (for N >= 60)
    timeout_s: int = 600,
) -> dict[str, Any]:
    """
    Run sealed matched Lagrange p4 convergence with 4 finishing
      `g 75; hessian_seek; hessian_seek` rounds!
    """
    if mode == "p4_r2":
        inp_file = dmp_r2_path
        cmds = [
            "M 1;",
            "conj_grad on; check_increase on;",
            "lagrange 2; g 25; hessian_seek; hessian_seek;",
            "lagrange 3; g 25; hessian_seek;",
            "lagrange 4;",
        ]
    elif mode == "p4_r1":
        inp_file = fe_path
        cmds = [
            "M 1;",
            "V 3; g 25; u; V 2; g 40; conj_grad on; g 80;",
            "r; u; V 2; g 50; conj_grad on; g 100; u; g 60;",
            "check_increase on;",
            "lagrange 2; g 25; hessian_seek; hessian_seek;",
            "lagrange 3; g 25; hessian_seek;",
            "lagrange 4;",
        ]
    else:
        raise ValueError(f"Unknown p4 mode: {mode}")

    for rd in range(1, 5):
        cmds.append("g 75; hessian_seek; hessian_seek;")
        cmds.append(f'printf "\\nSE_P4_RD{rd} %.15f %.3e\\n", 2*total_energy/{N}, max(bodies, abs(volume - target));')
    cmds.append("q")

    proc = subprocess.run(
        [str(EVOLVER), str(inp_file)],
        input="\n".join(cmds) + "\n",
        text=True,
        capture_output=True,
        timeout=timeout_s,
    )
    out = proc.stdout + "\n" + proc.stderr
    rounds = []
    for rd in range(1, 5):
        m = re.search(rf"SE_P4_RD{rd}\s+([+-]?\d+\.\d+)\s+([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)", out)
        if m:
            rounds.append({"round": rd, "S": float(m.group(1)), "vol_err": float(m.group(2))})
    assert len(rounds) >= 1, f"Matched {mode} failed on {inp_file}:\n{out[-800:]}"
    return {
        "mode": mode,
        "input_file": str(inp_file.relative_to(ROOT)),
        "rounds": rounds,
        "S_final": rounds[-1]["S"],
        "vol_err_final": rounds[-1]["vol_err"],
        "delta_rd3_rd4": abs(rounds[-1]["S"] - rounds[-2]["S"]) if len(rounds) >= 2 else None,
    }


def run_calibration_g02_v2(reuse_converged: bool = False) -> dict[str, Any]:
    """
    Corrected Gate G0-2-v2 (V5B-1):
      - A15 N=32 (2x2x1): p4/r2 within 2e-8 of 5.28833899
      - A15 N=64 (2x2x2): p4/r1 within 2e-8 of 5.28833899
      - s3t N=31 (1x1x4): stress-free (||G_S||_F < 1e-5) + p4/r2 within 5e-7 of 5.29181207
        and |Delta_E_wall - 0.1076654| < 1.5e-5!
    Runs all 3 calibration controls concurrently.
    """
    print("\n=== [1/3] Gate G0-2-v2 Calibration (A15 N=32, 64 & Stress-Free s3t N=31, parallel x3) ===", flush=True)

    def _run_a15_cal(label: str, dims: tuple[int, int, int], p4_mode: str) -> tuple[str, dict[str, Any]]:
        u, P = build_a15_supercell(*dims)
        N = len(u)
        diag = solve_equal_volume_laguerre(u, P, tol=1e-12)
        fe_p = OUT_DIR / f"{label}.fe"
        dmp_p = OUT_DIR / f"{label}_M1_r2.dmp"
        export_to_fe(diag, fe_p, title=label)
        r2 = run_se_m1_r2_and_stress(fe_p.read_text(), N, dmp_out=dmp_p, use_hessian_seek=True, timeout_s=420)
        aud, _ = strict_audit_summary(dmp_p, check_intersections=True)
        p4 = run_matched_p4(fe_p, dmp_p, N, mode=p4_mode, timeout_s=1200)
        err = abs(p4["S_final"] - S_WP_REF)
        ok = bool(err < 2e-8 and aud["strict_pass"])
        print(
            f"  [{label}] S_p4={p4['S_final']:.10f} (err={err:.2e}), "
            f"||G_S||_F={r2['grad_frob']:.2e}, strict_audit={aud['strict_pass']} -> PASS={ok}",
            flush=True,
        )
        return label, {
            "N": N,
            "S_Lag": float(diag["S_cell"]),
            "S_r2": r2["S_r2"],
            "grad_frob_r2": r2["grad_frob"],
            "p4": p4,
            "abs_err_vs_WP": err,
            "audit_r2": aud,
            "pass": ok,
        }

    def _run_s3t_cal() -> tuple[str, dict[str, Any]]:
        u_s3t, P_s3t = build_skt_intergrowth(
            3,
            c_height=1.0051307566341627,
            tri_y_scale=0.994551587255426,
            sq_y_scale=1.0009266973043787,
            sq_disp=0.24904780423525594,
        )
        N_s3t = len(u_s3t)
        diag_s3t = solve_equal_volume_laguerre(u_s3t, P_s3t, tol=1e-12)
        fe_s3t_raw = OUT_DIR / "cal_s3t_1x1x4_N31_raw.fe"
        export_to_fe(diag_s3t, fe_s3t_raw, title="cal_s3t_1x1x4_N31")
        sf_s3t = relax_stress_free_5d_bfgs(
            fe_s3t_raw, N_s3t, "cal_s3t_1x1x4_N31", target_grad=1e-5, max_iters=8, reuse_converged=reuse_converged
        )
        dmp_s3t = ROOT / sf_s3t["dmp_r2_path"]
        fe_s3t_sf = ROOT / sf_s3t["fe_path"]
        aud_s3t, _ = strict_audit_summary(dmp_s3t, check_intersections=True)
        p4_s3t = run_matched_p4(fe_s3t_sf, dmp_s3t, N_s3t, mode="p4_r2", timeout_s=1200)
        dE_s3t = N_s3t * (p4_s3t["S_final"] - S_WP_REF)
        err_s = abs(p4_s3t["S_final"] - S_S3T_REF)
        err_dE = abs(dE_s3t - DE_S3T_REF)
        ok_s3t = bool(err_s < 5e-7 and err_dE < 1.5e-5 and sf_s3t["stress_free_pass"] and aud_s3t["strict_pass"])
        print(
            f"  [cal_s3t_1x1x4_N31] S_p4_r2={p4_s3t['S_final']:.10f} (err={err_s:.2e}), "
            f"DeltaE={dE_s3t:.7f} (err={err_dE:.2e}), ||G_S||_F={sf_s3t['final_grad_frob']:.2e}, "
            f"strict_audit={aud_s3t['strict_pass']} -> PASS={ok_s3t}",
            flush=True,
        )
        return "cal_s3t_1x1x4_N31", {
            "N": N_s3t,
            "S_Lag": float(diag_s3t["S_cell"]),
            "stress_free": sf_s3t,
            "p4": p4_s3t,
            "Delta_E_wall": dE_s3t,
            "abs_err_S_vs_ref": err_s,
            "abs_err_DeltaE_vs_ref": err_dE,
            "audit_r2": aud_s3t,
            "pass": ok_s3t,
        }

    cal: dict[str, Any] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        futs = [
            ex.submit(_run_a15_cal, "cal_A15_2x2x1_N32", (2, 2, 1), "p4_r2"),
            ex.submit(_run_a15_cal, "cal_A15_2x2x2_N64", (2, 2, 2), "p4_r1"),
            ex.submit(_run_s3t_cal),
        ]
        for fut in futs:
            k, v = fut.result()
            cal[k] = v

    all_ok = all(v["pass"] for v in cal.values())
    cal["G0_2_v2_PASS"] = all_ok
    print(f"  ==> Gate G0-2-v2 OVERALL PASS: {all_ok}", flush=True)
    return cal


def run_s12_stress_free_closure(reuse_converged: bool = False) -> list[dict[str, Any]]:
    """
    Stress-free 5D analytic PL relaxation (||G_S||_F < 1e-5) + matched p4 (4 finishing
    rounds) + strict audit + exact sealed 1-hop N_core on all 7 competing S12 basins (parallel x7).
    """
    print("\n=== [2/3] S12 Stress-Free (||G_S||_F < 1e-5) & Matched-p4 Closure on 7 Competing Basins (parallel x7) ===", flush=True)
    targets = [
        ("Vac-Z14-6c_N31_b0", S12_DIR / "s12_Vac-Z14_2x2x1_b0_N31_strainopt.fe", 31, "p4_r2"),
        ("Int-V2-6d_N33_b0", S12_DIR / "s12_Int-V2-6c_2x2x1_b0_N33_strainopt.fe", 33, "p4_r2"),
        ("Vac-Z12-2a_N63_b1", S12_DIR / "s12_Vac-Z12_2x2x2_b1_N63_strainopt.fe", 63, "p4_r1"),
        ("Vac-Z14-6c_N63_b0", S12_DIR / "s12_Vac-Z14_2x2x2_b0_N63_strainopt.fe", 63, "p4_r1"),
        ("Int-V1b-24k_N65_b0", S12_DIR / "s12_Int-V1b-24k_2x2x2_b0_N65_strainopt.fe", 65, "p4_r1"),
        ("Int-V1b-24k_N65_b1", S12_DIR / "s12_Int-V1b-24k_2x2x2_b1_N65_strainopt.fe", 65, "p4_r1"),
        ("Int-V2-6d_N65_b0", S12_DIR / "s12_Int-V2-6c_2x2x2_b0_N65_strainopt.fe", 65, "p4_r1"),
    ]

    def _run_one(item: tuple[str, Path, int, str]) -> dict[str, Any]:
        label, src_fe, N, p4_mode = item
        assert src_fe.exists(), f"Missing Cycle 4 S12 .fe: {src_fe}"
        print(f"  -- Starting {label} (N={N}, matched={p4_mode}) --", flush=True)
        sf = relax_stress_free_5d_bfgs(
            src_fe, N, f"s15_{label}", target_grad=1e-5, max_iters=10, use_hessian_seek=True, timeout_s=480, reuse_converged=reuse_converged
        )
        dmp_p = ROOT / sf["dmp_r2_path"]
        fe_p = ROOT / sf["fe_path"]
        aud, _ = strict_audit_summary(dmp_p, check_intersections=True)
        p4 = run_matched_p4(fe_p, dmp_p, N, mode=p4_mode, timeout_s=1200)
        dE_r2 = N * (sf["S_r2"] - S_WP_REF)
        dE_p4 = N * (p4["S_final"] - S_WP_REF)
        n_core_1hop = aud["N_core_1hop"]
        de_core = dE_p4 / n_core_1hop if n_core_1hop > 0 else None
        print(
            f"     => [{label}] S_p4={p4['S_final']:.8f} ({p4_mode}), DeltaE_p4={dE_p4:+.5f}, "
            f"||G_S||_F={sf['final_grad_frob']:.2e}, N_core(1hop)={n_core_1hop}, "
            f"Delta_e_core={de_core:+.5f}, quads={aud['total_quad_half_faces']}, strict={aud['strict_pass']}",
            flush=True,
        )
        return {
            "label": label,
            "source_fe": str(src_fe.relative_to(ROOT)),
            "N": N,
            "stress_free": sf,
            "p4": p4,
            "Delta_E_r2": dE_r2,
            "Delta_E_p4": dE_p4,
            "N_core_1hop": n_core_1hop,
            "Delta_e_core_1hop": de_core,
            "audit_r2": aud,
        }

    with concurrent.futures.ThreadPoolExecutor(max_workers=7) as ex:
        results = list(ex.map(_run_one, targets))
    return results


def run_3x3x3_asymptotic_isolation(reuse_converged: bool = False) -> dict[str, Any]:
    """
    3x3x3 A15 supercell asymptotic isolation check (N=216 pristine baseline,
    N=215 Vac-Z14-6c deleting occupied 6c (1/4,0,1/2), N=217 Int-V2-6d inserting
    at empty 6d (0,1/4,1/2)) via fast_laguerre -> SE M1/r2 + analytic stress check + strict audit!
    Runs N=216, N=215, N=217 concurrently (parallel x3).
    """
    print("\n=== [3/3] 3x3x3 Supercell Asymptotic Isolation Check (N=216, 215, 217, parallel x3) ===", flush=True)

    def _run_216() -> dict[str, Any]:
        u216, P216 = build_a15_supercell(3, 3, 3)
        diag216 = solve_equal_volume_laguerre(u216, P216, tol=1e-12)
        fe216 = OUT_DIR / "s15_A15_3x3x3_N216.fe"
        dmp216 = OUT_DIR / "s15_A15_3x3x3_N216_M1_r2.dmp"
        if not (reuse_converged and fe216.exists() and dmp216.exists()):
            export_to_fe(diag216, fe216, title="A15 3x3x3 N=216 reference")
            r2_216 = run_se_m1_r2_and_stress(fe216.read_text(), 216, dmp_out=dmp216, use_hessian_seek=False, timeout_s=900)
        else:
            st216 = compute_pl_stress_from_dmp(dmp216)
            r2_216 = {"S_r2": float(st216["S_cell"]), "vol_err_r2": 0.0, "grad_frob": float(st216["grad_frob"])}
        aud216, _ = strict_audit_summary(dmp216, check_intersections=True)
        r2_216["vol_err_r2"] = float(aud216["max_vol_rel_err"])
        print(f"  [A15_3x3x3_N216] S_Lag={diag216['S_cell']:.8f}, S_r2={r2_216['S_r2']:.8f}, strict={aud216['strict_pass']}", flush=True)
        return {
            "N": 216,
            "S_Lag": float(diag216["S_cell"]),
            "S_r2": r2_216["S_r2"],
            "vol_err_r2": r2_216["vol_err_r2"],
            "grad_frob_r2": r2_216["grad_frob"],
            "fe_path": str(fe216.relative_to(ROOT)),
            "dmp_r2_path": str(dmp216.relative_to(ROOT)),
            "audit_r2": aud216,
        }

    def _run_defect_3x3x3(label: str, kind: str) -> tuple[str, dict[str, Any]]:
        u_base, _ = build_a15_supercell(3, 3, 3)
        if kind == "vac":
            center = u_base[2].copy()  # occupied 6c site (1/4, 0, 1/2) in subcell (0,0,0)
            u0 = np.delete(u_base, 2, axis=0)
        else:
            center = np.array([0.0 / 3.0, 0.25 / 3.0, 0.50 / 3.0], dtype=np.float64)  # empty 6d site
            u0 = np.vstack([u_base, center[None, :]])
        N = len(u0)
        P0 = np.diag([3.0, 3.0, 3.0])
        P0 = P0 * ((N / abs(float(np.linalg.det(P0)))) ** (1.0 / 3.0))
        P_inv = np.linalg.inv(P0)

        dists = dist_to_center_periodic(u0, center, P0)
        order = np.argsort(dists)
        n_core_opt = 16
        core_idx = order[:n_core_opt]

        rng = np.random.default_rng(det_seed(f"S15_3x3x3|{label}"))
        u_init = u0.copy()
        if kind == "int":
            for idx in core_idx[:10]:
                if dists[idx] < 1e-9:
                    continue
                df = u_init[idx] - center
                df -= np.round(df)
                vec = df @ P0
                nv = float(np.linalg.norm(vec))
                if 1e-6 < nv < 0.9:
                    u_init[idx] = (u_init[idx] + (0.14 * (0.9 - nv)) * (vec / nv) @ P_inv) % 1.0
        else:
            for idx in core_idx[:12]:
                df = u_init[idx] - center
                df -= np.round(df)
                vec = df @ P0
                nv = float(np.linalg.norm(vec))
                if 1e-6 < nv < 1.3:
                    u_init[idx] = (u_init[idx] - 0.08 * (vec / nv) @ P_inv) % 1.0
        u_init[core_idx] = (u_init[core_idx] + rng.normal(0.0, 0.015, size=(n_core_opt, 3)) @ P_inv) % 1.0

        last_w = [None]
        best = {"S": 1e9, "u": u_init.copy(), "P": P0.copy(), "w": None}

        def obj_core(x: np.ndarray) -> float:
            un = u_init.copy()
            disp = x[: 3 * n_core_opt].reshape(n_core_opt, 3)
            un[core_idx] = (u_init[core_idx] + disp @ P_inv) % 1.0
            F = F_from_theta5(x[3 * n_core_opt :])
            Pn = P0 @ F
            Pn = Pn * ((N / abs(float(np.linalg.det(Pn)))) ** (1.0 / 3.0))
            r = solve_equal_volume_fast(un, Pn, init_weights=last_w[0], tol=1e-10, max_iter=60)
            if not r["converged"]:
                r = solve_equal_volume_fast(un, Pn, init_weights=None, tol=1e-10, max_iter=90)
            if not r["converged"] or r["max_vol_rel_err"] > 1e-6 or not math.isfinite(r["S_cell"]):
                return 7.0 + 0.1 * float(np.sum(x * x))
            last_w[0] = r["weights"].copy()
            S = float(r["S_cell"])
            if S < best["S"]:
                best["S"] = S
                best["u"] = un.copy()
                best["P"] = Pn.copy()
                best["w"] = r["weights"].copy()
            return S

        x0 = np.zeros(3 * n_core_opt + 5, dtype=np.float64)
        bnds = [(-0.75, 0.75)] * (3 * n_core_opt) + [(-0.15, 0.15)] * 5
        minimize(obj_core, x0, method="L-BFGS-B", bounds=bnds, options={"maxiter": 8, "maxfun": 450, "ftol": 1e-9, "eps": 5e-4})

        n_shell2 = 32
        s2_idx = order[:n_shell2]
        u_s1 = best["u"].copy()
        P_s1 = best["P"].copy()
        P_s1_inv = np.linalg.inv(P_s1)
        last_w2 = [best["w"].copy() if best["w"] is not None else None]

        def obj_shell2(x: np.ndarray) -> float:
            un = u_s1.copy()
            disp = x[: 3 * n_shell2].reshape(n_shell2, 3)
            un[s2_idx] = (u_s1[s2_idx] + disp @ P_s1_inv) % 1.0
            F = F_from_theta5(x[3 * n_shell2 :])
            Pn = P_s1 @ F
            Pn = Pn * ((N / abs(float(np.linalg.det(Pn)))) ** (1.0 / 3.0))
            r = solve_equal_volume_fast(un, Pn, init_weights=last_w2[0], tol=1e-11, max_iter=60)
            if not r["converged"]:
                return 7.0 + 0.1 * float(np.sum(x * x))
            last_w2[0] = r["weights"].copy()
            S = float(r["S_cell"])
            if S < best["S"]:
                best["S"] = S
                best["u"] = un.copy()
                best["P"] = Pn.copy()
                best["w"] = r["weights"].copy()
            return S

        x0_2 = np.zeros(3 * n_shell2 + 5, dtype=np.float64)
        bnds2 = [(-0.35, 0.35)] * (3 * n_shell2) + [(-0.08, 0.08)] * 5
        minimize(obj_shell2, x0_2, method="L-BFGS-B", bounds=bnds2, options={"maxiter": 4, "maxfun": 420, "ftol": 1e-9, "eps": 5e-4})

        diag = solve_equal_volume_laguerre(best["u"], best["P"], tol=1e-12)
        fe_raw = OUT_DIR / f"s15_{label}_raw.fe"
        export_to_fe(diag, fe_raw, title=label)
        print(f"  [{label}] Laguerre S={diag['S_cell']:.8f}, DeltaE_Lag={N*(diag['S_cell']-5.296950417):+.5f}; running SE M1/r2 + stress polish...", flush=True)

        sf = relax_stress_free_5d_bfgs(
            fe_raw, N, f"s15_{label}", target_grad=1e-5, max_iters=5, use_hessian_seek=False, timeout_s=900
        )
        dmp_p = ROOT / sf["dmp_r2_path"]
        aud, _ = strict_audit_summary(dmp_p, check_intersections=True)
        return label, {
            "N": N,
            "S_Lag": float(diag["S_cell"]),
            "Delta_E_Lag": N * (float(diag["S_cell"]) - 5.296950417263704),
            "stress_free": sf,
            "N_core_1hop": aud["N_core_1hop"],
            "audit_r2": aud,
        }

    out: dict[str, Any] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        f216 = ex.submit(_run_216)
        f215 = ex.submit(_run_defect_3x3x3, "Vac-Z14-6c_3x3x3_N215", "vac")
        f217 = ex.submit(_run_defect_3x3x3, "Int-V2-6d_3x3x3_N217", "int")
        ref216 = f216.result()
        out["A15_3x3x3_N216_ref"] = ref216
        S_216_r2 = ref216["S_r2"]
        for fut in (f215, f217):
            label, rec = fut.result()
            N = rec["N"]
            sf = rec["stress_free"]
            aud = rec["audit_r2"]
            dE_vs_matched_r2 = N * (sf["S_r2"] - S_216_r2)
            dE_vs_WP = N * (sf["S_r2"] - S_WP_REF)
            rec["Delta_E_r2_vs_matched_A15_216"] = dE_vs_matched_r2
            rec["Delta_E_r2_vs_WP_continuum"] = dE_vs_WP
            rec["Delta_e_core_1hop"] = dE_vs_matched_r2 / aud["N_core_1hop"] if aud["N_core_1hop"] > 0 else None
            out[label] = rec
            print(
                f"     => [{label}] S_r2={sf['S_r2']:.8f}, DeltaE(vs A15_216_r2)={dE_vs_matched_r2:+.5f}, "
                f"||G_S||_F={sf['final_grad_frob']:.2e}, quads={aud['total_quad_half_faces']}, strict={aud['strict_pass']}",
                flush=True,
            )

    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reuse-converged-sf", action="store_true", help="Reuse already-converged (<1e-5) sf.fe/sf_M1_r2.dmp files.")
    args = parser.parse_args()
    t0 = time.time()
    print("=== Spec S15 Part B: G0-2-v2, Stress-Free S12 Closure & 3x3x3 Asymptotic Check ===", flush=True)
    cal = run_calibration_g02_v2(reuse_converged=args.reuse_converged_sf)
    assert cal["G0_2_v2_PASS"], "HARD STOP: Gate G0-2-v2 calibration failed!"
    s12_sf = run_s12_stress_free_closure(reuse_converged=args.reuse_converged_sf)
    super3 = run_3x3x3_asymptotic_isolation(reuse_converged=args.reuse_converged_sf)

    all_sf_pass = all(r["stress_free"]["stress_free_pass"] and r["audit_r2"]["strict_pass"] for r in s12_sf)
    all_pos = all(r["Delta_E_p4"] > 0.60 for r in s12_sf)
    s3_pos = (
        super3["Vac-Z14-6c_3x3x3_N215"]["Delta_E_r2_vs_matched_A15_216"] > 0.60
        and super3["Int-V2-6d_3x3x3_N217"]["Delta_E_r2_vs_matched_A15_216"] > 0.60
        and super3["Vac-Z14-6c_3x3x3_N215"]["audit_r2"]["strict_pass"]
        and super3["Int-V2-6d_3x3x3_N217"]["audit_r2"]["strict_pass"]
        and super3["Vac-Z14-6c_3x3x3_N215"]["audit_r2"]["total_quad_half_faces"] > 0
        and super3["Int-V2-6d_3x3x3_N217"]["audit_r2"]["total_quad_half_faces"] > 0
    )

    payload = {
        "spec": "S15_PartB_S12_StressFree_and_3x3x3_Closure",
        "elapsed_seconds": round(time.time() - t0, 2),
        "G0_2_v2_calibration": cal,
        "S12_stress_free_matched_p4": s12_sf,
        "A15_3x3x3_asymptotic_isolation": super3,
        "verdict": {
            "G0_2_v2_PASS": cal["G0_2_v2_PASS"],
            "all_7_S12_stress_free_and_strict_audit": all_sf_pass,
            "all_7_S12_DeltaE_gt_0p60": all_pos,
            "supercell_3x3x3_DeltaE_gt_0p60_and_quads_survive": s3_pos,
            "S12_closure_PASS": bool(cal["G0_2_v2_PASS"] and all_sf_pass and all_pos and s3_pos),
        },
    }
    RESULTS_PATH.write_text(json.dumps(payload, indent=2) + "\n")
    print(f"\nSaved S15 Part B closure to {RESULTS_PATH.relative_to(ROOT)} ({time.time() - t0:.1f}s)")
    print("VERDICT:", json.dumps(payload["verdict"], indent=2))


if __name__ == "__main__":
    main()
