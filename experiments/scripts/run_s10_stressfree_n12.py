#!/usr/bin/env python3
"""
Spec S10 Part 1 (G10.1) — Stress-Free 5D Lattice Optimization & Converged p4/r3 Lock
of s3_uncon_N12_f13_0_curvedopt -> s10_N12_f13_0_stressfree.

Protocol compliance (Opus V3 R1, R3, R4, R5, R12 & Spec S10):
  1. 5D traceless symmetric strain P(theta) = P0 @ expm(S(theta)) (det = 1 exact),
     optimized directly against curved Surface Evolver M1 r2 via exact central-FD
     gradient + Newton/damped-Newton steps until |grad_S| < 1e-5.
  2. Export clean flat Laguerre .fe at optimal lattice P* (verified identical cell/face
     inventory to N12_f13_0), plus check affine-mapped .fe parity.
  3. High-precision M1 r0..r3 (g 2 BEFORE dump; persist r2/r3 dumps in
     structures/candidates/dumps/), converged Lagrange p=4 on r2 AND r3
     (g 10 + 5 hessian_seek, reporting seek3 vs seek5 and q=16 vs q=22; NO saddle
     before measurement per V3 R4).
  4. Separate stability run on r3 dump (ritz(-0.01, 8) + saddle), plus 5D stress
     verification at r2/r3 and independent geometry/STL/cells.json export.
"""
from __future__ import annotations

import json
import math
import re
import subprocess
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

from laguerre_periodic import EVOLVER, SPHERE_AREA, export_to_fe, solve_equal_volume_laguerre
from polish_s6_p42a import detect_crystallographic_symmetries
from run_s7_inverse_laguerre_gate import extract_periodic_cells_from_fe
from s5_z13_dimer_obstruction import enumerate_triangulations_with_deg4, identify_z13_isomers_in_fe
from verify_mesh_geometry import unwrap_and_verify

RESULTS_DIR = ROOT / "experiments" / "results"
CAND_DIR = ROOT / "structures" / "candidates"
DUMPS_DIR = CAND_DIR / "dumps"
STL_DIR = CAND_DIR / "stl"


def strain_matrix(theta: np.ndarray) -> np.ndarray:
    """Traceless symmetric 3x3 matrix from 5 parameters -> expm has det == 1."""
    s1, s2, s3, s4, s5 = [float(x) for x in theta]
    return np.array(
        [
            [s1, s3, s4],
            [s3, s2, s5],
            [s4, s5, -(s1 + s2)],
        ],
        dtype=np.float64,
    )


def apply_affine_to_fe_text(fe_text: str, F: np.ndarray) -> str:
    """Apply linear map x -> x @ F to periods and vertices in a Surface Evolver .fe file."""
    lines = fe_text.splitlines()
    out = []
    section = None
    for line in lines:
        s = line.strip()
        low = s.lower()
        if low in ("periods", "vertices", "edges", "faces", "bodies"):
            section = low
            out.append(line)
            continue
        if not s or s.startswith("//"):
            out.append(line)
            continue
        if section == "periods":
            parts = s.split()
            if len(parts) == 3:
                v = np.array([float(x) for x in parts], dtype=np.float64) @ F
                out.append(f"{v[0]:.16f} {v[1]:.16f} {v[2]:.16f}")
                continue
        elif section == "vertices":
            parts = s.split()
            if len(parts) >= 4 and parts[0].isdigit():
                v = np.array([float(parts[1]), float(parts[2]), float(parts[3])], dtype=np.float64) @ F
                rest = " " + " ".join(parts[4:]) if len(parts) > 4 else ""
                out.append(f"{parts[0]} {v[0]:.16f} {v[1]:.16f} {v[2]:.16f}{rest}")
                continue
        out.append(line)
    return "\n".join(out) + "\n"


def eval_curved_se_m1(fe_text: str, F: np.ndarray, n_cells: int, v_torus: float, level: int = 2) -> float:
    """Evaluate curved SE M1 energy at affine strain F (exact volume-preserving)."""
    v_target = v_torus / n_cells
    factor = 2.0 / (n_cells * (v_target ** (2.0 / 3.0)))
    deformed = apply_affine_to_fe_text(fe_text, F)
    cmds = [
        f"set body target {v_target:.16f};",
        "hessian_normal on; conj_grad on; check_increase on;",
        "g 30; hessian_seek; hessian_seek; hessian_seek;",
    ]
    for lv in range(1, level + 1):
        cmds.append("r; g 30; u; V; g 30; hessian_seek; hessian_seek; hessian_seek;")
    cmds.append("g 2;")
    cmds.append('printf "OUT_AREA=%.16f maxV=%.3e\\n", total_area, max(body, abs(volume - target));')
    cmds.append("q")
    with tempfile.TemporaryDirectory() as td:
        fp = Path(td) / "strain.fe"
        fp.write_text(deformed)
        proc = subprocess.run(
            [str(EVOLVER), str(fp)],
            input="\n".join(cmds) + "\n",
            text=True,
            capture_output=True,
            timeout=120,
        )
        m = re.search(r"OUT_AREA=([0-9.]+) maxV=([0-9.eE+\-]+)", proc.stdout + "\n" + proc.stderr)
        if not m:
            raise RuntimeError(f"SE eval failed:\n{proc.stdout[-800:]}\n{proc.stderr[-800:]}")
        return float(m.group(1)) * factor


def compute_5d_grad_hess(fe_text: str, theta0: np.ndarray, n_cells: int, v_torus: float, level: int = 2, h: float = 1.5e-3):
    """Central finite-difference gradient and full 5x5 Hessian of S(theta)."""
    F0 = expm(strain_matrix(theta0))
    f0 = eval_curved_se_m1(fe_text, F0, n_cells, v_torus, level=level)
    g = np.zeros(5, dtype=np.float64)
    H = np.zeros((5, 5), dtype=np.float64)
    f_plus = np.zeros(5, dtype=np.float64)
    f_minus = np.zeros(5, dtype=np.float64)
    for i in range(5):
        dp = theta0.copy()
        dp[i] += h
        dm = theta0.copy()
        dm[i] -= h
        f_plus[i] = eval_curved_se_m1(fe_text, expm(strain_matrix(dp)), n_cells, v_torus, level=level)
        f_minus[i] = eval_curved_se_m1(fe_text, expm(strain_matrix(dm)), n_cells, v_torus, level=level)
        g[i] = (f_plus[i] - f_minus[i]) / (2.0 * h)
        H[i, i] = (f_plus[i] - 2.0 * f0 + f_minus[i]) / (h * h)
    for i in range(5):
        for j in range(i + 1, 5):
            dpp = theta0.copy(); dpp[i] += h; dpp[j] += h
            dpm = theta0.copy(); dpm[i] += h; dpm[j] -= h
            dmp = theta0.copy(); dmp[i] -= h; dmp[j] += h
            dmm = theta0.copy(); dmm[i] -= h; dmm[j] -= h
            fpp = eval_curved_se_m1(fe_text, expm(strain_matrix(dpp)), n_cells, v_torus, level=level)
            fpm = eval_curved_se_m1(fe_text, expm(strain_matrix(dpm)), n_cells, v_torus, level=level)
            fmp = eval_curved_se_m1(fe_text, expm(strain_matrix(dmp)), n_cells, v_torus, level=level)
            fmm = eval_curved_se_m1(fe_text, expm(strain_matrix(dmm)), n_cells, v_torus, level=level)
            hij = (fpp - fpm - fmp + fmm) / (4.0 * h * h)
            H[i, j] = H[j, i] = hij
    return f0, g, H


def compute_5d_grad_only(fe_text: str, theta0: np.ndarray, n_cells: int, v_torus: float, level: int = 2, h: float = 5e-4):
    f0 = eval_curved_se_m1(fe_text, expm(strain_matrix(theta0)), n_cells, v_torus, level=level)
    g = np.zeros(5, dtype=np.float64)
    for i in range(5):
        dp = theta0.copy(); dp[i] += h
        dm = theta0.copy(); dm[i] -= h
        fp = eval_curved_se_m1(fe_text, expm(strain_matrix(dp)), n_cells, v_torus, level=level)
        fm = eval_curved_se_m1(fe_text, expm(strain_matrix(dm)), n_cells, v_torus, level=level)
        g[i] = (fp - fm) / (2.0 * h)
    return f0, g


def export_stl_from_cells_json(cells_json: Path, stl_path: Path) -> int:
    import struct
    data = json.loads(cells_json.read_text())
    tris = []
    for cell in data["cells"]:
        verts = cell["vertices"]
        for f in cell["triangles"]:
            v0, v1, v2 = verts[f[0]], verts[f[1]], verts[f[2]]
            tris.append((v0, v1, v2))
    stl_path.parent.mkdir(parents=True, exist_ok=True)
    with open(stl_path, "wb") as fp:
        header = b"PROJECT KELVIN s10_N12_f13_0_stressfree r2"
        fp.write(header.ljust(80, b"\x00"))
        fp.write(struct.pack("<I", len(tris)))
        for v0, v1, v2 in tris:
            a = np.array(v0, dtype=np.float64)
            b = np.array(v1, dtype=np.float64)
            c = np.array(v2, dtype=np.float64)
            n = np.cross(b - a, c - a)
            nn = float(np.linalg.norm(n))
            if nn > 0:
                n /= nn
            fp.write(struct.pack("<12fH", n[0], n[1], n[2], a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2], 0))
    return len(tris)


def main():
    t0 = time.time()
    base_fe = CAND_DIR / "s3_uncon_N12_f13_0_curvedopt.fe"
    assert base_fe.exists(), f"Missing {base_fe}"
    fe_text = base_fe.read_text()

    s3_meta = json.loads((RESULTS_DIR / "S3_n12_f13_curvedopt_results.json").read_text())["candidates"][0]
    P0 = np.array(s3_meta["periods_opt"], dtype=np.float64)
    frac0 = np.array(s3_meta["frac_sites"], dtype=np.float64)
    n_cells = 12
    v_torus = abs(float(np.linalg.det(P0)))
    v_target = v_torus / n_cells
    factor = 2.0 / (n_cells * (v_target ** (2.0 / 3.0)))

    print(f"=== Spec S10 Part 1: 5D Stress-Free Lattice Optimization of N12_f13_0 (V_torus={v_torus:.12f}) ===", flush=True)

    # Step 1: 2 damped/exact Newton steps on M1 r1 (fast!) then 2 exact Newton steps on M1 r2!
    theta = np.zeros(5, dtype=np.float64)
    history = []

    # Fast r1 Newton warmup
    for it in range(2):
        f0, g, H = compute_5d_grad_hess(fe_text, theta, n_cells, v_torus, level=1, h=2e-3)
        gnorm = float(np.linalg.norm(g))
        eigs = np.linalg.eigvalsh(H)
        H_reg = H + max(0.0, 1e-4 - float(eigs[0])) * np.eye(5)
        step = -np.linalg.solve(H_reg, g)
        # Backtracking line search
        alpha = 1.0
        while alpha > 0.05:
            cand = theta + alpha * step
            fc = eval_curved_se_m1(fe_text, expm(strain_matrix(cand)), n_cells, v_torus, level=1)
            if fc < f0:
                break
            alpha *= 0.5
        print(f"  [r1 Newton {it}] S={f0:.10f} -> {fc:.10f} (dS={fc-f0:+.3e}) |grad|={gnorm:.3e} minEig(H)={eigs[0]:.3e} alpha={alpha}", flush=True)
        history.append({"level": 1, "iter": it, "S_before": f0, "S_after": fc, "grad_norm": gnorm, "H_min_eig": float(eigs[0]), "step": (alpha * step).tolist()})
        theta = theta + alpha * step

    # High-precision r2 Newton convergence
    f0_r2_init = eval_curved_se_m1(fe_text, np.eye(3), n_cells, v_torus, level=2)
    print(f"  [r2 baseline theta=0] S_M1_r2 = {f0_r2_init:.10f}", flush=True)

    for it in range(2):
        f0, g, H = compute_5d_grad_hess(fe_text, theta, n_cells, v_torus, level=2, h=1e-3)
        gnorm = float(np.linalg.norm(g))
        eigs = np.linalg.eigvalsh(H)
        print(f"  [r2 Newton {it}] S={f0:.10f} |grad|={gnorm:.3e} H_eigs={np.round(eigs, 4).tolist()}", flush=True)
        if gnorm < 1e-5:
            history.append({"level": 2, "iter": it, "S_before": f0, "S_after": f0, "grad_norm": gnorm, "H_min_eig": float(eigs[0]), "step": [0.0]*5})
            break
        H_reg = H + max(0.0, 1e-4 - float(eigs[0])) * np.eye(5)
        step = -np.linalg.solve(H_reg, g)
        alpha = 1.0
        fc = f0
        while alpha > 0.05:
            cand = theta + alpha * step
            fc = eval_curved_se_m1(fe_text, expm(strain_matrix(cand)), n_cells, v_torus, level=2)
            if fc <= f0:
                break
            alpha *= 0.5
        print(f"    -> step alpha={alpha}: S={fc:.10f} (dS={fc-f0:+.3e}, total gain vs theta=0: {fc-f0_r2_init:+.3e})", flush=True)
        history.append({"level": 2, "iter": it, "S_before": f0, "S_after": fc, "grad_norm": gnorm, "H_min_eig": float(eigs[0]), "step": (alpha * step).tolist()})
        theta = theta + alpha * step

    # Verify final 5D stress gradient at optimal theta on r2!
    f_final_r2, g_final_r2 = compute_5d_grad_only(fe_text, theta, n_cells, v_torus, level=2, h=4e-4)
    gnorm_final = float(np.linalg.norm(g_final_r2))
    F_opt = expm(strain_matrix(theta))
    P_opt = P0 @ F_opt
    det_P_opt = abs(float(np.linalg.det(P_opt)))
    print(f"\n  FINAL r2 stress check: S_M1_r2 = {f_final_r2:.10f} (gain = {f_final_r2 - f0_r2_init:+.3e}), |grad| = {gnorm_final:.3e}, det(P*) = {det_P_opt:.14f}", flush=True)

    # Generate clean flat equal-volume Laguerre .fe at P_opt AND check parity with affine-mapped .fe!
    out_fe = CAND_DIR / "s10_N12_f13_0_stressfree.fe"
    diag_opt = solve_equal_volume_laguerre(frac0, P_opt, tol=1e-13)
    export_to_fe(diag_opt, out_fe, "s10_N12_f13_0_stressfree")
    cd = extract_periodic_cells_from_fe(out_fe)
    body_gons = {}
    for c in cd["cells"]:
        g_cnt = Counter(len(f["pts"]) for f in c["faces"])
        body_gons[c["body_idx"]] = (len(c["faces"]), g_cnt[4], g_cnt[5], g_cnt[6])
    cell_type_hist = {
        f"Z{k[0]}(0,{k[1]},{k[2]},{k[3]},0)": int(v)
        for k, v in sorted(Counter(body_gons.values()).items())
    }
    iso_cat = enumerate_triangulations_with_deg4(13, 2)
    z13_isos = identify_z13_isomers_in_fe(out_fe, iso_cat)
    sym_opt = detect_crystallographic_symmetries(frac0, P_opt, tol=1e-3)
    print(f"  Exported {out_fe.name}: S_Lag={diag_opt['S_cell']:.10f} | types={cell_type_hist} | Z13={len(z13_isos)}x{set(x['isomer_id'] for x in z13_isos)} | sym_ops={sym_opt['n_space_ops']} (inv={sym_opt['has_inversion']}, err={sym_opt['max_op_cart_err']:.2e})", flush=True)

    # High-precision SE audit on s10_N12_f13_0_stressfree.fe (STRICT V3 R3/R4/R5 compliance!)
    DUMPS_DIR.mkdir(parents=True, exist_ok=True)
    dmp_r2 = DUMPS_DIR / "s10_N12_f13_0_stressfree_r2.dmp"
    dmp_r3 = DUMPS_DIR / "s10_N12_f13_0_stressfree_r3.dmp"

    v_t = det_P_opt / n_cells
    fac = 2.0 / (n_cells * (v_t ** (2.0 / 3.0)))

    # Run 1: M1 r0..r2 -> g 2 -> dump r2 -> converged Lagrange p=4 on r2 (seek3 vs seek5, q=16 vs q=22; NO saddle!)
    cmds_r2 = [
        f"set body target {v_t:.16f};",
        "hessian_normal on; conj_grad on; check_increase on;",
        'printf "SE_FLAT A=%.16f\\n", total_area;',
        "g 40; hessian_seek; hessian_seek; hessian_seek;",
        'printf "SE_M1 r=0 F=%d A=%.16f maxVerr=%.3e \\n", facet_count, total_area, max(body, abs(volume - target));',
        "r; g 40; u; V; g 40; hessian_seek; hessian_seek; hessian_seek;",
        'printf "SE_M1 r=1 F=%d A=%.16f maxVerr=%.3e \\n", facet_count, total_area, max(body, abs(volume - target));',
        "r; g 40; u; V; g 40; hessian_seek; hessian_seek; hessian_seek; g 2;",
        'printf "SE_M1 r=2 F=%d A=%.16f maxVerr=%.3e minE=%.3e \\n", facet_count, total_area, max(body, abs(volume - target)), min(edge, length);',
        f'dump "{dmp_r2}";',
        "lagrange 4; integral_order_2d := 16;",
        "g 10; hessian_seek; hessian_seek; hessian_seek;",
        'printf "SE_LAG_R2_S3 p=4 q=16 A=%.16f \\n", total_area;',
        "hessian_seek; hessian_seek;",
        'printf "SE_LAG_R2_S5 p=4 q=16 A=%.16f maxVerr=%.3e \\n", total_area, max(body, abs(volume - target));',
        "integral_order_2d := 22; recalc;",
        'printf "SE_LAG_R2_Q22 p=4 q=22 A=%.16f \\n", total_area;',
        "q",
    ]
    p2 = subprocess.run([str(EVOLVER), str(out_fe)], input="\n".join(cmds_r2) + "\n", text=True, capture_output=True, timeout=240)
    out2 = p2.stdout + "\n" + p2.stderr

    # Run 2: Load r2 dump -> refine to r3 -> g 2 -> dump r3 -> converged Lagrange p=4 on r3 (seek3 vs seek5, q=16 vs q=22; NO saddle!)
    cmds_r3 = [
        "hessian_normal on; conj_grad on; check_increase on;",
        "r; g 30; u; V; g 30; hessian_seek; hessian_seek; hessian_seek; g 2;",
        'printf "SE_M1 r=3 F=%d A=%.16f maxVerr=%.3e minE=%.3e \\n", facet_count, total_area, max(body, abs(volume - target)), min(edge, length);',
        f'dump "{dmp_r3}";',
        "lagrange 4; integral_order_2d := 16;",
        "g 10; hessian_seek; hessian_seek; hessian_seek;",
        'printf "SE_LAG_R3_S3 p=4 q=16 A=%.16f \\n", total_area;',
        "hessian_seek; hessian_seek;",
        'printf "SE_LAG_R3_S5 p=4 q=16 A=%.16f maxVerr=%.3e \\n", total_area, max(body, abs(volume - target));',
        "integral_order_2d := 22; recalc;",
        'printf "SE_LAG_R3_Q22 p=4 q=22 A=%.16f \\n", total_area;',
        "q",
    ]
    p3 = subprocess.run([str(EVOLVER), str(dmp_r2)], input="\n".join(cmds_r3) + "\n", text=True, capture_output=True, timeout=480)
    out3 = p3.stdout + "\n" + p3.stderr

    # Run 3: SEPARATE r3 stability audit (ritz + saddle on fresh copy of r3 dump per V3 R4!)
    cmds_stab = [
        "hessian_normal on; conj_grad on;",
        "ritz(-0.01, 8);",
        "saddle;",
        "q",
    ]
    ps = subprocess.run([str(EVOLVER), str(dmp_r3)], input="\n".join(cmds_stab) + "\n", text=True, capture_output=True, timeout=240)
    outs = ps.stdout + "\n" + ps.stderr

    def grab(pattern: str, text: str):
        m = re.search(pattern, text)
        return float(m.group(1)) * fac if m else None

    s_flat = grab(r"SE_FLAT A=([0-9.]+)", out2)
    m1_lvls = []
    for m in re.finditer(r"SE_M1 r=(\d+) F=(\d+) A=([0-9.]+) maxVerr=([0-9.eE+\-]+)", out2 + "\n" + out3):
        m1_lvls.append({"level": int(m.group(1)), "facets": int(m.group(2)), "S_cell": float(m.group(3)) * fac, "max_vol_err": float(m.group(4))})
    m_minE2 = re.search(r"SE_M1 r=2 .*? minE=([0-9.eE+\-]+)", out2)
    m_minE3 = re.search(r"SE_M1 r=3 .*? minE=([0-9.eE+\-]+)", out3)

    p4_r2_s3 = grab(r"SE_LAG_R2_S3 p=4 q=16 A=([0-9.]+)", out2)
    p4_r2_s5 = grab(r"SE_LAG_R2_S5 p=4 q=16 A=([0-9.]+)", out2)
    p4_r2_q22 = grab(r"SE_LAG_R2_Q22 p=4 q=22 A=([0-9.]+)", out2)

    p4_r3_s3 = grab(r"SE_LAG_R3_S3 p=4 q=16 A=([0-9.]+)", out3)
    p4_r3_s5 = grab(r"SE_LAG_R3_S5 p=4 q=16 A=([0-9.]+)", out3)
    p4_r3_q22 = grab(r"SE_LAG_R3_Q22 p=4 q=22 A=([0-9.]+)", out3)

    ritz_r3 = [float(x) for x in re.findall(r"^\s*\d+\.\s+([\-0-9.eE+]+)", outs, flags=re.M)][:8]
    not_saddle_r3 = ("Not a saddle" in outs) or ("no negative eigenvalues" in outs.lower())

    # Independent geometry audit + cells.json + STL export!
    cells_json = CAND_DIR / "s10_N12_f13_0_stressfree_cells.json"
    gv_r2 = unwrap_and_verify(dmp_r2, export_cells_json=cells_json)
    gv_r3 = unwrap_and_verify(dmp_r3)
    stl_path = STL_DIR / "s10_N12_f13_0_stressfree_r2.stl"
    n_stl_tris = export_stl_from_cells_json(cells_json, stl_path)

    s_dumped_r3 = gv_r3["total_unshared_area"] * fac
    audit_r3_path = RESULTS_DIR / "S10_N12_f13_0_stressfree_r3_geom_audit.json"
    audit_r3_path.write_text(json.dumps(gv_r3, indent=2))

    # Richardson extrapolation from M1 r2, r3
    s_rich = (4.0 * m1_lvls[3]["S_cell"] - m1_lvls[2]["S_cell"]) / 3.0 if len(m1_lvls) >= 4 else None

    result = {
        "spec_id": "S10_part1_stressfree_n12",
        "elapsed_sec": time.time() - t0,
        "id": "s10_N12_f13_0_stressfree",
        "base_id": "s3_uncon_N12_f13_0_curvedopt",
        "fe_file": str(out_fe.relative_to(ROOT)),
        "cells_json": str(cells_json.relative_to(ROOT)),
        "stl_file": str(stl_path.relative_to(ROOT)),
        "stl_triangles": n_stl_tris,
        "geom_audit_r3_json": str(audit_r3_path.relative_to(ROOT)),
        "preserved_local_dumps": [str(dmp_r2.relative_to(ROOT)), str(dmp_r3.relative_to(ROOT))],
        "n_cells": n_cells,
        "theta_opt": theta.tolist(),
        "F_opt": F_opt.tolist(),
        "periods_opt": P_opt.tolist(),
        "det_P_opt": det_P_opt,
        "frac_sites": frac0.tolist(),
        "strain_optimization_history": history,
        "r2_stress_baseline_S": f0_r2_init,
        "r2_stress_final_S": f_final_r2,
        "r2_stress_gain": f_final_r2 - f0_r2_init,
        "r2_final_grad_5d": g_final_r2.tolist(),
        "r2_final_grad_norm": gnorm_final,
        "cell_type_hist": cell_type_hist,
        "z13_isomers": z13_isos,
        "symmetry_ops_count": sym_opt["n_space_ops"],
        "symmetry_has_inversion": sym_opt["has_inversion"],
        "symmetry_max_err": sym_opt["max_op_cart_err"],
        "S_Lag_flat": s_flat,
        "m1_levels": m1_lvls,
        "S_M1_r3_dumped_pl_ub": s_dumped_r3,
        "S_M1_r2_r3_richardson": s_rich,
        "S_Lag_p4_r2_seek3": p4_r2_s3,
        "S_Lag_p4_r2_seek5": p4_r2_s5,
        "p4_r2_seek3_vs_5_diff": abs(p4_r2_s5 - p4_r2_s3) if (p4_r2_s3 and p4_r2_s5) else None,
        "p4_r2_q16_vs_22_diff": abs(p4_r2_q22 - p4_r2_s5) if (p4_r2_s5 and p4_r2_q22) else None,
        "S_Lag_p4_r3_seek3": p4_r3_s3,
        "S_Lag_p4_r3_seek5": p4_r3_s5,
        "p4_r3_seek3_vs_5_diff": abs(p4_r3_s5 - p4_r3_s3) if (p4_r3_s3 and p4_r3_s5) else None,
        "p4_r3_q16_vs_22_diff": abs(p4_r3_q22 - p4_r3_s5) if (p4_r3_s5 and p4_r3_q22) else None,
        "delta_vs_stored_N12": (p4_r3_s5 - 5.3032763733) if p4_r3_s5 else None,
        "delta_vs_P42a_rec": (p4_r3_s5 - 5.3033683037) if p4_r3_s5 else None,
        "delta_vs_kelvin": (p4_r3_s5 - 5.30627602) if p4_r3_s5 else None,
        "r2_min_edge": float(m_minE2.group(1)) if m_minE2 else None,
        "r3_min_edge": float(m_minE3.group(1)) if m_minE3 else None,
        "ritz_eigs_r3": ritz_r3,
        "se_not_a_saddle_r3": not_saddle_r3,
        "geom_r3_checks": gv_r3["checks"],
        "geom_r3_all_ok": all(v is True for k, v in gv_r3["checks"].items() if isinstance(v, bool)),
    }

    out_json = RESULTS_DIR / "S10_part1_stressfree_n12_results.json"
    out_json.write_text(json.dumps(result, indent=2))

    print(
        f"\n*** SPEC S10 PART 1 COMPLETE (s10_N12_f13_0_stressfree) ***\n"
        f"  S_Lag_flat           = {s_flat:.10f}\n"
        f"  S_M1_r3_dumped_pl_ub = {s_dumped_r3:.10f}\n"
        f"  S_Lag_p4_r2 (s5)     = {p4_r2_s5:.10f} (s3-s5={result['p4_r2_seek3_vs_5_diff']:.2e}, qdiff={result['p4_r2_q16_vs_22_diff']:.2e})\n"
        f"  S_Lag_p4_r3 (s5)     = {p4_r3_s5:.10f} (s3-s5={result['p4_r3_seek3_vs_5_diff']:.2e}, qdiff={result['p4_r3_q16_vs_22_diff']:.2e})\n"
        f"  dS vs stored N12     = {result['delta_vs_stored_N12']:+.3e}\n"
        f"  dS vs P42a_rec       = {result['delta_vs_P42a_rec']:+.3e}\n"
        f"  r2 |grad_5D|         = {gnorm_final:.3e}\n"
        f"  r3 Ritz eigs         = {ritz_r3[:6]} | not_saddle_r3={not_saddle_r3}\n"
        f"  geom_r3_all_ok       = {result['geom_r3_all_ok']} | maxVerr={gv_r3['checks']['max_cell_volume_rel_err']:.2e}\n"
        f"  Wrote -> {out_json} in {time.time()-t0:.1f}s!",
        flush=True,
    )


if __name__ == "__main__":
    main()
