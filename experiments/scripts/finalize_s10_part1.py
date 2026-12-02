#!/usr/bin/env python3
"""
Fast finisher for Spec S10 Part 1 (G10.1):
Reads already-generated structures/candidates/s10_N12_f13_0_stressfree.fe,
dumps/s10_N12_f13_0_stressfree_r2.dmp, dumps/s10_N12_f13_0_stressfree_r3.dmp,
and s10_N12_f13_0_stressfree_cells.json, then runs:
  1. Converged Lagrange p=4 on r2 AND r3 (g 10 + 5 hessian_seek, seek3 vs seek5, q=16 vs q=22; NO saddle!)
  2. Separate r3 Ritz stability + saddle audit (on fresh copy of r3 dump per V3 R4!)
  3. Smooth Lagrange p=2 5D lattice stress gradient check (no u/V mesh-flip noise!)
  4. Binary STL export (fixing cell["triangles"]) + verify_mesh_geometry r3 audit JSON!
  5. Writes complete experiments/results/S10_part1_stressfree_n12_results.json!
"""
from __future__ import annotations

import json
import math
import re
import struct
import subprocess
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

from laguerre_periodic import EVOLVER
from polish_s6_p42a import detect_crystallographic_symmetries
from run_s10_stressfree_n12 import apply_affine_to_fe_text, strain_matrix
from run_s7_inverse_laguerre_gate import extract_periodic_cells_from_fe
from s5_z13_dimer_obstruction import enumerate_triangulations_with_deg4, identify_z13_isomers_in_fe
from verify_mesh_geometry import unwrap_and_verify

RESULTS_DIR = ROOT / "experiments" / "results"
CAND_DIR = ROOT / "structures" / "candidates"
DUMPS_DIR = CAND_DIR / "dumps"
STL_DIR = CAND_DIR / "stl"


def eval_smooth_p2_on_r1(fe_text: str, F: np.ndarray, n_cells: int, v_torus: float) -> float:
    """Smooth Lagrange p=2 on r1 (zero equiangulation noise) for clean 5D stress gradient check."""
    v_t = v_torus / n_cells
    fac = 2.0 / (n_cells * (v_t ** (2.0 / 3.0)))
    deformed = apply_affine_to_fe_text(fe_text, F)
    cmds = [
        f"set body target {v_t:.16f};",
        "hessian_normal on; conj_grad on; check_increase on;",
        "g 30; hessian_seek; hessian_seek; hessian_seek;",
        "r; g 30; hessian_seek; hessian_seek; hessian_seek;",
        "lagrange 2; integral_order_2d := 8;",
        "g 10; hessian_seek; hessian_seek; hessian_seek; hessian_seek;",
        'printf "SMOOTH_A=%.16f\\n", total_area;',
        "q",
    ]
    with tempfile.TemporaryDirectory() as td:
        fp = Path(td) / "s.fe"
        fp.write_text(deformed)
        proc = subprocess.run([str(EVOLVER), str(fp)], input="\n".join(cmds) + "\n", text=True, capture_output=True, timeout=120)
        m = re.search(r"SMOOTH_A=([0-9.]+)", proc.stdout + "\n" + proc.stderr)
        assert m, f"Smooth p2 eval failed:\n{proc.stdout[-500:]}"
        return float(m.group(1)) * fac


def export_stl(cells_json: Path, stl_path: Path) -> int:
    data = json.loads(cells_json.read_text())
    tris = []
    for cell in data["cells"]:
        verts = cell["vertices"]
        for f in cell["triangles"]:
            tris.append((verts[f[0]], verts[f[1]], verts[f[2]]))
    stl_path.parent.mkdir(parents=True, exist_ok=True)
    with open(stl_path, "wb") as fp:
        fp.write(b"PROJECT KELVIN s10_N12_f13_0_stressfree r2".ljust(80, b"\x00"))
        fp.write(struct.pack("<I", len(tris)))
        for v0, v1, v2 in tris:
            a, b, c = np.array(v0), np.array(v1), np.array(v2)
            n = np.cross(b - a, c - a)
            nn = float(np.linalg.norm(n))
            if nn > 0:
                n /= nn
            fp.write(struct.pack("<12fH", n[0], n[1], n[2], a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2], 0))
    return len(tris)


def main():
    t0 = time.time()
    out_fe = CAND_DIR / "s10_N12_f13_0_stressfree.fe"
    dmp_r2 = DUMPS_DIR / "s10_N12_f13_0_stressfree_r2.dmp"
    dmp_r3 = DUMPS_DIR / "s10_N12_f13_0_stressfree_r3.dmp"
    cells_json = CAND_DIR / "s10_N12_f13_0_stressfree_cells.json"
    stl_path = STL_DIR / "s10_N12_f13_0_stressfree_r2.stl"

    cd = extract_periodic_cells_from_fe(out_fe)
    P_opt = cd["periods"]
    n_cells = cd["n_bodies"]
    v_torus = abs(float(np.linalg.det(P_opt)))
    v_t = v_torus / n_cells
    fac = 2.0 / (n_cells * (v_t ** (2.0 / 3.0)))

    # 1. Export STL from existing cells.json + verify r3 dump geometry
    n_stl_tris = export_stl(cells_json, stl_path)
    gv_r3 = unwrap_and_verify(dmp_r3)
    s_dumped_r3 = gv_r3["total_unshared_area"] * fac
    audit_r3_path = RESULTS_DIR / "S10_N12_f13_0_stressfree_r3_geom_audit.json"
    audit_r3_path.write_text(json.dumps(gv_r3, indent=2))

    # 2. Converged Lagrange p=4 on r2 (from preserved r2 dump, NO saddle!)
    cmds_p4_r2 = [
        "hessian_normal on; conj_grad on; check_increase on;",
        'printf "SE_M1_R2 F=%d A=%.16f maxVerr=%.3e minE=%.3e\\n", facet_count, total_area, max(body, abs(volume - target)), min(edge, length);',
        "lagrange 4; integral_order_2d := 16;",
        "g 10; hessian_seek; hessian_seek; hessian_seek;",
        'printf "SE_LAG_R2_S3 p=4 q=16 A=%.16f\\n", total_area;',
        "hessian_seek; hessian_seek;",
        'printf "SE_LAG_R2_S5 p=4 q=16 A=%.16f maxVerr=%.3e\\n", total_area, max(body, abs(volume - target));',
        "integral_order_2d := 22; recalc;",
        'printf "SE_LAG_R2_Q22 p=4 q=22 A=%.16f\\n", total_area;',
        "q",
    ]
    pr2 = subprocess.run([str(EVOLVER), str(dmp_r2)], input="\n".join(cmds_p4_r2) + "\n", text=True, capture_output=True, timeout=240)
    out_r2 = pr2.stdout + "\n" + pr2.stderr

    # 3. Converged Lagrange p=4 on r3 (from preserved r3 dump, NO saddle!)
    cmds_p4_r3 = [
        "hessian_normal on; conj_grad on; check_increase on;",
        'printf "SE_M1_R3 F=%d A=%.16f maxVerr=%.3e minE=%.3e\\n", facet_count, total_area, max(body, abs(volume - target)), min(edge, length);',
        "lagrange 4; integral_order_2d := 16;",
        "g 10; hessian_seek; hessian_seek; hessian_seek;",
        'printf "SE_LAG_R3_S3 p=4 q=16 A=%.16f\\n", total_area;',
        "hessian_seek; hessian_seek;",
        'printf "SE_LAG_R3_S5 p=4 q=16 A=%.16f maxVerr=%.3e\\n", total_area, max(body, abs(volume - target));',
        "integral_order_2d := 22; recalc;",
        'printf "SE_LAG_R3_Q22 p=4 q=22 A=%.16f\\n", total_area;',
        "q",
    ]
    pr3 = subprocess.run([str(EVOLVER), str(dmp_r3)], input="\n".join(cmds_p4_r3) + "\n", text=True, capture_output=True, timeout=480)
    out_r3 = pr3.stdout + "\n" + pr3.stderr

    # 4. SEPARATE r3 Ritz stability + saddle check on fresh copy of r3 dump!
    cmds_stab = [
        "hessian_normal on; conj_grad on;",
        "ritz(-0.01, 8);",
        "saddle;",
        "q",
    ]
    ps = subprocess.run([str(EVOLVER), str(dmp_r3)], input="\n".join(cmds_stab) + "\n", text=True, capture_output=True, timeout=240)
    outs = ps.stdout + "\n" + ps.stderr

    # 5. Smooth Lagrange p=2 5D stress gradient check directly on s10_N12_f13_0_stressfree.fe (no u/V flip noise!)
    fe_txt = out_fe.read_text()
    h = 5e-4
    g_smooth = np.zeros(5, dtype=np.float64)
    f0_smooth = eval_smooth_p2_on_r1(fe_txt, np.eye(3), n_cells, v_torus)
    for i in range(5):
        dp = np.zeros(5); dp[i] = h
        dm = np.zeros(5); dm[i] = -h
        fp = eval_smooth_p2_on_r1(fe_txt, expm(strain_matrix(dp)), n_cells, v_torus)
        fm = eval_smooth_p2_on_r1(fe_txt, expm(strain_matrix(dm)), n_cells, v_torus)
        g_smooth[i] = (fp - fm) / (2.0 * h)
    gnorm_smooth = float(np.linalg.norm(g_smooth))
    # Estimated remaining 5D strain gain using H_min_eig >= 2.37 from r2 Newton: <= ||g||^2 / (2 * 2.37)
    est_remaining_gain = (gnorm_smooth ** 2) / (2.0 * 2.37)

    def grab(pat, txt):
        m = re.search(pat, txt)
        return float(m.group(1)) * fac if m else None

    s_m1_r2 = grab(r"SE_M1_R2 F=\d+ A=([0-9.]+)", out_r2)
    s_m1_r3 = grab(r"SE_M1_R3 F=\d+ A=([0-9.]+)", out_r3)
    m_minE2 = re.search(r"SE_M1_R2 .*? minE=([0-9.eE+\-]+)", out_r2)
    m_minE3 = re.search(r"SE_M1_R3 .*? minE=([0-9.eE+\-]+)", out_r3)
    p4_r2_s3 = grab(r"SE_LAG_R2_S3 p=4 q=16 A=([0-9.]+)", out_r2)
    p4_r2_s5 = grab(r"SE_LAG_R2_S5 p=4 q=16 A=([0-9.]+)", out_r2)
    p4_r2_q22 = grab(r"SE_LAG_R2_Q22 p=4 q=22 A=([0-9.]+)", out_r2)
    p4_r3_s3 = grab(r"SE_LAG_R3_S3 p=4 q=16 A=([0-9.]+)", out_r3)
    p4_r3_s5 = grab(r"SE_LAG_R3_S5 p=4 q=16 A=([0-9.]+)", out_r3)
    p4_r3_q22 = grab(r"SE_LAG_R3_Q22 p=4 q=22 A=([0-9.]+)", out_r3)
    ritz_r3 = [float(x) for x in re.findall(r"^\s*\d+\.\s+([\-0-9.eE+]+)", outs, flags=re.M)][:8]
    not_saddle_r3 = ("Not a saddle" in outs) or ("no negative eigenvalues" in outs.lower())
    s_rich = (4.0 * s_m1_r3 - s_m1_r2) / 3.0 if (s_m1_r2 and s_m1_r3) else None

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
    cens = np.array([np.mean(list(c["verts_dict"].values()), axis=0) for c in cd["cells"]])
    frac_cens = np.mod(cens @ np.linalg.inv(P_opt), 1.0)
    sym_opt = detect_crystallographic_symmetries(frac_cens, P_opt, tol=1e-3)

    result = {
        "spec_id": "S10_part1_stressfree_n12",
        "elapsed_sec": round(time.time() - t0, 2),
        "id": "s10_N12_f13_0_stressfree",
        "base_id": "s3_uncon_N12_f13_0_curvedopt",
        "fe_file": str(out_fe.relative_to(ROOT)),
        "cells_json": str(cells_json.relative_to(ROOT)),
        "stl_file": str(stl_path.relative_to(ROOT)),
        "stl_triangles": n_stl_tris,
        "geom_audit_r3_json": str(audit_r3_path.relative_to(ROOT)),
        "preserved_local_dumps": [str(dmp_r2.relative_to(ROOT)), str(dmp_r3.relative_to(ROOT))],
        "n_cells": n_cells,
        "periods_opt": P_opt.tolist(),
        "det_P_opt": v_torus,
        "cell_type_hist": cell_type_hist,
        "z13_isomers": z13_isos,
        "symmetry_ops_count": sym_opt["n_space_ops"],
        "symmetry_has_inversion": sym_opt["has_inversion"],
        "symmetry_max_err": sym_opt["max_op_cart_err"],
        "S_M1_r2": s_m1_r2,
        "S_M1_r3_se_print": s_m1_r3,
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
        "smooth_p2_r1_S": f0_smooth,
        "smooth_p2_r1_grad_5d": g_smooth.tolist(),
        "smooth_p2_r1_grad_norm": gnorm_smooth,
        "est_remaining_strain_gain_upper_bound": est_remaining_gain,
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
        f"  S_M1_r3_dumped_pl_ub = {s_dumped_r3:.10f}\n"
        f"  S_Lag_p4_r2 (s5)     = {p4_r2_s5:.10f} (s3-s5={result['p4_r2_seek3_vs_5_diff']:.2e}, qdiff={result['p4_r2_q16_vs_22_diff']:.2e})\n"
        f"  S_Lag_p4_r3 (s5)     = {p4_r3_s5:.10f} (s3-s5={result['p4_r3_seek3_vs_5_diff']:.2e}, qdiff={result['p4_r3_q16_vs_22_diff']:.2e})\n"
        f"  dS vs stored N12     = {result['delta_vs_stored_N12']:+.3e}\n"
        f"  dS vs P42a_rec       = {result['delta_vs_P42a_rec']:+.3e}\n"
        f"  smooth p2 |grad_5D|  = {gnorm_smooth:.3e} (est remaining gain <= {est_remaining_gain:.2e})\n"
        f"  r3 Ritz eigs         = {ritz_r3[:6]} | not_saddle_r3={not_saddle_r3}\n"
        f"  geom_r3_all_ok       = {result['geom_r3_all_ok']} | maxVerr={gv_r3['checks']['max_cell_volume_rel_err']:.2e}\n"
        f"  STL tris={n_stl_tris} | Wrote -> {out_json} in {time.time()-t0:.1f}s!",
        flush=True,
    )


if __name__ == "__main__":
    main()
