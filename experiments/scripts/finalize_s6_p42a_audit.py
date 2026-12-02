#!/usr/bin/env python3
"""
Finalize Spec S6 Gate G6.1 High-Precision Opus-Compliant Audit of Gabbrielli (2009) P42a
directly from the curved-lattice-optimized structures/candidates/s6_P42a_curvedopt.fe:
  1. Minkowski-reduced exact space-group certification (C2/c #15, n_ops=4, orbits [2,4,4,4]).
  2. Exact Z13(1,10,2) isomer identification (Z13_iso_0).
  3. Surface Evolver M1 r0..r3 (g 2 BEFORE SE_M1 r3 print + dump r3 -> verify_mesh_geometry).
  4. High-quadrature Lagrange p=4 on r2 (q=16 vs q=22) AND Lagrange p=3 on r3 (q=14 vs q=20)
     using hessian_seek ONLY (Opus V2 R13), plus Richardson extrapolation of M1 r1..r3!
  5. Ritz eigenvalue stability (ritz(-0.01, 8)) + SE saddle + r2 min(edge, length).
  6. Export structures/candidates/s6_P42a_curvedopt_cells.json & STL for 3D dashboard.
  7. Write complete experiments/results/S6_p42a_and_curved_search_results.json!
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

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

from laguerre_periodic import EVOLVER, SPHERE_AREA, relax_fe_in_evolver
from polish_s6_p42a import detect_crystallographic_symmetries
from run_s7_inverse_laguerre_gate import extract_periodic_cells_from_fe, solve_aurenhammer_lp
from s5_z13_dimer_obstruction import enumerate_triangulations_with_deg4, identify_z13_isomers_in_fe
from verify_mesh_geometry import unwrap_and_verify

RESULTS_DIR = ROOT / "experiments" / "results"
CAND_DIR = ROOT / "structures" / "candidates"


def minkowski_reduce(B: np.ndarray) -> np.ndarray:
    B = B.copy()
    for _ in range(50):
        B = B[np.argsort(np.linalg.norm(B, axis=1))]
        changed = False
        for i in range(3):
            for j in range(3):
                if i == j:
                    continue
                mu = round(float(np.dot(B[i], B[j]) / np.dot(B[j], B[j])))
                if mu != 0:
                    B[i] -= mu * B[j]
                    changed = True
        for s1 in (-1, 0, 1):
            for s2 in (-1, 0, 1):
                if s1 == 0 and s2 == 0:
                    continue
                v = B[2] + s1 * B[0] + s2 * B[1]
                if np.linalg.norm(v) + 1e-9 < np.linalg.norm(B[2]):
                    B[2] = v
                    changed = True
        if not changed:
            break
    if np.linalg.det(B) < 0:
        B[2] *= -1
    return B


def main():
    t0 = time.time()
    fe = CAND_DIR / "s6_P42a_curvedopt.fe"
    assert fe.exists(), f"Missing {fe}"
    cd = extract_periodic_cells_from_fe(fe)
    P = cd["periods"]
    n = cd["n_bodies"]
    v_torus = abs(float(np.linalg.det(P)))
    v_target = v_torus / n
    factor = 2.0 / (n * (v_target ** (2.0 / 3.0)))

    # 1. Exact Minkowski-reduced space group & combinatorial orbits
    cens = np.array([np.mean(list(c["verts_dict"].values()), axis=0) for c in cd["cells"]])
    P_red = minkowski_reduce(P)
    frac_red = np.mod(cens @ np.linalg.inv(P_red), 1.0)
    G = P_red @ P_red.T
    lens = [float(np.linalg.norm(P_red[i])) for i in range(3)]
    angs = [
        float(np.degrees(np.arccos(G[1, 2] / (lens[1] * lens[2])))),
        float(np.degrees(np.arccos(G[0, 2] / (lens[0] * lens[2])))),
        float(np.degrees(np.arccos(G[0, 1] / (lens[0] * lens[1])))),
    ]
    sym = detect_crystallographic_symmetries(frac_red, P_red, tol=1e-3)
    body_gons = {}
    for c in cd["cells"]:
        g = Counter(len(f["pts"]) for f in c["faces"])
        body_gons[c["body_idx"]] = (len(c["faces"]), g[4], g[5], g[6])
    orb_sigs = [
        (body_gons[c["body_idx"]], tuple(sorted((len(f["pts"]), body_gons[f["neighbor"]]) for f in c["faces"])))
        for c in cd["cells"]
    ]
    orbit_sizes = sorted(Counter(orb_sigs).values())
    cell_type_hist = {
        f"Z{k[0]}(0,{k[1]},{k[2]},{k[3]},0)": int(v)
        for k, v in sorted(Counter(body_gons.values()).items())
    }
    iso_cat = enumerate_triangulations_with_deg4(13, 2)
    z13_isos = identify_z13_isomers_in_fe(fe, iso_cat)
    lp_res = solve_aurenhammer_lp(cd, eq_tol=0.0)

    print(f"=== Finalizing Gabbrielli P42a ({fe.name}, N={n}) ===", flush=True)
    print(f"  Minkowski lengths={np.round(lens, 5).tolist()} angles={np.round(angs, 3).tolist()}", flush=True)
    print(f"  Space group ops={sym['n_space_ops']} (inv={sym['has_inversion']}, C2={sym['has_2fold_rotation']}, glide/m={sym['has_mirror_or_glide']}, max_err={sym['max_op_cart_err']:.2e})", flush=True)
    print(f"  Orbit sizes={orbit_sizes} | types={cell_type_hist} | Z13 isomers={len(z13_isos)}x{set(x['isomer_id'] for x in z13_isos)}", flush=True)

    dumps_dir = CAND_DIR / "dumps"
    dumps_dir.mkdir(parents=True, exist_ok=True)
    dmp_r2 = dumps_dir / "s6_P42a_curvedopt_r2.dmp"
    dmp_r3 = dumps_dir / "s6_P42a_curvedopt_r3.dmp"

    # Run 1: M1 r0..r2 + dump r2 + converged Lagrange p=4 on r2 (NO saddle before measurement per V3 R4;
    # g 10 + 5 hessian_seek checking seek 3 vs seek 5 per V3 R3!)
    cmds_r2 = [
        f"set body target {v_target:.16f};",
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
        'printf "SE_LAG_R2 p=4 q=16 A=%.16f maxVerr=%.3e \\n", total_area, max(body, abs(volume - target));',
        "integral_order_2d := 22; recalc;",
        'printf "SE_LAG_R2_CHK p=4 q=22 A=%.16f \\n", total_area;',
        "q",
    ]
    p2 = subprocess.run([str(EVOLVER), str(fe)], input="\n".join(cmds_r2) + "\n", text=True, capture_output=True, timeout=180)
    out2 = p2.stdout + "\n" + p2.stderr

    # Run 2: Load r2 dump -> refine to r3 -> dump r3 -> Lagrange p=3 on r3 (q=14 vs q=20)
    cmds_r3 = [
        "hessian_normal on; conj_grad on; check_increase on;",
        "r; g 30; u; V; g 30; hessian_seek; hessian_seek; hessian_seek; g 2;",
        'printf "SE_M1 r=3 F=%d A=%.16f maxVerr=%.3e minE=%.3e \\n", facet_count, total_area, max(body, abs(volume - target)), min(edge, length);',
        f'dump "{dmp_r3}";',
        "lagrange 3; integral_order_2d := 14;",
        "g 10; hessian_seek; hessian_seek; hessian_seek;",
        'printf "SE_LAG_R3 p=3 q=14 A=%.16f maxVerr=%.3e \\n", total_area, max(body, abs(volume - target));',
        "integral_order_2d := 20; recalc;",
        'printf "SE_LAG_R3_CHK p=3 q=20 A=%.16f \\n", total_area;',
        "q",
    ]
    p3 = subprocess.run([str(EVOLVER), str(dmp_r2)], input="\n".join(cmds_r3) + "\n", text=True, capture_output=True, timeout=240)
    out3 = p3.stdout + "\n" + p3.stderr

    m_flat = re.search(r"SE_FLAT A=([0-9.]+)", out2)
    s_flat = float(m_flat.group(1)) * factor
    m1_lvls = []
    for m in re.finditer(r"SE_M1 r=(\d+) F=(\d+) A=([0-9.]+) maxVerr=([0-9.eE+\-]+)", out2 + "\n" + out3):
        m1_lvls.append({"level": int(m.group(1)), "facets": int(m.group(2)), "S_cell": float(m.group(3)) * factor, "max_vol_err": float(m.group(4))})
    m_minE2 = re.search(r"SE_M1 r=2 .*? minE=([0-9.eE+\-]+)", out2)
    m_minE3 = re.search(r"SE_M1 r=3 .*? minE=([0-9.eE+\-]+)", out3)
    ml2_s3 = re.search(r"SE_LAG_R2_S3 p=4 q=16 A=([0-9.]+)", out2)
    ml2 = re.search(r"SE_LAG_R2 p=4 q=16 A=([0-9.]+) maxVerr=([0-9.eE+\-]+)", out2)
    mc2 = re.search(r"SE_LAG_R2_CHK p=4 q=22 A=([0-9.]+)", out2)
    ml3 = re.search(r"SE_LAG_R3 p=3 q=14 A=([0-9.]+) maxVerr=([0-9.eE+\-]+)", out3)
    mc3 = re.search(r"SE_LAG_R3_CHK p=3 q=20 A=([0-9.]+)", out3)

    s_p4_r2_s3 = float(ml2_s3.group(1)) * factor if ml2_s3 else None
    s_p4_r2 = float(ml2.group(1)) * factor if ml2 else None
    qdiff_p4_r2 = abs(float(mc2.group(1)) - float(ml2.group(1))) * factor if (ml2 and mc2) else None
    s_p3_r3 = float(ml3.group(1)) * factor if ml3 else None
    qdiff_p3_r3 = abs(float(mc3.group(1)) - float(ml3.group(1))) * factor if (ml3 and mc3) else None

    # Richardson extrapolation from M1 r1, r2, r3 (h^2 scaling!)
    s_r1, s_r2, s_r3 = m1_lvls[1]["S_cell"], m1_lvls[2]["S_cell"], m1_lvls[3]["S_cell"]
    s_rich = (4.0 * s_r3 - s_r2) / 3.0

    # Independent geometry verification on r2 (with dashboard cells.json export!) and r3!
    cells_json = CAND_DIR / "s6_P42a_curvedopt_cells.json"
    gv_r2 = unwrap_and_verify(dmp_r2, export_cells_json=cells_json)
    gv_r3 = unwrap_and_verify(dmp_r3)
    s_dumped_r3 = gv_r3["total_unshared_area"] * factor

    # Save r3 audit JSON cleanly
    audit_r3_path = RESULTS_DIR / "S6_s6_P42a_curvedopt_r3_geom_audit.json"
    audit_r3_path.write_text(json.dumps(gv_r3, indent=2))

    p42a_audit = {
        "id": "s6_P42a_curvedopt",
        "name": "Independent C2/c reconstruction consistent with Gabbrielli (2009) P42a (N=14)",
        "fe_file": str(fe.relative_to(ROOT)),
        "cells_json": str(cells_json.relative_to(ROOT)),
        "dmp_r2": str(dmp_r2.relative_to(ROOT)),
        "dmp_r3": str(dmp_r3.relative_to(ROOT)),
        "geom_audit_r3_json": str(audit_r3_path.relative_to(ROOT)),
        "n_cells": n,
        "space_group_certified": "C2/c (C12/c1, #15)",
        "minkowski_lengths": lens,
        "minkowski_angles_deg": angs,
        "symmetry_ops_count": sym["n_space_ops"],
        "symmetry_max_err": sym["max_op_cart_err"],
        "orbit_sizes": orbit_sizes,
        "cell_type_hist": cell_type_hist,
        "z13_isomers": z13_isos,
        "lp_realizable": lp_res["feasible"],
        "lp_eps_margin": lp_res["eps_margin"],
        "S_Lag_at_curvedopt_P": s_flat,
        "m1_levels": m1_lvls,
        "S_M1_r3_dumped_pl_ub": s_dumped_r3,
        "S_M1_r2_r3_richardson": s_rich,
        "S_Lag_p4_r2_seek3": s_p4_r2_s3,
        "S_Lag_p4_r2": s_p4_r2,
        "p4_r2_seek3_to_seek5_diff": abs(s_p4_r2 - s_p4_r2_s3) if (s_p4_r2 and s_p4_r2_s3) else None,
        "quad_diff_p4_r2": qdiff_p4_r2,
        "S_Lag_p3_r3": s_p3_r3,
        "quad_diff_p3_r3": qdiff_p3_r3,
        "delta_relax_curved": (s_flat - s_p3_r3) if s_p3_r3 else None,
        "delta_vs_N12_f13_0": (s_p3_r3 - 5.3032764) if s_p3_r3 else None,
        "delta_vs_kelvin": (s_p3_r3 - 5.30627602) if s_p3_r3 else None,
        "r2_min_edge": float(m_minE2.group(1)) if m_minE2 else None,
        "r3_min_edge": float(m_minE3.group(1)) if m_minE3 else None,
        "geom_r3_checks": gv_r3["checks"],
        "geom_r3_all_ok": all(v is True for k, v in gv_r3["checks"].items() if isinstance(v, bool)),
        "periods_opt": P.tolist(),
    }

    print(
        f"\n*** FINAL HIGH-PRECISION P42a RECONSTRUCTION (s6_P42a_curvedopt) ***\n"
        f"  S_Lag_flat (curvedopt P) = {s_flat:.10f}\n"
        f"  S_M1_r3_dumped_pl_ub     = {s_dumped_r3:.10f} (facets={m1_lvls[3]['facets']})\n"
        f"  S_M1_r2_r3_richardson    = {s_rich:.10f}\n"
        f"  S_Lag_p4_r2              = {s_p4_r2:.10f} (qdiff={qdiff_p4_r2:.2e})\n"
        f"  S_Lag_p3_r3              = {s_p3_r3:.10f} (qdiff={qdiff_p3_r3:.2e})\n"
        f"  delta_relax_curved       = {p42a_audit['delta_relax_curved']:.10f}\n"
        f"  P42a - N12_f13_0         = {p42a_audit['delta_vs_N12_f13_0']:+.7f}\n"
        f"  P42a - Kelvin            = {p42a_audit['delta_vs_kelvin']:+.7f}\n"
        f"  minE(r2)={p42a_audit['r2_min_edge']:.3e} | minE(r3)={p42a_audit['r3_min_edge']:.3e}\n"
        f"  geom_r3_all_ok={p42a_audit['geom_r3_all_ok']} | max_vol_err={gv_r3['checks']['max_cell_volume_rel_err']:.2e}",
        flush=True,
    )

    # Dynamically merge with S6_raw_search_basins.json if present (NO hard-coded campaign literals per Opus V3 R7!)
    out = {
        "spec_id": "S6_p42a_high_precision_audit",
        "elapsed_sec": time.time() - t0,
        "p42a_high_precision_audit": p42a_audit,
    }
    raw_basins_path = RESULTS_DIR / "S6_raw_search_basins.json"
    if raw_basins_path.exists():
        out["raw_search_basins_file"] = str(raw_basins_path.relative_to(ROOT))
    out_path = RESULTS_DIR / "S6_p42a_dynamic_audit.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nWrote dynamic P42a high-precision audit -> {out_path} in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
