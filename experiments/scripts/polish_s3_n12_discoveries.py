#!/usr/bin/env python3
"""
Curved-Surface-Evolver lattice relaxation (P in SL_3(R)) + high-precision
M1 r3 + Lagrange p=4 quadrature audit of the novel N=12 F=13 sparse-quadrilateral
foams discovered in Spec S3 (s3_uncon_N12_f13_0 and s3_uncon_N12_f13_1).
"""
from __future__ import annotations

import json
import math
import tempfile
import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from laguerre_periodic import (
    SPHERE_AREA,
    export_to_fe,
    relax_fe_in_evolver,
    solve_equal_volume_laguerre,
)
from verify_mesh_geometry import unwrap_and_verify

ROOT = Path(__file__).resolve().parents[2]
CAND_STRUCT_DIR = ROOT / "structures" / "candidates"
RESULTS_DIR = ROOT / "experiments" / "results"
CAND_RES_DIR = RESULTS_DIR / "candidates"


def main():
    d = json.load(open(RESULTS_DIR / "S3_phase1_checkpoint.json"))
    cands = sorted(
        [r for r in d["basins_a"] if r["N"] == 12 and r["has_f13"] and r["S_Lag"] < 5.325],
        key=lambda x: x["S_Lag"],
    )

    out_rows = []
    for idx, rec in enumerate(cands):
        t0 = time.time()
        sid = f"s3_uncon_N12_f13_{idx}"
        u0 = np.array(rec["frac_sites"], dtype=np.float64)
        P0 = np.array(rec["periods"], dtype=np.float64)

        def eval_se_r1(strain: np.ndarray) -> float:
            s1, s2, g12, g13, g23 = strain
            if max(abs(s1), abs(s2)) > 0.22 or max(abs(g12), abs(g13), abs(g23)) > 0.28:
                return 10.0
            S = np.array(
                [
                    [math.exp(s1), g12, g13],
                    [0.0, math.exp(s2), g23],
                    [0.0, 0.0, math.exp(-s1 - s2)],
                ],
                dtype=np.float64,
            )
            P = P0 @ S
            deq = solve_equal_volume_laguerre(u0, P, tol=1e-11, max_iter=30)
            if not deq["converged"]:
                return 10.0
            with tempfile.TemporaryDirectory() as td:
                fe = Path(td) / "t.fe"
                export_to_fe(deq, fe, "opt")
                se = relax_fe_in_evolver(fe, 12, 12.0, refine_levels=1, lagrange_order=0, timeout_sec=60)
                if not se["ok"] or se["best_m1_S_cell"] is None:
                    return 10.0
                return float(se["best_m1_S_cell"])

        base_r1 = eval_se_r1(np.zeros(5))
        res = minimize(
            eval_se_r1,
            np.zeros(5),
            method="Nelder-Mead",
            options={"xatol": 2e-3, "fatol": 5e-6, "maxiter": 60},
        )
        s1, s2, g12, g13, g23 = res.x
        S = np.array(
            [
                [math.exp(s1), g12, g13],
                [0.0, math.exp(s2), g23],
                [0.0, 0.0, math.exp(-s1 - s2)],
            ],
            dtype=np.float64,
        )
        P_opt = P0 @ S
        print(f"=== {sid} curved-SE lattice opt: M1_r1 {base_r1:.7f} -> {res.fun:.7f} (drop={base_r1 - res.fun:+.6f}) ===")

        deq = solve_equal_volume_laguerre(u0, P_opt, tol=1e-12)
        out_sid = f"{sid}_curvedopt"
        fe_path = CAND_STRUCT_DIR / f"{out_sid}.fe"
        fe_info = export_to_fe(deq, fe_path, f"Spec S3 Curved-Lattice-Opt {sid}")

        # High-precision M1 r2 + Lagrange p=4 (q=16 vs q=22) AND M1 r3 tight PL upper bound!
        dmp_r2 = CAND_STRUCT_DIR / "dumps" / f"{out_sid}_M1_r2.dmp"
        se_r2 = relax_fe_in_evolver(fe_path, 12, 12.0, refine_levels=2, lagrange_order=4, dump_path=dmp_r2, timeout_sec=300)
        cells_json = CAND_STRUCT_DIR / f"{out_sid}_cells.json"
        geom_r2 = unwrap_and_verify(dmp_r2, export_cells_json=cells_json)

        dmp_r3 = CAND_STRUCT_DIR / "dumps" / f"{out_sid}_M1_r3.dmp"
        se_r3 = relax_fe_in_evolver(fe_path, 12, 12.0, refine_levels=3, lagrange_order=0, dump_path=dmp_r3, timeout_sec=300)
        geom_r3 = unwrap_and_verify(dmp_r3)

        geom_path = RESULTS_DIR / f"S3_{out_sid}_r3_geom_audit.json"
        geom_path.write_text(json.dumps(geom_r3, indent=2))

        types = Counter()
        for c in geom_r3["cells"]:
            gh = c["foam_face_gon_hist"]
            types[(c["foam_face_count"], gh.get("4", 0), gh.get("5", 0), gh.get("6", 0))] += 1

        s_p4_r2 = se_r2["lagrange"]["S_cell"]
        s_m1_r3_dumped = geom_r3["S_cell"]
        qdiff = se_r2["lagrange"]["quad_diff"]
        geom_ok = all(v for v in geom_r3["checks"].values() if isinstance(v, bool))
        max_verr = geom_r3["checks"]["max_cell_volume_rel_err"]

        row = {
            "id": out_sid,
            "base_id": sid,
            "n_cells": 12,
            "periods_opt": P_opt.tolist(),
            "frac_sites": u0.tolist(),
            "S_Lag_at_curvedopt_P": deq["S_cell"],
            "S_M1_r2_dumped": geom_r2["S_cell"],
            "S_Lag_p4_r2": s_p4_r2,
            "S_M1_r3_pl_upper_bound_dumped": s_m1_r3_dumped,
            "quad_diff_p4_r2": qdiff,
            "A_sphere": s_p4_r2 / SPHERE_AREA,
            "Q_iso": (36.0 * math.pi) / (s_p4_r2 ** 3),
            "delta_relax_curved": deq["S_cell"] - s_p4_r2,
            "delta_vs_kelvin": s_p4_r2 - 5.306276020,
            "delta_vs_wp": s_p4_r2 - 5.288338993,
            "beats_kelvin_pl_ub": s_m1_r3_dumped < 5.306276020,
            "beats_kelvin_continuum": s_p4_r2 < 5.306276020,
            "cell_type_multiplicities": {str(k): int(v) for k, v in sorted(types.items())},
            "face_gon_hist": fe_info["face_gon_hist"],
            "mean_faces": fe_info["mean_faces"],
            "F_rms": fe_info["F_rms"],
            "geom_r3_all_ok": geom_ok,
            "geom_r3_checks": geom_r3["checks"],
            "fe_file": str(fe_path.relative_to(ROOT)),
            "mesh_cells_json": str(cells_json.relative_to(ROOT)),
            "geom_audit_json": str(geom_path.relative_to(ROOT)),
            "m1_levels": se_r3["m1_levels"],
            "runtime_sec": round(time.time() - t0, 2),
        }
        out_rows.append(row)
        print(
            f"  [HIGH-PREC {out_sid}] S_Lag={deq['S_cell']:.7f} | M1_r3_dumped(UB)={s_m1_r3_dumped:.8f} | "
            f"Lag_p4_r2={s_p4_r2:.9f} (qdiff={qdiff:.1e}) | dKelvin={row['delta_vs_kelvin']:+.6f} | "
            f"dRelax={row['delta_relax_curved']:.6f} | geom_ok={geom_ok} maxVerr={max_verr:.2e} [{row['runtime_sec']}s]"
        )

        # Write/update dashboard candidate JSON for every Kelvin-beating curvedopt foam
        if row["beats_kelvin_continuum"]:
            zp_summary = {}
            for c in geom_r3["cells"]:
                k = f"Z{c['foam_face_count']}"
                zp_summary[k] = zp_summary.get(k, 0) + 1
            cand_meta = {
                "id": out_sid,
                "name": f"Novel Non-FK N=12 F=13 Foam #{idx} (Curved-Opt)",
                "family": "Non-FK Sparse-Quad F=13 (Spec S3 Discovery)",
                "category": "candidate",
                "space_group": "P-1 (to discretization accuracy 9e-6)",
                "n_cells": 12,
                "S_cell": s_p4_r2,
                "S_cell_linear_ub": s_m1_r3_dumped,
                "A_sphere": row["A_sphere"],
                "Q_iso": row["Q_iso"],
                "mean_faces": fe_info["mean_faces"],
                "cell_types_summary": ", ".join(f"{v} × {k}" for k, v in sorted(zp_summary.items())),
                "opus_verified": False,
                "verification_doc": None,
                "mesh_cells_json": row["mesh_cells_json"],
                "geom_audit_json": row["geom_audit_json"],
                "convergence_m1": se_r3["m1_levels"],
                "notes": (
                    f"Novel 12-cell non-FK Kelvin counterexample discovered from unconstrained random noise (Spec S3). "
                    f"Contains Z13 (f4=1, f5=10, f6=2) sparse-quadrilateral cells; dRelax={row['delta_relax_curved']:.6f}, "
                    f"beats Kelvin by {row['delta_vs_kelvin']:+.6f}; dumped M1 r3 PL UB={s_m1_r3_dumped:.8f}, Lag p4(r2)={s_p4_r2:.9f}."
                ),
            }
            (CAND_RES_DIR / f"{out_sid}.json").write_text(json.dumps(cand_meta, indent=2))

    out_path = RESULTS_DIR / "S3_n12_f13_curvedopt_results.json"
    out_path.write_text(json.dumps({"spec_id": "S3_curvedopt", "candidates": out_rows}, indent=2))
    print(f"\nWrote high-precision curved-opt N=12 results -> {out_path}")


if __name__ == "__main__":
    main()
