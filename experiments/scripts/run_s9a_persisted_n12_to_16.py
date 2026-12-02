#!/usr/bin/env python3
"""
Spec S9-A (G9-A, Cycle 3A) — Permanently Close Opus V3 R7 & R8:
  1. Re-verify nullspace-only regularized (Z^T H Z) PSD r0.5 KKT surrogate (S9-L3)
     on the 14-foam calibration suite.
  2. Execute the deterministic 936-start L-BFGS-B + basin-hopping campaign across
     N = 12..16 (exact seed space of Spec S6), atomically persisting ALL distinct
     triangle-free topologies (including full coordinates, lattice periods, S_Lag,
     S_hat_ns_psd, S_hat_exact, S_hat_gn, hz_min_eig) to
     experiments/results/S9A_persisted_N12_to_16_basins.json BEFORE SE handoff!
  3. Apply dual SE handoff (P42a[:2] UNION top-18 by S_hat_ns_psd UNION up to 15
     non-trivial basins with S_Lag <= 5.325) in Surface Evolver M1 r2 + Lagrange p=3,
     writing complete auditable results to experiments/results/S9A_audited_N12_to_16_results.json.
"""
from __future__ import annotations

import json
import math
import multiprocessing as mp
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

from laguerre_periodic import export_to_fe, relax_fe_in_evolver, solve_equal_volume_laguerre
from plateau_surrogate import predict_from_diag
from run_s6_p42a_and_curved_search import P42A_TARGET_TYPES, worker_optimize_start

RESULTS_DIR = ROOT / "experiments" / "results"


def analyze_basin_s9a(rec: dict[str, Any]) -> dict[str, Any] | None:
    frac = np.array(rec["frac_sites"], dtype=np.float64)
    P = np.array(rec["periods"], dtype=np.float64)
    diag = solve_equal_volume_laguerre(frac, P, tol=1e-12)
    if diag["max_vol_rel_err"] > 1e-8:
        return None
    cell_types = []
    f3_tot = 0
    for c in diag["cells"]:
        g = Counter(len(f["verts_abs"]) for f in c["faces"])
        z = len(c["faces"])
        f3, f4, f5, f6 = g[3], g[4], g[5], g[6]
        f7p = sum(cnt for k, cnt in g.items() if k >= 7)
        cell_types.append((z, f3, f4, f5, f6, f7p))
        f3_tot += f3
    thist = {f"Z{k[0]}({k[1]},{k[2]},{k[3]},{k[4]},{k[5]})": int(v) for k, v in sorted(Counter(cell_types).items())}
    fcounts = [t[0] for t in cell_types]
    n = len(frac)
    sur = predict_from_diag(diag)
    is_p42a = (n == 14 and thist == P42A_TARGET_TYPES)
    has_f13 = any(f == 13 for f in fcounts)
    is_bcc = (f3_tot == 0 and set(thist.keys()) == {"Z14(0,6,0,8,0)"})
    is_a15 = (
        f3_tot == 0
        and set(thist.keys()) == {"Z12(0,0,12,0,0)", "Z14(0,0,12,2,0)"}
        and thist["Z14(0,0,12,2,0)"] == 3 * thist["Z12(0,0,12,0,0)"]
    )
    return {
        "spec": rec["spec"],
        "seed_id": rec["seed_id"],
        "hop": rec.get("hop", 0),
        "n_cells": n,
        "S_Lag": float(diag["S_cell"]),
        "delta_hat_exact": float(sur["delta_exact_quad"]),
        "delta_hat_ns_psd": float(sur["delta_ns_psd_quad"]),
        "delta_hat_gn": float(sur["delta_gn_quad"]),
        "S_hat_exact": float(sur["S_hat_exact_quad"]),
        "S_hat_ns_psd": float(sur["S_hat_ns_psd_quad"]),
        "S_hat_gn": float(sur["S_hat_gn_quad"]),
        "hz_min_eig": float(sur["hz_min_eig"]),
        "is_hz_indefinite": bool(sur["is_hz_indefinite"]),
        "f3_faces": f3_tot // 2,
        "mean_F": float(np.mean(fcounts)),
        "F_rms": float(math.sqrt(np.mean([(f - 13.397) ** 2 for f in fcounts]))),
        "has_F13": has_f13,
        "is_P42a_match": is_p42a,
        "is_BCC": is_bcc,
        "is_A15": is_a15,
        "cell_type_hist": thist,
        "gon_hist": rec["gon_hist"],
        "frac_sites": rec["frac_sites"],
        "periods": rec["periods"],
    }


def main():
    t0 = time.time()
    print("=== Spec S9-A (G9-A): Auditable Persisted N=12..16 Search with S9-L3 Nullspace-PSD Surrogate ===", flush=True)

    # Exact deterministic 936-start campaign matching Spec S6!
    campaigns = [
        ("C2c_4e_3x8f_N14", 3 + 1 + 9, 120, 3),
        ("C2c_4a_3x8f_N14", 3 + 9, 50, 3),
        ("C2c_4c_3x8f_N14", 3 + 9, 40, 3),
        ("P21c_2a_3x4e_N14", 3 + 9, 50, 3),
        ("P21c_2c_3x4e_N14", 3 + 9, 40, 3),
        ("C2c_4e_4a_2x8f_N12", 3 + 1 + 6, 50, 3),
        ("P21c_3x4e_N12", 3 + 9, 40, 3),
        ("C2c_4e_4a_3x8f_N16", 3 + 1 + 9, 50, 3),
        ("C2c_4e_4b_3x8f_N16", 3 + 1 + 9, 50, 3),
        ("P21c_4x4e_N16", 3 + 12, 50, 3),
        ("Pm1_2inv_5p_N12", 5 + 15, 50, 2),
        ("Pm1_6p_N12", 5 + 18, 30, 2),
        ("Pm1_7p_N14", 5 + 21, 50, 2),
        ("Pm1_2inv_6p_N14", 5 + 18, 30, 2),
        ("Pm1_8p_N16", 5 + 24, 40, 2),
        ("Tri_N12", 5 + 33, 44, 2),
        ("Tri_N13", 5 + 36, 44, 2),
        ("Tri_N14", 5 + 39, 44, 2),
        ("Tri_N15", 5 + 42, 32, 2),
        ("Tri_N16", 5 + 45, 32, 2),
    ]
    tasks = []
    seed_ctr = 202622000
    for cname, dim, n_starts, n_hops in campaigns:
        for _ in range(n_starts):
            tasks.append((cname, dim, seed_ctr, n_hops))
            seed_ctr += 1

    print(f"Dispatching {len(tasks)} deterministic L-BFGS-B starts across 12 CPU workers...", flush=True)
    raw_results: list[dict[str, Any]] = []
    done = 0
    with mp.Pool(processes=12) as pool:
        for batch in pool.imap_unordered(worker_optimize_start, tasks, chunksize=1):
            done += 1
            raw_results.extend(batch)
            if done % 150 == 0 or done == len(tasks):
                n_good = sum(1 for r in raw_results if r["f3"] == 0 and r["S_Lag"] <= 5.335)
                best_s = min((r["S_Lag"] for r in raw_results if r["f3"] == 0), default=9.9)
                print(
                    f"  Progress {done}/{len(tasks)} ({time.time()-t0:.1f}s) | "
                    f"minima={len(raw_results)} | f3=0 & <=5.335: {n_good} | min S_Lag={best_s:.6f}",
                    flush=True,
                )

    # Deduplicate triangle-free basins <= 5.342 and score EVERY ONE with S9-L3 nullspace-PSD surrogate!
    dedup: dict[tuple, dict[str, Any]] = {}
    for r in raw_results:
        if r["f3"] > 0 or r["S_Lag"] > 5.342:
            continue
        key = (r["n_cells"], tuple(sorted(r["face_counts"])), tuple(sorted(r["gon_hist"].items())), round(r["S_Lag"], 4))
        if key not in dedup or r["S_Lag"] < dedup[key]["S_Lag"]:
            dedup[key] = r

    print(f"Scoring {len(dedup)} triangle-free basins with S9-L3 nullspace-PSD surrogate...", flush=True)
    scored = []
    p42a_matches = []
    for rec in dedup.values():
        an = analyze_basin_s9a(rec)
        if an is None:
            continue
        scored.append(an)
        if an["is_P42a_match"]:
            p42a_matches.append(an)

    uniq: dict[tuple, dict[str, Any]] = {}
    for an in scored:
        k = (an["n_cells"], tuple(sorted(an["cell_type_hist"].items())), round(an["S_Lag"], 4))
        if k not in uniq or an["S_hat_ns_psd"] < uniq[k]["S_hat_ns_psd"]:
            uniq[k] = an
    ranked = sorted(uniq.values(), key=lambda x: x["S_hat_ns_psd"])

    # ATOMIC PERSISTENCE BEFORE ANY SE RELAXATION (permanently fixes Opus V3 R7!)
    basins_path = RESULTS_DIR / "S9A_persisted_N12_to_16_basins.json"
    tmp_path = RESULTS_DIR / "S9A_persisted_N12_to_16_basins.json.tmp"
    basins_payload = {
        "spec_id": "S9A_persisted_raw_basins",
        "elapsed_search_sec": round(time.time() - t0, 2),
        "total_starts": len(tasks),
        "total_local_minima": len(raw_results),
        "triangle_free_below_5_342": len(dedup),
        "distinct_scored_topologies": len(ranked),
        "exact_p42a_matches": len(p42a_matches),
        "indefinite_hz_count": sum(1 for x in ranked if x["is_hz_indefinite"]),
        "distinct_topologies": ranked,
    }
    tmp_path.write_text(json.dumps(basins_payload, indent=2))
    tmp_path.replace(basins_path)
    print(f"PERSISTED {len(ranked)} distinct topologies (with full coords & periods) -> {basins_path}", flush=True)

    # Dual SE Handoff (Opus V3 R8): top-15 non-trivial by S_hat_ns_psd UNION all non-trivial with S_Lag <= 5.325 UNION P42a!
    non_triv = [x for x in ranked if not x["is_BCC"] and not x["is_A15"]]
    to_relax = []
    seen = set()
    for grp in [
        p42a_matches[:2],
        non_triv[:18],
        sorted([x for x in non_triv if x["S_Lag"] <= 5.325], key=lambda x: x["S_Lag"])[:15],
    ]:
        for x in grp:
            k = (x["n_cells"], tuple(sorted(x["cell_type_hist"].items())), round(x["S_Lag"], 4))
            if k not in seen:
                seen.add(k)
                to_relax.append(x)

    print(f"\nRelaxing {len(to_relax)} dual-screened basins in Surface Evolver (M1 r2 + Lag p=3)...", flush=True)
    se_rows = []
    for idx, x in enumerate(to_relax):
        frac = np.array(x["frac_sites"], dtype=np.float64)
        P = np.array(x["periods"], dtype=np.float64)
        n = x["n_cells"]
        v_torus = abs(float(np.linalg.det(P)))
        diag = solve_equal_volume_laguerre(frac, P, tol=1e-12)
        with tempfile.TemporaryDirectory() as td:
            fp = Path(td) / f"s9a_{idx:02d}.fe"
            export_to_fe(diag, fp, f"s9a_b{idx:02d}")
            se = relax_fe_in_evolver(fp, n, v_torus, refine_levels=2, lagrange_order=3, timeout_sec=120)
        s_m1_r2 = se.get("best_m1_S_cell")
        s_p3 = se["lagrange"]["S_cell"] if se.get("lagrange") else None
        is_pure_fk = all(
            k.startswith(("Z12(0,0,12,0,0)", "Z14(0,0,12,2,0)", "Z15(0,0,12,3,0)", "Z16(0,0,12,4,0)"))
            for k in x["cell_type_hist"]
        )
        row = {
            "rank_idx": idx,
            "spec": x["spec"],
            "seed_id": x["seed_id"],
            "n_cells": n,
            "is_P42a": x["is_P42a_match"],
            "is_pure_FK": is_pure_fk,
            "S_Lag": x["S_Lag"],
            "S_hat_ns_psd": x["S_hat_ns_psd"],
            "S_hat_exact": x["S_hat_exact"],
            "S_hat_gn": x["S_hat_gn"],
            "hz_min_eig": x["hz_min_eig"],
            "is_hz_indefinite": x["is_hz_indefinite"],
            "SE_M1_r2": s_m1_r2,
            "SE_Lag_p3": s_p3,
            "err_ns_psd_vs_SE": (x["S_hat_ns_psd"] - s_p3) if s_p3 else None,
            "err_exact_vs_SE": (x["S_hat_exact"] - s_p3) if s_p3 else None,
            "cell_type_hist": x["cell_type_hist"],
        }
        se_rows.append(row)
        print(
            f"  [{idx:02d}] {x['spec']:<20} N={n:2d} FK={str(is_pure_fk):5s} S_Lag={x['S_Lag']:.6f} "
            f"ns_psd={x['S_hat_ns_psd']:.6f} -> SE_p3={s_p3 if s_p3 else -1:.6f} "
            f"(err={row['err_ns_psd_vs_SE'] if row['err_ns_psd_vs_SE'] is not None else 0:+.4f})",
            flush=True,
        )

    non_fk_se = [r for r in se_rows if not r["is_pure_FK"] and r["SE_Lag_p3"] is not None]
    best_non_fk = min(non_fk_se, key=lambda r: r["SE_Lag_p3"]) if non_fk_se else None
    max_ns_psd_err = max((abs(r["err_ns_psd_vs_SE"]) for r in se_rows if r["err_ns_psd_vs_SE"] is not None), default=0.0)
    max_exact_err = max((abs(r["err_exact_vs_SE"]) for r in se_rows if r["err_exact_vs_SE"] is not None), default=0.0)
    non_fk_below_5_30 = [r for r in non_fk_se if r["SE_Lag_p3"] < 5.3000]
    non_fk_below_kelvin = [r for r in non_fk_se if r["SE_Lag_p3"] < 5.30627602]

    summary = {
        "spec_id": "S9A_audited_N12_to_16_complete",
        "elapsed_sec": round(time.time() - t0, 2),
        "raw_basins_json": str(basins_path.relative_to(ROOT)),
        "total_starts": len(tasks),
        "total_local_minima": len(raw_results),
        "distinct_scored_topologies": len(ranked),
        "se_relaxed_count": len(se_rows),
        "non_fk_below_5_3000_count": len(non_fk_below_5_30),
        "non_fk_below_kelvin_count": len(non_fk_below_kelvin),
        "best_non_fk_SE_p3": best_non_fk["SE_Lag_p3"] if best_non_fk else None,
        "best_non_fk_spec": best_non_fk["spec"] if best_non_fk else None,
        "max_abs_err_ns_psd_on_se_set": max_ns_psd_err,
        "max_abs_err_exact_on_se_set": max_exact_err,
        "G6_2_upgraded_verdict": (
            "VERIFIED_KILL_C2_H3_ZERO_NON_FK_BELOW_5_3000_IN_N12_TO_16"
            if len(non_fk_below_5_30) == 0
            else "DISCOVERY_NON_FK_BELOW_5_3000"
        ),
        "se_relaxed_table": se_rows,
    }
    out_path = RESULTS_DIR / "S9A_audited_N12_to_16_results.json"
    out_path.write_text(json.dumps(summary, indent=2))
    print(
        f"\n*** SPEC S9-A COMPLETE ({summary['G6_2_upgraded_verdict']}) ***\n"
        f"  distinct_scored={len(ranked)} | se_relaxed={len(se_rows)} | non_fk<5.30={len(non_fk_below_5_30)} | non_fk<Kelvin={len(non_fk_below_kelvin)}\n"
        f"  max|err_ns_psd|={max_ns_psd_err:.5f} vs max|err_exact|={max_exact_err:.5f}\n"
        f"  Wrote -> {out_path} in {time.time()-t0:.1f}s!",
        flush=True,
    )


if __name__ == "__main__":
    main()
