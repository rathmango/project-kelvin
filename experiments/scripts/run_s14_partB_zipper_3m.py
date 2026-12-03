#!/usr/bin/env python3
"""
Spec S14 Part B — Uniform 3,000,000-Node Periodic Zipper Horizon Cleanup at N = 13, 14 (V5A-4).

Re-runs ONLY the 9 restricted (no-Z12-Z12) + 13 unrestricted N = 13, 14 tuples that
Cycle 4 capped at 500,000 nodes, using audited `fast_foam_zipper.c` at full 3,000,000-node
budget and complete V5A-4 witness serialization (`sigma`, `mates`, `d2`, SNF invariants,
`gains`, and `A15_inf` cover check for any b1 >= 3 witness).
"""

from __future__ import annotations

import concurrent.futures
import json
import os
import sys
import time
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

import s5_z13_dimer_obstruction as s5  # noqa: E402
from run_s11_arm2_periodic_zipper import _init_worker, _run_tuple_worker  # noqa: E402

RESULTS_DIR = ROOT / "experiments" / "results"


def main() -> None:
    t0 = time.perf_counter()
    s11_path = RESULTS_DIR / "S11_arm2_periodic_zipper_results.json"
    s11 = json.loads(s11_path.read_text())

    isomers = s5.enumerate_triangulations_with_deg4(13, 2)
    lib_cyc = s5.build_allowed_cell_library(isomers)

    tasks: list[tuple[str, int, int, int, int, int, int]] = []
    # (mode_name, n12, n14, forbid_z12_z12, min_b1, max_sols, max_nodes)
    for mode_key, forbid in (
        ("restricted_no_z12_z12", 1),
        ("unrestricted", 0),
    ):
        src_key = "sweep_11A_noZ12_N1_28" if forbid else "sweep_11A_unrestricted_N1_28"
        for row in s11[src_key]:
            if row["N"] in (13, 14) and row["capped"]:
                tasks.append((mode_key, int(row["n12"]), int(row["n14"]), forbid, 3, 4, 3_000_000))

    print(f"[S14 Part B] Launching {len(tasks)} N=13,14 tuples at uniform 3,000,000-node budget...", flush=True)

    # Check exact arg signature of _run_tuple_worker!
    worker_args = [
        (n12, n14, forbid, min_b1, max_sols, max_nodes)
        for (_, n12, n14, forbid, min_b1, max_sols, max_nodes) in tasks
    ]

    n_workers = min(8, os.cpu_count() or 4)
    raw_results = []
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=n_workers, initializer=_init_worker, initargs=(lib_cyc,)
    ) as ex:
        fut_map = {
            ex.submit(_run_tuple_worker, w_arg): meta
            for meta, w_arg in zip(tasks, worker_args)
        }
        for fut in concurrent.futures.as_completed(fut_map):
            mode_key, n12, n14, forbid, _, _, max_nodes = fut_map[fut]
            res = fut.result()
            res["mode"] = mode_key
            res["max_nodes_budget"] = max_nodes
            raw_results.append(res)
            print(
                f"  [{mode_key}] N={n12+n14} ({n12},{n14}): nodes={res['nodes']} "
                f"capped={res['capped']} sols={res['n_sols']} "
                f"b1_counts={res['b1_counts']} ({res['elapsed_s']:.2f}s)",
                flush=True,
            )
    raw_results.sort(key=lambda r: (r["mode"], r["N"], r["n12"], r["n14"]))

    # Compute updated exact uncapped horizon N* across N=1..14!
    summary = {}
    for mode_key, src_key in (
        ("restricted_no_z12_z12", "sweep_11A_noZ12_N1_28"),
        ("unrestricted", "sweep_11A_unrestricted_N1_28"),
    ):
        by_tuple = {}
        for row in s11[src_key]:
            if row["N"] <= 14:
                by_tuple[(row["n12"], row["n14"])] = {
                    "N": row["N"],
                    "n12": row["n12"],
                    "n14": row["n14"],
                    "nodes": row["nodes"],
                    "capped": row["capped"],
                    "n_sols": row["n_sols"],
                    "budget": 3_000_000 if row["N"] <= 12 else 500_000,
                    "source": "S11",
                }
        for r in raw_results:
            if r["mode"] == mode_key:
                by_tuple[(r["n12"], r["n14"])] = {
                    "N": r["N"],
                    "n12": r["n12"],
                    "n14": r["n14"],
                    "nodes": r["nodes"],
                    "capped": r["capped"],
                    "n_sols": r["n_sols"],
                    "budget": 3_000_000,
                    "source": "S14_partB",
                }
        capped_by_N = {}
        for N_val in range(1, 15):
            rows_N = [v for v in by_tuple.values() if v["N"] == N_val]
            capped_N = [v for v in rows_N if v["capped"]]
            capped_by_N[N_val] = {
                "n_tuples": len(rows_N),
                "n_capped": len(capped_N),
                "capped_tuples": [(v["n12"], v["n14"], v["nodes"]) for v in capped_N],
                "n_b1_ge3_solutions": sum(v["n_sols"] for v in rows_N),
            }
        uncapped_horizon = 0
        for N_val in range(1, 15):
            if capped_by_N[N_val]["n_capped"] == 0:
                uncapped_horizon = N_val
            else:
                break
        summary[mode_key] = {
            "exact_uncapped_horizon_at_3M": uncapped_horizon,
            "by_N": capped_by_N,
        }

    out = {
        "spec": "S14_partB_zipper_3M_cleanup",
        "budget_nodes": 3_000_000,
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "n_tuples_rerun": len(raw_results),
        "summary_N1_14": summary,
        "rerun_results": raw_results,
    }
    out_path = RESULTS_DIR / "S14_partB_zipper_3m.json"
    out_path.write_text(json.dumps(out, indent=2))
    print("\n[S14 Part B] Summary:", json.dumps(summary, indent=2), flush=True)
    print(f"Saved -> {out_path}")


if __name__ == "__main__":
    main()
