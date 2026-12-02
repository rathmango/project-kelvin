#!/usr/bin/env python3
"""
Spec S1 — High-Precision Surface Evolver Reproduction of Kelvin (twointor.fe)
and Weaire-Phelan (phelanc.fe) Equal-Volume Baselines.

Runs both Linear (M 1) and Quadratic (M 2) refinement ladders, computes
exact normalized metrics (S_cell, S_int, A_sphere, Q_iso), Richardson
extrapolations, and dumps linear meshes for independent Python & Opus audit.
"""

import hashlib
import json
import math
import os
import re
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
EVOLVER = ROOT / "vendor" / "src" / "evolver"
BASELINES_DIR = ROOT / "structures" / "baselines"
RESULTS_DIR = ROOT / "experiments" / "results"
LOGS_DIR = RESULTS_DIR / "logs"
DUMPS_DIR = BASELINES_DIR / "dumps"

SPHERE_AREA = (36.0 * math.pi) ** (1.0 / 3.0)


def compute_metrics(total_area: float, n_cells: int, v_torus: float) -> dict:
    v_cell = v_torus / n_cells
    s_cell = (2.0 * total_area) / (n_cells * (v_cell ** (2.0 / 3.0)))
    s_int = 0.5 * s_cell
    a_sphere = s_cell / SPHERE_AREA
    q_iso = (36.0 * math.pi) / (s_cell ** 3)
    return {
        "total_area": total_area,
        "S_cell": s_cell,
        "S_int": s_int,
        "A_sphere": a_sphere,
        "Q_iso": q_iso,
    }


def run_evolver_script(fe_path: Path, commands: str, log_path: Path) -> str:
    proc = subprocess.run(
        [str(EVOLVER), str(fe_path)],
        input=commands,
        text=True,
        capture_output=True,
        check=False,
    )
    output = proc.stdout + "\n--- STDERR ---\n" + proc.stderr
    log_path.write_text(output)
    if proc.returncode != 0:
        raise RuntimeError(f"Evolver failed (rc={proc.returncode}) on {fe_path}; see {log_path}")
    return output


def parse_markers(output: str) -> dict:
    levels = {}
    body_rows = {}
    for line in output.splitlines():
        m1 = re.search(
            r"LEVEL_COUNTS\s+tag=(\S+)\s+V=(\d+)\s+E=(\d+)\s+F=(\d+)\s+B=(\d+)",
            line,
        )
        if m1:
            tag = m1.group(1)
            levels.setdefault(tag, {"tag": tag}).update(
                {
                    "vertices": int(m1.group(2)),
                    "edges": int(m1.group(3)),
                    "facets": int(m1.group(4)),
                    "bodies": int(m1.group(5)),
                }
            )
        m2 = re.search(
            r"LEVEL_METRICS\s+tag=(\S+)\s+A=([0-9eE.+\-]+)\s+dA=([0-9eE.+\-]+)\s+"
            r"maxVerr=([0-9eE.+\-]+)\s+sumV=([0-9eE.+\-]+)",
            line,
        )
        if m2:
            tag = m2.group(1)
            levels.setdefault(tag, {"tag": tag}).update(
                {
                    "total_area": float(m2.group(2)),
                    "last_normal_hessian_dA": float(m2.group(3)),
                    "max_vol_err": float(m2.group(4)),
                    "sum_volume": float(m2.group(5)),
                }
            )
        mb = re.search(
            r"BODY_INFO\s+tag=(\S+)\s+id=(\d+)\s+vol=([0-9eE.+\-]+)\s+target=([0-9eE.+\-]+)\s+"
            r"pressure=([0-9eE.+\-]+)\s+area=([0-9eE.+\-]+)",
            line,
        )
        if mb:
            tag = mb.group(1)
            body_rows.setdefault(tag, []).append(
                {
                    "id": int(mb.group(2)),
                    "volume": float(mb.group(3)),
                    "target": float(mb.group(4)),
                    "pressure": float(mb.group(5)),
                    "area": float(mb.group(6)),
                }
            )
    for tag, info in levels.items():
        info["bodies_detail"] = body_rows.get(tag, [])
    return levels


def build_ladder_commands(
    n_cells: int,
    v_target: float,
    max_level: int,
    quadratic: bool,
    dump_levels: dict[int, Path],
    prefix: str,
) -> str:
    lines = [
        f"set body target {v_target:.15f};",
        "hessian_normal on;",
        "conj_grad on;",
        "check_increase off;",
        "prevA := total_area;",
    ]
    if quadratic:
        # Relax slightly in linear at r=0 first so volumes equalize cleanly before M 2
        lines.append("g 10; M 2;")

    for lvl in range(max_level + 1):
        tag = f"{prefix}_r{lvl}"
        if lvl > 0:
            lines.append("r;")
        # Adaptive relaxation: conjugate gradient + Newton-Hessian to machine precision
        g_steps = 40 if lvl <= 2 else (30 if lvl == 3 else 20)
        lines.append(f"g {g_steps};")
        lines.append("hessian_seek;")
        lines.append("prevA := total_area;")
        lines.append("hessian;")
        lines.append("hessian;")
        # Extra polish loop if still changing above 1e-13
        lines.append(
            "iter_k := 0; while (abs(total_area - prevA) > 1e-13 and iter_k < 8) do "
            "{ prevA := total_area; g 10; hessian_seek; hessian; iter_k := iter_k + 1; };"
        )
        lines.append("prevA := total_area; hessian;")
        lines.append("dA_val := abs(total_area - prevA);")
        lines.append("maxVerr_val := max(body, abs(volume - target));")
        lines.append("sumV_val := sum(body, volume);")
        lines.append(
            f'printf "LEVEL_COUNTS tag={tag} V=%d E=%d F=%d B=%d\\n", '
            f"vertex_count, edge_count, facet_count, body_count;"
        )
        lines.append(
            f'printf "LEVEL_METRICS tag={tag} A=%.16f dA=%.3e maxVerr=%.3e sumV=%.16f\\n", '
            "total_area, dA_val, maxVerr_val, sumV_val;"
        )
        lines.append(
            f'foreach body bb do {{ printf "BODY_INFO tag={tag} id=%d vol=%.16f ", bb.id, bb.volume; '
            'printf "target=%.16f pressure=%.12f area=%.16f\\n", bb.target, bb.pressure, sum(bb.facets, area); };'
        )
        if lvl in dump_levels:
            dump_path = dump_levels[lvl]
            lines.append(f'dump "{dump_path}";')

    lines.append("q")
    return "\n".join(lines) + "\n"


def richardson(vals: list[float], order: int) -> list[dict]:
    """Compute pairwise Richardson extrapolation assuming error = C * h^order (h halved per level)."""
    factor = 2 ** order
    out = []
    for i in range(1, len(vals)):
        extrap = (factor * vals[i] - vals[i - 1]) / (factor - 1)
        out.append(
            {
                "from_levels": [i - 1, i],
                "S_prev": vals[i - 1],
                "S_curr": vals[i],
                "S_richardson": extrap,
                "delta": vals[i] - vals[i - 1],
            }
        )
    return out


def run_structure(
    name: str,
    fe_file: str,
    n_cells: int,
    v_torus: float,
    linear_max_r: int,
    quad_max_r: int,
    dump_r_list: list[int],
) -> dict:
    fe_path = BASELINES_DIR / fe_file
    v_target = v_torus / n_cells
    dump_map = {r: DUMPS_DIR / f"{name}_M1_r{r}.dmp" for r in dump_r_list}

    t0 = time.time()
    cmd_lin = build_ladder_commands(
        n_cells=n_cells,
        v_target=v_target,
        max_level=linear_max_r,
        quadratic=False,
        dump_levels=dump_map,
        prefix="M1",
    )
    out_lin = run_evolver_script(fe_path, cmd_lin, LOGS_DIR / f"S1_{name}_M1.log")
    t_lin = time.time() - t0

    t1 = time.time()
    cmd_quad = build_ladder_commands(
        n_cells=n_cells,
        v_target=v_target,
        max_level=quad_max_r,
        quadratic=True,
        dump_levels={},
        prefix="M2",
    )
    out_quad = run_evolver_script(fe_path, cmd_quad, LOGS_DIR / f"S1_{name}_M2.log")
    t_quad = time.time() - t1

    lin_levels = parse_markers(out_lin)
    quad_levels = parse_markers(out_quad)

    lin_list = []
    for r in range(linear_max_r + 1):
        rec = lin_levels[f"M1_r{r}"]
        rec["level"] = r
        rec["metrics"] = compute_metrics(rec["total_area"], n_cells, v_torus)
        lin_list.append(rec)

    quad_list = []
    for r in range(quad_max_r + 1):
        rec = quad_levels[f"M2_r{r}"]
        rec["level"] = r
        rec["metrics"] = compute_metrics(rec["total_area"], n_cells, v_torus)
        quad_list.append(rec)

    s_lin = [x["metrics"]["S_cell"] for x in lin_list]
    s_quad = [x["metrics"]["S_cell"] for x in quad_list]

    rich_lin = richardson(s_lin, order=2)
    rich_quad = richardson(s_quad, order=4)

    dump_hashes = {}
    for r, p in dump_map.items():
        if p.exists():
            dump_hashes[str(r)] = {
                "path": str(p.relative_to(ROOT)),
                "sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
            }

    return {
        "name": name,
        "fe_file": fe_file,
        "n_cells": n_cells,
        "v_torus": v_torus,
        "v_target": v_target,
        "runtime_sec": {"M1": round(t_lin, 3), "M2": round(t_quad, 3)},
        "linear_M1": lin_list,
        "quadratic_M2": quad_list,
        "richardson_M1_O_h2": rich_lin,
        "richardson_M2_O_h4": rich_quad,
        "best_linear_pl_upper_bound_S_cell": s_lin[-1],
        "best_quadratic_nonbound_S_cell": s_quad[-1],
        "extrapolated_M1_S_cell": rich_lin[-1]["S_richardson"],
        "extrapolated_M2_S_cell": rich_quad[-1]["S_richardson"],
        "dumps": dump_hashes,
    }


def main():
    LOGS_DIR.mkdir(parents=True, exist_ok=True)
    DUMPS_DIR.mkdir(parents=True, exist_ok=True)

    print("Running Spec S1: Kelvin (twointor.fe)...")
    kelvin = run_structure(
        name="kelvin",
        fe_file="twointor.fe",
        n_cells=2,
        v_torus=1.0,
        linear_max_r=5,
        quad_max_r=4,
        dump_r_list=[2, 3, 5],
    )
    print(
        f"  Kelvin M1 r5 PL UB = {kelvin['best_linear_pl_upper_bound_S_cell']:.12f} | "
        f"M2 r4 = {kelvin['best_quadratic_nonbound_S_cell']:.12f} | "
        f"M2 Rich = {kelvin['extrapolated_M2_S_cell']:.12f} "
        f"(A_sphere = {kelvin['extrapolated_M2_S_cell']/SPHERE_AREA:.9f})"
    )

    print("Running Spec S1: Weaire-Phelan (phelanc.fe)...")
    wp = run_structure(
        name="weaire_phelan",
        fe_file="phelanc.fe",
        n_cells=8,
        v_torus=8.0,
        linear_max_r=4,
        quad_max_r=3,
        dump_r_list=[2, 3, 4],
    )
    print(
        f"  WP     M1 r4 PL UB = {wp['best_linear_pl_upper_bound_S_cell']:.12f} | "
        f"M2 r3 = {wp['best_quadratic_nonbound_S_cell']:.12f} | "
        f"M2 Rich = {wp['extrapolated_M2_S_cell']:.12f} "
        f"(A_sphere = {wp['extrapolated_M2_S_cell']/SPHERE_AREA:.9f})"
    )

    rel_improvement = (
        (kelvin["extrapolated_M2_S_cell"] - wp["extrapolated_M2_S_cell"])
        / kelvin["extrapolated_M2_S_cell"]
    )

    summary = {
        "spec_id": "S1",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "sphere_area_constant": SPHERE_AREA,
        "opus_v1_locked_estimates": {
            "kelvin_continuum_S_cell": 5.306276020,
            "kelvin_uncertainty": 1e-8,
            "kelvin_pl_upper_bound_S_cell": kelvin["best_linear_pl_upper_bound_S_cell"],
            "wp_continuum_S_cell": 5.288338993,
            "wp_uncertainty": 1e-8,
            "wp_pl_upper_bound_S_cell": wp["best_linear_pl_upper_bound_S_cell"],
            "record_claim_pl_ub_threshold": 5.28833898,
            "rigorous_lower_bound_exists": False,
        },
        "kelvin": kelvin,
        "weaire_phelan": wp,
        "comparison": {
            "wp_vs_kelvin_S_cell_diff": wp["extrapolated_M2_S_cell"] - kelvin["extrapolated_M2_S_cell"],
            "wp_vs_kelvin_relative_reduction_pct": 100.0 * rel_improvement,
            "reddy2018_BCC_A_sphere": 1.097251,
            "reddy2018_A15_A_sphere": 1.093541,
            "kelvin_vs_reddy_A_diff": kelvin["extrapolated_M2_S_cell"] / SPHERE_AREA - 1.097251,
            "wp_vs_reddy_A_diff": wp["extrapolated_M2_S_cell"] / SPHERE_AREA - 1.093541,
        },
    }

    out_json = RESULTS_DIR / "S1_baselines_results.json"
    out_json.write_text(json.dumps(summary, indent=2))
    print(f"Wrote results to {out_json}")
    print(
        f"WP vs Kelvin reduction: {100.0 * rel_improvement:.6f}% "
        f"(Delta S_cell = {wp['extrapolated_M2_S_cell'] - kelvin['extrapolated_M2_S_cell']:.10f})"
    )


if __name__ == "__main__":
    main()
