#!/usr/bin/env python3
"""
Spec S4 (C1-3) — Direct Surface Evolver T1 Topological Surgery on A15
(Testing Non-Laguerre H4: Z13 / f4=1 sparse-quadrilateral nucleation & H6)

Performs controlled 3D T1 (`pop_edge_to_tri`) surgeries directly inside Surface Evolver on:
  1. All 4 symmetry-distinct single triple-edge classes of A15 (N=8):
     E0 (14-14-14 short, L=0.2772), E1 (14-14-14 hex-pent, L=0.4137),
     E2 (12-14-14 pent-pent, L=0.4811), E3 (12-14-14 long, L=0.6300),
     testing BOTH fixed cubic lattice AND stretched/anisotropic lattices.
  2. Paired & symmetric multi-T1 surgeries on A15 (N=8):
     - Adjacent double-T1 (converting newly created 3-gon into a 4-gon on Z13!)
     - Opposite-pair E0+E0, tetrahedral 4xE0, and all-8 E0 symmetric pops
  3. Isolated single & adjacent double-T1 on a 2x1x1 A15 supercell (N=16)
     to eliminate periodic image interaction across the short box axis.

For every post-surgery configuration:
  - Checks stability (tracks min triple-edge length & min foam-face area across relaxation;
    distinguishes COLLAPSED/UNSTABLE back to A15 vs STRICTLY STABLE Plateau equilibrium).
  - Runs verify_mesh_geometry.py (Gate G4.0) and high-quadrature Lagrange p=3 audit on
    every stable equilibrium, plus pressure spread Delta_p and an inverse-Laguerre
    realizability test via fast_laguerre.c.
"""

from __future__ import annotations

import json
import math
import subprocess
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize

from fast_laguerre import solve_equal_volume_fast
from laguerre_periodic import (
    EVOLVER,
    SPHERE_AREA,
    export_to_fe,
    solve_equal_volume_laguerre,
)
from verify_mesh_geometry import unwrap_and_verify

ROOT = Path(__file__).resolve().parents[2]
CAND_STRUCT_DIR = ROOT / "structures" / "candidates"
RESULTS_DIR = ROOT / "experiments" / "results"
CAND_RES_DIR = RESULTS_DIR / "candidates"


def build_a15_supercell(nx: int = 1, ny: int = 1, nz: int = 1, stretch: tuple[float, float, float] = (1.0, 1.0, 1.0)) -> tuple[np.ndarray, np.ndarray]:
    """Build exact A15 supercell (N = 8*nx*ny*nz) with volume-preserving stretch (sx, sy, sz)."""
    base = np.array(
        [
            [0.0, 0.0, 0.0],
            [0.5, 0.5, 0.5],
            [0.25, 0.0, 0.5],
            [0.75, 0.0, 0.5],
            [0.0, 0.5, 0.25],
            [0.0, 0.5, 0.75],
            [0.5, 0.25, 0.0],
            [0.5, 0.75, 0.0],
        ],
        dtype=np.float64,
    )
    pts = []
    for ix in range(nx):
        for iy in range(ny):
            for iz in range(nz):
                for b in base:
                    pts.append([(b[0] + ix) / nx, (b[1] + iy) / ny, (b[2] + iz) / nz])
    frac = np.array(pts, dtype=np.float64)
    sx, sy, sz = stretch
    norm = (sx * sy * sz) ** (1.0 / 3.0)
    P = np.diag([2.0 * nx * sx / norm, 2.0 * ny * sy / norm, 2.0 * nz * sz / norm])
    return frac, P


def inspect_triple_edges(fe_path: Path) -> list[dict[str, Any]]:
    """Query Surface Evolver for all valence-3 triple edges (id, length, endpoint vids, incident bodies)."""
    cmds = """
foreach edge ee where ee.valence == 3 do {
  printf "E3 %d %.8f %d %d", ee.id, ee.length, ee.vertex[1].id, ee.vertex[2].id;
  foreach ee.facet ff do { printf " %d:%d", ff.frontbody, ff.backbody; };
  printf "\\n";
};
q
"""
    p = subprocess.run([str(EVOLVER), str(fe_path)], input=cmds, text=True, capture_output=True, timeout=60)
    edges = []
    for ln in p.stdout.splitlines():
        if not ln.startswith("E3 "):
            continue
        parts = ln.split()
        eid = int(parts[1])
        elen = float(parts[2])
        v1, v2 = int(parts[3]), int(parts[4])
        bodies = set()
        for tok in parts[5:]:
            b1, b2 = tok.split(":")
            bodies.add(int(b1))
            bodies.add(int(b2))
        edges.append({"id": eid, "length": elen, "v1": v1, "v2": v2, "bodies": sorted(bodies)})
    return edges


def run_t1_surgery_case(
    case_id: str,
    description: str,
    fe_in: Path,
    n_cells: int,
    pop_eids: list[int],
    allow_auto_revert: bool = False,
) -> dict[str, Any]:
    """
    Execute pop_edge_to_tri on `pop_eids` in Surface Evolver, evolve with M1 + r1/r2,
    detect whether the newly created face(s) collapse to zero area (UNSTABLE -> reverts to A15)
    or stabilize into a genuine non-A15 Plateau equilibrium, and audit geometry + Lagrange p=3.
    """
    t0 = time.time()
    pop_cmds = "\n".join(f"pop_edge_to_tri edge[{eid}];" for eid in pop_eids)
    dmp_r0 = CAND_STRUCT_DIR / "dumps" / f"s4_{case_id}_r0.dmp"
    dmp_r2 = CAND_STRUCT_DIR / "dumps" / f"s4_{case_id}_r2.dmp"
    dmp_r0.parent.mkdir(parents=True, exist_ok=True)

    # Phase 1: Pop + coarse relaxation (detects immediate face collapse cleanly!)
    o_cmd = "o; " if allow_auto_revert else ""
    cmds_coarse = f"""
set body target 1.0;
{pop_cmds}
printf "POP_DONE count=%d F=%d A=%.12f\\n", pop_edge_to_tri_count, facet_count, total_area;
hessian_normal on; conj_grad on; check_increase on;
g 60; {o_cmd}g 60;
printf "COARSE A=%.14f S=%.10f minE3=%.5e minF=%.5e maxV=%.2e\\n", total_area, total_area*2/{n_cells}, min(edge where valence==3, length), min(facet, area), max(body, abs(volume-target));
dump "{dmp_r0}";
q
"""
    p0 = subprocess.run([str(EVOLVER), str(fe_in)], input=cmds_coarse, text=True, capture_output=True, timeout=180)
    out0 = p0.stdout + "\n" + p0.stderr

    import re
    m_pop = re.search(r"POP_DONE count=(\d+) F=(\d+) A=([0-9eE.+\-]+)", out0)
    m_crs = re.search(r"COARSE A=([0-9eE.+\-]+) S=([0-9eE.+\-]+) minE3=([0-9eE.+\-]+) minF=([0-9eE.+\-]+) maxV=([0-9eE.+\-]+)", out0)
    zero_area_warns = out0.count("Zero area for facet")

    if not m_crs:
        return {
            "id": case_id,
            "description": description,
            "n_cells": n_cells,
            "pop_eids": pop_eids,
            "status": "SE_FAILED",
            "zero_area_warnings": zero_area_warns,
            "log_tail": out0[-800:],
        }

    s_coarse = float(m_crs.group(2))
    min_e3_coarse = float(m_crs.group(3))
    min_f_coarse = float(m_crs.group(4))
    pop_count = int(m_pop.group(1)) if m_pop else 0

    # Check if newly created face collapsed toward zero area!
    collapsed = (min_e3_coarse < 1e-3) or (min_f_coarse < 1e-5) or (zero_area_warns > 0)

    # Also test what happens when SE is allowed to pop zero-area triangles back (reversibility test)
    cmds_rev = f"""
set body target 1.0;
{pop_cmds}
g 40;
foreach facet ff where ff.area < 1e-3 do {{ pop_tri_to_edge ff; }};
o;
g 60;
printf "REVERT_TEST A=%.14f S=%.10f minE3=%.5e\\n", total_area, total_area*2/{n_cells}, min(edge where valence==3, length);
q
"""
    p_rev = subprocess.run([str(EVOLVER), str(fe_in)], input=cmds_rev, text=True, capture_output=True, timeout=120)
    m_rev = re.search(r"REVERT_TEST A=([0-9eE.+\-]+) S=([0-9eE.+\-]+) minE3=([0-9eE.+\-]+)", p_rev.stdout)
    s_reverted = float(m_rev.group(2)) if m_rev else None

    # Inspect coarse topology via verify_mesh_geometry.py
    rep0 = unwrap_and_verify(dmp_r0)
    z0 = sorted(c["foam_face_count"] for c in rep0["cells"])
    zp0 = {}
    for z in z0:
        zp0[f"Z{z}"] = zp0.get(f"Z{z}", 0) + 1
    gon0 = defaultdict(int)
    for c in rep0["cells"]:
        for k, v in c["foam_face_gon_hist"].items():
            gon0[k] += v
    gon0_u = {k: v // 2 for k, v in sorted(gon0.items(), key=lambda kv: int(kv[0]))}

    rec: dict[str, Any] = {
        "id": case_id,
        "description": description,
        "n_cells": n_cells,
        "pop_eids": pop_eids,
        "pop_count": pop_count,
        "collapsed_unstable": collapsed,
        "zero_area_warnings": zero_area_warns,
        "coarse_S_cell": s_coarse,
        "coarse_min_E3": min_e3_coarse,
        "coarse_min_facet_area": min_f_coarse,
        "reverted_test_S_cell": s_reverted,
        "zp_hist": zp0,
        "face_gon_hist": gon0_u,
        "has_f13": 13 in z0,
        "F_rms": float(math.sqrt(np.mean([(z - 13.397) ** 2 for z in z0]))),
        "coarse_geom_ok": all(v for v in rep0["checks"].values() if isinstance(v, bool)),
    }

    # If STABLE (not collapsed!), run full r1 -> r2 -> Lagrange p=3 + pressure readout + geom audit!
    if not collapsed:
        cmds_fine = f"""
set body target 1.0;
{pop_cmds}
hessian_normal on; conj_grad on; check_increase on;
g 60; hessian_seek; hessian_seek;
r; g 40; u; V; g 30; hessian_seek; hessian_seek;
r; g 40; u; V; g 30; hessian_seek; hessian_seek; g 2;
printf "FINE_M1_R2 A=%.16f S=%.12f minE3=%.5e maxV=%.2e\\n", total_area, total_area*2/{n_cells}, min(edge where valence==3, length), max(body, abs(volume-target));
printf "PRESSURE min=%.8f max=%.8f spread=%.8f\\n", min(body, pressure), max(body, pressure), max(body, pressure) - min(body, pressure);
dump "{dmp_r2}";
lagrange 3; integral_order_2d := 14;
g 15; hessian_seek; hessian_seek; hessian_seek;
printf "FINE_LAG_P3 A=%.16f S=%.12f maxV=%.2e\\n", total_area, total_area*2/{n_cells}, max(body, abs(volume-target));
integral_order_2d := 20; recalc;
printf "FINE_LAG_CHK A=%.16f S=%.12f\\n", total_area, total_area*2/{n_cells};
q
"""
        pf = subprocess.run([str(EVOLVER), str(fe_in)], input=cmds_fine, text=True, capture_output=True, timeout=360)
        outf = pf.stdout + "\n" + pf.stderr
        mm1 = re.search(r"FINE_M1_R2 A=([0-9eE.+\-]+) S=([0-9eE.+\-]+) minE3=([0-9eE.+\-]+) maxV=([0-9eE.+\-]+)", outf)
        mpres = re.search(r"PRESSURE min=([0-9eE.+\-]+) max=([0-9eE.+\-]+) spread=([0-9eE.+\-]+)", outf)
        mlag = re.search(r"FINE_LAG_P3 A=([0-9eE.+\-]+) S=([0-9eE.+\-]+) maxV=([0-9eE.+\-]+)", outf)
        mchk = re.search(r"FINE_LAG_CHK A=([0-9eE.+\-]+) S=([0-9eE.+\-]+)", outf)

        if mm1 and mlag and float(mm1.group(3)) >= 1e-3:
            cells_json = CAND_STRUCT_DIR / f"s4_{case_id}_cells.json"
            rep2 = unwrap_and_verify(dmp_r2, export_cells_json=cells_json)
            geom_json = RESULTS_DIR / f"S4_{case_id}_geom_audit.json"
            geom_json.write_text(json.dumps(rep2, indent=2))
            s_m1 = float(mm1.group(2))
            s_p3 = float(mlag.group(2))
            s_chk = float(mchk.group(2)) if mchk else s_p3
            rec.update(
                {
                    "status": "STABLE_EQUILIBRIUM",
                    "S_M1_r2": s_m1,
                    "S_Lag_p3": s_p3,
                    "A_sphere": s_p3 / SPHERE_AREA,
                    "Q_iso": (36.0 * math.pi) / (s_p3 ** 3),
                    "quad_diff": abs(s_chk - s_p3),
                    "delta_vs_wp": s_p3 - 5.288338993,
                    "beats_kelvin": s_p3 < 5.30627602,
                    "beats_wp": s_p3 < 5.28833898,
                    "fine_min_E3": float(mm1.group(3)),
                    "pressure_spread": float(mpres.group(3)) if mpres else None,
                    "fine_geom_ok": all(v for v in rep2["checks"].values() if isinstance(v, bool)),
                    "fine_geom_checks": rep2["checks"],
                    "mesh_cells_json": str(cells_json.relative_to(ROOT)),
                    "geom_audit_json": str(geom_json.relative_to(ROOT)),
                }
            )
        else:
            rec["status"] = "COLLAPSED_AT_FINE"
            rec["collapsed_unstable"] = True
    else:
        rec["status"] = "UNSTABLE_COLLAPSED_TO_ZERO_AREA"

    rec["runtime_sec"] = round(time.time() - t0, 2)
    print(
        f"  [{case_id:24s}] status={rec['status']:30s} | Z={zp0} gon={gon0_u} | "
        f"S_coarse={s_coarse:.6f} minE3={min_e3_coarse:.2e} | S_p3={rec.get('S_Lag_p3', 'N/A')} ({rec['runtime_sec']}s)"
    )
    return rec


def inverse_laguerre_check(n_cells: int, target_z_sorted: list[int], target_gon: dict[str, int], seed_frac: np.ndarray, seed_P: np.ndarray, n_trials: int = 80) -> dict[str, Any]:
    """Check whether a stable post-T1 combinatorics can be realized as a flat equal-volume periodic Laguerre diagram."""
    rng = np.random.default_rng(424242)
    matches = 0
    best_s = 1e9
    for t in range(n_trials):
        u = np.mod(seed_frac + rng.normal(0.0, 0.08 if t < 40 else 0.16, size=seed_frac.shape), 1.0)
        P = seed_P.copy()
        if t >= 20:
            S = np.eye(3) + rng.uniform(-0.12, 0.12, size=(3, 3))
            S = np.triu(S)
            S /= abs(float(np.linalg.det(S))) ** (1.0 / 3.0)
            P = P @ S
        r = solve_equal_volume_fast(u, P, tol=1e-10, max_iter=30)
        if r["converged"]:
            if sorted(r["face_counts"]) == target_z_sorted and r["gon_hist"] == target_gon:
                matches += 1
                best_s = min(best_s, r["S_cell"])
    return {"trials": n_trials, "exact_laguerre_matches": matches, "best_matching_S_Lag": best_s if matches > 0 else None}


def main():
    t0 = time.time()
    CAND_STRUCT_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    print("=== Spec S4 (C1-3) — Direct Surface Evolver T1 Surgery on A15 ===")

    # 1. Build clean A15 N=8 cubic + stretched variants + 2x1x1 N=16 supercell
    u8, P8 = build_a15_supercell(1, 1, 1)
    d8 = solve_equal_volume_laguerre(u8, P8)
    fe8 = CAND_STRUCT_DIR / "_s4_a15_N8_base.fe"
    export_to_fe(d8, fe8, "S4 A15 N=8 base")
    edges8 = inspect_triple_edges(fe8)

    # Group N=8 triple edges by symmetry class (length rounded to 4 dec)
    by_cls = defaultdict(list)
    for e in edges8:
        by_cls[round(e["length"], 4)].append(e)
    cls_sorted = sorted(by_cls.items())
    print("A15 N=8 triple-edge symmetry classes:")
    for idx, (elen, elist) in enumerate(cls_sorted):
        print(f"  E{idx}: len={elen:.4f}, count={len(elist)}, sample_id={elist[0]['id']}, bodies={elist[0]['bodies']}")

    e0_list = cls_sorted[0][1]  # len=0.2772 (8 edges, 14-14-14 short)
    e1_list = cls_sorted[1][1]  # len=0.4137 (24 edges, 14-14-14 hex-pent)
    e2_list = cls_sorted[2][1]  # len=0.4811 (48 edges, 12-14-14)
    e3_list = cls_sorted[3][1]  # len=0.6300 (12 edges, 12-14-14 long)

    results = []

    # --- Group 1: All 4 single T1 pops on cubic A15 N=8 ---
    print("\n--- Group 1: Single T1 (edge -> triangle) on Cubic A15 (N=8) ---")
    for name, elist in [
        ("N8_single_E0_0277", e0_list),
        ("N8_single_E1_0414", e1_list),
        ("N8_single_E2_0481", e2_list),
        ("N8_single_E3_0630", e3_list),
    ]:
        results.append(run_t1_surgery_case(name, f"Single T1 on A15 N=8 {name}", fe8, 8, [elist[0]["id"]]))

    # --- Group 2: Stretched-lattice single T1 on E0 & E1 (test if lattice unlocking stabilizes T1!) ---
    print("\n--- Group 2: Lattice-Stretched Single T1 on A15 (N=8) ---")
    for label, stretch in [("tet_c115", (1.0, 1.0, 1.15)), ("tet_c085", (1.0, 1.0, 0.85))]:
        us, Ps = build_a15_supercell(1, 1, 1, stretch=stretch)
        ds = solve_equal_volume_laguerre(us, Ps)
        fes = CAND_STRUCT_DIR / f"_s4_a15_N8_{label}.fe"
        export_to_fe(ds, fes, f"S4 A15 N=8 {label}")
        es = sorted(inspect_triple_edges(fes), key=lambda x: x["length"])
        results.append(run_t1_surgery_case(f"N8_{label}_shortest", f"Single T1 on stretched {label} shortest edge", fes, 8, [es[0]["id"]]))
        fes.unlink(missing_ok=True)

    # --- Group 3: Paired & Symmetric Multi-T1 Surgeries (including 4-gon Z13 formation!) ---
    print("\n--- Group 3: Paired & Multi-T1 Surgeries on A15 (N=8) ---")
    # 3a. Adjacent pair: E0[0] + an E1/E2 edge sharing a vertex with E0[0] -> converts 3-gon into a 4-gon!
    e0_first = e0_list[0]
    adj_e2 = next(e for e in e2_list if len({e["v1"], e["v2"]} & {e0_first["v1"], e0_first["v2"]}) == 1)
    adj_e1 = next((e for e in e1_list if len({e["v1"], e["v2"]} & {e0_first["v1"], e0_first["v2"]}) == 1), None)
    results.append(run_t1_surgery_case("N8_pair_E0_adjE2", "Adjacent double-T1 (E0 + adj E2 -> 4-gon on Z13)", fe8, 8, [e0_first["id"], adj_e2["id"]]))
    if adj_e1 is not None:
        results.append(run_t1_surgery_case("N8_pair_E0_adjE1", "Adjacent double-T1 (E0 + adj E1)", fe8, 8, [e0_first["id"], adj_e1["id"]]))

    # 3b. Disjoint symmetric pairs of E0 (2 edges), 4 edges, and ALL 8 E0 edges simultaneously!
    disjoint_e0 = [e0_list[0]["id"]]
    used_v = {e0_list[0]["v1"], e0_list[0]["v2"]}
    for e in e0_list[1:]:
        if e["v1"] not in used_v and e["v2"] not in used_v:
            disjoint_e0.append(e["id"])
            used_v.update([e["v1"], e["v2"]])
    results.append(run_t1_surgery_case("N8_sym_2xE0", "Symmetric pair of 2 disjoint E0 pops", fe8, 8, disjoint_e0[:2]))
    if len(disjoint_e0) >= 4:
        results.append(run_t1_surgery_case("N8_sym_4xE0", "Symmetric 4 disjoint E0 pops", fe8, 8, disjoint_e0[:4]))
    results.append(run_t1_surgery_case("N8_sym_all8xE0", "Full cubic-symmetric all-8 E0 pops", fe8, 8, [e["id"] for e in e0_list]))

    # 3c. Disjoint pair of E1 hex-pent edges (creating Z13 + Z15 dipole!)
    e1_first = e1_list[0]
    e1_disj = next(e for e in e1_list[1:] if len({e["v1"], e["v2"]} & {e1_first["v1"], e1_first["v2"]}) == 0)
    results.append(run_t1_surgery_case("N8_pair_2xE1", "Disjoint pair of 2 E1 (hex-pent) pops", fe8, 8, [e1_first["id"], e1_disj["id"]]))

    # --- Group 4: Isolated Single & Double T1 on 2x1x1 A15 Supercell (N=16) ---
    print("\n--- Group 4: Isolated T1 Surgeries on 2x1x1 A15 Supercell (N=16) ---")
    u16, P16 = build_a15_supercell(2, 1, 1)
    d16 = solve_equal_volume_laguerre(u16, P16)
    fe16 = CAND_STRUCT_DIR / "_s4_a15_N16_base.fe"
    export_to_fe(d16, fe16, "S4 A15 2x1x1 N=16 base")
    edges16 = inspect_triple_edges(fe16)
    by_cls16 = defaultdict(list)
    for e in edges16:
        by_cls16[round(e["length"], 4)].append(e)
    cls16 = sorted(by_cls16.items())
    e0_16 = cls16[0][1][0]
    e1_16 = cls16[1][1][0]
    adj_e2_16 = next(e for e in cls16[2][1] if len({e["v1"], e["v2"]} & {e0_16["v1"], e0_16["v2"]}) == 1)

    results.append(run_t1_surgery_case("N16_single_E0", "Isolated single E0 pop in 2x1x1 A15 (N=16)", fe16, 16, [e0_16["id"]]))
    results.append(run_t1_surgery_case("N16_single_E1", "Isolated single E1 pop in 2x1x1 A15 (N=16)", fe16, 16, [e1_16["id"]]))
    results.append(run_t1_surgery_case("N16_pair_E0_adjE2", "Isolated adjacent double-T1 (E0 + adj E2) in N=16", fe16, 16, [e0_16["id"], adj_e2_16["id"]]))

    # Inverse-Laguerre realizability check for any STABLE equilibrium
    for rec in results:
        if rec["status"] == "STABLE_EQUILIBRIUM":
            u_seed, P_seed = (u8, P8) if rec["n_cells"] == 8 else (u16, P16)
            z_sorted = []
            for k, v in rec["zp_hist"].items():
                z_sorted.extend([int(k[1:])] * v)
            z_sorted.sort()
            rec["inverse_laguerre_check"] = inverse_laguerre_check(rec["n_cells"], z_sorted, rec["face_gon_hist"], u_seed, P_seed)
            print(f"  [InvLag {rec['id']}] {rec['inverse_laguerre_check']}")

    fe8.unlink(missing_ok=True)
    fe16.unlink(missing_ok=True)

    summary = {
        "spec_id": "S4",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "total_runtime_sec": round(time.time() - t0, 2),
        "n_cases": len(results),
        "n_stable": sum(1 for r in results if r["status"] == "STABLE_EQUILIBRIUM"),
        "n_unstable_collapsed": sum(1 for r in results if r.get("collapsed_unstable")),
        "cases": results,
    }
    out_json = RESULTS_DIR / "S4_evolver_t1_results.json"
    out_json.write_text(json.dumps(summary, indent=2))
    print(f"\n=== Spec S4 Complete in {summary['total_runtime_sec']}s | Stable={summary['n_stable']}/{summary['n_cases']} | Results -> {out_json} ===")


if __name__ == "__main__":
    main()
