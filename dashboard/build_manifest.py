#!/usr/bin/env python3
"""
Builds dashboard/data/manifest.json and copies/links verified cell mesh JSONs
into dashboard/data/meshes/ directly from experiments/results/ and structures/.

Zero synthetic data: every metric is read directly from repository artifacts.
"""

import json
import shutil
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DASH_DATA = ROOT / "dashboard" / "data"
MESH_OUT = DASH_DATA / "meshes"
RESULTS_DIR = ROOT / "experiments" / "results"
VERIF_DIR = ROOT / "docs" / "verifications"
STRUCT_DIR = ROOT / "structures"


def load_json(path: Path) -> dict | None:
    if not path.exists():
        return None
    return json.loads(path.read_text())


def main():
    DASH_DATA.mkdir(parents=True, exist_ok=True)
    MESH_OUT.mkdir(parents=True, exist_ok=True)

    s1 = load_json(RESULTS_DIR / "S1_baselines_results.json")
    kelvin_audit = load_json(RESULTS_DIR / "S1_kelvin_r3_geom_audit.json")
    wp_audit = load_json(RESULTS_DIR / "S1_wp_r3_geom_audit.json")
    v1_exists = (VERIF_DIR / "V1_baselines_audit.md").exists()
    v1_pass = False
    if v1_exists:
        v1_txt = (VERIF_DIR / "V1_baselines_audit.md").read_text()
        v1_pass = "VERDICT: PASS" in v1_txt.upper() or "OVERALL VERDICT: PASS" in v1_txt.upper() or "**PASS**" in v1_txt

    structures = []

    def register_structure(
        sid: str,
        name: str,
        family: str,
        category: str,
        space_group: str,
        n_cells: int,
        S_cell_continuum: float | None,
        S_cell_linear_ub: float | None,
        A_sphere: float | None,
        Q_iso: float | None,
        mean_faces: float | None,
        cell_types_summary: str,
        opus_verified: bool,
        verification_doc: str | None,
        mesh_src: Path | None,
        geom_audit: dict | None,
        convergence_m1: list | None = None,
        convergence_m2: list | None = None,
        notes: str = "",
    ):
        mesh_rel = None
        if mesh_src is not None and mesh_src.exists():
            dst = MESH_OUT / f"{sid}.json"
            shutil.copy2(mesh_src, dst)
            mesh_rel = f"data/meshes/{sid}.json"

        structures.append(
            {
                "id": sid,
                "name": name,
                "family": family,
                "category": category,  # "baseline" | "candidate" | "reference"
                "space_group": space_group,
                "n_cells": n_cells,
                "S_cell": S_cell_continuum,
                "S_cell_linear_ub": S_cell_linear_ub,
                "A_sphere": A_sphere,
                "Q_iso": Q_iso,
                "mean_faces": mean_faces,
                "cell_types_summary": cell_types_summary,
                "opus_verified": opus_verified,
                "verification_doc": verification_doc,
                "mesh_url": mesh_rel,
                "geom_checks": geom_audit.get("checks") if geom_audit else None,
                "plateau_diagnostics": geom_audit.get("plateau_diagnostics") if geom_audit else None,
                "cells_summary": geom_audit.get("cells") if geom_audit else None,
                "convergence_m1": convergence_m1,
                "convergence_m2": convergence_m2,
                "notes": notes,
            }
        )

    if s1:
        k = s1["kelvin"]
        w = s1["weaire_phelan"]
        sp = s1["sphere_area_constant"]
        locks = s1.get("opus_v1_locked_estimates", {})
        k_s = locks.get("kelvin_continuum_S_cell", k["extrapolated_M2_S_cell"])
        w_s = locks.get("wp_continuum_S_cell", w["extrapolated_M2_S_cell"])
        k_ub = k.get("best_linear_pl_upper_bound_S_cell", k.get("best_linear_upper_bound_S_cell"))
        w_ub = w.get("best_linear_pl_upper_bound_S_cell", w.get("best_linear_upper_bound_S_cell"))

        register_structure(
            sid="weaire_phelan",
            name="Weaire–Phelan (A15)",
            family="Frank–Kasper A15",
            category="baseline",
            space_group="Pm-3n",
            n_cells=8,
            S_cell_continuum=w_s,
            S_cell_linear_ub=w_ub,
            A_sphere=w_s / sp,
            Q_iso=(36.0 * 3.141592653589793) / (w_s ** 3),
            mean_faces=13.5,
            cell_types_summary="2 × Z12 (12 pent) + 6 × Z14 (12 pent, 2 hex)",
            opus_verified=v1_pass,
            verification_doc="docs/verifications/V1_baselines_audit.md" if v1_exists else None,
            mesh_src=STRUCT_DIR / "baselines" / "weaire_phelan_cells.json",
            geom_audit=wp_audit,
            convergence_m1=[
                {"level": x["level"], "facets": x["facets"], "S_cell": x["metrics"]["S_cell"], "max_vol_err": x["max_vol_err"]}
                for x in w["linear_M1"]
            ],
            convergence_m2=[
                {"level": x["level"], "facets": x["facets"], "S_cell": x["metrics"]["S_cell"], "max_vol_err": x["max_vol_err"]}
                for x in w["quadratic_M2"]
            ],
            notes="Official Ken Brakke phelanc.fe. Opus L3 locked continuum estimate: 5.28833899 ± 1e-8; verified embedded PL upper bound: 5.288347313140 (M1 r4, 70,656 facets).",
        )

        register_structure(
            sid="kelvin",
            name="Kelvin (BCC)",
            family="BCC Bitruncated",
            category="baseline",
            space_group="Im-3m",
            n_cells=2,
            S_cell_continuum=k_s,
            S_cell_linear_ub=k_ub,
            A_sphere=k_s / sp,
            Q_iso=(36.0 * 3.141592653589793) / (k_s ** 3),
            mean_faces=14.0,
            cell_types_summary="2 × Z14 (6 quad, 8 saddle hex)",
            opus_verified=v1_pass,
            verification_doc="docs/verifications/V1_baselines_audit.md" if v1_exists else None,
            mesh_src=STRUCT_DIR / "baselines" / "kelvin_cells.json",
            geom_audit=kelvin_audit,
            convergence_m1=[
                {"level": x["level"], "facets": x["facets"], "S_cell": x["metrics"]["S_cell"], "max_vol_err": x["max_vol_err"]}
                for x in k["linear_M1"]
            ],
            convergence_m2=[
                {"level": x["level"], "facets": x["facets"], "S_cell": x["metrics"]["S_cell"], "max_vol_err": x["max_vol_err"]}
                for x in k["quadratic_M2"]
            ],
            notes="Official Ken Brakke twointor.fe. Opus L3 locked continuum estimate: 5.30627602 ± 1e-8; verified embedded PL upper bound: 5.306285973371 (M1 r5, 73,728 facets).",
        )

    # Also auto-discover any candidate benchmark files in experiments/results/candidates/*.json
    cand_dir = RESULTS_DIR / "candidates"
    if cand_dir.exists():
        for cpath in sorted(cand_dir.glob("*.json")):
            c = load_json(cpath)
            if not c or "id" not in c:
                continue
            mesh_src = ROOT / c["mesh_cells_json"] if c.get("mesh_cells_json") else None
            geom_audit = load_json(ROOT / c["geom_audit_json"]) if c.get("geom_audit_json") else None
            register_structure(
                sid=c["id"],
                name=c["name"],
                family=c.get("family", "Candidate"),
                category=c.get("category", "candidate"),
                space_group=c.get("space_group", "P1"),
                n_cells=c.get("n_cells", 0),
                S_cell_continuum=c.get("S_cell"),
                S_cell_linear_ub=c.get("S_cell_linear_ub"),
                A_sphere=c.get("A_sphere"),
                Q_iso=c.get("Q_iso"),
                mean_faces=c.get("mean_faces"),
                cell_types_summary=c.get("cell_types_summary", ""),
                opus_verified=bool(c.get("opus_verified", False)),
                verification_doc=c.get("verification_doc"),
                mesh_src=mesh_src,
                geom_audit=geom_audit,
                convergence_m1=c.get("convergence_m1"),
                convergence_m2=c.get("convergence_m2"),
                notes=c.get("notes", ""),
            )

    # Compute live KPI summary
    wp_entry = next((x for x in structures if x["id"] == "weaire_phelan"), None)
    kelvin_entry = next((x for x in structures if x["id"] == "kelvin"), None)
    candidates = [x for x in structures if x["category"] == "candidate" and x["S_cell"] is not None]
    verified_candidates = [x for x in candidates if x["opus_verified"]]
    best_candidate = min(verified_candidates, key=lambda x: x["S_cell"]) if verified_candidates else (
        min(candidates, key=lambda x: x["S_cell"]) if candidates else None
    )

    # Literature reference table from Reddy et al. (2018) arXiv:1806.01726 for context chart
    sp_const = 4.835975862049408
    literature_refs = [
        {"name": "A15 (WP)", "source": "Reddy et al. 2018 [V]", "A_sphere": 1.093541, "S_cell": 1.093541 * sp_const, "n_cells": 8, "mean_Z": 13.500},
        {"name": "sigma", "source": "Reddy et al. 2018 [V]", "A_sphere": 1.094759, "S_cell": 1.094759 * sp_const, "n_cells": 30, "mean_Z": 13.467},
        {"name": "H", "source": "Reddy et al. 2018 [V]", "A_sphere": 1.095271, "S_cell": 1.095271 * sp_const, "n_cells": 30, "mean_Z": 13.467},
        {"name": "P", "source": "Reddy et al. 2018 [V]", "A_sphere": 1.096795, "S_cell": 1.096795 * sp_const, "n_cells": 56, "mean_Z": 13.429},
        {"name": "BCC (Kelvin)", "source": "Reddy et al. 2018 [V]", "A_sphere": 1.097251, "S_cell": 1.097251 * sp_const, "n_cells": 2, "mean_Z": 14.000},
        {"name": "Z", "source": "Reddy et al. 2018 [V]", "A_sphere": 1.097376, "S_cell": 1.097376 * sp_const, "n_cells": 7, "mean_Z": 13.429},
        {"name": "delta", "source": "Reddy et al. 2018 [V]", "A_sphere": 1.097710, "S_cell": 1.097710 * sp_const, "n_cells": 56, "mean_Z": 13.429},
        {"name": "M", "source": "Reddy et al. 2018 [V]", "A_sphere": 1.099034, "S_cell": 1.099034 * sp_const, "n_cells": 52, "mean_Z": 13.385},
        {"name": "mu", "source": "Reddy et al. 2018 [V]", "A_sphere": 1.099231, "S_cell": 1.099231 * sp_const, "n_cells": 39, "mean_Z": 13.385},
        {"name": "p-sigma", "source": "Reddy et al. 2018 [V]", "A_sphere": 1.099258, "S_cell": 1.099258 * sp_const, "n_cells": 26, "mean_Z": 13.385},
        {"name": "C14", "source": "Reddy et al. 2018 [V]", "A_sphere": 1.100958, "S_cell": 1.100958 * sp_const, "n_cells": 12, "mean_Z": 13.333},
        {"name": "C15", "source": "Reddy et al. 2018 [V]", "A_sphere": 1.100958, "S_cell": 1.100958 * sp_const, "n_cells": 24, "mean_Z": 13.333},
    ]

    # Count total explored structures if search ledger exists
    search_summary = load_json(RESULTS_DIR / "search_ledger_summary.json")
    total_explored = len(structures) + (search_summary.get("total_evaluated_extra", 0) if search_summary else 0)
    total_verified = sum(1 for x in structures if x["opus_verified"])

    manifest = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "kpi": {
            "wp_baseline_S_cell": wp_entry["S_cell"] if wp_entry else None,
            "wp_baseline_linear_ub": wp_entry["S_cell_linear_ub"] if wp_entry else None,
            "wp_verified": wp_entry["opus_verified"] if wp_entry else False,
            "kelvin_baseline_S_cell": kelvin_entry["S_cell"] if kelvin_entry else None,
            "best_candidate": {
                "id": best_candidate["id"],
                "name": best_candidate["name"],
                "S_cell": best_candidate["S_cell"],
                "opus_verified": best_candidate["opus_verified"],
                "delta_vs_wp": (best_candidate["S_cell"] - wp_entry["S_cell"]) if (best_candidate and wp_entry) else None,
            } if best_candidate else None,
            "total_explored": total_explored,
            "total_cataloged": len(structures),
            "total_verified": total_verified,
        },
        "structures": structures,
        "literature_refs": literature_refs,
    }

    out_path = DASH_DATA / "manifest.json"
    out_path.write_text(json.dumps(manifest, indent=2))
    print(f"Built dashboard manifest: {out_path} ({len(structures)} structures, {total_verified} Opus-verified)")


if __name__ == "__main__":
    main()
