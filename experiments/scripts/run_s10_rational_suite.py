#!/usr/bin/env python3
"""
Spec S10 Part 2 (G10.2) — Run Pure-Rational [P] Space-Partition & Upper-Bound Certifier
Across All Four Headline Benchmarks in Parallel:
  1. Weaire-Phelan (A15, N=8) — r3 AND r4
  2. Kelvin (BCC, N=2) — r3
  3. Stress-Free N12_f13_0 (N=12, P-1) — r3
  4. Independent P42a Reconstruction (N=14, C2/c) — r3

Exports exact rational witness bundles (.json.gz) to structures/certificates/ so
Opus V4A can independently audit the exact rational partitions from scratch.
"""
from __future__ import annotations

import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))

from certify_rational_pl_foam import certify_dmp_exact_rational

RESULTS_DIR = ROOT / "experiments" / "results"
CERT_DIR = ROOT / "structures" / "certificates"


def _run_one(item):
    label, dmp_rel, cert_name = item
    dmp_p = ROOT / dmp_rel
    cert_gz = CERT_DIR / f"{cert_name}.json.gz"
    res = certify_dmp_exact_rational(dmp_p, quant_den=10**9, mpmath_check=True, export_cert_gz=cert_gz)
    res["benchmark_label"] = label
    print(
        f"  [CERT DONE] {label:32s} PASS={res['exact_rational_certificate_PASS']} "
        f"S_PL_UB={res['S10_L1_pure_rational_upper_bound']['S_PL_upper_bound_exact_float15']} "
        f"pairs={res['S10_B_space_partition_proof']['exact_rational_pairs_tested']} "
        f"isect={res['S10_B_space_partition_proof']['exact_improper_intersections']} "
        f"t={res['timing_sec']['total']}s",
        flush=True,
    )
    return label, res


def main():
    t0 = time.time()
    CERT_DIR.mkdir(parents=True, exist_ok=True)
    jobs = [
        ("kelvin_r3", "structures/baselines/dumps/kelvin_M1_r3.dmp", "kelvin_r3_exact_rational_cert"),
        ("kelvin_r5", "structures/baselines/dumps/kelvin_M1_r5.dmp", "kelvin_r5_exact_rational_cert"),
        ("weaire_phelan_r3", "structures/baselines/dumps/weaire_phelan_M1_r3.dmp", "weaire_phelan_r3_exact_rational_cert"),
        ("s10_N12_f13_0_stressfree_r3", "structures/candidates/dumps/s10_N12_f13_0_stressfree_r3.dmp", "s10_N12_f13_0_stressfree_r3_exact_rational_cert"),
        ("s6_P42a_curvedopt_r3", "structures/candidates/dumps/s6_P42a_curvedopt_r3.dmp", "s6_P42a_curvedopt_r3_exact_rational_cert"),
        ("weaire_phelan_r4", "structures/baselines/dumps/weaire_phelan_M1_r4.dmp", "weaire_phelan_r4_exact_rational_cert"),
    ]
    print(f"=== Spec S10 Part 2: Running Pure-Rational [P] Certifier across {len(jobs)} dumps in parallel ===", flush=True)
    results = {}
    with mp.Pool(processes=min(6, len(jobs))) as pool:
        for label, res in pool.imap_unordered(_run_one, jobs):
            results[label] = res

    ordered = {label: results[label] for label, _, _ in jobs}
    all_pass = all(r["exact_rational_certificate_PASS"] for r in ordered.values())
    out = {
        "spec_id": "S10_part2_pure_rational_certificates",
        "elapsed_sec": round(time.time() - t0, 2),
        "all_benchmarks_PASS": all_pass,
        "S10_C_proposition_separation_note": (
            "Proposition I ([P] Theorem): exact unit-volume, gap-free, overlap-free periodic PL "
            "partition of R^3 with total area strictly <= S_PL_upper_bound_rational proved in pure "
            "fractions.Fraction integer arithmetic. Proposition II ([V]): continuum p4/r3 limits "
            "and Ritz local stability. Proposition III ([V]): comparative rankings (e.g. N12 < P42a) "
            "remain [V] because no rigorous continuum lower bound exists for P42a or WP."
        ),
        "certificates": ordered,
    }
    out_path = RESULTS_DIR / "S10_part2_rational_certificates.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\n=== ALL S10 PART 2 CERTIFICATES COMPLETE (all_pass={all_pass}) in {time.time()-t0:.1f}s -> {out_path} ===", flush=True)


if __name__ == "__main__":
    main()
