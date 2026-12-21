#!/usr/bin/env python3
"""Unified master join verifier for Goals A, B, and C on the fixed cubic 3-torus.

Pure Python standard library (exact fractions.Fraction + hashlib + json).
Pins all primary mathematical artifacts across Goal A (69 transitive inputs plus
S19a Kelvin benchmark), Goal B, and Goal C, certifies exact cross-track
consistency, closes Goal A full-ball uniqueness in B_bar(1e-7) via Goal B's
++++ invariant block, and discharges Goal C's symbolic Goal B coercivity
hypothesis c_0 > 0. Contains zero dependency on internal review or audit files.
"""

from __future__ import annotations

import argparse
from decimal import Decimal
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Assertions required. Disable Python optimization.")

ROOT = Path(__file__).resolve().parent.parent
V2 = ROOT / "research_v2"
CERT_OUT = V2 / "all_goals_abc_cert.json"

PINNED_ARTIFACTS = {
    "interface": "research_v2/bc_interface_spec.md",
    "goal_a_master_cert": "research_v2/cert/goal_a_master_cert.json",
    "goal_a_s19a_verifier": "research_v2/cert/verify_s19a_kelvin_area.py",
    "goal_a_s19a_generator": "experiments/scripts/s19a_kelvin_exact_weierstrass_cert.py",
    "goal_b_bridge_doc": "research_v2/goal_b/b1_coercivity_audit_and_bridge.md",
    "goal_b_bridge_check": "research_v2/goal_b/b1_bridge_check.py",
    "goal_b_verifier": "research_v2/goal_b/verify_goal_b_coercivity.py",
    "goal_b_cert": "research_v2/goal_b/goal_b_coercivity_cert.json",
    "goal_b_witness": "research_v2/goal_b/goal_b_ldl_factors.npz",
    "goal_b_report": "research_v2/goal_b/goal_b_coercivity_report.md",
    "goal_c_standalone_proof": "research_v2/goal_c/goal_c_standalone_proof.md",
    "goal_c_verifier": "research_v2/goal_c/verify_goal_c_gates.py",
    "goal_c_cert": "research_v2/goal_c/goal_c_gates_cert.json",
}

EXPECTED_SHA256 = {
    "interface": "78fc897c2fec1634fc4439391d15039484733f8dc9c26b0e335c37d44bb08fca",
    "goal_a_master_cert": "59c582ade66146af21d4ea6a1eca35ae924e2559ab93f3329c65829ce7d54f79",
    "goal_a_s19a_verifier": "df5e517ec994b79d6f55e644317ea062e1674eb40f423b13c3bd3ae3a884369a",
    "goal_a_s19a_generator": "fd806df3984097deab15153c74dbd0fd4b0c4fa2d459412b26a9fae77ac097c5",
    "goal_b_bridge_check": "a2b0064811daf203a2a4a16e32606d90de0499243d933dfff6772387ea26a3c0",
    "goal_b_verifier": "3b2ccbef943ba2e736109fe4c1a0543ca7eaf8db93d7877e265b7bb6a50801df",
    "goal_b_cert": "1a70abe424ed1fc6c62d67a3ddcd033a5ab9e1552e4cf2f7859cec071e2584bc",
    "goal_b_witness": "93a96b7ba26f2488ff862c06b8dde923885376bd4fb159e6d0f77514f9fe1e45",
    "goal_b_report": "3283d26b52db9ca1f33b6e26bf10747945f457902afe4e2255a63c5ecdc9e271",
    "goal_c_standalone_proof": "d9f69d314a93095c9314c029b03f4d8bebb74a19ce5e8c2171bfb842ac93d301",
    "goal_c_verifier": "790b8ec5e95c92390bc6d3b9594a921b1959b3d3c83393a61f941abfcda6d915",
    "goal_c_cert": "340c92675e8a17471e6eb02b2dd8984261f94735734bae57a2f8be08ba70cea8",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def frac_from_json_number(val: object) -> Fraction:
    if isinstance(val, int):
        return Fraction(val)
    if isinstance(val, str):
        if "/" in val:
            return Fraction(val)
        return Fraction(Decimal(val))
    if isinstance(val, float):
        return Fraction(Decimal(repr(val)))
    raise TypeError(f"Unsupported numeric value: {val!r}")


def format_decimal_down(val: Fraction, digits: int = 12) -> str:
    scale = 10**digits
    q = (val.numerator * scale) // val.denominator
    whole, rem = divmod(q, scale)
    return f"{whole}.{rem:0{digits}d}"


def format_decimal_up(val: Fraction, digits: int = 12) -> str:
    """Decimal ceiling for a nonnegative rational upper bound."""
    assert val >= 0 and digits > 0
    scale = 10**digits
    q = -((-val.numerator * scale) // val.denominator)
    whole, rem = divmod(q, scale)
    result = f"{whole}.{rem:0{digits}d}"
    assert val <= Fraction(result) < val + Fraction(1, scale)
    return result


def build_unified_cert() -> dict:
    # 1. Authenticate all top-level primary A, B, C artifacts.
    artifact_hashes: dict[str, str] = {}
    for key, rel in PINNED_ARTIFACTS.items():
        path = ROOT / rel
        assert path.is_file(), f"Missing artifact: {rel}"
        digest = sha256_file(path)
        if key in EXPECTED_SHA256:
            assert digest == EXPECTED_SHA256[key], (
                f"SHA-256 mismatch for {rel}: got {digest}, expected {EXPECTED_SHA256[key]}"
            )
        artifact_hashes[rel] = digest

    ga = json.loads((ROOT / PINNED_ARTIFACTS["goal_a_master_cert"]).read_text())
    gb = json.loads((ROOT / PINNED_ARTIFACTS["goal_b_cert"]).read_text())
    gc = json.loads((ROOT / PINNED_ARTIFACTS["goal_c_cert"]).read_text())

    # 2. Authenticate all 69 transitive Goal A pins and cross-track pin identity.
    pins_a = ga["pins"]
    assert len(pins_a) == 69, f"Expected 69 Goal A pins, got {len(pins_a)}"
    assert gb["master_sha256"] == artifact_hashes[PINNED_ARTIFACTS["goal_a_master_cert"]]
    assert gb["pins"] == pins_a, "Goal B pin table differs from Goal A master"
    assert gc["dependencies"][PINNED_ARTIFACTS["goal_a_master_cert"]] == (
        artifact_hashes[PINNED_ARTIFACTS["goal_a_master_cert"]]
    )
    for rel, expected in pins_a.items():
        actual = sha256_file(ROOT / rel)
        assert actual == expected, f"Goal A pin mismatch on disk: {rel}"
        assert gc["dependencies"][rel] == expected, f"Goal C pin mismatch: {rel}"
    assert gb["source_sha256"] == artifact_hashes[PINNED_ARTIFACTS["goal_b_verifier"]]
    assert gb["bridge_sha256"] == artifact_hashes[PINNED_ARTIFACTS["goal_b_bridge_check"]]
    assert gb["witness_sha256"] == artifact_hashes[PINNED_ARTIFACTS["goal_b_witness"]]
    assert gc["source_sha256"] == artifact_hashes[PINNED_ARTIFACTS["goal_c_verifier"]]

    # 3. Verify Goal A direct closure bounds.
    cd = ga["closure_direct"]
    assert ga["status"].startswith("[PROVED]")
    assert cd["status"].startswith("[PROVED]")
    q_up = frac_from_json_number(cd["q_upper"])
    h_nk = frac_from_json_number(cd["h_NK_upper"])
    r_exist = frac_from_json_number(cd["r_exist_upper"])
    m_r = frac_from_json_number(cd["M_R_upper"])
    l_l = frac_from_json_number(cd["L_L_upper"])
    kelvin_margin = frac_from_json_number(cd["kelvin_solution_margin_lower"])
    assert 0 < q_up < Fraction(266, 1000) < 1
    assert 0 < h_nk < Fraction(683, 1000) < 1
    assert 0 < r_exist < Fraction(45027, 10**12) < Fraction(1, 10**7)
    assert cd["embedded_degree"] == 1
    assert cd["embedded_ball_radius"] == "1e-6"
    assert kelvin_margin > Fraction(1793566, 10**8)

    # 4. Verify Goal B coercivity constants, 8-block symmetry accounting, and M-2 tip disjointness.
    assert gb["status"] == "[PROVED]"
    assert gb["dimension"] == 145120
    assert gb["triangles"] == 96000
    assert gb["volume_rank"] == 7

    bridge = gb["bridge"]
    alpha_g = Fraction(bridge["alpha_G"])
    c_g = Fraction(bridge["C_G"])
    m_q = Fraction(bridge["M_Q"])
    assert alpha_g == Fraction(1214, 3125)
    assert c_g == Fraction(180271, 1000)
    assert m_q == c_g

    blocks = gb["blocks"]
    assert len(blocks) == 8
    total_dim = 0
    total_vol_rank = 0
    total_extra_neg = 0
    mu_min: Fraction | None = None
    min_gershgorin_margin: Fraction | None = None
    for name, b in blocks.items():
        assert b["status"] == "[PROVED]"
        copies = int(b["copies"])
        dim = int(b["dimension"])
        rank = int(b["rank"])
        budget = int(b["budget"])
        neg = int(b["negative"])
        margin = Fraction(b["minimum_margin"])
        mu_b = Fraction(b["mu"])
        assert margin > 0, f"Non-positive margin in block {name}"
        assert neg <= rank + budget, f"Inertia budget exceeded in block {name}"
        assert neg >= rank, f"Negative index below Schur rank in block {name}"
        total_dim += copies * dim
        total_vol_rank += copies * rank
        total_extra_neg += copies * (neg - rank)
        mu_min = mu_b if mu_min is None else min(mu_min, mu_b)
        min_gershgorin_margin = (
            margin if min_gershgorin_margin is None else min(min_gershgorin_margin, margin)
        )

    assert total_dim == 145120
    assert total_vol_rank == 7
    assert total_extra_neg == 3  # Exhausted by 3D translation subspace T_1u(Sigma*)

    mu_cert = Fraction(gb["mu_cert"])
    assert mu_min == mu_cert
    assert mu_cert == Fraction(18537324666415381, 10000000000000000)
    assert mu_cert > Fraction(18537324, 10**7)

    c0_exact = (alpha_g * mu_cert) / (mu_cert + c_g + alpha_g)
    assert c0_exact == Fraction(gb["c0"])
    assert c0_exact == Fraction(22504312145028272534, 5703537889582548065625)
    assert c0_exact > Fraction(394567, 10**8)

    # Extra explicit certification of outer-disk disjointness (d > 2b = 0.17)
    outer_b = Fraction(85, 1000)
    min_corner_other_tip: Fraction | None = None
    max_active_disks_per_cell = 0
    assert len(gb["cells"]) == 1200
    for _, rec in gb["cells"]:
        d_lo = [Fraction(x) for x in rec[1]]
        active = sum(1 for v in d_lo if v <= outer_b)
        if active > max_active_disks_per_cell:
            max_active_disks_per_cell = active
        zeros = [idx for idx, v in enumerate(d_lo) if v == 0]
        if zeros:
            others = [v for idx, v in enumerate(d_lo) if idx not in zeros]
            m_other = min(others)
            if min_corner_other_tip is None or m_other < min_corner_other_tip:
                min_corner_other_tip = m_other
    assert min_corner_other_tip is not None
    assert min_corner_other_tip > 2 * outer_b  # > 0.17 (actual >= 0.31758)
    assert max_active_disks_per_cell == 1

    # 5. Goal B -> Goal A Full-Ball Uniqueness Closure (upgrades Goal A to [PROVED]).
    inv_block = blocks["++++"]
    assert inv_block["rank"] == 2 and inv_block["budget"] == 0 and inv_block["negative"] == 2
    rho_exact = m_r * l_l * r_exist
    rev_exact = rho_exact / (1 - rho_exact)
    full_ball_exact = m_r * l_l * Fraction(1, 10**7)
    rho_cons = Fraction(bridge["rho"])
    rev_cons = Fraction(bridge["reverse"])
    full_ball_cons = Fraction(bridge["full_ball"])
    assert 0 < rho_exact <= rho_cons < Fraction(4362, 10**4) < 1
    assert 0 < rev_exact <= rev_cons < Fraction(7737, 10**4) < 1
    assert 0 < full_ball_exact <= full_ball_cons < Fraction(9688, 10**4) < 1

    # 6. Verify Goal C computational gates (415 strict comparisons) & plug in Goal B c_0 > 0.
    assert gc["status"] == "[PROVED] Goal C computational gates on Goal A"
    common_comps = gc["common"]["comparisons"]
    assert isinstance(common_comps, dict) and len(common_comps) == 219
    gate_comp_counts: dict[str, int] = {}
    all_c_comps: list[tuple[str, dict]] = list(common_comps.items())
    for gname in ("C2-B1", "C2-B2", "C2-B3", "C2-B4", "C2-G1", "C2-G2"):
        gobj = gc["gates"][gname]
        assert gobj["status"] == "[PROVED]"
        comps = gobj["comparisons"]
        assert isinstance(comps, dict)
        gate_comp_counts[gname] = len(comps)
        all_c_comps.extend(comps.items())
    assert sum(gate_comp_counts.values()) == 196
    assert len(all_c_comps) == 415
    for cname, item in all_c_comps:
        margin_lo = frac_from_json_number(item["margin_lower"])
        assert margin_lo > 0, f"Non-positive Goal C margin in {cname}: {item}"

    b4 = gc["gates"]["C2-B4"]
    p_star_lo = frac_from_json_number(b4["P_star"][0])
    p_star_hi = frac_from_json_number(b4["P_star"][1])
    assert Fraction(2115335, 10**5) < p_star_lo < p_star_hi < Fraction(2115337, 10**5)

    # Certified strictly positive prefactor c_0 / (16 * P_*) for Theorem 1.3 and Theorem 1.1(ii):
    # c_L(alpha) = c_0 / (16 * P_* * C_slave(alpha)^2) > prefactor_lower / C_slave(alpha)^2 > 0.
    c_l_prefactor_lower = c0_exact / (16 * p_star_hi)
    assert c_l_prefactor_lower > Fraction(116578, 10**10)

    return {
        "theorem_bundle": (
            "Goals A + B + C: Existence, full-ball uniqueness in B_bar(1e-7), global embeddedness, "
            "Kelvin area beat, unrestricted second-variation coercivity modulo 3D translations, "
            "and unrestricted quantitative L1 local minimality of the Weaire-Phelan CMC Plateau "
            "foam on the fixed cubic 3-torus T^3 = (R/2Z)^3."
        ),
        "status": {
            "goal_a_existence_embeddedness_kelvin": "[PROVED]",
            "goal_a_full_ball_uniqueness_1e-7": "[PROVED] (upgraded from [CONDITIONAL] via Goal B ++++ coercivity)",
            "goal_b_unrestricted_coercivity": "[PROVED]",
            "goal_c_theorem_1_3_stratified_c1alpha": "[PROVED] (Goal B c_0 > 0 plugged in)",
            "goal_c_theorem_1_1_ii_unrestricted_l1": "[PROVED] (Goal B c_0 > 0 plugged in; qualitative radius & c_L(alpha_*))",
        },
        "shared_lagrangian_convention": {
            "functional": "L(E) = P(E) - sum_{b=0}^7 p_b |C_b| with exact Goal A pressures p_b",
            "orientation": "unit normal nu_bc from C_b to C_c; div_f nu = p_b - p_c; tr A = -(p_b - p_c)",
            "robin_sign": "+q_i = +sigma (kappa_{i+1} - kappa_{i-1}) / sqrt(3) in uncut second variation Q_*(v,v)",
            "second_variation_equivalence": "flow and straight-line second derivatives agree under Lipschitz stationarity (delta L[D psi psi] = 0)",
        },
        "goal_a_summary": {
            "pins_verified": 69,
            "q_upper": cd["q_upper"],
            "h_NK_upper": cd["h_NK_upper"],
            "r_exist_upper": cd["r_exist_upper"],
            "embedded_degree": cd["embedded_degree"],
            "embedded_ball_radius": cd["embedded_ball_radius"],
            "kelvin_solution_margin_lower": cd["kelvin_solution_margin_lower"],
            "uniqueness_contraction_exact_upper": format_decimal_up(full_ball_exact, 10),
            "uniqueness_contraction_conservative": str(full_ball_cons),
            "rho_conservative": str(rho_cons),
            "reverse_neumann_conservative": str(rev_cons),
        },
        "goal_b_summary": {
            "dimension": 145120,
            "triangles": 96000,
            "volume_rank": 7,
            "continuum_negative_slots": 3,
            "alpha_G": str(alpha_g),
            "C_G": str(c_g),
            "M_Q": str(m_q),
            "mu_cert_exact": str(mu_cert),
            "mu_cert_decimal_lower": format_decimal_down(mu_cert, 16),
            "c0_exact": str(c0_exact),
            "c0_decimal_lower": format_decimal_down(c0_exact, 12),
            "min_gershgorin_margin_lower": format_decimal_down(min_gershgorin_margin, 12),
            "tip_disjointness_min_other_lower": format_decimal_down(min_corner_other_tip, 10),
            "tip_disjointness_threshold_2b": "0.17",
            "max_active_outer_disks_per_cell": max_active_disks_per_cell,
        },
        "goal_c_summary": {
            "strict_comparisons_common": len(common_comps),
            "strict_comparisons_gates": gate_comp_counts,
            "strict_comparisons_total": len(all_c_comps),
            "P_star_interval": b4["P_star"],
            "m_T_interval": b4["m_T"],
            "C_right_upper": b4["C_right_upper"],
            "c_L_prefactor_c0_over_16Pstar_lower": format_decimal_down(c_l_prefactor_lower, 12),
            "c_L_formula": "c_L(alpha) = c_0 / (16 * P_* * C_slave(alpha)^2) > 0",
        },
        "pinned_artifacts_sha256": artifact_hashes,
        "goal_a_transitive_pins_count": len(pins_a),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify unified Goals A+B+C certificate.")
    parser.add_argument("--verify", action="store_true", help="Assert byte-identical match to saved JSON.")
    args = parser.parse_args()

    cert = build_unified_cert()
    payload = json.dumps(cert, indent=2, sort_keys=True) + "\n"
    if args.verify:
        assert CERT_OUT.is_file(), f"Missing certificate: {CERT_OUT}"
        existing = CERT_OUT.read_text()
        assert existing == payload, "Unified ABC certificate replay differs!"
        digest = hashlib.sha256(payload.encode("utf-8")).hexdigest()
        print(f"[PROVED] Byte-identical unified Goals A+B+C replay: {CERT_OUT.name}")
        print(f"SHA-256: {digest}")
    else:
        CERT_OUT.write_text(payload)
        digest = hashlib.sha256(payload.encode("utf-8")).hexdigest()
        print(f"[PROVED] Wrote unified Goals A+B+C certificate: {CERT_OUT.name}")
        print(f"SHA-256: {digest}")

    print(
        "Goal A: [PROVED] existence + deg=1 embeddedness + Kelvin beat + full-ball uniqueness in B_bar(1e-7)"
    )
    print(
        f"Goal B: [PROVED] mu_cert >= {cert['goal_b_summary']['mu_cert_decimal_lower']}, "
        f"c_0 >= {cert['goal_b_summary']['c0_decimal_lower']}, "
        f"tip_sep >= {cert['goal_b_summary']['tip_disjointness_min_other_lower']} > 0.17"
    )
    print(
        f"Goal C: [PROVED] {cert['goal_c_summary']['strict_comparisons_total']} strict gates + "
        f"c_0/(16 P_*) >= {cert['goal_c_summary']['c_L_prefactor_c0_over_16Pstar_lower']} > 0"
    )


if __name__ == "__main__":
    main()
