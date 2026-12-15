#!/usr/bin/env python3
"""
Unidirectional SSOT Macro & Constant Generator for Project Kelvin — Paper 3.

Reads ONLY the frozen interval-arithmetic JSON certificates in experiments/results/
using exact Decimal parsing (parse_float=Decimal, zero IEEE-754 float re-rounding)
and emits:
  - paper3/generated/pub_macros.tex
  - paper3/generated/ssot_constants.json

Directional rounding invariant:
  - Every lower bound uses Decimal(..., rounding=ROUND_FLOOR).
  - Every upper bound uses Decimal(..., rounding=ROUND_CEILING).
  - Exact integers or defined exact rational parameters use exact Decimal representation.
"""
from __future__ import annotations

import hashlib
import json
import re
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, getcontext
from fractions import Fraction
from pathlib import Path
from typing import Any

getcontext().prec = 80

ROOT = Path(__file__).resolve().parents[2]
RESULTS_DIR = ROOT / "experiments" / "results"
OUT_DIR = ROOT / "paper3" / "generated"
MACROS_TEX = OUT_DIR / "pub_macros.tex"
CONSTANTS_JSON = OUT_DIR / "ssot_constants.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_decimal_json(filename: str) -> tuple[dict[str, Any], str]:
    path = RESULTS_DIR / filename
    if not path.exists():
        raise FileNotFoundError(f"Missing frozen certificate: {path}")
    digest = sha256_file(path)
    data = json.loads(path.read_text(encoding="utf-8"), parse_float=Decimal)
    return data, digest


def to_dec(val: Any) -> Decimal:
    if isinstance(val, Decimal):
        return val
    if isinstance(val, (int, str)):
        return Decimal(str(val))
    raise TypeError(f"Refusing binary float conversion for {val!r} ({type(val)})")


def fmt_floor(val: Any, decimals: int) -> str:
    d = to_dec(val)
    q = Decimal(1) if decimals == 0 else Decimal(f"1e-{decimals}")
    out = d.quantize(q, rounding=ROUND_FLOOR)
    assert out <= d, f"Directional floor violation: {out} > {d}"
    return f"{out:.{decimals}f}"


def fmt_ceil(val: Any, decimals: int) -> str:
    d = to_dec(val)
    q = Decimal(1) if decimals == 0 else Decimal(f"1e-{decimals}")
    out = d.quantize(q, rounding=ROUND_CEILING)
    assert out >= d, f"Directional ceiling violation: {out} < {d}"
    return f"{out:.{decimals}f}"


def fmt_sci_floor(val: Any, mantissa_decimals: int) -> tuple[str, str]:
    """Return (plain_decimal_str, latex_sci_str) rounded strictly DOWNWARD."""
    d = to_dec(val)
    assert d > 0
    exp = d.adjusted()
    scaled = d * (Decimal(10) ** (-exp))
    q = Decimal(f"1e-{mantissa_decimals}")
    m_lo = scaled.quantize(q, rounding=ROUND_FLOOR)
    reconstructed = m_lo * (Decimal(10) ** exp)
    assert reconstructed <= d, f"Directional sci-floor violation: {reconstructed} > {d}"
    latex = rf"{m_lo:.{mantissa_decimals}f} \times 10^{{{exp}}}"
    return str(reconstructed), latex


def fmt_sci_ceil(val: Any, mantissa_decimals: int) -> tuple[str, str]:
    """Return (plain_decimal_str, latex_sci_str) rounded strictly UPWARD."""
    d = to_dec(val)
    assert d > 0
    exp = d.adjusted()
    scaled = d * (Decimal(10) ** (-exp))
    q = Decimal(f"1e-{mantissa_decimals}")
    m_up = scaled.quantize(q, rounding=ROUND_CEILING)
    if m_up >= Decimal(10):
        m_up = (m_up / Decimal(10)).quantize(q, rounding=ROUND_CEILING)
        exp += 1
    reconstructed = m_up * (Decimal(10) ** exp)
    assert reconstructed >= d, f"Directional sci-ceil violation: {reconstructed} < {d}"
    latex = rf"{m_up:.{mantissa_decimals}f} \times 10^{{{exp}}}"
    return str(reconstructed), latex


def fmt_sci_nearest_diag(val: Any, mantissa_decimals: int) -> str:
    """Format diagnostic/corroboration floating-point value in LaTeX scientific notation."""
    d = to_dec(val)
    if d == 0:
        return "0"
    sign = "-" if d < 0 else ""
    ad = abs(d)
    exp = ad.adjusted()
    scaled = ad * (Decimal(10) ** (-exp))
    q = Decimal(f"1e-{mantissa_decimals}")
    m = scaled.quantize(q)
    return rf"{sign}{m:.{mantissa_decimals}f} \times 10^{{{exp}}}"


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    c19a, sha_19a = load_decimal_json("S19a_kelvin_weierstrass_cert.json")
    c20v2_2a, sha_20v2_2a = load_decimal_json("S20v2_gate20a2a_surrogate_certificate.json")
    c20v4_supp, sha_20v4_supp = load_decimal_json("S20v4_gate20a2a_supplement_certificate.json")
    c21_2b, sha_21_2b = load_decimal_json("S21_gate20a2b_inverse_certificate.json")
    c21_2c, sha_21_2c = load_decimal_json("S21_gate20a2c_theorem20a_certificate.json")
    c21_20b, sha_21_20b = load_decimal_json("S21_gate20b_theorem20b_certificate.json")
    c21_s0, sha_21_s0 = load_decimal_json("S21_stage0_certificate.json")
    c22_s1, sha_22_s1 = load_decimal_json("S22_stage1_certificate.json")
    c23_s23, sha_23_s23 = load_decimal_json("S23_stage2_3_certificate.json")

    assert c20v2_2a["status"] == "PASS"
    assert c20v4_supp["status"] == "PASS"
    assert c21_2b["status"] == "PASS"
    assert c21_2c["status"] == "PASS"
    assert c21_20b["status"] == "PASS"
    assert c21_s0["status"] == "PASS"
    assert c22_s1["status"] == "PASS"
    assert c23_s23["status"] == "PASS"

    # Cross-check SHA-256 chain consistency across certificates (including 15-file S23 chain)
    assert c20v4_supp["input_sha256"]["gate20a2a_bulk_certificate"] == sha_20v2_2a
    assert c21_2b["input_sha256"]["gate20a2a_certificate"] == sha_20v2_2a
    assert c21_2b["input_sha256"]["gate20a2a_supplement_certificate"] == sha_20v4_supp
    assert c21_2c["input_sha256"]["gate20a2a_certificate"] == sha_20v2_2a
    assert c21_2c["input_sha256"]["gate20a2a_supplement_certificate"] == sha_20v4_supp
    assert c21_2c["input_sha256"]["gate20a2b_certificate"] == sha_21_2b
    assert c21_20b["input_sha256"]["gate20a2c_certificate"] == sha_21_2c
    assert c21_s0["input_sha256"]["s21_gate20b_certificate"] == sha_21_20b
    assert c22_s1["frozen_s21_sha256_verified"]["s21_gate20a2b_certificate"] == sha_21_2b
    assert c22_s1["frozen_s21_sha256_verified"]["s21_gate20a2c_certificate"] == sha_21_2c
    assert c22_s1["frozen_s21_sha256_verified"]["s21_gate20b_certificate"] == sha_21_20b
    assert c22_s1["frozen_s21_sha256_verified"]["s21_stage0_certificate"] == sha_21_s0

    p23 = c23_s23["pinned_sha256_verified"]
    assert len(p23) == 15
    assert p23["s20v2_gate20a2a_certificate"] == sha_20v2_2a
    assert p23["s20v4_gate20a2a_supplement_certificate"] == sha_20v4_supp
    assert p23["s21_gate20a2b_certificate"] == sha_21_2b
    assert p23["s21_gate20a2c_certificate"] == sha_21_2c
    assert p23["s21_gate20b_certificate"] == sha_21_20b
    assert p23["s21_stage0_certificate"] == sha_21_s0
    assert p23["s22_stage1_certificate"] == sha_22_s1
    assert p23["surrogate_json"] == sha256_file(ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_surrogate.json")
    assert p23["ltps_json"] == sha256_file(ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_ltps.json")
    assert p23["s21_analytic_proof_md"] == sha256_file(ROOT / "docs" / "proofs" / "S21_analytic_S1_S3_S8_and_LM2017_gap.md")
    assert p23["s22_stage1_proof_md"] == sha256_file(ROOT / "docs" / "proofs" / "S22_stage1_nonlinear_local_minimality_proof.md")
    assert p23["c99_dd_iv_core_h"] == sha256_file(ROOT / "experiments" / "scripts" / "dd_iv_core.h")
    assert p23["c99_s20v2_t2d_tm_h"] == sha256_file(ROOT / "experiments" / "scripts" / "s20v2_t2d_tm.h")
    assert p23["c99_s20v2_gate20a2a_iv_core_c"] == sha256_file(ROOT / "experiments" / "scripts" / "s20v2_gate20a2a_iv_core.c")
    assert p23["c99_s20v2_coons_fem_iv_c"] == sha256_file(ROOT / "experiments" / "scripts" / "s20v2_coons_fem_iv.c")

    obs20a = c21_2c["theorem_20a_observables"]
    tnc20a = c21_2c["two_norm_contraction_closure"]
    s8 = c21_20b["s8_h1_coercivity_and_continuity"]
    stab = c21_20b["stability_certification"]
    b_geom = c22_s1["gate_s22_b_interval_geometry_true_sigma_star"]
    b1 = b_geom["B1_planar_corner_angles"]
    b2 = b_geom["B2_edge_chord_transversality"]
    b3 = b_geom["B3_vertex_gram_positivity"]
    b4 = b_geom["B4_face_slope_T1u_mass_and_flux_basis"]
    d_nl = c22_s1["gate_s22_d_intact_T3_nonlinear_crosscheck"]

    # Verify Kelvin reference lower bound matches S19a certificate
    kelvin_lo_19a = to_dec(c19a["gate_19A_1"]["S_cell_iv"][0])
    kelvin_hi_19a = to_dec(c19a["gate_19A_1"]["S_cell_iv"][1])
    kelvin_lo_ref = to_dec(obs20a["S_cell_star"]["kelvin_curved_lo_ref"])
    assert kelvin_lo_19a == kelvin_lo_ref

    s_cell_lo = to_dec(obs20a["S_cell_star"]["lo"])
    s_cell_hi = to_dec(obs20a["S_cell_star"]["hi"])
    s_cell_width = s_cell_hi - s_cell_lo
    s_kelvin_sep = kelvin_lo_19a - s_cell_hi
    assert s_kelvin_sep >= to_dec(obs20a["S_cell_star"]["separation_below_kelvin_lb"]) - Decimal("1e-24")

    c0_raw = to_dec(s8["c0_H1_coercivity_lb"])
    cnl_raw = c0_raw / Decimal(4)
    mq_raw = to_dec(s8["M_Q_continuity_ub"])

    records: list[dict[str, Any]] = []

    def add_const(
        macro: str,
        value_tex: str,
        direction: str,
        raw_value: Any,
        source_cert: str,
        json_path: str,
        description: str,
    ) -> None:
        if not re.fullmatch(r"[A-Za-z]+", macro):
            raise ValueError(f"TeX macro name must contain letters only: {macro}")
        records.append(
            {
                "macro": f"\\{macro}",
                "name": macro,
                "value_tex": value_tex,
                "direction": direction,
                "raw_value": str(raw_value),
                "source_certificate": source_cert,
                "json_path": json_path,
                "description": description,
            }
        )

    # --- 1. Combinatorial & Topological Integers (Exact) ---
    add_const("PubConstNumCells", str(int(stab["n_cells_T3"])), "exact", stab["n_cells_T3"],
              "S21_gate20b_theorem20b_certificate.json", "stability_certification.n_cells_T3",
              "Number of equal-volume chambers in the periodic A15 fundamental torus")
    add_const("PubConstNumFaces", str(int(stab["n_faces_T3"])), "exact", stab["n_faces_T3"],
              "S21_gate20b_theorem20b_certificate.json", "stability_certification.n_faces_T3",
              "Number of smooth open CMC faces on T^3")
    n_edges_exact = int(b2["n_edges_T3"])
    assert n_edges_exact == 92
    add_const("PubConstNumEdges", str(n_edges_exact), "exact", n_edges_exact,
              "S22_stage1_certificate.json",
              "gate_s22_b_interval_geometry_true_sigma_star.B2_edge_chord_transversality.n_edges_T3",
              "Number of smooth open 120-degree triple-junction curves on T^3")
    add_const("PubConstNumVerts", str(int(c21_2c["diffeo_frame_geometry"]["n_24k"] + c21_2c["diffeo_frame_geometry"]["n_16i"] + c21_2c["diffeo_frame_geometry"]["n_6d"])),
              "exact", 46, "S21_gate20a2c_theorem20a_certificate.json", "diffeo_frame_geometry",
              "Number of tetrahedral K_4 vertices on T^3 (24 + 16 + 6)")
    add_const("PubConstNumPatches", str(int(d_nl["n_patches_T3"])), "exact", d_nl["n_patches_T3"],
              "S22_stage1_certificate.json", "gate_s22_d_intact_T3_nonlinear_crosscheck.n_patches_T3",
              "Number of fundamental Coons patches stamped onto T^3")
    add_const("PubConstNumTriangles", f"{int(stab['n_triangles_T3']):,}".replace(",", "{,}"), "exact",
              stab["n_triangles_T3"], "S21_gate20b_theorem20b_certificate.json",
              "stability_certification.n_triangles_T3", "Total finite-element triangles on intact T^3")
    add_const("PubConstNumCoupledDofs", f"{int(stab['n_coupled_dofs_T3']):,}".replace(",", "{,}"), "exact",
              stab["n_coupled_dofs_T3"], "S21_gate20b_theorem20b_certificate.json",
              "stability_certification.n_coupled_dofs_T3", "Total coupled Crouzeix-Raviart DOFs on intact T^3")
    add_const("PubConstActiveVolConstraints", str(int(stab["total_vol_constraints_active"])), "exact",
              stab["total_vol_constraints_active"], "S21_gate20b_theorem20b_certificate.json",
              "stability_certification.total_vol_constraints_active", "Number of independent zero-sum cell-volume constraints")
    add_const("PubConstTotalNegPivots", str(int(stab["total_neg_pivots_T3"])), "exact",
              stab["total_neg_pivots_T3"], "S21_gate20b_theorem20b_certificate.json",
              "stability_certification.total_neg_pivots_T3", "Total certified negative pivots below spectral threshold on T^3")

    # --- 2. Theorem 1.1: Existence, Area Enclosure, Kelvin Comparison, Contraction ---
    add_const("PubConstScellLo", fmt_floor(s_cell_lo, 16), "lower", s_cell_lo,
              "S21_gate20a2c_theorem20a_certificate.json", "theorem_20a_observables.S_cell_star.lo",
              "Certified curved Weaire-Phelan specific cell area lower bound (16 decimals, floor)")
    add_const("PubConstScellHi", fmt_ceil(s_cell_hi, 16), "upper", s_cell_hi,
              "S21_gate20a2c_theorem20a_certificate.json", "theorem_20a_observables.S_cell_star.hi",
              "Certified curved Weaire-Phelan specific cell area upper bound (16 decimals, ceiling)")
    add_const("PubConstScellLoTen", fmt_floor(s_cell_lo, 10), "lower", s_cell_lo,
              "S21_gate20a2c_theorem20a_certificate.json", "theorem_20a_observables.S_cell_star.lo",
              "Certified curved Weaire-Phelan specific cell area lower bound (10 decimals, floor)")
    add_const("PubConstScellHiTen", fmt_ceil(s_cell_hi, 10), "upper", s_cell_hi,
              "S21_gate20a2c_theorem20a_certificate.json", "theorem_20a_observables.S_cell_star.hi",
              "Certified curved Weaire-Phelan specific cell area upper bound (10 decimals, ceiling)")
    _, scell_w_sci = fmt_sci_ceil(s_cell_width, 4)
    add_const("PubConstScellWidthSciHi", scell_w_sci, "upper", s_cell_width,
              "S21_gate20a2c_theorem20a_certificate.json", "theorem_20a_observables.S_cell_star.width_ub",
              "Certified interval width upper bound for S_cell^*")
    add_const("PubConstATorusLo", fmt_floor(Decimal(4) * s_cell_lo, 16), "lower", Decimal(4) * s_cell_lo,
              "S21_gate20a2c_theorem20a_certificate.json", "4 * theorem_20a_observables.S_cell_star.lo",
              "Certified total torus interfacial area lower bound A(Sigma^*) = 4 S_cell^*")
    add_const("PubConstATorusHi", fmt_ceil(Decimal(4) * s_cell_hi, 16), "upper", Decimal(4) * s_cell_hi,
              "S21_gate20a2c_theorem20a_certificate.json", "4 * theorem_20a_observables.S_cell_star.hi",
              "Certified total torus interfacial area upper bound A(Sigma^*) = 4 S_cell^*")
    add_const("PubConstATorusLoEight", fmt_floor(Decimal(4) * s_cell_lo, 8), "lower", Decimal(4) * s_cell_lo,
              "S21_gate20a2c_theorem20a_certificate.json", "4 * theorem_20a_observables.S_cell_star.lo",
              "Certified total torus interfacial area lower bound (8 decimals, floor)")
    add_const("PubConstATorusHiEight", fmt_ceil(Decimal(4) * s_cell_hi, 8), "upper", Decimal(4) * s_cell_hi,
              "S21_gate20a2c_theorem20a_certificate.json", "4 * theorem_20a_observables.S_cell_star.hi",
              "Certified total torus interfacial area upper bound (8 decimals, ceiling)")

    add_const("PubConstSKelvinLo", fmt_floor(kelvin_lo_19a, 16), "lower", kelvin_lo_19a,
              "S19a_kelvin_weierstrass_cert.json", "gate_19A_1.S_cell_iv[0]",
              "Certified curved BCC Kelvin cell area lower bound (16 decimals, floor)")
    add_const("PubConstSKelvinHi", fmt_ceil(kelvin_hi_19a, 16), "upper", kelvin_hi_19a,
              "S19a_kelvin_weierstrass_cert.json", "gate_19A_1.S_cell_iv[1]",
              "Certified curved BCC Kelvin cell area upper bound (16 decimals, ceiling)")
    add_const("PubConstSKelvinLoTen", fmt_floor(kelvin_lo_19a, 10), "lower", kelvin_lo_19a,
              "S19a_kelvin_weierstrass_cert.json", "gate_19A_1.S_cell_iv[0]",
              "Certified curved BCC Kelvin cell area lower bound (10 decimals, floor)")
    add_const("PubConstSKelvinHiTen", fmt_ceil(kelvin_hi_19a, 10), "upper", kelvin_hi_19a,
              "S19a_kelvin_weierstrass_cert.json", "gate_19A_1.S_cell_iv[1]",
              "Certified curved BCC Kelvin cell area upper bound (10 decimals, ceiling)")
    add_const("PubConstSKelvinSepLo", fmt_floor(s_kelvin_sep, 8), "lower", s_kelvin_sep,
              "S21_gate20a2c_theorem20a_certificate.json", "theorem_20a_observables.S_cell_star.separation_below_kelvin_lb",
              "Certified strict area reduction S_Kelvin^* - S_cell^* lower bound (floor)")

    add_const("PubConstDpStarLo", fmt_floor(obs20a["dp_star"]["lo"], 16), "lower", obs20a["dp_star"]["lo"],
              "S21_gate20a2c_theorem20a_certificate.json", "theorem_20a_observables.dp_star.lo",
              "Certified Z_12-to-Z_14 equilibrium pressure jump Delta p^* lower bound")
    add_const("PubConstDpStarHi", fmt_ceil(obs20a["dp_star"]["hi"], 16), "upper", obs20a["dp_star"]["hi"],
              "S21_gate20a2c_theorem20a_certificate.json", "theorem_20a_observables.dp_star.hi",
              "Certified Z_12-to-Z_14 equilibrium pressure jump Delta p^* upper bound")
    add_const("PubConstDpStarLoTen", fmt_floor(obs20a["dp_star"]["lo"], 10), "lower", obs20a["dp_star"]["lo"],
              "S21_gate20a2c_theorem20a_certificate.json", "theorem_20a_observables.dp_star.lo",
              "Certified equilibrium pressure jump lower bound (10 decimals, floor)")
    add_const("PubConstDpStarHiTen", fmt_ceil(obs20a["dp_star"]["hi"], 10), "upper", obs20a["dp_star"]["hi"],
              "S21_gate20a2c_theorem20a_certificate.json", "theorem_20a_observables.dp_star.hi",
              "Certified equilibrium pressure jump upper bound (10 decimals, ceiling)")

    add_const("PubConstQThreeWHi", fmt_ceil(tnc20a["q3_W_ub"], 6), "upper", tnc20a["q3_W_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "two_norm_contraction_closure.q3_W_ub",
              "Two-norm Kondratiev Newton-Kantorovich contraction factor upper bound q_{3,W}")
    _, r3_sci = fmt_sci_ceil(tnc20a["r3_ub"], 4)
    add_const("PubConstRThreeSciHi", r3_sci, "upper", tnc20a["r3_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "two_norm_contraction_closure.r3_ub",
              "Two-norm Kondratiev contraction ball radius r_3 upper bound")
    _, eta4_sci = fmt_sci_ceil(tnc20a["eta4_high_ub"], 4)
    add_const("PubConstEtaFourSciHi", eta4_sci, "upper", tnc20a["eta4_high_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "two_norm_contraction_closure.eta4_high_ub",
              "Higher-regularity contraction parameter eta_{4,high} upper bound")
    _, r4_sci = fmt_sci_ceil(tnc20a["R4_ub"], 4)
    add_const("PubConstRFourSciHi", r4_sci, "upper", tnc20a["R4_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "two_norm_contraction_closure.R4_ub",
              "Higher-regularity ball radius R_4 upper bound")
    add_const("PubConstMZeroThreeSixHi", fmt_ceil(obs20a["true_corner_constants"]["M036_star_ub"], 10), "upper",
              obs20a["true_corner_constants"]["M036_star_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "theorem_20a_observables.true_corner_constants.M036_star_ub",
              "Certified weighted Hessian bound r_{2D}^{0.36} ||D^2 h_f^*||_F <= M_{0.36}^*")

    # Existence contraction & linearized A_{1g} inverse constants (Appendix A.1)
    a1g_cert = c21_2b["a1g_coercivity_fe_upward"]
    nl20a = c21_2c["explicit_nonlinear_constants"]
    add_const("PubConstLambdaOneAOnegLo", fmt_floor(a1g_cert["lambda_1_cert_lb"], 0), "lower",
              a1g_cert["lambda_1_cert_lb"],
              "S21_gate20a2b_inverse_certificate.json", "a1g_coercivity_fe_upward.lambda_1_cert_lb",
              "Certified A_{1g} volume-constrained L^2 spectral gap lower bound lambda_{1,A1g}")
    add_const("PubConstAlphaOneAOnegLo", fmt_floor(a1g_cert["alpha_1_cert_lb"], 3), "lower",
              a1g_cert["alpha_1_cert_lb"],
              "S21_gate20a2b_inverse_certificate.json", "a1g_coercivity_fe_upward.alpha_1_cert_lb",
              "Certified A_{1g} volume-constrained H^1 coercivity lower bound alpha_{1,A1g}")
    _, y03_sci = fmt_sci_ceil(tnc20a["Y0_3_ub"], 4)
    add_const("PubConstYZeroThreeSciHi", y03_sci, "upper", tnc20a["Y0_3_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "two_norm_contraction_closure.Y0_3_ub",
              "Surrogate residual Y_0^{(3)} upper bound in Y_3")
    _, y04_sci = fmt_sci_ceil(tnc20a["Y0_4_ub"], 4)
    add_const("PubConstYZeroFourSciHi", y04_sci, "upper", tnc20a["Y0_4_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "two_norm_contraction_closure.Y0_4_ub",
              "Surrogate residual Y_0^{(4)} upper bound in Y_4")
    add_const("PubConstKThreeWHi", fmt_ceil(tnc20a["K3_W_ub"], 2), "upper", tnc20a["K3_W_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "two_norm_contraction_closure.K3_W_ub",
              "Certified linearized A_{1g} inverse operator norm K_{3,W} upper bound")
    add_const("PubConstKFourHighHi", fmt_ceil(tnc20a["K4_high_ub"], 3), "upper", tnc20a["K4_high_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "two_norm_contraction_closure.K4_high_ub",
              "Graded Garding high-order homogeneous inverse factor K_{4,high} upper bound")
    add_const("PubConstKFourHighDirHi", fmt_ceil(tnc20a["K4_high_with_dir_ub"], 2), "upper",
              tnc20a["K4_high_with_dir_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "two_norm_contraction_closure.K4_high_with_dir_ub",
              "Graded Garding high-order Dirichlet-lift inverse factor K_{4,high,dir} upper bound")
    add_const("PubConstKFourMidHi", fmt_ceil(tnc20a["K4_mid_ub"], 2), "upper", tnc20a["K4_mid_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "two_norm_contraction_closure.K4_mid_ub",
              "Graded Garding intermediate Y_3 factor K_{4,mid} upper bound")
    add_const("PubConstCFourThreeHi", fmt_ceil(tnc20a["C43_ub"], 2), "upper", tnc20a["C43_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "two_norm_contraction_closure.C43_ub",
              "Graded Garding X_{3,W}-to-X_{4,W} lower-order coupling constant C_{4,3} upper bound")

    # Stage-2 C_{4,3} channel-split conjugate Garding transfer & tame Neumann lift constants (Appendix A.1)
    s2_c43 = c21_2b["stage2_c43_remediation_cert"]
    assert s2_c43["c4_knot_continuity_verified"] is True
    _, r4_d5_dh_sci = fmt_sci_ceil(s2_c43["r4_D5_dh_ub"], 4)
    add_const("PubConstRFourDFiveDhUb", r4_d5_dh_sci, "upper", s2_c43["r4_D5_dh_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.r4_D5_dh_ub",
              "Piecewise-ring W^{5,infty} smooth-frame difference bound sup_{[2e-4, 0.065]} r^4 |D^5 delta_h|_F")
    _, e4_top_sci = fmt_sci_ceil(s2_c43["e_4_ub"], 4)
    add_const("PubConstEFrameFourTopUb", e4_top_sci, "upper", s2_c43["e_4_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.e_4_ub",
              "Top-order X_{4,W} -> X_{4,W} tame coefficient e_4 of smooth-frame operator E_frame")
    add_const("PubConstEFrameFourThreeUb", fmt_ceil(s2_c43["e_43_ub"], 4), "upper", s2_c43["e_43_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.e_43_ub",
              "Lower-order X_{3,W} -> X_{4,W} tame Leibniz coefficient e_{4,3} of smooth-frame operator E_frame")
    _, ar_nd_sci = fmt_sci_ceil(s2_c43["a_R_nd_ub"], 4)
    add_const("PubConstARNdUb", ar_nd_sci, "upper", s2_c43["a_R_nd_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.a_R_nd_ub",
              "Channel-split non-Dirichlet Y_4 top-order tame coefficient a_{R,nd} of delta R_res")
    add_const("PubConstBRNdUb", fmt_ceil(s2_c43["b_R_nd_ub"], 4), "upper", s2_c43["b_R_nd_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.b_R_nd_ub",
              "Channel-split non-Dirichlet Y_4 lower-order X_{3,W} tame coefficient b_{R,nd} of delta R_res")
    _, ar_dir_sci = fmt_sci_ceil(s2_c43["a_R_dir_ub"], 4)
    add_const("PubConstARDirUb", ar_dir_sci, "upper", s2_c43["a_R_dir_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.a_R_dir_ub",
              "Channel-split Dirichlet Y_{4,dir}(inc48) top-order tame coefficient a_{R,dir} of delta R_res")
    _, br_dir_sci = fmt_sci_ceil(s2_c43["b_R_dir_ub"], 4)
    add_const("PubConstBRDirUb", br_dir_sci, "upper", s2_c43["b_R_dir_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.b_R_dir_ub",
              "Channel-split Dirichlet Y_{4,dir}(inc48) lower-order X_{3,W} tame coefficient b_{R,dir} of delta R_res")
    _, at_lift_sci = fmt_sci_ceil(s2_c43["a_T_neumann_lift_ub"], 4)
    add_const("PubConstATNeumannLiftUb", at_lift_sci, "upper", s2_c43["a_T_neumann_lift_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.a_T_neumann_lift_ub",
              "Two-level tame Neumann series X_{4,W} contraction rate a_T = (K_{4,high}^0 a_{R,nd} + K_{4,dir}^0 a_{R,dir})/(1 - e_4)")
    add_const("PubConstDConjFourLb", fmt_floor(s2_c43["d_conj_4_lb"], 9), "lower", s2_c43["d_conj_4_lb"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.d_conj_4_lb",
              "Stage-2 conjugate Garding absorption denominator lower bound d = 1 - e_4 - K_{4,high}^0 a_{R,nd} - K_{4,dir}^0 a_{R,dir}")
    add_const("PubConstKFourHighRawUb", fmt_ceil(s2_c43["K4_high_hom_raw_ub"], 3), "upper", s2_c43["K4_high_hom_raw_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.K4_high_hom_raw_ub",
              "Frozen-L_0 homogeneous Stage-2 high-order Garding factor K_{4,high,raw} upper bound")
    add_const("PubConstKFourHighDirRawUb", fmt_ceil(s2_c43["K4_high_dir_raw_ub"], 2), "upper", s2_c43["K4_high_dir_raw_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.K4_high_dir_raw_ub",
              "Frozen-L_0 Dirichlet-lift Stage-2 high-order Garding factor K_{4,high,dir,raw} upper bound")
    add_const("PubConstKFourMidRawUb", fmt_ceil(s2_c43["K4_mid_raw_ub"], 2), "upper", s2_c43["K4_mid_raw_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.K4_mid_raw_ub",
              "Frozen-L_0 Stage-2 intermediate Y_3 Garding factor K_{4,mid,raw} upper bound")
    add_const("PubConstCFourThreeRawUb", fmt_ceil(s2_c43["C43_raw_ub"], 2), "upper", s2_c43["C43_raw_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.C43_raw_ub",
              "Frozen-L_0 Stage-2 X_{3,W}-to-X_{4,W} coupling constant C_{4,3,raw} upper bound")
    add_const("PubConstCFourThreeDeltaUb", fmt_ceil(s2_c43["C43_delta_ub"], 2), "upper", s2_c43["C43_delta_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.C43_delta_ub",
              "Conjugate smooth-frame & residual lower-order increment Delta C_{4,3} upper bound")
    add_const("PubConstCFourThreeUb", fmt_ceil(s2_c43["C43_ub"], 2), "upper", s2_c43["C43_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.C43_ub",
              "Transferred DF(0) Stage-2 X_{3,W}-to-X_{4,W} coupling constant C_{4,3} upper bound")
    _, e5_inc48_sci = fmt_sci_ceil(s2_c43["e5_inc48_ub"], 3)
    add_const("PubConstEFiveIncFourEightUb", e5_inc48_sci, "upper", s2_c43["e5_inc48_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.e5_inc48_ub",
              "Certified K=5 edge arclength residual norm sqrt(e_5(inc48)) upper bound")
    _, e4_ang48_sci = fmt_sci_ceil(s2_c43["e4_ang48_ub"], 3)
    add_const("PubConstEFourAngFourEightUb", e4_ang48_sci, "upper", s2_c43["e4_ang48_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.e4_ang48_ub",
              "Certified K=5 edge arclength residual norm sqrt(e_4(ang48)) upper bound")
    _, r_int_j3_f1_sci = fmt_sci_ceil(s2_c43["R_int_j3_rho125_f1_ub"], 3)
    add_const("PubConstRIntJThreeFOneUb", r_int_j3_f1_sci, "upper", s2_c43["R_int_j3_rho125_f1_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.R_int_j3_rho125_f1_ub",
              "Certified K=5 weighted third-order PDE residual norm ||rho^{1.25} R_0^4 D^3 r_{int,0}||_{L^2(F_1^+)}")
    _, r_int_j3_f2_sci = fmt_sci_ceil(s2_c43["R_int_j3_rho125_f2_ub"], 3)
    add_const("PubConstRIntJThreeFTwoUb", r_int_j3_f2_sci, "upper", s2_c43["R_int_j3_rho125_f2_ub"],
              "S21_gate20a2b_inverse_certificate.json", "stage2_c43_remediation_cert.R_int_j3_rho125_f2_ub",
              "Certified K=5 weighted third-order PDE residual norm ||rho^{1.25} R_0^4 D^3 r_{int,0}||_{L^2(F_2^+)}")
    _, eta0_sci = fmt_sci_ceil(tnc20a["n_F0_inv_X3_ub"], 4)
    add_const("PubConstEtaZeroSciHi", eta0_sci, "upper", tnc20a["n_F0_inv_X3_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "two_norm_contraction_closure.n_F0_inv_X3_ub",
              "Initial Newton step ||L_0^{-1} F(0)||_{X_{3,W}} upper bound")
    _, zeff_sci = fmt_sci_ceil(tnc20a["L33_eff_K3_ub"], 4)
    add_const("PubConstZEffSciHi", zeff_sci, "upper", tnc20a["L33_eff_K3_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "two_norm_contraction_closure.L33_eff_K3_ub",
              "Effective preconditioned quadratic Lipschitz constant Z_eff = L_{33,eff,K3} upper bound")
    add_const("PubConstKappaThreeHi", fmt_ceil(tnc20a["kappa3_contraction_rate_ub"], 6), "upper",
              tnc20a["kappa3_contraction_rate_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "two_norm_contraction_closure.kappa3_contraction_rate_ub",
              "Stage-1 Banach contraction rate kappa_3 = 1 - sqrt(1 - q_{3,W}) upper bound")
    add_const("PubConstLThreeThreeHi", fmt_ceil(nl20a["L33_ub"], 2), "upper", nl20a["L33_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "explicit_nonlinear_constants.L33_ub",
              "Explicit quadratic Lipschitz constant L_{33} upper bound")
    add_const("PubConstLTameHi", fmt_ceil(nl20a["L_tame_ub"], 2), "upper", nl20a["L_tame_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "explicit_nonlinear_constants.L_tame_ub",
              "Explicit Moser-tame quasilinear constant L_tame upper bound")
    _, l33_4_sci = fmt_sci_ceil(nl20a["L33_4_ub"], 4)
    add_const("PubConstLThreeThreeFourSciHi", l33_4_sci, "upper", nl20a["L33_4_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "explicit_nonlinear_constants.L33_4_ub",
              "Explicit Y_4 quadratic remainder constant L_{33}^{(4)} upper bound")
    add_const("PubConstLQuadFourHi", fmt_ceil(nl20a["L_quad4_ub"], 2), "upper", nl20a["L_quad4_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "explicit_nonlinear_constants.L_quad4_ub",
              "Explicit Y_4 cubic-tame remainder constant L_{quad,4} upper bound")
    add_const("PubConstLDirFourHi", fmt_ceil(c21_2c["p2g_dirichlet_remainder_cert"]["L33_4_dir_inc48_ub"], 4), "upper",
              c21_2c["p2g_dirichlet_remainder_cert"]["L33_4_dir_inc48_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "p2g_dirichlet_remainder_cert.L33_4_dir_inc48_ub",
              "Explicit Y_{4,dir} scalar-jet Dirichlet remainder constant L_{33,dir}^{(4)} upper bound")
    _, ddphi_sci = fmt_sci_ceil(tnc20a["diffeo_dDPhi_linf_ub"], 2)
    add_const("PubConstDDPhiSciHi", ddphi_sci, "upper", tnc20a["diffeo_dDPhi_linf_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "two_norm_contraction_closure.diffeo_dDPhi_linf_ub",
              "Ambient C^{5,1} diffeomorphism Jacobian deviation ||D(Phi - Id)||_{L^infty} upper bound")
    _, ddpsi_sci = fmt_sci_ceil(tnc20a["hanzawa_dDpsi_linf_ub"], 2)
    add_const("PubConstDDPsiSciHi", ddpsi_sci, "upper", tnc20a["hanzawa_dDpsi_linf_ub"],
              "S21_gate20a2c_theorem20a_certificate.json", "two_norm_contraction_closure.hanzawa_dDpsi_linf_ub",
              "Inner Hanzawa collar shift Jacobian ||D psi||_{L^infty} upper bound")

    # --- 3. Theorem 1.2: Spectral Gap, Garding, H^1 Coercivity & Continuity ---
    add_const("PubConstLambdaFourLo", "2", "lower", stab["mu_cert_lb"],
              "S21_gate20b_theorem20b_certificate.json", "stability_certification.mu_cert_lb",
              "Certified continuum spectral gap lower bound lambda_4 >= 2")
    add_const("PubConstLambdaFourDecLo", fmt_floor(stab["mu_cert_lb"], 4), "lower", stab["mu_cert_lb"],
              "S21_gate20b_theorem20b_certificate.json", "stability_certification.mu_cert_lb",
              "Certified continuum spectral gap lower bound (4 decimals)")
    add_const("PubConstAlphaGLo", fmt_floor(s8["alpha_G_lb"], 8), "lower", s8["alpha_G_lb"],
              "S21_gate20b_theorem20b_certificate.json", "s8_h1_coercivity_and_continuity.alpha_G_lb",
              "Global Garding gradient coefficient lower bound alpha_G (floor)")
    add_const("PubConstCGHi", fmt_ceil(s8["C_G_ub"], 6), "upper", s8["C_G_ub"],
              "S21_gate20b_theorem20b_certificate.json", "s8_h1_coercivity_and_continuity.C_G_ub",
              "Global Garding mass shift upper bound C_G (ceiling)")
    add_const("PubConstCZeroLo", fmt_floor(c0_raw, 10), "lower", c0_raw,
              "S21_gate20b_theorem20b_certificate.json", "s8_h1_coercivity_and_continuity.c0_H1_coercivity_lb",
              "Explicit coupled-H^1 coercivity constant c_0 lower bound (strictly rounded down)")
    add_const("PubConstCNlLo", fmt_floor(cnl_raw, 8), "lower", cnl_raw,
              "S21_gate20b_theorem20b_certificate.json", "c0_H1_coercivity_lb / 4",
              "Explicit nonlinear local minimality H^1 coefficient c_nl = c_0 / 4 lower bound (floor)")
    add_const("PubConstMQHi", fmt_ceil(mq_raw, 4), "upper", mq_raw,
              "S21_gate20b_theorem20b_certificate.json", "s8_h1_coercivity_and_continuity.M_Q_continuity_ub",
              "Symmetric bilinear continuity constant M_Q upper bound (4 decimals, ceiling)")
    add_const("PubConstMQEightHi", fmt_ceil(mq_raw, 8), "upper", mq_raw,
              "S21_gate20b_theorem20b_certificate.json", "s8_h1_coercivity_and_continuity.M_Q_continuity_ub",
              "Symmetric bilinear continuity constant M_Q upper bound (8 decimals, ceiling)")
    add_const("PubConstMGradHi", fmt_ceil(s8["M_grad_ub"], 4), "upper", s8["M_grad_ub"],
              "S21_gate20b_theorem20b_certificate.json", "s8_h1_coercivity_and_continuity.M_grad_ub",
              "Gradient continuity factor M_grad upper bound (ceiling)")
    add_const("PubConstMinGershGapAllLo", fmt_floor(stab["min_gershgorin_gap_all_blocks"], 8), "lower",
              stab["min_gershgorin_gap_all_blocks"],
              "S21_gate20b_theorem20b_certificate.json", "stability_certification.min_gershgorin_gap_all_blocks",
              "Minimum FE_UPWARD Gershgorin diagonal gap across all 8 D_4h blocks (floor)")

    blk_thin = stab["blocks"]["++-;+"]
    add_const("PubConstThinBlockDim", f"{int(blk_thin['dim']):,}".replace(",", "{,}"), "exact", blk_thin["dim"],
              "S21_gate20b_theorem20b_certificate.json", "stability_certification.blocks.++-;+.dim",
              "Block dimension of translation-active symmetry sector (++-;+)")
    add_const("PubConstThinBlockGershGapLo", fmt_floor(blk_thin["gershgorin_min_gap"], 8), "lower",
              blk_thin["gershgorin_min_gap"],
              "S21_gate20b_theorem20b_certificate.json", "stability_certification.blocks.++-;+.gershgorin_min_gap",
              "Certified Gershgorin diagonal gap lower bound in block (++-;+) (8 decimals, floor)")
    add_const("PubConstThinBlockGershGapTenLo", fmt_floor(blk_thin["gershgorin_min_gap"], 10), "lower",
              blk_thin["gershgorin_min_gap"],
              "S21_gate20b_theorem20b_certificate.json", "stability_certification.blocks.++-;+.gershgorin_min_gap",
              "Certified Gershgorin diagonal gap lower bound in block (++-;+) (10 decimals, floor)")
    _, thin_rad_sci = fmt_sci_ceil(blk_thin["gershgorin_max_rad"], 2)
    add_const("PubConstThinBlockMaxRadSciHi", thin_rad_sci, "upper", blk_thin["gershgorin_max_rad"],
              "S21_gate20b_theorem20b_certificate.json", "stability_certification.blocks.++-;+.gershgorin_max_rad",
              "Maximum FE_UPWARD Gershgorin off-diagonal row radius upper bound in block (++-;+)")
    add_const("PubConstThinBlockLamHHi", fmt_ceil(blk_thin["lam_h_tested"], 10), "upper",
              blk_thin["lam_h_tested"],
              "S21_gate20b_theorem20b_certificate.json", "stability_certification.blocks.++-;+.lam_h_tested",
              "Discrete Crouzeix-Raviart eigenvalue threshold lambda_h tested in block (++-;+)")
    add_const("PubConstThinBlockFpEigTwoDiag", fmt_sci_nearest_diag(blk_thin["evals_fp_lowest4"][1], 3), "diagnostic",
              blk_thin["evals_fp_lowest4"][1],
              "S21_gate20b_theorem20b_certificate.json", "stability_certification.blocks.++-;+.evals_fp_lowest4[1]",
              "Diagnostic floating-point 2nd eigenvalue of A_mid in block (++-;+)")

    # Generalized Crouzeix-Raviart lower-bound & volume-penalty constants (Appendix A.2)
    mh_20b = c21_20b["mesh_and_hardy"]
    kap_max_dec = to_dec(mh_20b["kappa_max_ub"])
    max_eta_cap = max(to_dec(v["eta_grad_ub"]) for v in mh_20b["hardy_caps"].values())
    max_pgf = max(to_dec(b["pen_grad_frac_ub"]) for b in stab["blocks"].values())
    max_kap_eff = kap_max_dec / (Decimal(1) - max_pgf)
    max_delta_mass = max(to_dec(b["mass_shift_ub"]) for b in stab["blocks"].values())
    add_const("PubConstCCR", "0.1893", "upper", Decimal("0.1893"),
              "S21_gate20b_theorem20b_certificate.json", "Liu (2015) Crouzeix-Raviart constant C_CR <= 0.1893",
              "Crouzeix-Raviart triangle L^2 interpolation constant upper bound (Liu 2015)")
    add_const("PubConstAlphaRemMinLo", fmt_floor(mh_20b["alpha_rem_min_lb"], 6), "lower",
              mh_20b["alpha_rem_min_lb"],
              "S21_gate20b_theorem20b_certificate.json", "mesh_and_hardy.alpha_rem_min_lb",
              "Minimum remaining element gradient weight alpha_{rem,min} lower bound across all 61,440 triangles")
    _, kap_max_sci = fmt_sci_ceil(kap_max_dec, 4)
    add_const("PubConstKappaMaxSciHi", kap_max_sci, "upper", kap_max_dec,
              "S21_gate20b_theorem20b_certificate.json", "mesh_and_hardy.kappa_max_ub",
              "Maximum element CR interpolation-to-remainder ratio kappa_max upper bound")
    add_const("PubConstEtaCapMaxHi", fmt_ceil(max_eta_cap, 4), "upper", max_eta_cap,
              "S21_gate20b_theorem20b_certificate.json", "max(mesh_and_hardy.hardy_caps.*.eta_grad_ub)",
              "Maximum dual-Hardy corner-cap gradient absorption fraction eta_{cap}^{max} upper bound")
    add_const("PubConstMuPenExact", "24", "exact", 24,
              "S21_gate20b_theorem20b_certificate.json", "mu_pen = 24",
              "Exact volume-penalty parameter mu_pen")
    add_const("PubConstTauVolExact", "0.90", "exact", Decimal("0.90"),
              "S21_gate20b_theorem20b_certificate.json", "tau_v = 0.90",
              "Exact Young splitting parameter tau_v in volume-penalty defect")
    add_const("PubConstPenGradFracMaxHi", fmt_ceil(max_pgf, 6), "upper", max_pgf,
              "S21_gate20b_theorem20b_certificate.json", "max(stability_certification.blocks.*.pen_grad_frac_ub)",
              "Maximum volume-penalty gradient drain fraction eta_{pen,B} upper bound across all 8 blocks")
    _, kap_eff_sci = fmt_sci_ceil(max_kap_eff, 4)
    add_const("PubConstKappaEffMaxSciHi", kap_eff_sci, "upper", max_kap_eff,
              "S21_gate20b_theorem20b_certificate.json", "kappa_max_ub / (1 - max_pen_grad_frac_ub)",
              "Maximum effective CR spectral denominator constant kappa_{eff,B} upper bound")
    add_const("PubConstDeltaMassMaxHi", fmt_ceil(max_delta_mass, 6), "upper", max_delta_mass,
              "S21_gate20b_theorem20b_certificate.json", "max(stability_certification.blocks.*.mass_shift_ub)",
              "Maximum volume-penalty Jacobian mass shift Delta_{mass,B} upper bound across all 8 blocks")

    # Per-face star-shaped trace constants
    pf_trace = s8["per_face_star_shaped_trace"]
    for tag, word in [("F1", "FOne"), ("F2", "FTwo"), ("F3", "FThree")]:
        add_const(f"PubConstHMin{word}Lo", fmt_floor(pf_trace[tag]["h_min_lb"], 6), "lower",
                  pf_trace[tag]["h_min_lb"], "S21_gate20b_theorem20b_certificate.json",
                  f"s8_h1_coercivity_and_continuity.per_face_star_shaped_trace.{tag}.h_min_lb",
                  f"Star-shaped support-function lower bound h_min on {tag}")
        add_const(f"PubConstRMax{word}Hi", fmt_ceil(pf_trace[tag]["r_max_ub"], 6), "upper",
                  pf_trace[tag]["r_max_ub"], "S21_gate20b_theorem20b_certificate.json",
                  f"s8_h1_coercivity_and_continuity.per_face_star_shaped_trace.{tag}.r_max_ub",
                  f"Star-shaped outer radius upper bound r_max on {tag}")
        add_const(f"PubConstCHatZero{word}Hi", fmt_ceil(pf_trace[tag]["c0_hat_ub"], 3), "upper",
                  pf_trace[tag]["c0_hat_ub"], "S21_gate20b_theorem20b_certificate.json",
                  f"s8_h1_coercivity_and_continuity.per_face_star_shaped_trace.{tag}.c0_hat_ub",
                  f"Trace L^2 coefficient c0_hat upper bound on {tag}")
        add_const(f"PubConstCHatOne{word}Hi", fmt_ceil(pf_trace[tag]["c1_hat_ub"], 3), "upper",
                  pf_trace[tag]["c1_hat_ub"], "S21_gate20b_theorem20b_certificate.json",
                  f"s8_h1_coercivity_and_continuity.per_face_star_shaped_trace.{tag}.c1_hat_ub",
                  f"Trace mixed L^2-H^1 coefficient c1_hat upper bound on {tag}")

    # --- 4. Theorem 1.3 & Section 4-6 Geometric Constants ---
    add_const("PubConstBetaLo", fmt_floor(b1["beta_lb"], 16), "lower", b1["beta_lb"],
              "S22_stage1_certificate.json", "B1_planar_corner_angles.beta_lb",
              "Leading K_4 conical Holder exponent beta = pi / arccos(-1/3) - 1 lower bound")
    add_const("PubConstBetaHi", fmt_ceil(b1["beta_ub"], 16), "upper", b1["beta_ub"],
              "S22_stage1_certificate.json", "B1_planar_corner_angles.beta_ub",
              "Leading K_4 conical Holder exponent beta = pi / arccos(-1/3) - 1 upper bound")
    add_const("PubConstBetaShortLo", fmt_floor(b1["beta_lb"], 6), "lower", b1["beta_lb"],
              "S22_stage1_certificate.json", "B1_planar_corner_angles.beta_lb",
              "Leading K_4 conical Holder exponent beta lower bound (6 decimals)")
    min_omega_deg = min(to_dec(v["omega_deg_lo"]) for v in b1["corners"].values())
    add_const("PubConstMinOmegaDegLo", fmt_floor(min_omega_deg, 2), "lower", min_omega_deg,
              "S22_stage1_certificate.json", "min(B1_planar_corner_angles.corners.*.omega_deg_lo)",
              "Minimum projected planar interior corner angle lower bound (degrees, floor)")
    add_const("PubConstMaxOmegaDegTwoHi", fmt_ceil(b1["max_omega_deg_ub"], 2), "upper", b1["max_omega_deg_ub"],
              "S22_stage1_certificate.json", "B1_planar_corner_angles.max_omega_deg_ub",
              "Maximum projected planar interior corner angle upper bound (2 decimals, degrees, ceiling)")
    add_const("PubConstMaxOmegaDegHi", fmt_ceil(b1["max_omega_deg_ub"], 6), "upper", b1["max_omega_deg_ub"],
              "S22_stage1_certificate.json", "B1_planar_corner_angles.max_omega_deg_ub",
              "Maximum projected planar interior corner angle upper bound (degrees, ceiling)")
    add_const("PubConstMaxOmegaRadHi", fmt_ceil(b1["corners"]["F1_c1_16i"]["omega_rad_hi"], 8), "upper",
              b1["corners"]["F1_c1_16i"]["omega_rad_hi"],
              "S22_stage1_certificate.json", "B1_planar_corner_angles.corners.F1_c1_16i.omega_rad_hi",
              "Maximum projected planar interior corner angle upper bound (radians, ceiling)")
    add_const("PubConstAlphaMaxLo", fmt_floor(b1["alpha_max_cert_lb"], 8), "lower", b1["alpha_max_cert_lb"],
              "S22_stage1_certificate.json", "B1_planar_corner_angles.alpha_max_cert_lb",
              "Certified admissible Holder exponent ceiling alpha_max lower bound (floor)")

    add_const("PubConstCEdgeLo", fmt_floor(b2["c_edge_lb"], 8), "lower", b2["c_edge_lb"],
              "S22_stage1_certificate.json", "B2_edge_chord_transversality.c_edge_lb",
              "Certified triple-edge tangent-chord inner product lower bound c_edge (floor)")
    add_const("PubConstCDetLo", fmt_floor(b2["c_det_lb"], 8), "lower", b2["c_det_lb"],
              "S22_stage1_certificate.json", "B2_edge_chord_transversality.c_det_lb",
              "Certified triple-edge normal-chord matrix determinant lower bound c_det (floor)")

    r0_dec = to_dec(b3["r0_certified"])
    add_const("PubConstRZeroExact", f"{r0_dec:.3f}", "exact", r0_dec,
              "S22_stage1_certificate.json", "B3_vertex_gram_positivity.r0_certified",
              "Certified K_4 vertex cutoff radius r_0 = 0.015")
    add_const("PubConstTwoRZeroExact", f"{(Decimal(2) * r0_dec):.3f}", "exact", Decimal(2) * r0_dec,
              "S22_stage1_certificate.json", "2 * B3_vertex_gram_positivity.r0_certified",
              "Outer annular kernel support radius 2 r_0 = 0.030")
    add_const("PubConstFourRZeroExact", f"{(Decimal(4) * r0_dec):.3f}", "exact", Decimal(4) * r0_dec,
              "S22_stage1_certificate.json", "4 * B3_vertex_gram_positivity.r0_certified",
              "Disjoint vertex isolation threshold 4 r_0 = 0.060")

    add_const("PubConstDMinVertLo", fmt_floor(b3["d_min_Sigma_T_star_lb"], 8), "lower",
              b3["d_min_Sigma_T_star_lb"],
              "S22_stage1_certificate.json", "B3_vertex_gram_positivity.d_min_Sigma_T_star_lb",
              "Minimum pairwise Euclidean distance between the 46 K_4 vertices on T^3 (floor)")
    add_const("PubConstDVfNonincLo", fmt_floor(b3["d_vf_noninc_global_lb"], 6), "lower",
              b3["d_vf_noninc_global_lb"],
              "S22_stage1_certificate.json", "B3_vertex_gram_positivity.d_vf_noninc_global_lb",
              "Minimum distance from any K_4 vertex to any non-incident closed face on T^3 (6 decimals, floor)")
    add_const("PubConstDVfNonincEightLo", fmt_floor(b3["d_vf_noninc_global_lb"], 8), "lower",
              b3["d_vf_noninc_global_lb"],
              "S22_stage1_certificate.json", "B3_vertex_gram_positivity.d_vf_noninc_global_lb",
              "Minimum distance from any K_4 vertex to any non-incident closed face on T^3 (8 decimals, floor)")
    add_const("PubConstDVeNonincLo", fmt_floor(b3["d_ve_noninc_global_lb"], 6), "lower",
              b3["d_ve_noninc_global_lb"],
              "S22_stage1_certificate.json", "B3_vertex_gram_positivity.d_ve_noninc_global_lb",
              "Minimum planar distance from any face corner to any non-incident boundary edge (6 decimals, floor)")
    add_const("PubConstDVeNonincEightLo", fmt_floor(b3["d_ve_noninc_global_lb"], 8), "lower",
              b3["d_ve_noninc_global_lb"],
              "S22_stage1_certificate.json", "B3_vertex_gram_positivity.d_ve_noninc_global_lb",
              "Minimum planar distance from any face corner to any non-incident boundary edge (8 decimals, floor)")

    add_const("PubConstDiamZTwelveHi", fmt_ceil(b3["diam_Z12_lifted_ub"], 6), "upper",
              b3["diam_Z12_lifted_ub"],
              "S22_stage1_certificate.json", "B3_vertex_gram_positivity.diam_Z12_lifted_ub",
              "Certified Euclidean diameter upper bound for lifted Z_12 chamber in R^3 (ceiling)")
    add_const("PubConstDiamZFourteenHi", fmt_ceil(b3["diam_Z14_lifted_ub"], 6), "upper",
              b3["diam_Z14_lifted_ub"],
              "S22_stage1_certificate.json", "B3_vertex_gram_positivity.diam_Z14_lifted_ub",
              "Certified Euclidean diameter upper bound for lifted Z_14 chamber in R^3 (ceiling)")

    add_const("PubConstCAPrimeHi", fmt_ceil(b3["C_A_prime_normal_holder_ub"], 8), "upper",
              b3["C_A_prime_normal_holder_ub"],
              "S22_stage1_certificate.json", "B3_vertex_gram_positivity.C_A_prime_normal_holder_ub",
              "Certified normal Holder deviation coefficient C_A' upper bound on (0, 2 r_0]")
    add_const("PubConstGZeroFlatLo", fmt_floor(b3["G0_flat_limit_2theta0_lb"], 6), "lower",
              b3["G0_flat_limit_2theta0_lb"],
              "S22_stage1_certificate.json", "B3_vertex_gram_positivity.G0_flat_limit_2theta0_lb",
              "Flat K_4 annular Gram limit 2 theta_0 lower bound")
    add_const("PubConstLambdaGUnivLo", fmt_floor(b3["lambda_G_min_universal_lb"], 6), "lower",
              b3["lambda_G_min_universal_lb"],
              "S22_stage1_certificate.json", "B3_vertex_gram_positivity.lambda_G_min_universal_lb",
              "Universal (any non-negative bump eta) annular Gram minimum eigenvalue lower bound")
    add_const("PubConstLambdaGConcLo", fmt_floor(b3["lambda_G_min_concrete_lb"], 6), "lower",
              b3["lambda_G_min_concrete_lb"],
              "S22_stage1_certificate.json", "B3_vertex_gram_positivity.lambda_G_min_concrete_lb",
              "Concrete bump annular Gram minimum eigenvalue lower bound")

    add_const("PubConstMaxSlopeHi", fmt_ceil(b4["face_graph_slope_ub"]["max_all_54_faces"], 8), "upper",
              b4["face_graph_slope_ub"]["max_all_54_faces"],
              "S22_stage1_certificate.json", "B4_face_slope_T1u_mass_and_flux_basis.face_graph_slope_ub.max_all_54_faces",
              "Maximum face graph gradient norm ||nabla u_f^*||_{L^infty} across all 54 faces (ceiling)")
    add_const("PubConstSlopeFOneHi", fmt_ceil(b4["face_graph_slope_ub"]["F1"], 6), "upper",
              b4["face_graph_slope_ub"]["F1"],
              "S22_stage1_certificate.json", "B4_face_slope_T1u_mass_and_flux_basis.face_graph_slope_ub.F1",
              "Face graph slope upper bound on F_1")
    add_const("PubConstSlopeFTwoHi", fmt_ceil(b4["face_graph_slope_ub"]["F2"], 6), "upper",
              b4["face_graph_slope_ub"]["F2"],
              "S22_stage1_certificate.json", "B4_face_slope_T1u_mass_and_flux_basis.face_graph_slope_ub.F2",
              "Face graph slope upper bound on F_2")
    add_const("PubConstMToneuLo", fmt_floor(b4["T1u_mass_matrix_diag_lb"], 8), "lower",
              b4["T1u_mass_matrix_diag_lb"],
              "S22_stage1_certificate.json", "B4_face_slope_T1u_mass_and_flux_basis.T1u_mass_matrix_diag_lb",
              "Translation mass matrix eigenvalue A(Sigma^*)/3 lower bound (floor)")
    fiedler_exact = int(b4["cell_adjacency_graph"]["laplacian_fiedler_lambda2_exact"])
    assert fiedler_exact == 12 and b4["cell_adjacency_graph"]["laplacian_exact_spectrum_multiplicities"] == {"0": 1, "12": 1, "16": 6}
    add_const("PubConstFiedlerLambdaTwo", str(fiedler_exact), "exact", fiedler_exact,
              "S22_stage1_certificate.json",
              "gate_s22_b_interval_geometry_true_sigma_star.B4_face_slope_T1u_mass_and_flux_basis.cell_adjacency_graph.laplacian_fiedler_lambda2_exact",
              "Exact Fiedler algebraic connectivity eigenvalue of the 8-cell 54-face adjacency Laplacian on T^3")

    fb7 = b4["smooth_interior_flux_basis_7d"]
    add_const("PubConstMaxZetaHOneHi", fmt_ceil(fb7["max_zeta_H1_norm_ub"], 6), "upper",
              fb7["max_zeta_H1_norm_ub"],
              "S22_stage1_certificate.json", "B4_face_slope_T1u_mass_and_flux_basis.smooth_interior_flux_basis_7d.max_zeta_H1_norm_ub",
              "Maximum H^1(Sigma^*) norm of the 7 smooth face-interior volume-flux basis functions (ceiling)")
    add_const("PubConstFluxSigmaMinLo", fmt_floor(fb7["flux_7x7_min_singular_value_lb"], 8), "lower",
              fb7["flux_7x7_min_singular_value_lb"],
              "S22_stage1_certificate.json", "B4_face_slope_T1u_mass_and_flux_basis.smooth_interior_flux_basis_7d.flux_7x7_min_singular_value_lb",
              "Minimum singular value of the 7x7 smooth interior volume-flux Gram matrix (floor)")
    add_const("PubConstFluxCondHi", fmt_ceil(fb7["flux_7x7_condition_number_ub"], 4), "upper",
              fb7["flux_7x7_condition_number_ub"],
              "S22_stage1_certificate.json", "B4_face_slope_T1u_mass_and_flux_basis.smooth_interior_flux_basis_7d.flux_7x7_condition_number_ub",
              "Condition number upper bound of the 7x7 smooth volume-flux operator (ceiling)")
    add_const("PubConstVolRightInvHi", fmt_ceil(fb7["volume_right_inverse_H1_norm_ub"], 4), "upper",
              fb7["volume_right_inverse_H1_norm_ub"],
              "S22_stage1_certificate.json", "B4_face_slope_T1u_mass_and_flux_basis.smooth_interior_flux_basis_7d.volume_right_inverse_H1_norm_ub",
              "Operator norm upper bound ||R_vol||_{l^2 -> H^1} of the 7D volume-flux right inverse (ceiling)")

    # Intact-T^3 10-family nonlinear corroboration cubic remainder log-log slope range (outward-rounded)
    cubic_slopes = [to_dec(v["cubic_remainder_log_slope"]) for v in d_nl["families"].values()]
    add_const("PubConstCubicSlopeMinLo", fmt_floor(min(cubic_slopes), 3), "lower",
              min(cubic_slopes),
              "S22_stage1_certificate.json", "min(gate_s22_d_intact_T3_nonlinear_crosscheck.families.*.cubic_remainder_log_slope)",
              "Minimum fitted cubic Taylor remainder log-log slope across 10 intact-T^3 families (floor)")
    add_const("PubConstCubicSlopeMaxHi", fmt_ceil(max(cubic_slopes), 3), "upper",
              max(cubic_slopes),
              "S22_stage1_certificate.json", "max(gate_s22_d_intact_T3_nonlinear_crosscheck.families.*.cubic_remainder_log_slope)",
              "Maximum fitted cubic Taylor remainder log-log slope across 10 intact-T^3 families (ceiling)")

    # --- 5. Theorem 1.1(ii), Theorem 1.4, Sections 7-8 & Appendix A.3 (Stage 2-3 Finite-Perimeter L^1 Constants) ---
    br23 = c23_s23["true_vs_surrogate_bridge_bounds"]
    g1_23 = c23_s23["check_g1_chamber_star_shapedness_and_radius"]
    g2_23 = c23_s23["check_g2_dual_spanning_tree_volume_fixing_families"]
    z12_23 = g1_23["per_orbit_true_bounds"]["Z12"]
    z14_23 = g1_23["per_orbit_true_bounds"]["Z14"]
    z14_br = z14_23["per_face_branch"]
    t1_23 = g2_23["family_1_spanning_tree"]
    t2_23 = g2_23["family_2_spanning_tree"]

    _, dx_true_sci = fmt_sci_ceil(br23["dX_true_3d_ub"], 6)
    add_const("PubConstDXTrueSciHi", dx_true_sci, "upper", br23["dX_true_3d_ub"],
              "S23_stage2_3_certificate.json", "true_vs_surrogate_bridge_bounds.dX_true_3d_ub",
              "True-vs-surrogate 3D position displacement upper bound Delta X_true (ceiling)")
    _, dnu_true_sci = fmt_sci_ceil(br23["dnu_true_3d_ub"], 6)
    add_const("PubConstDNuTrueSciHi", dnu_true_sci, "upper", br23["dnu_true_3d_ub"],
              "S23_stage2_3_certificate.json", "true_vs_surrogate_bridge_bounds.dnu_true_3d_ub",
              "True-vs-surrogate 3D unit-normal displacement upper bound Delta nu_true (ceiling)")

    add_const("PubConstSigmaStarLo", fmt_floor(g1_23["sigma_star_cert_lb"], 8), "lower",
              g1_23["sigma_star_cert_lb"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.sigma_star_cert_lb",
              "Global chamber radial star-shapedness margin sigma_star lower bound across all 8 chambers (floor)")
    add_const("PubConstSigmaStarZTwelveLo", fmt_floor(z12_23["sigma_star_lb"], 8), "lower",
              z12_23["sigma_star_lb"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.per_orbit_true_bounds.Z12.sigma_star_lb",
              "Certified Z_12 chamber radial star-shapedness margin lower bound across 12 F_1 faces (floor)")
    add_const("PubConstSigmaStarZFourteenLo", fmt_floor(z14_23["sigma_star_conservative_lb"], 8), "lower",
              z14_23["sigma_star_conservative_lb"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.per_orbit_true_bounds.Z14.sigma_star_conservative_lb",
              "Certified Z_14 chamber radial star-shapedness margin lower bound across 14 faces (floor)")
    add_const("PubConstSigmaStarZFourteenFOneLo", fmt_floor(z14_br["F1_4faces"]["sigma_lb"], 8), "lower",
              z14_br["F1_4faces"]["sigma_lb"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.per_orbit_true_bounds.Z14.per_face_branch.F1_4faces.sigma_lb",
              "Certified Z_14 radial star-shapedness margin lower bound on 4 F_1 faces (floor)")
    add_const("PubConstSigmaStarFTwoPlusLo", fmt_floor(z14_br["F2_plus_half_8faces"]["sigma_lb"], 8), "lower",
              z14_br["F2_plus_half_8faces"]["sigma_lb"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.per_orbit_true_bounds.Z14.per_face_branch.F2_plus_half_8faces.sigma_lb",
              "Certified Z_14 radial star-shapedness margin lower bound on F_2^+ half-faces (floor)")
    add_const("PubConstSigmaStarFTwoMinusLo", fmt_floor(z14_br["F2_minus_C2_antisymmetric_half_8faces"]["sigma_lb"], 8), "lower",
              z14_br["F2_minus_C2_antisymmetric_half_8faces"]["sigma_lb"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.per_orbit_true_bounds.Z14.per_face_branch.F2_minus_C2_antisymmetric_half_8faces.sigma_lb",
              "Certified Z_14 radial star-shapedness margin lower bound on C_2'-antisymmetric F_2^- half-faces (floor)")
    add_const("PubConstSigmaStarFThreeGenLo", fmt_floor(z14_br["F3_planar_mirror_2faces"]["sigma_generic_pert_lb"], 8), "lower",
              z14_br["F3_planar_mirror_2faces"]["sigma_generic_pert_lb"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.per_orbit_true_bounds.Z14.per_face_branch.F3_planar_mirror_2faces.sigma_generic_pert_lb",
              "Certified Z_14 generic-perturbation star-shapedness margin lower bound on 2 planar F_3 faces (floor)")

    add_const("PubConstRChamberMinLo", fmt_floor(g1_23["R_min_cert_lb"], 8), "lower",
              g1_23["R_min_cert_lb"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.R_min_cert_lb",
              "Certified minimum Euclidean chamber radius R_min lower bound across all 8 chambers (floor)")
    add_const("PubConstRChamberMaxHi", fmt_ceil(g1_23["R_max_cert_ub"], 8), "upper",
              g1_23["R_max_cert_ub"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.R_max_cert_ub",
              "Certified maximum Euclidean chamber radius R_max upper bound across all 8 chambers (ceiling)")
    add_const("PubConstRMinZTwelveLo", fmt_floor(z12_23["R_min_lb"], 8), "lower",
              z12_23["R_min_lb"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.per_orbit_true_bounds.Z12.R_min_lb",
              "Certified Z_12 chamber minimum Euclidean radius lower bound (floor)")
    add_const("PubConstRMaxZTwelveHi", fmt_ceil(z12_23["R_max_ub"], 8), "upper",
              z12_23["R_max_ub"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.per_orbit_true_bounds.Z12.R_max_ub",
              "Certified Z_12 chamber maximum Euclidean radius upper bound (ceiling)")
    add_const("PubConstRMinZFourteenFOneLo", fmt_floor(z14_br["F1_4faces"]["R_min_lb"], 8), "lower",
              z14_br["F1_4faces"]["R_min_lb"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.per_orbit_true_bounds.Z14.per_face_branch.F1_4faces.R_min_lb",
              "Certified Z_14 minimum Euclidean radius lower bound on 4 F_1 faces (floor)")
    add_const("PubConstRMaxZFourteenFOneHi", fmt_ceil(z14_br["F1_4faces"]["R_max_ub"], 8), "upper",
              z14_br["F1_4faces"]["R_max_ub"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.per_orbit_true_bounds.Z14.per_face_branch.F1_4faces.R_max_ub",
              "Certified Z_14 maximum Euclidean radius upper bound on 4 F_1 faces (ceiling)")
    add_const("PubConstRMinFTwoPlusLo", fmt_floor(z14_br["F2_plus_half_8faces"]["R_min_lb"], 8), "lower",
              z14_br["F2_plus_half_8faces"]["R_min_lb"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.per_orbit_true_bounds.Z14.per_face_branch.F2_plus_half_8faces.R_min_lb",
              "Certified Z_14 minimum Euclidean radius lower bound on F_2^+ half-faces (floor)")
    add_const("PubConstRMaxFTwoPlusHi", fmt_ceil(z14_br["F2_plus_half_8faces"]["R_max_ub"], 8), "upper",
              z14_br["F2_plus_half_8faces"]["R_max_ub"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.per_orbit_true_bounds.Z14.per_face_branch.F2_plus_half_8faces.R_max_ub",
              "Certified Z_14 maximum Euclidean radius upper bound on F_2^+ half-faces (ceiling)")
    add_const("PubConstRMinFTwoMinusLo", fmt_floor(z14_br["F2_minus_C2_antisymmetric_half_8faces"]["R_min_lb"], 8), "lower",
              z14_br["F2_minus_C2_antisymmetric_half_8faces"]["R_min_lb"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.per_orbit_true_bounds.Z14.per_face_branch.F2_minus_C2_antisymmetric_half_8faces.R_min_lb",
              "Certified Z_14 minimum Euclidean radius lower bound on F_2^- half-faces (floor)")
    add_const("PubConstRMaxFTwoMinusHi", fmt_ceil(z14_br["F2_minus_C2_antisymmetric_half_8faces"]["R_max_ub"], 8), "upper",
              z14_br["F2_minus_C2_antisymmetric_half_8faces"]["R_max_ub"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.per_orbit_true_bounds.Z14.per_face_branch.F2_minus_C2_antisymmetric_half_8faces.R_max_ub",
              "Certified Z_14 maximum Euclidean radius upper bound on F_2^- half-faces (ceiling)")
    add_const("PubConstRMinZFourteenFThreeLo", fmt_floor(z14_br["F3_planar_mirror_2faces"]["R_min_lb"], 8), "lower",
              z14_br["F3_planar_mirror_2faces"]["R_min_lb"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.per_orbit_true_bounds.Z14.per_face_branch.F3_planar_mirror_2faces.R_min_lb",
              "Certified Z_14 minimum Euclidean radius lower bound on 2 planar F_3 faces (floor)")
    add_const("PubConstRMaxZFourteenFThreeHi", fmt_ceil(z14_br["F3_planar_mirror_2faces"]["R_max_ub"], 8), "upper",
              z14_br["F3_planar_mirror_2faces"]["R_max_ub"],
              "S23_stage2_3_certificate.json", "check_g1_chamber_star_shapedness_and_radius.per_orbit_true_bounds.Z14.per_face_branch.F3_planar_mirror_2faces.R_max_ub",
              "Certified Z_14 maximum Euclidean radius upper bound on 2 planar F_3 faces (ceiling)")
    max_box_rad_23 = max(to_dec(v["lifted_box_radius_hi"]) for v in g1_23["all_8_lifted_chambers_stamped"].values())
    add_const("PubConstLiftedBoxRadMaxHi", fmt_ceil(max_box_rad_23, 5), "upper",
              max_box_rad_23,
              "S23_stage2_3_certificate.json", "max(check_g1_chamber_star_shapedness_and_radius.all_8_lifted_chambers_stamped.*.lifted_box_radius_hi)",
              "Coarser 3D Cartesian sub-box hull chamber radius upper bound across all 8 chambers (ceiling)")

    assert g2_23["rho_vol_exact_rational"] == "1/20"
    assert g2_23["r_vf_exact_rational"] == "1/10"
    assert g2_23["four_rho_vol_exact_rational"] == "1/5"
    add_const("PubConstRhoVolExact", "0.05", "exact", Decimal("0.05"),
              "S23_stage2_3_certificate.json", "check_g2_dual_spanning_tree_volume_fixing_families.rho_vol_exact_rational",
              "Exact Almgren volume-fixing ball radius rho_vol = 1/20 = 0.05")
    add_const("PubConstRVfExact", "0.10", "exact", Decimal("0.10"),
              "S23_stage2_3_certificate.json", "check_g2_dual_spanning_tree_volume_fixing_families.r_vf_exact_rational",
              "Exact untouched ball radius threshold r_vf = 2 rho_vol = 1/10 = 0.10")
    add_const("PubConstFourRhoVolExact", "0.20", "exact", Decimal("0.20"),
              "S23_stage2_3_certificate.json", "check_g2_dual_spanning_tree_volume_fixing_families.four_rho_vol_exact_rational",
              "Exact cross-family ball separation threshold 4 rho_vol = 1/5 = 0.20")
    add_const("PubConstDeltaSingLo", fmt_floor(g2_23["min_ball_clearance_to_singular_strata_lb"], 8), "lower",
              g2_23["min_ball_clearance_to_singular_strata_lb"],
              "S23_stage2_3_certificate.json", "check_g2_dual_spanning_tree_volume_fixing_families.min_ball_clearance_to_singular_strata_lb",
              "Minimum 27-shift ball clearance to Sigma_Y^* U Sigma_T^* across all 14 volume-fixing balls (floor)")
    add_const("PubConstDeltaNonincLo", fmt_floor(g2_23["min_ball_clearance_to_nonincident_faces_lb"], 8), "lower",
              g2_23["min_ball_clearance_to_nonincident_faces_lb"],
              "S23_stage2_3_certificate.json", "check_g2_dual_spanning_tree_volume_fixing_families.min_ball_clearance_to_nonincident_faces_lb",
              "Minimum 27-shift ball clearance to all 53 non-incident faces and 26 self-shifts (floor)")
    add_const("PubConstDeltaIntraLo", fmt_floor(g2_23["min_intra_family_ball_gap_lb"], 8), "lower",
              g2_23["min_intra_family_ball_gap_lb"],
              "S23_stage2_3_certificate.json", "check_g2_dual_spanning_tree_volume_fixing_families.min_intra_family_ball_gap_lb",
              "Minimum 27-shift intra-family ball-to-ball gap within T_1 and T_2 (floor)")
    add_const("PubConstDeltaCrossLo", fmt_floor(g2_23["min_cross_family_ball_separation_lb"], 8), "lower",
              g2_23["min_cross_family_ball_separation_lb"],
              "S23_stage2_3_certificate.json", "check_g2_dual_spanning_tree_volume_fixing_families.min_cross_family_ball_separation_lb",
              "Minimum 27-shift cross-family ball-to-ball separation between T_1 and T_2 (floor)")
    add_const("PubConstTreeOneInvFrobSqExact", str(int(t1_23["inv_frobenius_norm_sq_exact_int"])), "exact",
              t1_23["inv_frobenius_norm_sq_exact_int"],
              "S23_stage2_3_certificate.json", "check_g2_dual_spanning_tree_volume_fixing_families.family_1_spanning_tree.inv_frobenius_norm_sq_exact_int",
              "Exact integer squared Frobenius norm ||(B_red^{(1)})^{-1}||_F^2 = 15")
    add_const("PubConstTreeTwoInvFrobSqExact", str(int(t2_23["inv_frobenius_norm_sq_exact_int"])), "exact",
              t2_23["inv_frobenius_norm_sq_exact_int"],
              "S23_stage2_3_certificate.json", "check_g2_dual_spanning_tree_volume_fixing_families.family_2_spanning_tree.inv_frobenius_norm_sq_exact_int",
              "Exact integer squared Frobenius norm ||(B_red^{(2)})^{-1}||_F^2 = 22")
    add_const("PubConstTreeOneSigmaMinLo", fmt_floor(t1_23["sigma_min_certified_from_exact_inv_lb"], 8), "lower",
              t1_23["sigma_min_certified_from_exact_inv_lb"],
              "S23_stage2_3_certificate.json", "check_g2_dual_spanning_tree_volume_fixing_families.family_1_spanning_tree.sigma_min_certified_from_exact_inv_lb",
              "Certified singular-value lower bound 1/sqrt(15) for reduced incidence matrix B_red^{(1)} (floor)")
    add_const("PubConstTreeTwoSigmaMinLo", fmt_floor(t2_23["sigma_min_certified_from_exact_inv_lb"], 8), "lower",
              t2_23["sigma_min_certified_from_exact_inv_lb"],
              "S23_stage2_3_certificate.json", "check_g2_dual_spanning_tree_volume_fixing_families.family_2_spanning_tree.sigma_min_certified_from_exact_inv_lb",
              "Certified singular-value lower bound 1/sqrt(22) for reduced incidence matrix B_red^{(2)} (floor)")

    # --- Second-Order Surrogate-to-True Stability Bridge Tolerances (S21_gate20a2c) ---
    br20a = obs20a["surrogate_bridge_tolerances"]
    for macro_name, key_name, desc in [
        ("PubConstDGradTotSciHi", "dgrad_tot_ub", "True-vs-surrogate total gradient perturbation tolerance dgrad_tot (ceil)"),
        ("PubConstDTwoWAgmonSciHi", "d2w_agmon_r_ge_R0_ub", "True-vs-surrogate weighted Agmon Hessian perturbation tolerance d2w_agmon (ceil)"),
        ("PubConstEpsGSciHi", "eps_G_ub", "True-vs-surrogate pullback Dirichlet tensor perturbation tolerance eps_G (ceil)"),
        ("PubConstEpsJSciHi", "eps_J_ub", "True-vs-surrogate pullback area element perturbation tolerance eps_J (ceil)"),
        ("PubConstEpsAGlobalSciHi", "eps_A_global_r_ge_1e4_ub", "True-vs-surrogate |A|^2 perturbation tolerance for r >= 1e-4 (ceil)"),
        ("PubConstEpsKappaGlobalSciHi", "eps_kappa_global_r_ge_1e4_ub", "True-vs-surrogate conormal curvature perturbation tolerance eps_kappa for r >= 1e-4 (ceil)"),
        ("PubConstEpsHZeroPSciHi", "eps_h0p_ub", "True-vs-surrogate edge-speed derivative perturbation tolerance eps_h0p (ceil)"),
        ("PubConstDCqCapAllSciHi", "dCq_cap_all_r_ub", "All-r corner-cap Robin singular coefficient perturbation tolerance dCq_cap_all (ceil)"),
        ("PubConstDCLeadCapSciHi", "dc_lead_cap_exact_ub", "All-r corner-cap leading Robin coefficient perturbation tolerance dc_lead_cap_exact (ceil)"),
        ("PubConstDCqCapNuThreeSciHi", "dCq_cap_nu3_ub", "All-r corner-cap nu3 Robin perturbation tolerance dCq_cap_nu3 (ceil)"),
        ("PubConstEpsQCapConstSciHi", "eps_q_cap_const_ub", "All-r corner-cap constant Robin perturbation tolerance eps_q_cap_const (ceil)"),
        ("PubConstEpsQSixteenICapSciHi", "eps_q_16i_cap_all_r_ub", "All-r 16i corner-cap Robin perturbation tolerance eps_q_16i_cap_all (ceil)"),
    ]:
        _, sci_tex = fmt_sci_ceil(br20a[key_name], 2)
        add_const(macro_name, sci_tex, "upper", br20a[key_name],
                  "S21_gate20a2c_theorem20a_certificate.json",
                  f"theorem_20a_observables.surrogate_bridge_tolerances.{key_name}", desc)

    # --- Exact Rational Gate 20B Threshold Slacks (mu_cert,B - 2 from exact IEEE-754 binary64 f64_up JSON floats) ---
    kap_frac = Fraction(float(c21_20b["mesh_and_hardy"]["kappa_max_ub"]))
    inact_slacks: list[Fraction] = []
    act_slacks: list[Fraction] = []
    for blk_name, blk in stab["blocks"].items():
        lam_f = Fraction(float(blk["lam_h_tested"]))
        eta_f = Fraction(float(blk["pen_grad_frac_ub"]))
        dm_f = Fraction(float(blk["mass_shift_ub"]))
        kap_eff_f = kap_frac / (Fraction(1) - eta_f)
        mu_cert_f = lam_f / (Fraction(1) + kap_eff_f * lam_f) - dm_f
        sl = mu_cert_f - Fraction(2)
        assert sl > 0, f"Exact rational slack non-positive on block {blk_name}: {sl}"
        if int(blk["vol_rank"]) == 0:
            inact_slacks.append(sl)
        else:
            act_slacks.append(sl)
    inact_min_dec = Decimal(min(inact_slacks).numerator) / Decimal(min(inact_slacks).denominator)
    act_min_dec = Decimal(min(act_slacks).numerator) / Decimal(min(act_slacks).denominator)
    act_max_dec = Decimal(max(act_slacks).numerator) / Decimal(max(act_slacks).denominator)
    _, inact_min_tex = fmt_sci_floor(inact_min_dec, 2)
    _, act_min_tex = fmt_sci_floor(act_min_dec, 2)
    _, act_max_tex = fmt_sci_ceil(act_max_dec, 2)
    add_const("PubConstMuCertSlackInactiveLo", inact_min_tex, "lower", inact_min_dec,
              "S21_gate20b_theorem20b_certificate.json", "derived from stability_certification.blocks[*].{lam_h_tested,pen_grad_frac_ub,mass_shift_ub,kappa_max_ub}",
              "Exact rational lower bound on mu_cert,B - 2 across the five volume-inactive D4h blocks (floor)")
    add_const("PubConstMuCertSlackActiveLo", act_min_tex, "lower", act_min_dec,
              "S21_gate20b_theorem20b_certificate.json", "derived from stability_certification.blocks[*].{lam_h_tested,pen_grad_frac_ub,mass_shift_ub,kappa_max_ub}",
              "Exact rational lower bound on mu_cert,B - 2 across the three volume-active D4h blocks (floor)")
    add_const("PubConstMuCertSlackActiveHi", act_max_tex, "upper", act_max_dec,
              "S21_gate20b_theorem20b_certificate.json", "derived from stability_certification.blocks[*].{lam_h_tested,pen_grad_frac_ub,mass_shift_ub,kappa_max_ub}",
              "Exact rational upper bound on mu_cert,B - 2 across the three volume-active D4h blocks (ceil)")

    # --- Spec S20v2 Amendment A1: exact algebraic sub-threshold corner basis (Gate 20A-2A) ---
    a1 = c20v2_2a["exact_subthreshold_basis_cert"]
    assert a1["status"] == "PASS"
    a1_exact = a1["exact_field_layer_Q_sqrt2_sqrt3"]
    assert all(a1_exact[k] is True for k in (
        "nu2_E_mode_in_ker_M_nu2_exact", "phi_hom_24k_in_ker_M_nu3_exact", "phi_hom_16i_in_ker_M_nu3_exact",
        "nu3_range_condition_exact_all_powers_of_nu2", "nu3_bordered_multiplier_exactly_zero",
        "phi_quad_is_kappa_times_E_pattern_exact", "phi_quad_orthogonal_to_ker_M_nu3_exact"))
    assert int(a1_exact["rank_Mhat_nu3"]) == 9 and int(a1_exact["rank_Mhat_nu2_plus_1"]) == 12
    a1_iv = a1["interval_layer_169bit"]
    assert all(k["strict_inclusion"] is True for k in a1_iv["krawczyk"])
    a1_rep = a1["replacement"]
    a1_g3 = a1["subthreshold_residual_checks_G3"]
    assert a1_g3["all_contain_zero"] is True
    a1_json_diff = to_dec(a1_rep["max_abs_json_minus_exact_ub"])
    assert a1_json_diff < to_dec(a1_rep["json_cross_check_tolerance"]) == Decimal("1e-48")
    a1_res_max = max(to_dec(v) for v in a1_g3["max_abs_ub"].values())
    assert a1_res_max < Decimal("1e-44")
    a1_res_count = sum(int(v) for v in a1_g3["n_checked"].values())
    a1_wit = a1["G1_witness"]
    assert a1_wit["raw_16i_e8_nu3_exactly_nonzero"] is True
    a1_kappa_lo = to_dec(a1["kappa_enclosure"]["lo"])
    a1_kappa_hi = to_dec(a1["kappa_enclosure"]["hi"])
    assert a1_kappa_lo <= a1_kappa_hi and fmt_floor(a1_kappa_lo, 6) == fmt_floor(a1_kappa_hi, 6)
    add_const("PubConstAOneSubCoeffCount", str(int(a1_rep["n_subthreshold_coefficients_replaced"])), "exact",
              a1_rep["n_subthreshold_coefficients_replaced"], "S20v2_gate20a2a_surrogate_certificate.json",
              "exact_subthreshold_basis_cert.replacement.n_subthreshold_coefficients_replaced",
              "Number of sub-threshold (nu <= 2.75) corner coefficients replaced by exact algebraic enclosures")
    _, a1_diff_sci = fmt_sci_ceil(a1_json_diff, 2)
    add_const("PubConstAOneJsonDiffSciHi", a1_diff_sci, "upper", a1_json_diff,
              "S20v2_gate20a2a_surrogate_certificate.json",
              "exact_subthreshold_basis_cert.replacement.max_abs_json_minus_exact_ub",
              "Upper bound on |archived dyadic coefficient - exact algebraic coefficient| over all sub-threshold terms (cross-check only)")
    _, a1_rad_sci = fmt_sci_ceil(a1_rep["max_exact_enclosure_radius_ub"], 2)
    add_const("PubConstAOneEnclRadSciHi", a1_rad_sci, "upper", a1_rep["max_exact_enclosure_radius_ub"],
              "S20v2_gate20a2a_surrogate_certificate.json",
              "exact_subthreshold_basis_cert.replacement.max_exact_enclosure_radius_ub",
              "Upper bound on the radius of the 169-bit enclosures of the exact sub-threshold coefficients")
    add_const("PubConstAOneSubResCount", str(a1_res_count), "exact", a1_res_count,
              "S20v2_gate20a2a_surrogate_certificate.json",
              "sum(exact_subthreshold_basis_cert.subthreshold_residual_checks_G3.n_checked.*)",
              "Number of sub-threshold residual coefficient enclosures asserted to contain zero (interior + incidence + angle)")
    _, a1_res_sci = fmt_sci_ceil(a1_res_max, 2)
    add_const("PubConstAOneSubResSciHi", a1_res_sci, "upper", a1_res_max,
              "S20v2_gate20a2a_surrogate_certificate.json",
              "max(exact_subthreshold_basis_cert.subthreshold_residual_checks_G3.max_abs_ub.*)",
              "Upper bound on the magnitude of every sub-threshold residual coefficient enclosure (each contains zero)")
    add_const("PubConstAOneKappaLo", fmt_floor(a1_kappa_lo, 6), "lower", a1_kappa_lo,
              "S20v2_gate20a2a_surrogate_certificate.json", "exact_subthreshold_basis_cert.kappa_enclosure.lo",
              "Lower bound (6 decimals, floor) on kappa = nu2 (3 nu2 - 2) / (2 (2 nu2 - 1)), the phi_quad amplitude")
    add_const("PubConstAOneWitnessResSci", fmt_sci_nearest_diag(a1_wit["raw_16i_e8_nu3_incidence_residual"], 4),
              "diagnostic", a1_wit["raw_16i_e8_nu3_incidence_residual"],
              "S20v2_gate20a2a_surrogate_certificate.json",
              "exact_subthreshold_basis_cert.G1_witness.raw_16i_e8_nu3_incidence_residual",
              "Pre-fix witness: order-nu3 incidence residual of the archived dyadic coefficients on the 16i C3 ray e8 "
              "(exactly nonzero in exact rational arithmetic; nearest-rounded decimal display)")

    # --- Spec S20v2 Amendment A1 (follow-up T6): exact K(t) expansion identity of the residual model ---
    a1x, sha_a1x = load_decimal_json("S20v2_A1_exact_expansion_identity.json")
    assert a1x["PASS"] is True
    a1x_a = a1x["statement_A_identical_vanishing"]
    assert a1x_a["all_subthreshold_coefficients_identically_zero"] is True
    assert int(a1x_a["n_nonzero_subthreshold_coefficients"]) == 0
    assert a1x_a["identical_with_certifier_caps_4.55_3.55_2.55"] is True
    assert a1x["statement_B_forcing_identity"]["all_identities_hold"] is True
    assert a1x["negative_controls"]["all_detected"] is True
    assert a1x["closed_form_forcings_non_vacuous"]["holds"] is True
    a1x_tot = a1x_a["total_coefficients_identically_zero"]
    for a1x_key, a1x_name, a1x_what in (
            ("inc", "PubConstAOneExactIdentIncCount", "sheet-incidence coefficients of order <= 2.75"),
            ("ang", "PubConstAOneExactIdentAngCount", "angle-sum coefficients (Cartesian components) of order <= 1.75"),
            ("pde", "PubConstAOneExactIdentPdeCount", "interior coefficients of order <= 0.75")):
        add_const(a1x_name, str(int(a1x_tot[a1x_key])), "exact", a1x_tot[a1x_key],
                  "S20v2_A1_exact_expansion_identity.json",
                  f"statement_A_identical_vanishing.total_coefficients_identically_zero.{a1x_key}",
                  f"Number of {a1x_what} of the certifier's residual model on the exact sub-threshold basis that are "
                  "identically zero in K(t)[c2, c3, dp] (all three orbits, all four rays / six sectors)")

    # --- Amendment log round R1 (Gate G8): ray shift, true triple curves, exact site symmetry ---
    rs = c20v2_2a["corner_cap_proof_mpiv"]["ray_shift_cert"]
    rs_rays = rs["rays"]
    rs_sym = rs["site_symmetry_exact"]
    assert len(rs_rays) >= 1
    assert {r["true_curve"] for r in rs_rays.values()} <= {
        "exact fixed point of the ray-shift map T (site symmetry)", "intersection of the two F1 sheets"}
    rs_src = "S20v2_gate20a2a_surrogate_certificate.json"
    rs_eps = max(to_dec(r["eps_s_ub"]) for r in rs_rays.values())
    assert rs_eps < Decimal("1e-3")
    rs_disp = max(to_dec(r["curve_displacement_coeff_r4p5_ub"]) for r in rs_rays.values())
    rs_tail_terms = sum(int(n) for r in rs_rays.values() for n in r["n_tail_terms"].values())
    add_const("PubConstRayShiftRayCount", str(len(rs_rays)), "exact", len(rs_rays), rs_src,
              "len(corner_cap_proof_mpiv.ray_shift_cert.rays)",
              "Number of active triple rays treated by the series-coefficient corner-cap certifier")
    _, rs_eps_sci = fmt_sci_ceil(rs_eps, 2)
    add_const("PubConstRayShiftEpsSciHi", rs_eps_sci, "upper", rs_eps, rs_src,
              "max(corner_cap_proof_mpiv.ray_shift_cert.rays.*.eps_s_ub)",
              "Upper bound on the Lipschitz constant of the ray-shift map (and on the arclength distortion) on the corner caps")
    add_const("PubConstRayShiftDisplCoeffHi", fmt_ceil(rs_disp, 3), "upper", rs_disp, rs_src,
              "max(corner_cap_proof_mpiv.ray_shift_cert.rays.*.curve_displacement_coeff_r4p5_ub)",
              "Upper bound on the coefficient of r^4.5 in |D_true - D_trunc| (true triple curve versus explicit truncated ray shift)")
    add_const("PubConstRayShiftTailTermCount", f"{rs_tail_terms:,}".replace(",", "{,}"), "exact", rs_tail_terms, rs_src,
              "sum(corner_cap_proof_mpiv.ray_shift_cert.rays.*.n_tail_terms.*)",
              "Number of majorant terms carrying the discarded parts of the truncated ray series into the certified tails")
    add_const("PubConstRayShiftSymEnclCount", f"{int(rs_sym['n_enclosures_identical_to_image']):,}".replace(",", "{,}"),
              "exact", rs_sym["n_enclosures_identical_to_image"], rs_src,
              "corner_cap_proof_mpiv.ray_shift_cert.site_symmetry_exact.n_enclosures_identical_to_image",
              "Number of image-sector coefficient enclosures asserted endpoint-identical to the site-symmetry image of the active sector")
    _, rs_dy_sci = fmt_sci_ceil(rs_sym["diagnostic_max_abs_dyadic_difference_ub"], 2)
    add_const("PubConstRayShiftSymDyadDiffSciHi", rs_dy_sci, "upper", rs_sym["diagnostic_max_abs_dyadic_difference_ub"], rs_src,
              "corner_cap_proof_mpiv.ray_shift_cert.site_symmetry_exact.diagnostic_max_abs_dyadic_difference_ub",
              "Upper bound on |archived image-sector dyadic coefficient - exact site-symmetry image| (diagnostic)")

    # Round R1 (item 6): e48 edge asymptotics. The manuscript states that every proven two-sheet remainder
    # bound lies below the three-sheet expression kept as the certified constant; verify it in both certificates.
    e48_2a = rs["edge_asymptotics_e48_two_sheet"]["sheets"]
    e48_2b = c21_2b["sharp_corner_edge_diffs_r_le_0p065"]["e48_two_sheet"]
    assert len(e48_2a) == 4 and all(v["proven_bound_below_floor"] is True for v in e48_2a.values()), e48_2a
    assert all(to_dec(v["remainder_two_sheet_proven_ub"]) <= to_dec(v["certified_remainder_ub"]) for v in e48_2a.values())
    assert len(e48_2b) == 6 and all(v["proven_bounds_below_floor"] is True for v in e48_2b.values()), e48_2b

    # Round R2 (amendment log, checks 1-3): interior residual accounting on both tail paths. The manuscript
    # (App. A.1) states that the mixed tail is charged twice, that the pressure part of the first-product tails
    # is charged separately and vanishes only where the pressure coefficient does, that every premise is
    # asserted, and that the negative controls of the expansion-identity verification are detected; verify
    # these statements in the three certificates (no macro is derived from them).
    r2_real = c20v2_2a["corner_cap_proof_mpiv"]["interior_tail_cert"]["sectors"]
    r2_cx = s2_c43["cap_polydisk_interior_tail_cert"]["sectors"]
    assert to_dec(s2_c43["cap_r_tiny_k5"]) >= Decimal("1.8e-7"), s2_c43.get("cap_r_tiny_k5")
    assert len(r2_real) == 6 and len(r2_cx) == 6 and set(r2_real) == set(r2_cx)
    for r2_sec in list(r2_real.values()) + list(r2_cx.values()):
        r2_w = r2_sec["weights"]
        assert (int(r2_w["T1"]), int(r2_w["T2_mixed"]), int(r2_w["T3"])) == (1, 2, 1), r2_w
        assert to_dec(r2_w["pressure_first_tails"]) == Decimal("1.51"), r2_w
        assert all(p["holds"] is True and to_dec(p["margin_lb"]) >= 0 for p in r2_sec["premises"].values())
        r2_d_zero = to_dec(r2_sec["abs_pressure_coefficient_ub"]) == 0
        assert r2_sec["pressure_part_is_zero"] is r2_d_zero
        assert (to_dec(r2_sec["contributions_to_C_pde_ub"]["E_pressure_of_first_tails"]) == 0) is r2_d_zero
    assert all(v["chart_and_weights"]["all_inequalities_hold"] is True for v in r2_real.values())
    r2_tail = a1x["interior_tail_path_check"]
    assert r2_tail["consistent"] is True and r2_tail["negative_controls"]["all_detected"] is True
    assert all(v["calls_shared_routine_exactly_once"] is True and int(v["own_interior_products"]) == 0
               for v in r2_tail["tail_paths"].values())

    # --- Round R3 (docs/specs/S20v2_A1_R3_shifted_ray_enclosures.md, checks 1-3): shifted-ray enclosures ---
    # The manuscript (App. A.1) states that the Taylor tables of w and of both gradient components are kept
    # to order four on every active ray, that the remainders carry the derived powers 6 nu2 - 5 and 6 nu2 - 6
    # above their channels, that every charged constant is an asserted interval premise, that the cross-checks
    # agree, and that the negative controls of the expansion-identity verification are detected; verify these
    # statements in the two certificates.
    r3_enc = c20v2_2a["corner_cap_proof_mpiv"]["ray_enclosure_cert"]
    r3_rays = r3_enc["rays"]
    r3_src = "S20v2_gate20a2a_surrogate_certificate.json"
    assert set(r3_rays) == set(rs_rays) and int(r3_enc["n_rays"]) == len(r3_rays)
    assert int(r3_enc["constants"]["RAY_TAYLOR_ORDER"]) == 4 and to_dec(r3_enc["constants"]["RAY_CUT_MARGIN"]) >= 4
    r3_common_prems = {
        "actual_shift_below_legacy_bound", "arclength_disk_mapping", "arclength_distortion",
        "cap_arclength_range", "cubic_remainder_charge", "cubic_remainder_constant",
        "g2_tail_weight", "g2sq_tail_weight", "gradient_bound_on_neighbourhood",
        "hessian_bound_on_neighbourhood", "high_mode_weight", "kept_gradient_in_polydisk",
        "lipschitz_constant_of_normal_map", "neighbourhood_ratio_small", "numerator_bound",
        "taylor5_w_remainder_charge", "true_curve_in_neighbourhood", "two_sheet_contraction_constant",
    }
    r3_edge_prems = {
        "e48": {"inc_chart_contraction", "implicit_segment_in_neighbourhood"},
        "e8": {"e8_inc_chart_factor_le_one", "implicit_segment_in_neighbourhood"},
        "e12": {"mirror_angle_projection_factor_le_one"},
        "e24": {"mirror_angle_projection_factor_le_one"},
    }
    for r3_lbl, r3_ray in r3_rays.items():
        assert int(r3_ray["taylor_order_w_and_both_gradient_components"]) == 4
        r3_edge = r3_ray["edge"]
        assert set(r3_ray["premises"]) == (r3_common_prems | r3_edge_prems[r3_edge]), (r3_lbl, list(r3_ray["premises"]))
        assert int(r3_enc["n_premises_per_ray"][r3_lbl]) == len(r3_ray["premises"])
        assert all(p["holds"] is True and to_dec(p["margin_lb"]) >= 0 for p in r3_ray["premises"].values())
        r3_cf = r3_ray["chart_and_frame_factors"]
        if r3_edge == "e48":
            assert to_dec(r3_cf["inc_chart_factor_applied_ub"]) >= Decimal("1")
            assert to_dec(r3_cf["ang_linf_rotation_factor_applied_ub"]) >= Decimal("1.732")
        elif r3_edge == "e8":
            assert to_dec(r3_cf["inc_chart_factor_required_ub"]) <= Decimal("1")
        else:
            assert to_dec(r3_cf["mirror_angle_factor_required_ub"]) <= Decimal("1")
        r3_pw = r3_ray["remainder_radial_powers"]
        assert [int(x) for x in r3_pw["w"]["exponent_pair_na_nb"]] == [-5, 6]
        assert [int(x) for x in r3_pw["gradient"]["exponent_pair_na_nb"]] == [-6, 6]
        assert to_dec(r3_pw["w"]["excess_over_channel_lb"]) > 0 and to_dec(r3_pw["gradient"]["excess_over_channel_lb"]) > 0
        assert r3_ray["fourth_order_crosscheck"]["all_agree"] is True
        assert int(r3_ray["fourth_order_crosscheck"]["n_items"]) == 9
    assert int(r3_enc["n_premises"]) == sum(len(r["premises"]) for r in r3_rays.values())
    r3_comb = c20v2_2a["corner_cap_proof_mpiv"]["edge_cap_combination"]["channels"]
    assert set(r3_comb) == {"e12", "e24", "e8", "inc48", "ang48"}
    r3_chk = a1x["ray_fourth_order_check"]
    r3_ex = r3_chk["exact"]["statistics"]
    assert r3_chk["consistent"] is True and r3_chk["negative_controls"]["all_detected"] is True
    assert int(r3_chk["taylor_order_w_and_both_gradient_components"]) == 4
    assert {n.split(" | ")[0] for n in r3_chk["negative_controls"]["controls"]} == {
        "omitted_fourth_gradient_order", "insufficient_intermediate_cut",
        "invalid_radial_remainder_power", "omitted_inc_chart_or_frame_factor", "omitted_f2_foot_offset"}
    for lb in ("w24:ray2:e48", "w16:ray1:e48"):
        assert r3_chk["negative_controls"]["controls"][f"omitted_f2_foot_offset | {lb} main and sub"]["detected"]
    assert (int(r3_ex["n_table_checks"]) == int(r3_ex["n_kept_series_identical_at_higher_intermediate_cut"])
            == int(r3_ex["n_degree4_direct_contraction_identical"]) == int(r3_ex["n_items"]))
    assert int(r3_ex["n_degree4_coefficients_nonzero_in_R"]) > 0
    r3_ratio = max(to_dec(v) for v in r3_chk["remainder_sample_tests"]["max_ratio_remainder_over_bound"].values())
    assert 0 < r3_ratio < 1
    r3_pcounts = sorted({len(r["premises"]) for r in r3_rays.values()})
    r3_per_ray_tex = str(r3_pcounts[0]) if len(r3_pcounts) == 1 else rf"{r3_pcounts[0]}\text{{--}}{r3_pcounts[-1]}"
    r3_per_ray_raw = r3_pcounts[0] if len(r3_pcounts) == 1 else f"{r3_pcounts[0]}-{r3_pcounts[-1]}"
    add_const("PubConstRayEnclPremisePerRayCount", r3_per_ray_tex, "exact", r3_per_ray_raw, r3_src,
              "corner_cap_proof_mpiv.ray_enclosure_cert.n_premises_per_ray",
              "Number of executable interval premises checked on each active ray of the shifted-ray enclosure")
    add_const("PubConstRayEnclPremiseCount", str(int(r3_enc["n_premises"])), "exact", r3_enc["n_premises"], r3_src,
              "corner_cap_proof_mpiv.ray_enclosure_cert.n_premises",
              "Total number of executable interval premises of the shifted-ray enclosure (all active rays)")
    add_const("PubConstRayEnclExactItemCount", str(int(r3_ex["n_items"])), "exact", r3_ex["n_items"],
              "S20v2_A1_exact_expansion_identity.json", "ray_fourth_order_check.exact.statistics.n_items",
              "Number of (orbit, ray, sheet, function) items of the exact fourth-order Taylor verification of the ray path")
    add_const("PubConstRayEnclRemRatioHi", fmt_ceil(r3_ratio, 2), "upper", r3_ratio,
              "S20v2_A1_exact_expansion_identity.json",
              "max(ray_fourth_order_check.remainder_sample_tests.max_ratio_remainder_over_bound.*)",
              "Upper bound on the largest sampled ratio (actual order-5 Taylor remainder) / (certifier bound) on the ray path (ceil)")

    # --- Round R1, note N1: L^2 quadrature assembly of K_{3,hom,top} (Gate 20A-2B) ---
    k3p = c21_2b["inverse_and_garding"]["K3_pure_analytic"]
    k3b = k3p["graded_hom_breakdown"]
    k3_src = "S21_gate20a2b_inverse_certificate.json"
    k3_path = "inverse_and_garding.K3_pure_analytic"
    k3_disp = {}
    for k3_name, k3_val, k3_dec, k3_jp, k3_what in (
            ("PubConstKThreeTopBulkHi", k3b["M3_top_hom"], 4, "graded_hom_breakdown.M3_top_hom",
             "top-order Fermi-collar H^3 recovery constant in K_{3,hom,top}"),
            ("PubConstKThreeTopAinvOuterHi", k3b["dW_Ainv_top"], 4, "graded_hom_breakdown.dW_Ainv_top",
             "A^{-1} outer transfer added to the bulk channel of K_{3,hom,top}"),
            ("PubConstKThreeTopCornerHi", k3b["V3_top_hom"], 4, "graded_hom_breakdown.V3_top_hom",
             "top-order corner Mellin-Plancherel channel of K_{3,hom,top} (including the A^{-1} inner transfer)"),
            ("PubConstKThreeTopAinvInnerHi", k3b["dV_Ainv_top"], 4, "graded_hom_breakdown.dV_Ainv_top",
             "A^{-1} inner transfer contained in the corner channel of K_{3,hom,top}"),
            ("PubConstKThreeTopScalHi", k3b["scal_top_hom_ub"], 4, "graded_hom_breakdown.scal_top_hom_ub",
             "Wronskian/dual-cone scalar-extraction channel of K_{3,hom,top}"),
            ("PubConstKThreeConjFacHi", k3p["conj_fac_3_ub"], 6, "conj_fac_3_ub",
             "smooth-frame conjugacy Neumann factor ((1 - e_3)(1 - theta_res,3))^{-1}"),
            ("PubConstKThreeHomTopFourHi", k3p["K3_hom_top_ub"], 4, "K3_hom_top_ub",
             "certified K_{3,hom,top} (four decimals)")):
        k3_disp[k3_name] = Decimal(fmt_ceil(k3_val, k3_dec))
        add_const(k3_name, fmt_ceil(k3_val, k3_dec), "upper", k3_val, k3_src, f"{k3_path}.{k3_jp}",
                  f"Upper bound ({k3_dec} decimals, ceil) on the {k3_what}")
    # The displayed (upward-rounded) components, combined in L^2 quadrature exactly as in the
    # certifier, must reproduce a bound between the certified value and the printed 12.65.
    k3_quad = (((k3_disp["PubConstKThreeTopBulkHi"] + k3_disp["PubConstKThreeTopAinvOuterHi"]) ** 2
                + k3_disp["PubConstKThreeTopCornerHi"] ** 2
                + k3_disp["PubConstKThreeTopScalHi"] ** 2).sqrt()
               * k3_disp["PubConstKThreeConjFacHi"])
    k3_quad_up = k3_quad * (Decimal(1) + Decimal("1e-40"))  # Decimal sqrt is correctly rounded at 80 digits
    assert to_dec(k3p["K3_hom_top_ub"]) <= k3_quad_up <= Decimal("12.65"), k3_quad_up
    assert to_dec(k3b["dV_Ainv_top"]) < to_dec(k3b["V3_top_hom"])
    add_const("PubConstKThreeTopQuadFourHi", fmt_ceil(k3_quad_up, 4), "upper", k3_quad_up, k3_src,
              f"{k3_path} (graded_hom_breakdown.*, conj_fac_3_ub)",
              "L^2 quadrature of the displayed four-decimal components of K_{3,hom,top} times the displayed conjugacy factor (ceil)")

    # Write pub_macros.tex
    tex_lines = [
        "% ===========================================================================",
        "% AUTO-GENERATED BY paper3/scripts/generate_ssot_macros.py — DO NOT HAND-EDIT",
        "% Unidirectional SSOT constants extracted with strict Decimal directional",
        "% rounding (ROUND_FLOOR for lower bounds, ROUND_CEILING for upper bounds).",
        "% ===========================================================================",
        "",
    ]
    seen_names: set[str] = set()
    for rec in records:
        name = rec["name"]
        if name in seen_names:
            raise RuntimeError(f"Duplicate SSOT macro name: {name}")
        seen_names.add(name)
        tex_lines.append(f"% {rec['description']} [{rec['direction']}] ({rec['source_certificate']})")
        tex_lines.append(f"\\newcommand{{\\{name}}}{{{rec['value_tex']}}}")
    tex_lines.append("")
    MACROS_TEX.write_text("\n".join(tex_lines), encoding="utf-8")

    # Write ssot_constants.json
    ssot_payload = {
        "generator": "paper3/scripts/generate_ssot_macros.py",
        "rounding_policy": {
            "lower": "decimal.ROUND_FLOOR",
            "upper": "decimal.ROUND_CEILING",
            "exact": "exact integer or defined rational threshold",
            "diagnostic": "corroboration-only floating-point diagnostic (explicitly non-proof)",
        },
        "source_certificates_sha256": {
            "S19a_kelvin_weierstrass_cert.json": sha_19a,
            "S20v2_A1_exact_expansion_identity.json": sha_a1x,
            "S20v2_gate20a2a_surrogate_certificate.json": sha_20v2_2a,
            "S20v4_gate20a2a_supplement_certificate.json": sha_20v4_supp,
            "S21_gate20a2b_inverse_certificate.json": sha_21_2b,
            "S21_gate20a2c_theorem20a_certificate.json": sha_21_2c,
            "S21_gate20b_theorem20b_certificate.json": sha_21_20b,
            "S21_stage0_certificate.json": sha_21_s0,
            "S22_stage1_certificate.json": sha_22_s1,
            "S23_stage2_3_certificate.json": sha_23_s23,
        },
        "macro_count": len(records),
        "constants": {rec["name"]: rec for rec in records},
    }
    CONSTANTS_JSON.write_text(json.dumps(ssot_payload, indent=2) + "\n", encoding="utf-8")
    print(f"[OK] Generated {len(records)} directional SSOT macros -> {MACROS_TEX}")
    print(f"[OK] Wrote SSOT provenance ledger -> {CONSTANTS_JSON}")


if __name__ == "__main__":
    main()
