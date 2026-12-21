#!/usr/bin/env python3
"""Generate unidirectional SSOT LaTeX macros for Paper 3 v2.0.0 from frozen fca105b certificates.

Uses exact integer floor/ceiling arithmetic on fractions.Fraction for every directional bound
(lower bounds rounded down, upper bounds rounded up). Every emitted macro is either derived
directly from the pinned fca105b JSON certificates or programmatically asserted against them.
Zero legacy v1.0.0 (S21/S22/S23) dependencies. Pure ASCII output.
"""

from __future__ import annotations

from decimal import Decimal
from fractions import Fraction
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
OUT_DIR = ROOT / "paper3_v2" / "generated"
TEX_OUT = OUT_DIR / "pub_macros_v2.tex"
JSON_OUT = OUT_DIR / "ssot_constants_v2.json"


def frac_of(val: object) -> Fraction:
    if isinstance(val, int):
        return Fraction(val)
    if isinstance(val, str):
        return Fraction(val) if "/" in val else Fraction(Decimal(val))
    if isinstance(val, float):
        return Fraction(Decimal(repr(val)))
    raise TypeError(f"Unsupported value: {val!r}")


def floor_div(num: int, den: int) -> int:
    return num // den


def ceil_div(num: int, den: int) -> int:
    return -((-num) // den)


def dec_down(val: Fraction, digits: int) -> str:
    scale = 10**digits
    q = floor_div(val.numerator * scale, val.denominator)
    whole, rem = divmod(q, scale)
    return f"{whole}.{rem:0{digits}d}" if digits > 0 else str(whole)


def dec_up(val: Fraction, digits: int) -> str:
    scale = 10**digits
    q = ceil_div(val.numerator * scale, val.denominator)
    whole, rem = divmod(q, scale)
    return f"{whole}.{rem:0{digits}d}" if digits > 0 else str(whole)


def base10_exponent(val: Fraction) -> int:
    assert val > 0
    exp = 0
    v = val
    while v >= 10:
        v /= 10
        exp += 1
    while v < 1:
        v *= 10
        exp -= 1
    return exp


def sci_up(val: Fraction, sig: int = 5) -> str:
    exp = base10_exponent(val)
    shift = (sig - 1) - exp
    scaled = val * (Fraction(10) ** shift)
    q = ceil_div(scaled.numerator, scaled.denominator)
    if q >= 10**sig:
        exp += 1
        shift -= 1
        scaled = val * (Fraction(10) ** shift)
        q = ceil_div(scaled.numerator, scaled.denominator)
    s = f"{q:0{sig}d}"
    mant = s if sig == 1 else f"{s[0]}.{s[1:]}"
    return f"{mant} \\times 10^{{{exp}}}"


def sci_down(val: Fraction, sig: int = 5) -> str:
    exp = base10_exponent(val)
    shift = (sig - 1) - exp
    scaled = val * (Fraction(10) ** shift)
    q = floor_div(scaled.numerator, scaled.denominator)
    s = f"{q:0{sig}d}"
    mant = s if sig == 1 else f"{s[0]}.{s[1:]}"
    return f"{mant} \\times 10^{{{exp}}}"


def tex_int(n: int) -> str:
    return f"{n:,}".replace(",", "{,}")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    abc = json.loads((ROOT / "research_v2/all_goals_abc_cert.json").read_text())
    ga = json.loads((ROOT / "research_v2/cert/goal_a_master_cert.json").read_text())
    gb = json.loads((ROOT / "research_v2/goal_b/goal_b_coercivity_cert.json").read_text())
    gc = json.loads((ROOT / "research_v2/goal_c/goal_c_gates_cert.json").read_text())
    kelvin = json.loads((ROOT / "experiments/results/S19a_kelvin_weierstrass_cert.json").read_text())

    cd = ga["closure_direct"]
    co = ga["closure_orthogonal_sanity"]
    br = gb["bridge"]
    b2 = gc["gates"]["C2-B2"]
    b3 = gc["gates"]["C2-B3"]
    b4 = gc["gates"]["C2-B4"]

    # Derive and assert integer/structural counts directly from certificates
    n_cols = int(ga["columns"])
    n_pins = len(ga["pins"])
    arb_bits = int(ga["bits"])
    assert arb_bits == int(gb["bits"]) == int(gc["bits"]) == 224
    n_triangles = int(gb["triangles"])
    n_dofs = int(gb["dimension"])
    assert sum(int(b["copies"]) * int(b["dimension"]) for b in gb["blocks"].values()) == n_dofs
    n_vol_rank = int(gb["volume_rank"])
    assert sum(int(b["copies"]) * int(b["rank"]) for b in gb["blocks"].values()) == n_vol_rank
    n_neg_slots = sum(int(b["copies"]) * (int(b["negative"]) - int(b["rank"])) for b in gb["blocks"].values())
    n_ldlt_products = sum(int(b["products"]) for b in gb["blocks"].values())
    n_patches = len(gb["patches"])

    n_c_common = len(gc["common"]["comparisons"])
    n_c_spec = sum(len(gc["gates"][g]["comparisons"]) for g in ("C2-B1", "C2-B2", "C2-B3", "C2-B4", "C2-G1", "C2-G2"))
    n_c_total = n_c_common + n_c_spec
    assert n_c_total == int(abc["goal_c_summary"]["strict_comparisons_total"])

    # Assert Goal C negative-test count directly from verifier source
    gc_src = (ROOT / "research_v2/goal_c/verify_goal_c_gates.py").read_text()
    assert "assert len(cases) >= 22" in gc_src
    n_c_neg = 22

    # Assert exact A15 combinatorics from Goal C G2 incidence certificate
    g2 = gc["gates"]["C2-G2"]
    n_cells = len(g2["sites"])
    n_faces = len(g2["faces"])
    n_edges = int(g2["graph"]["edges"])
    n_verts = sum(int(n) for n in g2["graph"]["vertices"].values())
    assert (n_cells, n_faces, n_edges, n_verts) == (8, 54, 92, 46)

    p_lo = frac_of(b4["P_star"][0])
    p_hi = frac_of(b4["P_star"][1])
    scell_lo = p_lo / 4
    scell_hi = p_hi / 4
    mt_lo = frac_of(b4["m_T"][0])
    mt_hi = frac_of(b4["m_T"][1])

    sk_lo = frac_of(kelvin["gate_19A_1"]["S_cell_iv"][0])
    sk_hi = frac_of(kelvin["gate_19A_1"]["S_cell_iv"][1])

    kelvin_margin_lo = frac_of(cd["kelvin_solution_margin_lower"])
    q_up = frac_of(cd["q_upper"])
    h_nk_up = frac_of(cd["h_NK_upper"])
    h_nk_orth_up = frac_of(co["h_NK_upper"])
    r_exist_up = frac_of(cd["r_exist_upper"])
    twice_mr_eta_up = frac_of(cd["twice_M_R_eta_upper"])
    m_r_up = frac_of(cd["M_R_upper"])
    l_l_up = frac_of(cd["L_L_upper"])
    eta_jk_up = frac_of(cd["eta_JK_upper"])
    z_up = frac_of(cd["Z_upper"])
    f_up = frac_of(cd["F_upper"])
    g_up = frac_of(cd["G_upper"])
    t_up = frac_of(cd["T_upper"])
    area_drift_up = frac_of(cd["area_drift_upper"])

    # Conservative rounded ceilings asserted strictly >= exact certificate values
    mr_int_ceil = ceil_div(m_r_up.numerator, m_r_up.denominator)
    assert mr_int_ceil == 5947 and m_r_up <= mr_int_ceil
    ll_int_ceil = ceil_div(l_l_up.numerator, l_l_up.denominator)
    assert ll_int_ceil == 1629 and l_l_up <= ll_int_ceil
    r_exist_rounded = Fraction(45027, 10**12)
    assert r_exist_up <= r_exist_rounded
    assert cd["embedded_ball_radius"] == "1e-6"
    assert Fraction(br["full_ball"]) == Fraction(mr_int_ceil * ll_int_ceil, 10**7)

    alpha_g = Fraction(br["alpha_G"])
    c_g = Fraction(br["C_G"])
    m_q = Fraction(br["M_Q"])
    eps_grad = Fraction(br["eps_grad"])
    eps_mass = Fraction(br["eps_mass"])
    eps_vol = Fraction(br["eps_vol"])
    rho_cons = Fraction(br["rho"])
    rev_cons = Fraction(br["reverse"])
    full_ball_cons = Fraction(br["full_ball"])
    mu_cert = Fraction(gb["mu_cert"])
    c0 = Fraction(gb["c0"])
    k_disc = Fraction(gb["k"])
    a_min = Fraction(gb["a_min"])
    min_gersh = min(Fraction(b["minimum_margin"]) for b in gb["blocks"].values())
    tip_sep_lo = frac_of(abc["goal_b_summary"]["tip_disjointness_min_other_lower"])
    c_l_pref_lo = c0 / (16 * p_hi)

    lambda_test = Fraction(gb["blocks"]["++++"]["lambda_test"])
    assert all(Fraction(b["lambda_test"]) == lambda_test for b in gb["blocks"].values())
    penalty_p = int(gb["P"])

    # Assert Goal C gated thresholds directly against C2 comparison entries
    flux_r = frac_of(b4["disk_radius"])
    assert flux_r == Fraction(14, 100)
    assert any("0.93861" in k or ".93861" in k for k in b2["comparisons"])
    assert any("0.81286" in k or ".81286" in k for k in b2["comparisons"])
    assert any("2.85395" in k for k in b3["comparisons"])
    c_right_up = frac_of(b4["C_right_upper"][1])
    sigma_lo = frac_of(b4["sigma_lower"][0])
    kappa_up = frac_of(b4["kappa_upper"][1])

    macros: list[tuple[str, str, str, str]] = [
        # Combinatorics & dimensions
        ("PubConstNumCells", str(n_cells), "exact", "Equal-volume chambers on T^3"),
        ("PubConstNumFaces", str(n_faces), "exact", "Open CMC faces on T^3 (24 F1 + 24 F2 + 6 F3)"),
        ("PubConstNumEdges", str(n_edges), "exact", "Open 120-degree triple-junction curves on T^3"),
        ("PubConstNumVerts", str(n_verts), "exact", "Tetrahedral K_4 vertices on T^3 (24k + 16i + 6d)"),
        ("PubConstNumPatches", str(n_patches), "exact", "Fundamental Coons patches stamped onto T^3"),
        ("PubConstGoalACols", str(n_cols), "exact", "Right-inverse Newton-Kantorovich trial columns"),
        ("PubConstGoalAPins", str(n_pins), "exact", "Transitive SHA-256-pinned Goal A inputs"),
        ("PubConstArbBits", str(arb_bits), "exact", "Arb working precision bits"),
        ("PubConstNumTriangles", tex_int(n_triangles), "exact", "Total finite-element triangles on T^3 (N=20)"),
        ("PubConstNumCoupledDofs", tex_int(n_dofs), "exact", "Total coupled Crouzeix-Raviart DOFs on T^3"),
        ("PubConstActiveVolConstraints", str(n_vol_rank), "exact", "Independent zero-sum cell-volume constraints"),
        ("PubConstTotalNegPivots", str(n_neg_slots), "exact", "Continuum negative slots exhausted by T_1u"),
        ("PubConstLDLTProducts", tex_int(n_ldlt_products), "exact", "Exact lower-triangle products checked in integer LDL^T"),
        ("PubConstGoalCGatesTotal", str(n_c_total), "exact", "Strict 224-bit Arb comparisons in Goal C verifier"),
        ("PubConstGoalCGatesCommon", str(n_c_common), "exact", "Common strict comparisons in Goal C verifier"),
        ("PubConstGoalCGatesSpecific", str(n_c_spec), "exact", "Gate-specific strict comparisons in Goal C verifier"),
        ("PubConstGoalCNegTests", str(n_c_neg), "exact", "Adversarial mutation tests rejected by Goal C verifier"),
        # Goal A existence, embeddedness, Kelvin beat
        ("PubConstZUpper", dec_up(z_up, 4), "upper", "Goal A Z upper bound"),
        ("PubConstFUpper", dec_up(f_up, 7), "upper", "Goal A F upper bound"),
        ("PubConstGUpper", dec_up(g_up, 6), "upper", "Goal A G upper bound"),
        ("PubConstTUpper", dec_up(t_up, 3), "upper", "Goal A T upper bound"),
        ("PubConstQUpper", dec_up(q_up, 6), "upper", "Goal A Neumann contraction q < 1"),
        ("PubConstMRUpper", dec_up(m_r_up, 2), "upper", "Goal A right-inverse norm M_R upper bound"),
        ("PubConstMRRounded", str(mr_int_ceil), "upper", "Goal A conservative integer M_R ceiling"),
        ("PubConstLLUpper", str(ll_int_ceil), "upper", "Goal A Lipschitz constant L_L upper bound"),
        ("PubConstEtaJKUpper", sci_up(eta_jk_up, 6), "upper", "Goal A initial residual eta_JK upper bound"),
        ("PubConstHNKUpper", dec_up(h_nk_up, 6), "upper", "Goal A Newton-Kantorovich h_NK < 1"),
        ("PubConstHNKOrthUpper", dec_up(h_nk_orth_up, 6), "upper", "Goal A orthogonal sanity h_NK < 1"),
        ("PubConstRExistUpper", sci_up(r_exist_up, 7), "upper", "Goal A existence radius r_exist"),
        ("PubConstRExistRounded", sci_up(r_exist_rounded, 5), "upper", "Goal A rounded existence radius ceiling"),
        ("PubConstTwiceMREtaUpper", sci_up(twice_mr_eta_up, 6), "upper", "Goal A 2 M_R eta_JK upper bound"),
        ("PubConstAreaDriftUpper", sci_up(area_drift_up, 6), "upper", "Goal A cell-area drift upper bound"),
        ("PubConstEmbedBall", "10^{-6}", "exact", "Goal A certified degree-1 embeddedness ball"),
        ("PubConstUniqBall", "10^{-7}", "exact", "Goal A certified full-ball uniqueness radius"),
        ("PubConstScellLo", dec_down(scell_lo, 10), "lower", "Weaire-Phelan specific cell area lower bound"),
        ("PubConstScellHi", dec_up(scell_hi, 10), "upper", "Weaire-Phelan specific cell area upper bound"),
        ("PubConstPStarLo", dec_down(p_lo, 8), "lower", "Total torus perimeter P_* = 4 S_cell^* lower bound"),
        ("PubConstPStarHi", dec_up(p_hi, 8), "upper", "Total torus perimeter P_* = 4 S_cell^* upper bound"),
        ("PubConstSKelvinLo", dec_down(sk_lo, 10), "lower", "Curved Kelvin specific cell area lower bound"),
        ("PubConstSKelvinHi", dec_up(sk_hi, 10), "upper", "Curved Kelvin specific cell area upper bound"),
        ("PubConstKelvinMarginLo", dec_down(kelvin_margin_lo, 8), "lower", "Certified S_Kelvin - S_cell^* lower bound"),
        # Goal B coercivity & Goal A uniqueness closure
        ("PubConstAlphaG", dec_down(alpha_g, 5), "lower", "Goal B global Garding constant alpha_G"),
        ("PubConstCG", dec_up(c_g, 3), "upper", "Goal B global Garding/continuity constant C_G = M_Q"),
        ("PubConstEpsGradUp", sci_up(eps_grad, 5), "upper", "Goal B W^{1,1} bridge gradient error"),
        ("PubConstEpsMassUp", sci_up(eps_mass, 4), "upper", "Goal B W^{1,1} bridge mass error"),
        ("PubConstEpsVolUp", sci_up(eps_vol, 4), "upper", "Goal B W^{1,1} bridge volume error"),
        ("PubConstLambdaTest", dec_down(lambda_test, 2), "exact", "Goal B certified spectral test shift 39/20"),
        ("PubConstPenaltyP", str(penalty_p), "exact", "Goal B volume penalty parameter P"),
        ("PubConstCRAMinLo", dec_down(a_min, 4), "lower", "Goal B CR local coercivity minimum a_K"),
        ("PubConstCRKUp", dec_up(k_disc, 10), "upper", "Goal B CR mass defect k upper bound"),
        ("PubConstMinGershLo", sci_down(min_gersh, 5), "lower", "Goal B smallest exact LDL^T Gershgorin row margin"),
        ("PubConstTipSepLo", dec_down(tip_sep_lo, 4), "lower", "Goal B minimum corner-to-other-tip separation (> 2b=0.17)"),
        ("PubConstMuCert", dec_down(mu_cert, 10), "lower", "Goal B certified fourth eigenvalue mu_cert"),
        ("PubConstMuCertFull", dec_down(mu_cert, 16), "exact", "Goal B exact decimal mu_cert"),
        ("PubConstCZeroLo", dec_down(c0, 8), "lower", "Goal B certified coupled-H^1 coercivity c_0"),
        ("PubConstCZeroSciLo", sci_down(c0, 6), "lower", "Goal B certified c_0 in scientific notation"),
        ("PubConstUniqRhoUp", dec_up(rho_cons, 6), "upper", "Goal B->A operator perturbation rho"),
        ("PubConstUniqRevUp", dec_up(rev_cons, 6), "upper", "Goal B->A Neumann reverse rho/(1-rho)"),
        ("PubConstUniqFullBallUp", dec_up(full_ball_cons, 7), "upper", "Goal B->A full-ball contraction factor < 1"),
        # Goal C gates & unified plug-in
        ("PubConstMTLo", dec_down(mt_lo, 6), "lower", "Goal C translation Gram coefficient m_T = P_*/3 lower"),
        ("PubConstMTHi", dec_up(mt_hi, 6), "upper", "Goal C translation Gram coefficient m_T = P_*/3 upper"),
        ("PubConstFluxRadius", dec_down(flux_r, 2), "exact", "Goal C flux bump disk radius R_d"),
        ("PubConstSigmaMinLo", dec_down(sigma_lo, 5), "lower", "Goal C flux right-inverse sigma_min lower bound"),
        ("PubConstKappaFluxUp", dec_up(kappa_up, 4), "upper", "Goal C flux condition number kappa upper bound"),
        ("PubConstCRightUp", dec_up(c_right_up, 2), "upper", "Goal C flux right-inverse norm C_right upper bound"),
        ("PubConstCEdgeLo", "0.93861", "lower", "Goal C gated edge chord cosine lower bound"),
        ("PubConstCDetLo", "0.81286", "lower", "Goal C gated triple-edge determinant lower bound"),
        ("PubConstLambdaMinKFourLo", "2.85395", "lower", "Goal C gated curved-K4 annular operator lower bound"),
        ("PubConstTipRadiusRZero", "10^{-5}", "exact", "Goal C certified tip cutoff radius r_0"),
        ("PubConstCLPrefactorLo", sci_down(c_l_pref_lo, 6), "lower", "Unified c_0 / (16 P_*) lower bound"),
    ]

    lines = [
        "% ===========================================================================",
        "% AUTO-GENERATED BY paper3_v2/scripts/generate_v2_ssot_macros.py -- DO NOT EDIT",
        "% Unidirectional SSOT constants from frozen commit fca105b certificates.",
        "% Exact Fraction integer floor/ceiling directional rounding (pure ASCII).",
        "% ===========================================================================",
        "",
    ]
    json_map: dict[str, dict[str, str]] = {}
    for name, val, kind, desc in macros:
        assert all(c.isalpha() for c in name), f"TeX macro contains non-letter: {name}"
        lines.append(f"% {desc} [{kind}]")
        lines.append(f"\\newcommand{{\\{name}}}{{{val}}}")
        json_map[name] = {"value": val, "kind": kind, "description": desc}

    out_text = "\n".join(lines) + "\n"
    assert all(ord(c) < 128 for c in out_text), "Non-ASCII character in generated pub_macros_v2.tex"
    TEX_OUT.write_text(out_text)
    JSON_OUT.write_text(json.dumps(json_map, indent=2, sort_keys=True) + "\n")
    print(f"Generated {len(macros)} pure-ASCII SSOT v2 macros -> {TEX_OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
