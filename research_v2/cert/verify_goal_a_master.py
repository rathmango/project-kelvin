#!/usr/bin/env python3
"""Master Goal A Unconditional Closure Verifier (224-bit Arb + exact FLINT).

Assembles all pinned C1 and C2 224-bit interval certificates on the frozen
P4-C smooth welded center, sums the five exact signed-integer 797x797
material Gram matrices (global 91-row affine+pressure, Zone 1 outer bulk,
Zone 2 outer cap annuli, Zone 3 deep cap annuli, and P10-C1v3 terminal
subcaps) and the three exact finite strong Gram matrices (Zones 1-3) with
zero intermediate rounding, proves generalized operator bounds via 224-bit
Arb Cholesky congruence, and certifies:

  1. Right-inverse Newton-Kantorovich EXISTENCE of an exact zero u* of F
     in B_bar(r_exist) subset B(1e-7) subset B(1e-6) (unique in the affine
     slice u_tilde + R(Y); requires NO Fredholm index theorem).
  2. Global embeddedness (deg = 1 on B(1e-6)) of the 46-vertex, 92-edge,
     54-face, 8-cell Pm-3n equal-volume CMC Plateau foam on fixed T^3.
  3. Curved Kelvin area beat S_K - S_cell^* >= 0.01793566 > 0.

Full-ball uniqueness in B(1e-7) and two-sided invertibility are tracked
separately as [CONDITIONAL on ker DF(u_tilde) = 0] (discharged either by
a complete Fredholm index-zero proof or via Green's identity + Goal B
symmetric second-variation coercivity).

Modes:
  default   : builds goal_a_master_cert.json (~13 s) from SHA-pinned C1/C2 certs.
  --verify  : re-runs master closure (~13 s) and asserts byte-identical match.
  --deep    : chains upstream --verify replays across the C1/C2 stack before
              running master verification (takes ~70-90 min on 8 workers).
"""
import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Python assertions must be enabled (do not pass -O).")
assert __debug__
sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "goal_a_master_cert.json"
N = 797

DISPROVED_P6A_LITERALS = ("2202e-15", "5885e-13", "2.202e-12", "5.885e-10")

MASTER_PINS = {
    "research_v2/cert/c1_curves_and_traces.py":
        "9c200695c939ef9a9bfee1dc48f4cadb89d9369e92cc19262854e60c134a63ff",
    "research_v2/cert/c1_curves_cert.json":
        "801fb09b99a09224eefe4b2658b4423237345094bc652559a6536bf8b399b626",
    "research_v2/cert/c1_charts_complete.py":
        "ca242da3aa807316e6ab1036a9889d6d73b7a3d53622569ca86528dd4116fdd3",
    "research_v2/cert/c1_charts_cert.json":
        "8485755889ab3d523411bc93ce176c3725af3aa2b1da69b591d67ca83dceb4e7",
    "research_v2/cert/c1_bulk_residual_and_area.py":
        "65373da9720349b18f6484d8ce53a8f710bbba9bcbec6b05b40f4df27ad91aa7",
    "research_v2/cert/c1_bulk_cert.json":
        "0c46e5d6aabd46614c5e718fbf1e7e2b7926b4a54f9b23042e37d78f8f444996",
    "research_v2/cert/c2_projector_and_tails.py":
        "92f6bc746c75fb39e108f05ee361dc0917a838bd8a95e34c6f1242628c85a1bf",
    "research_v2/cert/c2_unified_design_and_tails.py":
        "7f11f846a252a1c7e1a01b1e81fe6d8880d241a95272419354bb6202713326e2",
    "research_v2/cert/c2_unified_trial_design.npz":
        "428bea62ab85d82b04edb29a70899732b1e1950d5a580e920eeff62fd23e49b6",
    "research_v2/cert/c2_unified_tails_cert.json":
        "4cded647dfe97d5166d5491915490c3b104a2ec4fddbf61725d112815cc30a6f",
    "research_v2/cert/c2_interior_grams_and_closure.py":
        "35718375c0e8320c6756b6d84369bddda276c9538dd76ddd4f108760a37b5aa0",
    "research_v2/cert/c2_interior_closure_cert.json":
        "c3acc846014f112e41778c16b424abb1af83678b4310b95514a2b385402d567d",
    "research_v2/cert/c2_zone1_bulk_grams.py":
        "2115293361224eb5149054cd70036814a4063393c5eb2fe0d7a3a590e9276022",
    "research_v2/cert/c2_zone1_bulk_cert.json":
        "112acaab0e6c3f37df647b90f75568110e775dcc375412a9d64f9154fc6dc481",
    "research_v2/cert/c2_zone2_cap_outer_grams.py":
        "a080d5bb3a7441d0e5c12bd53159f3d4dd0dd4e3573122aa3335184c9ac0d4d3",
    "research_v2/cert/c2_zone2_cap_outer_cert.json":
        "f80ef1d62b27d6d87c0f907bd32e1495a4d43c9a3867866fc5f7b79157c09b6c",
    "research_v2/cert/c2_zone3_cap_deep_grams.py":
        "bb8462a2a002aad6d22bb938ce4d6ee3f67db47c3dab7b88150ce770c86dd7b7",
    "research_v2/cert/c2_zone3_cap_deep_cert.json":
        "bb9c5d47f5c47dd1cfcc9932610515c726309cb441e098e8d58d2319106cf036",
    "research_v2/verify_p3a_bounds.py":
        "4a90b67ddf7d77052d4caf9efafc70a3840f7192ab449a8ca2f16a366f31ee0c",
    "research_v2/verify_p4b_guards_and_L.py":
        "a0f3265176a5503f6cca300822bd05ba467b790f49c38889df9dddf787d1696b",
    "research_v2/verify_p7a_slepian_budget.py":
        "555df7913ffa7f4e2c5d27a25da0a0cebb57bab5a5f128a5abeb20a07404d133",
    "research_v2/exact_smooth_center.py":
        "53c911cf0461f54c6faede9f41835a314e9ace999297eafb3a1e6c6327e0020a",
    "research_v2/p6a_chart_results.json":
        "8aa9f1a9ce1ab38080f8ecacca0318edf5b510e60fc4e9a1fb70670370f5f575",
    "experiments/results/S19a_kelvin_weierstrass_cert.json":
        "3e09c7fa0b331d022ba3ed2b8ec903e5875434cb76140e25c36a2b3b357b4525",
    "experiments/results/S20v2_gate20a2a_surrogate_certificate.json":
        "681ac5e6bad58eac8e661856a5c62cb0e225b812190798714a24d6882c8044c8",
}


def ensure_backend():
    try:
        import flint
        import mpmath
        import numpy
    except ImportError as exc:
        message = "Install python-flint==0.9.0, numpy, mpmath"
        home = Path.home()
        uv = home / ".cache/uv/archive-v0"
        exe = home / ".local/share/uv/python/cpython-3.13-macos-aarch64-none/bin/python3.13"
        if not uv.is_dir() or not os.access(exe, os.X_OK):
            raise RuntimeError(message) from exc
        packages = []
        for key in ("python_flint-0.9.0", "numpy-2.5.5", "mpmath-*"):
            matches = sorted(uv.glob(f"*/lib/python3.13/site-packages/{key}.dist-info"))
            if not matches:
                raise RuntimeError(message) from exc
            packages.append(matches[0].parent)
        path = os.pathsep.join(map(str, packages))
        if sys.executable == str(exe) and os.environ.get("PYTHONPATH") == path:
            raise RuntimeError(message) from exc
        os.execve(exe, [str(exe), "-B", str(Path(__file__).resolve()), *sys.argv[1:]],
                  dict(os.environ, PYTHONPATH=path))
    assert flint.__version__ == "0.9.0"
    flint.ctx.prec = 224
    flint.ctx.threads = 1


ensure_backend()
import flint  # noqa: E402
import numpy as np  # noqa: E402
from flint import arb as R  # noqa: E402

sys.path.insert(0, str(HERE))
import c2_interior_grams_and_closure as core  # noqa: E402

base = core.base
trial = core.trial
upper, lower, norm = base.upper, base.lower, base.norm


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def assert_no_disproved_literals(obj, label: str):
    raw = json.dumps(obj, sort_keys=True)
    for bad in DISPROVED_P6A_LITERALS:
        assert bad not in raw, f"Disproved P6-A literal {bad!r} leaked into consumed block {label}"


def verify_pins():
    pins = {}
    for rel, expected in MASTER_PINS.items():
        actual = sha256(ROOT / rel)
        assert actual == expected, (rel, actual, expected)
        pins[rel] = actual
    core_pins, bulk, charts, curves, prior = core.pinned()
    for rel, digest in core_pins.items():
        if rel in pins:
            assert pins[rel] == digest, (rel, pins[rel], digest)
        else:
            pins[rel] = digest
    interior = json.loads((HERE / "c2_interior_closure_cert.json").read_bytes())
    z1 = json.loads((HERE / "c2_zone1_bulk_cert.json").read_bytes())
    z2 = json.loads((HERE / "c2_zone2_cap_outer_cert.json").read_bytes())
    z3 = json.loads((HERE / "c2_zone3_cap_deep_cert.json").read_bytes())

    # Cross-check that every zone certificate pins the exact same upstream artifacts.
    for name, cert in (("interior", interior), ("zone1", z1), ("zone2", z2), ("zone3", z3)):
        assert cert["bits"] == 224, (name, cert["bits"])
        for rel, digest in cert["pins"].items():
            if rel in pins:
                assert pins[rel] == digest, (name, rel, digest, pins[rel])
    assert interior["source_sha256"] == pins["research_v2/cert/c2_interior_grams_and_closure.py"]
    assert z1["source_sha256"] == pins["research_v2/cert/c2_zone1_bulk_grams.py"]
    assert z2["source_sha256"] == pins["research_v2/cert/c2_zone2_cap_outer_grams.py"]
    assert z3["source_sha256"] == pins["research_v2/cert/c2_zone3_cap_deep_grams.py"]

    # Explicit F-04 / F-05 / F-06 guard: verify exact consumed sub-block statuses and zero
    # leakage of disproved P6-A literals into any consumed block.
    assert bulk["replacement_status"].startswith("[PROVED]")
    assert bulk["P7A"]["guard_change"] == ["2e-10", "8e-9"]
    assert_no_disproved_literals(bulk["P7A"]["after"], "bulk.P7A.after")
    assert_no_disproved_literals(prior["transfer"], "prior.transfer")
    assert interior["affine"]["status"] == "[PROVED]"
    assert interior["volume"]["status"].startswith("[PROVED]")
    return pins, bulk, charts, curves, prior, interior, z1, z2, z3


def verify_coverage_and_seams(bulk, charts, curves, prior, interior, z1, z2, z3):
    # Upstream C1 + P10-C1v3 conditions (32/32 chart guards, Gin defect, Wachspress, etc.).
    defect = core.conditions(bulk, charts, curves, prior)
    assert defect < R("3.211e-14")
    partition_info = core.partition(bulk, charts, curves)

    # Zone statuses and exact zero affine-row duplication outside P10-C2.
    assert interior["affine"]["status"] == "[PROVED]"
    assert interior["affine"]["rows"] == 91
    assert interior["affine"]["scale_exponent"] == -188
    assert interior["affine"]["gram_spectral_error_upper"] == "1e-48"
    assert interior["volume"]["status"].startswith("[PROVED]")
    assert z1["status"] == "[PROVED]" and z1["targets"] == "[PROVED]"
    assert z1["columns"] == N and z1["affine_pressure_rows_added"] == 0
    assert z2["status"] == "[PROVED]" and z2["targets"] == "[PROVED]"
    assert z2["columns"] == N and z2["affine_pressure_rows_added"] == 0
    assert z3["status"] == "[PROVED]" and z3["columns"] == N
    assert z3["domain"]["affine_block"] is False

    # Seam compatibility across Terminal (u <= -32), Zone 3 ([-32,-14]),
    # Zone 2 ([-14, log 0.040]), and Zone 1 (dist >= 0.0310).
    assert prior["tail"]["U"] == 32
    assert z3["domain"]["u"] == [-32, -14]
    assert z2["coverage"]["inner"] == "-14"
    assert z2["coverage"]["outer"] == "log(.040)"
    assert z2["coverage"]["q_zero_above_r"] == ".030"
    assert z2["coverage"]["zone1_radius"] == ".031"
    assert z1["coverage"]["physical_cut"] in (".031", "0.031", 0.031)
    z1_cut = R(".031")

    rim_lowers = [R(s["outer_rim_lower"]) for s in z2["coverage"]["sites"]]
    collar_d_lowers = [R(s["collar_d_lower"]) for s in z2["coverage"]["sites"]]
    bubble_uppers = [R(s["bubble_disk_upper"]) for s in z2["coverage"]["sites"]]
    assert len(rim_lowers) == 6
    min_rim = min(rim_lowers, key=lambda x: float(x.lower()))
    min_collar_d = min(collar_d_lowers, key=lambda x: float(x.lower()))
    max_bubble_d = max(bubble_uppers, key=lambda x: float(x.upper()))
    assert min_rim > R(".0339092") > z1_cut
    assert max_bubble_d < R(".01323") < R(".02625") < min_collar_d

    # Cone cutoffs vanish strictly outside r = 0.030, and r <= 0.030 => d < 0.0310.
    cap_d_over_r = R(charts["comparison"]["cap_d_over_r"]["upper"])
    assert cap_d_over_r * R(".030") < z1_cut

    return dict(
        status="[PROVED]",
        Gin_defect_upper=upper(defect),
        terminal_u_upper=-32,
        zone3_u=[-32, -14],
        zone2_u=["-14", "log(.040)"],
        zone1_physical_cut=upper(z1_cut),
        zone2_outer_rim_min_lower=lower(min_rim),
        zone2_collar_d_min_lower=lower(min_collar_d),
        zone2_bubble_support_max_upper=upper(max_bubble_d),
        cap_r030_d_max_upper=upper(cap_d_over_r * R(".030")),
        overlap_collar_pure_u_global=True,
        affine_pressure_rows_counted_once=91,
        consumed_subblocks_verified=dict(
            c1_bulk_replacement_status=bulk["replacement_status"],
            c1_bulk_p7a_guard_change=bulk["P7A"]["guard_change"],
            c2_interior_affine_status=interior["affine"]["status"],
            c2_interior_volume_status=interior["volume"]["status"],
            c2_interior_obsolete_complement_unused=True,
            disproved_p6a_literals_absent=True,
        ),
        face_partitions=partition_info,
    ), defect


def tighten_price(gram, bits, defect, error=R(0), decimals=4):
    """Propose a tight decimal upper bound via float64 eigvalsh, then prove it in 224-bit Arb."""
    g_arb = base.scale(gram, bits)
    g_f64 = np.array([[float(x.mid()) for x in row] for row in g_arb.tolist()], dtype=np.float64)
    g_f64 = 0.5 * (g_f64 + g_f64.T)
    lam_max = float(np.linalg.eigvalsh(g_f64)[-1])
    raw = math.sqrt(max(0.0, (lam_max + float(error.upper())) / (1.0 - float(defect.upper()))))
    step = 10 ** (-decimals)
    ticks = math.ceil(raw / step) + 2
    for bump in (0, 2, 5, 10, 25):
        cand_str = f"{(ticks + bump) * step:.{decimals}f}"
        cand = R(cand_str)
        try:
            cert = core.spectral(gram, bits, cand, error=error, defect=defect)
            return cand, cert, raw
        except AssertionError:
            continue
    raise AssertionError(f"Arb Cholesky congruence failed near raw={raw}")


def unpack_exact(block, expected_exp):
    assert block["spectral_error"] == 0
    m = block["matrix"]
    assert m["n"] == N and m["exponent"] == expected_exp
    mat = core.unpack(m)
    assert mat.nrows() == mat.ncols() == N and mat == mat.transpose()
    return mat


def compute_closure(Z_val, F_val, v_fin, tail, edge, transfer, bulk, defect):
    gain = (1 - defect).rsqrt()
    V = gain * (v_fin + R(tail["volume_upper"]))
    G_edge = gain * R(edge["norm_upper"])
    G = norm([G_edge, V])

    c_p = R(transfer["cp"])
    c_tr = R(transfer["ctr"])
    scale_ml = (1 + c_p**2).sqrt()
    assert scale_ml <= R(transfer["scale"]) and scale_ml < R("1.07645")

    F_prime = F_val + c_tr * Z_val
    Z_prime = scale_ml * Z_val
    z_star = Z_prime + 26 * F_prime
    h_star = G + R("42.2") * F_prime

    beta = R(bulk["P7A"]["after"]["beta"][1])
    b_har = R(bulk["P7A"]["after"]["b_har"][1])
    assert beta < R(".170473") and b_har < R("85.6852")

    q = norm([beta, h_star])
    assert q < 1, f"Contraction failed: q={q}"
    T = norm([b_har, z_star]) / (1 - q)
    M_R = norm([26 + R("42.2") * T, T])

    L_L = R(1629)
    eta = R(bulk["combined"]["eta_JK"][1])
    h_NK = 2 * (M_R**2) * L_L * eta
    assert h_NK < 1, f"Right-inverse Newton-Kantorovich failed: h_NK={h_NK}"

    root_disc = (1 - h_NK).sqrt()
    # Right-inverse Newton-Kantorovich on G(y) = F(x_0 + R y) (no index theorem needed):
    # ||y*|| <= (1 - sqrt(1 - h_NK)) / (L_L * M_R^2), ||x* - x_0|| <= M_R ||y*|| = r_exist.
    r_exist = (1 - root_disc) / (M_R * L_L)
    r_two_M_eta = 2 * M_R * eta
    assert r_exist <= r_two_M_eta
    assert r_two_M_eta < R("1e-7") < R("1e-6")

    r_uniq_raw = (1 + root_disc) / (M_R * L_L)
    ball_radius = R("1e-7")
    r_uniq = r_uniq_raw.min(ball_radius)
    assert r_exist < r_uniq

    # Global embeddedness: deg = 1 on B(1e-6) certified in P10-A, and r_exist < 1e-7 < 1e-6.
    assert bulk["coning"]["degree"] == 1
    assert bulk["coning"]["ball_radius"] == "0.000001"
    assert R(bulk["coning"]["ball_radius"]) > R("9.99e-7") > R("1e-7") > r_two_M_eta
    assert R(bulk["coning"]["degree_upper"]) < R("1.1215")

    # Curved Kelvin area margin: S_K - S_cell(u*) >= (S_K - S_cell(u_tilde))_lower - 30.30 * r_exist.
    kelvin_center_lo = R(bulk["combined"]["Kelvin_margin"][0])
    area_drift_upper = R("30.30") * r_exist
    kelvin_star_lo = kelvin_center_lo - area_drift_upper
    assert kelvin_star_lo > R(".01793")

    return dict(
        status="[PROVED] right-inverse existence, embeddedness, and Kelvin area beat",
        uniqueness_in_slice="unique in (x_0 + R(Y)) cap B(1e-7) [PROVED]",
        uniqueness_full_ball_status="[CONDITIONAL on ker DF(x_0) = 0]",
        Z_upper=upper(Z_val),
        F_upper=upper(F_val),
        G_edge_upper=upper(G_edge),
        V_upper=upper(V),
        G_upper=upper(G),
        c_p_upper=upper(c_p),
        c_tr_upper=upper(c_tr),
        min_lift_scale_upper=upper(scale_ml),
        Z_prime_upper=upper(Z_prime),
        F_prime_upper=upper(F_prime),
        z_star_upper=upper(z_star),
        h_star_upper=upper(h_star),
        beta_upper=upper(beta),
        b_har_upper=upper(b_har),
        q_upper=upper(q),
        T_upper=upper(T),
        M_R_upper=upper(M_R),
        M_L_upper=upper(M_R),
        L_L_upper=1629,
        eta_JK_upper=upper(eta),
        h_NK_upper=upper(h_NK),
        r_exist_upper=upper(r_exist),
        twice_M_R_eta_upper=upper(r_two_M_eta),
        r_uniq_slice_in_ball_lower=lower(r_uniq),
        embedded_degree=1,
        embedded_ball_radius="1e-6",
        kelvin_center_margin_lower=lower(kelvin_center_lo),
        area_drift_upper=upper(area_drift_upper),
        kelvin_solution_margin_lower=lower(kelvin_star_lo),
    )


def build(workers: int) -> bytes:
    flint.ctx.threads = workers
    pins, bulk, charts, curves, prior, interior, z1, z2, z3 = verify_pins()
    coverage, defect = verify_coverage_and_seams(
        bulk, charts, curves, prior, interior, z1, z2, z3
    )

    # 1. Recompute exact 91-row affine + pressure Gram from pinned trial archive and verify SHA-256.
    with np.load(trial.DESIGN, allow_pickle=False) as design:
        assert trial.validated_design(design) == prior["design"]
        G_aff, aff_meta = core.affine_rows(design, prior)
    assert aff_meta == interior["affine"], (aff_meta, interior["affine"])
    assert aff_meta["gram_spectral_error_upper"] == "1e-48"
    aff_err = R("1e-48")

    # 2. Unpack all 7 certified integer 797x797 Gram matrices.
    G_Z_tail = unpack_exact(prior["tail"]["joint"], -155)
    G_Z_1 = unpack_exact(z1["G_Z_zone1"], -180)
    G_F_1 = unpack_exact(z1["G_F_zone1"], -180)
    G_Z_2 = unpack_exact(z2["G_Z_zone2"], -360)
    G_F_2 = unpack_exact(z2["G_F_zone2"], -360)
    G_Z_3 = unpack_exact(z3["G_Z_zone3"], -150)
    G_F_3 = unpack_exact(z3["G_F_zone3"], -150)

    # 3. Independently re-verify each component's published upper bound via 224-bit Arb congruence.
    component_checks = {
        "G_Z_zone1": core.spectral(G_Z_1, 180, R("22.11"), defect=defect),
        "G_Z_zone2": core.spectral(G_Z_2, 360, R("30.10"), defect=defect),
        "G_Z_zone3": core.spectral(G_Z_3, 150, R("22.95"), defect=defect),
        "G_Z_tail": core.spectral(G_Z_tail, 155, R("50.354"), defect=defect),
        "G_F_zone1": core.spectral(G_F_1, 180, R(".000340"), defect=defect),
        "G_F_zone2": core.spectral(G_F_2, 360, R(".000799"), defect=defect),
        "G_F_zone3": core.spectral(G_F_3, 150, R(".000942"), defect=defect),
    }

    # 4. Exact FLINT fmpz_mat summation with ZERO intermediate rounding.
    G_Z_tot = (
        G_aff
        + G_Z_2 * (1 << (376 - 360))
        + G_Z_1 * (1 << (376 - 180))
        + G_Z_tail * (1 << (376 - 155))
        + G_Z_3 * (1 << (376 - 150))
    )
    assert G_Z_tot == G_Z_tot.transpose()
    Z_direct, Z_direct_cert, Z_raw_f64 = tighten_price(
        G_Z_tot, 376, defect=defect, error=aff_err, decimals=3
    )

    G_F_fin = (
        G_F_2
        + G_F_1 * (1 << (360 - 180))
        + G_F_3 * (1 << (360 - 150))
    )
    assert G_F_fin == G_F_fin.transpose()
    F_fin_direct, F_fin_cert, F_fin_raw_f64 = tighten_price(
        G_F_fin, 360, defect=defect, error=R(0), decimals=6
    )

    gain = (1 - defect).rsqrt()
    F_tail = gain * R(prior["tail"]["strong_upper"])
    F_direct = norm([F_fin_direct, F_tail])

    # 5. Conservative orthogonal-sum sanity closure (no cross-zone matrix cancellation).
    Z_ortho = norm([
        R("22.11"),
        R("30.10"),
        R(z3["material_zone3_plus_affine_and_tail"]["norm_upper"]),
    ])
    F_ortho = norm([R(".000340"), R(".000799"), R(".000942"), F_tail])
    assert Z_direct < Z_ortho and F_direct < F_ortho

    v_fin = R(interior["volume"]["norm_upper"])
    closure_direct = compute_closure(
        Z_direct, F_direct, v_fin, prior["tail"], prior["edge"], prior["transfer"], bulk, defect
    )
    closure_ortho = compute_closure(
        Z_ortho, F_ortho, v_fin, prior["tail"], prior["edge"], prior["transfer"], bulk, defect
    )

    cert = dict(
        status="[PROVED] right-inverse existence, deg=1 embeddedness, Kelvin area beat",
        uniqueness_full_ball_status="[CONDITIONAL on ker DF(x_0) = 0]",
        regularity_class="C^infinity (real-analytic via KNS) on open faces and open triple edges; C^{1,0.64} up to the 46 vertices (24k: 24, 6d: 6, 16i: 16) with exact tetrahedral Maraldi tangent cones",
        theorem="Goal A: Right-inverse Newton-Kantorovich existence in B_bar(r_exist) subset B(1e-7), global embeddedness (deg=1 on B(1e-6)), and curved Kelvin area beat (S_cell^* < S_K) for the 46-vertex, 92-edge, 54-face, 8-cell Pm-3n equal-volume Weaire-Phelan CMC Plateau foam on fixed T^3 = (R/2Z)^3",
        bits=224,
        flint=flint.__version__,
        columns=N,
        source_sha256=sha256(Path(__file__).resolve()),
        coverage=coverage,
        affine=aff_meta,
        component_checks=component_checks,
        direct_matrix_assembly=dict(
            material_common_exponent=-376,
            material_terms=["affine(-376)", "zone2(-360)", "zone1(-180)", "tail(-155)", "zone3(-150)"],
            material_error_upper="1e-48",
            material_raw_float64_diagnostic=round(Z_raw_f64, 9),
            material_certified=Z_direct_cert,
            strong_finite_common_exponent=-360,
            strong_finite_terms=["zone2(-360)", "zone1(-180)", "zone3(-150)"],
            strong_finite_raw_float64_diagnostic=round(F_fin_raw_f64, 12),
            strong_finite_certified=F_fin_cert,
            strong_tail_Gin_upper=upper(F_tail),
            strong_total_upper=upper(F_direct),
        ),
        closure_direct=closure_direct,
        closure_orthogonal_sanity=closure_ortho,
        pins=pins,
    )
    return (json.dumps(cert, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def run_deep_replay(workers: int):
    """Chain deterministic --verify replays across the complete C1 + C2 stack."""
    py_flint = sys.executable
    w = str(workers)
    steps = [
        ("C1.1 curves & traces", [py_flint, "-B", str(HERE / "c1_curves_and_traces.py"), "--verify"], 0, None),
        ("C1.2 complete charts", [py_flint, "-B", str(HERE / "c1_charts_complete.py"), "--verify", "--workers", w], 0, None),
        ("C1.3 bulk & repriced P7-A", [py_flint, "-B", str(HERE / "c1_bulk_residual_and_area.py"), "--verify", "--workers", w], 2, "REPLAY MATCH all deterministic fields"),
        ("C2 projector & cone tail", [py_flint, "-B", str(HERE / "c2_projector_and_tails.py"), "--verify", "--workers", w], 0, "verified"),
        ("C2 unified tails & edge", [py_flint, "-B", str(HERE / "c2_unified_design_and_tails.py"), "--verify", "--workers", w], 0, None),
        ("C2 affine + F1 volume", [py_flint, "-B", str(HERE / "c2_interior_grams_and_closure.py"), "--verify", "--workers", w], 2, "byte-identical replay"),
        ("C2 Zone 3 deep caps", [py_flint, "-B", str(HERE / "c2_zone3_cap_deep_grams.py"), "--verify", "--workers", w], 0, None),
        ("C2 Zone 1 outer bulk", [py_flint, "-B", str(HERE / "c2_zone1_bulk_grams.py"), "--verify", "--workers", w], 0, None),
        ("C2 Zone 2 outer caps", [py_flint, "-B", str(HERE / "c2_zone2_cap_outer_grams.py"), "--verify", "--workers", w], 0, None),
    ]
    for label, cmd, expected_rc, marker in steps:
        print(f"[DEEP REPLAY] {label} ...", flush=True)
        res = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True)
        out = res.stdout + "\n" + res.stderr
        if expected_rc is not None:
            assert res.returncode == expected_rc, f"{label} exit {res.returncode} != {expected_rc}\n{out[-1500:]}"
        else:
            assert res.returncode in (0, 2), f"{label} unexpected exit {res.returncode}\n{out[-1500:]}"
        if marker is not None:
            assert marker in out, f"{label} missing marker {marker!r}\n{out[-1500:]}"
        print(f"[DEEP REPLAY] {label}: OK (exit={res.returncode})", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="verify byte-identical match against saved cert")
    parser.add_argument("--deep", action="store_true", help="chain full upstream C1 + C2 --verify replays first")
    parser.add_argument("--workers", type=int, default=8, choices=range(1, 19))
    args = parser.parse_args()
    if args.deep:
        run_deep_replay(args.workers)
    data = build(args.workers)
    if args.verify:
        assert OUT.exists(), f"missing certificate: {OUT}"
        assert data == OUT.read_bytes(), "Goal A master certificate byte-for-byte replay mismatch"
        print("VERIFIED byte-identical:", OUT.name, hashlib.sha256(data).hexdigest())
    else:
        OUT.write_bytes(data)
        print("WROTE:", OUT.name, hashlib.sha256(data).hexdigest())
    doc = json.loads(data)
    cd = doc["closure_direct"]
    co = doc["closure_orthogonal_sanity"]
    print(f"=== GOAL A MASTER CLOSURE ({doc['status']}) ===")
    print(f"  FULL-BALL UNIQUENESS : {doc['uniqueness_full_ball_status']}")
    print(f"  DIRECT MATRIX SUM    : Z <= {cd['Z_upper']}, F <= {cd['F_upper']}, G <= {cd['G_upper']}")
    print(f"                         q <= {cd['q_upper']}, T <= {cd['T_upper']}, M_R <= {cd['M_R_upper']}")
    print(f"                         h_NK = 2 M_R^2 L eta <= {cd['h_NK_upper']} < 1")
    print(f"                         r_exist <= {cd['r_exist_upper']} <= 2 M_R eta <= {cd['twice_M_R_eta_upper']} < 1e-7")
    print(f"                         deg = {cd['embedded_degree']} on B({cd['embedded_ball_radius']})")
    print(f"                         S_K - S_cell^* >= {cd['kelvin_solution_margin_lower']} > 0")
    print(f"  ORTHOGONAL SANITY    : Z <= {co['Z_upper']}, F <= {co['F_upper']}, q <= {co['q_upper']}, M_R <= {co['M_R_upper']}, h_NK <= {co['h_NK_upper']} < 1")


if __name__ == "__main__":
    main()
