#!/usr/bin/env python3
"""Replay C2-B and C2-G on the Goal A certified ball. See goal_c_master_report.md."""

import argparse
import ast
import json
import os
import platform
import sys
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, pairwise, product
from math import prod
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions required. Disable Python optimization.")
assert __debug__
sys.dont_write_bytecode = True
SOURCE = Path(__file__).resolve()
ROOT = SOURCE.parents[2]
CERT = ROOT / "research_v2/cert"
OUT = SOURCE.with_name("goal_c_gates_cert.json")
MASTER = "59c582ade66146af21d4ea6a1eca35ae924e2559ab93f3329c65829ce7d54f79"
MASTER_SOURCE = "4b480e65d7c81e72739623909475013974fb1dafe26ceb2d6f66277c39d4f1a7"
BITS = 224
VERSION = "0.9.0"
PROVED = "[PROVED]"
UNIQUE = "[CONDITIONAL on ker DF(x_0) = 0]"
REPLACEMENT = "[PROVED] C1.3 with d^2|DH|<2e-10 and d^3|D^2H|<8e-9"


def backend():
    try:
        import flint
    except ImportError:
        if not os.environ.get("GOAL_C_REEXEC"):
            home = Path.home()
            uv = home / ".cache/uv/archive-v0"
            interpreters = home / ".local/share/uv/python"
            for dist in sorted(uv.glob(f"*/lib/python*/site-packages/python_flint-{VERSION}.dist-info")):
                name = dist.parents[1].name
                minor = name.removeprefix("python")
                for exe in sorted(interpreters.glob(f"cpython-{minor}-*/bin/{name}")):
                    print(f"Goal C re-exec: {name}, python-flint {VERSION}", file=sys.stderr, flush=True)
                    os.execve(
                        exe,
                        [str(exe), "-B", str(SOURCE), *sys.argv[1:]],
                        dict(os.environ, GOAL_C_REEXEC="1", PYTHONPATH=str(dist.parent)),
                    )
    else:
        if flint.__version__ == VERSION:
            return flint
    raise RuntimeError(f"Install python-flint=={VERSION}")


flint = backend()
assert flint.__version__ == VERSION
flint.ctx.prec = BITS
arb, Mat, Poly = flint.arb, flint.fmpz_mat, flint.fmpz_poly


def real(x):
    """Exact decimal strings/rationals. JSON reals enclose decimal AND source binary64."""
    assert type(x) in (str, int, Decimal, Q, arb)
    if type(x) is arb:
        y = x
    else:
        q = Q(x)
        y = arb(flint.fmpq(q.numerator, q.denominator))
        if type(x) is Decimal:
            # For |q| in [2^(k-1), 2^(k+1)), even at a binade transition
            # 2^(k-51) covers a round-trip error plus an extra ulp.
            k = abs(q.numerator).bit_length() - q.denominator.bit_length()
            if q:
                y += arb(0, (1, max(k - 51, -1073)))
            assert abs(q) < 2**1024
    assert y.is_finite()
    return y


def endpoint(x, upper):
    # 22 significant digits or more. Directed division of the *exact* dyadic.
    m, e = map(int, (x.upper() if upper else x.lower()).man_exp())
    if not m:
        return "0"
    q = m * Q(2) ** e
    shift = 22 + len(str(q.denominator)) - len(str(abs(q.numerator)))
    q *= Q(10) ** shift
    n = -(-q // 1) if upper else q // 1
    return str(n) + "e" + str(-shift)


def interval(x):
    x = real(x)
    return [endpoint(x, False), endpoint(x, True)]


class Checks:
    def __init__(self):
        self.rows = {}

    def test(self, expr, value, op, limit):
        x, y = real(value), real(limit)
        margin = real(x - y if op == ">" else y - x)
        assert margin > 0, (expr, x, op, y)
        key = f"{expr} {op} {limit}" if type(limit) is not arb else f"{expr} {op} {interval(y)}"
        assert key not in self.rows
        self.rows[key] = {"value": interval(x), "margin_lower": endpoint(margin, False)}
        return x

    def gt(self, expr, value, limit):
        return self.test(expr, value, ">", limit)

    def lt(self, expr, value, limit):
        return self.test(expr, value, "<", limit)

    def between(self, expr, value, low, high):
        return self.lt(expr, self.gt(expr, value, low), high)

    def finish(self, **data):
        return dict(status=PROVED, comparisons=self.rows, **data)


R = real
PI = arb.pi()
ELL = (-R(1) / 3).acos()
# The direct Newton root, cap isolation scale, interior disk and correction
# ball are strict comparison targets (closure, b3, g1 and clearance below).
# SHIFT and LIP come from the cone estimate in embedding, with d capped at .14.
RADIUS = R("4.5027e-8")
R0 = R("1e-5")
DISK = R(".14")
BALL = Q(1, 20)
SHIFT = R("2.8") * RADIUS
LIP = 1 - R("5.75") * RADIUS
SQ2, SQ3, SQ5 = (R(i).sqrt() for i in (2, 3, 5))
# F2 half site separation and projected common foot in the normalized F2 frame.
AXIS = (R(3) / 8).sqrt()
FOOT = R(8).rsqrt()
# Pinned chart names, projected arms and positive/negative mirror cycles.
CAPS = ("F1 rotated A", "F1 U", "F1 A", "F2 D", "F2 A", "F2 U")
ARMS = {"e12": "12", "e24": "24", "e48_1a": "48/a", "e48_1b": "48/b", "e48_F2": "48/2", "e8": "8"}
SIDES = {
    "F1": ["e48_1a", "e48_1b", "e12", "e48_1b", "e48_1a"],
    "F2": ["e24", "e48_F2", "e8", "e48_F2", "e24"],
}


def reject(value):
    raise ValueError(value)


def unique_keys(pairs):
    d = dict(pairs)
    assert len(d) == len(pairs)
    return d


def decode(data):
    return json.loads(data, parse_float=Decimal, parse_constant=reject, object_pairs_hook=unique_keys)


def checked(path, digest):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == digest, path.name
    return data


def load_inputs():
    master = decode(checked(CERT / "goal_a_master_cert.json", MASTER))
    pins = master["pins"]
    assert len(pins) == 69
    assert master["source_sha256"] == MASTER_SOURCE
    checked(CERT / "verify_goal_a_master.py", MASTER_SOURCE)
    inputs = {}
    names = [
        "c1_curves_cert.json",
        "c1_charts_cert.json",
        "c1_bulk_cert.json",
        "s20v2_a15_rect48_y3reg_surrogate.json",
        "p6a_chart_results.json",
    ]
    for path, digest in pins.items():
        data = checked(ROOT / path, digest)
        if Path(path).name in names:
            inputs[Path(path).name] = decode(data)
    return master, *(inputs[name] for name in names)


def bind(m, curves, charts, bulk):
    pins = m["pins"]
    for source in (m, curves, charts, bulk):
        assert source["bits"] == BITS and source["flint"] == VERSION
    for data, name, key in [
        (curves, "curves_and_traces", "source_sha256"),
        (charts, "charts_complete", "script_sha256"),
        (bulk, "bulk_residual_and_area", "source_sha256"),
    ]:
        assert data[key] == pins[f"research_v2/cert/c1_{name}.py"]
    assert {p for p in pins if p.startswith("research_v2/cert/c1_") and p.endswith("_cert.json")} >= {
        f"research_v2/cert/c1_{n}_cert.json" for n in ("curves", "charts", "bulk")
    }
    assert curves["hashes"] == charts["input_sha256"] and len(curves["hashes"]) == 3
    for name, digest in curves["hashes"].items():
        (path,) = [p for p in pins if Path(p).name == name]
        assert pins[path] == digest
    for path, digest in charts["dependencies_sha256"].items():
        assert pins[(CERT / path).resolve().relative_to(ROOT).as_posix()] == digest
    for path, digest in bulk["dependencies"].items():
        assert pins[path] == digest
    assert "research_v2/verify_p4b_guards_and_L.py" in pins
    assert (
        pins["research_v2/exact_smooth_center.py"]
        == charts["dependencies_sha256"]["../exact_smooth_center.py"]
    )


def closure(g, m, bulk):
    assert m["status"] == "[PROVED] right-inverse existence, deg=1 embeddedness, Kelvin area beat"
    assert m["coverage"]["status"] == PROVED
    d = m["closure_direct"]
    assert d["status"] == "[PROVED] right-inverse existence, embeddedness, and Kelvin area beat"
    assert d["uniqueness_full_ball_status"] == m["uniqueness_full_ball_status"] == UNIQUE
    assert type(d["embedded_degree"]) is int and d["embedded_degree"] == 1
    assert d["embedded_ball_radius"] == "1e-6"
    for key, bound in [
        ("r_exist_upper", "4.5027e-8"),
        ("area_drift_upper", "1.365e-6"),
        ("q_upper", 1),
        ("h_NK_upper", 1),
        ("twice_M_R_eta_upper", "1e-7"),
    ]:
        g.between("closure_direct." + key, d[key], 0, bound)
    g.gt("Kelvin margin", d["kelvin_solution_margin_lower"], ".01793566")
    # Repeat the scalar Newton inequalities with the exported directed
    # bounds widened independently. Only the pinned master proves the
    # operator estimates supplied to this calculation.
    assert d["L_L_upper"] == 1629
    beta = g.between("beta", bulk["P7A"]["after"]["beta"][1], 0, ".170473")
    bh = g.between("harmonic bound", bulk["P7A"]["after"]["b_har"][1], 0, "85.6852")
    eta = g.between("eta", bulk["combined"]["eta_JK"][1], 0, "6e-12")
    scale = g.lt("minimum lift scale", (1 + R(d["c_p_upper"]) ** 2).sqrt(), "1.07645")
    z = R(d["Z_upper"])
    fp = R(d["F_upper"]) + R(d["c_tr_upper"]) * z
    zs = scale * z + 26 * fp
    hs = R(d["G_upper"]) + R("42.2") * fp
    q = g.lt("reconstructed q", norm((beta, hs)), 1)
    T = norm((bh, zs)) / (1 - q)
    M = norm((26 + R("42.2") * T, T))
    h = g.lt("2 M_R^2 L eta", 2 * M * M * 1629 * eta, 1)
    radius = g.lt("reconstructed existence radius", 2 * M * eta / (1 + (1 - h).sqrt()), "4.5027e-8")
    g.lt("2 M_R eta", 2 * M * eta, "1e-7")
    g.gt("slice uniqueness root", (1 + (1 - h).sqrt()) / (1629 * M), "1e-7")
    g.lt("reconstructed area drift", R("30.30") * radius, "1.365e-6")
    g.gt(
        "reconstructed Kelvin margin",
        R(bulk["combined"]["Kelvin_margin"][0]) - R("30.30") * radius,
        ".01793566",
    )
    assert bulk["status"] == "[REJECTED] two original P6-A ceilings disproved"
    assert bulk["replacement_status"] == REPLACEMENT
    assert set(bulk["faces"]) == {"F1", "F2"}
    for f, p in zip(("F1", "F2"), (".107570", ".171707")):
        row = bulk["faces"][f]
        assert row["status"] == "[PROVED] with revised curvature ceilings"
        assert row["full_boxes"] == 2 * row["primary_boxes"] > 0
        for key, bound in [("p", p), ("d^.36_Hess", ".23"), ("d^2_DH", "2e-10"), ("d^3_D2H", "8e-9")]:
            g.between(f + "." + key, row["upper"][key], 0, bound)
    lo, hi = map(R, bulk["combined"]["S_cell"])
    assert lo < hi
    g.gt("S_cell center", lo.union(hi), "5.28833899")


def curve_checks(g, c):
    assert c["status"] == c["angle"]["status"] == PROVED
    assert c["branch_keys"] == ARMS
    assert set(c["geometry"]) == {"12", "24", "8", "a", "b", "2", "F1", "F2"}
    for k, row in c["geometry"].items():
        assert row["status"] == PROVED
        if k in SIDES:
            i = int(k[-1]) - 1
            g.gt(k + ".support_min", row["support_min"], (".3278", ".2496")[i])
            g.lt(k + ".radius_max", row["radius_max"], (".439", ".408")[i])
        else:
            for key, bound in [("dev", ".06"), ("k36", ".13")]:
                assert R(row[key]) >= 0
                g.lt(k + "." + key, row[key], bound)
    assert set(c["branches"]) == set(c["tables"]) == {"12", "24", "48", "8"}
    coverage = {}
    for k, branch in c["branches"].items():
        rows = c["tables"][k]
        half = k in ("12", "8")
        factor = 2 if half else 1
        assert branch["status"] == PROVED and branch["terminal"] == 2 // factor
        assert branch["full_boxes"] == factor * (len(rows) - 1) == factor * branch["panels"] + 2
        assert rows[-1][6] == "end" and rows[-1][4:6] == [0, 0]
        assert sum(row[6] == "T" for row in rows) == branch["terminal"]
        # Reflect both the addresses and the prefix/suffix primitives.
        nodes = []
        for m, e, p, dp, q, dq, *_ in rows:
            assert all(type(j) is int for j in (m, e, p, dp, q, dq))
            assert min(p, dp, q, dq) >= 0
            nodes.append((m * Q(2) ** e, p, dp, q, dq))
        assert nodes[0][0] == 0 and nodes[-1][0] == 1
        if half:
            _, p, dp, q, dq = nodes[0]
            assert max(p, q) <= min(p + dp, q + dq)
            nodes = [(-t, q, dq, p, dp) for t, p, dp, q, dq in nodes[:0:-1]] + nodes
        assert nodes[0][1:3] == (0, 0)
        assert all(y[0] > x[0] and y[1] > x[1] and y[3] < x[3] for x, y in pairwise(nodes))
        lo, hi = (Q(v) * 10**40 for v in branch["length"])
        assert 0 < lo < hi and all(
            max(p + q, lo) <= min(p + dp + q + dq, hi) for _, p, dp, q, dq in nodes
        )
        g.between("length e" + k, R(lo / 10**40).union(R(hi / 10**40)), ".31", ".60")
        coverage[k] = {"reflected": half, "panels": len(nodes) - 1, "domain": [-1 if half else 0, 1]}
    assert set(c["caps"]) == {f"F{f}/{j}" for f in (1, 2) for j in range(3)}
    for k, row in c["caps"].items():
        assert row["status"] == PROVED and row["pairs"] > 0
        lo, hi = map(R, row["omega"])
        assert lo < hi
        g.between(k + " center opening", lo.union(hi), "1.8", 2)
        # The center-section drift uses this cap angle before adding
        # twice the integrated arm drift. True projected angles use b1.
        g.lt(k + " center opening degrees", hi * 180 / PI, 113)
        g.gt(k + " frequency", row["frequency_min"], "1.5")
        g.gt(k + " line ratio", row["line_ratio_min"], ".55")
    return coverage


def vector(x):
    return x if isinstance(x, list) else [x]


def chart_checks(g, t, budget):
    assert t["status"] == PROVED and t["repricing_required"] is False
    assert t["orientation"] == (
        "P6-A arm order. Negative F2 cap determinants, positive F1. "
        "Strip signs multiply the determinant. Absolute Jacobian in all weights."
    )
    assert t["cap_domain"] == "0 < r <= 0.03, deep r <= exp(-18), 0 <= theta <= acos(-1/3)"
    assert (
        t["strip_domain"]
        == "order 2, width 0.90, |u| <= 21 plus both |u| >= 21 tails. |x| >= 21 implies |u| >= 21."
    )
    assert set(t["caps"]) == set(CAPS) and set(t["strips"]) == set(ARMS) - {"e8"}
    counts = Counter()
    for k, c in t["caps"].items():
        assert c["status"] == PROVED and c["orientation"] == c["deep"]["signed_orientation"] == (
            1 if k.startswith("F1") else -1
        )
        assert c["deep"]["status"] == "[PROVED] local germs, uniform for any lengths above chord"
        assert c["boxes"] == c["outer_boxes"] + c["deep"]["boxes"] and c["outer_boxes"] > 0
        counts["outer_caps"] += c["outer_boxes"]
        for key in ("deep", "first_order"):
            assert c[key]["boxes"] > 0
            counts[key + "_caps"] += c[key]["boxes"]
            g.gt(k + " " + key + " abs_det", c[key]["abs_det_lower"], 0)
    for k, c in t["strips"].items():
        assert c["status"] == PROVED and c["inward"] is True
        assert c["P6_orientation"] == (-1 if k == "e48_1a" else 1)
        assert c["reflected_logit_half"] is (k == "e12")
        assert len(c["ends"]) == 2
        pieces = [c["finite"], *c["ends"]]
        assert c["boxes"] == sum(v["boxes"] for v in pieces)
        for i, v in enumerate(pieces):
            assert v["boxes"] > 0
            counts["infinite_strips" if i else "finite_strips"] += v["boxes"]
            for name in ("signed_J_lower", "chord_derivative_lower"):
                assert R(v["geometry"][name]) > 0
        for name in ("signed_J_lower", "chord_derivative_lower"):
            g.gt(k + " " + name, c["geometry"][name], 0)
    assert all(t["counts"][k] == v for k, v in counts.items())
    assert set(t["clearance"]) == set(SIDES)
    for f, row in t["clearance"].items():
        assert row["cyclic_sides"] == SIDES[f]
        gaps = row["disjoint_projection_gaps"]
        assert set(gaps) == {"0-2", "0-3", "1-3", "1-4", "2-4"}
        for k, v in gaps.items():
            g.gt(f + " strip gap " + k, v, ".01")
        for k in ("cap_pair", "cap_opposite_edge", "opposite_feet", "adjacent_gap_radians"):
            g.gt(f + " " + k, row[k], ".01")
    assumed = budget["budget"]["guards"]["2/0.9"]["assumed"]
    assert set(t["comparison"]) == {k for k in assumed if k.startswith(("cap_", "strip_"))}
    n = 0
    for k, row in t["comparison"].items():
        assert row["strict"] is True and row["assumed"] == assumed[k]
        entries = t["caps" if k.startswith("cap_") else "strips"].values()
        for i, (v, lim) in enumerate(zip(vector(row["upper"]), vector(assumed[k]), strict=True)):
            assert v == max(vector(c[k])[i] for c in entries)
            g.lt(f"charts {k}[{i}]", v, lim)
            n += 1
    assert n == 32
    weld = t["weld"]
    bounds = {
        "locked": "3e-43 7e-32 5e-20 5e-8",
        "masked": "3e-31 4e-25 3e-18 1.38e-7",
        "profile": "8e-18 2.3e-15 7e-13 2.1e-10",
        "whole": "1.49e-17 4.573e-15 1.389e-12 2.744e-7",
        "deep_scaled": "4.62e-21 3.84e-16 1.43e-13 5.10e-11 1.84e-8",
    }
    rows = dict(weld["regular"], deep_scaled=weld["deep_scaled"])
    assert set(rows) == set(bounds)
    for k, vs in rows.items():
        for i, (x, b) in enumerate(zip(vs, bounds[k].split(), strict=True)):
            assert R(x) >= 0
            g.lt(f"weld {k}[{i}]", x, b)
    return {
        "strict": n,
        "caps": list(CAPS),
        "strips": sorted(t["strips"]),
        "boxes": dict(counts),
        "domains": [t["cap_domain"], t["strip_domain"]],
    }


def fan_centers(source):
    """Read both the regular and terminal branches without importing the producer."""
    tree = ast.parse(source)
    zero = ast.parse("O, Z, pi = R(1), R(0), R.pi()").body[0]
    assert any(ast.dump(n) == ast.dump(zero) for n in ast.walk(tree) if isinstance(n, ast.Assign))
    # axis(a) is true precisely for the three F2 arms in the frozen producer.
    axis = ast.parse('def axis(k): return k in ("24", "2", "8")').body[0]
    assert any(ast.dump(n) == ast.dump(axis) for n in tree.body if isinstance(n, ast.FunctionDef))
    selector = ast.parse("f = int(axis(a))").body[0]
    centers = {}
    for func, field in (("geometry", "r"), ("terminal", "rel")):
        (fn,) = (n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == func)
        assert any(ast.dump(n) == ast.dump(selector) for n in ast.walk(fn) if isinstance(n, ast.Assign))
        expected = ast.parse(f'{field} = sub(x, [R(".30" if f else "-.04"), Z])').body[0]
        matches = [
            n for n in ast.walk(fn) if isinstance(n, ast.Assign) and ast.dump(n) == ast.dump(expected)
        ]
        assert len(matches) == 1, (func, "fan center mismatch")
        node = matches[0]
        choice = node.value.args[1].elts[0].args[0]
        centers[func] = (choice.orelse.value, choice.body.value)
    assert centers["geometry"] == centers["terminal"]
    return centers["geometry"]


def geometric_inputs(g, curves, bulk, centers):
    # Authenticated extremal values. Decimal radii are included by real().
    geo = curves["geometry"]
    faces = tuple(SIDES)
    radii = [R(geo[f]["radius_max"]) for f in faces]
    support = [R(geo[f]["support_min"]) for f in faces]
    slope = [R(bulk["faces"][f]["upper"]["p"]) for f in faces]
    maxima = {}
    for key in ("dev", "k36"):
        x = R(0)
        for k in sorted(geo.keys() - SIDES.keys()):
            x = x.max(R(geo[k][key]))
        maxima[key] = x
    for k, row in geo.items():
        if k not in faces:
            g.gt(k + " projected/spatial speed", row["m"], ".98")
    # Uniform fan and slope weakenings used in the analytic estimates.
    for i, f in enumerate(faces):
        g.lt(f + " outer fan", radii[i], ".45")
        g.gt(f + " inner kernel", support[i], ".24")
        g.lt(f + " center slope", slope[i], ".11" if i == 0 else ".175")
    g.lt("twice maximum tangent deviation", 2 * maxima["dev"], ".12")
    return dict(radius=radii, support=support, p=slope, center=list(map(R, centers)), **maxima)


def embedding(g):
    # P4-B interior cone depth .8 d and half angle .55. Two fan paths
    # give the 2.875 bound. The area and tangent normalizations cost 2.
    r, a, delta = RADIUS, R(".8"), R(".55")
    g.lt("fan cone .45 sin(.55)", R(".45") * delta.sin(), ".24")
    g.lt("cone depth .8 d", a * DISK, ".24")
    cone = 1 + DISK / delta * ((1 + a) ** 3 / a**2 + (1 + a) / 2 + (-a - (1 - a).log()) / 2)
    g.lt("P4-B squared cone factor", cone, 4)
    dv = g.lt("DV/r", cone.sqrt(), 2)
    g.lt("V/r via affine jet and two fan segments", 1 + 2 * R(".45") * dv, "2.8")
    g.lt("DX0 + DV", (1 + R(".175") ** 2).sqrt() + 2 * r, "1.02")
    n = g.lt("area vector change/r", SQ2 * R("1.02") * 2 + 4 * r, 3)
    g.lt("normal change/r", 2 * n, 6)
    g.lt("unit tangent change/r", 2 * dv, 4)
    path = 2 * (Q(".45") + Q(".24")) / Q(".48")
    assert path == Q("2.875") and 2 * path == Q("5.75")
    g.gt("planar lower factor 1-5.75r", LIP, ".999999")
    g.lt("inverse derivative", 1 / (1 - 2 * r), "1.00001")
    return {
        "r": "4.5027e-8",
        "path": "2.875",
        "V": interval(SHIFT),
        "DV": interval(2 * r),
        "normal": interval(6 * r),
        "tangent": interval(4 * r),
        "planar_lower": interval(LIP),
    }


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def norm(a):
    s = R(dot(a, a))
    assert s > 0
    return s.sqrt()


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return (y * w - z * v, z * u - x * w, x * v - y * u)


def limb(s):
    mant, exp = s.split("p")
    whole, frac = mant.split(".")
    return int(whole + frac, 16) * Q(2) ** (int(exp) - 4 * len(frac))


def vertices(g, d):
    # First three locked limb groups are the two 24k and one 16i coordinates.
    # The decimal windows identify the correct A15 fundamental representatives.
    jet = d["jet_qd4_hex"][:3]
    assert all(len(row) == 4 for row in jet)
    ak, bk, si = (R(sum(map(limb, row))) for row in jet)
    g.between("ak", ak, ".63989", ".63990")
    g.between("bk", bk, ".29294", ".29295")
    g.between("si", si, ".40804", ".40805")
    return ak, bk, si


def g1(bulk, jet, geo):
    g = Checks()
    a, b, _ = jet
    # Goal A bulk coning on the 1e-6 ball supplies the positive supports,
    # degree and mirror support bounds. The smaller cutoffs retain strict slack.
    c = bulk["coning"]
    assert c["complex"] == {"chambers": [2, 6], "faces": [24, 24, 6], "edges": 92, "vertices": 46}
    assert c["ball_radius"] == "0.000001" and c["all_unit_support_lower"] == "0.37"
    assert type(c["degree"]) is int and c["degree"] == 1
    g.between("coning degree upper", c["degree_upper"], 1, "1.1215")
    g.gt("planar Jacobian lower", c["jacobian_lower"], ".999996")
    for i, (row, limits) in enumerate(
        zip(c["supports"], [(".404055", ".425593"), (".456680",) * 2], strict=True), 1
    ):
        for j, (lb, lim) in enumerate(zip(row["ball_unit_lower"], limits, strict=True)):
            assert R(lim) > R(".37")
            g.gt(f"F{i} ball unit support {j}", lb, lim)
    assert c["flat_site_support"] == "0.5"
    g.gt("F3 exact support", Q(1, 2), ".37")
    h = g.between("F1 V10 height", (a + 2 * b) / SQ5, ".547", ".550")
    # Follow V10 to the F1 fan center, then to the evaluation point.
    # F2 vanishes by oddness at its fan center on v=0.
    r1, r2 = geo["radius"]
    u1, u2 = geo["center"]
    p1, p2 = geo["p"]
    fan = p1 * (r1 + abs((b - 2 * a) / SQ5 - u1))
    g.gt("F1 center h lower", h - fan, ".448")
    g.lt("F1 center h upper", h + fan, ".649")
    g.lt("F1 center opposite height", SQ5 / 2 - R(".448"), ".68")
    g.lt("F1 planar radius", r1 + abs(u1), ".49")
    g.lt("F2 odd center |h|", p2 * r2, ".079")
    g.lt("F2 planar radius", r2 + abs(FOOT - u2), ".505")
    # Round the two axial and planar distances outward for the spatial
    # isolation proof (.44 and .51). The F3 case uses .5 and .65 below.
    for k, height, dist in [
        ("F1", R(".448"), ".49"),
        ("F1 opposite", SQ5 / 2 - R(".649"), ".49"),
        ("F2 both", AXIS - R(".079"), ".505"),
    ]:
        g.gt(k + " true axial distance", height - SHIFT, ".44")
        g.lt(k + " true planar radius", R(dist) + SHIFT, ".51")
    # Intersect the two graph frames with x=0 for the F3 mirror arms.
    # The resulting monotone boxes have |y| <= .5 and |1-z| < .401.
    g.lt("e12 |dz/dy|", SQ5 * p1 / (2 - p1), ".131")
    g.lt("e12 via slope ceiling", SQ5 * R(".11") / (2 - R(".11")), ".131")
    g.lt("e12 |1-z|", 1 - a + R(".131") * b, ".401")
    p = p2
    g.gt("e24 -du/dv lower", (SQ2 - p) / (SQ3 + p), ".64")
    g.lt("e24 -du/dv upper", (SQ2 + p) / (SQ3 - p), "1.03")
    g.gt("e24 -dy/dv", SQ3 - SQ2 * R("1.03"), 0)
    g.gt("e24 -dz/dv", SQ2 * R(".64"), 0)
    g.lt("F3 true planar tip distance", norm((R(".5"), R(".401"))) + SHIFT, ".65")
    # Lift hypotenuses bound the radial calibration and leave a .22
    # period margin for clearance of translated cones.
    for k, coords in [
        ("F1", (R(".49"), R(".68"))),
        ("F2", (R(".505"), R(".079") + AXIS)),
        ("F3", (R(".5"), R(".5"), R(".401"))),
    ]:
        radius = g.lt(k + " site lift radius", norm(coords) + SHIFT, ".89")
        g.lt(k + " diameter", 2 * radius, "1.78")
    assert 2 - Q("1.78") == Q(".22")
    # Subtract the fan-to-foot displacement, then the material error.
    s1, s2 = geo["support"]
    for k, x in [("F1", s1 - abs(u1)), ("F2", s2 - abs(FOOT - u2))]:
        g.gt(k + " site disk", x - SHIFT, ".14")
    for k, x, lim in zip(("12", "24"), c["planar_mirror_lower"], (".28335", ".18427"), strict=True):
        g.gt("mirror support e" + k, x, lim)
        g.gt("F3 site disk e" + k, R(lim) - SHIFT, ".14")
    return g.finish(
        degree=c["degree"],
        complex=c["complex"],
        support_floor=".37",
        disk_radius=".14",
        diameter_upper="1.78",
        period_margin=".22",
        flat_support=".5",
    )


def b1(geo):
    g = Checks()
    for f, p, bound in zip(SIDES, geo["p"], (".108", ".172"), strict=True):
        g.lt(f + " true slope (p+2r)/(1-2r)", (R(p) + 2 * RADIUS) / (1 - 2 * RADIUS), bound)
    # Project unit tetrahedral rays. The common true slope bound .172
    # gives the strict printed angle endpoints even before normalization.
    p2 = R(".172") ** 2
    amin = (-R(1) / 3 + p2).acos()
    amax = ((-R(1) / 3 - p2) / (1 - p2)).acos()
    assert amin < ELL < amax
    g.gt("projected minimum degrees", 180 * amin / PI, "107.599")
    g.lt("projected maximum degrees", 180 * amax / PI, "112.083")
    g.gt("minimum corner sine via 113 degrees", (113 * PI / 180).sin(), ".92")
    g.lt("calibration ray exponent 5(1-beta)", 5 * (2 - PI / ELL), 2)
    g.gt("alpha_max via 113 degrees and beta", (PI / ELL - 1).min(R(180) / 113 - 1), ".5")
    assert 48 * 5 + 6 * 6 == 46 * 6 == 276
    return g.finish(
        corners={"F1": 120, "F2": 120, "F3": 36, "total": 276},
        F3_slope=0,
        F3_angle_radians=interval(ELL),
        beta=interval(PI / ELL - 1),
    )


def away(edge, other):
    d = sub(*edge)
    length = norm(d)
    ds = [(d[0] * (y - edge[0][1]) - d[1] * (x - edge[0][0])) / length for x, y in other]
    if ds[0] * ds[1] > 0:
        return abs(ds[0]).min(abs(ds[1]))
    return R(0)


def b2(jet, geo):
    g = Checks()
    a, b, s = jet
    # Exact affine projections of the three upper corners in the P9-A frames.
    # Under y -> -y (F1) or (x,y,z) -> 1-(z,y,x) (F2), (u,v) -> (u,-v).
    upper = {
        "F1": [((b - 2 * a) / SQ5, R(0)), (-s / SQ5, s), (a / SQ5, b)],
        "F2": [(1 / SQ2, R(0)), (a / SQ2, (R("1.5") - a - b) / SQ3), (R(0), SQ3 * (R(".5") - s))],
    }
    # Half of the .60 chord ceiling times the tangent cone slope.
    g.lt("max curved arm offset", R(".30") * geo["dev"].tan(), ".019")
    g.lt("arm offset using deviation ceiling", R(".30") * R(".06").tan(), ".019")
    for f, v in upper.items():
        assert v[0][1] == 0 and all(y > 0 for x, y in v[1:])
        pts = v + [(x, -y) for x, y in v[:0:-1]]
        edges = list(zip(pts, pts[1:] + pts[:1]))
        assert SIDES[f][0] == SIDES[f][-1] and SIDES[f][1] == SIDES[f][-2]
        assert edges[2][0][0].overlaps(edges[2][1][0]) and edges[2][0][1].overlaps(-edges[2][1][1])
        for i, (x, y) in enumerate(edges):
            u, w = sub(pts[i - 1], x), sub(y, x)
            g.between(f"{f} chord {i} {SIDES[f][i]}", norm(w), ".31", ".60")
            g.lt(f"{f} adjacent cosine {i}", dot(u, w) / (norm(u) * norm(w)), R("1.80").cos())
            other = edges[(i + 2) % 5]
            gap = away((x, y), other).max(away(other, (x, y)))
            g.gt(f"{f} disjoint chords {i}", gap, ".29")
    # Also certify the deliberately weaker formula printed in the proof
    # (.175 bounds both slopes, .31 bounds chord lengths from below).
    co = R(".06").cos()
    assert co > 0
    M = R(".175") / co
    edge = g.gt(
        "c_edge=(cos(.06)-M^2)/(1+M^2)-4r-4*2.8r/.31",
        (co - M * M) / (1 + M * M) - 4 * RADIUS - 4 * SHIFT / R(".31"),
        ".93861",
    )
    det = g.gt("sqrt(3)c_edge/2", SQ3 * edge / 2, ".81286")
    cosine = geo["dev"].cos()
    cost = geo["p"][0].max(geo["p"][1]) / cosine
    direct = (cosine - cost**2) / (1 + cost**2) - 4 * RADIUS - 4 * SHIFT / R(".31")
    g.gt("direct transported chord cosine", direct, edge)
    g.gt("direct determinant", SQ3 * direct / 2, det)
    return g.finish(
        orbit_counts={"e12": 12, "e24": 24, "e48": 48, "e8": 8},
        sides=SIDES,
        c_edge=interval(edge),
        c_det=interval(det),
        height_cost=interval(M),
    )


def flat_separation(g, jet):
    # F3 cycle from the e12 (.131) and monotone e24 boxes and their
    # y and z-1 reflections. .01 and .02 are isolation targets.
    a, b, _ = jet
    z = R(".131") * b
    pts = [(-b, a), (b, a), (R(".5"), R(1)), (b, 2 - a), (-b, 2 - a), (R("-.5"), R(1))]
    boxes = [
        (-b, b, a - z, a + z),
        (b, R(".5"), a, R(1)),
        (b, R(".5"), R(1), 2 - a),
        (-b, b, 2 - a - z, 2 - a + z),
        (R("-.5"), -b, R(1), 2 - a),
        (R("-.5"), -b, a, R(1)),
    ]
    for i, (x, y) in enumerate(pts):
        for j, (left, right, low, high) in enumerate(boxes):
            if (i - j) % 6 in (0, 1):
                continue
            sep = (left - x).max(x - right).max(low - y).max(y - high)
            g.gt(f"F3 tip {i} to nonincident arm {j}", sep - 2 * SHIFT, ".01")
    for (i, x), (j, y) in combinations(enumerate(pts), 2):
        g.gt(f"F3 projected tips {i},{j}", norm(sub(x, y)) - 2 * SHIFT, ".02")


def b3(jet, geo):
    # Spatial cut .005 sits inside the .03 cap. Exclude 1e-4 by
    # coning to the two sites using g1 axial and projected bounds.
    g = Checks()
    flat_separation(g, jet)
    g.gt("curved tips", R(".31") * LIP, ".02")
    g.gt("curved tip to unrelated side (.29-.019)", (R(".29") - R(".019")) * LIP, ".125")
    g.gt("separated collars", R(".01"), 8 * R0)
    g.lt("cut inside local cap", R(".005") / LIP, ".03")
    path = R("2.875") * (1 + 2 * RADIUS) / LIP
    g.lt("height difference / projection", path * R(".172"), ".51")
    g.lt("path length / spatial radius", path * R("1.02"), 4)
    g.lt("no radial critical point", R(".51") * R(".172"), 1)
    # Edge tangent and tip secant make acute angles even after material transport.
    g.gt("center tangent dot radial", R(".12").cos(), ".96")
    g.lt("arm ds/dr", 1 / (R(".98") * R(".12").cos()), "1.05")
    g.gt(
        "spatial tangent dot secant from tip",
        R(".12").cos() - R(".175") ** 2 / R(".06").cos() - 4 * RADIUS * R("1.02") - 4 * RADIUS**2,
        0,
    )
    # t runs from site to cut. For a<=1e-4, (1-t)<=K a, |b-v|<=C a.
    for name, axis, planar, slope in [("curved", ".44", ".51", ".51"), ("flat", ".5", ".65", "0")]:
        z, y, h = map(R, (axis, planar, slope))
        den = g.gt(name + " axial denominator", z - y * h, 0)
        g.lt(name + " (1-t)/a", (1 + h) / den, 9)
        tmin = g.gt(name + " t minimum", 1 - 9 * R("1e-4"), 0)
        g.lt(name + " cut distance/a", (1 + h * h).sqrt() * (1 + 9 * y) / tmin, 8)
    g.lt("maximum possible cut distance", 8 * R("1e-4"), ".005")
    g.gt("period exclusion", 2 - R("1.78"), "1e-4")
    g.gt("isolated spatial tips", R("1e-4"), 8 * R0)
    g.gt("nonincident strata", R("1e-4"), 4 * R0)
    g.lt("2r0 including paths of length 4s", 8 * R0 / LIP, "1e-4")
    # On the 1e-4 disk integrate d^(-.36) along a side (ds/dr < 1.05)
    # then an arc (< 2 radians). .23 is the gated bulk Hessian ceiling.
    power = R("1e-4") ** R(".64")
    g.lt("direct arm drift", geo["k36"] * R("1.05") * power / R(".64"), ".0006")
    g.lt("center arm drift", R(".13") * R("1.05") * power / R(".64"), ".0006")
    # C1 cap openings are also checked directly in curve_checks.
    g.lt("section width via projected opening and two arm drifts", 113 * PI / 180 + 2 * R(".0006"), 2)
    g.lt("center gradient drift", R(".23") * (2 + R("1.05") / R(".64")) * power, ".0024")
    g.lt("tangent oscillation", 2 * (R("1.02") * R(".0006") + R(".0024")) + 8 * RADIUS, ".007")
    normal = g.lt("normal oscillation", 2 * R(".0024") + 12 * RADIUS, ".005")
    g.lt(
        "normalized edge secant error",
        2 * (2 * (R("1.02") * R(".0006") + R(".0024")) + 8 * RADIUS),
        ".014",
    )
    # Latitude from the length-4r path. Polar error from normalized
    # endpoint secants. The area Jacobian is cos(latitude)/(nu.e_lambda).
    g.lt("|sin latitude|", 4 * normal, ".02")
    cosine = (1 - R(".02") ** 2).sqrt()
    g.lt("|e_lambda-n0|", (2 - 2 * cosine).sqrt(), ".021")
    g.lt("endpoint polar error", (R(".014") / cosine).asin(), ".02")
    dotmin = g.gt("nu dot e_lambda", 1 - (R(".021") + R(".005")) ** 2 / 2, 0)
    g.gt("area factor lower", cosine, ".998")
    g.lt("area factor upper", 1 / dotmin, "1.002")
    g.lt("angular length", ELL + R(".04"), "1.96")
    # eta has unit first moment and support in (1/2,1), disjoint from eta(t/2).
    assert 2 - Q(1, 4) * 2**2 == 1 and 2 - Q(1, 4) * 2**3 == 0 and 2 + Q(1, 4) * 2**2 == 3
    err = R(".04") + R(".002") * R("1.96") + R(".005") * R("1.002") * R("1.96")
    gram = g.gt("2 acos(-1/3)-6*3*sector_error", 2 * ELL - 18 * err, "2.85395")
    assert gram > 1
    return g.finish(
        r0="1e-5",
        cut=".005",
        spatial_exclusion="1e-4",
        sectors=6,
        radii="0 < r' <= r0",
        orbits={"24k": 24, "6d": 6, "16i": 16},
        kernel_moments=[1, 0],
        absolute_first=3,
        lambda_min_lower=interval(gram),
    )


# Signed coordinate indices (one-based), followed by a common translation
# in quarter units. Both 0 and 4 are invariant under signed permutations mod 8.
SITES = ((0, 0, 0), (4, 4, 4), (2, 0, 4), (6, 0, 4), (4, 2, 0), (4, 6, 0), (0, 4, 2), (0, 4, 6))
GEN = [((-1, 2, 3), 0), ((1, -2, 3), 0), ((1, 2, -3), 0), ((2, 1, 3), 4), ((2, 3, 1), 0)]
# Midpoint, ordered labels, unnormalized Cartesian tangent frame, normal.
FRAMES = {
    "F1": ((1, 0, 2), (0, 2), (-2, 0, 1), (0, 1, 0), (1, 0, 2)),
    "F2": ((1, 2, 3), (2, 6), (-1, 0, 1), (-1, -1, -1), (-1, 2, -1)),
    "F3": ((0, 0, 4), (3, 2), (0, 2, 0), (0, 0, 1), (2, 0, 0)),
}
# G2 uses midpoint keys modulo eight, label pairs, then the squared
# Frobenius norm of the reduced inverse. Indices are derived locally.
TREES = [
    ("061 270 243 312 576 165 440", "06 05 16 24 35 27 45", 15),
    ("021 645 610 524 125 316 572", "06 17 04 13 27 24 35", 22),
]


def sign(i):
    return 1 if i > 0 else -1


def linear(p, x):
    return tuple(sign(i) * x[abs(i) - 1] for i in p)


def act(action, x):
    p, t = action
    return tuple((v + t) % 8 for v in linear(p, x))


def group(sites):
    assert sites == SITES
    actions = [((1, 2, 3), 0)]
    stack = actions[:]
    while stack:
        p, t = stack.pop()
        for q, u in GEN:
            a = (linear(q, p), (u + t) % 8)
            if a not in actions:
                stack.append(a)
                actions.append(a)
    assert len(set(actions)) == len(actions) == 48
    for p, t in actions:
        perm = list(map(abs, p))
        assert sorted(perm) == [1, 2, 3] and t == 4 * (sum(i > j for i, j in combinations(perm, 2)) % 2)
        assert {act((p, t), x) for x in sites} == set(sites)
    return actions


def loops():
    # Formal coordinates (quarter-unit offset, signed index in 4*(ak,bk,si)).
    z, a, b, s = (0, 0), (0, 1), (0, 2), (0, 3)
    A, U, D = (z, b, a), (s, s, s), (z, (2, 0), (4, 0))

    def mirror(v):
        x, (i, j), w = v
        return x, (-i, -j), w

    def odd(v):
        return tuple((4 - i, -j) for i, j in v[::-1])

    def top(v):
        x, y, (i, j) = v
        return x, y, (8 - i, -j)

    return {
        "F1": [A, U, (a, z, b), mirror(U), mirror(A)][::-1],
        "F2": [D, A, U, odd(U), odd(A)][::-1],
        "F3": [mirror(A), A, D, top(A), top(mirror(A)), mirror(D)],
    }


def stamps(actions, frames=FRAMES):
    found = {}
    stabilizers = Counter()
    loops0 = loops()
    for f, (mid, labels, u, v, n) in frames.items():
        assert dot(u, v) == dot(u, n) == dot(v, n) == 0
        orient = -1 if f != "F3" else 1
        assert cross(u, v) == tuple(orient * x for x in n)
        assert tuple(tuple((m + d * x) % 8 for m, x in zip(mid, n)) for d in (-1, 1)) == tuple(
            SITES[i] for i in labels
        )
        for p, t in actions:
            m = act((p, t), mid)
            key = (f, m)
            pair = tuple(SITES.index(act((p, t), SITES[i])) for i in labels)
            order = 1 if pair[0] < pair[1] else -1
            pair = tuple(sorted(pair))
            normal = tuple(order * x for x in linear(p, n))
            lifts = tuple(tuple(i + d * j for i, j in zip(m, normal)) for d in (-1, 1))
            assert tuple(tuple(x % 8 for x in site) for site in lifts) == tuple(SITES[i] for i in pair)
            # Disk center projects along the normal. Even when a stabilizer
            # swaps the chambers, its orthogonal plane action preserves radius.
            U, V = linear(p, u), linear(p, v)
            det = (-1 if t else 1) * prod(map(sign, p))
            assert cross(U, V) == tuple(orient * order * det * x for x in normal)
            assert dot(normal, U) == dot(normal, V) == 0

            def moved(pt, p=p, t=t):
                return tuple(
                    ((sign(i) * pt[abs(i) - 1][0] + t) % 8, sign(i) * pt[abs(i) - 1][1]) for i in p
                )

            cycle = list(map(moved, loops0[f]))[:: order * det]
            cycle = min(tuple(cycle[j:] + cycle[:j]) for j in range(len(cycle)))
            record = {
                "orbit": f,
                "midpoint": m,
                "pair": pair,
                "normal": normal,
                "lifts": lifts,
                "cycle": cycle,
            }
            assert found.setdefault(key, record) == record
            stabilizers[key] += 1
    assert all(stabilizers[f, m] == (8 if f == "F3" else 2) for f, m in found)
    return list(found.values())


def digits(v):
    return "".join(map(str, v))


def incidence(faces, jet, g):
    assert (
        len({(r["orbit"], r["midpoint"]) for r in faces})
        == len({r["midpoint"] for r in faces})
        == len(faces)
        == 54
    )
    assert Counter(r["orbit"] for r in faces) == {"F1": 24, "F2": 24, "F3": 6}
    assert {r["pair"] for r in faces} == set(combinations(range(8), 2)) - {(0, 1)}
    edges = defaultdict(list)
    stars = defaultdict(set)
    cell = Counter()
    columns = []
    for j, r in enumerate(faces):
        f, cycle = r["orbit"], r["cycle"]
        low, high = r["pair"]
        assert len(set(cycle)) == len(cycle) == (6 if f == "F3" else 5)
        for label in r["pair"]:
            cell[label, f] += 1
        for a, b in zip(cycle, cycle[1:] + cycle[:1]):
            edges[tuple(sorted((a, b)))].append((j, 1 if a < b else -1))
            stars[a].add(j)
        columns.append([int(i == high) - int(i == low) for i in range(8)])
    for i in range(8):
        assert [cell[i, f] for f in FRAMES] == ([12, 0, 0] if i < 2 else [4, 8, 2])
    assert len(stars) == 46 and len(edges) == 92
    assert sum(map(len, stars.values())) == 276
    types = Counter()
    germs = defaultdict(list)
    for edge, rows in edges.items():
        assert len(rows) == 3
        ids = {j for j, d in rows}
        assert len(ids) == 3 and all(sum(s * columns[j][i] for j, s in rows) == 0 for i in range(8))
        for v in edge:
            germs[v].append(ids)
        types[tuple(sorted(faces[j]["orbit"] for j in ids))] += 1
    assert types == {
        ("F1", "F1", "F3"): 12,
        ("F2", "F2", "F3"): 24,
        ("F1", "F1", "F2"): 48,
        ("F2", "F2", "F2"): 8,
    }
    vertex_counts = Counter()
    coords = []
    for v, ids in stars.items():
        assert len(ids) == 6 and len(germs[v]) == 4
        assert {frozenset(x & y) for x, y in combinations(germs[v], 2)} == {frozenset([j]) for j in ids}
        assert len({i for j in ids for i in faces[j]["pair"]}) == 4
        symbols = tuple(sorted(abs(s) for i, s in v))
        vertex_counts[{(0, 1, 2): "24k", (0, 0, 0): "6d", (3, 3, 3): "16i"}[symbols]] += 1
        coords.append([R(i) / 4 + (sign(s) * jet[abs(s) - 1] if s else 0) for i, s in v])
    assert vertex_counts == {"24k": 24, "6d": 6, "16i": 16}
    # Each coordinate lies within a single period of [0,2]. Include all
    # nearest translates, taking interval minima even at half-period ties.
    minimum = R(10)
    for a, b in combinations(coords, 2):
        diffs = sub(a, b)
        assert all(abs(d) < 3 for d in diffs)
        distance = norm([abs(d).min(abs(d - 2)).min(abs(d + 2)) for d in diffs])
        minimum = minimum.min(distance)
    g.gt("1035 torus tip pairs after transport", minimum - 2 * SHIFT, 8 * R0)
    mat = Mat(columns).transpose()
    lap = mat * mat.transpose()
    x = Poly([0, 1])
    assert lap.charpoly() == x * (x - 12) * (x - 16) ** 6
    return columns, {
        "vertices": dict(vertex_counts),
        "edges": len(edges),
        "corners": 276,
        "laplacian": ints(lap),
        "charpoly_ascending": list(map(int, lap.charpoly().coeffs())),
    }


def ints(A):
    return [list(map(int, row)) for row in A.tolist()]


def trees(faces, columns, specs=TREES):
    by_key = {(f["orbit"], digits(f["midpoint"])): j for j, f in enumerate(faces)}
    result = []
    for i, (mids, pairs, target) in enumerate(specs):
        keys = [
            ("F1" if j < 3 + i else "F3" if j == 6 and i == 0 else "F2", m)
            for j, m in enumerate(mids.split())
        ]
        assert all(key in by_key for key in keys)
        idx = [by_key[key] for key in keys]
        assert len(idx) == len(set(idx)) == 7
        assert [digits(faces[j]["pair"]) for j in idx] == pairs.split()
        mat = Mat([columns[j][1:] for j in idx]).transpose()
        assert mat.det() == 1
        inv = mat.inv(integer=True)
        assert inv * mat == mat * inv == Mat([[int(i == j) for j in range(7)] for i in range(7)])
        assert sum(x * x for x in inv.entries()) == target
        result.append(
            {
                "indices": idx,
                "keys": keys,
                "pairs": pairs.split(),
                "det": int(mat.det()),
                "incidence": ints(mat),
                "inverse": ints(inv),
                "inverse_frobenius_squared": target,
            }
        )
    assert set(result[0]["indices"]).isdisjoint(result[1]["indices"])
    return result


def separations(g, faces, trees, ball=BALL):
    # A15 quarter-unit shortest residues, subtracting the .065 F1 shift
    # from clearance() at either end, then the two 1/20 ball radii.
    A, B = [t["indices"] for t in trees]
    assert ball > 0
    results = {}
    for name, pairs in [
        ("T1", combinations(A, 2)),
        ("T2", combinations(B, 2)),
        ("cross", product(A, B)),
    ]:
        cases = Counter()
        gap = R(10)
        for i, j in pairs:
            a, b = faces[i], faces[j]
            residues = [(d + 4) % 8 - 4 for d in sub(a["midpoint"], b["midpoint"])]
            offsets = sum(f["orbit"] == "F1" for f in (a, b))
            cases[(dot(residues, residues), offsets)] += 1
            gap = gap.min(norm(residues) / 4 - R(".065") * offsets - 2 * R(ball))
        assert sum(cases.values()) == (49 if name == "cross" else 21)
        g.gt(name + " closed ball gap", gap, ".584" if name == "cross" else ".382")
        if name == "cross":
            g.gt("cross > .2 requirement", gap, ".2")
        results[name] = {
            "gap_lower": interval(gap),
            "squared_residue_offset_counts": [[d, n, v] for (d, n), v in sorted(cases.items())],
        }
    return results


def clearance(g, jet, geo):
    # Height at the site foot via V10 and the F1 slope. Cone rim
    # split at 3/5 of the site-to-face distance for the .14 disk.
    a, b, _ = jet
    h = (a + 2 * b) / SQ5
    g.lt("V10 to common foot", abs((b - 2 * a) / SQ5), ".45")
    shift = abs(h - SQ5 / 4) + R(".45") * geo["p"][0] + SHIFT * (1 + R(".108"))
    g.lt("F1 true center midpoint offset", shift, ".065")
    g.lt("F1 offset via slope ceiling", abs(h - SQ5 / 4) + R(".45") * R(".11")
         + SHIFT * (1 + R(".108")), ".065")
    for f, dist in [("F1", SQ5 / 4 - R(".065")), ("F2", AXIS), ("F3", R(".5"))]:
        g.gt(f + " site to graph point", dist, ".49")
    # The rim at t >= 3/5 may attain .084, so retain exact non-strict
    # comparisons at this endpoint and for the closed-ball clearance.
    assert Q(".14") * Q(3, 5) == Q(".084") and Q(".084") - BALL == Q(".034") > 0
    g.gt("t < .6 axial bound", R(".4") * R(".49") - DISK * R(".172"), ".084")
    g.gt("shifted frontier", 2 - R("1.78"), ".084")
    return {
        "centers": 54,
        "other_faces_per_center": 53,
        "periodic_copies": "all",
        "ball_radius": "1/20",
        "frontier_lower": ".084",
        "clearance_lower": ".034",
    }


def g2(jet, geo):
    g = Checks()
    actions = group(SITES)
    faces = stamps(actions)
    columns, graph = incidence(faces, jet, g)
    data = trees(faces, columns)
    gaps = separations(g, faces, data)
    return faces, g.finish(
        actions=actions,
        sites=SITES,
        graph=graph,
        trees=data,
        gaps=gaps,
        clearance=clearance(g, jet, geo),
        stabilizer_orders={"F1": 2, "F2": 2, "F3": 8},
        faces=[{k: v for k, v in row.items() if k != "cycle"} for row in faces],
    )


def flux_basis(faces):
    # Restriction signs use the global low -> high normal. Source is
    # the common outgoing chamber for the two bumps in each column.
    pairs = [(2, 3), (4, 5), (6, 7)]
    fields, cols = [], []
    inversion = ((-1, -2, -3), 0)
    assert inversion in group(SITES)
    for source, a, b in [(a, a, b) for a, b in pairs] + [(0, a, b) for a, b in pairs] + [(1, 2, 3)]:
        if source == a:
            indices = [j for j, r in enumerate(faces) if r["orbit"] == "F3" and r["pair"] == (a, b)]
        else:
            assert (
                act(inversion, SITES[source]) == SITES[source] and act(inversion, SITES[a]) == SITES[b]
            )
            j = next(j for j, r in enumerate(faces) if r["orbit"] == "F1" and r["pair"] == (source, a))
            m = act(inversion, faces[j]["midpoint"])
            (k,) = [k for k, r in enumerate(faces) if r["midpoint"] == m and r["pair"] == (source, b)]
            indices = [j, k]
        assert len(set(indices)) == 2
        col, signs, normals = [0] * 8, [], []
        for j in indices:
            f = faces[j]
            low, high = f["pair"]
            assert source in f["pair"]
            s = 1 if low == source else -1
            signs.append(s)
            col[low] += s
            col[high] -= s
            normals.append(tuple(s * x for x in f["normal"]))
        assert normals[0] == tuple(-x for x in normals[1])
        assert sum(col) == 0
        fields.append({"faces": indices, "source": source, "signs": signs})
        cols.append(col)
    assert len({j for v in fields for j in v["faces"]}) == 14
    return check_flux(fields, cols)


def check_flux(fields, cols):
    # Gram alone cannot detect reversal of an orthogonal flux column.
    for field, col in zip(fields, cols, strict=True):
        assert col[field["source"]] == 2 and sum(col) == 0
    matrix = Mat(cols).transpose()
    gram = matrix.transpose() * matrix
    block = [[6, 4, 4, 2], [4, 6, 4, 0], [4, 4, 6, 0], [2, 0, 0, 6]]
    assert ints(gram) == [
        [8 * int(i == j) if min(i, j) < 3 else block[i - 3][j - 3] for j in range(7)] for i in range(7)
    ]
    minors = []
    for scale, shift in [(10, -13), (-10, 145)]:
        row = []
        for k in range(1, 8):
            h = Mat([[scale * gram[i, j] + shift * int(i == j) for j in range(k)] for i in range(k)])
            assert h.det() > 0
            row.append(int(h.det()))
        minors.append(row)
    assert [row[3:] for row in minors] == [
        [67**3 * x for x in (47, 609, 6223, 48881)],
        [65**3 * x for x in (85, 5625, 78125, 4390625)],
    ]
    return {"fields": fields, "flux": ints(matrix), "gram": ints(gram), "sylvester_minors": minors}


def check_panel(lo, hi):
    # The exponential is positive and the squared radial derivative
    # is nonnegative on each closed panel (including the flat endpoint).
    for low, high in zip(lo, hi, strict=True):
        assert 0 <= low < high


def bump_panel(j, n):
    # u is squared fractional radius. x=1/(1-u) increases, exp(-x)
    # decreases, and |grad bump|^2 contributes the factor 4u*x^4.
    u, v = R(j) / n, R(j + 1) / n
    x = 1 / (1 - u)
    ex = (-x).exp()
    if j + 1 < n:
        y = 1 / (1 - v)
        ey = (-y).exp()
        lo = [ey, ey**2, u * x**4 * ey**2]
        hi = [ex, ex**2, v * y**4 * ex**2]
    else:
        # x^4 exp(-2x) decreases for x>=2, u<=1.
        assert x == 256 and 4 - 2 * n < 0
        lo = [R(0)] * 3
        hi = [ex, ex**2, n**4 * ex**2]
    return lo, hi


def bump():
    # Closed panel range enclosures. Keep lower and upper sums separate.
    n = 256
    lower, upper = [R(0)] * 3, [R(0)] * 3
    for j in range(n):
        lo, hi = bump_panel(j, n)
        check_panel(lo, hi)
        for k in range(3):
            lower[k] += lo[k] / n
            upper[k] += hi[k] / n
    return [
        real(scale * l).union(real(scale * h)) for scale, l, h in zip([PI, PI, 4 * PI], lower, upper)
    ]


def b4(m, bulk, faces):
    g = Checks()
    lo, hi = map(R, bulk["combined"]["S_cell"])
    drift = R(m["closure_direct"]["area_drift_upper"])
    area = 4 * (lo - drift).union(hi + drift)
    g.between("P_star", area, "21.15335", "21.15337")
    g.gt("m_T=P*/3", area / 3, "7.05")
    g.gt("m_T using 30.30r", 4 * (R("5.28833899") - R("30.30") * RADIUS) / 3, "7.05")
    g.lt("J and max eigenvalue Jg^-1", (1 + R(".172") ** 2).sqrt(), "1.02")
    # Graph metric with true slope <= .172. Sylvester bounds 1.3 and
    # 14.5 on the integer Gram give the full eight-row flux estimates.
    basis = flux_basis(faces)
    I, J, K = bump()
    assert I > 0 and J > 0 and K > 0
    md = g.between("m_d=R_d^2 I", DISK**2 * I, ".00909", ".00919")
    Z = g.lt("Z=sqrt(2*1.02*(R_d^2 J_b+K_b))", (2 * R("1.02") * (DISK**2 * J + K)).sqrt(), "1.35")
    sigma = g.gt("sqrt(1.3) inf m_d", R("1.3").sqrt() * md.lower(), ".01037")
    kappa = g.lt(
        "1.02 sqrt(14.5/1.3) sup m_d / inf m_d",
        R("1.02") * (R("14.5") / R("1.3")).sqrt() * md.upper() / md.lower(),
        "3.45",
    )
    right = g.lt("sqrt(7) sup Z / sigma_lower", R(7).sqrt() * Z.upper() / sigma, 345)
    return g.finish(
        P_star=interval(area),
        m_T=interval(area / 3),
        J=["1", "1.02"],
        basis=basis,
        disk_radius=".14",
        panels=256,
        I=interval(I),
        J_b=interval(J),
        K_b=interval(K),
        tail_upper=["exp(-256)", "exp(-512)", "256^4 exp(-512)"],
        m_d=interval(md),
        Z=interval(Z),
        sigma_lower=interval(sigma),
        kappa_upper=interval(kappa),
        C_right_upper=interval(right),
    )


def dependencies(master):
    return {
        "research_v2/cert/goal_a_master_cert.json": MASTER,
        "research_v2/cert/verify_goal_a_master.py": MASTER_SOURCE,
        **master["pins"],
    }


def build(inputs):
    m, c, t, b, d, p = inputs
    bind(m, c, t, b)
    g = Checks()
    closure(g, m, b)
    coverage = curve_checks(g, c)
    charts = chart_checks(g, t, p)
    jet = vertices(g, d)
    producer = "research_v2/cert/c1_curves_and_traces.py"
    centers = fan_centers(checked(ROOT / producer, m["pins"][producer]))
    geo = geometric_inputs(g, c, b, centers)
    common = g.finish(
        embedding=embedding(g),
        fan_centers=[[u, "0"] for u in centers],
        branch_coverage=coverage,
        charts=charts,
        degree=1,
        embedded_ball_radius="1e-6",
        bulk_status=b["status"],
        replacement_status=b["replacement_status"],
        uniqueness_full_ball_status=UNIQUE,
    )
    gates = {
        "C2-G1": g1(b, jet, geo),
        "C2-B1": b1(geo),
        "C2-B2": b2(jet, geo),
        "C2-B3": b3(jet, geo),
    }
    faces, gates["C2-G2"] = g2(jet, geo)
    gates["C2-B4"] = b4(m, b, faces)
    assert flint.ctx.prec == BITS
    return {
        "status": "[PROVED] Goal C computational gates on Goal A",
        "minimality": "[CONDITIONAL on Goal B c_0 > 0]",
        "bits": BITS,
        "flint": VERSION,
        "interval_format": "outward decimal endpoints, strict margin rounded down",
        "source_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
        "dependencies": dependencies(m),
        "common": common,
        "gates": gates,
    }


def negative_tests(inputs):
    # Start with a passing replay. Mutate decoded records after authentication
    # so that semantic tests cannot pass just because the file hash changed.
    cert = build(inputs)
    m, c, t, b, d, p = inputs
    jet = vertices(Checks(), d)
    actions = group(SITES)
    faces = stamps(actions)
    data = cert["gates"]["C2-G2"]["trees"]
    wrong = dict(FRAMES)
    *frame, n = wrong["F2"]
    wrong["F2"] = (*frame, tuple(-x for x in n))
    bad_strip = {**t["strips"], "e12": dict(t["strips"]["e12"], reflected_logit_half=False)}
    bad_comparison = {**t["comparison"], "cap_X": dict(t["comparison"]["cap_X"], strict=1)}
    missing = {k: v for k, v in t["caps"].items() if k != "F2 D"}
    short = {**c["tables"], "8": c["tables"]["8"][1:]}
    inflated = dict(m, closure_direct=dict(m["closure_direct"], r_exist_upper=Decimal("4.5027e-8")))
    columns, _ = incidence(faces, jet, Checks())
    mids, pairs, target = TREES[0]
    bad_tree = [(mids.replace("061", "021"), pairs, target), TREES[1]]
    basis = cert["gates"]["C2-B4"]["basis"]
    reversed_cols = [list(col) for col in zip(*basis["flux"])]
    reversed_cols[0] = [-x for x in reversed_cols[0]]
    panel_lo, panel_hi = bump_panel(255, 256)
    panel_hi[2] = -panel_hi[2]
    limbs = [list(row) for row in d["jet_qd4_hex"][:3]]
    limbs[0][0] = "0x1.0p-1"
    producer = (CERT / "c1_curves_and_traces.py").read_bytes()
    shifted = producer.replace(b'".30" if f else "-.04"', b'".31" if f else "-.04"', 1)
    assert shifted != producer
    cases = {
        "stale master digest": lambda: checked(CERT / "goal_a_master_cert.json", "0" * 64),
        "stale producer digest": lambda: bind(m, dict(c, source_sha256="0" * 64), t, b),
        "wrong master status": lambda: closure(Checks(), dict(m, status=PROVED), b),
        "wrong replacement status": lambda: closure(Checks(), m, dict(b, replacement_status=PROVED)),
        "wrong original bulk status": lambda: closure(Checks(), m, dict(b, status=PROVED)),
        "full ball uniqueness promoted": lambda: closure(
            Checks(), dict(m, uniqueness_full_ball_status=PROVED), b
        ),
        "untyped comparison": lambda: chart_checks(Checks(), dict(t, comparison=bad_comparison), p),
        "swapped label order": lambda: group((SITES[1], SITES[0], *SITES[2:])),
        "wrong normal orientation": lambda: stamps(actions, wrong),
        "duplicate midpoint stamp": lambda: incidence(faces[:-1] + faces[:1], jet, Checks()),
        "missing cap": lambda: chart_checks(Checks(), dict(t, caps=missing), p),
        "missing reflected half-arm": lambda: chart_checks(Checks(), dict(t, strips=bad_strip), p),
        "incomplete half-arm table": lambda: curve_checks(Checks(), dict(c, tables=short)),
        "inflated material radius": lambda: closure(Checks(), inflated, b),
        "failed strict ball gap": lambda: separations(Checks(), faces, data, Q(".051")),
        "equality at strict threshold": lambda: Checks().gt("gap", R(".584"), ".584"),
        "nonfinite Arb": lambda: real(arb("nan")),
        "T1 member replaced by T2 member": lambda: trees(faces, columns, bad_tree),
        "reversed F3 flux column": lambda: check_flux(basis["fields"], reversed_cols),
        "negative last bump panel upper value": lambda: check_panel(panel_lo, panel_hi),
        "vertex jet leading limb": lambda: vertices(Checks(), dict(d, jet_qd4_hex=limbs)),
        "changed F2 fan center": lambda: fan_centers(shifted),
    }
    for label, run in cases.items():
        try:
            run()
        except AssertionError:
            print("Rejected", label)
        else:
            raise AssertionError("Mutation survived: " + label)
    assert len(cases) >= 22
    print(f"Rejected {len(cases)}/{len(cases)} mutations")


def report_runtime(path):
    runtime = {
        "python_version": platform.python_version(),
        "flint_version": flint.__version__,
        "arb_prec_bits": flint.ctx.prec,
        "reexec_used": os.environ.get("GOAL_C_REEXEC") == "1",
    }
    data = json.dumps(runtime, sort_keys=True)
    print(data, file=sys.stderr)
    if path is not None:
        path.write_text(data + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--verify", action="store_true", help="recompute and compare every byte")
    modes.add_argument(
        "--negative-tests", action="store_true", help="reject adversarial in-memory mutations"
    )
    parser.add_argument(
        "--runtime-out", type=Path, help="also write runtime metadata to a separate JSON file"
    )
    args = parser.parse_args()
    inputs = load_inputs()
    if args.runtime_out is not None:
        path = args.runtime_out
        protected = [SOURCE, OUT, *(ROOT / name for name in dependencies(inputs[0]))]
        if path.resolve() == OUT.resolve() or (
            path.exists() and any(p.exists() and path.samefile(p) for p in protected)
        ):
            parser.error("--runtime-out must be separate from the certificate, verifier and inputs")
    report_runtime(args.runtime_out)
    if args.negative_tests:
        negative_tests(inputs)
        return
    cert = build(inputs)
    data = (json.dumps(cert, sort_keys=True, indent=2, allow_nan=False) + "\n").encode("utf-8")
    if args.verify:
        assert OUT.read_bytes() == data, "Goal C replay differs"
        print("Byte-identical replay", OUT.name)
    else:
        OUT.write_bytes(data)
        print("Generated", OUT.name)
    print("224-bit Arb + exact FLINT | 69 pins | 32 chart comparisons |", *sorted(cert["gates"]))
    common = len(cert["common"]["comparisons"])
    specific = sum(len(g["comparisons"]) for g in cert["gates"].values())
    print(f"Strict comparisons: {common} common + {specific} gate-specific = {common + specific}")
    print(sha256(data).hexdigest())


if __name__ == "__main__":
    main()
