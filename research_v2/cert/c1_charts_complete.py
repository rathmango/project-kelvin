"""P10-B. Quadratic strips and Hermite sectors. Run with python -B."""

import argparse
import bisect
import hashlib
import itertools
import json
import math
import os
import resource
import subprocess
import sys
import time
from functools import lru_cache
from math import comb, factorial as fac
from multiprocessing import get_context
from pathlib import Path

sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("assertions required")
assert __debug__
import c1_curves_and_traces as g
import c1_caps_strips_and_c2_tile as deep
from c1_curves_and_traces import (
    check,
    Split,
    dot,
    det,
    tr,
    mv,
    mm,
    add,
    sub,
    mul,
    sym,
    mag,
    up,
    down,
    unit,
    cross,
    hull,
)

HERE = Path(__file__).resolve().parent
OUT = HERE / "c1_charts_cert.json"
PIN = {
    "c1_curves_and_traces.py": "9c200695c939ef9a9bfee1dc48f4cadb89d9369e92cc19262854e60c134a63ff",
    "c1_curves_cert.json": "801fb09b99a09224eefe4b2658b4423237345094bc652559a6536bf8b399b626",
    "c1_curves_report.md": "a9d36cbd0cae3b5a7714c2752d96d34d83c3de4cad999f1795f7007d7842a210",
    "c1_caps_strips_and_c2_tile.py": "228c181f1ace4a3725605efc0d8d991f707614fe6b2b11150f62929cec05c229",
    "c1_caps_strips_cert.json": "b7058e8f07c2715a41ad062470515bed9dc3f339e899eadfbaee5acaf6f0ff0e",
    "c1_caps_strips_report.md": "2429de21c244b9aef366148b656e3c041276da178d89f1f24c128bdbe49ce95b",
    "../exact_smooth_center.py": "53c911cf0461f54c6faede9f41835a314e9ace999297eafb3a1e6c6327e0020a",
    "../p6a_actual_charts_audit.md": "43e4e30a76980190b486583cc1467d3e8ba3d9f744cdc5f468b3d04301fa8d36",
    "../p6a_chart_results.json": "8aa9f1a9ce1ab38080f8ecacca0318edf5b510e60fc4e9a1fb70670370f5f575",
    "../p8b_169bit_cert_blueprint.md": "d8dfb29e348c49020aca7c4b38689ecde4a7410857eddfca16887bf1fac97e8b",
    "../p4c_smooth_center_and_continuum_M.md": "9e683d6dad2801dc4229a4c5d467efffcef03a712cf9dda0b64263a692cf5aff",
    "../verify_p7a_slepian_budget.py": "555df7913ffa7f4e2c5d27a25da0a0cebb57bab5a5f128a5abeb20a07404d133",
    "../verify_p8b_interval_pilot.py": "11ba482e46c2fb0e9782b515ae5c11e88a64c25c0297a53767b98e6c250bc080",
    "../../experiments/scripts/s20v2_gate20a2a_certify_surrogate.py": "2ab57457a01807732a910901faed0255eb1a0a5b7458d7c84214a028697ac777",
}
NAMES = {"12": "e12", "24": "e24", "a": "e48_1a", "b": "e48_1b", "2": "e48_F2", "8": "e8"}
ARMS = [
    (("a", 0, 1), ("a", 0, 0)),
    (("a", 1, 0), ("b", 1, 0)),
    (("b", 0, 0), ("12", 1, 0)),
    (("24", 0, 1), ("24", 0, 0)),
    (("24", 1, 0), ("2", 0, 0)),
    (("2", 1, 0), ("8", 1, 0)),
]


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def driver():
    for name, h in PIN.items():
        assert sha(HERE / name) == h, name
    sys.path.insert(0, str(g.ROOT / "experiments/scripts"))
    import mpmath as mp
    import s20v2_gate20a2a_certify_surrogate as gate

    mp.mp.prec = mp.iv.prec = 224
    fs = [gate.SURROGATE_JSON, gate.LTPS_JSON, gate.OUT_JSON]
    hashes = {p.name: sha(p) for p in fs}
    assert list(hashes.values()) == g.SHA
    d, lt, archive = [json.loads(p.read_text()) for p in fs]
    orbit, z = gate.build_exact_ltps_iv(d, lt)
    assert archive["status"] == z["status"] == "PASS"
    co = [
        [(k, [list(map(int, w)) for w in t._mpi_]) for k, t in orbit[o][i].items()]
        for o, i in g.SITES
    ]
    sp = [
        {
            k: v.tolist() if hasattr(v, "tolist") else v
            for k, v in gate.build_face_ring_spec_arrays(d["ansatz"], j).items()
        }
        for j in (0, 1)
    ]
    args = [d, sp, co, hashes, archive["corner_cap_proof_mpiv"]["ray_enclosure_cert"]["rays"]]
    pkg = sorted(
        (Path.home() / ".cache/uv/archive-v0").glob(
            "*/lib/python3.13/site-packages/python_flint-0.9.0.dist-info"
        )
    )
    py = Path.home() / ".local/share/uv/python/cpython-3.13-macos-aarch64-none/bin/python3.13"
    return subprocess.run(
        [str(py), "-B", str(Path(__file__).resolve()), "--arb", *sys.argv[1:]],
        input=json.dumps(args),
        text=True,
        env=dict(os.environ, PYTHONPATH=str(pkg[0].parent)),
    ).returncode


def init(d, sp, co, hashes, rays):
    global R, J, P, M, O, Z, AL, archive, LENGTH, UV, TIP, GUIDES, INPUT, DATA
    INPUT = hashes
    DATA = d, sp, co, rays
    g.init(d, sp, co)
    R, J, P, M, O, Z = g.R, g.J, g.P, g.M, g.O, g.Z
    archive = json.loads((HERE / "c1_curves_cert.json").read_text())
    assert archive["status"] == "[PROVED]" and archive["hashes"] == hashes
    assert archive["source_sha256"] == PIN["c1_curves_and_traces.py"]
    AL = (-O / 3).acos()
    LENGTH = {
        a: R(l).union(R(h)) for a in NAMES for l, h in [archive["branches"][key(a)]["length"]]
    }
    UV = [[[c.u, c.v] for c in q] + [[c.u, -c.v] for c in q[:0:-1]] for q in g.corners]
    TIP = {}
    for i, arms in enumerate(ARMS):
        s = 1 if i < 3 else -1
        m = g.corners[i // 3][i % 3]
        nu = unit([-m.gu, -m.gv, O])
        # Following the boundary from first outgoing to second.
        for j, (a, end, flip) in enumerate(arms):
            p, q = g.vertices(a)
            if end:
                p, q = q, p
            if flip:
                p, q = [p[0], -p[1]], [q[0], -q[1]]
            assert max(map(mag, sub(p, [m.u, m.v]))) < R("1e-50")
            # Determine which exact sector ray projects onto this branch.
            candidates = []
            for t in (-1, 1):
                c, b = (AL / 2).cos(), t * (AL / 2).sin()
                v = [
                    (c * m.yv - b * m.xv) / (m.xu * m.yv - m.xv * m.yu),
                    (b * m.xu - c * m.yu) / (m.xu * m.yv - m.xv * m.yu),
                ]
                if dot(unit(v), unit(sub(q, p))) > R(".98"):
                    candidates.append([*v, m.gu * v[0] + m.gv * v[1]])
            (T,) = candidates
            N = mul(s * (1 - 2 * j), cross(nu, T))
            if not flip:
                TIP[a, end] = (T[:2], N[:2])
                assert g.side(a) * (1 - 2 * end) == s * (1 - 2 * j)
    TIP["12", 0] = (
        [TIP["12", 1][0][0], -TIP["12", 1][0][1]],
        [TIP["12", 1][1][0], -TIP["12", 1][1][1]],
    )
    GUIDES = {
        k: list(map(R, v if isinstance(v, list) else [v]))
        for k, v in g.guards.items()
        if k.startswith(("strip", "cap"))
    }


def key(a):
    return "48" if a in ("a", "b", "2") else a


def ipow(x, j):
    if j == 0:
        return O
    if j == 1:
        return x
    t = ipow(x, j // 2)
    return (t * t) * x if j % 2 else t * t


def sq(x):
    return x * x


def size(v):
    return sum((mag(t) ** 2 for t in v), Z).sqrt().upper()


def limits(xs):
    return [max(map(mag, w)) for w in zip(*xs)]


def aspoly(v):
    return P(v.p.coeffs())


def jet(v, h, z, n):
    p = aspoly(v)
    d = O
    ret = []
    for j in range(n + 1):
        ret.append((p(z) + sym(v.e * fac(j) * 2**j)) * d)
        d = d / (h * (j + 1))
        p = p.derivative()
    return J(ret)


def scalar_profile(phi, u):
    # Differentiate the entire difference, retaining all cancellations.
    x = sym(O / 2)
    w = jet(u, O, x, 3)
    v = jet(phi, O, x, 3)
    assert abs(w[1]) > 0
    v = v(J([Z, *w.coeffs()[1:]]).reversion())
    return [mag(v[i]) * fac(i) for i in range(4)]


def edge_jobs():
    for k, rows in archive["tables"].items():
        for j, row in enumerate(rows[:-1]):
            if row[6] != "T" and min(row[2], rows[j + 1][4]) > 10**30:
                yield k, j


def readrow(k, j):
    a, b = archive["tables"][k][j : j + 2]
    x, y = [R((m, e)) for m, e, *_ in (a, b)]
    s, u = [R(z).union(R(z + w)) / 10**40 for z, w in ((a[2], a[3]), (b[4], b[5]))]
    return x, y, s, u


def model(v, n):
    p = aspoly(v)
    # Truncate only after differentiating. Radius .5 in original variable.
    out = []
    for i in range(n + 1):
        c = p.coeffs()
        e = v.e * fac(i) * 2**i + sum((abs(t) * R(".5") ** j for j, t in enumerate(c) if j >= 9), Z)
        out.append([p[0] + sym(e), *c[1:9]])
        p = p.derivative()
    return out


def unpack(p):
    return [P(t) for t in p]


def edge_panel(job):
    k, j = job
    x, y, s, u = readrow(k, j)
    c, h = (x + y) / 2, y - x
    profiles = []
    panels = []
    if k == "8":
        g.deg(24)
        a = g.TM(Z)
        v = g.corners[1][2].v
        b = g.TM(J([c * v, h * v]))
        for reg in g.choices("8", a, b):
            F = g.base("8", a, b, reg, None, False)
            off = (b - v).eval(sym(O / 2))
            assert mag(off) < 3 * off.abs_lower()
            profiles.append((mag(off), scalar_profile(F[0], b)))
            panels.append(model(F[1], 3))
    else:
        cap = g.base
        result = {}

        def collect(name, *args, **kw):
            result[name] = cap(name, *args, **kw)
            return result[name]

        g.base = collect
        try:
            for G, F, _, Q, _, _, rs, feet in g.candidates(k, c, h, 32):
                sp = g.norm([q.shrink(1) / h for q in G])
                d = aspoly(sp).integral()
                # On a crossing slab use speed range, not a single analytic primitive.
                assert sp.eval(sym(R(2) / 3)) > 0
                primitive = [d.coeffs(), sp.e, sp.eval(sym(R(2) / 3))]
                panels.append(
                    [
                        list(map(lambda q: model(q, 5), G)),
                        {a: [model(q, 4), model(w, 3)] for a, (q, w) in F.items()},
                        primitive,
                    ]
                )
                if k == "48":
                    for a in F:
                        p, v, b = g.proj(a, G)
                        ends = g.vertices(a)
                        dist = [(p - e[0]).eval(sym(O / 2)) for e in ends]
                        r = min(map(mag, dist))
                        assert r < 3 * min(v.abs_lower() for v in dist)
                        profiles.append((r, scalar_profile(b - result[a][0], p)))
        finally:
            g.base = cap
    return k, j, g.compress([panels, profiles])


def charts_init(edges):
    global SERIES, GRID, CACHED, VERT, RAW
    SERIES, GRID, CACHED, VERT, RAW = {}, {}, {}, {}, edges
    g.deg(5)
    for k in archive["tables"]:
        inds = sorted(j for kk, j in edges if kk == k)
        assert inds == list(range(inds[0], inds[-1] + 1))
        GRID[k] = []
        for j in [*inds, inds[-1] + 1]:
            m, e, p, dp, q, dq, *_ = archive["tables"][k][j]
            t = (R(p).union(R(p + dp)) / R(q).union(R(q + dq))).log()
            GRID[k].append(t)
        assert all(a < b for a, b in zip(GRID[k], GRID[k][1:]))
        assert GRID[k][0] <= (-21.5 if k not in ("12", "8") else R("1e-24")) and GRID[k][-1] > 21.5
        SERIES[k] = (inds[0], [x.lower() for x in GRID[k]], [x.upper() for x in GRID[k]])
    for a in NAMES:
        VERT[a] = g.vertices(a)
    return weld_bound(edges)


def weld_bound(edges):
    # Simultaneous absolute Cartesian partial bounds through 3. For x<=2e-5
    # map D/dx,D/dy to |x| D and bound the endpoint mask by majorants.
    # h2(0,v) and -2g/3 are treated in exactly the same calculation.
    Q = P([8, 9, 9, 9])
    q = Q * Q * (O / 48)
    q[0] = 0

    def poly(x):
        # P'=2772 t^5(1-t)^5 . Expand both factors about the same value.
        d = P([1])
        for i in range(3):
            d += (
                2772
                * sum(comb(5, i - j) * comb(5, j) * O / 2 ** (2 * (5 - i)) for j in range(i + 1))
                * x ** (i + 1)
                * (O / (i + 1))
            )
        return d

    B = poly(q) * poly(P([0, 2]))
    assert B[0] == 1
    P([1, 1, 1, 1]) ** 24
    # derivatives of (1-(u/.08)^4)^6 or vertical switch
    W = poly(P([0, O / R(".09")]))
    A = P([1]) + ((P([1, O / R(".08")]) ** 4) - 1)
    A = A**6
    W = P([max(mag(W[i]), mag(A[i])) for i in range(4)])
    cone = [Z] * 4
    flat = [Z] * 4
    for (k, j), data in edges.items():
        if k not in ("48", "8"):
            continue
        for r, b in g.decompress(data)[1]:
            # |x| varies by less than a factor of three, checked independently
            # via coordinate velocity and chord monotonicity below.
            p = P([v / fac(i) for i, v in enumerate(b)])
            near = r < R("6.1e-5")
            mask = P([B[i] * (3 / r) ** i for i in range(4)]) if near else P([1])
            f = p * mask * W
            L = cone if near else flat
            for i in range(4):
                L[i] = max(L[i], mag(f[i]) * fac(i))
    # Remaining profiles lie inside the locked disk. Every nonzero cone
    # term at x off the plateau is bounded before allowing x down to zero.
    # The uncomputed portions have offset <1.2e-10 (unit speed).
    # P9-B §3, for nonzero terms |x|>=distance/9. Real boxes
    # charged here stay at least 1e-10 from each vertex.
    r = R("1.2e-10")
    D = P([100 * 20**k for k in range(4)]) * B
    # Scale each coefficient before applying the smooth outer mask.
    D = (
        P(
            [
                D[k]
                * (
                    r ** (R("4.5") - k)
                    + R("1e-48") * (r if k < 3 else R("1e-11")) ** (R("2.9") - k)
                )
                for k in range(4)
            ]
        )
        * W
    )
    rem = [mag(D[j]) * fac(j) for j in range(4)]
    price = [2 * max(x, y, z) for x, y, z in zip(flat, cone, rem)]
    assert all(x < R(y) for x, y in zip(price[1:], ["1e-12", "1e-10", "1e-5"])), price
    for k in ("8", "48"):
        j = SERIES[k][0]
        if k == "48":
            assert readrow(k, j)[2] < r
        assert readrow(k, j + len(GRID[k]) - 2)[3] < r
    return dict(
        whole=list(map(up, price)),
        profile=list(map(up, flat)),
        masked=list(map(up, cone)),
        locked=list(map(up, rem)),
    )


@lru_cache(512)
def load_panel(k, j):
    x, y, s, u = readrow(k, j)
    data = g.decompress(RAW[k, j])[0]
    if k == "8":
        return x, y, s, u, [unpack(t) for t in data]
    return (
        x,
        y,
        s,
        u,
        [
            (
                [unpack(q) for q in G],
                {a: (unpack(q), unpack(w)) for a, (q, w) in F.items()},
                (P(d), err, speed),
            )
            for G, F, (d, err, speed) in data
        ],
    )


def node_range(a, u):
    k = key(a)
    start, lo, hi = SERIES[k]
    i = bisect.bisect_left(hi, u.lower()) - 1
    j = bisect.bisect_right(lo, u.upper())
    if k in ("8", "12") and i < 0:
        i = 0
    assert 0 <= i < j < len(lo), (a, u, i, j)
    return range(i + start, j + start)


def fraction(u):
    p = 1 / (1 + (-u).exp())
    q = 1 / (1 + u.exp())
    return p, q


def evaluate_edge(a, u, near):
    if a == "12" and u < 0:
        v = evaluate_edge(a, -u, 1 - near)
        for j, w in enumerate(v):
            # Y-limiting displacement quotient, T, RT', R²T'', N and its
            # next three derivatives, D,RD',R²D'', gradient, RHessian.
            r = (0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 0, 0)[j]
            v[j] = [(-1) ** (r + i) * t for i, t in enumerate(w)]
        return v
    if a == "12" and u.contains(0) and u.lower() < 0:
        # Handle the reflection without recursing on outward hulls at 0.
        w = positive_edge(a, Z.union(u.upper()), near)
        v = positive_edge(a, Z.union(-u.lower()), 1 - near)
        for j, row in enumerate(v):
            r = (0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 0, 0)[j]
            v[j] = [(-1) ** (r + i) * t for i, t in enumerate(row)]
        return hull(w, v)
    return positive_edge(a, u, near)


def positive_edge(a, u, near, extra=False):
    L = LENGTH[a]
    p, q = fraction(u)
    scale = L * p * q
    x = L * (p if not near else q)
    k = key(a)
    end = VERT[a][near]
    sign = 1 - 2 * near
    T0, N0 = TIP[a, near]
    result = None
    for i in node_range(a, u):
        l, r, s, t, rows = load_panel(k, i)
        h = r - l
        for item in rows:
            if a == "8":
                z = ((t - x) / (h * g.corners[1][2].v) + O / 2).intersection(sym(O / 2))
                w = J([Q(z) / (g.corners[1][2].v * h) ** j / fac(j) for j, Q in enumerate(item)])
                N = g.unit([J([1]), J([]), w])
                D = [[Z, Z], [Z, O], [Z, Z], [Z, Z]] + [
                    [v[j] * fac(j) * scale**j for v in N[:2]] for j in range(4)
                ]
            else:
                G, F, (d, err, speed) = item
                if len(rows) > 1:
                    for q0 in rows:
                        speed = speed.union(q0[2][2])
                # Use nearest endpoint and a certified interval Newton step.
                initial = ((x - (s if not near else t)) / h) / speed
                z = ((initial - O / 2) * sign).intersection(sym(O / 2))

                def at(z):
                    if len(rows) > 1:
                        return (s if not near else t) + h * speed * (O / 2 + sign * z)
                    y = (R(4) / 3) * z
                    w = R(-2 * sign) / 3
                    return (s if not near else t) + sign * h * R(".75") * (
                        d(y) - d(w) + (y - w) * sym(err)
                    )

                # Speed on a joint knot box must cover all alternatives.
                if len(rows) == 1:
                    mid = z.mid().max(-O / 2).min(O / 2)
                    z = z.intersection(mid + sign * (x - at(mid)) / (h * speed))
                mid = z.mid().max(-O / 2).min(O / 2)
                z = z.union(mid)

                def jet1(q, b):
                    return J([Q(z) / h ** (i + b) / fac(i) for i, Q in enumerate(q[b:])])

                V = [jet1(v, 1) for v in G]
                m = g.norm(V)
                b, H, v = g.derive(a, V, list(map(lambda q: jet1(q, 0), F[a])))
                normal = g.unit([-b[0], -b[1], J([1])])
                T = [w / m for w in v]
                N = mul(g.side(a), cross(normal, T))
                W = normal[2]
                Hm = (H[0][0] + H[1][1] - dot(b, mv(H, b)) * W * W) * W
                B = [Hm * w - g.jder(t0) / m for w, t0 in zip(normal, T)]
                Y = g.proj(a, [v[0](mid) for v in G])[:2]
                x0 = at(mid)
                # Subtract the affine part before enclosing the variation.
                correction = [
                    (
                        y
                        - d0
                        - x0 * e0
                        + (z - mid) * h * (w[0] - sign * e0 * (speed if len(rows) > 1 else m[0]))
                    )
                    / x
                    for y, d0, e0, w in zip(Y, end, T0, v)
                ]

                def jets(w, n):
                    o = []
                    for j in range(n + 1):
                        o.append([t[0] * scale**j for t in w[:2]])
                        if j < n:
                            w = [g.jder(t) / m for t in w[:2]]
                    return o

                D = [
                    correction,
                    *jets(T, 2),
                    *jets(N, 3),
                    *jets(B, 2),
                    [b[0][0], b[1][0]],
                    [scale * w[0] for w in (H[0][0], H[0][1], H[1][1])],
                ]
                if extra:
                    D.append(jets(B, 3)[-1])
            result = D if result is None else hull(result, D)
    return result


# Polar scalar charts. Partial derivatives in log radius and angle.
@lru_cache(2048)
def radial(w, n, l, rad):
    z = R(l, rad)
    rows = []
    for a, i in w.rad:
        e = (a * z).exp()
        b = [ipow(z, j) for j in range(i + 1)]
        row = []
        for k in range(n + 1):
            row.append(e * b[-1] / fac(k))
            b = [a * b[j] + j * b[j - 1] for j in range(i + 1)]
        rows.append(row)
    return M(rows).transpose() * w.A


@lru_cache(2048)
def angular(w, n, t, rad):
    z = R(t, rad)
    rows = []
    trig = {}
    for key, (i, a, k) in zip(w.keys, w.ang):
        if key not in trig:
            trig[key] = (a * z).sin_cos()
        s, c = trig[key]
        u, v = (s, c) if k else (c, -s)
        b = [ipow(z, j) * u for j in range(i + 1)]
        d = [ipow(z, j) * v for j in range(i + 1)]
        row = []
        for j in range(n + 1):
            row.append(b[-1] / fac(j))
            b, d = (
                [a * d[m] + m * b[m - 1] for m in range(i + 1)],
                [-a * b[m] + m * d[m - 1] for m in range(i + 1)],
            )
        rows.append(row)
    return M(rows)


def ivkey(z):
    return float(z.mid()), float(mag(z - R(float(z.mid())))) * 1.00001


def polar_jet(w, x, y, n):
    check(x > 0)
    l, t = (x * x + y * y).log() / 2, (y / x).atan()
    assert l.is_finite()
    m, r = ivkey(l)
    b, h = ivkey(t)
    assert R(m, r).contains(l) and R(b, h).contains(t)
    return (radial(w, n, m, r) * angular(w, n, b, h)).tolist()


def scalar_chart(m, du, dv):
    dx, dy = m.xu * du + m.xv * dv, m.yu * du + m.yv * dv
    u, v = dx.mid(), dy.mid()
    z = Z
    for _ in range(4):
        val, p, q = g.pilot.Polar.__call__(m.W, u - m.ax * z, v - m.ay * z)
        z = (z + (val - z) / (1 + m.ax * p + m.ay * q)).mid()
    err = g.pilot.Polar.__call__(m.W, u - m.ax * z, v - m.ay * z, False) - z
    radius = mag(err) * 2 + (dx.rad() + dy.rad()) / 2 + R("1e-55")
    for _ in range(4):
        tube = sym(radius)
        x, y = dx - m.ax * (z + tube), dy - m.ay * (z + tube)
        _, p, q = g.pilot.Polar.__call__(m.W, x, y)
        rem = err + p * (dx - u) + q * (dy - v) - (m.ax * p + m.ay * q) * tube
        if tube.contains_interior(rem):
            break
        radius = 2 * mag(rem)
    else:
        raise Split("corner inclusion")
    t = (z + tube).union(Z)
    _, p0, q0 = g.pilot.Polar.__call__(m.W, dx - m.ax * t, dy - m.ay * t)
    check(abs(p0 * m.ax + q0 * m.ay) < 1, "root branch")
    return z + rem


def rect_jet(r, x, y, n):
    a, b = round(float(x) * 16) / 16, round(float(y) * 16) / 16
    p, _ = r.translate(a, b)
    s = x - a
    out = []
    for i in range(n + 1):
        z = P([q(s) for q in p])
        row = []
        for j in range(n + 1):
            row.append(z(y - b) / fac(i) / fac(j))
            z = z.derivative()
        out.append(row)
        p = [q.derivative() for q in p]
    return out


@lru_cache(320)
def tile(f, i, k, a, b, d, n=11):
    try:
        low = spatial_coeff(f, (i, k), R(a), R(b), n - 1)
        high = spatial_coeff(f, (i, k), R(a, d), R(b, d), n)
        return low + [high[-1]]
    except (Split, g.pilot.Split, ValueError, ZeroDivisionError):
        return None
    finally:
        g.deg(5)


def bil(H, x, y):
    return H[0] * x[0] * y[0] + H[1] * (x[0] * y[1] + x[1] * y[0]) + H[2] * x[1] * y[1]


def tri(Q, x, y, z):
    return bil(Q, x, y) * z[0] + bil(Q[1:], x, y) * z[1]


def sigma(A):
    # Operator norm of a real 2-by-2 via its linear and antilinear parts.
    (x, y), (u, v) = A
    return (size([x + v, y - u]) + size([x - v, y + u])) / 2


def inverse(A):
    (a, b), (c, d) = A
    Q = a * d - b * c
    check(abs(Q) > R(".3"), "Jacobian")
    return [[d / Q, -b / Q], [-c / Q, a / Q]]


def curvature(p, H, Q, A):
    # |II|^2=(tr S)^2-2 det S . Frozen scaled coordinates.
    a, b = p
    c, d, e = H
    w = 1 + a * a + b * b
    j = 1 / w
    f = 1 + b * b
    l = 1 + a * a
    m = f * c + l * e - 2 * a * b * d
    v = m * m * j**3 - 2 * (c * e - d * d) * j * j
    # Also use the operator contraction bound for the nonnegative value.
    vv = (mag(c) ** 2 + 2 * mag(d) ** 2 + mag(e) ** 2) * j
    grad = []
    for i, (x, y) in enumerate([(c, d), (d, e)]):
        s, t, u = Q[i : i + 3]
        dm = f * s + l * u - 2 * a * b * t + 2 * ((c * y - d * x) * b + (e * x - d * y) * a)
        dw = 2 * (a * x + b * y)
        grad.append(
            j
            * j
            * (
                2 * m * dm * j
                - 2 * (s * e + c * u - 2 * d * t)
                + dw * j * (4 * (c * e - d * d) - 3 * m * m * j)
            )
        )
    return v.intersection(Z.union(vv)), mv(A, grad)


def lift3(A, B, D, p, H, Q):
    X = [v + [dot(v, p)] for v in A]
    Y = [v + [dot(v, p) + bil(H, A[i // 2], A[(i + 1) // 2])] for i, v in enumerate(B)]
    L = []
    for i, v in enumerate(D):
        x, y, z = [A[j] for j in ([0] * (3 - i) + [1] * i)]
        w = dot(v, p) + tri(Q, x, y, z)
        if i < 3:
            w += (3 - i) * bil(H, B[i], A[0])
        if i > 0:
            w += i * bil(H, B[i - 1], A[1])
        L.append(v + [w])
    return X, Y, L


def invblocks(A, B, D):
    # Rows are derivatives in the input directions, indexed by #second.
    I = inverse(A)
    H = [
        mul(-1, mv(tr(I), [bil(w, x, y) for w in tr(B)]))
        for x, y in [(I[0], I[0]), (I[0], I[1]), (I[1], I[1])]
    ]
    K = []
    for i in range(4):
        x, y, z = [I[j] for j in ([0] * (3 - i) + [1] * i)]
        m = [tri(w, x, y, z) for w in tr(D)]
        if i < 3:
            m = add(m, mul(3 - i, [bil(w, H[i], I[0]) for w in tr(B)]))
        if i > 0:
            m = add(m, mul(i, [bil(w, H[i - 1], I[1]) for w in tr(B)]))
        K.append(mul(-1, mv(tr(I), m)))
    return I, H, K


def norm2(v):
    x, y = tr(v)
    a = sum(t * t for t in x)
    b = sum(t * t for t in y)
    c = dot(x, y)
    return ((a + b + size([a - b, 2 * c])) / 2).abs_upper().sqrt()


def positive(A):
    n = len(A)
    for i in range(n):
        if not A[i][i] > 0:
            return False
        for j in range(i + 1, n):
            q = A[i][j] / A[i][i]
            for k in range(j, n):
                A[j][k] -= q * A[i][k]
    return True


def cap_cost(A, B, D, k):
    I, H, K = invblocks(A, B, D)
    d = abs(det(*A))
    u = sigma(I)
    s = [(d * k ** (2 * i - 5)).sqrt() for i in range(4)]
    u2 = norm2([mul(R(comb(2, j)).sqrt(), v) for j, v in enumerate(H)])
    u3 = norm2([mul(R(comb(3, j)).sqrt(), v) for j, v in enumerate(K)])
    # sym(H tensor I) has norm <= ||H|| ||I||. Compare the direct sum
    # with a nonnegative triangular matrix, including all multiplicities.
    A = M(
        [[s[1] * u, Z, Z], [s[2] * u2, s[2] * u**2, Z], [s[3] * u3, s[3] * 3 * u * u2, s[3] * u**3]]
    )
    Q = A.transpose() * A
    w = GUIDES["cap_X"][0]

    def passes(x):
        return positive(
            [[(x * x if i == j else Z) - mag(Q[i, j]) for j in range(3)] for i in range(3)]
        )

    check(passes(w - R(".000001")), "pullback")
    a, b = Z, w - R(".000001")
    for _ in range(8):
        t = (a + b) / 2
        if passes(t):
            b = t
        else:
            a = t
    return max(mag(s[0]), mag(b))


def validate(rows, keys):
    vals = [mag(x) for row in rows for x in row]
    for v, t in zip(vals, itertools.chain.from_iterable(GUIDES[k] for k in keys), strict=True):
        check(v < t, "guard", v, t)
    return vals


def cap_arm(arm, r):
    a, end, flip = arm
    sign = 1 - 2 * end
    T0, N0 = TIP[a, end]
    l = LENGTH[a]
    u = sign * (r / l).log()
    H, T, V, W, N, X, Y, Z3, *_ = evaluate_edge(a, u, end)
    V, W = V, mul(sign, W)
    X, Z3 = mul(sign, X), mul(sign, Z3)
    T = mul(sign, T)
    q = r / (l + r)
    b = (1 - q) ** 2
    sub(T, T0)

    def vec(t0, t, h, v, w, n, x, y, z, n0):
        D = [
            (1 - q) * h - q * t0,
            b * (t - t0) - q * (2 - q) * t0,
            b * (v - 2 * q * t),
            b * (w - 6 * q * v + 6 * q * q * t),
        ]
        G = [
            b * (n - n0) - q * (2 - q) * n0,
            b * (n - n0 + x) - q * (4 - 5 * q + 2 * q * q) * n0 - 2 * q * b * (n - n0),
            b * ((6 * q * q - 4 * q) * n + (2 - 6 * q) * x + y),
            b * ((18 * q * q - 24 * q**3) * n + (36 * q * q - 18 * q) * x + (3 - 12 * q) * y + z),
        ]
        return D, G

    def ref(v):
        return [v[0], -v[1] if flip else v[1]]

    return (
        ref(T0),
        ref(N0),
        [vec(*row) for row in zip(*map(ref, [T0, T, H, V, W, N, X, Y, Z3, N0]))],
    )


def cap_site(i, r, t, arm):
    s, c = (AL * t).sin_cos()
    frame = arm[0][:2]
    L = mm([[c, s], [-s, c]], frame)
    h = [{(x, y): Z for x in range(4) for y in range(4 - x)} for _ in range(2)]
    for j, (_, _, terms) in enumerate(arm):
        f = t if not j else 1 - t
        a = (1 - 2 * j) / AL
        H = [(1 + 2 * f) * sq(1 - f), 6 * f * (f - 1) * a, 6 * (2 * f - 1) * a * a, 12 * a**3]
        K = [
            AL * f * sq(1 - f),
            AL * (1 - f) * (1 - 3 * f) * a,
            AL * (6 * f - 4) * a * a,
            6 * AL * a**3,
        ]
        for k, (D, G) in enumerate(terms):
            for x, y in h[k]:
                h[k][x, y] += D[x] * H[y] + G[x] * K[y]
    jets = [deep.tocart(q) for q in h]
    F, C, B, D = [tr([w[j] for w in jets]) for j in range(4)]
    pos = add(L[0], F[0])
    A = [add(v, q) for v, q in zip(L, C)]
    center = g.corners[i // 3][i % 3]
    y = add([center.u, center.v], mul(r, pos))
    k = g.norm(pos)
    check(k > R(".75"), "cap distance")
    p, H, Q = surface(i // 3, *y, r)
    X, Y, U = lift3(A, B, D, p, H, Q)
    # Use exactly orthonormal leading columns for the constant part.
    p0 = [center.gu, center.gv]
    err = [v + [dot(v, p) + dot(w, sub(p, p0))] for w, v in zip(L, C)]
    E0 = [[dot(x, v) + dot(y, w) - dot(v, w) for x, w in zip(X, err)] for y, v in zip(X, err)]
    G = inverse([[E0[j][l] + int(j == l) for l in range(2)] for j in range(2)])
    e = mm(G, E0)

    def contract(G, Y):
        return [G[0][0] * x + 2 * G[0][1] * y + G[1][1] * z for x, y, z in tr(Y)]

    v = contract(G, Y)
    left = mm(G, X)
    b = mv(left, v)
    DE = []
    db = []
    for j in range(2):
        B0 = Y[j : j + 2]
        x = mm(B0, tr(X))
        dg = mm(mm(G, [add(p, q) for p, q in zip(x, tr(x))]), G)
        DE.extend(sum(dg, []))
        db.extend(
            add(
                mv(left, sub(contract(G, U[j : j + 3]), contract(dg, Y))),
                sub(mv(G, mv(B0, v)), mv(dg, mv(X, v))),
            )
        )
    V, dv = curvature(p, H, Q, A)
    costs = mul(r ** R("-.64"), [size(sum(e, [])), size(DE), size(b), size(db), mag(V), size(dv)])
    vals = validate([costs], ["cap_metric"])
    return vals + [cap_cost(A, B, D, k)]


def ev_surface(f, i, zone, u, v, z, scale):
    d0 = 0.0078125 if i >= 0 else min(0.0078125, 2.0 ** round(math.log2(float(z) / 15)))
    for j in range(5):
        d = d0 / 2**j
        a, b = round(float(u.mid()) / d) * d, round(float(v.mid()) / d) * d
        if not (mag(u - a) < d and mag(v - b) < d):
            if not j:
                raise Split("tile span")
            break
        dx, dy = u - a, v - b
        co = tile(f, i, zone, a, b, d)
        if co is None:
            continue
        n = len(co) - 1
        r = max(mag(dx), mag(dy))
        width = size(co[-1]) * r ** (n - 3) * scale**2 * n**3
        if width < R(".004") or j >= 4:
            break
    check(co is not None, "graph tile")
    xs = [O]
    for _ in range(len(co)):
        xs.append(xs[-1] * dx)
    row = []
    for power in range(0 if zone == 8 and i >= 0 else 1, 4):
        values = []
        for l in range(power + 1):
            v0 = Z
            for m in range(len(co) - 1, power - 1, -1):
                w = Z
                for h in range(m - power, -1, -1):
                    w = (
                        w * dy
                        + co[m][l + h]
                        * comb(l + h, l)
                        * comb(m - l - h, power - l)
                        * xs[m - power - h]
                    )
                v0 += w
            values.append(v0 * fac(l) * fac(power - l) * scale ** (power - 1))
        row.append(values)
    return row


def prod3(A, B):
    return [
        [
            sum(
                comb(k - i, j) * comb(i, l) * A[j + l][l] * B[k - j - l][i - l]
                for j in range(k - i + 1)
                for l in range(i + 1)
            )
            for i in range(k + 1)
        ]
        for k in range(4)
    ]


def sum3(A, B):
    return [add(x, y) for x, y in zip(A, B)]


def polar_cart(d, x, y, scale):
    # pull back a log-radius, angle jet by the complex logarithm
    a, b = d[1]
    c, h, e = d[2]
    Q = d[3]
    z = scale / g.C(x, y)
    A = [[z.real, z.imag], [-z.imag, z.real]]
    B = [
        [-(z * z).real, -(z * z).imag],
        [(z * z).imag, -(z * z).real],
        [(z * z).real, (z * z).imag],
    ]
    w = 2 * z * z * z
    D = [[w.real, w.imag], [-w.imag, w.real], [-w.real, -w.imag], [w.imag, -w.real]]
    X, Y, U = lift3(A, B, D, [a, b], [c, h, e], Q)
    return [d[0], *[[q[-1] for q in row] for row in (X, Y, U)]]


@lru_cache(1024)
def translated(r, a, b):
    p = r.translate(a, b)[0]
    out = []
    for i in range(4):
        out.append(p)
        p = [q.derivative() for q in p]
    return out


def ring_deriv(r, x, y):
    a, b = round(float(x.mid()) * 32) / 32, round(float(y.mid()) * 32) / 32
    rows = []
    for i, p in enumerate(translated(r, a, b)):
        q = P([v(x - a) for v in p])
        row = []
        for _ in range(4 - i):
            row.append(q(y - b))
            q = q.derivative()
        rows.append(row)
    return rows


def blend(xi, k):
    a, b = g.knots[k - 1 : k + 1]
    h = b - a
    z = (xi - a) / h
    z = z.intersection(Z.union(O))
    u = z * (1 - z)
    s = (
        z**5 * (126 + z * (-420 + z * (540 + z * (-315 + 70 * z))))
        if z > 0
        else ipow(z, 5) * (126 + z * (-420 + z * (540 + z * (-315 + 70 * z))))
    )
    return [
        s.intersection(Z.union(O)),
        630 * ipow(u, 4) / h,
        2520 * ipow(u, 3) * (1 - 2 * z) / h**2,
        2520 * ipow(u, 2) * (3 - 14 * u) / h**3,
    ]


def ring_terms(f, i, k, x, y, xi, scale):
    s = g.spec[f]
    a, b = g.corners[f][i].u, g.corners[f][i].v
    if i == 0:
        t = g.C(x, y) / xi.exp()
        if f:
            w = [t.imag, t.real, -t.imag, -t.real]
            w = mul(1 / R(s["c0_param"]), w)
            H = [
                2 * sum(comb(j, l) * w[l] * w[j - l] for l in range(j + 1)) - int(j == 0)
                for j in range(4)
            ]
        else:
            w = [O, Z, Z, Z]
            c = R(s["c0_param"])
            H = mul(2 / (1 - c), [t.real - c, -t.imag, -t.real, t.imag])
            H[0] -= 1
    else:
        a, b = R(s["rot_c"][i]), R(s["rot_s"][i])
        check(a * x - b * y > 0)
        w = [O, Z, Z, Z]
        H = mul(1 / R(s["th_half"][i]), [((b * x + a * y) / (a * x - b * y)).atan(), O, Z, Z])
    z = blend(xi, k) if k % 2 else None
    result = [[Z] * (j + 1) for j in range(4)]
    for l in range(3):
        if 2 * l + 1 <= k <= 2 * l + 3:
            a, b = g.knots[2 * l], g.knots[2 * l + 3]
            mid, h = (a + b) / 2, (b - a) / 2
            X = (xi - mid) / h
            rad = z if k == 2 * l + 1 else sub([O, Z, Z, Z], z) if k % 2 else [O, Z, Z, Z]
            e = (8 * (xi - mid) + R(2.75) * mid).exp() / scale
            d = ring_deriv(g.rect[f][1 + 3 * i + l], X, H[0])
            for j, q in enumerate(d):
                r = q[:]
                if j < 3:
                    r[1] = q[1] * H[1]
                if j < 2:
                    r[2] = q[2] * sq(H[1]) + q[1] * H[2]
                if j < 1:
                    r[3] = q[3] * ipow(H[1], 3) + 3 * q[2] * H[1] * H[2] + q[1] * H[3]
                d[j] = [
                    sum(comb(m, n) * r[n] * w[m - n] for n in range(m + 1)) / h**j
                    for m in range(4 - j)
                ]
            pref = [
                sum(comb(j, m) * 8 ** (j - m) * rad[m] for m in range(j + 1)) * e for j in range(4)
            ]
            for j in range(4):
                for l0 in range(j + 1):
                    result[j][l0] += sum(
                        comb(j - l0, m) * pref[m] * d[j - l0 - m][l0] for m in range(j - l0 + 1)
                    )
    return polar_cart(result, x, y, scale)


def surface(f, u, v, scale):
    check(v.rad() < R(".04"), "parity chart")
    sign = 1 if v.mid() >= 0 else -1
    v = v * sign
    active = []
    z = R(".3")
    for i, m in enumerate(g.corners[f]):
        x, y = u - m.u, v - m.v
        r = (x * x + y * y).sqrt()
        check(r > 0, "corner distance")
        z = z.min(r)
        check(r > R("1e-10"))
        if not r > g.knots[-1].exp():
            for j in range(8):
                if not (r > g.knots[j].exp() or (j and r < g.knots[j - 1].exp())):
                    active.append((i, j))
            if not r < g.knots[-1].exp():
                active.append((-1, 8))
    if not active:
        active = [(-1, 8)]
    check(len(active) < 3)
    data = None
    for i, k in active:
        row = ev_surface(f, i, 8, u, v, z, scale) if k == 8 else near_jet(f, i, u, v, z, scale)
        if 0 < k < 8:
            x, y = u - g.corners[f][i].u, v - g.corners[f][i].v
            xi = (x * x + y * y).log() / 2
            terms = ring_terms(f, i, k, x, y, xi, scale)
            if k == 7:
                extra = ev_surface(f, i, 8, u, v, z, scale)
                t = polar_cart([[t] + [Z] * j for j, t in enumerate(blend(xi, k))], x, y, scale)
                terms = sum3(terms, prod3(t, extra))
            row = sum3(row, terms[1:])
        data = row if data is None else hull(data, row)
    return [
        [x * sign ** (j + f) + sym(w) for j, x in enumerate(row)]
        for row, w in zip(data, [R("1e-12"), scale * R("1e-10"), scale**2 * R("1e-5")])
    ]


def cap_job(job):
    i, lo, hi = job
    n = 0
    rejected = {}
    top = [Z] * 7

    def visit(a, b, c, d, depth):
        nonlocal n, top
        r = a.union(b).exp()
        t = c.union(d)
        k = (a.mid().man_exp(), b.mid().man_exp())
        if k not in cache:
            cache[k] = [cap_arm(v, r) for v in ARMS[i]]
        try:
            row = cap_site(i, r, t, cache[k])
            n += 1
            top = limits([top, row])
        except (Split, ValueError, ZeroDivisionError) as e:
            msg = str(e.args[0]) if e.args else "domain"
            rejected[msg] = rejected.get(msg, 0) + 1
            if depth > 30:
                raise RuntimeError((i, a, b, c, d, e)) from e
            if b - a > 2 * (d - c):
                z = (a + b) / 2
                visit(a, z, c, d, depth + 1)
                visit(z, b, c, d, depth + 1)
            else:
                z = (c + d) / 2
                visit(a, b, c, z, depth + 1)
                visit(a, b, z, d, depth + 1)

    cache = {}
    a, b = R(lo), R(hi) if hi else R(".03").log()
    for j in range(16):
        visit(a, b, R(j) / 16, R(j + 1) / 16, 0)
    return i, n, list(map(up, top)), rejected, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss


@lru_cache(None)
def small_bounds(m):
    # Multilinear majorant on .75..1.27 times the reference length r.
    # Only actual real charts. The powers of log are maximized termwise.
    r = R(".084")

    def conv(a, b):
        return [sum(comb(i, j) * a[j] * b[i - j] for j in range(i + 1)) for i in range(8)]

    W = [Z] * 8
    for (a, b, p, q, c, d, k), value in m.W.data:
        n, h = a + b * g.nu, c + d * g.nu
        v = conv(*[[abs(deep.fall((n + j * h) / 2, i)) for i in range(8)] for j in (-1, 1)])
        l = -r.log()
        delta = n - R("1.64")
        ell = l.max(p / delta - 1)
        extra = (-ell * delta).exp() * (ell + 1) ** p
        for _ in range(p):
            v = conv(v, [O] + [R(fac(i - 1)) for i in range(1, 8)])
        for _ in range(q):
            v = conv(v, [R("1.6")] + [R(fac(i - 1)) for i in range(1, 8)])
        W = add(
            W, [x * extra * abs(value) * R("1.27") ** n / R(".75") ** j for j, x in enumerate(v)]
        )
    gamma = size([m.ax, m.ay])
    e = r ** R(".64")
    assert W[0] * gamma * e < R(".04") and W[1] * gamma * e < R(".1")
    assert abs(m.ic) < R("1.02")
    p = P([Z, R("1.02")])
    out = [W[0]]
    for j in range(1, 8):
        d = sum(W[k] * (p**k)[j] / fac(k) for k in range(1, j + 1)) / (1 - W[1] * gamma * e)
        out.append(d * fac(j))
        p[j] += gamma * e * d
    return [mag(x * m.ic) for x in out]


@lru_cache(512)
def near_poly(f, i, a, b):
    g.corners[f][i]
    try:
        return spatial_coeff(f, (i, 0), R(a), R(b), 6)
    finally:
        g.deg(5)


def near_jet(f, i, u, v, z, scale):
    m = g.corners[f][i]
    d = 2.0 ** round(math.log2(float(z.mid()) / 12))
    a, b = round(float(u.mid()) / d) * d, round(float(v.mid()) / d) * d
    dist = g.norm([R(a) - m.u, R(b) - m.v])
    dx, dy = u - a, v - b
    radius = size([dx, dy])
    check(dist < R(".084") and radius < R(".17") * dist, "local radius")
    co = near_poly(f, i, a, b)
    assert m.xu * (R(a) - m.u) + m.xv * (R(b) - m.v) > R(".24") * dist
    xs = [O]
    for _ in range(6):
        xs.append(xs[-1] * dx)
    top = small_bounds(m)[7] * dist ** R("-5.36")
    row = []
    for power in range(1, 4):
        values = []
        rem = top * radius ** (7 - power) / fac(7 - power)
        for l in range(power + 1):
            v0 = Z
            for k in range(6, power - 1, -1):
                w = Z
                for h in range(k - power, -1, -1):
                    w = (
                        w * dy
                        + co[k][l + h]
                        * comb(l + h, l)
                        * comb(k - l - h, power - l)
                        * xs[k - power - h]
                    )
                v0 += w
            values.append((v0 * fac(l) * fac(power - l) + sym(rem)) * scale ** (power - 1))
        row.append(values)
    return row


def third(a, v):
    if a == "12" and v < 0:
        f = third(a, -v)
        return [-f[0], f[1]]
    near = int(v.mid() > 0)
    p, q = fraction(v)
    r = LENGTH[a] * p * q
    d = q - p
    h = p * q
    row = positive_edge(a, v, near, True)
    C, C1, C2 = [mul(r, w) for w in row[8:11]]
    C3 = mul(r, row[-1])
    return [
        ((d * d - 8 * h) * d * x + (7 * d * d - 8 * h) * y + 6 * d * z + w)
        for x, y, z, w in zip(C, C1, C2, C3)
    ]


@lru_cache(10000)
def derivative_bin(a, i, n):
    if a == "12" and i < 0:
        x, y = derivative_bin(a, -1 - i, n)
        return [-x, y]
    return third(a, R(i).union(R(i + 1)) / n)


@lru_cache(48000)
def merged_bins(a, i, k, n):
    if k == 0:
        return derivative_bin(a, i, n)
    return hull(merged_bins(a, 2 * i, k - 1, n), merged_bins(a, 2 * i + 1, k - 1, n))


def third_range(a, v, n):
    # Union in the logit variable. All cells touching any chart or knot
    # bracket carry all the formulas in that bracket.
    l = int((v.lower() * n).floor().unique_fmpz())
    h = int((v.upper() * n).floor().unique_fmpz())
    if n < 256:
        ret = derivative_bin(a, l, n)
        for j in range(l + 1, h + 1):
            ret = hull(ret, derivative_bin(a, j, n))
        return ret
    ret = None
    while l <= h:
        k = (h - l + 1).bit_length() - 1
        if l:
            k = min(k, (l & -l).bit_length() - 1)
        b = merged_bins(a, l >> k, k, n)
        ret = b if ret is None else hull(ret, b)
        l += 1 << k
    return ret


@lru_cache(20)
def moments(n):
    # Integrate three Taylor remainders in the displacement t*y/4, then
    # swap integration order. B_j = E[(t/4)^j A'''(u+t*y/4)].
    x = P([0, 1])
    k = (1 - x * x) ** 4
    k = k * (O / (2 * k.integral()(O)))
    assert (2 * k.integral()(O)).contains(1)
    rows = []
    for r, s in ((3, 0), (2, 0), (2, 1), (1, 0), (1, 1), (1, 2), (0, 0), (0, 1), (0, 2), (0, 3)):
        if r:
            w = P([])
            for j in range(r):
                I = (k * x ** (s + r - 1 - j)).integral()
                w += (I(O) - I) * x**j * ((-1) ** j * comb(r - 1, j))
            w = w * (O / (4 ** (r + s) * fac(r - 1)))
        else:
            w = k * x**s * (O / 4**s)
            # y times third derivative equals the integrated-by-parts
            # expression on A''. Endpoint terms telescope at every join.
            assert w(O).contains(0) and w(-O).contains(0)
        W = w.integral()
        vals = [W(R(i + 1) / n) - W(R(i) / n) for i in range(n)]
        assert all(x > 0 for x in vals)
        rows.append(vals[::-1] if (s + r) % 2 == 0 else [-x for x in vals[::-1]])
        rows[-1] += vals
    return M(rows)


def convolution(a, u, y, n, grid):
    x = [third_range(a, u + y * (R(i).union(R(i + 1)) / (4 * n)), grid) for i in range(-n, n)]
    return (moments(n) * M(x)).tolist()


def compose_smooth(D, y, t, d, h, z, mom):
    # f=R0/R(a) M_y A, differentiated in (a,v) units R0.
    # y derivatives are those of Im(logit). Their first derivative is 1/z.
    j = 1 / z
    b = g.C(d, -2 * h * t)
    c = -b * j * j
    w = (2 * b * b + 2 * h * z) * j * j * j
    U = [j.imag, j.real]
    V = [c.imag, c.real, -c.imag]
    W = [w.imag, w.real, -w.imag, -w.real]
    out = []
    for i, (x, x1, x2) in enumerate(zip(*D)):
        f = (d * d - 2 * h) * x + 3 * d * x1 + x2
        m, mu, my, muu, muy, myy, uuu, uuy, uyy, yyy = [w[i] for w in mom]
        e0 = f / 352 + y * m
        e1 = y * mu
        e2 = f / 176 + y * my
        duu = y * muu
        duy = y * muy
        dyy = f / 176 + y * myy
        # m20=E[(t/4)^2] = 1/176.
        f0 = x + sq(y) * e0
        fs = e1 - d * y * e0
        p1 = fs + e2 * U[0]
        a1 = x1 + y * p1
        v1 = y * e2 * U[1]
        gyy = dyy
        gay = duy - d * y * e2
        gaa = x2 + duu - 3 * d * y * e1 + 2 * (h + d * d) * y * y * e0
        G2 = [(gaa if k == 0 else Z) + (2 - k) * gay * U[k] if k < 2 else Z for k in range(3)]
        G2 = [q + gyy * U[k // 2] * U[(k + 1) // 2] + y * e2 * V[k] for k, q in enumerate(G2)]
        # Full third derivatives. All terms extend through zero depth.
        gaay = uuy - 3 * d * duy + 2 * (h + d * d) * y * e2
        gayy = uyy - d * dyy
        gaaa = (
            uuu
            - d * (d * d - 8 * h) * x
            - (7 * d * d - 8 * h) * x1
            - 6 * d * (x2 + duu)
            + (11 * d * d + 8 * h) * y * e1
            - (6 * d * d * d + 12 * d * h) * y * y * e0
        )
        G3 = []
        for k in range(4):
            l = 3 - k
            q = gaaa if k == 0 else Z
            if k < 2:
                q += comb(l, 2) * gaay * U[k]
            if k < 3:
                q += l * (gayy * U[k // 2] * U[(k + 1) // 2] + gay * V[k])
            q += yyy * ipow(U[0], l) * ipow(U[1], k) + y * e2 * W[k]
            if k < 3:
                q += l * gyy * V[k] * U[0]
            if k:
                q += k * gyy * V[k - 1] * U[1]
            G3.append(q)
        out.append([f0, a1, v1, *G2, *G3, e0, e2])
    return tr(out)


def strip_planar(a, u, y, d, h, r, t, z, row, mom):
    Y, T, T1, T2, N, N1, N2, N3, D, D1, D2, p, H = row
    f, fa, fv, faa, fav, fvv, faaa, faav, favv, fvvv, e0, e2 = compose_smooth(
        list(map(lambda v: mul(r, v), [D, D1, D2])), y, t, d, h, z, mom
    )
    t2 = t * t / 2
    F = add(N, mul(t / 2, f))
    A = [add(T, mul(t, add(N1, mul(t / 2, fa)))), add(N, mul(t, add(f, mul(t / 2, fv))))]
    B = [
        add(T1, mul(t, add(N2, mul(t / 2, faa)))),
        add(N1, mul(t, add(fa, mul(t / 2, fav)))),
        add(f, add(mul(2 * t, fv), mul(t2, fvv))),
    ]
    L = [
        add(T2, add(mul(t, N3), mul(t2, faaa))),
        add(N2, add(mul(t, faa), mul(t2, faav))),
        add(fa, add(mul(2 * t, fav), mul(t2, favv))),
        add(mul(3, fv), add(mul(3 * t, fvv), mul(t2, fvvv))),
    ]
    return F, A, B, L


def euler_metric(A, B, L, p, H, Q):
    X, Y, D = lift3(A, B, L, p, H, Q)

    def quotient(x, y, w):
        return g.C(w - x, -2 * y), x + w

    num, den = quotient(dot(X[0], X[0]), dot(X[0], X[1]), dot(X[1], X[1]))
    check(den > 1)
    e = num / den
    q = []
    z = []
    for i in range(2):
        N, S = quotient(
            2 * dot(Y[i], X[0]), dot(Y[i], X[1]) + dot(Y[i + 1], X[0]), 2 * dot(Y[i + 1], X[1])
        )
        q.append((N - e * S) / den)
        z.append(S)
    de = []
    for i, j in ((0, 0), (0, 1), (1, 1)):

        def entry(a, b):
            return dot(D[a + i + j], X[b]) + dot(Y[a + i], Y[b + j])

        N, S = quotient(2 * entry(0, 0), entry(0, 1) + entry(1, 0), 2 * entry(1, 1))
        de.append((N - S * e - q[i] * z[j] - q[j] * z[i]) / den)
    return den, z, e, q, de


def metric_strip(site, t, y, z, c, h, acc):
    A, B, L, p, H, Q = site
    den, ds, e, q, de = euler_metric(*site)

    # At t=0 e=de=0. Use quotient Taylor remainders on the closed depth
    # interval. The unsmoothed foot a stays fixed in this Taylor formula.
    # Accumulate Taylor integrals against exact positive kernels on
    # the depth partition, using t_i/t_final, with T constant at the foot.
    def intersect(a, b):
        return g.C(a.real.intersection(b.real), a.imag.intersection(b.imag))

    def ratio_val(y, h):
        Y = y.upper().max(Z)
        X = y.lower().max(Z)

        def tan(v):
            return v.tan() / v if v > 0 else O

        return tan(X).union(tan(Y)) * 2 / (1 + (1 + 4 * h * sq(y.tan())).sqrt())

    ratio = ratio_val(y, h)
    if acc is None:
        q0 = de[1:]
        f0 = de[2] / 2
        next_q, next_f = q0, f0
    else:
        # Normalized averages at the lower endpoint, and endpoint
        # ratios. Avoid dependency in 1-t_lower/t.
        low, q1, f1, high = acc
        e0 = low.tan()

        def lam(v):
            t0 = 2 * e0 / (1 + (1 + 4 * h * e0 * e0).sqrt())
            T = 2 * v.tan() / (1 + (1 + 4 * h * sq(v.tan())).sqrt())
            return t0 / T

        def evaluate(l):
            # q(t)/t = l q(t0)/t0 + (1-l) d^2 e
            a = [v + (w - v) * (1 - l) for v, w in zip(q1, de[1:])]
            b = f1 + (q1[1] - 2 * f1) * (1 - l) + (f1 - q1[1] + de[2] / 2) * sq(1 - l)
            return a, b

        a0 = lam(high)
        next_q = [v * a0 + w * (1 - a0) for v, w in zip(q1, de[1:])]
        next_f = f1 * a0 * a0 + q1[1] * (1 - a0) * a0 + de[2] * sq(1 - a0) / 2
        q0, f0 = evaluate(lam(y.upper()).union(O))
        if not t.contains(0):
            q0 = [intersect(v, w / t) for v, w in zip(q0, q)]
            f0 = intersect(f0, e / (t * t))
    e = intersect(e, f0 * t * t)
    q = [intersect(v, w * t) for v, w in zip(q, q0)]

    def inner(v, w):
        return v.real * w.real + v.imag * w.imag

    def apply(a, v):
        return v + a * v.conjugate()

    B0 = 1 - inner(e, e)
    check(B0 > R(".9"))

    def correction(q):
        return g.C(*[inner(e, v) / B0 for v in q])

    rho = correction(q)
    b0 = q0[0] - g.C(0, 1) * q0[1] + apply(e, correction(q0))
    b = t * b0
    db = []
    for k in range(2):
        v = g.C(*[(inner(e, de[k + i]) + inner(q[i], q[k])) / B0 for i in range(2)])
        v += 2 * inner(e, q[k]) / B0 * rho
        db.append(de[k] - g.C(0, 1) * de[k + 1] + q[k] * rho.conjugate() + apply(e, v))
    w = den * B0 / 2
    phi = [ds[i] / den - 2 * inner(e, q[i]) / B0 for i in range(2)]
    V, dV = curvature(p, H, Q, A)
    rot = z.conjugate() / z
    F = e * rot
    dF = []
    dB = []
    dW = []
    dpot = []
    for i, j in enumerate((g.C(1), g.C(0, 1))):
        v = j * z
        x, y0 = v.real, v.imag
        c1 = j * c
        df = (q0[0] * x + q0[1] * y0 - g.C(0, 2) * c1.imag * f0 * t) * rot
        dF.append(df)
        dB.append(
            z.conjugate() * (db[0] * x + db[1] * y0 + c1.conjugate() * b)
            + 4 * h * v * F
            - 2 * c * t * df
        )
        dW.append(2 * c1.real + phi[0] * x + phi[1] * y0)
        dpot.append(dW[-1] * V + x * dV[0] + y0 * dV[1])
    V0 = w * inner(z, z)
    met = [
        R(2).sqrt() * mag(abs(f0)) * ratio * ratio,
        R(2).sqrt() * size([abs(x) for x in dF]) * ratio,
        abs(z.conjugate() * b0 - 2 * c * t * f0 * rot) * ratio,
        size([abs(x) for x in dB]),
        V0 * V,
        V0 * size(dpot),
    ]
    return met, w, dW, (next_q, next_f, de)


def strip_cost(A, B, D, m, lam, c, h, z, k, w, dW):
    I, H, K = invblocks(A, B, D)
    u = sigma(I)
    l = abs(c)
    base = abs(det(*A)).sqrt() * lam ** R("-1.5")
    x = [base * k ** (i - R("2.5")) for i in range(4)]
    H2 = m * norm2([mul(R(comb(2, j)).sqrt(), v) for j, v in enumerate(H)])
    H3 = m * m * norm2([mul(R(comb(3, j)).sqrt(), v) for j, v in enumerate(K)])
    q = R(2).sqrt() * l
    u2 = q * u * u + H2
    u3 = 4 * abs(c * c + h * z) * u**3 + 3 * q * H2 * u + H3
    blocks = [x[0], x[1] * u, x[2] * u2, x[2] * u * u, x[3] * u3, x[3] * 3 * u2 * u, x[3] * u**3]
    force = [base * (1 / k + k * (u * size(dW)) ** 2).sqrt() / w, base * k.sqrt() * u / w]
    return blocks, force


def strip_site(a, u, y, near, row, n, grid, acc=None):
    p, q = fraction(u)
    h = p * q
    d = q - p
    r = LENGTH[a] * h

    # t=v/R solves t/(1-h*t^2)=tan y. Use monotonic endpoint evaluation.
    def rat(y, h):
        s = y.tan()
        return 2 * s / (1 + (1 + 4 * h * s * s).sqrt())

    t = rat(y.lower().max(Z), h.upper()).union(rat(y.upper(), h.lower()))
    z = g.C(1 + h * t * t, d * t)
    c = g.C(d, -2 * h * t)
    m = abs(z)
    lam = sq(p * (1 + sq(q * t)).sqrt() + q * (1 + sq(p * t)).sqrt())
    mom = convolution(a, u, y, n, grid)
    F, A, B, D = strip_planar(a, u, y, d, h, r, t, z, row, mom)
    # Test projected clearance against the entire closure, using the
    # distance from the near tip without adding/subtracting that tip.
    e = VERT[a][near]
    op = VERT[a][1 - near]
    T, N = TIP[a, near]
    o = q if near == 0 else p
    v = add(add(T, row[0]), mul(o * t, F))
    point = add(e, mul(r / o, v))
    enddist = g.norm(v) / o
    other = R(".14")
    f = int(g.axis(a))
    for U in UV[f]:
        if size(sub(U, e)) < R("1e-50"):
            continue
        diff = sub(point, U)
        other = other.min((diff[0] * diff[0] + diff[1] * diff[1]).sqrt())
    k = enddist.min(other / r) / m
    check(k > R(".5"))
    det0 = det(*A) * g.side(a) * lam * lam
    chord = dot(g.unit(g.chord(a)), add(mul(z.real, A[0]), mul(z.imag, A[1]))) * lam / m

    # Pull back through the limiting sector projection before taking angles.
    def angle(T, N, v):
        s = det(T, N)
        z = det(v, N) / s
        check(z > 0)
        return (det(T, v) / (s * z)).atan()

    ang = [angle(T, N, v), angle(*TIP[a, 1 - near], sub(point, op))]
    check(chord > 0 and det0 > 0 and max(map(mag, ang)) < AL / 2, "orientation")
    push = size(F) * mag(t * r)
    p0, H, Q = surface(f, *point, r)
    met, w, dw, nxt = metric_strip((A, B, D, p0, H, Q), t, y, z, c, h, acc)
    vals = validate([met], ["strip_metric"])
    costs = strip_cost(A, B, D, m, lam, c, h, z, k, w, dw)
    return vals + validate(costs, ["strip_X", "strip_force"]) + [
        mag(1 / chord),
        mag(1 / det0),
        max(map(mag, ang)),
        push,
    ], nxt


@lru_cache(None)
def conversion(n):
    # Row polynomials in L=d/dlog r, T=d/darg. Solve the two polar
    # derivative identities in the local (radial,tangential) displacement.
    D = {(0, 0): {(0, 0): 1}}

    def acc(z, w, scale, u=0, v=0):
        for (i, j), b in w.items():
            z[i + u, j + v] = z.get((i + u, j + v), Z) + b * scale

    for k in range(n):
        for j in range(k + 1):
            i = k - j
            row = {}
            acc(row, D[i, j], O / (i + 1), 1, 0)
            acc(row, D[i, j], -R(k) / (i + 1))
            D[i + 1, j] = row
        row = {}
        acc(row, D[0, k], O / (k + 1), 0, 1)
        if k:
            acc(row, D[1, k - 1], O / (k + 1))
        D[0, k + 1] = row
    return M(
        [
            [
                row.get((l - j, j), 0) * fac(l - j) * fac(j)
                for l in range(n + 1)
                for j in range(l + 1)
            ]
            for row in D.values()
        ]
    )


def replace_linear(A, x, y, n):
    def powers(t):
        f = P(t)
        return [f**i for i in range(n + 1)]

    u, v = powers(x), powers(y)
    return [
        [q[j] for j in range(k + 1)]
        for k, row in enumerate(A)
        for q in [sum((a * u[k - j] * v[j] for j, a in enumerate(row)), P([]))]
    ]


def implicit(m, u, v, sg, n):
    du, dv = u - m.u, v * sg - m.v
    w = scalar_chart(m, du, dv)
    center_w = w
    x, y = m.xu * du + m.xv * dv - m.ax * w, m.yu * du + m.yv * dv - m.ay * w
    d = polar_jet(m.W, x, y, n)
    b = [d[k - j][j] for k in range(n + 1) for j in range(k + 1)]
    co = (conversion(n) * M(len(b), 1, b)).entries()

    def tilt(a, b):
        return [(x * a + y * b) / (x * x + y * y), (x * b - y * a) / (x * x + y * y)]

    tx, ty = tilt(m.xu, m.yu), tilt(m.xv * sg, m.yv * sg)
    slope = tilt(m.ax, m.ay)
    den = 1 + dot(co[1:3], slope)
    check(abs(den) > R(".4"))
    w1, w2 = dot(co[1:3], tx) / den, dot(co[1:3], ty) / den
    tx, ty = sub(tx, mul(w1, slope)), sub(ty, mul(w2, slope))
    h = [[Z], [Z, Z]] + [
        mul(1 / den, co[k * (k + 1) // 2 : (k + 1) * (k + 2) // 2]) for k in range(2, n + 1)
    ]
    out = [r[:] for r in h]
    stride = 2 * n + 1
    p = P([t for r in h[2:] for t in r + [Z] * (stride - len(r))])
    power = p
    for k in range(2, n):
        power = (power * p).truncate((n - k) * stride)
        # 1/k! (-slope dot grad)^(k-1) H^k
        for l in range(k + 1, n + 1):
            w = [power[(l - k - 1) * stride + j] for j in range(l + k)]
            for r in range(k - 1):
                w = [
                    ((len(w) - 1 - j) * slope[0] * w[j] + (j + 1) * slope[1] * w[j + 1]) / (-2 - r)
                    for j in range(len(w) - 1)
                ]
            out[l] = add(out[l], w)
    out = replace_linear(out, *tr([tx, ty]), n)
    out = [mul(m.ic, w) for w in out]
    out[0] = [m.h + m.gu * du + m.gv * dv + m.ic * center_w]
    out[1] = [m.gu + m.ic * w1, m.gv * sg + m.ic * w2]
    return out


def spatial_coeff(f, reg, u, v, n):
    i, k = reg
    if k == 0:
        return implicit(g.corners[f][i], u, v, 1, n)
    s = g.spec[f]
    a, b = R(s["u_rad"]), R(s["v_rad"])
    r = rect_jet(g.rect[f][0], (u - R(s["u_mid"])) / a, v / b, n)
    out = [[r[j - l][l] / (a ** (j - l) * b**l) for l in range(j + 1)] for j in range(n + 1)]
    for j, sg in [(0, 1), (1, 1), (1, -1), (2, 1), (2, -1)]:
        if j == i and sg == 1:
            continue
        row = implicit(g.corners[f][j], u, v, sg, n)
        out = [(add if sg > 0 or f == 0 else sub)(x, y) for x, y in zip(out, row)]
    return out


def strip_job(job):
    a, lo, hi, steps, count, grid, n = job
    if a == "a" and -8 <= hi < -1:
        return tight_columns(job)
    top = [Z] * 19
    boxes = 0
    retry = 0
    hist = {}

    def column(l, b, depth):
        nonlocal top, boxes, retry
        u = l.union(b)
        near = int(u.mid() > 0)
        if a in ("24", "12") and abs(u) < 7:
            n0 = max(1, math.ceil(float(mag(b - l)) * 300))
            row = None
            for i in range(n0):
                subu = l + (b - l) * R(i).union(R(i + 1)) / n0
                v = evaluate_edge(a, subu, near)
                row = v if row is None else hull(row, v)
        else:
            row = evaluate_edge(a, u, near)
        level = min(depth, 4)
        N = count * 2 ** max(0, level - 1)
        kgrid = grid * 2 ** max(0, level - 1)
        kn = n * 2 ** max(0, level - 1)

        def advance(c, d, acc, extra):
            nonlocal retry
            L = R(".9") * c / N
            H = R(".9") * d / N
            info = None if acc is None else (L, *acc, H)
            try:
                vals, (q, f, de) = strip_site(a, u, L.union(H), near, row, kn, kgrid, info)
                return vals, (q, f), 1
            except (Split, ValueError, ZeroDivisionError) as e:
                name = str(e.args[0]) if e.args else "domain"
                hist[name] = hist.get(name, 0) + 1
                retry += 1
                if extra >= 1 or name in ("local radius", "tile span") and extra > 0:
                    raise
                mid = (c + d) / 2
                vals, v0, n0 = advance(c, mid, acc, extra + 1)
                vals1, v1, n1 = advance(mid, d, v0, extra + 1)
                return limits([vals, vals1]), v1, n0 + n1

        acc = None
        vals = []
        size0 = 0
        try:
            for i in range(N):
                out, acc, n1 = advance(R(i), R(i + 1), acc, 0)
                vals.append(out)
                size0 += n1
        except (Split, ValueError, ZeroDivisionError) as e:
            if depth >= 7:
                raise RuntimeError(str((a, l, b, i, N, e))) from e
            mid = (l + b) / 2
            column(l, mid, depth + 1)
            column(mid, b, depth + 1)
        else:
            top = limits([top, *vals])
            boxes += size0

    for j in range(steps):
        column(R(lo) + (R(hi) - R(lo)) * j / steps, R(lo) + (R(hi) - R(lo)) * (j + 1) / steps, 0)
    return a, boxes, list(map(up, top)), hist, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss


def tight_columns(job):
    # Refine only the unmet depth suffix. The two Taylor integrals at
    # the left endpoint of the suffix hold for both logit children.
    a, lo, hi, _, _, _, _ = job
    count = 36
    top = [Z] * 19
    boxes = 0
    hist = {}

    def column(l, b, depth, start, acc):
        nonlocal boxes, top
        u = l.union(b)
        n0 = max(1, math.ceil(float(mag(b - l)) * 1200))
        row = None
        for i in range(n0):
            subu = l + (b - l) * R(i).union(R(i + 1)) / n0
            v = evaluate_edge(a, subu, 0)
            row = v if row is None else hull(row, v)
        n = 8 if depth == 0 else 16
        grid = 2048 if depth <= 2 else 4096

        def advance(c, d, acc, level):
            nonlocal boxes, top
            L, H = R(".9") * c / count, R(".9") * d / count
            info = None if acc is None else (L, *acc, H)
            try:
                vals, (q, f, _) = strip_site(a, u, L.union(H), 0, row, n, grid, info)
                boxes += 1
                top = limits([top, vals])
                return q, f
            except (Split, ValueError, ZeroDivisionError) as e:
                reason = str(e.args[0]) if e.args else "domain"
                hist[reason] = hist.get(reason, 0) + 1
                if level >= min(6, depth + 2):
                    raise
                mid = (c + d) / 2
                return advance(mid, d, advance(c, mid, acc, level + 1), level + 1)

        for i in range(start, count):
            try:
                # On a failed partial step, the first subinterval may
                # have passed. Count only the accepted disjoint partition.
                saved = boxes
                acc = advance(R(i), R(i + 1), acc, 0)
            except (Split, ValueError, ZeroDivisionError) as e:
                boxes = saved
                if depth >= 7:
                    raise RuntimeError(str((l, b, i, e))) from e
                m = (l + b) / 2
                column(l, m, depth + 1, i, acc)
                column(m, b, depth + 1, i, acc)
                break

    num = 24 if hi >= -3.5 else 20
    for i in range(num):
        column(
            R(lo) + (R(hi) - R(lo)) * i / num, R(lo) + (R(hi) - R(lo)) * (i + 1) / num, 0, 0, None
        )
    return a, boxes, list(map(up, top)), hist, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss


def strip_jobs():
    for a in ("12", "24", "a", "b", "2"):
        for s in [1] if a == "12" else [1, -1]:
            for i in range(12):
                steps, count = 16, 32
                if i >= 7:
                    steps, count = 20, 36
                if a == "a" and s < 0 and i < 5:
                    steps, count = 36, 52
                yield (
                    a,
                    s * i / 4,
                    s * (i + 1) / 4,
                    steps,
                    count,
                    (768 if a == "24" else (256 if a == "12" else 128)),
                    6,
                )
            for i in range(6, 16):
                yield (
                    a,
                    s * i / 2,
                    s * (i + 1) / 2,
                    16,
                    22,
                    (512 if a == "24" else (256 if a == "12" else 64)),
                    5,
                )
            for i in range(8, 21):
                yield a, s * i, s * (i + 1), 12, 16, 32, 3


def cap_jobs():
    for i in range(6):
        for j in range(-18, -4):
            yield i, j, j + 1
        for j in range(4):
            yield i, -4 + j / 8, -4 + (j + 1) / 8 if j < 3 else 0


def attempt_job(job):
    import traceback

    try:
        return (strip_job if len(job) > 3 else cap_job)(job)
    except Exception:
        return dict(error=traceback.format_exc()[-1400:], job=job)


def run_jobs(pool, jobs):
    results = {}
    for j, (job, q) in enumerate(zip(jobs, pool.imap(attempt_job, jobs))):
        if isinstance(q, dict):
            print(q, flush=True)
        results[job] = q
        if j % 20 == 0:
            print("charts", j, len(jobs), round(time.perf_counter() - start, 1), flush=True)
    return results


def ends(a, near):
    # R at the foot is frozen. s <= .60 exp(-21+.225) everywhere
    # used by the kernel. Use P9-B's real, scaled edge estimates through
    # four, and the differentiated kernel for the last derivative.
    bound = R(".60") * R("-20.775").exp()
    e = bound ** R(".64")
    assert e < R("1.4e-6") and 3 * bound < deep.capR
    T, N = TIP[a, near]
    sg = 1 - 2 * near
    tip = VERT[a][near]
    f = int(g.axis(a))
    (corner,) = [m for m in g.corners[f] if size([m.u - tip[0], m.v - abs(tip[1])]) < R("1e-45")]
    p0 = [corner.gu, -corner.gv if a == "12" and near == 0 else corner.gv]
    d = sg * (O - 2 * Z.union(R(-21).exp()))
    h = Z.union(R(-21).exp())
    assert R(".225").exp() < R("1.26")

    def E(k):
        return [sym(k * e)] * 2

    # |A| <= 2e, |A'| <= 4e, |A''| <= 10e.
    # 4 ||(K(t)(t/4)^j)'||_1. j=0 uses 8 K(0).
    K0 = R(315) / 256
    costs = [8 * K0] + [(8 * K0 + 4 * j) / 4**j for j in (1, 2, 3)]
    acc = None
    out = []
    n = 48
    for i in range(n):
        L = R(".9") * i / n
        H = R(".9") * (i + 1) / n
        y = L.union(H)
        t = (L.tan() * (1 - 2 * h)).lower().union(H.tan())
        z = g.C(1 + h * t * t, d * t)
        c = g.C(d, -2 * h * t)
        m = abs(z)
        lam = O.union(1 + R("1e-8"))
        # Scale-free enclosure of f=M/R and its partials (the
        # differentiations of 1/R are in frozen-R units).
        # Reuse the chain rule with the first three Taylor residuals
        # bounded directly via A''. For j=3 the code below uses y f'''.
        cv = 1 / z
        cv2 = -c * cv * cv
        cv3 = (2 * c * c + 2 * h * z) * cv * cv * cv
        U = [mag(cv.imag), mag(cv.real)]
        V = [mag(cv2.imag), mag(cv2.real), mag(cv2.imag)]
        W = [mag(cv3.imag), mag(cv3.real), mag(cv3.imag), mag(cv3.real)]
        # Bounds for |(R0/R)M| and mixed partials before composition
        # with the depth function. Probability moments, |t_kernel|<=1.
        R(2)
        fa = R(6)
        fy = O
        faa = R("26.001")
        fay = R("3.5")
        fyy = R(".625")
        y3 = [10 * w for w in costs]
        y3 = add(y3, mul(H, [R("116.01"), R("9.501"), R(".625"), Z]))
        F1 = [fa + fy * U[0], fy * U[1]]
        F2 = []
        for k in range(3):
            F2.append(
                (faa if k == 0 else Z)
                + ((2 - k) * fay * U[k] if k < 2 else Z)
                + fyy * U[k // 2] * U[(k + 1) // 2]
                + fy * V[k]
            )
        F3 = []
        for k in range(4):
            l = 3 - k
            x = y3[0] if k == 0 else Z
            if k < 2:
                x += comb(l, 2) * y3[1] * U[k]
            if k < 3:
                x += l * (y3[2] * U[k // 2] * U[(k + 1) // 2] + H * fay * V[k])
            x += y3[3] * ipow(U[0], l) * ipow(U[1], k) + H * fy * W[k]
            if l:
                x += l * H * fyy * V[k] * U[0]
            if k:
                x += k * H * fyy * V[k - 1] * U[1]
            F3.append(x)
        t0 = mag(t)
        t2 = t0 * t0 / 2
        a3 = t0 * R("1.401") / 2
        assert H.tan() < R("1.401") * H
        A = [add(mul(sg, T), E(1 + 2 * t0 + t2 * F1[0])), add(N, E(2 + 2 * t0 + t2 * F1[1]))]
        B = [
            E(1 + 2 * t0 + t2 * F2[0]),
            E(2 + t0 * F1[0] + t2 * F2[1]),
            E(2 + 2 * t0 * F1[1] + t2 * F2[2]),
        ]
        D = [
            E(1 + 2 * t0 + a3 * F3[0]),
            E(2 + t0 * F2[0] + a3 * F3[1]),
            E(F1[0] + 2 * t0 * F2[1] + a3 * F3[2]),
            E(3 * F1[1] + 3 * t0 * F2[2] + a3 * F3[3]),
        ]
        # Distance to the near tip in units R. Before the projection,
        # orthogonality removes the dependency in |T+tN|.
        fac0 = R(".985").union(O)
        k = fac0 * (1 + sq(t)).sqrt() / m + sym(12 * e)
        push = t0 * bound * (1 + 5 * e)
        assert k > R(".94") and (k * m * bound) < R("1e-7")
        # Other endpoint angles are the limiting chord angle plus a
        # displacement < 1e-7. The near angular error is <= 12e.
        ang = R(".9") + 12 * e
        op = VERT[a][1 - near]
        t1, n1 = TIP[a, 1 - near]
        v = sub(tip, op)
        assert det(v, n1) / det(t1, n1) > R(".39") and abs(det(t1, v) / det(v, n1)) < R(".2")
        chord = dot(g.unit(g.chord(a)), add(mul(z.real, A[0]), mul(z.imag, A[1]))) * lam / m
        jac = det(*A) * g.side(a) * lam * lam
        assert chord > 0 and jac > 0 and ang < AL / 2
        site = (A, B, D, add(p0, E(2)), [sym(2 * e)] * 3, [sym(2 * e)] * 4)
        met, w, dw, nxt = metric_strip(site, t, y, z, c, h, None if i == 0 else (L, *acc, H))
        acc = nxt[:2]
        blocks, force = strip_cost(A, B, D, m, lam, c, h, z, k, w, dw)
        out.append(
            validate([met, blocks, force], ["strip_metric", "strip_X", "strip_force"])
            + [mag(1 / chord), mag(1 / jac), ang, push]
        )
    return [a, n, list(map(up, limits(out))), {}, 0]


PROVED = "[PROVED]"


def without_time(row):
    return {k: v for k, v in row.items() if k != "seconds"}


def clearance(strips):
    out = {}
    for f, labels in enumerate([("a", "b", "12", "b", "a"), ("24", "2", "8", "2", "24")]):
        vertices = UV[f]
        sides = list(zip(vertices, vertices[1:] + vertices[:1]))
        widths = []
        pushes = []
        angles = []
        for (l, r), a in zip(sides, labels):
            # Projection to the chord is monotone, either endpoint gives a
            # perpendicular bound. d_perp <= min(s,L-s) sin delta.
            dev = R(archive["geometry"][a]["dev"])
            assert dev < R(".051")
            widths.append(LENGTH[a] * dev / 2)
            if a == "8":
                pushes.append(Z)
                angles.append(Z)
            else:
                u = strips[NAMES[a]]["geometry"]
                pushes.append(R(u["normal_excursion"]))
                angles.append(R(u["angular_extent"]))

        def separation(A, B):
            sep = []
            for x, y in [A, B]:
                v = sub(y, x)
                if size(v) < R(".01"):
                    continue
                w = unit([-v[1], v[0]])
                for n in (w, mul(-1, w)):
                    sep.append(
                        min(dot(n, t).lower() for t in A) - max(dot(n, t).upper() for t in B)
                    )
            for x, y in itertools.product(A, B):
                v = unit(sub(x, y))
                sep.append(min(dot(v, t).lower() for t in A) - max(dot(v, t).upper() for t in B))
            return max(x.lower() for x in sep)

        opposite = []
        gaps = {}
        caps = []
        edges = []
        angular = []
        radius = R(".03") * R("1.161")
        for i in range(5):
            angular.append(AL - angles[i] - angles[i - 1])
            for j in range(5):
                if j != i:
                    caps.append(g.norm(sub(vertices[i], vertices[j])) - 2 * radius)
                if (i - j) % 5 not in (0, 1):
                    edges.append(separation([vertices[i]] * 2, sides[j]) - widths[j] - radius)
                if j <= i or (j - i) % 5 in (1, 4):
                    continue
                sep = separation(sides[i], sides[j]) - widths[i] - widths[j]
                gaps[f"{i}-{j}"] = down(sep - pushes[i] - pushes[j])
                opposite.append(sep - max(pushes[i], pushes[j]))
        assert min(gaps.values()) > 0

        def floor(x):
            z = min(y.lower() for y in x)
            assert z > 0
            return down(z)

        out["F" + str(f + 1)] = dict(
            cyclic_sides=[NAMES[a] for a in labels],
            cap_pair=floor(caps),
            cap_opposite_edge=floor(edges),
            adjacent_gap_radians=floor(angular),
            disjoint_projection_gaps=gaps,
            opposite_feet=floor(opposite),
        )
    return out


def strip_summary(rows):
    v = [max(q) for q in zip(*(a[2] for a in rows))]
    assert len(v) == 19
    assert R(v[17]) < AL / 2
    return dict(
        boxes=sum(q[1] for q in rows),
        strip_metric=v[:6],
        strip_X=v[6:13],
        strip_force=v[13:15],
        geometry=dict(
            chord_derivative_lower=down(1 / R(v[15])),
            signed_J_lower=down(1 / R(v[16])),
            angular_extent=v[17],
            normal_excursion=v[18],
        ),
    )


def summarize(raw, mask):
    assert len(raw) == len(list(strip_jobs())) + len(list(cap_jobs()))
    bad = [x for x in raw.values() if isinstance(x, dict)]
    if bad:
        raise RuntimeError(bad[0])
    d, sp, co, rays = DATA
    deep.setup(d, sp[1], co, rays)
    weld = deep.check_weld()
    germs = deep.caps()
    whole = deep.whole_caps()
    cert = json.loads((HERE / "c1_caps_strips_cert.json").read_text())
    sectors = {}
    for i, name in enumerate(deep.names):
        low = without_time(germs[name])
        full = without_time(whole[name])
        assert low == without_time(cert["caps"][name])
        assert full == without_time(cert["outer"]["first_order"][name])
        assert low["signed_orientation"] == (1 if i < 3 else -1)
        assert R(full["P_inverse_perturbation"]) < 1 and full["abs_det_lower"] > 0
        rows = [raw[j] for j in cap_jobs() if j[0] == i]
        n = sum(q[1] for q in rows)
        v = [max(q) for q in zip(*(a[2] for a in rows))]
        assert len(v) == 7
        sectors[name] = dict(
            status=PROVED,
            deep=low,
            first_order=full,
            outer_boxes=n,
            boxes=low["boxes"] + n,
            orientation=low["signed_orientation"],
            outer_metric=v[:6],
            outer_X=v[6],
            cap_metric=list(map(max, v[:6], low["metric"])),
            cap_X=max(low["X"], v[6]),
            cap_d_over_r=full["d_over_r"],
            cap_force=full["force"],
            cap_deep_metric=low["metric"],
            cap_deep_X=low["X"],
            cap_deep_force=low["force"],
        )
    strips = {}
    for a, name in NAMES.items():
        if a == "8":
            continue
        regular = [raw[j] for j in strip_jobs() if j[0] == a]
        tip = [ends(a, side) for side in (0, 1)]
        summary = strip_summary(regular + tip)
        strips[name] = dict(
            status=PROVED,
            **summary,
            P6_orientation=g.side(a),
            inward=True,
            finite=strip_summary(regular),
            ends=list(map(lambda q: strip_summary([q]), tip)),
            reflected_logit_half=(a == "12"),
        )
    sep = clearance(strips)
    comparison = {}
    for k, lim in sorted(GUIDES.items()):
        v = [d[k] for d in (sectors if k.startswith("cap") else strips).values()]
        agg = [max(x) for x in zip(*v)] if isinstance(v[0], list) else [max(v)]
        assert len(agg) == len(lim) and all(R(t) < c for t, c in zip(agg, lim))
        comparison[k] = dict(
            assumed=g.guards[k], upper=agg if isinstance(v[0], list) else agg[0], strict=True
        )
    counts = dict(
        regular_profiles={k: len(ix) - 1 for k, ix in GRID.items()},
        knot_brackets={k: len(b["knots"]) for k, b in archive["branches"].items()},
        deep_caps=sum(a["deep"]["boxes"] for a in sectors.values()),
        first_order_caps=sum(a["first_order"]["boxes"] for a in sectors.values()),
        outer_caps=sum(a["outer_boxes"] for a in sectors.values()),
        finite_strips=sum(a["finite"]["boxes"] for a in strips.values()),
        infinite_strips=sum(sum(r["boxes"] for r in a["ends"]) for a in strips.values()),
    )
    assert sum(counts["knot_brackets"].values()) == 112
    return dict(
        status=PROVED,
        bits=g.flint.ctx.prec,
        flint=g.flint.__version__,
        input_sha256=INPUT,
        dependencies_sha256=PIN,
        script_sha256=sha(Path(__file__)),
        counts=counts,
        caps=sectors,
        strips=strips,
        clearance=sep,
        cap_domain="0 < r <= 0.03, deep r <= exp(-18), 0 <= theta <= acos(-1/3)",
        strip_domain="order 2, width 0.90, |u| <= 21 plus both |u| >= 21 tails. |x| >= 21 implies |u| >= 21.",
        orientation="P6-A arm order. Negative F2 cap determinants, positive F1. Strip signs multiply the determinant. Absolute Jacobian in all weights.",
        weld=dict(deep_scaled=weld, regular=mask),
        comparison=comparison,
        budget="p6a_chart_results.json / budget.guards[2/0.9].assumed",
        repricing_required=False,
    )


def main():
    global start
    start = time.perf_counter()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=6, choices=range(1, 19))
    parser.add_argument("--verify", action="store_true")
    opts = parser.parse_args(sys.argv[2:])
    if not opts.verify:
        OUT.write_text(json.dumps(dict(status="[OPEN]", reason="rebuilding")) + "\n")
    init(*json.load(sys.stdin))
    pool = get_context("fork").Pool
    data = {}
    todo = list(edge_jobs())
    with pool(opts.workers) as p:
        for i, (k, j, x) in enumerate(p.imap(edge_panel, todo), 1):
            data[k, j] = x
            if i % 500 == 0:
                print("edges", i, len(todo), round(time.perf_counter() - start, 1), flush=True)
    assert set(todo) == set(data)
    mask = charts_init(data)
    second = time.perf_counter()
    with pool(opts.workers) as p:
        raw = run_jobs(p, [*strip_jobs(), *cap_jobs()])
    result = summarize(raw, mask)
    usage = max(
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        max(x[-1] for x in raw.values()),
    )
    timing = dict(
        status="[MEASURED]",
        workers=opts.workers,
        wall_seconds=round(time.perf_counter() - start, 3),
        edge_seconds=round(second - start, 3),
        peak_process_rss_bytes=usage,
        python=sys.version.split()[0],
    )
    if opts.verify:
        ref = json.loads(OUT.read_text())
        del ref["timing"]
        if ref != result:
            raise RuntimeError(
                "replay mismatch: " + str([k for k in result if ref.get(k) != result[k]])
            )
    else:
        OUT.write_text(
            json.dumps(dict(**result, timing=timing), sort_keys=True, indent=2, allow_nan=False)
            + "\n"
        )
    print(
        result["status"],
        "replay" if opts.verify else "generation",
        timing,
        result["counts"],
        flush=True,
    )


if __name__ == "__main__":
    if sys.argv[1:2] == ["--arb"]:
        main()
    else:
        raise SystemExit(driver())
