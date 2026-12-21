"""C1.3. Validated interior of the P4-C weld. Run from the worktree with -B."""

import argparse
import hashlib
import itertools
import json
import math
import os
import resource
import subprocess
import sys
import time
from pathlib import Path
from multiprocessing import get_context
from functools import lru_cache
from math import comb, factorial as fac

sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("optimized execution is not permitted")
assert __debug__
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import c1_curves_and_traces as edge

ARCHIVE = HERE / "c1_bulk_cert.json"
PINS = {
    "research_v2/verify_p5b_continuum_K.py": "22243a2959cae259e8eb45c5496e3516ba97dd16e476856510eb43f6069d3d0b",
    "research_v2/verify_p6a_charts_and_budget.py": "5d187d2aeff6f7d67f3aa7c39cc57f27f59362a0f19e72072074b9a4a4f39a23",
    "research_v2/p7a_slepian_budget.json": "409a2dc3d8b525541b5d34589361538a3d19b128cfec827afc915686c18e7da4",
    "research_v2/proto_conforming_center.py": "c7f12ee5e6bdde89b96116980412810e4631281d73b669054d62da0875918760",
    "experiments/scripts/d14_p2_p3_inverse_sizing_and_trace_norms.py": "e0fa193492d478d1ef0b42d1cb7262cabc9ab98bd8f0f39578454e8df2225e3a",
    "experiments/scripts/d16_p2_logpolar_ring_prototype.py": "835f45159e3421c7f5f46c9afad2fe7ba217aa6549db139465db8434952cfa20",
    "experiments/scripts/d17_pB3_fwd_bulk_ring_prototype.py": "870420d43f8141ef1a5af6b5c981086064e997455dc8597717b96483ad6ada2d",
    "experiments/scripts/s20a1_a15_locked_jet_surrogate.py": "92cfa60bd858350c41e233fe1af011d3be22328bfa4d5b49e5f080f0666d53fe",
    "experiments/scripts/s20a1_a15_qd_surrogate.py": "5d1ca52b2ddb620997ed753efaddaea67a0c3afb195894186254c0207c3746c7",
    "experiments/scripts/s20v2_a1g_spectrum_check_on_rect48.py": "75d2d8c912699429d3c6af7fd237f1f1b37c4474b93e721ad88025a84adaeafd",
    "experiments/results/S19a_kelvin_weierstrass_cert.json": "3e09c7fa0b331d022ba3ed2b8ec903e5875434cb76140e25c36a2b3b357b4525",
    "experiments/results/S20v2_gate20a2a_surrogate_certificate.json": "681ac5e6bad58eac8e661856a5c62cb0e225b812190798714a24d6882c8044c8",
    "experiments/scripts/s20v2_a1_subthreshold_witness.py": "fff324ecb113203da90cc9ae20dbd908a0fa185351dfafda35ce9524a6d04b5b",
    "experiments/scripts/s20v2_gate20a2a_certify_surrogate.py": "2ab57457a01807732a910901faed0255eb1a0a5b7458d7c84214a028697ac777",
    "research_v2/cert/c1_curves_and_traces.py": "9c200695c939ef9a9bfee1dc48f4cadb89d9369e92cc19262854e60c134a63ff",
    "research_v2/cert/c1_curves_cert.json": "801fb09b99a09224eefe4b2658b4423237345094bc652559a6536bf8b399b626",
    "research_v2/cert/c1_curves_report.md": "a9d36cbd0cae3b5a7714c2752d96d34d83c3de4cad999f1795f7007d7842a210",
    "research_v2/exact_smooth_center.py": "53c911cf0461f54c6faede9f41835a314e9ace999297eafb3a1e6c6327e0020a",
    "research_v2/p3a_sharp_tier1_and_K_budget.md": "67acebaf3e2d8d695555e494405e3c7a113daaa5124cfa0fef742d16949e0a5a",
    "research_v2/p4b_nonlinear_lipschitz_and_guards.md": "b34425bd361a6d5172932645e6b968614d81ea5c45a6399bcf6ccd37c6046ebe",
    "research_v2/p4c_smooth_center_and_continuum_M.md": "9e683d6dad2801dc4229a4c5d467efffcef03a712cf9dda0b64263a692cf5aff",
    "research_v2/p6a_chart_results.json": "8aa9f1a9ce1ab38080f8ecacca0318edf5b510e60fc4e9a1fb70670370f5f575",
    "research_v2/p8b_169bit_cert_blueprint.md": "d8dfb29e348c49020aca7c4b38689ecde4a7410857eddfca16887bf1fac97e8b",
    "research_v2/verify_p7a_slepian_budget.py": "555df7913ffa7f4e2c5d27a25da0a0cebb57bab5a5f128a5abeb20a07404d133",
    "research_v2/verify_p8b_interval_pilot.py": "11ba482e46c2fb0e9782b515ae5c11e88a64c25c0297a53767b98e6c250bc080",
    "structures/certificates/s20v2_a15_rect48_y3reg_ltps.json": "125e3d00f9d538130d64cc82c8c6e0a91c853b086877540d34088dddf31aa2ee",
    "structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json": "939d10af763d04fef49ff9c1b53ee2f033e8602c091069dff6e02dd1dc6375b4",
}


def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def setup(d, sp, co):
    global R, P, M, J, Z, O, pi, nu, V, DP, archive
    edge.init(d, sp, co)
    R, P, M, J = edge.R, edge.P, edge.M, edge.J
    Z, O, pi, nu = edge.Z, edge.O, edge.pi, edge.nu
    V = edge.corners
    DP = edge.pilot.limbs(d["jet_qd4_hex"][5])
    archive = json.loads((HERE / "c1_curves_cert.json").read_text())
    assert archive["source_sha256"] == PINS["research_v2/cert/c1_curves_and_traces.py"]
    assert archive["bits"] == 224 and archive["flint"] == "0.9.0" and archive["status"] == "[PROVED]"


def profile_jobs(k):
    rows = archive["tables"][k]
    nodes = [R(tuple(x[:2])) for x in rows]
    assert nodes[0] == 0 and nodes[-1] == 1
    for i, (a, b) in enumerate(zip(nodes, nodes[1:])):
        assert a < b
        if rows[i][6] == "T":
            assert b == edge.endpoint() or a == 1 - edge.endpoint()
        else:
            yield k, i


def regular(k, i, n=40, joins=None):
    a, b = [R(tuple(x[:2])) for x in archive["tables"][k][i : i + 2]]
    h = b - a
    c = (a + b) / 2
    edge.deg(n)
    if k == "8":
        v = edge.TM(J([V[1][2].v * c, V[1][2].v * h]))
        for reg in edge.choices("8", edge.TM(Z), v):
            y = edge.base("8", edge.TM(Z), v, reg, None, False)[0]
            yield {"8": (v, edge.TM(Z), -y)}
    else:
        # Retain the *values* at exactly the same shifted feet as P9-A.
        original = edge.base
        last = {}

        def keep(name, u, v, reg, ws=None, second=True):
            G = original(name, u, v, reg, ws, False)
            last[name] = G[0]
            return G + [None] * 3

        edge.base = keep
        try:
            for G, _, _, Q, broad, _, _, feet in edge.candidates(k, c, h, n):
                if joins is not None and k == "48":
                    row = [[x.eval(-O / 2) for x in Q], [x.eval(O / 2) for x in Q], broad]
                    joins[:] = edge.hull(joins, row) if joins else row
                if k == "48":
                    out = {}
                    for key in "ab2":
                        u, v, z = edge.proj(key, G)
                        out[key] = (u, v, z - last[key])
                    yield out
                else:
                    u, v, z = edge.proj(k, G)
                    yield {k: (u, v, z)}
        finally:
            edge.base = original


def derbox(q):
    p = P(q.p.coeffs())
    parts = []
    for j in range(5):
        parts.append((p, edge.sym(q.e * 2**j)))
        p = p.derivative() * (O / (j + 1))
    return parts


def jet(parts, z):
    return J([p(z) + e for p, e in parts])


def chain_1d(x, y):
    g = x.derivative()
    values = [y[0]]
    for _ in range(4):
        y = y.derivative() / g
        values.append(y[0])
    return values


mag, sym = edge.mag, edge.sym
norm, dot = edge.norm, edge.dot


@lru_cache(None)
def euler(n):
    # Normalized log-radius / argument to Cartesian at (1,0).
    rows = []
    last = None
    for k in range(n + 1):
        row = []
        for j in range(k + 1):
            if not k:
                r = {(0, 0): O}
            elif j == k:
                r = {(a, b + 1): v * (b + 1) / k for (a, b), v in last[-1].items()}
                if k > 1:
                    for u, v in last[-2].items():
                        r[u] = r.get(u, Z) + v / k
            else:
                r = {(a + 1, b): v * (a + 1) / (k - j) for (a, b), v in last[j].items()}
                for u, v in last[j].items():
                    r[u] = r.get(u, Z) - v * (k - 1) / (k - j)
            row.append(r)
        last = row
        rows.extend(row)
    m = M(len(rows), len(rows))
    for i, row in enumerate(rows):
        for (a, b), v in row.items():
            m[i, (a + b) * (a + b + 1) // 2 + b] = v
    return m


def cart(L, n):
    b = M([[L[k - j, j]] for k in range(n + 1) for j in range(k + 1)])
    a = euler(n) * b
    return [[a[k * (k + 1) // 2 + j, 0] for j in range(k + 1)] for k in range(n + 1)]


def linear(C, a, b, c, d):
    # Homogeneous substitution (x,y) -> (a*x+b*y,c*x+d*y).
    if mag(a) < mag(b):
        return [row[::-1] for row in linear(C, b, a, d, c)]
    z = P([c / a, (a * d - b * c) / a])
    t = P([b / a, 1])
    out = []
    for k, w in enumerate(C):
        q = P(w)(z)
        p = P([q[j] * a ** (k - j) for j in range(k, -1, -1)])(t)
        out.append([p[k - j] for j in range(k + 1)])
    return out


def polar_coeff(W, x, y, n):
    edge.deg(n + 1)
    r = (x * x + y * y).sqrt()
    a, b = r.log(), (y / x).atan()
    X, Y = J([a, 1]), J([b, 1])
    ang = {}
    u, v = [], []
    for m, p in W.rad:
        q = (m * X).exp() * X**p
        u.append([q[j] for j in range(n + 1)])
    for key, (l, m, k) in zip(W.keys, W.ang):
        if key not in ang:
            ang[key] = ((Y * m).cos(), (Y * m).sin())
        q = ang[key][k] * Y**l
        v.append([q[j] for j in range(n + 1)])
    return M(u).transpose() * W.A * M(v)


def lagrange(A, n, a):
    # E=A(x-aE,y). For A^k use total degree shifted down by 2k.
    # Only terms with y exponent <= n matter after differentiation.
    S = 4 * n + 1
    buf = [Z] * ((n - 1) * S)
    for k in range(2, n + 1):
        j = (k - 2) * S
        buf[j : j + k + 1] = A[k]
    G = P(buf)
    H = G
    out = [row[:] for row in A]
    for k in range(2, n):
        h = n - k - 1
        H = (H * G.truncate((h + 1) * S)).truncate((h + 1) * S)
        f = (-a) ** (k - 1) / k
        for j in range(h + 1):
            l = j + k + 1
            for i in range(l + 1):
                out[l][i] += H[j * S + i] * comb(l + k - 1 - i, k - 1) * f
    return out


def chart(m, u, v, n):
    du, dv = u - m.u, v - m.v
    x0, y0 = m.xu * du + m.xv * dv, m.yu * du + m.yv * dv
    w = Z
    for i in range(12):
        x, y = x0 - m.ax * w, y0 - m.ay * w
        val, p, q = edge.pilot.Polar.__call__(m.W, x, y)
        den = 1 + p * m.ax + q * m.ay
        e = (val - w) / den
        if abs(e) < R("1e-55"):
            break
        w = (w + e).mid()
    else:
        raise edge.Split("auxiliary root")
    w = w + sym(4 * mag(e) + R("1e-60"))
    t = w.union(Z)
    X, Y = x0 - m.ax * t, y0 - m.ay * t
    _, p, q = edge.pilot.Polar.__call__(m.W, X, Y)
    assert X > 0 and abs(p * m.ax + q * m.ay) < R(".49") and abs(den) < R("1.5")
    x, y = x0 - m.ax * w, y0 - m.ay * w
    L = polar_coeff(m.W, x, y, n)
    T = cart(L, n)

    def move(a, b):
        return (x * a + y * b) / (x * x + y * y), (x * b - y * a) / (x * x + y * y)

    g, h = move(m.ax, m.ay)
    den = 1 + dot(T[1], [g, h])
    a, b = move(m.xu, m.yu)
    c, d = move(m.xv, m.yv)
    p, q = dot(T[1], [a, b]) / den, dot(T[1], [c, d]) / den
    A = [[Z], [Z, Z]] + [[t / den for t in w] for w in T[2:]]
    C = [a - p * g, c - q * g, b - p * h, d - q * h]
    val = [[m.h + m.gu * du + m.gv * dv + m.ic * w], [m.gu + m.ic * p, m.gv + m.ic * q]]
    l = (g * g + h * h).sqrt()
    r, s = g / l, h / l
    H = linear(A, r, -s, s, r)
    U = lagrange(H, n, l)
    a, b, c, d = C
    E = linear(U, r * a + s * c, r * b + s * d, r * c - s * a, r * d - s * b)
    val.extend([[t * m.ic for t in z] for z in E[2:]])
    return val, A, C, g, h, x, y, den


def op2(a, b, c, d):
    return (norm([a + d, b - c]) + norm([a - d, b + c])) / 2


def majorant(m, A, C, g, h, x, y, den, B):
    # Scalar nonnegative reversion bounds the entire unsummed inverse tail.
    n = len(A) - 1
    r = norm([x, y])
    drift = R(".75")
    q = -(1 - drift).log()
    v = abs(r.log()) + q
    w = abs((y / x).atan()) + q
    L = r * (1 + drift)
    big = mag(sum(t * L**a * v**i * w**j * (b * q).exp() for a, i, j, t, b in m.W.major) / den)
    b = mag(norm([g, h]))
    a = mag(op2(*C) * B)
    p = P([mag(sum(map(abs, z), Z)) for z in A])
    f = J([Z, O]) - J(p.coeffs()) * b
    y = P(f.reversion().coeffs())(a)

    def step(z):
        v = z / drift
        assert v < R(".48")
        return a + b * (p(z) + big * v ** (n + 1) / (1 - v))

    e = mag(step(y) - y) * 2 + R("1e-62")
    z = y.upper() + e
    assert step(z) < z, ("implicit majorant", z, step(z))
    return mag(m.ic * (z - y) / b), z


def sumjet(A, B):
    return [edge.add(x, y) for x, y in zip(A, B)]


def mass(A):
    return P([mag(sum(map(abs, z), Z)) for z in A])


def normalized(A, r):
    return [edge.mul(r**k, w) for k, w in enumerate(A)]


def corner(m, u, v, sg, f, B, n):
    val, A, C, g, h, x, y, den = chart(m, u, sg * v, n)
    tail, z = majorant(m, A, C, g, h, x, y, den, B)
    # Check the real scalar root is on the same branch as every other chart.
    x0 = m.xu * (u - m.u) + m.xv * (sg * v - m.v)
    y0 = m.yu * (u - m.u) + m.yv * (sg * v - m.v)
    r = norm([x, y])
    X = (x + sym(r * z)).union(x0 + sym(norm([m.xu, m.xv]) * B))
    Y = (y + sym(r * z)).union(y0 + sym(norm([m.yu, m.yv]) * B))
    assert X > 0
    _, p, q = edge.pilot.Polar.__call__(m.W, X, Y)
    assert abs(p * m.ax + q * m.ay) < 1
    sign = sg if f else 1
    return [[sign * sg**j * t for j, t in enumerate(row)] for row in normalized(val, B)], tail


def rectbulk(f, u, v, B, n):
    s = edge.spec[f]
    x, y = (u - R(s["u_mid"])) / s["u_rad"], v / s["v_rad"]
    a, b = B / s["u_rad"], B / s["v_rad"]
    cols = [p(P([y, b])) for p in edge.rect[f][0].rows]
    data = [P([p[j] for p in cols])(P([x, a])) for j in range(49)]
    jet = [[data[j][k - j] for j in range(k + 1)] for k in range(n + 1)]
    tail = sum(sum(map(abs, p.coeffs()[max(0, n + 1 - j) :]), Z) for j, p in enumerate(data))
    return jet, mag(tail)


def jprod(A, B):
    # Kronecker substitution with a separate slot for each retained total degree.
    n = len(A) - 1
    S = 2 * n + 1

    def pack(Q):
        return P([c for w in Q for c in w + [Z] * (S - len(w))])

    prod = pack(A) * pack(B)
    return [[prod[k * S + j] for j in range(k + 1)] for k in range(n + 1)], edge.l1(
        prod.right_shift((n + 1) * S)
    )


def guarded_product(a, b):
    A, e = a
    B, d = b
    c, h = jprod(A, B)
    return c, mag(h + mass(A)(O) * d + mass(B)(O) * e + e * d)


def ramp(t, k):
    lo, hi = edge.knots[2 * k : 2 * k + 2]
    z = (t - lo) / (hi - lo)
    return z**5 * (126 + z * (-420 + z * (540 + z * (-315 + 70 * z))))


def ring(f, i, zone, u, v, B, n):
    edge.deg(n + 1)
    m = V[f][i]
    x, y = u - m.u, v - m.v
    r = norm([x, y])
    x, y = x / r, y / r
    s = edge.spec[f]
    t = J([0, 1])
    xi = r.log() + t
    if i:
        a, b = R(s["rot_c"][i]), R(s["rot_s"][i])
        assert a * x - b * y > norm([a, b]) * B / r
        th = (((a * y + b * x) / (a * x - b * y)).atan() + t) / s["th_half"][i]
        pref = J([1])
    else:
        c = R(s["c0_param"])
        st, ct = t.sin_cos()
        if f:
            pref = (y * ct + x * st) / c
            th = 2 * pref**2 - 1
        else:
            pref = J([1])
            th = 2 * (x * ct - y * st - c) / (1 - c) - 1
    # Analytic majorant in log coordinates. Bound compositional tails by
    # using the full translated finite angular polynomials where possible.
    delta = R(".36" if not i else ".64")
    q = -(1 - delta).log()
    D = B / r / delta
    assert D < R(".4")

    def convert(L, big):
        jet = linear(cart(L, n), x * B / r, y * B / r, -y * B / r, x * B / r)
        return jet, mag(big * D ** (n + 1) / (1 - D))

    def polys(qs, z):
        out = []
        for p in qs:
            w = J([Z])
            for c in reversed(p.coeffs()):
                w = w * z + c
            out.append([w[j] for j in range(n + 1)])
        return M(out)

    def absval(p, s):
        return P(list(map(abs, p.coeffs())))(s)

    def weight(q):
        if not zone % 2:
            return J([O]), O
        g = ramp(xi, zone // 2)
        if zone == 2 * q + 3:
            g = 1 - g
        return g, absval(P(g.coeffs()), -(1 - delta).log())

    L = M(n + 1, n + 1)
    big = Z
    for k in range(3):
        if not 2 * k + 1 <= zone <= 2 * k + 3:
            continue
        lo, hi = edge.knots[2 * k], edge.knots[2 * k + 3]
        mid, sc = (lo + hi) / 2, (hi - lo) / 2
        s0 = (xi - mid) / sc
        blend, lim = weight(k)
        factor = (8 * (xi - mid) + R(2.75) * mid).exp()
        # Translation to the actual center before absolute majorization.
        rows = edge.rect[f][1 + i * 3 + k].rows
        mat = [p(P([th[0], 1])) for p in rows]
        tr = [
            P([p[j] for p in mat])(P([s0[0], 1 / sc])) for j in range(edge.rect[f][1 + i * 3 + k].C.ncols())
        ]
        U = polys(tr, t)
        E = th - th[0]
        E[0] = 0
        T = J([1])
        vals = []
        for j in range(len(tr)):
            W = T * pref
            vals.append([W[a] for a in range(n + 1)])
            T = T * E
        W = factor * blend
        F = M(n + 1, n + 1, [W[a - b] if a >= b else Z for a in range(n + 1) for b in range(n + 1)])
        L += F * U.transpose() * M(vals)
        if i:
            mv, pre = q / R(s["th_half"][i]), O
        elif f:
            dv = (q.exp() - 1) / c
            mv, pre = 2 * dv * (2 * abs(y / c) + dv), abs(y / c) + dv
        else:
            mv, pre = 2 * (q.exp() - 1) / (1 - c), O
        big += lim * pre * factor[0] * (8 * q).exp() * P([absval(p, q) for p in tr])(mv)
    val = convert(L, big)
    if zone != 7:
        return val, None
    g = ramp(xi, 3)
    z = M(n + 1, n + 1)
    for k in range(n + 1):
        z[k, 0] = g[k]
    return val, convert(z, absval(P(g.coeffs()), q))


def basejet(f, idx, zone, u, v, B, n):
    def outside():
        A, e = rectbulk(f, u, v, B, n)
        for j, sg in ((0, 1), (1, 1), (1, -1), (2, 1), (2, -1)):
            if zone == 8 or j != idx or sg < 0:
                m = V[f][j]
                r = norm([u - m.u, sg * v - m.v])
                l = min(n, max(10, math.ceil(72 / math.log(0.68 * float(r / B)))))
                H, t = corner(m, u, v, sg, f, B, l)
                H.extend([[Z] * (k + 1) for k in range(l + 1, n + 1)])
                A, e = sumjet(A, H), e + t
        return A, e

    if zone == 8:
        return outside()
    A, e = corner(V[f][idx], u, v, 1, f, B, n)
    if zone:
        (D, t), weight = ring(f, idx, zone, u, v, B, n)
        A, e = sumjet(A, D), e + t
        if weight:
            D, t = guarded_product(outside(), weight)
            A, e = sumjet(A, D), e + t
    return A, mag(e)


def derivative(A, i, j):
    return [
        [w[l + j] * (fac(k - l + i) // fac(k - l)) * (fac(l + j) // fac(l)) for l in range(k + 1)]
        for k, w in enumerate(A[i + j :])
    ]


def scale(A, s):
    return [edge.mul(s, row) for row in A]


def valrange(A):
    return A[0][0] + sym(sum((abs(x) for w in A[1:] for x in w), Z))


def symnorm(v):
    return sum((comb(len(v) - 1, j) * mag(x) ** 2 for j, x in enumerate(v)), Z).sqrt()


def tens(A, n):
    return [valrange(derivative(A, n - j, j)) for j in range(n + 1)]


def pack(A, s):
    return P([c for w in A for c in w + [Z] * (s - len(w))])


class Gram:
    # Coefficients in X=du/B, Y=dv/B. Suppression of each discarded
    # derivative on |X|, |Y| <= 1 is accounted for in physical units.
    __slots__ = ("p", "r", "l")

    def __init__(self, p, r=None):
        self.p = p
        self.r = r or [Z] * 3
        self.l = None

    def size(self):
        if self.l is None:
            a = edge.l1(self.p)
            # Tighter first and second derivative bounds by degree groups.
            c = self.p.coeffs()
            r = [mag(sum(map(abs, c[k * stride : (k + 1) * stride]), Z)) for k in range(degree + 1)]
            self.l = [
                a,
                sum(k * v for k, v in enumerate(r)) / width,
                sum(k * (k - 1) * v for k, v in enumerate(r)) / width**2,
            ]
        return self.l

    def __add__(self, b):
        if isinstance(b, Gram):
            return Gram(self.p + b.p, edge.add(self.r, b.r))
        return Gram(self.p + b, self.r)

    __radd__ = __add__

    def __mul__(self, b):
        if not isinstance(b, Gram):
            return Gram(self.p * b, edge.mul(abs(b), self.r))
        a = self.p * b.p
        cut = (degree + 1) * stride
        d = edge.l1(a.right_shift(cut))
        x, y = self.size(), b.size()
        r = [
            d * (2 * degree / width) ** k
            + sum(
                comb(k, i) * (self.r[i] * (y[k - i] + b.r[k - i]) + x[i] * b.r[k - i]) for i in range(k + 1)
            )
            for k in range(3)
        ]
        return Gram(a.truncate(cut), r)

    __rmul__ = __mul__

    def unpack(self):
        return [[self.p[k * stride + j] for j in range(k + 1)] for k in range(degree + 1)]


def tensor_guards(p, H, T, J4, d):
    u, v = p
    a, b, c = H
    W = (1 + u * u + v * v).sqrt()
    i3, i5, i7 = 1 / W**3, 1 / W**5, 1 / W**7
    E = [[a, b], [b, c]]
    q = [dot(y, p) for y in E]
    m = dot(p, q)
    trace = a + c
    Dq = [[dot(E[i], E[j]) + dot(T[i + j : i + j + 2], p) for j in range(2)] for i in range(2)]
    Dm = [dot(q, E[j]) + dot(Dq[j], p) for j in range(2)]
    b0 = []
    da = []
    db = []
    for i in range(2):
        t = 2 * q[i] + p[i] * trace
        b0.append(-i3 * t + 3 * m * p[i] * i5)
        for j in range(2):
            g = 2 * Dq[i][j] + p[i] * (T[j] + T[j + 2]) + trace * E[i][j]
            db.append(-i3 * g + 3 * i5 * (q[j] * t + p[i] * Dm[j] + m * E[i][j]) - 15 * m * p[i] * q[j] * i7)
            for k in range(2):
                da.append(
                    3 * i5 * p[i] * p[j] * q[k] - i3 * (q[k] * int(i == j) + E[i][k] * p[j] + p[i] * E[j][k])
                )
    t = d ** R(".36")
    return [
        norm(list(map(mag, p))),
        t * symnorm(H),
        d * t * symnorm(T),
        d * d * t * symnorm(J4),
        W.upper(),
        d * norm(list(map(mag, b0))),
        t * norm(list(map(mag, b0))),
        d * norm(list(map(mag, da))),
        d * d * norm(list(map(mag, db))),
    ]


def fields(f, A, err, B, h):
    global width, stride, degree
    width = h
    n = len(A) - 1
    degree = n - 2
    stride = 2 * degree + 1
    inv = O / h
    # The sup tail on the complex disk B gives all four real derivatives.
    spare = (B - h) / 2
    errors = [mag(err * fac(j) / spare**j) for j in range(5)]
    A = normalized(A, h / B)

    def jet(i, j):
        k = i + j
        D = scale(derivative(A, i, j), inv**k)
        b = mass(D)
        r = [errors[k + m] + sum(b[z] * (z * inv) ** m for z in range(degree + 1, len(D))) for m in range(3)]
        return Gram(pack(D[: degree + 1], stride), r)

    x, y = jet(1, 0), jet(0, 1)
    a, b, c = jet(2, 0), jet(1, 1), jet(0, 2)
    X, Y = x * x, y * y
    U = (Y + 1) * a + (-2 * x * y) * b + (X + 1) * c
    W2 = 1 + X + Y
    if not f:
        Q = U * U + (-DP * DP) * W2 * W2 * W2
    else:
        Q = U
    F = Q.unpack()
    # f=Q/D with D=W^3 or W^3*(U-dp W^3), P_1=-dp.
    sup = [symnorm([v * inv**k + sym(Q.r[k]) for v in tens(F, k)]) for k in range(3)]
    return A, errors, F, Q.r, sup


def nodes(k, i):
    return [R(tuple(row[:2])) for row in archive["tables"][k][i : i + 2]]


def curve_model(q):
    # Real parameter in [-1,1], separate C1 errors.
    A = [x / (1 << i) for i, x in enumerate(q.p.coeffs())]
    return [
        A[:19],
        mag(q.e + sum(map(abs, A[19:]), Z)),
        mag(q.e + sum(i * abs(x) for i, x in enumerate(A) if i >= 19)),
    ]


def masked(w, x):
    # At each end x is longitudinal distance; total absolute j-th partials.
    # |delta(y/x)| <= 9*t/(1-t), in units x.
    save = edge.N
    edge.deg(5)
    D = J([0, 9, 9, 9, 9])
    t = (16 * D + D * D) / 48

    def step(t):
        # Bound P'(z+t) by 2772*(1/4+t+t^2)^5 in absolute coefficients.
        return 2772 * sum(
            comb(5, i)
            * R(".25") ** (5 - i)
            * sum(comb(i, l) * t ** (i + l + 1) / (i + l + 1) for l in range(i + 1))
            for i in range(5)
        )

    a = step(t)
    b = step(J([0, 2]))
    mask = (1 + a) * (1 + b)
    edge.deg(save)
    return [mag(sum(comb(i, j) * w[i - j] * mask[j] * fac(j) / x**j for j in range(i + 1))) for i in range(5)]


def armpanel(job):
    k, i = job
    out = None
    joins = []
    for cols in regular(k, i, 36 if k == "48" else 32, joins):
        block = {}
        for key, (u, v, y) in cols.items():
            if key == "8":
                a, b = v, u
            else:
                a, b = u, v
            c = []
            if key in "ab28":
                X, F = map(derbox, [u, y])
                ends = [Z, V[1][2].v] if key == "8" else [q[0] for q in edge.vertices(key)]
                count = 24 if k == "8" or i in range(775, 1130) else 4
                for j in range(count):
                    z = R(2 * j + 1 - count) / (2 * count) + sym(O / (2 * count))
                    x = jet(X, z)
                    assert x[1].abs_lower() > 0
                    jetval = list(map(mag, chain_1d(x, jet(F, z))))
                    x = x[0]
                    dist = abs(x - ends[-1]) if key == "8" else abs(x - ends[0]).min(abs(x - ends[1]))
                    assert dist > 0
                    if not dist > R("2e-5"):
                        jetval = masked(jetval, dist.lower())
                        if dist < R("1e-5"):
                            # The only surviving support has d<=sqrt(65)*dist.
                            jetval[3] *= 9 * dist.upper()
                            jetval[4] *= (9 * dist.upper()) ** R("2.36")
                    c.append([x, *jetval, dist])
            block[key] = [curve_model(a), curve_model(b), c]
        out = block if out is None else edge.hull(out, block)
    if joins:
        out["root"] = joins
    return edge.compress(out)


def pt(q, t):
    return [p(t) + sym(e) for p, e, d in q]


def freeze(q):
    out = []
    for p, e, d in q:
        c = p.coeffs()
        out.append(
            (
                P([z.mid() for z in c]),
                mag(e + sum(z.rad() for z in c)),
                mag(d + sum(i * z.rad() for i, z in enumerate(c))),
            )
        )
    return out


def subarc(q, a, b):
    t = P([(a + b) / 2, (b - a) / 2])
    return freeze([(p(t), e, mag(d * (b - a) / 2)) for p, e, d in q])


def line(a, b):
    return freeze([(P([(x + y) / 2, (y - x) / 2]), Z, Z) for x, y in zip(a, b)])


def angle(A):
    return R.atan2(A[1], A[0])


def circle(o, r, a, b):
    edge.deg(17)
    t = J([(a + b) / 2, (b - a) / 2])
    s, c = t.sin_cos()
    x = mag((b - a) / 2)
    assert x < R(".3")
    e = r * x**17 / fac(17)
    return freeze([(P((v + r * w).coeffs()), e, 17 * e) for v, w in zip(o, (c, s))])


def paths(key):
    return MODELS[key]


def cut(key, side, o, r):
    # Increasing parameter runs from vertex 0 to vertex 1. For each
    # arm invert the distance by strict brackets on the P9-A branch.
    def g(q, t):
        return norm(edge.sub(pt(q, t), o)) - r

    qs = paths(key)
    lo, hi = 0, len(qs)
    s = 1 - 2 * side
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if s * g(qs[mid], -O) > 0:
            hi = mid
        else:
            lo = mid
    q = qs[lo]
    a, b = -O, O
    assert s * g(q, a) < 0 and s * g(q, b) > 0, (key, side, r, lo, g(q, a), g(q, b))
    for i in range(100):
        m = (a + b) / 2
        v = s * g(q, m)
        if v > 0:
            b = m
        elif v < 0:
            a = m
        else:
            y = (b - a) / 8
            if s * g(q, m + y) > 0 and s * g(q, m - y) < 0:
                a, b = m - y, m + y
            else:
                break
    t = a.union(b)
    point = pt(q, t)
    assert max(z.rad() for z in point) < R("2e-18"), (key, side, r, point)
    return (lo, t), point


def between(key, l, r):
    i, a = l
    j, b = r
    if i > j or (i == j and a > b):
        return [reverse(q) for q in reversed(between(key, r, l))]
    qs = paths(key)
    return [subarc(qs[k], a if k == i else -O, b if k == j else O) for k in range(i, j + 1)]


def reverse(q):
    return subarc(q, O, -O)


def load_models(rows):
    global MODELS, PROFILE, MAXJOIN
    MODELS = {a: [] for a in ("a", "b", "2", "24", "12", "8")}
    PROFILE = {a: [] for a in "ab28"}
    last = edge.terminal("48", 0)["root"]
    MAXJOIN = Z
    for row in rows:
        if "root" in row:
            left, right, broad = row.pop("root")
            MAXJOIN = MAXJOIN.max(max(map(mag, edge.sub(last, left))) / broad)
            last = right
        for k, (x, y, c) in row.items():
            MODELS[k].append(freeze([(P(p), e, d) for p, e, d in [x, y]]))
            if c:
                PROFILE[k].extend(c)
    MAXJOIN = MAXJOIN.max(max(map(mag, edge.sub(last, edge.terminal("48", 1)["root"]))) / broad)
    assert MAXJOIN < R(".2")


def pos(o, r, t):
    s, c = t.sin_cos()
    return edge.add(o, [r * c, r * s])


def unwrap(base, t):
    return t + 2 * pi * round(float((base - t) / (2 * pi)))


# Ordered counterclockwise sector from first arm to second in the upper half.
# For symmetry corners one arm is the straight cut v=0.
ENDS = [
    [(None, 0), ("a", 0)],
    [("a", 1), ("b", 1)],
    [("b", 0), ("12", 1)],
    [("24", 0), (None, 1)],
    [("2", 0), ("24", 1)],
    [("8", 1), ("2", 1)],
]


def section(j, r):
    m = V[j // 3][j % 3]
    o = [m.u, m.v]
    out = []
    for k, s in ENDS[j]:
        if k is None:
            out.append([None, s * pi])
        else:
            p, z = cut(k, s, o, r)
            out.append([p, angle(edge.sub(z, o))])
    a, b = out
    b[1] = unwrap(a[1] + 1, b[1])
    assert R(".8") < b[1] - a[1] < 2, (j, a, b)
    return out


def fullarc(j, s, r, R0, a, b):
    key, side = ENDS[j][s]
    m = V[j // 3][j % 3]
    o = [m.u, m.v]
    if key is None:
        return [line(pos(o, r, a[1]), pos(o, R0, b[1]))]
    return between(key, a[0], b[0])


def serialized(q):
    return [[p.coeffs(), e, d] for p, e, d in q]


def restored(q):
    return [(P(p), e, d) for p, e, d in q]


def radial_cells(j, zone, r, R0, A, B, outer):
    m = V[j // 3][j % 3]
    o = [m.u, m.v]
    assert r < R0 and (R0 / r).log() < R(".1")
    a, b = [t[1] for t in A]
    c, d = [unwrap(z[1], w[1]) for z, w in zip(A, B)]
    # Use shared straight rays throughout a shell except on its two ends.
    n = max(2, math.ceil(float(b - a) / 0.103))
    ts = [(a + c) / 2 + (b + d - a - c) * k / (2 * n) for k in range(1, n)]
    aa = [a, *ts, b]
    bb = [c, *ts, d]
    arms = [fullarc(j, k, r, R0, A[k], B[k]) for k in range(2)]
    for k in range(n):
        v, w = aa[k : k + 2]
        x, y = bb[k : k + 2]
        assert v + R(".04") < w and x + R(".04") < y
        p = circle(o, r, w, v)
        q = circle(o, R0, x, y)
        if outer is not None:
            outer.append(reverse(q))
        l = arms[0] if not k else [line(pos(o, r, v), pos(o, R0, x))]
        t = arms[1] if k == n - 1 else [line(pos(o, r, w), pos(o, R0, y))]
        ctr = pos(o, (r + R0) / 2, (v + w + x + y) / 4)
        yield [j // 3, j % 3, zone, ctr, l + [q] + [reverse(z) for z in reversed(t)] + [p], r, R0]


def fanparts(f, last, arcs):
    c = [R(".30" if f else "-.04"), Z]
    # Symmetry chord from and to c contributes zero.
    if f:
        D, A, U = last
        seq = (
            between("24", D[0][0], A[1][0]) + between("2", A[0][0], U[1][0]) + between("8", U[0][0], (0, -O))
        )
    else:
        T, U, A = last
        seq = (
            between("12", (0, -O), A[1][0]) + between("b", A[0][0], U[1][0]) + between("a", U[0][0], T[1][0])
        )
    seq = seq + arcs[::-1]
    parts = []
    for q in seq:
        xs = [(p - val, e, d) for (p, e, d), val in zip(q, c)]
        n = max(1, math.ceil(float(2 * sum(edge.l1(p.derivative()) + d for p, e, d in xs)) / 0.018))
        for i in range(n):
            v = subarc(xs, 2 * O * i / n - 1, 2 * O * (i + 1) / n - 1)
            slopes = [p.derivative()(sym(O)) + sym(d) for p, e, d in v]
            pos0 = pt(v, sym(O))
            assert edge.det(pos0, slopes) > 0, ("fan orientation", f, pos0, slopes)
            parts.append(v)
    groups = []
    for v in parts:
        a, b = pt(v, -O), pt(v, O)
        if (
            groups
            and max(map(mag, edge.sub(a, pt(groups[-1][-1], O)))) < R("1e-18")
            and norm(edge.sub(b, pt(groups[-1][0], -O))) < R(".015")
        ):
            groups[-1].append(v)
        else:
            groups.append([v])
    for group in groups:
        mid0 = edge.mul(O / 2, edge.add(pt(group[0], -O), pt(group[-1], O)))
        N = max(1, math.ceil(float(norm(mid0)) / 0.017))
        for k in range(N):
            l, r = O * k / N, O * (k + 1) / N
            mid = edge.add(c, edge.mul((l + r) / 2, mid0))

            def base(z):
                return [freeze([(x + p * z, e * z, d * z) for x, (p, e, d) in zip(c, v)]) for v in group]

            q = base(r)
            w = base(l)
            bounds = [line(pt(w[0], -O), pt(q[0], -O)), *q, line(pt(q[-1], O), pt(w[-1], O))]
            if k:
                bounds.extend(reverse(v) for v in reversed(w))
            yield [f, -1, 8, mid, bounds, None, None]


def disk_radius(q, c):
    x, y = [p - t for (p, e, d), t in zip(q, c)]
    p = x * x + y * y
    # Even terms use [0,1]; here an l1 bound already suffices.
    return edge.l1(p).sqrt() + sum(e for p, e, d in q)


def distances(f, c, h):
    r = R(2)
    for m in V[f]:
        r = r.min(norm([c[0] - m.u, c[1] - m.v]))
    # Clipped distance is 1-Lipschitz. Negative images cannot be nearer.
    return (r - h).min(R(".14")).lower(), (r + h).min(R(".14")).upper()


def make_job(data):
    f, i, z, mid, bounds, r, R0 = data
    for k, path in enumerate(bounds):
        assert all(x.overlaps(y) for x, y in zip(pt(path, -O), pt(bounds[k - 1], O))), ("join", f, i, z, k)
    ctr = [x.mid() for x in mid]
    h = mag(max(disk_radius(q, ctr) for q in bounds) * R("1.00001"))
    if r is None:
        lo, hi = distances(f, ctr, h)
        assert lo > R(".065")
    else:
        lo, hi = r, R0
    return edge.compress([f, i, z, ctr, [serialized(q) for q in bounds], lo, hi, h])


def unpack_job(raw):
    f, i, z, mid, bounds, r, R0, h = edge.decompress(raw)
    return f, i, z, mid, [restored(q) for q in bounds], r, R0, h


def geometry_jobs():
    alljobs = []
    tips = []
    for f in (0, 1):
        last = []
        outer = []
        radii = [R("1e-5"), *[x.exp() for x in edge.knots], R(".125")]
        for j in range(3 * f, 3 * f + 3):
            r = radii[0]
            a = section(j, r)
            tips.append([j, r, a])
            for zone, (l, t) in enumerate(zip(radii, radii[1:])):
                n = math.ceil(float((t / l).log()) / 0.098)
                for k in range(n):
                    s = t if k + 1 == n else l * (t / l) ** (O * (k + 1) / n)
                    b = section(j, s)
                    arcs = outer if zone == 8 and k + 1 == n else None
                    alljobs.extend(make_job(q) for q in radial_cells(j, zone, r, s, a, b, arcs))
                    r, a = s, b
            last.append(a)
        alljobs.extend(make_job(q) for q in fanparts(f, last, outer))
    return alljobs, tips


@lru_cache(None)
def gauss(n):
    return [R.legendre_p_root(n, k, weight=True) for k in range(n)]


def moments(bounds, ctr, h, n):
    # Green moments in normalized variables. Integrate powers of the
    # polynomial paths by positive Gaussian quadrature and Cauchy tails.
    xall = []
    yall = []
    extra = [Z] * (n + 1)
    for q in bounds:
        X, Y = [(p - z) * (O / h) for (p, e, d), z in zip(q, ctr)]
        D = X * Y.derivative() - Y * X.derivative()
        exact = max(X.degree(), Y.degree()) <= 1
        N = (n + 2) // 2 if exact else max(28, n // 2 + 16)
        e = sum(w[1] for w in q) / h
        d = sum(w[2] for w in q) / h
        speed = edge.l1(X.derivative()) + edge.l1(Y.derivative())
        for k in range(n + 1):
            extra[k] += 2 * ((k + 1) * e * speed + d)
        if not exact:
            t = R("2.2")

            def ext(p):
                return P(list(map(abs, p.coeffs())))(t)

            L = max(mag(ext(X)), mag(ext(Y)))
            err = 4 * ext(D) * t ** (-2 * N) / (1 - 1 / t)
            for k in range(n + 1):
                extra[k] += err * L**k

        def powers(x, a):
            w = [a]
            for j in range(n):
                w.append(w[-1] * x)
            return w

        for t, w in gauss(N):
            xall.append(powers(X(t), w * D(t)))
            yall.append(powers(Y(t), O))
    mat = M(xall).transpose() * M(yall)
    return [[(mat[k - j, j] + sym(extra[k])) * h * h / (k + 2) for j in range(k + 1)] for k in range(n + 1)]


def integrate(A, M):
    return sum(dot(x, y) for x, y in zip(A, M))


def square_integral(A, moment):
    n = len(A) - 1
    s = 2 * n + 1
    p = pack(A, s)
    p = p * p
    return sum(p[k * s + j] * v for k, row in enumerate(moment[: 2 * n + 1]) for j, v in enumerate(row))


def guardlist(f):
    return list(
        map(
            R,
            (
                [".175", ".23", ".11", ".2427", "1.02", ".019", ".050", ".022", ".009"]
                if f
                else [".11", ".23", ".11", ".2427", "1.02", ".011", ".024", ".010", ".006"]
            ),
        )
    )


def admits(bounds, limits):
    return all(v < t for v, t in zip(bounds, limits))


def matmax(x, y):
    return [a.max(b) for a, b in zip(x, y)]


def guard_eval(f, A, E, c, h, d, w):
    limits = guardlist(f)
    err = [mag(E[k] + w[k]) for k in range(5)]
    q = [[v / h**j + sym(err[j]) for v in tens(A, j)] for j in range(1, 5)]
    t = tensor_guards(*q, d)
    if admits(t, limits):
        return t, 0
    low = A[:10]
    mp = mass(A)
    cost = [err[j] + sum(mp[k] * fac(k) / fac(k - j) for k in range(10, len(A))) / h**j for j in range(5)]
    jets = [[[P(row) for row in derivative(low, j - i, i)] for i in range(j + 1)] for j in range(1, 5)]

    def cell(a, b, r, l):
        if a * a + b * b > 1 + 4 * r:
            return [Z] * 9, 0
        u = R(a, r)
        v = R(b, r)
        if u.abs_lower() ** 2 + v.abs_lower() ** 2 > 1:
            return [Z] * 9, 0
        dist = min([d] + [mag(norm([mag(c[0] + h * u - m.u), mag(c[1] + h * v - m.v)])) for m in V[f]])
        U = [O]
        Vv = [O]
        for k in range(10):
            U.append(U[-1] * u)
            Vv.append(Vv[-1] * v)

        def power(poly):
            return sum(t * U[k - i] * Vv[i] for k, row in enumerate(poly) for i, t in enumerate(row.coeffs()))

        vals = [[power(p) / h**j + sym(cost[j]) for p in row] for j, row in enumerate(jets, 1)]
        z = tensor_guards(*vals, dist)
        if admits(z, limits) or l == 0:
            return z, 1
        return children(a, b, r, l)

    def children(a, b, r, l):
        q = [Z] * 9
        n = 0
        for i, j in itertools.product((-r / 2, r / 2), repeat=2):
            t, m = cell(a + i, b + j, r / 2, l - 1)
            q = matmax(q, t)
            n += m
        return q, n

    return children(0, 0, 1.0, 6)


def slopes(p, width):
    out = []
    for j in range(5):
        out.append([edge.l1(p(P([R((k + 0.5) / 256), R(1 / 512)]))) / width**j for k in range(256)])
        p = p.derivative()
    return out


def index_profiles():
    global INDEX, SMOOTH, AXIAL
    t = P([0, 1])
    smooth = t**6 * (462 + t * (-1980 + t * (3465 + t * (-3080 + t * (1386 - 252 * t)))))
    global SMGRID, AXGRID
    SMGRID = slopes(smooth, R(".09"))
    AXGRID = slopes((1 - t**4) ** 6, R(".08"))
    SMOOTH = list(map(max, SMGRID))
    AXIAL = list(map(max, AXGRID))
    SMOOTH[0] = AXIAL[0] = O
    INDEX = {}
    for k, seq in PROFILE.items():
        parts = []
        for l in range(0, len(seq), 32):
            z = seq[l : l + 32]
            x = z[0][0]
            for y in z:
                x = x.union(y[0])
            parts.append([x, z])
        INDEX[k] = parts


def lookup(k, x, lo):
    result = [Z] * 5
    for rng, z in INDEX[k]:
        if not x.overlaps(rng):
            continue
        for row in z:
            if not x.overlaps(row[0]):
                continue
            a = row[1:6]
            if row[-1] < R("1e-5"):
                if 9 * row[-1] < lo:
                    continue
                a[3] /= lo
                a[4] /= lo ** R("2.36")
                a = [t * 2**j for j, t in enumerate(a)]
            elif not row[-1] > R("2e-5"):
                a = [t * 2**j for j, t in enumerate(a)]
            result = matmax(result, a)
    return result


def product_norm(A, B):
    return [sum(comb(k, j) * A[j] * B[k - j] for j in range(k + 1)) for k in range(5)]


def local_mask(grid, x):
    a = max(0, math.floor(float(x.lower()) * 256) - 2)
    b = min(256, math.ceil(float(x.upper()) * 256) + 2)
    assert a < b and (a == 0 or R(a) / 256 < x) and (b == 256 or R(b) / 256 > x)
    return [O] + [max(z[a:b]) for z in grid[1:]]


def weld(f, c, h, lo):
    u, v = [x + sym(h) for x in c]
    if not f:
        return matmax(lookup("a", u, lo), lookup("b", u, lo))
    out = [Z] * 5
    if not v < R(".05"):
        out = lookup("2", u, lo)
        if not v > R(".14"):
            out = product_norm(out, local_mask(SMGRID, (v - R(".05")) / R(".09")))
    if not u > R(".08") and not v > V[1][2].v:
        out = edge.add(out, product_norm(lookup("8", v, lo), local_mask(AXGRID, u / R(".08"))))
    return out


def charge(w, r):
    # Perturb H, DH, Hess H in the graph coordinates.
    a, b, c, d = w[1:]
    x = R(".23") / r ** R(".36")
    y = R(".11") / r ** R("1.36")
    z = R(".25") / r ** R("2.36")
    return [
        b + a * x,
        c + a * y + 6 * a * x * x + 2 * x * b,
        R("1.415") * d + a * z + 3 * (6 * a * x * y + b * y + c * x) + 32 * a * x**3 + 18 * x * x * b,
    ]


def volume_density(A, c, h):
    x, y = [scale(derivative(A, 1 - k, k), 1 / h) for k in (0, 1)]
    return [
        [(1 - k) * t - (c[0] * x[k][j] + c[1] * y[k][j] if k < len(x) else Z) for j, t in enumerate(row)]
        for k, row in enumerate(A)
    ]


def area_est(A, E, h, w, mo, area):
    # sqrt(1+g) at the center; second-order Taylor, |third derivative|<=3/8.
    pt = []
    err = Z
    n = 7
    for i in (0, 1):
        x = scale(derivative(A, 1 - i, i), 1 / h)
        r = sum(mass(x).coeffs()[n + 1 :], Z) + E[1]
        err += r * (2 * mass(x)(O) + r)
        z, d = jprod(x[: n + 1], x[: n + 1])
        err += d
        pt = z if not pt else sumjet(pt, z)
    c = (1 + pt[0][0]).sqrt()
    pt[0][0] = Z
    d = mass(pt)(O) + err
    return (
        c * area
        + integrate(pt, mo) / (2 * c)
        - square_integral(pt, mo) / (8 * c**3)
        + sym(area * (w[1] + d**3 / 16 + err * (1 + d)))
    )


def upper_sqrt(x):
    return x.upper().max(Z).sqrt()


def denominator(A, E, h, f, lo, Q):
    g = [v / h + sym(E[1]) for v in tens(A, 1)]
    p = norm(list(map(mag, g)))
    W = (1 + dot(g, g)).sqrt()
    # |grad log W| and |D²log W|_F
    x = R(".24") / lo ** R(".36")
    y = R(".12") / lo ** R("1.36")
    a = p * x
    b = x * x + p * y + 2 * a * a
    if f:
        return W**3, 3 * a, 3 * b
    U, Vv, C = [v / h**2 + sym(E[2]) for v in tens(A, 2)]
    t = (1 + g[1] * g[1]) * U - 2 * g[0] * g[1] * Vv + (1 + g[0] * g[0]) * C
    d = t - DP * W**3
    if not d < -DP or d.rad() > R(".001"):
        # Q=U^2-dp^2 W^6. Its bound excludes U=0 on the
        # connected disk, and the central coefficient selects the sign.
        s, t0 = [v / h for v in A[1]]
        xx, xy, yy = [v / h**2 for v in A[2]]
        assert 2 * (1 + t0 * t0) * xx - 2 * s * t0 * xy + 2 * (1 + s * s) * yy < 0
        assert Q[0] < DP**2
        H = -(DP**2 + sym(Q[0])).sqrt()
        d = W**3 * (H - DP)
        t = H * W**3
    assert d < 0
    # A priori derivatives of log |D|. D=W^6(H-dp).
    H = t / W**3
    j = 1 / (DP - H)
    g1 = R("1.415") * y + x * x
    g2 = R("1.415") * R(".26") / lo ** R("2.36") + 3 * x * y + 6 * x**3
    return -(W**3) * d, 6 * a + j * g1, 6 * b + j * g2 + (j * g1) ** 2


def patch(job):
    f, i, z, c, bounds, lo, hi, h = unpack_job(job)
    n = max(19, math.ceil(57 / math.log(0.72 * float(lo / h))))
    if i == 0 and z in (6, 7):
        n = max(n, 29)
    B = h * R("1.17")
    assert n <= 46, (n, lo, h)
    w = weld(f, c, h, lo)
    A, e = basejet(f, i, z, *c, B, n)
    A, E, F, er, q = fields(f, A, e, B, h)
    guard, cells = guard_eval(f, A, E, c, h, hi, w)
    D, r, s = denominator(A, E, h, f, lo, q)
    aff = charge(w, lo)
    sup1 = (q[1] + q[0] * r) / D.lower()
    sup2 = (q[2] + 2 * r * q[1] + (s + r * r) * q[0]) / D.lower()
    if hi**3 * (sup2 + aff[2]) > R("7e-9") or hi**2 * (sup1 + aff[1]) > R("1.9e-10"):
        # On a fan tile rotate the polynomial to its outer edge.
        tang = [v[0][1] for v in bounds[1]]
        theta = edge.unit(tang)
        q = [a.min(b) for a, b in zip(q, rotated_bound(F, h, er, bounds, c, theta))]
        sup1 = (q[1] + q[0] * r) / D.lower()
        sup2 = (q[2] + 2 * r * q[1] + (s + r * r) * q[0]) / D.lower()
    guard.extend([hi**2 * (sup1 + aff[1]), hi**3 * (sup2 + aff[2])])
    nquad = max(14, 2 * (n - 2)) if hi > R(".012") else 14
    mo = moments(bounds, c, h, nquad)
    area = mo[0][0]
    assert area > 0
    surface = area_est(A, E, h, w, mo, area)
    vol = Z
    if not f:
        G = volume_density(A, c, h)
        v = integrate(G, mo)
        extra = sum(mass(G).coeffs()[len(mo) :], Z)
        vol = v + sym(area * (extra + E[0] + E[1] + w[0] + w[1]))
    if nquad < 2 * (n - 2):
        val, grad = [Z.union((a * area.sqrt()).upper()) for a in q[:2]]
    else:

        def L2(t, e):
            s = square_integral(t, mo)
            assert s.upper() >= 0
            return s.lower().max(Z).sqrt().union(upper_sqrt(s)) + sym(area.sqrt() * e)

        val = L2(F, er[0])
        a, b = [L2(scale(derivative(F, 1 - k, k), 1 / h), er[1]) for k in (0, 1)]
        grad = norm([a, b]) if a > 0 and b > 0 else Z.union(norm([mag(a), mag(b)]))
    val2 = val / D + sym(aff[0] * area.sqrt())
    grad2 = (grad + sym(r * mag(val))) / D + sym(aff[1] * area.sqrt())

    def sq(x):
        return x.abs_lower() ** 2, x.abs_upper() ** 2

    a, b = sq(val2)
    y, v = sq(grad2)
    return [f, i, z, n, cells, guard, area, surface, vol, a / hi + y * lo, b / lo + v * hi, w, er]


def acc(out, k, v):
    out[k] = out.get(k, 0) + v


def ltps(m):
    # Fourier coordinates: r^(a+b nu) l^p theta^q exp(i(c+d nu) theta).
    out = {}
    for (a, b, p, q, c, d, k), z in m.W.data:
        for sign in [-1, 1]:
            acc(out, (a, b, p, q, c * sign, d * sign), edge.C(0, -sign * z / 2) if k else edge.C(z / 2))
    return out


def partial(W, j):
    out = {}
    for (a, b, p, q, c, d), v in W.items():
        for s0 in [-1, 1]:
            # exp(i s theta)*(partial_log r+i s partial_theta)/(2r)
            scale = v * (edge.C(0, -s0) if j else 1) / 2
            key = (a - 1, b, p, q, c + s0, d)
            acc(out, key, scale * ((a - s0 * c) + (b - s0 * d) * nu))
            if p:
                acc(out, (a - 1, b, p - 1, q, c + s0, d), scale * p)
            if q:
                acc(out, (a - 1, b, p, q - 1, c + s0, d), scale * edge.C(0, q * s0))
    return out


def supterm(k, v, shift, j):
    a, b, p, q, c, d = k
    t = a + b * nu + shift
    if not t > 0:
        assert t.is_zero() and not p
    else:
        assert -t * TR.log() > p
    base = mag(abs(v)) * TR**t * (-TR.log()) ** p * R("1.2") ** q
    return base * (2 + abs(a + b * nu) + abs(c + d * nu) + p + q) ** j


def finite(W):
    # Keep all frequencies through r^3.7; merge the omitted absolute tail.
    low = {}
    high = Z
    for k, v in W.items():
        if k[0] + k[1] * nu < R("3.7"):
            low[k] = v
        else:
            high += supterm(k, v, 0, 2)
    return low, mag(high)


def fullmass(Y):
    W, t = Y
    return mag(t + sum(supterm(k, v, 0, 2) for k, v in W.items()))


def merge(*terms):
    out = {}
    rem = Z
    for scale, (D, e) in terms:
        for k, v in D.items():
            acc(out, k, v * scale)
        rem += abs(scale) * e
    return out, mag(rem)


def times(Y, Z0):
    A, t = Y
    B, u = Z0
    out = {}
    for a, v in A.items():
        for b, w in B.items():
            acc(out, tuple(x + y for x, y in zip(a, b)), v * w)
    D, w = finite(out)
    return D, mag(w + fullmass(Y) * u + fullmass(Z0) * t)


def terminal_coeff(m, f):
    # Work in the tangent chart. Cartesian W derivatives, with r carried
    # explicitly on the Hessian to avoid negative powers in products.
    W = ltps(m)
    x, y = partial(W, 0), partial(W, 1)
    xx, xy, yy = partial(x, 0), partial(x, 1), partial(y, 1)

    def times_r(X):
        return finite({(k[0] + 1, *k[1:]): v for k, v in X.items()})

    u, t, v = map(times_r, (xx, xy, yy))
    x, y = finite(x), finite(y)
    p, g, q = times(x, x), times(x, y), times(y, y)
    # Trace of a harmonic cancels identically, including the leading r^nu.
    a = merge((1, u), (1, v), (1, times(p, v)), (-2, times(g, t)), (1, times(q, u)))
    g = merge((1, p), (1, q))
    if not f:
        P0 = ({(1, 0, 0, 0, 0, 0): edge.C(DP)}, Z)
        # Quadratic trace is -dp identically, authenticated by the
        # locked algebra, also checked by direct interval substitution.
        g2 = times(g, g)
        b = merge((R("1.5"), g), (R(".375"), g2))
        a = merge((1, a), (1, P0), (1, times(P0, b)))
        # binomial remainder from order three, coefficients bounded by one
        assert fullmass(g) < R(".01")
        a = a[0], a[1] + 2 * fullmass(times(P0, times(g2, g)))
    aa = {}
    for k, v0 in a[0].items():
        if not k[0] + k[1] * nu > 1:
            assert abs(v0) < R("1e-54")
            assert k[:2] in ((-1, 1), (1, 0))
        else:
            assert -(k[0] + k[1] * nu - 1) * TR.log() > k[2]
            aa[k] = v0
    C = fullmass((aa, a[1])) / TR
    # Harmonic leading tensor is isotropic in Frobenius norm.
    coeff = Z
    for (a, b, p0, q0, c, d, k), z in m.W.data:
        if (a, b) == (0, 1):
            assert (p0, q0, c, d) == (0, 0, 0, 1)
            coeff += mag(z)
        else:
            assert a + b * nu > R("1.64")
    rest = {key: v for key, v in W.items() if key[:2] != (0, 1)}
    terms = []
    for j in range(5):
        if j == 0:
            h = [rest]
        else:
            h = [partial(z, 0) for z in h] + [partial(h[-1], 1)]
        z = symnorm([sum(supterm(k, v, j - R("1.64"), 0) for k, v in H.items()) for H in h])
        lead = coeff * TR ** (nu - R("1.64")) * abs(math.prod(nu - l for l in range(j)))
        terms.append(lead * R(2) ** (R(max(0, j - 1)) / 2) + z)
        if j == 2:
            op = lead + z
    return list(map(mag, [C, *terms, op]))


def verify_tip_weld():
    # The two coordinate masks near a tip have |x| <= d and d <= 9|x|
    # whenever the angular cutoff is active and |x| < 1e-5.
    for k, y in PROFILE.items():
        for x, h, p, q, t, w, dist in y:
            if dist > R("1e-5"):
                continue
            assert h < R("1e-20") * dist.lower() and p < R("1e-20") * dist.lower()
            assert q < R("1e-20") and t < R("1e-17") and w < R("1e-10")
    # Transfer P4-C 1.2: for an endpoint coordinate x, |s| <= 3|x|;
    # on the inverse disk of radius |x|/20 use 100*(x^4.5+1e-48*x^2.9)
    # with an additional factor for changing the radius.
    z = R("1e-15")
    w = masked([R("1e5") * fac(i) * 20**i for i in range(5)], O)
    for j, g in enumerate(w):
        a = [1, 1, 0, -1, R("-2.36")][j]
        assert R("2.9") - j - a > 0
        v = 9 ** max(0, -a) * g * (z ** (R("4.5") - j - a) + R("1e-48") * z ** (R("2.9") - j - a))
        assert v < R(["1e-20", "1e-20", "1e-20", "1e-17", "1e-10"][j])
    assert all(a + b < R(400) ** k * 2 + 1 for k, (a, b) in enumerate(zip(SMOOTH, AXIAL)))


def tip_perturbation(r):
    # Bound the sum of at most two incident profiles (one axial at F2 U).
    # A profile derivative with j free indices costs at most 2^j times
    # its component bound. Evaluate at r AFTER weighting by d^j.
    profile = [R("1e-20") * r, R("1e-20") * r, R("1e-20"), R("1e-17") / r, R("1e-10") / r ** R("2.36")]
    w = product_norm(
        [v * 2**j for j, v in enumerate(profile)], [O] + [a + b for a, b in zip(AXIAL[1:], SMOOTH[1:])]
    )
    w = [2 * v for v in w]
    assert w[1] < R("1e-18") and w[2] * r ** R(".36") < R("1e-13")
    assert w[3] * r ** R("1.36") < R("1e-13") and w[4] * r ** R("2.36") < R("1e-7")
    # Monotone after scaling as 1, d, d^3 (including every Leibniz term).
    a, b, c = charge(w, r)
    assert a < R("1e-16") and r * b < R("1e-15") and r**3 * c < R("1e-11")
    return mag(r**3 * c)


def tips_eval(tips):
    global TR
    TR = R(".0000102")
    verify_tip_weld()
    results = []
    for j, r, ends in tips:
        f = j // 3
        m = V[f][j % 3]
        C, h, p, x, y, z, q = terminal_coeff(m, f)
        # The disk |w|<=h*TR^1.64 is invariant. Angular membership
        # follows from the transformed sector at the outer tips.
        alpha = R(".64")
        a = norm([m.ax, m.ay])
        k = abs(m.ic)
        assert r * k + a * h * TR ** R("1.64") < TR
        b = a * p * TR**alpha
        assert b < R(".0001")
        L = k / (1 - b)
        assert L < R("1.02")
        aa, bb = [t[1] for t in ends]
        eps = R(".13") * R("1.05") * r**alpha / alpha
        assert R(".8") < bb - aa < 2
        for angle0 in [aa - 2 * eps, bb + 2 * eps]:
            ss, cc = angle0.sin_cos()
            t0 = m.xu * cc + m.xv * ss
            s0 = m.yu * cc + m.yv * ss
            assert t0 > R(".42") and abs((s0 / t0).atan()) < R("1.17")
        # Positive cone angle below pi, convexity and a small normal shift.
        assert a * h * TR**alpha < R(".001")
        g = k * p * L ** (1 + alpha)
        t = g * r**alpha + R("1e-18")
        slope = norm([m.gu, m.gv]) + t
        # |z|/d lies between .999 and 1.02, where z is tangent displacement.
        assert a * h * TR**alpha < R(".0002")
        # F2 D is tight. Use the actual operator norms for the leading mode.
        c = R("1.001")
        B = k / (1 - b)
        X = B * x * L**2 * c
        OP = B * q * L**2 * c
        Y = B * (y * L**3 * c**2 + 3 * x * c * L * a * X * r**alpha)
        J4 = B * (
            z * L**4 * c**3
            + 6 * y * c**2 * L**2 * a * X * r**alpha
            + x * c * (4 * L * a * Y * r**alpha + 3 * (a * X * r**alpha) ** 2)
        )
        X += R("1e-13")
        OP += R("1e-13")
        Y += R("1e-13")
        J4 += R("1e-7")
        # b=-2(I-pp^T/W²) Hess(h) p/W³ - p H/W².
        scalar = abs(DP if not f else Z) + 2 * C + R("1e-16")
        bs = 2 * OP * slope + scalar * slope * r ** R(".36")
        b0 = bs * r**alpha
        da = 4 * slope * X * r**alpha
        db = R("1.415") * (6 * (X * r**alpha) ** 2 + Y * r**alpha)
        q0, q1 = 2 * C + R("1e-16"), 6 * C + R("1e-15")
        d3q2 = r * 40 * C + tip_perturbation(r)
        G = [slope, X, Y, J4, (1 + slope**2).sqrt(), b0, bs, da, db, r * q1, d3q2]
        area = (bb - aa + sym(4 * eps)) * r**2 / 2
        surface = area * ((1 + norm([m.gu, m.gv]) ** 2).sqrt() + sym(t))
        vol = area * (m.h - m.u * m.gu - m.v * m.gv + sym((norm([m.u, m.v]) + 2 * r) * t)) if not f else Z
        eta2 = 2 * r * (q0 * q0 + q1 * q1)
        adjusted = (
            area * (m.h - m.u * m.gu - m.v * m.gv - R(".55") + sym((norm([m.u, m.v]) + 2 * r) * t))
            if not f
            else Z
        )
        results.append([f, j % 3, -1, 0, 1, G, area, surface, vol, Z, eta2, [Z] * 5, [C, Z, adjusted]])
    return results


def bernstein(a, b, n):
    # Rows are Bernstein coefficients of the monomials on [a,b].
    y = P([a, b - a])
    t = P([1])
    rows = []
    for i in range(n + 1):
        rows.append([t[k] for k in range(n + 1)])
        t *= y
    z = M(
        n + 1,
        n + 1,
        [R(comb(i, j)) / comb(n, j) if i >= j else Z for i in range(n + 1) for j in range(n + 1)],
    )
    return z * M(rows).transpose()


def rotated_bound(F, h, er, bounds, c, theta):
    a, b = theta
    n = len(F) - 1
    G = linear(F, a, -b, b, a)

    def band(u, v):
        lo = O
        hi = -O
        for (x, e, d), (y, m, t) in bounds:
            p = ((x - c[0]) * u + (y - c[1]) * v) * (1 / h)
            val = p[0] + sym(edge.l1(p.right_shift(1)) + (e + m) / h)
            lo = lo.min(val.lower())
            hi = hi.max(val.upper())
        return bernstein(lo, hi, n)

    X, Y = band(a, b), band(-b, a).transpose()

    def limit(pol):
        L = M(n + 1, n + 1)
        for i, row in enumerate(pol):
            for j, t in enumerate(row):
                L[i - j, j] = t
        return max(map(mag, (X * L * Y).entries()))

    return [
        mag(
            symnorm([limit(derivative(G, k - j, j)) for j in range(k + 1)]) / h**k
            + R(2) ** (R(k) / 2) * er[k]
        )
        for k in range(3)
    ]


def incidence():
    # Doubled coordinates in the exact free module on 1,2a,2b,2s.
    from collections import Counter, defaultdict

    a, b, t = [(0, int(i == 0), int(i == 1), int(i == 2)) for i in range(3)]

    def k(x):
        return (x, 0, 0, 0)

    z = k(0)
    A = (z, b, a)
    D = (z, k(1), k(2))
    U = (t, t, t)

    def reflect(x):
        return x[0], tuple(-j for j in x[1]), x[2]

    def flip(x):
        return x[0], x[1], tuple(i - j for i, j in zip(k(4), x[2]))

    f1 = [A, U, (a, z, b), reflect(U), reflect(A)]

    def odd(pt):
        return tuple(tuple(i - j for i, j in zip(k(2), w)) for w in pt[::-1])

    f2 = [D, A, U, odd(U), odd(A)]
    f3 = [reflect(A), A, D, flip(A), flip(reflect(A)), reflect(D)]
    B = (1, 0, 2)
    faces = [((0, 0, 0), B, f1[::-1]), (B, (0, 2, 1), f2[::-1]), ((-1, 0, 2), B, f3)]
    maps = {}
    for p in itertools.permutations(range(3)):
        d = 2 * (sum(i > j for l, i in enumerate(p) for j in p[l + 1 :]) % 2)
        for s in itertools.product([1, -1], repeat=3):
            det = (-1 if d else 1) * math.prod(s)

            def apply(x):
                return tuple(s[i] * x[p[i]] + d for i in range(3))

            for f, (X, Y, seq) in enumerate(faces):
                x, y = apply(X), apply(Y)

                def put(pt):
                    return tuple(
                        tuple(w * s[i] + int(j == 0) * d for j, w in enumerate(pt[p[i]])) for i in range(3)
                    )

                P0 = list(map(put, seq))

                def mod(t):
                    return tuple((w[0] % 4, *w[1:]) for w in t)

                key = tuple(sorted(map(mod, P0)))

                def pair(a, b, t):
                    offset = tuple(-(p // 4) * 4 for p in a)
                    A = tuple(p + q for p, q in zip(a, offset))
                    B = tuple(p + q for p, q in zip(b, offset))
                    P = [tuple((w[0] + i, *w[1:]) for w, i in zip(v, offset)) for v in t]
                    return A, B, min(tuple(P[i:] + P[:i]) for i in range(len(P)))

                if det < 0:
                    P0.reverse()
                data = f, tuple(sorted([pair(x, y, P0), pair(y, x, P0[::-1])]))
                assert maps.setdefault(key, data) == data
    assert Counter(f for f, a in maps.values()) == {0: 24, 1: 24, 2: 6}
    cells = defaultdict(list)
    sites = defaultdict(set)
    edges = defaultdict(set)
    for key, (f, orients) in maps.items():
        for x, y, seq in orients:
            cells[x].append((f, y, seq))
            for a, b in zip(seq, seq[1:] + seq[:1]):
                sites[mod(a)].add(x)
                edges[tuple(sorted([mod(a), mod(b)]))].add(key)
    # Repeated translates of the same site are distinguished in the lift.
    assert len(cells) == 8 and len(edges) == 92 and len(sites) == 46
    assert all(len(v) == 3 for v in edges.values())

    def connected(adj):
        seen = set()
        stack = [next(iter(adj))]
        while stack:
            a = stack.pop()
            if a not in seen:
                seen.add(a)
                stack.extend(adj[a])
        assert len(seen) == len(adj)

    counts = Counter()
    for x, fs in cells.items():
        vset = defaultdict(set)
        E = Counter()
        for f, y, seq in fs:
            for a, b in zip(seq, seq[1:] + seq[:1]):
                E[a, b] += 1
                vset[a].add(b)
        assert all(E[a, b] == E[b, a] == 1 for a, b in E)
        assert all(len(v) == 3 for v in vset.values())
        connected(vset)
        assert len(vset) - len(E) // 2 + len(fs) == 2
        counts[len(fs)] += 1
    assert counts == {12: 2, 14: 6}
    for a in sites:
        incident = [k for k in maps if a in k]
        arcs = [e for e in edges if a in e]
        assert len(arcs) == 4 and len(incident) == 6
        assert len({tuple(j for j, e in enumerate(arcs) if k in edges[e]) for k in incident}) == 6
        assert len(sites[a]) == 4
    return dict(chambers=[2, 6], faces=[24, 24, 6], vertices=len(sites), edges=len(edges))


def witness():
    u, v = R(".5692"), R(".18224")
    t = v / V[1][1].v
    (i,) = [i for k, i in profile_jobs("24") if nodes(k, i)[0] < t < nodes(k, i)[1]]
    a, b = nodes("24", i)
    (x,) = [w["24"][0].eval((t - (a + b) / 2) / (b - a)) for w in regular("24", i, 32)]
    assert V[1][1].u < u < x
    assert R(".14") < min(norm([u - m.u, v - m.v]) for m in V[1])
    out = []
    step = R("1e-4")
    for j, k in [(1, 0), (0, 1), (1, 1)]:
        edge.deg(24)
        X = edge.TM(J([u, j * step]))
        Y = edge.TM(J([v, k * step]))
        h, p, q, a, b, c = edge.base("24", X, Y, (-1, 8))
        H = ((1 + q * q) * a - 2 * p * q * b + (1 + p * p) * c) / ((1 + p * p + q * q) ** 3).sqrt()
        out.append([R(".14") ** (l + 1) * H.eval(Z, l) / step**l for l in [1, 2]])
    (a, b), (c, d), (e, g) = out
    assert (e - a - c).contains(Z)
    L = norm([a, c])
    mixed = (g - b - d) / 2
    U = norm([b, mixed, mixed, d])
    # Independently differentiate the bivariate outer model at its center.
    # Keep both endpoints. symnorm is only for one-sided upper bounds.
    B = 2 * step
    model, error = basejet(1, -1, 8, u, v, B, 26)
    edge.deg(3)

    def check_direction(dx, dy):
        def jet(i, j):
            rows = derivative(model, i, j)[:3]
            values = []
            for k, row in enumerate(rows):
                val = sum(z * dx ** (k - l) * dy**l for l, z in enumerate(row))
                m = i + j + k
                e = error * fac(m) * (2 / B) ** m * (dx + dy) ** k / fac(k)
                values.append(val / B**m + sym(e))
            return J(values)

        p, q, x0, y0, z0 = [jet(i, j) for i, j in [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]]
        curv = ((1 + q * q) * x0 - 2 * p * q * y0 + (1 + p * p) * z0) / ((1 + p * p + q * q) ** 3).sqrt()
        return R(".14") ** 2 * curv[1], 2 * R(".14") ** 3 * curv[2]

    (a, b), (c, d), (_, g) = [check_direction(*t) for t in [(1, 0), (0, 1), (1, 1)]]
    mixed = (g - b - d) / 2
    L = L.intersection(norm([a, c]))
    U = U.intersection(norm([b, mixed, mixed, d]))
    assert L > R("2.202e-12") and U > R("5.885e-10")
    return dict(
        uv=[".5692", ".18224"],
        mirror_u=edge.precise(x),
        d=".14",
        d2_DH=edge.precise(L),
        d3_D2H=edge.precise(U),
        panel=i,
    )


def iv(pair):
    a, b = map(R, pair)
    assert a < b
    return a.union(b)


def coning(areas, guards):
    data = incidence()
    r = R("1e-6")
    high = R("3e-6")
    assert R(2).sqrt() * R("1.02") * 2 * r + 4 * r * r < high
    B = [O / 2, Z, O]
    C = [Z, O, O / 2]
    foot = R(8).rsqrt()
    a, b = R(5).sqrt() / 2, R(3).sqrt() / R(8).sqrt()
    for frame, site, local in [
        ("12", [Z, Z, Z], [Z, Z, Z]),
        ("12", B, [Z, Z, a]),
        ("24", B, [foot, Z, -b]),
        ("24", C, [foot, Z, b]),
    ]:
        assert all(abs(s - t) < R("1e-50") for s, t in zip(edge.proj(frame, site), local))
    for u, v, n in edge.faces:
        assert dot(edge.cross(u, v), n) < -R(".9999")
    supports = []
    for f, arms in enumerate([["a", "b", "12"], ["24", "2", "8"]]):
        # For the axial mirror insert its exact planar distances.
        radius = max(R(archive["geometry"][key]["radius"]) for key in arms if key != "8")
        if f:
            radius = radius.max(norm([R(".30"), V[1][2].v]))
        p = guards[f][0]
        W = guards[f][4]
        assert p < R(".175" if f else ".11") and radius < R(".45")
        if f:
            height = sym(p * radius)
            site_dist = radius + abs(foot - R(".30"))
            pair = [height + b, b - height]
        else:
            m = V[0][0]
            height = m.h + sym(p * (radius + abs(m.u + R(".04"))))
            site_dist = radius + R(".04")
            pair = [height, a - height]
        signed = [t.lower() - p * site_dist for t in pair]
        assert all(x > R(".44" if f else ".39") for x in signed)
        assert norm([site_dist, max(map(mag, pair))]) < 1
        glob = [(t - high - (W + high) * high) / (W + high) for t in signed]
        assert all(x > R(".37") for x in glob)
        supports.append(
            dict(
                unnormalized_lower=[edge.down(t) for t in signed],
                center_unit_lower=[edge.down(t / W) for t in signed],
                ball_unit_lower=[edge.down(t) for t in glob],
            )
        )
    p = guards[0][0]
    zeta = R(5).sqrt() * p / (2 - p)
    m12 = (1 - edge.ak - zeta * edge.bk - zeta * edge.bk) / norm([O, zeta])
    p = guards[1][0]
    slope = (R(2).sqrt() + sym(p)) / (R(3).sqrt() + sym(p))
    ss = [slope.lower(), slope.upper()]
    dz = R(2).sqrt() * slope
    dy = R(3).sqrt() - dz
    speed = max(mag(norm([R(2).sqrt() * x, R(3).sqrt() - R(2).sqrt() * x])) for x in ss)
    m24 = edge.bk * dz.lower() / speed
    assert dy > 0 and dz > R(".91") and m12 > R(".27") and m24 > R(".18")
    perimeter = 4 * (R(".30") + R(".60")) * (1 + 2 * r)
    surf = [X + R(".32") * high if i else X + R(".45") * high for i, X in enumerate(areas)]
    f3 = perimeter**2 / (4 * pi)
    assert surf[0] < R(".47") and surf[1] < R(".34") and f3 < R("1.1")
    degree = (24 * (a * surf[0] + 2 * b * surf[1]) + 6 * f3) / 24
    assert 0 < degree < 2
    return dict(
        complex=data,
        supports=supports,
        flat_site_support="0.5",
        planar_mirror_lower=[edge.down(m12), edge.down(m24)],
        degree_upper=edge.up(degree),
        degree=1,
        ball_radius="0.000001",
        all_unit_support_lower="0.37",
        jacobian_lower=edge.down((1 - 2 * r) ** 2),
    )


def reprice():
    # Run the original checks, replacing only the two rejected inputs to
    # interval evaluation. The files, stored diagnostics and rank stay fixed.
    import verify_p7a_slepian_budget as budget

    source = json.loads(budget.OUT.read_text())
    original = budget.C.intervals

    def revised(inp):
        if "bulk" in inp:
            x = inp["bulk"]
            inp = dict(inp, bulk=[*x[:4], "2e-10", "8e-9", x[-1]])
        return original(inp)

    try:
        budget.C.intervals = revised
        result = budget.verify(source["measurements"])
    finally:
        budget.C.intervals = original

    def short(d):
        q = d["budgets"]["2/0.9"]["active"]
        return dict(
            beta=q["beta"],
            b_har=q["b_har"],
            M60=q["preimages"][".15"]["M"]["60"],
            raw_local_upper=max((v["raw_local"][1] for v in d["split"]), key=lambda x: budget.mp.mpf(x)),
        )

    return dict(
        status="[CONDITIONAL]",
        before=short(source),
        after=short(result),
        rank=result["active_rank"],
        guard_change=["2e-10", "8e-9"],
        bits=budget.BITS,
    )


def summarize(rows, ew, repriced):
    from collections import Counter

    precise = edge.precise
    names = [
        "p",
        "d^.36_Hess",
        "d^1.36_D3",
        "d^2.36_D4",
        "W",
        "d_b",
        "d^.36_b",
        "d_DA",
        "d^2_Db",
        "d^2_DH",
        "d^3_D2H",
    ]
    assert edge.guards["bulk"] == [
        "1991e-4",
        "2522e-4",
        "11441e-5",
        "2427e-4",
        "2202e-15",
        "5885e-13",
        "1177e-3",
    ]
    data = {}
    guards = []
    surfaces = []
    total = Z
    for f in (0, 1):
        q = [w for w in rows if w[0] == f]
        a = "F" + str(f + 1)
        G = [max(map(mag, v)) for v in edge.tr([w[5] for w in q])]
        limits = guardlist(f) + [R("2e-10"), R("8e-9")]
        assert all(x < y for x, y in zip(G, limits)), (a, G, limits)
        guards.append(G)
        planar = 2 * sum(w[6] for w in q)
        ref = iv(archive["areas"][a + "_planar"])
        assert planar.contains(ref) and planar.rad() < R("1e-12")
        surf = 2 * sum(w[7] for w in q)
        assert surf > planar and surf < [R(".45"), R(".32")][f]
        surfaces.append(surf)
        energy = 2 * sum(w[9] for w in q).union(sum(w[10] for w in q))
        assert 0 < energy
        total += energy
        data[a] = dict(
            status="[PROVED] with revised curvature ceilings",
            planar=precise(planar),
            planar_P9A=archive["areas"][a + "_planar"],
            planar_difference=precise(planar - ref),
            A=precise(surf),
            eta_int=precise(energy.sqrt()),
            energy=precise(energy),
            upper=dict(zip(names, map(edge.up, G))),
            primary_boxes=len(q),
            full_boxes=2 * len(q),
            by_zone=dict(sorted(Counter(str(w[2]) for w in q).items())),
            by_order=dict(sorted(Counter(str(w[3]) for w in q).items())),
            guard_subboxes=sum(w[4] for w in q if w[2] >= 0),
            terminal_Q=[edge.up(w[12][0]) for w in q if w[2] < 0],
            replay_sha256=hashlib.sha256(
                json.dumps(edge.encode(q), separators=(",", ":")).encode()
            ).hexdigest(),
        )
    eta = total.sqrt()
    # Subtract one common flux constant before charging uncertainty of
    # terminal areas. Intersect with the direct divergence computation.
    a = R(".55")
    vol = 8 * sum(w[8] for w in rows if not w[0])
    T = 4 * a * iv(archive["areas"]["F1_planar"])
    for w in rows:
        if not w[0]:
            T += 8 * (w[8] - a * w[6] if w[2] >= 0 else w[-1][-1])
    volume = vol.intersection(T)
    ve = mag(volume - 1) + R("1e-21")
    assert ve < R("1e-12") and eta < R("8e-12")
    mirror = iv(archive["areas"]["F3_quarter"])
    S = 6 * (sum(surfaces) + mirror)
    sk = json.loads((ROOT / "experiments/results/S19a_kelvin_weierstrass_cert.json").read_text())
    assert sk["gate_19A_1"]["embedded_certified"] is True
    kel = iv(sk["gate_19A_1"]["S_cell_iv"])
    assert kel - S > R(".0179")
    assert 3 * R(2) ** (-O / 3) * (1 + 2 * R(3).sqrt()) > 10
    eang = iv(archive["angle"]["eta"])
    gap = abs(volume - 1)
    full = (total + eang**2 + Z.union(ve**2)).sqrt()
    assert full < R("8e-12")
    return dict(
        status="[REJECTED] two original P6-A ceilings disproved",
        replacement_status="[PROVED] C1.3 with d^2|DH|<2e-10 and d^3|D^2H|<8e-9",
        original_p6a_bulk=edge.guards["bulk"],
        counterexample=witness(),
        bits=edge.BITS,
        flint=edge.flint.__version__,
        dependencies=PINS,
        source_sha256=sha(Path(__file__)),
        max_48_join=edge.up(MAXJOIN),
        profiles=ew,
        faces=data,
        combined=dict(
            eta_int=precise(eta),
            eta_ang=precise(eang),
            locked_tips=[0] * 7,
            eta_JK=precise(full),
            A1=precise(surfaces[0]),
            A2=precise(surfaces[1]),
            A3_quarter=precise(mirror),
            S_cell=precise(S),
            S_K=precise(kel),
            Kelvin_margin=precise(kel - S),
            v12_direct=precise(vol),
            v12=precise(volume),
            origin_term=0,
            abs_v12_minus_one=["0" if gap.contains(Z) else precise(gap)[0], precise(ve)[1]],
        ),
        coning=coning(surfaces, guards),
        P7A=repriced,
    )


def edgejobs():
    return [
        (k, i)
        for k in ("48", "24", "12", "8")
        for _, i in profile_jobs(k)
        if k in ("48", "8") or min(1 - nodes(k, i)[0], nodes(k, i)[1] if k == "24" else O) > R("1e-5")
    ]


def tile(raw):
    return edge.compress(patch(raw))


def phase(work, jobs, count):
    out = []
    start = time.monotonic()
    with get_context("fork").Pool(count) as pool:
        for i, r in enumerate(pool.imap(work, jobs), 1):
            out.append(edge.decompress(r))
            if i % 1000 == 0 or i == len(jobs):
                print(work.__name__, i, len(jobs), round(time.monotonic() - start, 2), flush=True)
    return out


def rss():
    return max(resource.getrusage(who).ru_maxrss for who in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN))


def backend(d, sp, co, price, start, source_hash, driver_rss):
    setup(d, sp, co)
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers", type=int, default=6, choices=range(1, 19))
    p.add_argument("--verify", action="store_true")
    opts = p.parse_args([q for q in sys.argv[1:] if q != "--arb"])
    assert source_hash == sha(Path(__file__))
    if opts.verify:
        old = json.loads(ARCHIVE.read_text())
        assert old["source_sha256"] == source_hash
        old.pop("measurements")
    else:
        ARCHIVE.write_text(json.dumps(dict(status="[OPEN] computation pending", source_sha256=source_hash)))
    jobs = edgejobs()
    load_models(phase(armpanel, jobs, opts.workers))
    index_profiles()
    ew = {k: dict(panels=len(MODELS[k]), profile_boxes=len(PROFILE.get(k, []))) for k in MODELS}
    jobs, tips = geometry_jobs()
    print("regular cells", len(jobs), flush=True)
    terms = tips_eval(tips)
    rows = phase(tile, jobs, opts.workers)
    result = summarize(rows + terms, ew, price)
    assert result["source_sha256"] == source_hash
    metrics = dict(
        status="[MEASURED]",
        workers=opts.workers,
        wall_seconds=round(time.monotonic() - start, 3),
        max_single_process_RSS_bytes=max(driver_rss, rss()),
    )
    if opts.verify:
        assert result == old, [k for k in sorted(set(old) | set(result)) if old.get(k) != result.get(k)]
        print("REPLAY MATCH all deterministic fields")
    else:
        result["measurements"] = metrics
        ARCHIVE.write_text(json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result["combined"], indent=2))
    print(metrics, flush=True)
    print(
        "REJECT original P6-A guards: see the interior counterexample. Revised comparisons passed.",
        file=sys.stderr,
    )
    return 2


def driver():
    start = time.monotonic()
    source = sha(Path(__file__))
    sys.path.insert(0, str(ROOT / "experiments/scripts"))
    import mpmath as mp
    import s20v2_gate20a2a_certify_surrogate as gate

    price = reprice()
    mp.iv.prec = mp.mp.prec = 224
    d, lt, certificate = [
        json.loads(path.read_text()) for path in (gate.SURROGATE_JSON, gate.LTPS_JSON, gate.OUT_JSON)
    ]
    assert certificate["status"] == "PASS"
    orbit, status = gate.build_exact_ltps_iv(d, lt)
    assert status["status"] == "PASS"
    co = [[(k, [list(map(int, w)) for w in z._mpi_]) for k, z in orbit[o][i].items()] for o, i in edge.SITES]
    sp = [
        {
            k: v.tolist() if hasattr(v, "tolist") else v
            for k, v in gate.build_face_ring_spec_arrays(d["ansatz"], f).items()
        }
        for f in (0, 1)
    ]
    args = [d, sp, co, price, start, source, rss()]
    try:
        import flint
    except ImportError:
        cache = Path.home() / ".cache/uv/archive-v0"
        packages = sorted(cache.glob("*/lib/python3.13/site-packages/python_flint-0.9.0.dist-info"))
        exe = Path.home() / ".local/share/uv/python/cpython-3.13-macos-aarch64-none/bin/python3.13"
        if not packages or not exe.is_file():
            raise RuntimeError("Need cached python-flint 0.9.0")
        return subprocess.run(
            [str(exe), "-B", str(Path(__file__).resolve()), "--arb", *sys.argv[1:]],
            input=json.dumps(args),
            text=True,
            env=dict(os.environ, PYTHONPATH=str(packages[0].parent)),
        ).returncode
    assert flint.__version__ == "0.9.0"
    return backend(*args)


if __name__ == "__main__":
    for name, pin in PINS.items():
        assert sha(ROOT / name) == pin, name
    raise SystemExit(backend(*json.load(sys.stdin)) if "--arb" in sys.argv else driver())
