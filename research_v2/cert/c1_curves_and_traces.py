"""P9-A. Executable 224-bit Arb boundary enclosures for the P4-C weld.
Run with python -B. See c1_curves_report.md for the proof and replay contract.
"""

import argparse
import hashlib
import itertools
import json
import marshal
import math
import os
import subprocess
import sys
import time
import zlib

sys.dont_write_bytecode = True
START = time.perf_counter()
from functools import lru_cache
from multiprocessing import get_context
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(HERE.parent))
import verify_p8b_interval_pilot as pilot

if not __debug__:
    raise RuntimeError("assertions must be enabled")
BITS = 224
SITES = [("w24", 5), ("w16", 4), ("w24", 1), ("w6d", 1), ("w24", 3), ("w16", 0)]
SHA = [
    "939d10af763d04fef49ff9c1b53ee2f033e8602c091069dff6e02dd1dc6375b4",
    "125e3d00f9d538130d64cc82c8c6e0a91c853b086877540d34088dddf31aa2ee",
    "681ac5e6bad58eac8e661856a5c62cb0e225b812190798714a24d6882c8044c8",
]


def driver():
    sys.path.insert(0, str(ROOT / "experiments/scripts"))
    import mpmath as mp
    import s20v2_gate20a2a_certify_surrogate as gate

    mp.iv.prec = mp.mp.prec = BITS
    files = [gate.SURROGATE_JSON, gate.LTPS_JSON, gate.OUT_JSON]
    sha = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
    assert list(sha.values()) == SHA
    d, lt, archive = [json.loads(f.read_text()) for f in files]
    assert archive["status"] == "PASS"
    rays = archive["corner_cap_proof_mpiv"]["ray_enclosure_cert"]["active_rays"]
    assert len(rays) == 6 and all(isinstance(x, str) for x in rays)
    orbit, chk = gate.build_exact_ltps_iv(d, lt)
    assert chk["status"] == "PASS"
    co = [[(k, [list(map(int, w)) for w in z._mpi_]) for k, z in orbit[o][i].items()] for o, i in SITES]
    sp = [
        {
            k: v.tolist() if hasattr(v, "tolist") else v
            for k, v in gate.build_face_ring_spec_arrays(d["ansatz"], f).items()
        }
        for f in (0, 1)
    ]
    args = [d, sp, co, sha, START]
    try:
        import flint  # noqa: F401
    except ImportError:
        packages = sorted(
            (Path.home() / ".cache/uv/archive-v0").glob(
                "*/lib/python3.13/site-packages/python_flint-0.9.0.dist-info"
            )
        )
        exe = Path.home() / ".local/share/uv/python/cpython-3.13-macos-aarch64-none/bin/python3.13"
        if not packages or not exe.exists():
            raise RuntimeError("missing python-flint 0.9.0")
        subprocess.run(
            [str(exe), "-B", str(Path(__file__).resolve()), "--arb", *sys.argv[1:]],
            input=json.dumps(args),
            text=True,
            check=True,
            env=dict(os.environ, PYTHONPATH=str(packages[0].parent)),
        )
    else:
        backend(*args)


class Split(Exception):
    pass


def check(q, *a):
    if not q:
        raise Split(*a)


def sym(x):
    return R(0, x.abs_upper())


def mag(x):
    check(x.is_finite(), "nonfinite")
    return x.abs_upper()


dot = pilot.dot
cross = pilot.cross


def add(a, b):
    return [x + y for x, y in zip(a, b)]


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def mul(s, a):
    return [x * s for x in a]


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def norm(a):
    if isinstance(a[0], R):
        return sum(v.abs_lower() ** 2 for v in a).sqrt().union(sum(mag(v) ** 2 for v in a).sqrt())
    return dot(a, a).sqrt()


def unit(a):
    return mul(1 / norm(a), a)


def cyc(a):
    return a[2:] + a[:2]


def tr(a):
    return list(map(list, zip(*a)))


def mv(A, x):
    return [dot(row, x) for row in A]


def mm(A, B):
    return [mv(tr(B), r) for r in A]


def inv(A):
    if len(A) == 1:
        return [[1 / A[0][0]]]
    if len(A) == 2:
        (a, b), (c, d) = A
        z = 1 / (a * d - b * c)
        return [[d * z, -b * z], [-c * z, a * z]]
    x = [cross(A[i - 2], A[i - 1]) for i in range(3)]
    z = 1 / dot(x[0], A[0])
    return tr([mul(z, r) for r in x])


def deg(n):
    global N
    N = n
    flint.ctx.cap = n


def center(x):
    return x.p[0] if isinstance(x, TM) else x[0] if isinstance(x, J) else x


def cn(x):
    return x.p if isinstance(x, TM) else x


def mid(x):
    return J([a.mid() for a in x.coeffs()])


def l1(p):
    return sum(map(abs, p.coeffs()), Z).upper()


def delta(p, L=1):
    return P([abs(x) for x in p.coeffs()[1:]])(R(L)).abs_upper() * L


# A polynomial plus the uniform norm of a holomorphic error on |z| <= 1.
# The actual real parameter box has |z| <= 1/2. All non-polynomial lifts
# below bound omitted terms by a convergent geometric series on a larger disk.
class TM:
    __slots__ = ("e", "p")

    def __init__(self, p, e=None):
        self.p = p if isinstance(p, J) else J([p])
        self.e = Z if e is None else mag(e)

    def ub(self):
        return l1(self.p) + self.e

    def real(self):
        return self.p[0] + sym(delta(self.p) + self.e)

    def __neg__(self):
        return TM(-self.p, self.e)

    def __add__(self, y):
        if isinstance(y, TM):
            return TM(self.p + y.p, self.e + y.e)
        return TM(self.p + y, self.e)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        if not isinstance(y, TM):
            return TM(self.p * y, self.e * abs(y))
        p = P(self.p.coeffs()) * P(y.p.coeffs())
        err = l1(p.right_shift(N)) + self.e * y.ub() + l1(self.p) * y.e
        return TM(J(p.truncate(N).coeffs()), err)

    __rmul__ = __mul__

    def __truediv__(self, y):
        return self * (O / y)

    def __rtruediv__(self, x):
        lb = self.p[0].abs_lower() - delta(self.p) - self.e
        check(lb > 0, "reciprocal")
        q = TM(1 / self.p)
        return TM(q.p, (q * self - 1).ub() / lb) * x

    def __pow__(self, n):
        if n == 0:
            return TM(O)
        if n == 1:
            return self
        if n % 2:
            return self * (self ** (n - 1))
        a = self ** (n // 2)
        return a * a

    def sqrt(self):
        lb = self.p[0] - delta(self.p) - self.e
        check(lb > 0, "sqrt")
        q = TM(self.p.sqrt())
        check(q.p[0] - delta(q.p) > 0)
        return TM(q.p, (q * q - self).ub() / lb.sqrt())

    def eval(self, x, j=0):
        p = P(self.p.coeffs())
        for _ in range(j):
            p = p.derivative()
        return p(x) + sym(self.e * math.factorial(j) * 2**j)

    def log(self):
        return transcend(self, "log")

    def atan(self):
        return transcend(self, "atan")

    def exp(self):
        return transcend(self, "exp")

    def shrink(self, j=0):
        p = P(self.p.coeffs())
        for _ in range(j):
            p = p.derivative()
        return TM(
            J([a * R(0.75) ** i for i, a in enumerate(p.coeffs())]), self.e * math.factorial(j) * 4**j
        )


def init(d, sp, co):
    global \
        flint, \
        R, \
        C, \
        P, \
        J, \
        M, \
        O, \
        Z, \
        pi, \
        nu, \
        ak, \
        bk, \
        si, \
        A, \
        D, \
        U, \
        faces, \
        corners, \
        knots, \
        spec, \
        rect, \
        frames, \
        guards
    import flint

    assert flint.__version__ == "0.9.0"
    flint.ctx.prec = BITS
    R, C, P, J, M = flint.arb, flint.acb, flint.arb_poly, flint.arb_series, flint.arb_mat
    pilot.R, pilot.M, pilot.Poly = R, M, P
    O, Z, pi = R(1), R(0), R.pi()
    pilot.one = O
    alpha = (-O / 3).acos()
    pilot.nu = nu = pi / alpha
    ak, bk, si, om, phi = map(pilot.limbs, d["jet_qd4_hex"][:5])
    a, b, c, e = (R(i).rsqrt() for i in (2, 3, 5, 6))
    A, D, U = [Z, bk, ak], [Z, O / 2, O], [si] * 3
    faces = [[[-2 * c, Z, c], [Z, O, Z], [c, Z, 2 * c]], [[-a, Z, a], [-b] * 3, [-e, 2 * e, -e]]]
    frames = {
        "12": faces[0],
        "b": faces[0],
        "a": [r[1:] + r[:1] for r in faces[0]],
        "24": faces[1],
        "2": faces[1],
        "8": faces[1],
    }
    i = [b] * 3
    j = add(
        mul(-O / 3, i),
        mul(R(8).sqrt() / 3, add(mul(phi.cos(), faces[1][0]), mul(phi.sin(), faces[1][2]))),
    )
    x, y = [Z, om.cos(), om.sin()], [Z, (om - alpha).cos(), (om - alpha).sin()]
    z = [2 * e, -b * (om - alpha / 2).cos(), -b * (om - alpha / 2).sin()]
    corners = []
    for f, rows in enumerate(
        [
            [(cyc(A), cyc(z), cyc([-z[0], *z[1:]])), (U, j, cyc(j)), (A, x, z)],
            [(D, [Z, -b, -2 * e], [2 * e, b, Z]), (A, y, z), (U, i, j)],
        ]
    ):
        pilot.U, pilot.V, pilot.N = faces[f]
        pilot.half = O / 2 if f else Z
        corners.append([pilot.Frame(p, q, r, Polar(co[3 * f + k])) for k, (p, q, r) in enumerate(rows)])
    assert all(abs(t.ic) < R("1.02") for row in corners for t in row)
    assert corners[0][0].u < corners[0][1].u < corners[0][2].u
    assert corners[1][1].u > R(".45") and corners[1][2].v > R(".159")
    assert R(".6") * (-R(37)).exp() < R("1e-15")
    spec = sp
    assert [hashlib.sha256(json.dumps(s, sort_keys=True).encode()).hexdigest() for s in spec] == [
        "b4243541c237fb3feb1406d8d19e1014daba36c6be4aa20ab0aa84a63ed96e00",
        "dcc61756657e50f19eb2ec4e1f145fb454c786c115269039e468672249fbf1b2",
    ]
    a, dx, h = [R(sp[0][k]) for k in ("xi0", "dxi", "delta")]
    knots = [
        a,
        a + 2 * h,
        a + dx - h,
        a + dx + h,
        a + 2 * dx - h,
        a + 2 * dx + h,
        a + 3 * dx - 2 * h,
        a + 3 * dx,
    ]
    assert all(a < b for a, b in zip(knots, knots[1:]))
    rect = []
    for f, s in enumerate(sp):
        assert [R(s[k]) for k in ("xi0", "dxi", "delta")] == [a, dx, h]
        assert s["r_pow"] == 8 and s["gamma_scale"] == 2.75
        coeff = list(map(pilot.limbs, d[f"c{f + 1}_lin_qd4_hex"]))
        n = s["n_bulk"]
        assert len(coeff) == s["n_total"]
        rr = [Rect(s["bulk_i"], s["bulk_j"], coeff[:n])]
        for i, j in zip(s["ring_off"], s["ring_cnt"]):
            sl = slice(i, i + j)
            rr.append(Rect(s["ring_a"][sl], s["ring_b"][sl], coeff[n:][sl]))
        rect.append(rr)
    guard_file = HERE.parent / "p6a_chart_results.json"
    assert (
        hashlib.sha256(guard_file.read_bytes()).hexdigest()
        == "8aa9f1a9ce1ab38080f8ecacca0318edf5b510e60fc4e9a1fb70670370f5f575"
    )
    guards = json.loads(guard_file.read_text())["budget"]["guards"]["2/0.9"]["assumed"]
    deg(1)


def lift(p, L, bound, spare, order):
    # Cauchy on the extrapolated disk and independent (dx,dy) polydisk.
    # Each caller separately charges the perturbation of its two inputs.
    err = bound * 2**order * math.factorial(order) / spare**order
    return TM(p, err * (R(L) ** (-N) * L / (L - 1)))


def chain(x, y, h, a, b, c, d, e, second):
    # a,b are log-radius and angle partials, c,d,e the second partials.
    ri = 1 / (x * x + y * y)
    p = (x * a - y * b) * ri
    q = (y * a + x * b) * ri
    if not second:
        return h, p, q
    return (
        h,
        p,
        q,
        (x * x * c + y * y * e + (y * y - x * x) * a - 2 * x * y * (d - b)) * ri * ri,
        (x * y * (c - e - 2 * a) + (x * x - y * y) * (d - b)) * ri * ri,
        (y * y * c + 2 * x * y * (d - b) + x * x * e + (x * x - y * y) * a) * ri * ri,
    )


def mat_apply(A, fs):
    W = M(len(fs), N)
    for i, f in enumerate(fs):
        for j, v in enumerate(f.coeffs()):
            W[i, j] = v
    return [J(row) for row in (A * W).tolist()]


class Polar(pilot.Polar):
    def __init__(self, data):
        super().__init__(data)
        assert all(n > R("1.64") and p <= 3 for n, p in self.rad)
        groups = {}
        for (a, b, p, q, c, d, k), z in self.data:
            key = (a, b, p, q)
            if key not in groups:
                groups[key] = [Z, Z]
            item = groups[key]
            item[0] += abs(z)
            item[1] = max(item[1], mag(c + d * nu))
        self.major = [(a + b * nu, p, q, v.upper(), m) for (a, b, p, q), (v, m) in groups.items()]
        self.keys = [(i, j) for q, i, j, k in sorted({tuple(k[3:]) for k, z in data})]

    def fields(self, x, y, second):
        # The matrix contraction shares angular partials between the radial rows.
        rr = x * x + y * y
        a, b = rr.log() / 2, (y / x).atan()
        aa = [1, a, a * a, a * a * a]
        bb = [1, b, b * b, b * b * b]
        u = [[], [], []]
        v = [[], [], []]
        for n, p in self.rad:
            w = (a * n).exp()
            u[0].append(w * aa[p])
            u[1].append(w * (n * aa[p] + p * aa[p - 1]))
            if second:
                u[2].append(w * (n * n * aa[p] + 2 * n * p * aa[p - 1] + p * (p - 1) * aa[p - 2]))
        trig = {}
        for key, (q, m, k) in zip(self.keys, self.ang):
            if key not in trig:
                trig[key] = (b * m).sin_cos()
            ss, cc = trig[key]
            # Stored modes have small integral coefficients of 1 and nu.
            # Recheck by exact integer key in __init__ for reuse below.
            f, g = (ss, cc) if k else (cc, -ss)
            v[0].append(f * bb[q])
            v[1].append(m * g * bb[q] + q * f * bb[q - 1])
            if second:
                v[2].append(-m * m * f * bb[q] + 2 * m * q * g * bb[q - 1] + q * (q - 1) * f * bb[q - 2])
        W = [mat_apply(self.A, vv) for vv in v[: 3 if second else 2]]
        h, a, b = dot(u[0], W[0]), dot(u[1], W[0]), dot(u[0], W[1])
        c, d, e = (dot(u[2], W[0]), dot(u[1], W[1]), dot(u[0], W[2])) if second else (None, None, None)
        return chain(x, y, h, a, b, c, d, e, second)

    def __call__(self, x, y, second=False):
        if not isinstance(x, TM):
            return self.fields(x, y, second)
        a, b = x.p, y.p
        r = (a[0] ** 2 + b[0] ** 2).sqrt()
        spare = r / 64
        check(a[0] > delta(a) + x.e, "polar orientation")
        aa, bb = a.coeffs(), b.coeffs()
        major = P(
            [Z] + [(mag(a[j]) ** 2 + mag(b[j]) ** 2).sqrt() for j in range(1, max(len(aa), len(bb)))]
        )
        for L in (96, 72, 56, 48, 40, 36, 32, 28, 24, 20, 18, 16, 14, 12, 10, 8, 6, 4, 3, 2):
            drift = (major(R(L)) + 4 * spare) / r
            if drift < R(".81"):
                break
        else:
            raise Split("polar disk")
        # For the independent complex variables x +/- i y each log differs
        # by at most -log(1-drift). This also controls complex angular growth.
        q = -(1 - drift).log()
        big = r * (1 + drift)
        logmag = abs(r.log()) + q
        amag = abs((b[0] / a[0]).atan()) + q
        bound = sum(v * big**n * logmag**p * amag**j * (m * q).exp() for n, p, j, v, m in self.major)
        self.bound = bound
        self.spare = spare
        vals = self.fields(a, b, second)
        out = [lift(z, L, bound, spare, j) for z, j in zip(vals, [0, 1, 1, 2, 2, 2])]
        # Linear terms in the input errors are charged at the actual derivative
        # suprema. Terms of order >= 2 use the independent spare disk.
        eps = (x.e + y.e) / spare
        check(eps < R(".1"), "polar perturbation")
        out[0].e = mag(out[0].e + x.e * out[1].ub() + y.e * out[2].ub() + bound * eps**2 / (1 - eps))
        for i in range(1, len(out)):
            j = 1 if i < 3 else 2
            out[i].e = mag(out[i].e + bound * math.factorial(j) / spare**j * eps / (1 - eps))
        return out

    def tube_error(self, d):
        q = 2 * d / self.spare
        check(q < R(".01"), "chart tube")
        self.second_error = 8 * self.bound / self.spare**2 * q / (1 - q)
        return 2 * self.bound / self.spare * q / (1 - q)


class Rect(pilot.Rect):
    def __init__(self, i, j, c):
        super().__init__(i, j, c)

    @lru_cache(maxsize=256)
    def shifted(self, a, b):
        p, _ = self.translate(a, b)
        return M([[q[k] for k in range(self.C.nrows())] for q in p]), p

    def eval(self, x, y, second):
        a, b = [round(float(center(t)) * 128) / 128 for t in (x, y)]
        x, y = x - a, y - b
        A, p = self.shifted(a, b)

        def powers(t, n):
            u = [J([1])]
            for i in range(1, n):
                u.append(u[-1] * t)
            return u

        u = powers(cn(x), A.ncols())
        v = powers(cn(y), A.nrows())
        us = [u, [J([])] + [i * t for i, t in enumerate(u[:-1], 1)]]
        vs = [v, [J([])] + [i * t for i, t in enumerate(v[:-1], 1)]]
        if second:
            us.append([J([]), J([])] + [i * (i - 1) * t for i, t in enumerate(u[:-2], 2)])
            vs.append([J([]), J([])] + [i * (i - 1) * t for i, t in enumerate(v[:-2], 2)])
        w = [mat_apply(A, t) for t in us]
        vals = [dot(w[i], vs[k - i]) for k in range(3 if second else 2) for i in range(k, -1, -1)]
        if not isinstance(x, TM):
            return vals
        spare = O / 512
        for L in (96, 72, 56, 48, 40, 36, 32, 28, 24, 20, 18, 16, 14, 12, 10, 8, 6, 4, 3, 2):
            rx, ry = delta(x.p, L) + 2 * spare, delta(y.p, L) + 2 * spare
            if rx < R(".45") and ry < R(".45"):
                break
        else:
            raise Split("rect disk")
        # Absolute monomial majorant in the translated basis.
        dx, dy = mag(x.p[0]) + rx, mag(y.p[0]) + ry
        bound = P([P([abs(v) for v in q.coeffs()])(dx) for q in p])(dy).abs_upper()
        out = [lift(z, L, bound, spare, j) for z, j in zip(vals, [0, 1, 1, 2, 2, 2])]
        eps = (x.e + y.e) / spare
        check(eps < R(".1"), "rect perturbation")
        out[0].e = mag(out[0].e + x.e * out[1].ub() + y.e * out[2].ub() + bound * eps**2 / (1 - eps))
        for i in range(1, len(out)):
            j = 1 if i < 3 else 2
            out[i].e = mag(out[i].e + bound * math.factorial(j) / spare**j * eps / (1 - eps))
        return out


def transcend(x, k):
    p = P(x.p.coeffs())
    q = getattr(x.p, k)()
    v = P(q.coeffs())
    if k == "exp":
        m = l1(v.derivative() - v * p.derivative())
        # Variation of constants along radial segments.
        err = m * delta(x.p).exp() + x.e * x.real().exp().abs_upper()
    else:
        a = x.p[0]
        w = delta(x.p) + x.e
        if k == "log":
            den = p
            lb = a - w
        else:
            den = P([1]) + p * p
            lb = (1 + a * a).sqrt() - w
            check(lb > 0, "atan")
            lb = lb**2
        check(lb > 0, k)
        err = (l1(v.derivative() * den - p.derivative()) + x.e) / lb
    return TM(q, err)


# Ordinary derivatives (h,u,v[,uu,uv,vv]) in the two coordinate directions.
def product(A, B):
    a, u, v = A[:3]
    b, x, y = B[:3]
    z = [a * b, u * b + a * x, v * b + a * y]
    if len(A) == 6:
        z.extend(
            [
                A[3] * b + 2 * u * x + a * B[3],
                A[4] * b + u * y + v * x + a * B[4],
                A[5] * b + 2 * v * y + a * B[5],
            ]
        )
    return z


def func(A, f, p, q):
    _, u, v = A[:3]
    z = [f, p * u, p * v]
    if len(A) == 6:
        z.extend([p * A[3] + q * u * u, p * A[4] + q * u * v, p * A[5] + q * v * v])
    return z


def ramp(t, k):
    # t is log(r); k is the chosen analytic side of a common knot.
    a, b = knots[2 * k : 2 * k + 2]
    u = (t[0] - a) / (b - a)
    v = 1 - u
    return func(
        t,
        u**5 * (126 + u * (-420 + u * (540 + u * (-315 + 70 * u)))),
        630 * (u * v) ** 4 / (b - a),
        2520 * (u * v) ** 3 * (v - u) / (b - a) ** 2,
    )


def basic(v, n):
    return [v] + [v * 0] * (n - 1)


def select(f, u, v):
    a, b = center(u), center(v)
    for i, c in enumerate(corners[f]):
        r = ((a - c.u) ** 2 + (b - c.v) ** 2).sqrt()
        if r < knots[-1].exp():
            return i, sum(r > k.exp() for k in knots)
    return -1, 8


def graph(f, u, v, reg, ws, second=False):
    i, zone = reg
    n = 6 if second else 3
    s = spec[f]
    one = basic(u * 0 + 1, n)

    def corner(k, sg=1):
        m = corners[f][k]
        du, dv = u - m.u, v * sg - m.v
        x, y = m.xu * du + m.xv * dv, m.yu * du + m.yv * dv
        key = (k, sg)
        w = ws.get(key, u * 0)
        if isinstance(u, TM):
            w = TM(w)
        W = m.W(x - m.ax * w, y - m.ay * w, second)
        val, p, q = W[:3]
        den = 1 + m.ax * p + m.ay * q
        if isinstance(u, TM):
            # On a widened w disk use a Cauchy estimate in Polar to check
            # the derivative throughout the fixed-point inclusion tube.
            defect = (val - w).ub()
            r = 2 * defect + R("1e-61")
            extra = m.W.tube_error(r * (abs(m.ax) + abs(m.ay)))
            check((p * m.ax + q * m.ay).ub() + extra * (abs(m.ax) + abs(m.ay)) < R(".49"), "chart")
            w = TM(w.p, r)
            p.e += extra
            q.e += extra
            if second:
                for j in range(3, 6):
                    W[j].e += m.W.second_error
            den = 1 + m.ax * p + m.ay * q
        else:
            w = w + (val - w) / den
        a, b = (m.xu * p + m.yu * q) / den, (m.xv * p + m.yv * q) / den
        h = m.h + m.gu * du + m.gv * dv + m.ic * w
        ss = sg if f else 1
        ret = [ss * h, ss * (m.gu + m.ic * a), ss * sg * (m.gv + m.ic * b)]
        if second:
            xu, yu = m.xu - m.ax * a, m.yu - m.ay * a
            xv, yv = m.xv - m.ax * b, m.yv - m.ay * b
            c, d, e = W[3:]

            def bil(x, y, z, t):
                return (c * x * z + d * (x * t + y * z) + e * y * t) * m.ic / den

            ret.extend(
                [ss * bil(xu, yu, xu, yu), ss * sg * bil(xu, yu, xv, yv), ss * bil(xv, yv, xv, yv)]
            )
        updates[key] = (w, a, b * sg)
        return ret

    updates = {}

    def outside(skip):
        a, b = R(s["u_rad"]), R(s["v_rad"])
        r = rect[f][0].eval((u - R(s["u_mid"])) / a, v / b, second)
        ret = [t / d for t, d in zip(r, [1, a, b, a * a, a * b, b * b])]
        for k, sign in [(0, 1), (1, 1), (1, -1), (2, 1), (2, -1)]:
            if k != skip or sign < 0:
                ret = add(ret, corner(k, sign))
        return ret

    if zone == 8:
        return outside(-1), updates
    H = corner(i)
    if zone == 0:
        return H, updates
    c = corners[f][i]
    x, y = u - c.u, v - c.v
    r = (x * x + y * y).sqrt()
    ir = 1 / r
    a, b = x * ir, y * ir
    xi = r.log()
    t = [xi, a * ir, b * ir, (b * b - a * a) * ir * ir, -2 * a * b * ir * ir, (a * a - b * b) * ir * ir][
        :n
    ]
    ang = [u * 0, -b * ir, a * ir, 2 * a * b * ir * ir, (b * b - a * a) * ir * ir, -2 * a * b * ir * ir][
        :n
    ]
    pref = one
    if i == 0:
        v0 = R(s["c0_param"])
        if f:
            pref = func(ang, b / v0, a / v0, -b / v0)
            th = sub(mul(2, product(pref, pref)), one)
        else:
            th = func(ang, 2 * (a - v0) / (1 - v0) - 1, -2 * b / (1 - v0), -2 * a / (1 - v0))
    else:
        ca, sa = R(s["rot_c"][i]), R(s["rot_s"][i])
        xx, yy = ca * x - sa * y, sa * x + ca * y
        check((xx.real() if isinstance(xx, TM) else center(xx)) > 0, "rot")
        th = ang.copy()
        th[0] = (yy / xx).atan()
        th = mul(1 / R(s["th_half"][i]), th)
    blend = ramp(t, zone // 2) if zone % 2 else None
    if zone == 7:
        H = add(H, product(blend, outside(i)))
    for k in range(3):
        if 2 * k + 1 <= zone <= 2 * k + 3:
            lo, hi = knots[2 * k], knots[2 * k + 3]
            mid0, scale = (lo + hi) / 2, (hi - lo) / 2
            w = (8 * (xi - mid0) + R(2.75) * mid0).exp()
            w = product(pref, func(t, w, 8 * w, 64 * w))
            if zone % 2:
                w = product(w, blend if zone == 2 * k + 1 else sub(one, blend))
            z = rect[f][1 + i * 3 + k].eval((xi - mid0) / scale, th[0], second)
            g = z[1] / scale
            h = z[2]
            F = [z[0]] + [g * t[j] + h * th[j] for j in (1, 2)]
            if second:
                for l, (j, m) in enumerate(((1, 1), (1, 2), (2, 2)), 3):
                    F.append(
                        g * t[l]
                        + h * th[l]
                        + z[3] * t[j] * t[m] / scale**2
                        + z[4] * (t[j] * th[m] + t[m] * th[j]) / scale
                        + z[5] * th[j] * th[m]
                    )
            H = add(H, product(w, F))
    return H, updates


def proj(k, x):
    u, v, h = mv(frames[k], x)
    if k in ("2", "24", "8"):
        v += R(3).sqrt() / 2
    return u, v, h


def plane(k, x):
    if k == "48":
        return x
    u, v = x
    if k == "12":
        return [u * 0, v, R(5).sqrt() * u]
    return [u * 0, R(1.5) - R(3).sqrt() * v - R(2).sqrt() * u, R(2).sqrt() * u]


def tip(k, side):
    if k == "48":
        return [A, U][side]
    return proj(k, [D, A][side])[:2] if k == "24" else [corners[0][2].u, bk * side]


def raw(k, t, w):
    if k == "48":
        return w
    return [w[0], t * corners[int(k == "24")][1 if k == "24" else 2].v]


def solve(k, t, X, ws, regs=None):
    E = []
    F = []
    updates = []
    for idx, name in enumerate(["b", "a"] if k == "48" else [k]):
        f = int(k == "24")
        u, v, h = proj(name, plane(k, raw(k, t, X)))
        result, rec = graph(f, u, v, regs[idx] if regs else select(f, u, v), ws[idx])
        a, p, q = result
        F.append(a - h)
        if k == "48":
            l, m, n = frames[name]
            E.append(sub(add(mul(p, l), mul(q, m)), n))
        else:
            E.append([p + (R(3).sqrt() if f else -2)])
        updates.append(rec)
    if k == "48":
        row = sub(U, A)
        E.append([t * 0 + r for r in row])
        F.append(dot(sub(X, A), row) - t * dot(row, row))
    return E, F, updates


def predictor(k, t, X, ws, regs=None):
    E, F, updates = solve(k, t, X, ws, regs)
    dx = mul(-1, mv(inv(E), F))
    Y = add(X, dx)
    for idx, name in enumerate(["b", "a"] if k == "48" else [k]):
        a, b = mv(frames[name][:2], dx) if k == "48" else (dx[0], Z)
        ws[idx] = {key: mid(w + p * a + q * b) for key, (w, p, q) in updates[idx].items()}
    return list(map(mid, Y)), max(mag(z[0]) for z in dx)


def expand(ws):
    return [{a: J(q.coeffs()) for a, q in w.items()} for w in ws]


def predict(k, c, h, n, regs=None):
    deg(1)
    ws = [{}, {}]
    X = [J([a + (b - a) * c]) for a, b in zip(tip(k, 0), tip(k, 1))]
    if k != "48":
        X = X[:1]
    for _ in range(12):
        X, err = predictor(k, J([c]), X, ws, regs)
        if err < R("1e-56"):
            break
    else:
        raise Split("root", k, c)
    names = ["b", "a"] if k == "48" else [k]
    if regs is None:
        regs = [select(int(k == "24"), *proj(name, plane(k, raw(k, J([c]), X)))[:2]) for name in names]
    m = 1
    while m < n:
        m = min(n, 2 * m)
        deg(m)
        ws = expand(ws)
        X, err = predictor(k, J([c, h]), [J(x.coeffs()) for x in X], ws, regs)
    return X, ws, regs


def certify(k, c, h, X, ws, regs, ref):
    t = TM(J([c, h]))
    E, F, rec = solve(k, t, list(map(TM, X)), ws, regs)
    if not ref:
        ref.extend(inv([[center(x).mid() for x in r] for r in E]))
    B = ref
    err = max(z.ub() for z in mv(B, F))
    radius = 4 * err + R("1e-60")
    broad = max(R("1e-31"), h * R("1e-12")).mid()
    check(radius < broad / 20, "tube residual", radius)
    Y = [TM(x, broad) for x in X]
    A, _, rec = solve(k, t, Y, ws, regs)
    factor = max(
        sum((z - int(i == j)).ub() for j, z in enumerate(row)) for i, row in enumerate(mm(B, A))
    )
    check(factor < R(".5"), "krawczyk", factor)
    assert err + radius * factor < radius
    return t, [TM(x, radius) for x in X], rec, factor, broad


def backend(d, sp, co, sha, start):
    init(d, sp, co)
    if sys.argv[1] == "--arb":
        sys.argv.pop(1)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=min(18, os.cpu_count() or 1))
    parser.add_argument(
        "--verify",
        action="store_true",
        help="recompute all panels and compare deterministic proof fields without writing",
    )
    opts = parser.parse_args()
    if not 1 <= opts.workers <= 18:
        parser.error("use 1 to 18 workers")
    run(sha, start, opts)


def axis(k):
    return k in ("24", "2", "8")


def choices(name, u, v):
    f = int(axis(name))
    ret = []
    for i, m in enumerate(corners[f]):
        dx, dy = u - m.u, v - m.v
        d = dx * dx + dy * dy
        q = d.eval(sym(O / 2))
        check(q > 0, "radial range")
        lo, hi = 0, 0
        for b in knots:
            r = (2 * b).exp()
            lo += int(q > r)
            hi += int(not q < r)
        if lo < 8:
            check(not ret and hi - lo <= 1, "split knots")
            ret = [(i, j) if j < 8 else (-1, 8) for j in range(lo, hi + 1)]
    return ret or [(-1, 8)]


def check_charts(f, u, v, rec):
    # Every local solution is in the component of the scalar uniqueness
    # interval containing zero. These intervals have connected union.
    z = sym(O / 2)
    for (k, sg), (w, _, _) in rec.items():
        m = corners[f][k]
        du, dv = u.eval(z) - m.u, sg * v.eval(z) - m.v
        q = w.eval(z).union(Z)
        x, y = m.xu * du + m.xv * dv - m.ax * q, m.yu * du + m.yv * dv - m.ay * q
        check(x > 0 and x * x + y * y > 0, "chart orientation")
        _, a, b = pilot.Polar.__call__(m.W, x, y)
        check(abs(a * m.ax + b * m.ay) < 1, "auxiliary join")


def base(name, u, v, reg, ws=None, second=True):
    f = int(axis(name))
    if ws is None or (reg[1] >= 7 and len(ws) < 5):
        # Newton predictors for the independent chart equations only.
        n = N
        ws = {}
        schedule = [1] * 6
        while schedule[-1] < n:
            schedule.append(min(n, schedule[-1] * 2))
        for m in schedule:
            deg(m)
            _, upd = graph(f, J(u.p.coeffs()), J(v.p.coeffs()), reg, expand([ws])[0])
            ws = {key: mid(w) for key, (w, p, q) in upd.items()}
    H, upd = graph(f, u, v, reg, ws, second)
    check_charts(f, u, v, upd)
    return H


def direction(k):
    if k == "12":
        return [[Z], [Z], [O]]
    if k == "24":
        return tr([unit(cross([O, Z, Z], sub(A, D)))])
    d = unit(sub(U, A))
    b = unit(cross(d, [Z, O, Z]))
    return tr([b, cross(d, b)])


def tangents(k, G, graphs):
    # Use the derivative of the *same* G, including its gap term. The
    # reduction of the disk radius pays Cauchy for differentiation once.
    V = [x.shrink(1) for x in G]
    signed = []
    for a, (q, _) in graphs.items():
        u, v, h = mv(frames[a], V)
        if k == "48":
            pv = q.shrink()
            pu = (h - pv * v) / u
        else:
            pu = q.shrink()
            pv = (h - pu * u) / v
        n = unit([-pu, -pv, TM(O)])
        n = mv(tr(frames[a]), n)
        signed.append(mul(-1 if a == "a" else 1, n))
    if k == "48":
        S = add(add(*signed[:2]), signed[2])
        dots = [dot(signed[0], n) + O / 2 for n in signed[1:]]
        return S, dots
    return [], [signed[0][0] + (-O / 2 if k == "12" else O / 2)]


def hull(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        return {k: hull(t, y[k]) for k, t in x.items()}
    if isinstance(x, (tuple, list)):
        assert len(x) == len(y)
        return [hull(a, b) for a, b in zip(x, y)]
    return x.union(y)


def knot_guard(c, h, name, foot):
    u, v = foot
    opts = choices(name, u, v)
    if len(opts) > 1 and h > min((c if name != "12" else O), 1 - c) * R(".00009"):
        i, j = opts[0]
        m = corners[int(axis(name))][i]
        a, b = u - m.u, v - m.v
        p = P((a.p * a.p + b.p * b.p).coeffs())
        target = (2 * knots[j]).exp()
        z = Z
        for _ in range(4):
            z = (z - (p(z) - target) / p.derivative()(z)).mid()
        raise Split("knot", float(z))
    return opts


def candidates(k, c, h, n):
    # All incident original and shifted projections. Test one joint real
    # contraction neighborhood for every admissible original formula.
    X, ww, reg = predict(k, c, h, n)
    names = ["b", "a"] if k == "48" else [k]
    t = TM(J([c, h]))
    broad = max(R("1e-31"), h * R("1e-12")).mid()
    tube = plane(k, raw(k, t, [TM(x, broad / 2) for x in X]))
    opts = [knot_guard(c, h, a, proj(a, tube)[:2]) for a in names]
    check(all(r in op for r, op in zip(reg, opts)), "selection")
    if any(len(o) > 1 for o in opts):
        check(h < min(c if k != "12" else O, 1 - c) * R(".00012"), "knot slab")
    ref = []
    for rs in itertools.product(*opts):
        if list(rs) == reg:
            Y, ws = X, ww
        else:
            Y, ws, _ = predict(k, c, h, n, rs)
        tt, Q, rec, factor, sep = certify(k, c, h, Y, ws, rs, ref)
        assert sep == broad
        check(all(l1(a - b) < broad / 20 for a, b in zip(X, Y)), "joint predictor")
        B = plane(k, raw(k, tt, Q))
        for j, name in enumerate(names):
            check_charts(int(k == "24"), *proj(name, tube)[:2], rec[j])
        if k != "48":
            u, v, _ = proj(k, B)
            H = base(k, u, v, rs[0], ws[0])
            graphs = {k: (H[1], H[3])}
            yield B, graphs, tangents(k, B, graphs), Q, broad, factor, list(rs), {k: (u, v)}
        else:
            u, v, H = proj("2", B)
            for r2 in knot_guard(c, h, "2", (u, v)):
                H2 = base("2", u, v, r2)
                G = add(B, mul((H2[0] - H) / 3, frames["2"][2]))
                b, a = [proj(t, G)[:2] for t in names]
                opts2 = [knot_guard(c, h, "b", b), knot_guard(c, h, "a", a)]
                for rb, ra in itertools.product(*opts2):
                    graphs = {}
                    for j, (name, p, r) in enumerate(zip(names, (b, a), (rb, ra))):
                        # A fresh Newton correction at the shifted foot starts
                        # from the original chart root when available.
                        f = int(axis(name))
                        w = ws[j]
                        if r == rs[j]:
                            for _ in range(2):
                                _, z = graph(f, p[0].p, p[1].p, r, w)
                                w = {i: mid(x) for i, (x, _, _) in z.items()}
                        else:
                            w = None
                        V = base(name, *p, r, w)
                        graphs[name] = (V[2], V[5])
                    graphs = {"b": graphs["b"], "2": (H2[2], H2[5]), "a": graphs["a"]}
                    feet = {key: proj(key, B)[:2] for key in names}
                    feet.update({"2": (u, v), "b*": b, "a*": a})
                    yield (
                        G,
                        graphs,
                        tangents(k, G, graphs),
                        Q,
                        broad,
                        factor,
                        list(rs) + [r2, rb, ra],
                        feet,
                    )


def integral(x):
    # Normalized disk variable z, original t=c+3/4*h*z.
    d = R(2) / 3
    return sum(x.p[j] * d**j / (j + 1) for j in range(0, N, 2)) + sym(x.e)


def cast(x, h, j=0, shrink=False):
    z = R(2) / 3 if shrink else O / 2
    p = P(x.p.coeffs())
    for _ in range(j):
        p = p.derivative()
    r = []
    for l in range(4 - j + (1 if j else 0)):
        u = j + l
        a = p(sym(z)) + sym(x.e * math.factorial(u) * (3 if shrink else 2) ** u)
        r.append(a / (math.factorial(l) * (h * (R(".75") if shrink else O)) ** u))
        p = p.derivative()
    return r


def isolate(k, c, h, feet):
    rows = []
    for name, (a, b) in feet.items():
        check(b.eval(sym(O / 2)) > 0 or (name == "12" and b.eval(sym(O / 2), 1) > 0), "positive chart")
        if name in ("b", "a"):  # original X has its own, pre-shifted coordinates
            v = [cast(x, h, 1)[0] for x in (a, b)]
            check(dot(v, sub(proj(name, U)[:2], proj(name, A)[:2])) > 0, "X monotonicity")
        for i, m in enumerate(corners[int(axis(name[0]))]):
            x, y = a - m.u, b - m.v
            d = x * x + y * y
            dist = d.eval(sym(O / 2))
            check(dist > 0, "distance")
            if dist > R(".0043"):
                continue
            slope = d.eval(sym(O / 2), 1)
            idx = {"b": (2, 1), "a": (0, 1), "2": (1, 2), "24": (0, 1), "12": (-1, 2)}[name.rstrip("*")]
            check(i in idx and (1 - 2 * idx.index(i)) * slope > 0, "radial derivative")
            for j, knot in enumerate(knots):
                target = (2 * knot).exp()
                if dist.overlaps(target):
                    z = sym(O / 2)
                    for _ in range(7):
                        q = z.mid() - (d.eval(z.mid()) - target) / d.eval(z, 1)
                        if not z.overlaps(q):
                            break
                        z = z.intersection(q)
                    else:
                        check(z.rad() < R("1e-8"), "knot precision", z.rad())
                        rows.append((name, i, j, c + h * z))
    return rows


def package(k, c, h, data):
    G, F, (s, d), Q, broad, factor, regs, feet = data
    v = [x.shrink(1) / h for x in G]
    y = [x.shrink() for x in G]
    speed = norm(v)
    length = h * integral(speed)
    green = h * integral(det(y[1:], v[1:])) / 2 if k != "48" else Z
    area = []
    for a in F:
        q = proj(a, y)[:2]
        w = mv(frames[a][:2], v)
        area.append(h * integral(det(q, w)) / 2)
    roots = isolate(k, c, h, feet)
    jets = []
    for z in (-R(2) / 3, R(2) / 3):
        jets.append(
            [
                speed.eval(z),
                [
                    [q.eval(z), (P(q.p.coeffs()).derivative()(z) + sym(3 * q.e)) / (h * R(".75"))]
                    for q in d
                ],
            ]
        )
    L = [x.eval(-O / 2) for x in Q]
    H = [x.eval(O / 2) for x in Q]
    return (
        dict(
            **shape_data(k, G, F, h),
            angle_jets=jets,
            length=length,
            green=green,
            area=area,
            left=L,
            right=H,
            broad=broad,
            factor=factor,
            speed=speed.eval(sym(R(2) / 3)),
            p=[x.eval(sym(O / 2)) for x in G],
            V=[cast(x, h, 1) for x in G],
            g={a: [cast(x, h), cast(v, h)[:3]] for a, (x, v) in F.items()},
            signed=[cast(x, h, shrink=True) for x in s],
            angles=[cast(x, h, shrink=True) for x in d],
        ),
        roots,
        regs,
    )


def panel(k, c, h, n):
    data = None
    roots = []
    regs = []
    for cand in candidates(k, c, h, n):
        row, r, g = package(k, c, h, cand)
        data = row if data is None else hull(data, row)
        roots.extend(r)
        regs.append(g)
    check(data["length"].rad() < h * R("1e-16"), "length error", data["length"].rad() / h)
    check(data["speed"] > 0, "speed")
    for g in data["angles"]:
        check(mag(g[0]) < R("1e-12"), "rotation branch")
    for j, v in enumerate(data["angles"]):
        r = min(c if k != "12" else O, 1 - c)
        check(mag(v[2]) * r ** R("1.5") < R("2e-12"), "angle remainder", j, v[2])
    data.update(regs=regs, roots=roots, c=c, h=h)
    return data


def side(a):
    return -1 if a in ("a", "8") else 1


def chord(a):
    if a in ("12", "8"):
        return [Z, O]
    return sub(proj(a, U if a != "24" else A)[:2], proj(a, A if a != "24" else D)[:2])


def vertices(a):
    if a == "12":
        return [(corners[0][2].u, -bk), (corners[0][2].u, bk)]
    if a == "8":
        return [(Z, -corners[1][2].v), (Z, corners[1][2].v)]
    return [proj(a, x)[:2] for x in ([D, A] if a == "24" else [A, U])]


def deviation(d, v):
    z = dot(d, v)
    check(z > 0, "orientation")
    return (det(d, v) / z).atan()


def jder(x):
    return J([x[i] * i for i in range(1, x.prec)])


def derive(a, V, g):
    F = frames[a]
    u, v, h = mv(F, V)
    q, w = g
    if a in ("12", "24"):
        p = q
        q = (h - u * p) / v
        uv = (jder(p) - u * w) / v
        H = [[w, uv], [uv, (jder(q) - u * uv) / v]]
    else:
        p = (h - v * q) / u
        uv = (jder(q) - v * w) / u
        H = [[(jder(p) - v * uv) / u, uv], [uv, w]]
    return [p, q], H, [u, v, h]


def geometry(k, data):
    deg(4)
    G = data["p"]
    V = [J(x) for x in data["V"]]
    out = {}
    for a, g in data["g"].items():
        f = int(axis(a))
        p, _, L = derive(a, V, list(map(J, g)))
        vel = [t[0] for t in L[:2]]
        acc = [t[1] for t in L[:2]]
        jerk = [2 * t[2] for t in L[:2]]
        z = norm(vel)
        tau = mul(1 / z, vel)
        m = z / norm([x[0] for x in V])
        dev = deviation(chord(a), vel)
        check(abs(dev) < R(".06") and m > R(".98"), "deviation", a, dev, m)
        if a == "12":
            check(abs(R(5).sqrt() * vel[0] / vel[1]) < R(".131"), "mirror")
        if a == "24":
            check(vel[0] < 0, "24 decreasing")
        if k == "48":
            check(vel[0] * chord(a)[0] > 0 and abs(vel[1] / vel[0]) < 4, "inverse")
            if a == "2":
                check(vel[1] < 0, "plateau")
        x = proj(a, G)[:2]
        if a == "12":
            check(x[0] > corners[0][2].u or vel[0] < 0, "12 plateau")
        r = sub(x, [R(".30" if f else "-.04"), Z])
        support = side(a) * det(r, tau)
        radius = norm(r)
        check(support > R(".24") and radius < R(".45"), "star", radius, support)
        d = R(".14")
        caps = {}
        for i, o in enumerate(vertices(a)):
            y = sub(x, o)
            r = norm(y)
            check(r > 0, "r")
            d = d.min(r)
            if not r > R(".14"):
                ang = deviation(mul(1 - 2 * i, chord(a)), y)
                check(abs(ang) < R(".1"), "arm")
                caps[i] = [r, ang, dev]
        d = d.upper()
        kap = side(a) * det(vel, acc) / z**3
        dk = side(a) * (det(vel, jerk) / z**4 - 3 * det(vel, acc) * dot(vel, acc) / z**6)
        km = (-kap).max(Z)
        a0 = [v[0] for v in p]
        check(norm(a0) < R(".175" if f else ".11"), "p")
        a1 = [v[1] / z for v in p]
        a2 = [2 * v[2] / z**2 - v[1] * dot(vel, acc) / z**4 for v in p]
        check(
            norm(a1) * d ** R(".36") < R(".23")
            and norm(a2) * d ** R("1.36") < R(".11") + R(".23") * R(".028"),
            "Dp",
            a,
            norm(a1) * d ** R(".36"),
            norm(a2) * d ** R("1.36"),
        )
        record = dict(
            dev=abs(dev),
            support=support,
            radius=radius,
            slope=norm(a0),
            m=m,
            km=km * d ** R(".36"),
            kn=km * d,
            ka=abs(kap) * d,
            kp=abs(dk) * d**2,
            k36=abs(kap) * d ** R(".36"),
            kp136=abs(dk) * d ** R("1.36"),
        )
        for name, lim in zip(
            ("km", "kn", "ka", "kp", "k36", "kp136"),
            (
                (".11", ".025", ".028", ".016", ".13", ".1"),
                (".045", ".014", ".023", ".011", ".13", ".1"),
            )[f],
        ):
            check(record[name] < R(lim), "curvature", a, name, record[name])
        out[a] = [record, caps]
    return out


def op(A):
    a, b = tr(A)[0], tr(A)[-1]
    x = dot([mag(t) for t in a], [mag(t) for t in a])
    if len(A[0]) == 1:
        return x.sqrt()
    y = sum(mag(t) ** 2 for t in b)
    return ((x + y + ((x - y) ** 2 + 4 * mag(dot(a, b)) ** 2).sqrt()) / 2).sqrt()


def recovery(k, normals):
    R0 = direction(k)
    A = [mv(tr(R0), v) for v in normals]
    if k == "48":
        P2 = [
            [O / R(2).sqrt(), -O / R(2).sqrt(), Z],
            [O / R(6).sqrt(), O / R(6).sqrt(), -2 * O / R(6).sqrt()],
        ]
    else:
        P2 = [[O]]
    W = mm(P2, A)
    T = inv(W)
    rows = []
    for a in ["b", "2", "a"] if k == "48" else [k]:
        rows += mm(frames[a][:2], R0)
    return mm(rows, T), P2, W, T


@lru_cache(None)
def endB(k, i):
    names = ["b", "2", "a"] if k == "48" else [k]
    nn = []
    for a in names:
        f = int(axis(a))
        j = {"b": [2, 1], "a": [0, 1], "2": [1, 2], "12": [2, 2], "24": [0, 1]}[a][i]
        m = corners[f][j]
        p, q = m.gu, m.gv
        if k == "12" and not i:
            q = -q
        nn.append(mul(-1 if a == "a" else 1, mv(tr(frames[a]), unit([-p, -q, O]))))
    return recovery(k, nn)[0]


def transform(f, rate, n):
    out = []
    for j in range(n):
        check(f.prec > 0, "jet order")
        out.append(f[0])
        if j + 1 < n:
            f = jder(f) * rate
    return out


def derivative_ops(A, rate, n):
    vals = [[transform(v, rate, n) for v in row] for row in A]
    return [op([[t[j] for t in r] for r in vals]) for j in range(n)]


def trace(k, data, L, s0, s1):
    deg(4)
    V = [J(x) for x in data["V"]]
    speed = norm(V)
    ds = speed.integral()
    s0 = s0 + ds
    s1 = s1 - ds
    rho = s0 * s1 / L
    rate = rho / speed

    def restore(y):
        return J([P(x)(z) for x in y])

    z = data.get("z", sym(O))
    B, S, ell = [[[restore(y) for y in r] for r in mat] for mat in data["models"]]
    S = [mul(rho, row) for row in S]
    resid, inorm = data["inverse_residual"], data["inverse_norm"]
    out = dict(
        B=derivative_ops(B, rate, 4), S=derivative_ops(S, rate, 3), ell=derivative_ops(ell, rate, 4)
    )
    if s0[0] < s1[0]:
        r = L * s0 / s1
        i = 0
    else:
        r = L * s1 / s0
        i = 1
    if not r[0] > (-R(17)).exp():
        check(r[0] > 0, "r")
        b = endB(k, i)
        scale = r[0] ** R(".64")
        out["Bdiff"] = [op([[t[0] - s for t, s in zip(row, row0)] for row, row0 in zip(B, b)])] + out[
            "B"
        ][1:]
        out["ell_deep"] = out["ell"]
        out["S_deep"] = derivative_ops([mul((1 + r / L) ** 3, row) for row in S], rate, 3)
        for key in ("Bdiff", "ell_deep", "S_deep"):
            out[key] = [x / scale for x in out[key]]
    # The fixed orientation follows by continuity. At triple edges the two
    # rotations from b have opposite signs, giving the mean-free pair.
    angles = []
    for j, z in enumerate(data["angles"]):
        base = R(".5") if k == "12" else -R(".5")
        angles.append((J(z) + base).acos() - base.acos())
    if k == "48":
        a, b = angles
        angles = [a / R(2).sqrt(), (a + 2 * b) / R(6).sqrt()]
    angle = [transform(y / rho.sqrt(), rate, 4) for y in angles]
    return out, angle, resid, inorm


def guards_ok(k, traces):
    for key, values in traces.items():
        for i, (v, b) in enumerate(zip(values, guards[key])):
            check(v < R(b), "guard", k, key, i, v)


def trace_models(k, G, graphs):
    # B, ell and the shape divided by rho on the smaller disk.
    V = [x.shrink(1) for x in G]
    A = [x.shrink(2) for x in G]
    ns = []
    shape = []
    D = direction(k)
    for name, (q0, w0) in graphs.items():
        F = frames[name]
        Y = mv(F, V)
        u, v, h = Y
        q, w, qd = q0.shrink(), w0.shrink(), q0.shrink(1)
        if k != "48":
            u, v = v, u
        p = (h - q * v) / u
        du, dv, dh = mv(F, A)
        if k != "48":
            du, dv = dv, du
        pd = (dh - du * p - dv * q - v * qd) / u
        uv = (qd - v * w) / u
        uu = (pd - v * uv) / u
        H = [[uu, uv], [uv, w]]
        if k != "48":
            p, q = q, p
            H = [[w, uv], [uv, uu]]
        normal = unit([-p, -q, TM(O)])
        sig = -1 if name == "a" else 1
        ns.append(mul(sig, mv(tr(F), normal)))
        N0 = mul(side(name), cross(normal, unit(Y)))[:2]
        row = []
        for z in tr(mm(F, D)):
            b = sub(z[:2], mul(dot(z, normal), normal[:2]))
            row.append(-sig * dot(N0, mv(H, b)) * normal[2])
        shape.append(row)
    B, P2, W, T = recovery(k, ns)
    res = max(sum((t - int(i == j)).ub() for j, t in enumerate(row)) for i, row in enumerate(mm(W, T)))
    check(res < R(".01"), "inverse residual")
    S = mm(mm(P2, shape), T)
    ell = (
        mm([mul(R(3).rsqrt(), mv(tr(D), add(add(ns[0], ns[1]), ns[2])))], T) if k == "48" else [[TM(Z)]]
    )
    return B, S, ell, res, sum(t.ub() ** 2 for row in T for t in row).sqrt()


def packed_model(q, h, n, order):
    # Model in z = 2(t-c)/h. Store a low polynomial with derivative-wise
    # interval tails, including every omitted coefficient.
    p = P(q.p.coeffs())
    out = []
    for i in range(order):
        v = [
            x * (R(2) / 3) ** j / (R(".75") * h) ** i / math.factorial(i)
            for j, x in enumerate(p.coeffs())
        ]
        e = q.e * 3**i / (R(".75") * h) ** i + sum(map(abs, v[n:]), Z)
        out.append(([v[0] + sym(e) if v else sym(e)] + v[1:n] + [Z] * n)[:n])
        p = p.derivative()
    return out


def shape_data(k, G, F, h):
    B, S, ell, r, m = trace_models(k, G, F)
    return dict(
        models=[
            [[packed_model(q, h, 7, n) for q in row] for row in mat]
            for n, mat in ((4, B), (3, S), (4, ell))
        ],
        inverse_residual=r,
        inverse_norm=m,
    )


def encode(x):
    if isinstance(x, R):
        assert x.is_finite()
        return tuple(map(int, (*x.mid().man_exp(), *x.rad().man_exp())))
    if isinstance(x, dict):
        return {k: encode(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [encode(t) for t in x]
    return x


def decode(x):
    if isinstance(x, tuple):
        return R(x[:2], x[2:])
    if isinstance(x, list):
        return [decode(t) for t in x]
    if isinstance(x, dict):
        return {k: decode(v) for k, v in x.items()}
    return x


def compress(x):
    return zlib.compress(marshal.dumps(encode(x)), 1)


def decompress(x):
    return decode(marshal.loads(zlib.decompress(x)))


END = 51


def jobs():
    for k in ["48", "24", "12"]:
        for i in range(1, END + 1):
            for side in [1] if k == "12" else [0, 1]:
                j = i
                # Each shell is partitioned exactly by integer nodes.
                count = 22 if j < 5 else (20 if j < 13 else 16)
                if j == 1:
                    count = 40
                for l in range(count):
                    u = (count + l) * 2.0 ** (-j - 1) / count
                    v = (count + l + 1) * 2.0 ** (-j - 1) / count
                    # Store dyadic offsets from the near tip, never 1-float.
                    yield (k, side, u, v, 32)
        if k == "12":
            for l in range(48):
                yield (k, 0, l / 96, (l + 1) / 96, 32)


def execute(job):
    k, side, a, b, n = job
    a, b = R(a), R(b)
    if side:
        a, b = 1 - b, 1 - a
    count = [0]
    splits = {}

    def visit(a, b, depth):
        count[0] += 1
        if count[0] > 120 or depth > 17:
            raise RuntimeError(("exhausted", job, splits))
        h = b - a
        c = (a + b) / 2
        try:
            data = panel(k, c, h, n)
            data["geo"] = geometry(k, data)
            return [data]
        except (Split, pilot.Split) as exc:
            reason = str(exc.args[0]) if exc.args else "polar"
            splits[reason] = splits.get(reason, 0) + 1
            if depth >= 12:
                raise RuntimeError(("rejected", job, c, h, exc.args)) from exc
            cuts = [a, c, b]
            if reason == "knot":
                t = c + h * R(exc.args[1])
                e = (1 - c if k == "12" else min(c, 1 - c)) * R(2**-16)
                small = [y.mid() for y in (t - e, t + e) if y > a + h / 200 and y < b - h / 200]
                if small:
                    cuts = [a, *small, b]
            return [q for x, y in zip(cuts, cuts[1:]) for q in visit(x, y, depth + 1)]

    try:
        data = visit(a, b, 0)
        return k, compress(data), splits
    except Exception:
        import traceback

        return k, None, (job, traceback.format_exc())


def generation(jobs, workers, verbose=True):
    start = time.perf_counter()
    allrows = {k: [] for k in ("12", "24", "48")}
    failures = []
    splits = {}
    with get_context("fork").Pool(workers) as pool:
        for i, (k, b, info) in enumerate(pool.imap_unordered(execute, jobs)):
            if b is None:
                failures.append(info)
                if len(failures) < 5:
                    print("FAIL", info, flush=True)
            else:
                allrows[k].append(b)
                for r, v in info.items():
                    splits[r] = splits.get(r, 0) + v
            if verbose and i % 200 == 0:
                print(
                    i,
                    len(jobs),
                    round(time.perf_counter() - start, 2),
                    splits,
                    len(failures),
                    flush=True,
                )
    return allrows, splits, failures, time.perf_counter() - start


# Terminal panels. d is the unsigned distance in the branch parameter;
# local variable z is the relative displacement d -> d(1+z).
def endpoint():
    return R((1, -END - 1))


@lru_cache(None)
def scaled(m):
    # W(d*x,d*y)/d^nu. Split logs before taking the hull in d. Retain
    # the leading fractional power exactly rather than enclosing it in [0,1].
    data = []
    D = endpoint()
    for (a, b, p, q, c, e, k), v in m.W.data:
        for j in range(p + 1):
            if (a, b) == (0, 1):
                assert p == 0
                w = O
            else:
                s = a + (b - 1) * nu
                assert s > 0 and -s * D.log() > p - j
                w = Z.union(D**s * D.log() ** (p - j)) * math.comb(p, j)
            data.append(((a, b, j, q, c, e, k), v * w))
    keys = sorted(set(row[:3] for row, v in data))
    cols = sorted(set(row[3:] for row, v in data))
    w = Polar.__new__(Polar)
    w.rad = [(a + b * nu, p) for a, b, p in keys]
    w.ang = [(q, c + e * nu, k) for q, c, e, k in cols]
    w.keys = [(c, e) for q, c, e, k in cols]
    w.A = M(len(keys), len(cols))
    for key, v in data:
        i, j = keys.index(key[:3]), cols.index(key[3:])
        w.A[i, j] += v
    return w


def germ(m, foot, w, lam, second):
    u, v = foot
    x = m.xu * u + m.xv * v - m.ax * lam * w
    y = m.yu * u + m.yv * v - m.ay * lam * w
    check(x[0] > 0, "terminal chart")
    vals = scaled(m).fields(x, y, second)
    val, p, q = vals[:3]
    den = 1 + lam * (m.ax * p + m.ay * q)
    a, b = (m.xu * p + m.yu * q) / den, (m.xv * p + m.yv * q) / den
    if second:

        def square(x, y):
            c, d, e = vals[3:]
            return m.ic * (c * x * x + 2 * d * x * y + e * y * y) / den

        h11 = square(m.xu - lam * a * m.ax, m.yu - lam * a * m.ay)
        h22 = square(m.xv - lam * b * m.ax, m.yv - lam * b * m.ay)
        return val, m.ic * a, m.ic * b, h11, h22
    return val, abs(p[0]) + abs(q[0])


def included(fcn, n):
    box = [J([sym(R(3))] * 5) for _ in range(n)]
    for j in range(4):
        W = fcn(box)
        if j == 0:
            assert all(abs(t[i]) < 3 for t in W for i in range(5))
        box = [J([a[i].intersection(b[i]) for i in range(5)]) for a, b in zip(box, W)]
    return box


def terminal(k, i):
    deg(5)
    delta = endpoint()
    d = Z.union(delta)
    lam = Z.union(delta ** (nu - 1))
    sg = 1 - 2 * i
    names = ["b", "2", "a"] if k == "48" else [k]
    names0 = ["b", "a"] if k == "48" else [k]
    o = plane(k, tip(k, i))
    m = {
        a: corners[int(axis(a))][
            {"b": [2, 1], "a": [0, 1], "2": [1, 2], "12": [2, 2], "24": [0, 1]}[a][i]
        ]
        for a in names
    }
    L = {
        a: sub(add(mul(m[a].gu, frames[a][0]), mul(m[a].gv, frames[a][1])), frames[a][2]) for a in names
    }
    if k == "48":
        E = [L["b"], L["a"], sub(U, A)]
        b = [Z, Z, sg * dot(E[2], E[2])]
    else:
        E = [L[k], [O, Z, Z], frames[k][1]]
        b = [Z, Z, sg * (bk if k == "12" else corners[1][1].v)]
    B = inv(E)
    T = mv(B, b)
    if k == "48":
        assert dot(T, L["2"]).contains(0)  # exact ray identity of P4-C
    assert norm(T) < 1
    line = mul(J([1, 1]), T)

    def offset(w):
        rhs = [-m[a].ic * z for a, z in zip(names0, w)]
        return mv(B, rhs + [J([0])] * (3 - len(rhs)))

    def mapping(w):
        Y = offset(w)
        X = add(line, mul(lam, Y))
        vals = []
        for a, z in zip(names0, w):
            F = frames[a]
            value, p = germ(m[a], mv(F[:2], X), z, lam, False)
            assert p < 5
            vals.append(value)
        return vals

    assert max(sum(map(abs, r)) for r in B) < 10
    for a in names:
        t = m[a]
        assert abs(t.ax) + abs(t.ay) < 1
        assert max(abs(t.xu) + abs(t.xv), abs(t.yu) + abs(t.yv)) < 2
    assert 5 * (2 * 2 * 10 * 2 + 1) * lam < R(".001")
    w = included(mapping, len(names0))
    Y = offset(w)
    X = add(line, mul(lam, Y))

    def graph_at(a, x):
        foot = mv(frames[a][:2], x)

        def phi(q):
            val, p = germ(m[a], foot, q[0], lam, False)
            assert p < 5
            return [val]

        (t,) = included(phi, 1)
        return germ(m[a], foot, t, lam, True)

    if k == "48":
        g = graph_at("2", X)
        gap = dot(L["2"], Y) + m["2"].ic * g[0]
        Z1 = add(Y, mul(gap / 3, frames["2"][2]))
    else:
        Z1 = Y
    path = add(line, mul(lam, Z1))
    J0 = add([J([v]) for v in T], mul(lam, list(map(jder, Y))))
    dv = list(map(jder, Z1))
    V = add([J([v]) for v in T], mul(lam, dv))
    speed = norm(V)
    s = speed[0] + speed.integral()
    sbar = s[0]
    assert sbar > R(".25") and sbar < 1 and delta * norm(J0)[0] < R("1e-15")
    length = delta * sbar
    l = R(".415").union(R(".592"))
    rho = s * (1 - s * d / l)
    r = s / (1 - s * d / l)
    rate = rho / speed
    P0 = []
    P1 = []
    sc = []
    geo = {}
    areas = []
    for a in names:
        F = frames[a]
        f = int(axis(a))
        p, q = m[a].gu, m[a].gv
        u, v, h = mv(F, V)
        vel = [sg * u[0], sg * v[0]]
        z = norm(vel)
        cp = chord(a)
        dev = deviation(cp, vel)
        assert abs(dev) < R(".06") and z > R(".98") * sbar
        if k == "48":
            assert cp[0] * vel[0] > 0 and abs(vel[1] / vel[0]) < 4
            if a == "a" and i == 0:
                assert dot(F[1], [t[0] for t in path]) > 0 and dot(F[1], [t[0] for t in X]) > 0
            if a == "2":
                assert vel[1] < 0
        else:
            assert vel[0] < 0
            if k == "12":
                assert abs(R(5).sqrt() * vel[0] / vel[1]) < R(".131")
        xy = proj(a, o)[:2]
        ss = mv(F[:2], [t[0] for t in path])
        arm = deviation(mul(sg, cp), ss)
        x = add(xy, mul(d, ss))
        areas.append(length * det(x, vel) / (2 * sbar))
        radius = norm(ss)
        rel = sub(x, [R(".30" if f else "-.04"), Z])
        dist = norm(rel)
        sup = side(a) * det(rel, vel) / z
        assert dist < R(".45") and sup > R(".24")
        a1, a2 = mv(F[:2], dv)
        acc = [a1[1], a2[1]]
        jerk = [2 * sg * a1[2], 2 * sg * a2[2]]
        ka = side(a) * det(vel, acc) / z**3
        dk = side(a) * (det(vel, jerk) / z**4 - 3 * lam * det(vel, acc) * dot(vel, acc) / z**6)
        km = (-ka).max(Z)
        frac = delta ** (nu - R("1.64"))
        val = graph_at(a, path)
        if k == "48":
            q1 = val[2]
            p1 = (-dot(L[a], dv) - v * q1) / u
            Hvv = val[4]
            Huv = (jder(q1) - v * Hvv) / u
            Huu = (jder(p1) - v * Huv) / u
        else:
            p1 = val[1]
            q1 = val[2]
            Huu = val[3]
            Huv = (jder(p1) - u * Huu) / v
            Hvv = (jder(q1) - u * Huv) / v
        H = [[Huu, Huv], [Huv, Hvv]]
        n0 = [-p, -q, O]
        n1 = [-p1, -q1, J([0])]
        n = add([J([t]) for t in n0], mul(lam, n1))
        len0 = norm(n0)
        len1 = norm(n)
        diff = dot(add(n, n0), n1) / (len0 + len1)
        normal = unit(n)
        correction = mul(1 / len1, sub(n1, mul(diff, unit(n0))))
        bsign = -1 if a == "a" else 1
        P0.append(mul(bsign, mv(tr(F), normal)))
        P1.append(mul(bsign, mv(tr(F), correction)))
        N0 = mul(sg * side(a), cross(normal, unit([u, v, h])))[:2]
        row = []
        for t in tr(mm(F, direction(k))):
            w = sub(t[:2], mul(dot(t, normal), normal[:2]))
            row.append(-bsign * dot(N0, mv(H, w)) * normal[2] * rho)
        sc.append(row)
        slope = norm([n[0][0], n[1][0]])
        assert slope < R(".175" if f else ".11")
        v1 = norm([p1[1], q1[1]]) / z
        v2 = norm([2 * b[2] / z**2 - sg * lam * b[1] * dot(vel, acc) / z**4 for b in (p1, q1)])
        assert v1 * frac * radius ** R(".36") < R(".23")
        assert v2 * frac * radius ** R("1.36") < R(".11644")
        record = dict(
            dev=abs(dev),
            support=sup,
            radius=dist,
            slope=slope,
            m=z / sbar,
            km=km * frac * radius ** R(".36"),
            kn=km * lam * radius,
            ka=abs(ka) * lam * radius,
            kp=abs(dk) * lam * radius**2,
            k36=abs(ka) * frac * radius ** R(".36"),
            kp136=abs(dk) * frac * radius ** R("1.36"),
        )
        geo[a] = [record, {i: [d * radius, arm, dev]}]
    b, P2, W, I = recovery(k, P0)
    lim = endB(k, i)
    diff = mm(mm(mm(lim, P2), mm(P1, direction(k))), I)  # negative of difference / lambda
    shape = mm(mm(P2, sc), I)
    fac = frac / r[0] ** R(".64")
    tb = derivative_ops(diff, rate, 4)
    ts = derivative_ops(shape, rate, 3)
    deep = derivative_ops([mul((1 + d * r / l) ** 3, row) for row in shape], rate, 3)
    invnorm = op([[z[0] for z in row] for row in I])
    res = max(
        sum(mag(t[0] - int(l1 == j)) for j, t in enumerate(row)) for l1, row in enumerate(mm(W, I))
    )
    assert res < R(".01")
    bfull = [op(lim) + lam * tb[0]] + [lam * v for v in tb[1:]]
    out = dict(B=bfull, Bdiff=mul(fac, tb), S=mul(lam, ts), S_deep=mul(fac, deep))
    if k == "48":
        # P4-C §1.2 gives the signed normal imbalance 93 E on the .1 disk.
        # Bound (rho d_s)^j, j<=3, using |rho_s|<=1 and |rho rho_ss|<=1.
        ib = derivative_ops(I, rate, 4)
        E = 93 * (length ** R("2.86") + R("1e-48") * length ** R("1.26"))
        e = [
            E * sum(math.comb(j, h) * ib[j - h] * [1, 10, 210, 6620][h] for h in range(j + 1))
            for j in range(4)
        ]
        out.update(ell_deep=e, ell=e)
    guards_ok(k, out)
    X0 = add(o, mul(delta, add(T, mul(delta ** (nu - 1), [x[0] for x in Y]))))
    root = X0 if k == "48" else [proj(k, X0)[0]]
    green = (
        Z
        if k == "48"
        else sg * delta * det(add(o[1:], mul(d, [x[0] for x in path[1:]])), [x[0] for x in V[1:]]) / 2
    )
    return dict(
        length=length, root=root, geo=geo, area=areas, green=green, trace=out, res=res, inorm=invnorm
    )


def prepare(k, rows):
    cells = sorted([t for block in rows for t in decompress(block)], key=lambda t: t["c"])
    a = None if k == "12" else terminal(k, 0)
    b = terminal(k, 1)
    t = Z if a is None else endpoint()
    last = None if a is None else a["root"]
    left = Z if a is None else a["length"]
    roots = {}
    worst = Z
    for p in cells:
        assert p["c"] - p["h"] / 2 == t
        if last is not None:
            ratio = max(mag(x - y) for x, y in zip(last, p["left"])) / p["broad"]
            assert ratio < R(".2"), (k, t, ratio)
            worst = worst.max(ratio)
        last = p["right"]
        t = p["c"] + p["h"] / 2
        p["pre"] = left
        left += p["length"]
        for name, i, j, r in p["roots"]:
            key = f"{name}/{i}/{j}"
            roots[key] = roots.get(key, r).union(r)
    assert t == 1 - endpoint()
    ratio = max(mag(x - y) for x, y in zip(last, b["root"])) / cells[-1]["broad"]
    assert ratio < R(".2"), (k, t, ratio)
    worst = worst.max(ratio)
    left += b["length"]
    right = b["length"]
    for p in reversed(cells):
        p["post"] = right
        right += p["length"]
        if not a:
            p["pre"] += left
    if a:
        right += a["length"]
    assert right.overlaps(left)
    length = left.intersection(right) * (1 if a else 2)
    assert R(".415") < length < R(".592") and length.rad() < R("1e-17")
    assert len(roots) == {"12": 8, "24": 16, "48": 80}[k], (k, len(roots))
    assert all(r.rad() < R("1e-15") for r in roots.values())
    for name in set(x.rsplit("/", 1)[0] for x in roots):
        r = [roots[name + "/" + str(j)] for j in range(8)]
        assert all(a < b for a, b in zip(r, r[1:])) or all(a > b for a, b in zip(r, r[1:]))
    terms = [a, b] if a else [b]
    for arm in terms[0]["geo"]:
        ax = unit(chord(arm))
        for index, tip0 in enumerate([a, b]):
            if tip0 is None:
                continue
            par = tip0["length"] * R(".96").union(O)
            perp = par * tip0["geo"][arm][1][index][1].tan()
            for p in cells if index == 0 else reversed(cells):
                caps = p["geo"][arm][1]
                if index not in caps:
                    break
                orig = perp / par
                vel = mv(frames[arm][:2], [v[0] for v in p["V"]])
                par += p["h"] * dot(ax, vel)
                perp += p["h"] * det(ax, vel)
                caps[index][1] = caps[index][1].intersection(orig.union(perp / par).atan())
    print(k, len(cells), len(roots), length, "join", float(worst), flush=True)
    return cells, terms, length, worst, roots


def stats_one(k, p, L):
    pre, post = p["pre"], p["post"]

    def rec(a, b, dep):
        p["z"] = a.union(b)
        s0 = pre + p["h"] * (1 + p["z"]) / 2 * p["speed"]
        s1 = post + p["h"] * (1 - p["z"]) / 2 * p["speed"]
        v, _, _, _ = trace(k, p, L, s0, s1)
        try:
            guards_ok(k, v)
        except Split:
            if dep > 8:
                raise
            d = (a + b) / 2
            x = rec(a, d, dep + 1)
            r = rec(d, b, dep + 1)
            for key, t in r.items():
                if key in x:
                    x[key] = hull(x[key], t)
                else:
                    x[key] = t
            return x
        return v

    d = rec(-O, O, 0)
    x0 = (pre / (post + p["length"])).log()
    x1 = ((pre + p["length"]) / post).log()
    p["z"] = sym(O)
    _, y, _, _ = trace(k, p, L, pre + Z.union(p["length"]), post + Z.union(p["length"]))
    return d, y, x0, x1


def axis_panel(a, b):
    h = b - a
    c = (a + b) / 2
    deg(20)
    v0 = corners[1][2].v
    u = TM(Z)
    v = TM(J([v0 * c, v0 * h]))
    r = Z
    for reg in choices("8", u, v):
        p = base("8", u, v, reg, None, False)[1]
        d = (v0 * (1 - a)).min(R(".14"))
        vals = [mag(p.eval(sym(O / 2), j)) / (h * v0) ** j for j in range(3)]
        check(
            vals[0] < R(".175")
            and vals[1] * d ** R(".36") < R(".23")
            and vals[2] * d ** R("1.36") < R(".11644"),
            "axis",
        )
        r = r.max(vals[0])
    return r


def axis_full():
    m = corners[1][2]
    lim = m.v
    assert lim > R(".159") and corners[1][1].u > R(".45")
    deg(5)
    lam = Z.union(endpoint() ** (nu - 1))

    def ev(q):
        z, p = germ(m, [J([0]), J([-lim, -lim])], q[0], lam, False)
        assert p < 5
        return [z]

    q = included(ev, 1)[0]
    _, p, _, _, _ = germ(m, [J([0]), J([-lim, -lim])], q, lam, True)
    maximum = mag(m.gu + lam * p[0])
    assert maximum < R(".175")
    assert mag(p[1]) * endpoint() ** (nu - R("1.64")) / lim ** R(".64") < R(".23")
    assert 2 * mag(p[2]) * endpoint() ** (nu - R("1.64")) / lim ** R(".64") < R(".11644")
    points = [1 - kn.exp() / lim for kn in knots]
    assert all(0 < t < 1 - endpoint() for t in points)

    def visit(a, b, j):
        if j > 18:
            raise RuntimeError("e8 budget")
        try:
            return [(a, b, axis_panel(a, b))]
        except (Split, pilot.Split):
            mid = (a + b) / 2
            return visit(a, mid, j + 1) + visit(mid, b, j + 1)

    rows = []
    for i in range(END + 1):
        a = 1 - R((1, -i))
        b = 1 - R((1, -i - 1))
        n = 24 if i < 4 else 12
        for j in range(n):
            rows.extend(visit((a + (b - a) * j / n).mid(), (a + (b - a) * (j + 1) / n).mid(), 0))
    assert rows[0][0] == 0 and rows[-1][1] == 1 - endpoint()
    assert all(x[1] == y[0] for x, y in zip(rows, rows[1:]))
    return dict(
        length=2 * lim, rows=rows, knots=points, maximum=max([maximum] + [v for _, _, v in rows])
    )


def chord_proof():
    r = R
    lo, hi = R(".31"), R(".6")
    for x, a, b in zip([ak, bk, si], [".63989", ".29294", ".40804"], [".63990", ".29295", ".40805"]):
        assert R(a) < x < R(b)
    for f in (0, 1):
        v = [[m.u, m.v] for m in corners[f]]
        v.extend([(x, -y) for x, y in v[:0:-1]])
        for i in range(5):
            u, w = sub(v[i - 1], v[i]), sub(v[(i + 1) % 5], v[i])
            assert lo < norm(w) < hi
            assert dot(unit(u), unit(w)) < R("1.80").cos()
            e = v[i], v[(i + 1) % 5]
            h = v[(i + 2) % 5], v[(i + 3) % 5]

            def away(e, h):
                x = unit(sub(*e))
                a, b = [det(x, sub(p, e[0])) for p in h]
                return (
                    a * b > 0
                    and min(mag(a), mag(b)) > R(".29")
                    and abs(a) > R(".29")
                    and abs(b) > R(".29")
                )

            assert away(e, h) or away(h, e)
    assert r(".30") * r(".06").tan() < r(".019")
    assert r("1.49") + r("1.4") * r(".12").sin() < r("1.30") ** 2
    assert r(".12").cos() > r(".96") and r(".98") * r(".12").cos() * r("1.05") > 1
    assert r(".45") * r(".55").sin() < r(".24")
    assert min(2 * bk, norm(sub(D, A)), norm(sub(U, A))) > r(".415")
    assert 2 * bk * (1 + r(".131") ** 2).sqrt() < r(".592")
    assert r(".5") / r(".98") / r(".06").cos() < r(".592")
    assert r(".592") / 4 / r(".14") < r("1.06")
    p, k, kp = r(".175"), r(".028"), r(".016")
    H = r(".23") * r(".14") ** r(".64")
    d = r(".11") * r(".14") ** r(".64") + k * H
    a = p * (H + p * k)
    b = 2 * p * H + p * p * k
    assert (H + p * k) ** 2 + 4 * p * p * H * H < 2 * H * H
    b2 = 2 * H * H + 2 * p * d + p * (2 * H * k + p * (kp + k * k)) + b * b
    assert r("1.06") * a < r(".02") and r("1.06") * b < r(".03")
    assert r("1.06") * b * (1 + r("1.06") * a) + r("1.06") ** 2 * b2 < r(".06")
    w = r("2.4048") ** 2 / 4
    assert 1 - w / 2 > 0 and sum((-w) ** j / math.factorial(j) ** 2 for j in range(10)) > 0
    assert pi * r("2.4048") ** 2 > r(".305") * 59 and pi * r("2.4048") ** 2 > r(".44") * 41


def cap_guard(rows):
    axis8 = [[Z.union(R(".14")), Z, Z]]
    caps = {("8", 1): axis8}
    for k, seq in rows.items():
        for cell in seq:
            for a, (_, cc) in cell["geo"].items():
                for i, line in cc.items():
                    caps.setdefault((a, i), []).append(line)
    ans = {}
    for f, arms in enumerate(
        [
            [("a", 0, "a", 0), ("a", 1, "b", 1), ("b", 0, "12", 1)],
            [("24", 0, "24", 0), ("24", 1, "2", 0), ("2", 1, "8", 1)],
        ]
    ):
        for tip, (a, i, b, j) in enumerate(arms):
            left = mul(1 - 2 * i, chord(a))
            right = mul(1 - 2 * j, chord(b))
            if a == b:
                left[1] = -left[1]
            base = R.atan2(det(left, right), dot(left, right))
            count = 0
            unions = None
            for r, x, t in caps[a, i]:
                if a == b:
                    x, t = -x, -t
                for s, y, u in caps[b, j]:
                    if not r.overlaps(s):
                        continue
                    om = abs(base + y - x)
                    line = abs(base + u - t)
                    assert O * 5 / 3 < om < 2 and O * 5 / 3 - 1 < line < pi
                    angle = (pi - line).min(line)
                    vals = [om, pi / om, angle / om]
                    assert vals[1] > R("1.63" if f else "1.595") and vals[2] > R(".55"), (
                        f,
                        tip,
                        om,
                        vals,
                    )
                    unions = vals if unions is None else hull(unions, vals)
                    count += 1
            assert count
            ans[f"F{f + 1}/{tip}"] = unions + [count]
    return ans


def edge_jets(k, p, L, i):
    deg(2)
    v, ys = p["angle_jets"][i]
    a = p["pre"] + i * p["length"]
    b = p["post"] + (1 - i) * p["length"]
    rho = a * b / L
    w = J([rho, rho * (b - a) / L]).sqrt()
    base = R(".5" if k == "12" else "-.5")
    y = [((J([z + base, q * rho / v])).acos() - base.acos()) / w for z, q in ys]
    if k == "48":
        a, b = y
        y = [a / R(2).sqrt(), (a + 2 * b) / R(6).sqrt()]
    return [[z[0], z[1]] for z in y]


def hermite_edges(k, ps, L):
    guards = {}
    bands = []
    m = 2 if k == "48" else 1
    z0 = [[Z, Z] for _ in range(m)]
    tail = [[sym(R("1e-37"))] * 3 for _ in range(m)]
    tail_node = [t[:2] for t in tail]
    for p in ps:
        v, y, x0, x1 = stats_one(k, p, L)
        ua, ub = [edge_jets(k, p, L, i) for i in range(2)]
        assert x1 > x0 and max(mag(x1), mag(x0)) < 38
        if bands:
            assert x0.overlaps(bands[-1][1])
            for t, u in zip(ua, bands[-1][-1]):
                assert t[0].overlaps(u[0]) and t[1].overlaps(u[1]), (k, x0, t, u)
        bands.append([x0, x1, y, ua, ub])
        for key, val in v.items():
            guards[key] = [mag(a).max(mag(b)) for a, b in zip(val, guards.get(key, val))]
    if k != "12":
        assert bands[0][0] < -35
        bands.insert(0, [-R(38), bands[0][0], tail, z0, tail_node])
    else:
        assert bands[0][0].contains(0)
    assert bands[-1][1] > 35
    bands.append([bands[-1][1], R(38), tail, tail_node, z0])
    return guards, bands


K = 24
ORDER = 40


def exponential(q, n):
    t = [O]
    for i in range(1, n):
        t.append(t[-1] * q / i)
    return t


def moments(bands, j, even):
    # For x=a+h*t, h_0 ... h_3 are Hermite coefficients in t.
    bins = {}
    error = Z
    H = [Z] * 3
    remainder = [Z] * 3
    n = ORDER
    Pnorm = Z
    for a, b, ys, ua, ub in bands:
        h = b - a
        assert h > 0
        c = R(round(2 * float((a + b).mid() / 2))) / 2
        v, w = ua[j]
        r, s = ub[j]
        p = [v, h * w, 3 * (r - v) - h * (2 * w + s), 2 * (v - r) + h * (w + s)]
        for i in range(3):
            H[i] += h * mag(ys[j][i]) ** 2
            er = h * ys[j][2].rad() ** 2
            if len(ys[j]) > 3:
                er = er.min(h**3 * ys[j][3].rad() ** 2 / 12)
            remainder[i] += er * h ** (4 - 2 * i)
        # Squared H^2 contribution of the actual cubic; also bound this
        # without division by h when the knot slab is exceptionally short.
        g = P(p)
        local = Z
        for i in range(3):
            sq = g * g
            local += (
                h ** (1 - 2 * i)
                * (2 if i == 1 else 1)
                * sum(v / (m + 1) for m, v in enumerate(sq.coeffs()))
            )
            g = g.derivative()
        coarse = h * sum(
            (mag(ys[j][i]) + ys[j][2].rad() * h ** (2 - i)) ** 2 * (2 if i == 1 else 1) for i in range(3)
        )
        Pnorm += mag(local).min(coarse)
        l = h * sum(map(mag, p))
        if abs(c) > 14:
            error += l
            continue
        dx = max(mag(a - c), mag(b - c))
        err = l * (dx * K) ** n / math.factorial(n)
        error += err
        q = P(
            [
                h * z * sum(v / (i + u + 1) for u, v in enumerate(p))
                for i, z in enumerate(exponential(h, n))
            ]
        )
        T = (q * P(exponential(a - c, n))).truncate(n)
        key = int(2 * float(c))
        if key not in bins:
            bins[key] = [P([]), Z]
        bins[key][0] += T
        bins[key][1] += l + err
    if even:
        H = mul(2, H)
        remainder = mul(2, remainder)
    return bins, error, H, remainder, Pnorm * (2 if even else 1)


def fourier(bins, err, even):
    # Unitary conventions as P8-B §5: integrate the real-field half line / pi.
    AC = flint.acb_poly
    n = ORDER
    q = [C(1), C(0, -1), C(-1), C(0, 1)]
    groups = []
    delta = O / 8
    for i, (p, mass) in bins.items():
        c = R(i) / 2
        err += mass * (delta * abs(c)) ** n / math.factorial(n)
        phase = AC([q[j % 4] * v for j, v in enumerate(exponential(c * delta, n))])
        local = AC([q[j % 4] * v for j, v in enumerate(p.coeffs())])
        groups.append((c, phase, local))
    if even:
        err *= 2
    total = total2 = Z
    deg(28)
    for j in range(K * 4):
        mid = (2 * j + 1) * delta
        poly = AC([mid, delta])
        F = AC([])
        for c, phase, local in groups:
            F += phase * local(poly) * C(0, -c * mid).exp()
        real = P([v.real for v in F.coeffs()])
        energy = 4 * real * real if even else real * real + P([v.imag for v in F.coeffs()]) ** 2
        z = TM(J([mid, delta]))
        w = 1 + z * z
        weight = w * w.sqrt()
        f = energy * P(weight.p.coeffs())
        total += (
            2
            * delta
            * (sum(f[i] / (i + 1) for i in range(0, f.length(), 2)) + sym(weight.e * l1(energy)))
            / pi
        )
        f = energy * P((w * w).p.coeffs())
        total2 += 2 * delta * sum(f[i] / (i + 1) for i in range(0, f.length(), 2)) / pi
    extra = err * (K * (O + K * K) ** R("1.5") / pi).sqrt()
    extra2 = err * (K / pi).sqrt() * (O + K * K)
    assert total > 0
    return total.sqrt() + sym(extra), extra, total2.sqrt() + sym(extra2)


def norm_bounds(H, R2, low, Pnorm, low2):
    h0, h1, h2 = H
    t = (R2[0] + 2 * R2[1] + R2[2]).sqrt()
    # Hermite orthogonality for the second derivative, Poincare for orders 0 and 1.
    p = (h0.sqrt() + R2[0].sqrt()) ** 2 + 2 * (h1.sqrt() + R2[1].sqrt()) ** 2 + h2
    p = p.min(Pnorm)
    tail = (p - low2**2) / (O + K * K).sqrt()
    assert tail > 0
    taper = R("1e10") * ((-R(111)).exp() + R("1e-48") * (-R("51.8")).exp())
    assert taper < R("1e-38")
    full = h0 + 2 * h1 + h2
    interp = ((h0 + h1) * full) ** R(".25") + taper
    t15 = ((R2[0] + R2[1]) * t * t) ** R(".25")
    hi = (mag(low) ** 2 + tail).sqrt() + t15 + taper
    lo = (low.lower() - t15 - taper).max(Z)
    return dict(
        H2=full.sqrt(),
        P_H2=p.sqrt(),
        remainder=t,
        rem15=t15,
        taper=taper,
        low=low,
        high_squared=tail,
        lower=lo,
        upper=hi,
        interpolation=interp,
        eta=lo.union(hi.min(interp)),
    )


def fourier_job(x):
    k, j = x
    bins, err, H, R2, p = moments(inputs[k], j, k == "12")
    b, e, b2 = fourier(bins, err, k == "12")
    return compress((b, e, H, R2, p, b2))


def angular(allbands, workers):
    global inputs
    inputs = allbands
    inds = [("12", 0), ("24", 0), ("48", 0), ("48", 1)]
    with get_context("fork").Pool(min(4, workers)) as p:
        q = [decompress(b) for b in p.map(fourier_job, inds)]
    H = [sum(v) for v in tr([y[2] for y in q])]
    R2 = [sum(v) for v in tr([y[3] for y in q])]
    low = sum(y[0] ** 2 for y in q).sqrt()
    low2 = sum(y[5] ** 2 for y in q).sqrt()
    out = norm_bounds(H, R2, low, sum(y[4] for y in q), low2)
    out["H2low"] = low2
    out["basis"] = [x[:2] for x in q]
    return out


PROVED = "[PROVED]"
MEASURED = "[MEASURED]"
SCALE = 10**40


def floor40(t):
    return int((t * SCALE).lower().floor().unique_fmpz())


def bounds40(t):
    x, y = floor40(t), -floor40(-t)
    assert R(x) / SCALE <= t.lower() or x == 0 and t == 0
    assert R(y) / SCALE >= t.upper() or y == 0 and t == 0
    return x, y


def precise(t):
    def dec(n):
        s = str(abs(n)).rjust(41, "0")
        return ("-" if n < 0 else "") + s[:-40] + "." + s[-40:]

    return [dec(n) for n in bounds40(t)]


def up(t):
    return 0 if t.is_zero() else pilot.up(t)


def down(t):
    return -up(-t)


def display(t):
    return [down(t), up(t)]


def table_node(t, p, q):
    assert t.is_exact()
    m, e = map(int, t.man_exp())
    a, b = bounds40(p)
    c, d = bounds40(q)
    return [m, e, a, b - a, c, d - c]


def arctable(k, cells, terms, L):
    result = []
    if k != "12":
        result.append(table_node(Z, Z, L) + ["T"])
    for p in cells:
        t = p["c"] - p["h"] / 2
        regs = sorted(set("".join(str(z) for i, z in row) for row in p["regs"]))
        result.append(
            table_node(t, p["pre"], p["post"] + p["length"])
            + ["/".join(regs), up(p["factor"]), *display(p["speed"])]
        )
    result.append(table_node(1 - endpoint(), L - terms[-1]["length"], terms[-1]["length"]) + ["T"])
    result.append(table_node(O, L, Z) + ["end"])
    return result


def summary_geo(rows, axis8):
    sums = {}
    for seq in rows.values():
        for p in seq:
            for a, (record, _) in p["geo"].items():
                if a not in sums:
                    sums[a] = record
                else:
                    sums[a] = hull(sums[a], record)
    sums["8"] = dict(
        dev=Z,
        support=R(".30"),
        radius=(R(".30") ** 2 + (axis8["length"] / 2) ** 2).sqrt(),
        slope=axis8["maximum"],
        m=O,
        km=Z,
        kn=Z,
        ka=Z,
        kp=Z,
        k36=Z,
        kp136=Z,
    )
    out = {}
    for f, names in enumerate((("a", "b", "12"), ("24", "2", "8"))):
        s = [sums[n] for n in names]
        for rec in s:
            limits = (
                (".11", ".025", ".028", ".016", ".13", ".10")
                if not f
                else (".045", ".014", ".023", ".011", ".13", ".10")
            )
            for key, b in zip(("km", "kn", "ka", "kp", "k36", "kp136"), limits):
                assert rec[key] < R(b), (key, rec[key])
            assert rec["slope"] < R(".175" if f else ".11")
            assert rec["dev"] < R(".06") and rec["m"] > R(".98")
        support = min(x["support"].lower() for x in s)
        radius = max(x["radius"].upper() for x in s)
        ratio = radius / support
        assert support > R(".24") and radius < R(".45") and ratio < R("1.66" if f else "1.37")
        out["F" + str(1 + f)] = dict(
            status=PROVED, support_min=down(support), radius_max=up(radius), ratio_max=up(ratio)
        )
    for a, r in sums.items():
        out[a] = dict(
            status=PROVED, **{k: (down(v) if k in ("support", "m") else up(v)) for k, v in r.items()}
        )
    return out


def validate(allrows, axis8, sha, workers):
    chord_proof()
    tables = {}
    features = {}
    traces = {}
    geo = {}
    areas = {}
    greens = {}
    allbands = {}
    for k in ["12", "24", "48"]:
        ps, terms, L, worst, roots = prepare(k, allrows[k])
        seq = ps + terms
        geo[k] = seq
        gb, allbands[k] = hermite_edges(k, ps, L)
        for t in terms:
            for a, v in t["trace"].items():
                gb[a] = [mag(x).max(mag(y)) for x, y in zip(v, gb.get(a, v))]
        bmax = max(mag(op(endB(k, i))) for i in [0, 1])
        assert bmax < R(guards["Binfty"])
        guards_ok(k, gb)
        traces[k] = dict(
            status=PROVED,
            Binfty=up(bmax),
            inverse_residual=up(max(mag(p.get("inverse_residual", p.get("res"))) for p in seq)),
            inverse_norm=up(max(mag(p.get("inverse_norm", p.get("inorm"))) for p in seq)),
            **{a: [up(x) for x in v] for a, v in gb.items()},
        )
        features[k] = dict(
            status=PROVED,
            panels=len(ps),
            terminal=len(terms),
            full_boxes=(len(seq) * (2 if k == "12" else 1)),
            length=precise(L),
            max_join_fraction=up(worst),
            regime_choices=sum(len(p["regs"]) for p in ps),
            knots={a: precise(b) for a, b in sorted(roots.items())},
        )
        areas[k] = [sum(row) for row in tr([p["area"] for p in seq])]
        greens[k] = sum(p["green"] for p in seq)
        tables[k] = arctable(k, ps, terms, L)
    L = axis8["length"]
    features["8"] = dict(
        status=PROVED,
        panels=len(axis8["rows"]),
        terminal=1,
        full_boxes=2 * (len(axis8["rows"]) + 1),
        length=precise(L),
        knots={f"8/2/{j}": precise(t) for j, t in enumerate(axis8["knots"])},
    )
    tables["8"] = [
        table_node(a, L * (1 + a) / 2, L * (1 - a) / 2) + [code]
        for a, code in [(x, "A") for x, _, _ in axis8["rows"]] + [(1 - endpoint(), "T"), (O, "end")]
    ]
    caps = cap_guard(geo)
    caps = {
        key: dict(
            status=PROVED,
            omega=display(v[0]),
            frequency_min=down(v[1]),
            line_ratio_min=down(v[2]),
            pairs=v[3],
        )
        for key, v in caps.items()
    }
    boundary = summary_geo(geo, axis8)
    f1 = 2 * (areas["12"][0] + areas["48"][0] - areas["48"][2])
    f2 = 2 * (areas["24"][0] + areas["48"][1])
    area3 = O / 4 + greens["12"] - greens["24"]
    assert 0 < f1 < R(".44") and 0 < f2 < R(".305") and 0 < area3 < R(".14")
    ang = angular(allbands, workers)
    assert ang["upper"] < R("2e-12")
    angle = dict(
        status=PROVED,
        K=K,
        n=ORDER,
        band_H32_squared=precise(ang["low"] ** 2),
        band_H2_squared=precise(ang["H2low"] ** 2),
        eta=precise(ang["eta"]),
        fourier_eta=[down(ang["lower"]), up(ang["upper"])],
        components=[dict(low_norm=display(x), integral_error_norm=up(e)) for x, e in ang["basis"]],
        **{
            key: up(ang[key])
            for key in ("H2", "P_H2", "remainder", "rem15", "taper", "high_squared", "interpolation")
        },
    )
    params = [
        {
            a: ([float(x).hex() for x in s[a]] if isinstance(s[a], list) else float(s[a]).hex())
            for a in (
                "xi0",
                "dxi",
                "delta",
                "gamma_scale",
                "u_mid",
                "u_rad",
                "v_rad",
                "c0_param",
                "rot_c",
                "rot_s",
                "th_half",
            )
        }
        for s in spec
    ]
    return dict(
        status=PROVED,
        branch_keys={
            "e12": "12",
            "e24": "24",
            "e8": "8",
            "e48_1a": "48/a",
            "e48_1b": "48/b",
            "e48_F2": "48/2",
        },
        scope="P9-A boundary only",
        bits=BITS,
        flint=flint.__version__,
        hashes=sha,
        ring_parameter_hex=params,
        branches=features,
        geometry=boundary,
        caps=caps,
        traces=traces,
        trace_limits={k: guards[k] for k in ("B", "Binfty", "Bdiff", "ell", "ell_deep", "S", "S_deep")},
        angle=angle,
        areas=dict(
            status=PROVED,
            F1_planar=precise(f1),
            F2_planar=precise(f2),
            green12=precise(greens["12"]),
            green24=precise(greens["24"]),
            F3_quarter=precise(area3),
        ),
        table_units="[m,e,p,dp,q,dq,region,optional contraction,speed lower,speed upper]. t=m*2^e. Prefix and suffix intervals [p,p+dp],[q,q+dq] in 1e-40. Region T terminal, A axis, digits 0..8 left-to-right in log radius, slash separates analytic choices. e48 order b,a,2,b*,a*. 12 and 8 give t>=0, reflect t to -t and exchange p,q.",
        tables=tables,
    )


def run(sha, start, opts):
    output = HERE / "c1_curves_cert.json"
    # Use an explicit failing marker until the last comparison succeeds.
    if not opts.verify:
        output.write_text(json.dumps(dict(status="[OPEN]", reason="run incomplete")) + "\n")
    initial = list(jobs())
    allrows, splits, failures, seconds = generation(initial, opts.workers)
    if failures:
        raise RuntimeError(("failed panels", len(failures), failures[0]))
    axis8 = axis_full()
    result = validate(allrows, axis8, sha, opts.workers)
    result.update(
        initial_panels=len(initial),
        splits=splits,
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    )
    measured = dict(
        status=MEASURED,
        workers=opts.workers,
        backend=sys.version.split()[0],
        regular_seconds=round(seconds, 3),
        wall_seconds=round(time.perf_counter() - start, 3),
    )
    if opts.verify:
        old = json.loads(output.read_text())
        del old["timing"]
        assert old == result, "deterministic replay mismatch"
    else:
        result["timing"] = measured
        output.write_text(
            json.dumps(result, allow_nan=False, sort_keys=True, separators=(",", ":")) + "\n"
        )
    print(
        PROVED,
        "eta",
        result["angle"]["eta"],
        "quarter",
        result["areas"]["F3_quarter"],
        measured,
        flush=True,
    )


if __name__ == "__main__":
    if sys.argv[1:2] == ["--arb"]:
        backend(*json.load(sys.stdin))
    else:
        driver()
