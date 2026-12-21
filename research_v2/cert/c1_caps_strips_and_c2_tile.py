"""P9-B. Run with -B. No floating predictors enter interval tests as exact bounds."""

import hashlib, json, math, os, sys, subprocess, time, resource
from pathlib import Path
from itertools import product
from math import factorial as fac, comb

clock = time.perf_counter
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
import verify_p8b_interval_pilot as p
from verify_p8b_interval_pilot import dot, cross, unit, norm, limbs, up, down, sym

if not __debug__:
    raise RuntimeError("assertions required")
names = ["F1 rotated A", "F1 U", "F1 A", "F2 D", "F2 A", "F2 U"]
keys = [("w24", 5), ("w16", 4), ("w24", 1), ("w6d", 1), ("w24", 3), ("w16", 0)]


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def driver():
    t = clock()
    sys.path.insert(0, str(here.parents[1] / "experiments/scripts"))
    import s20v2_gate20a2a_certify_surrogate as gate
    import mpmath as mp

    mp.iv.prec = mp.mp.prec = 224
    frozen = [gate.SURROGATE_JSON, gate.LTPS_JSON, gate.OUT_JSON]
    hashes = {f.name: sha(f) for f in frozen}
    assert list(hashes.values()) == [
        "939d10af763d04fef49ff9c1b53ee2f033e8602c091069dff6e02dd1dc6375b4",
        "125e3d00f9d538130d64cc82c8c6e0a91c853b086877540d34088dddf31aa2ee",
        "681ac5e6bad58eac8e661856a5c62cb0e225b812190798714a24d6882c8044c8",
    ]
    d, ltps, a = [json.loads(f.read_text()) for f in frozen]
    assert a["status"] == "PASS"
    rays = a["corner_cap_proof_mpiv"]["ray_enclosure_cert"]["rays"]
    assert len(rays) == 6
    orbit, chk = gate.build_exact_ltps_iv(d, ltps)
    assert chk["status"] == "PASS"
    coeff = [
        [(k, [[int(t) for t in w] for w in v._mpi_]) for k, v in orbit[o][i].items()]
        for o, i in keys
    ]
    s = gate.build_face_ring_spec_arrays(d["ansatz"], 1)
    s = {k: v.tolist() if hasattr(v, "tolist") else v for k, v in s.items()}
    s1 = gate.build_face_ring_spec_arrays(d["ansatz"], 0)
    s1 = {k: v.tolist() if hasattr(v, "tolist") else v for k, v in s1.items()}
    s["arch"] = [
        a["geometry_bounds"],
        a["corner_cap_proof_mpiv"]["edge_cap_combination"]["channels"],
        s1,
        a["residuals_equilibrated"]["Linf_ub"],
    ]
    basis = None if "--quick" in sys.argv else training()
    cache = Path.home() / ".cache/uv/archive-v0"
    packages = sorted(
        cache.glob("*/lib/python3.13/site-packages/python_flint-0.9.0.dist-info")
    )
    py = (
        Path.home()
        / ".local/share/uv/python/cpython-3.13-macos-aarch64-none/bin/python3.13"
    )
    if not packages or not py.exists():
        raise RuntimeError("missing uv backend")
    job = subprocess.run(
        [str(py), "-B", str(Path(__file__).resolve()), "--arb"],
        input=json.dumps([d, s, coeff, rays, basis]),
        env=dict(os.environ, PYTHONPATH=str(packages[0].parent)),
        stdout=subprocess.PIPE,
        text=True,
        check=True,
    )
    res = json.loads(job.stdout)
    res.update(
        input_sha256=hashes,
        script_sha256=sha(Path(__file__)),
        pilot_sha256=sha(Path(p.__file__)),
        driver=sys.version.split()[0],
        wall_seconds=clock() - t,
    )
    res["ring_hex"] = {
        k: [float(t).hex() for t in v] if isinstance(v, list) else float(v).hex()
        for k, v in s.items()
        if k
        in [
            "xi0",
            "dxi",
            "delta",
            "gamma_scale",
            "rot_c",
            "rot_s",
            "th_half",
            "u_mid",
            "u_rad",
            "v_rad",
            "c0_param",
        ]
    }
    res["F1_ring_hex"] = {
        k: [float(t).hex() for t in v] if isinstance(v, list) else float(v).hex()
        for k, v in s1.items()
        if k in res["ring_hex"]
    }
    res["dependency_precision"] = (
        "224 bit new arithmetic, frozen S20v2 106/169 bit enclosures"
    )
    res["timing_status"] = "[MEASURED] seconds, macOS backend peak RSS in bytes"
    if basis:
        tile_res = res["tile"]
        res["cost_model"] = {
            "status": "[CONDITIONAL] proxy only, excludes lower, tail and verification costs",
            "P8A_fine_equivalent_tiles": math.ceil(2 * 39125 / 64),
            "same_kernel_minutes": math.ceil(2 * 39125 / 64) * tile_res["seconds"] / 60,
            "same_product_minutes": math.ceil(2 * 39125 / 64)
            * sum(tile_res[k]["flint_seconds"] for k in ("material", "strong"))
            / 60,
        }
    output = json.dumps(res, indent=2, allow_nan=False)
    if basis is not None:
        here.joinpath("c1_caps_strips_cert.json").write_text(output + "\n")
    print(output)
    if "--partial" not in sys.argv and "--quick" not in sys.argv:
        raise SystemExit("REJECT global C1.2: " + ", ".join(res["unresolved"]))


def add(x, y):
    return [a + b for a, b in zip(x, y)]


def mul(t, x):
    return [t * a for a in x]


def sub(x, y):
    return add(x, mul(-1, y))


def upper(x):
    return x.abs_upper()


def frob(x):
    return sum((upper(a) ** 2 for a in x), R(0)).sqrt()


def hull(a, b):
    return R(a).union(R(b))


def fall(t, j):
    return math.prod(t - i for i in range(j))


def setup(d, s, coeff, rays):
    global flint, R, C, M, alpha, nu, zero, one, frames, capR, e, m, l
    import flint

    assert flint.__version__ == "0.9.0"
    flint.ctx.prec = 224
    R = p.R = flint.arb
    C = p.C = flint.acb
    M = p.M = flint.arb_mat
    p.Poly = flint.arb_poly
    p.setup(d, s, coeff[3:])
    alpha, nu, zero, one = p.alpha, p.nu, R(0), R(1)
    capR = R(-18).exp()
    e = R("-11.52").exp()
    m = capR ** (nu - R("1.64"))
    l = R("-6.48").exp()
    a, b, i, o, f = map(limbs, d["jet_qd4_hex"][:5])
    ii, j, k = [R(v).rsqrt() for v in (3, 5, 6)]
    x = [one, zero, zero]
    z = [zero, zero, one]
    A = [[zero, t.cos(), t.sin()] for t in (o, o - alpha)] + [
        [sgn * 2 * k, -ii * (o - alpha / 2).cos(), -ii * (o - alpha / 2).sin()]
        for sgn in [1, -1]
    ]
    t = add(
        [-ii / 3] * 3, mul(R(8).sqrt() / 3, add(mul(f.cos(), p.U), mul(f.sin(), p.N)))
    )
    U = [[ii] * 3, t, t[1:] + t[:1], t[2:] + t[:2]]
    D = [[zero, -ii, -2 * k], None, [2 * k, ii, zero]]
    P = [[-2 * j, zero, j], [zero, one, zero], [j, zero, 2 * j]]
    Q = [v[1:] + v[:1] for v in P]
    S = [p.U, p.V, p.N]

    def sheet(rr, h, g):
        B = unit(add(rr[h], rr[g]))
        W = unit(sub(rr[g], rr[h]))
        return B, W, unit(cross(B, W))

    shells = [
        (A, 2, 3, Q),
        (U, 1, 3, P),
        (A, 0, 2, P),
        (D, 0, 2, S),
        (A, 1, 2, S),
        (U, 0, 1, S),
    ]
    partners = [
        [(2, 0, 2, 1), (2, 0, 3, -1)],
        [(1, 2, 1, 1), (1, 3, 2, 1)],
        [x, (0, 2, 3, 1)],
        [x, z],
        [x, (2, 0, 2, 1)],
        [None, (1, 1, 3, 1)],
    ]
    global f1frames, vertices, F1axes
    f1frames = []
    vertices = [
        [[(b - 2 * a) * j, zero], [-i * j, i], [a * j, b]],
        [[v.u, v.v] for v in p.frames],
    ]
    F1axes = [P, Q]
    frames = []
    for ix, (rr, h, g, axes) in enumerate(shells):
        B, W, N = sheet(rr, h, g)
        normal = dot(N, axes[2])
        assert abs(normal) > R(".98")
        gamma = [-dot(axes[2], v) / normal for v in [B, W]]
        if ix < 3:
            tmp = p.U, p.V, p.N
            p.U, p.V, p.N = axes
            ff = p.Frame([p.half] * 3, rr[h], rr[g], p.Polar(coeff[ix]))
            ff.u, ff.v = vertices[0][ix]
            ff.T = [[dot(t, v) for v in axes[:2]] for t in (rr[h], rr[g])]
            f1frames.append(ff)
            p.U, p.V, p.N = tmp
        wt = p.Polar(coeff[ix]).data
        c = q = zero
        rem = [zero] * 5
        for (a0, b0, j0, k0, u, v, kind), val in wt:
            n = a0 + b0 * nu
            if (a0, b0) == (0, 1):
                assert (j0, k0, u, v, kind) == (0, 0, 0, 1, 1)
                c = val
                continue
            if (a0, b0) == (2, 0):
                assert (j0, k0, u, v, kind) == (0, 0, 0, 0, 0)
                q = val
                continue
            # D = cos(phi-theta) d_r + sin(phi-theta)/r d_theta
            # use Wirtinger product bounds, with log and theta differentiated separately
            assert n > R("2.28") and (n - R("1.64")) * 18 > j0
            freq = u + v * nu

            def conv(a, b):
                return [
                    sum(comb(j, t) * a[t] * b[j - t] for t in range(j + 1))
                    for j in range(5)
                ]

            base = conv(
                *[
                    [abs(fall((n + sg * freq) / 2, j)) for j in range(5)]
                    for sg in [-1, 1]
                ]
            )
            for t0 in [R(19)] * j0 + [R("1.1")] * k0:
                base = conv(base, [t0, 1, 1, 2, 6])
            scale = abs(val) * capR ** (n - R("1.64")) * R("1.001") ** n
            rem = add(rem, [scale * t / R(".999") ** j for j, t in enumerate(base)])
        assert all(
            a < b
            for a, b in zip(
                rem, map(R, [".000002", ".000004", ".00001", ".000025", ".00008"])
            )
        ), rem
        arms = []
        for ray, other, part in zip([h, g], [g, h], partners[ix]):
            T = rr[ray]
            I = unit(add(rr[other], mul(one / 3, T)))
            if part is None:
                arms.append(None)
            elif isinstance(part, list):
                arms.append((dot(part, N) / (-dot(part, I)), None, 0))
            else:
                num, h1, g1, sg = part
                n1 = sheet(rr, h1, g1)[2]
                assert abs(dot(n1, I)) > R(".86")
                assert abs(dot(axes[0], T)) > R(".50")
                arms.append(
                    (
                        -dot(n1, N) / dot(n1, I),
                        sg / dot(n1, I),
                        (num, 1 if ray == g1 else -1),
                    )
                )
        frames.append((gamma, c, q, arms, normal, rem))
    for row in rays.values():
        assert all(w["holds"] for w in row["premises"].values())
        if row["edge"] in ("e8", "e48"):
            assert R(row["channels"]["Mh_inc_main_ub"]) < R(".023")
            assert R(row["channels"]["Mh_inc_sub_ub"]) < R("1e-49")
            assert R(row["z_tip_ub"]) > R("9e-8")
    assert (
        norm([i, i - b, i - a]) > one / R("2.1")
        and 2 * b > one / R("3.2")
        and 2 * p.frames[2].v > one / R("3.2")
        and norm([b - one / 2, a - one]) > one / R("3.2")
    )


def check_weld():
    # Profiles and axial mask. See report for complex extension and support.
    t = 4 * capR
    assert t < R("9e-8") and t ** R("3.5") + R("1e-48") * t ** R("1.9") < R("1e-24")
    # complex Cauchy cost using .05 times the longitudinal offset
    a = 2 * capR
    for j in range(5):
        assert 100 * fac(j) * 20**j * (
            a ** R("2.86") + R("1e-48") * a ** R("1.26")
        ) * 2**4 < R("1e-10")
    # mask derivatives through order four in unit-r coordinates
    # on conical switch |x|>=.11 and |y/x|<=8
    import flint

    x = flint.arb_poly([8] + [9 * 10**i for i in range(1, 5)])
    z = x * x * (one / 48)
    z[0] = 0
    # positive coefficient majorant of P(t+z)-P(t), use P'(t)=2772*t^5*(1-t)^5
    d = 2772 * sum(comb(10, j) * z ** (j + 1) * (one / (j + 1)) for j in range(4))
    b = [one] + [fac(j) * d[j] for j in range(1, 5)]
    # Cauchy at |x|/20. Combine first before substituting |x|>=.11.
    prices = []
    for j in range(5):
        v = 100 * sum(
            comb(j, k)
            * b[k]
            * fac(j - k)
            * 20 ** (j - k)
            * (
                R("1.01") ** 5 * capR ** R("2.86")
                + R(".1") ** (-2) * R("1e-48") * capR ** R("1.26")
            )
            for k in range(j + 1)
        )
        prices.append(v)
    assert max(prices[:4]) * 4 < R("1e-8") and max(prices) * 4 < R(".00001"), prices
    return list(map(up, prices))


def deep_arm():
    # arclength displacement and W errors, all in r^(1+.64) units
    w = [R(x) for x in (".14", ".22", ".15", ".055", ".08", ".21")]
    for _, c, q, _, _, rem in frames:
        for j in range(5):
            assert (
                abs(c * fall(nu, j)) * R("1.001") ** 2 / R(".999") ** j
                + abs(q * fall(2, j)) * l
                + rem[j]
                < w[j]
            )
    # assume arclength deviations <= e, validate by bootstrap. Include s/r-1.
    t = e + 4 * capR
    v = one + e
    diff = [
        w[1] * t,
        w[2] * t + w[1] * e,
        w[3] * t + w[2] * (v + 1) * e + w[1] * e,
        w[4] * t + w[3] * 3 * v * v * e + 3 * w[2] * v * e + w[1] * e,
        w[5] * t
        + w[4] * 4 * v**3 * e
        + 6 * w[3] * v * v * e
        + w[2] * (3 * e + 4 * v) * e
        + w[1] * e,
    ]
    # shift leading terms only. remainders on actual path
    diff = add(
        diff, list(map(R, [".0000021", ".0000041", ".0000101", ".0000251", ".0000801"]))
    )
    # transverse inverse applied to two graph equations
    for _, c, q, arms, _, _ in frames:
        for arm in arms:
            if arm is None:
                continue
            a, b, r = arm
            assert abs(a) + (0 if b is None else abs(b)) < 2
    assert all(3 * (w[j] + diff[j]) + 5 * e < R(".9") for j in range(5))
    # normalized G angular errors
    dd = [5 * e + 3 * val + R("1e-8") for val in diff]
    # W_perp differs from zero. normal cross tangent quadratic terms
    normal = [
        w[2] * t,
        w[3] * t + w[2] * e,
        w[4] * t + (3 * w[3] + w[2]) * e,
        w[5] * t + (4 * w[4] + 4 * w[3] + w[2]) * e,
    ]
    normal = add(normal, list(map(R, [".0000041", ".0000101", ".0000251", ".0000801"])))
    # along unit speed, norm gradient and derivatives <=.23 e
    k = R(".23")
    s = [2**j * k * k for j in range(4)]
    den = [
        s[0] / 2,
        s[1] / 2,
        s[2] / 2 + e**2 * s[1] ** 2,
        s[3] / 2 + 3 * e**2 * s[1] * s[2] + 2 * e**4 * s[1] ** 3,
    ]
    nn = [
        dd[j + 1]
        + normal[j]
        + e * (k * 2**j + sum(comb(j, h) * den[h] * 2 for h in range(j + 1)))
        + R("1e-8")
        for j in range(4)
    ]
    # radial conversion s and rho. bounds in report
    D = [R("1.02") * x + R(".000002") for x in dd[:4]]
    G = [
        R("1.02") * (x + (j * nn[j - 1] if j else 0)) + R(".000005")
        for j, x in enumerate(nn)
    ]
    return D, G


def tocart(h):
    # h[i,j] radial / angular jets, Cartesian derivatives at (1,0)
    return [
        [h[0, 0]],
        [h[1, 0], h[0, 1]],
        [h[2, 0], h[1, 1] - h[0, 1], h[1, 0] + h[0, 2]],
        [
            h[3, 0],
            h[2, 1] - 2 * h[1, 1] + 2 * h[0, 1],
            h[2, 0] - h[1, 0] + h[1, 2] - 2 * h[0, 2],
            h[0, 3] + 3 * h[1, 1] - 2 * h[0, 1],
        ],
    ]


def cap_test(ix, lo, hi, D, G, recip):
    gamma, c, q, arms, det, rem = frames[ix]
    t = lo.union(hi)
    angle = alpha * (t - one / 2)
    si, co = angle.sin_cos()
    radial = [co, si]
    angular = [-si, co]
    # linearized perturbation projected back to the tangent plane
    models = []
    for mode, n in enumerate([nu, R(2)]):
        h = [{(i, j): zero for i in range(4) for j in range(4 - i)} for _ in range(2)]
        for sgn, arm in zip([-1, 1], arms):
            T = [(alpha / 2).cos(), sgn * (alpha / 2).sin()]
            I = mul(-sgn, [-T[1], T[0]])
            f = t if sgn < 0 else 1 - t
            g = -sgn / alpha
            H = [
                (1 + 2 * f) * (1 - f) ** 2,
                6 * f * (f - 1) * g,
                6 * (2 * f - 1) * g * g,
                12 * g**3,
            ]
            K = [
                alpha * f * (1 - f) ** 2,
                alpha * (1 - f) * (1 - 3 * f) * g,
                alpha * (6 * f - 4) * g * g,
                6 * alpha * g**3,
            ]
            v = c * sgn if not mode else q
            b = zero
            if arm is not None:
                a, d, z = arm
                b = a * v
                if d is not None:
                    o, w = z
                    b += d * (frames[o][1] * w if not mode else frames[o][2])
            inv = (recip if ix == 0 else hull(0, "3.2")) if mode else zero
            A = sub(add(mul(b, I), mul(v, gamma)), mul(inv, T))
            B = sub(mul(-n * b, T), mul(2 * inv, I))
            for y in range(2):
                for i, j in h[y]:
                    h[y][i, j] += fall(n, i) * (A[y] * H[j] + B[y] * K[j])
                    if mode:
                        h[y][i, j] += sym(D[i] * abs(H[j]) + G[i] * abs(K[j])) / l
        # subtract gamma times W on straight sector
        s, u = (nu * angle).sin_cos()
        ang = (
            [c * s, c * nu * u, -c * nu**2 * s, -c * nu**3 * u]
            if not mode
            else [q, zero, zero, zero]
        )
        for y in range(2):
            for i, j in h[y]:
                h[y][i, j] -= gamma[y] * fall(n, i) * ang[j]
        jets = [tocart(a) for a in h]

        def z(i, j, k):
            return dot([a[i][j] for a in jets], (radial, angular)[k])

        models.append(
            [
                [z(1, j, i) + z(1, i, j) for i, j in product(range(2), repeat=2)],
                [
                    z(2, j + k, i) + z(2, i + k, j)
                    for i, j, k in product(range(2), repeat=3)
                ],
                [z(2, 0, i) + z(2, 2, i) for i in range(2)],
                [z(3, k, i) + z(3, 2 + k, i) for i, k in product(range(2), repeat=2)],
            ]
            + [[v for a in jets for v in a[k]] for k in range(4)]
        )
    vals = [m * frob(x) + l * frob(y) for x, y in zip(*models)]
    return vals


def caps():
    D, G = deep_arm()
    result = {}
    for ix in range(6):
        start = clock()
        top = [zero] * 8
        count = 1024 if ix == 0 else 128
        for j in range(count):
            for inv in [zero, R("2.1")] if ix == 0 else [zero]:
                values = cap_test(ix, R(j) / count, R(j + 1) / count, D, G, inv)
                top = [max(x, upper(y)) for x, y in zip(top, values)]
        assert all(v < bound for v, bound in zip(top[4:], [1, 1, 1, 2]))
        gamma, c, q, _, normal, rem = frames[ix]
        assert norm(gamma) < R(".18")
        # q projection residual and nonlinear contractions, as in report
        shift = 5 * e
        werr = rem[3] + shift * R("1.6") + R("1e-7")
        assert werr < R(".00012")
        assert 2000 * e + R(".001") < R(".021")
        H = abs(c) * nu * (nu - 1) * m
        extra = 2 * abs(q) * l + R(".00003")
        V = 2 * (H + extra) ** 2 * e * R("1.0001")
        DV = e * (4 * (2 - nu) * H**2 + 8 * extra * (H + extra + 1) + R(".00002"))
        vals = [v + R(".021") for v in top[:4]] + [V, DV]
        assert all(
            a < R(b)
            for a, b in zip(
                vals, [".3832", ".9726", ".6415", "1.203", "3.764e-7", "2.678e-7"]
            )
        ), (ix, vals)
        # actual P6 arm order relative to local sector
        sign = -1 if ix != 4 else 1
        det = -sign * normal
        assert det * (1 if ix < 3 else -1) > R(".985")
        k = abs(normal) - 5 * e
        J = 1 + 10 * e
        inv = 1 / k
        h = 5 * e * inv**3
        j = 5 * e * inv**4 + 3 * h * h / inv
        diag = max(
            [
                upper((J ** (i - R("2.5")) if i == 3 else k ** (i - R("2.5"))) * inv**i)
                for i in range(4)
            ]
        )
        X = J.sqrt() * (diag + h * k ** (-one / 2) + (j + 3 * h * inv) * J.sqrt())
        force = J * inv
        assert X < R("1.203") and force < R("1.169") and J < R("1.161")
        result[names[ix]] = dict(
            status="[PROVED] local germs, uniform for any lengths above chord",
            boxes=count,
            seconds=clock() - start,
            metric=list(map(up, vals)),
            X=up(X),
            force=up(force),
            d_over_r=up(J),
            P_inverse_perturbation=up(5 * e),
            abs_det_lower=down(k * k),
            signed_orientation=1 if det > 0 else -1,
            linear_bounds=list(map(up, top)),
        )
    return result


def terminal_strip():
    start = clock()
    # scaled chart, complex continuation only along pure mirror germ
    r = R(-96).exp()
    budget = R("1e-9")
    for ix in (3, 4):
        frame = p.frames[ix - 3]
        # distorted complex annulus .25 < |x+-iy| < 2, |arg|<2
        bounds = [zero] * 3
        for (a, b, j, k, d, f, kind), z in frame.W.data:
            n = a + b * nu
            h = abs(d + f * nu)
            assert n > R("1.64") and 96 * (n - 1) > j
            value = abs(z) * r ** (n - 1) * 2**n * R(101) ** j * 3**k * (2 * h).exp()
            for m0 in range(3):
                bounds[m0] += value * (16 * (n + h + j + k + 2)) ** m0
        assert max(bounds) < R("1e-18"), bounds
        assert 10000 * max(bounds) * 6 * 100**3 < budget / 10
    # real comparison in frozen units
    assert 10000 * budget < R(".00002")
    pad = R(".00002")
    metric = [pad] * 6
    a = R(".985")
    k = one / a
    t = R("1.00001")
    blocks = [
        t * k ** R("2.5"),
        t * k ** R("2.5"),
        t * R(2).sqrt() * k ** R("2.5"),
        t * k ** R("2.5"),
        t * 4 * k**3,
        t * 3 * R(2).sqrt() * k**3,
        t * k**3,
    ]
    force = [t * (k + 4 * k * k).sqrt(), t * k]
    for values, b in [
        (metric, [".007254", ".01955", ".010903", ".03309", ".002744", ".002228"]),
        (blocks, ["1.576", "1.245", "1.661", "1.192", "4.709", "4.995", "1.450"]),
        (force, ["2.594", "1.428"]),
    ]:
        assert all(v < R(s) for v, s in zip(values, b))
    # chord and orientation in planar coordinates
    D, A = p.frames[:2]
    direction = unit([A.u - D.u, A.v - D.v])
    for T, s in [
        ([zero, -R(3).rsqrt(), -2 * R(6).rsqrt()], 1),
        ([zero, (omega - alpha).cos(), (omega - alpha).sin()], -1),
    ]:
        assert dot(direction, [s * dot(T, v) for v in [p.U, p.V]]) > R(".98")
    parallel = R(".98") * R(".9").cos() - R(".2") * R(".9").sin() - pad
    assert parallel > R(".45") and alpha - 2 * R(".9") > R(".11")
    return dict(
        status="[PROVED] e24 terminal strips only",
        Xdeep=96,
        y=[0, 0.90],
        boxes=2,
        seconds=clock() - start,
        parallel_lower=down(parallel),
        det_lower=down(a),
        metric=list(map(up, metric)),
        blocks=list(map(up, blocks)),
        force=list(map(up, force)),
    )


def training():
    # replicate the P8-A 50/63 split before the tail rotation
    t = clock()
    import proto_p8a_exact_797_solver as a
    import numpy as np
    import scipy.linalg as la

    U, lam = a.eigen(a.concentration(360))
    k, w, Q, A = a.fiber_samples(384, U)
    a.old.k, a.old.w = k, w
    y, h = a.roots_legendre(224)
    Z = np.exp(1j * 2.75 * (1 + y[:, None]) * k) * np.sqrt(2.75 * h[:, None] * w)
    _, sv, V = la.svd(np.vstack([Z.real, Z.imag]) @ A, full_matrices=False)
    j = int(sum(sv**2 > 1.0e-12))
    B, H, _, _ = a.old.refine(A @ V[:j].T, A @ V[j:].T)
    assert B.shape[1] == 50 and H.shape[1] == 63
    # Freeze dyadic coefficients in 198 coordinates as design data.
    W = Q.T @ np.c_[B, H]
    assert la.norm(W.T @ W - np.eye(113), 2) < 1e-11
    return dict(
        seconds=clock() - t,
        coeff=W.tolist(),
        stieltjes_sha256=sha(here.parent / "p7a_slepian_budget.json"),
        solver_sha256=sha(Path(a.__file__)),
    )


def raw_D(u, v, w):
    # displacement from D in units L0
    f = p.frames[0]
    x = f.xu * u + f.xv * v - f.ax * w
    y = f.yu * u + f.yv * v - f.ay * w
    a = (x * x + y * y).log() / 2
    b = (y / x).atan()
    if isinstance(x, C):
        assert x.real > 0 and (x * x + y * y).real > 0 and abs((y / x).imag) < one / 2
    else:
        assert x[0] > 0 if isinstance(x, flint.arb_series) else x > 0
    return sum(
        z * (a * n + (n - 1) * logL).exp() * ((b * h).sin() if kind else (b * h).cos())
        for z, n, h, kind in Dterms
    )


def correction(u, v):
    # first D ramp only
    xi = (u * u + v * v).log() / 2 + logL
    a, b = p.knots[0]
    _, d = p.knots[1]
    m = (a + d) / 2
    odd = v / (u * u + v * v).sqrt() / R(0.88)
    t = (xi - a) / (b - a)
    if isinstance(u, C):
        assert (
            (u * u + v * v).real > 0
            and t.real > 0
            and t.real < 1
            and xi.real < p.knots[1][0]
        )
    else:
        assert t[0] > 0 and t[0] < 1
    S = t**5 * (126 + t * (-420 + t * (540 + t * (-315 + 70 * t))))
    x, y = (xi - m) / ((d - a) / 2), 2 * odd**2 - 1
    terms = p.rings[0].translate(-0.5, -0.9375)[0]

    def horner(h, x):
        out = h[-1]
        for z in h[-2::-1]:
            out = out * x + z
        return out

    poly = horner(
        [horner(h.coeffs(), x + R(0.5)) if len(h) else zero for h in terms],
        y + R(0.9375),
    )
    return S * (8 * (xi - m) + R(2.75) * m - logL).exp() * odd * poly


def tile_domain():
    global L0, logL, Dterms, radius, delta
    L0 = one / 3072
    logL = L0.log()
    f = p.frames[0]
    Dterms = []
    for (a, b, j, k, d, h, kind), z in f.W.data:
        assert j == k == 0
        Dterms.append((z, a + b * nu, d + h * nu, kind))
    radius = one / 64
    delta = one / 65536

    # square complex enclosures of three disks
    def disk(w):
        return C(sym(w), sym(w))

    x, y = disk(2 * radius) - 1, disk(2 * radius) + R(0.125)
    w = raw_D(x, y, disk(R(".04")))
    g = correction(x, y)
    assert abs(w) < R(".005") and abs(g) < R(".001"), (w, g)
    assert abs(f.ic) * abs(w) + abs(g) < R(".0015")
    assert max(abs(f.gu), abs(f.gv)) + R(".0015") / radius < R(".3")
    assert x.real < 0 and y.real > 0 and abs(y.real / x.real) < R(".2")
    assert f.u - 2 * L0 > p.frames[1].u and L0 * 2 < R(".14")
    return [up(abs(z)) for z in [w, g]]


def graphjet(u, v):
    # fixed point, then derivative slots in the same contraction
    f = p.frames[0]
    F = flint.arb_series
    w = zero
    for _ in range(17):
        w = raw_D(u, v, w).mid()
    w += sym(2 * upper(raw_D(u, v, w) - w) + R("1e-63"))
    assert abs(w) < R(".01")
    assert w.contains_interior(raw_D(u, v, w))
    den = 1 - raw_D(F([u], 2), F([v], 2), F([w, 1], 2))[1]
    assert den > R(".7")

    def along(a, b):
        x, y = F([u, a], 4), F([v, b], 4)
        coeff = [w]
        for j in range(1, 4):
            coeff.append(raw_D(x, y, F(coeff, j + 1))[j] / den)
        r = f.gu * x + f.gv * y + f.ic * F(coeff, 4) + correction(x, y)
        return [fac(i) * r[i] for i in range(4)]

    x, y, z, q = [along(*t) for t in ((1, 0), (0, 1), (1, 1), (1, -1))]
    return [
        [x[1], y[1]],
        [x[2], (z[2] - x[2] - y[2]) / 2, y[2]],
        [x[3], ((z[3] - q[3]) / 2 - y[3]) / 3, ((z[3] + q[3]) / 2 - x[3]) / 3, y[3]],
    ]


def strong_operator(J):
    # columns are unweighted physical (w1,w2,z) derivatives in scaled coordinates
    p0, H, T = J
    ids = range(2)
    W = (1 + dot(p0, p0)).sqrt()
    A = M(
        2,
        2,
        [(int(i == j) - p0[i] * p0[j] / W**2) / W for i, j in product(ids, repeat=2)],
    )
    D = [[H[i + k] for i in ids] for k in ids]
    t = [dot(p0, d) / W**2 for d in D]

    def outer(x, y):
        return M(2, 2, [i * j for i in x for j in y])

    def B(d):
        return (outer(p0, d) + outer(d, p0)) * (one / W**3)

    dA = [-A * t[i] - B(D[i]) for i in ids]

    def dd(i, k):
        q = [T[j + i + k] for j in ids]
        dt = (dot(D[i], D[k]) + dot(p0, q)) / W**2 - 2 * t[i] * t[k]
        return (
            -dA[k] * t[i]
            - A * dt
            + B(D[i]) * (3 * t[k])
            - B(q)
            - (outer(D[i], D[k]) + outer(D[k], D[i])) * (one / W**3)
        )

    b = [sum(dA[i][i, j] for i in ids) for j in ids]
    db = [[sum(dd(i, k)[i, j] for i in ids) for j in ids] for k in ids]
    rows = M(3, 30)
    for c in range(3):
        g = p0[c] if c < 2 else -one

        def emit(ind, v, d):
            j = c * 10 + len(ind) * (len(ind) + 1) // 2 + sum(ind)
            rows[0, j] += v
            for k in ids:
                rows[1 + k, j] += d[k]
                rows[1 + k, j + len(ind) + 1 + k] += v

        for j in ids:
            v = g * b[j]
            dv = [g * db[k][j] for k in ids]
            if c < 2:
                v += 2 * sum(A[i, j] * H[c + i] for i in ids)
                dv = [
                    dv[k]
                    + H[c + k] * b[j]
                    + 2
                    * sum(dA[k][i, j] * H[c + i] + A[i, j] * T[c + i + k] for i in ids)
                    for k in ids
                ]
            emit([j], v, dv)
            for i in ids:
                emit(
                    [i, j],
                    g * A[i, j],
                    [
                        g * dA[k][i, j] + (H[c + k] * A[i, j] if c < 2 else zero)
                        for k in ids
                    ],
                )
    return rows


def trials(basis):
    import random

    rng = random.Random(224)
    U = M([[R(x) for x in r] for r in basis["coeff"]])
    assert U.ncols() == 113 and U.nrows() == 198
    # dyadic representative trial map on the seven fibers, followed by six scalars
    L = M(63, 797)
    for h in range(7):
        B = (
            M(
                63,
                198,
                [R((rng.randrange(-32768, 32768), -23)) for _ in range(63 * 198)],
            )
            * U
        )
        for j in range(113):
            dest = h * 50 + j if j < 50 else 356 + h * 63 + j - 50
            for i in range(63):
                L[i, dest] = B[i, j]
    for j in range(6):
        for i in range(63):
            L[i, 350 + j] = R((rng.randrange(-32768, 32768), -20))
    assert all(abs(v) < 1 and v.is_exact() for v in L.entries())
    return L


def synthesis(x, y, w, L):
    u, v = x - 1, y + R(".125")
    d = (u * u + v * v).sqrt()
    assert d > R(".9") and d < R("1.1")
    J = graphjet(u, v)
    S = strong_operator(J)
    D = M(30, 63)
    for i in range(4):
        for b in range(i + 1):
            a = i - b
            t = i * (i + 1) // 2 + b
            for m0 in range(i, 6):
                for k in range(b, m0 - a + 1):
                    val = (
                        fall(m0 - k, a) * fall(k, b) * x ** (m0 - k - a) * y ** (k - b)
                    )
                    for c in range(3):
                        D[c * 10 + t, c * 21 + m0 * (m0 + 1) // 2 + k] = val
    Z = D * L
    F = S * Z

    def weighted(T, scales):
        for i, r in enumerate(T.tolist()):
            m = w * scales[i]
            yield [z * m for z in r]

    zscales = [
        d ** (i - R("2.5")) * R(comb(i, j)).sqrt()
        for i in range(4)
        for j in range(i + 1)
    ]
    return list(weighted(Z, zscales * 3)), list(
        weighted(F, [d.rsqrt(), d.sqrt(), d.sqrt()])
    )


def pack(A):
    # uniform dyadic scale per matrix. integral entries already include sqrt measure
    top = max(upper(x) for row in A for x in row)
    scale = math.frexp(float(top))[1] + 2
    assert top < R(".49") * R((1, scale))
    exponent = scale - 192

    def integer(x):
        a, b = x.mid().man_exp()
        m = int(a)
        h = exponent - int(b)
        if h <= 0:
            return m << (-h)
        return (m + (1 << (h - 1))) >> h

    rad = max(x.rad().upper() for row in A for x in row) + R((1, exponent - 1))
    return (
        flint.fmpz_mat(len(A), 797, [integer(x) for row in A for x in row]),
        exponent,
        rad,
        top,
    )


def gram(A, block):
    t = clock()
    B, exponent, rad, top = pack(A)
    t1 = clock()
    G = B.transpose() * B
    t2 = clock()
    assert G[3, 723] == sum(int(B[i, 3]) * int(B[i, 723]) for i in range(len(A)))
    assert G[3, 723] == G[723, 3]
    scales = R((1, 2 * exponent))
    n = 30 if block == "Z" else 3
    # degree 15 in both coordinates of the GRAM integrand
    q = delta / radius
    sup = R(10) ** (5 if block == "Z" else 10)
    spatial = 4 * delta**2 * n * sup**2 * 4 * q**16 / (1 - q) ** 2
    rounding = len(A) * rad * (2 * top + rad)
    inflation = 797 * (spatial + rounding)
    # Summed diagonal bound and a certified enclosure of every Gram entry
    error = sym(spatial + rounding)
    E = M(G) * scales
    for i in range(797):
        for j in range(797):
            E[i, j] += error
    trace = sum(E[i, i] for i in range(797))
    assert trace > 0 and inflation < trace * R("1e-12")
    return dict(
        rows=len(A),
        unit_exponent=exponent,
        max_input_radius=up(rad),
        packing_seconds=t1 - t,
        flint_seconds=t2 - t1,
        inflation_seconds=clock() - t2,
        spatial_per_entry=up(spatial),
        rounding_per_entry=up(rounding),
        gram_operator_inflation=up(inflation),
        norm_addition=up(inflation.sqrt()),
        trace=p.ends(trace),
        cross_exact=str(G[3, 723]),
        cross=p.ends(E[3, 723]),
    )


def tile(basis):
    t = clock()
    flint.ctx.threads = 12
    disk = tile_domain()
    L = trials(basis)
    Q = [R.legendre_p_root(8, i, weight=True) for i in range(8)]
    Z, F = [], []
    for (x, w), (y, b) in product(Q, repeat=2):
        rows = synthesis(delta * x, delta * y, delta * (w * b).sqrt(), L)
        Z.extend(rows[0])
        F.extend(rows[1])
    dt = clock() - t
    results = dict(
        status="[PROVED] representative dyadic trial Grams on the specified D square",
        projector="[MEASURED] 360-point P8-A frame and 50/63 split",
        columns=797,
        rows=2112,
        rule="8x8 Gauss, exact through bidegree (15,15)",
        complex_sup=disk,
        synthesis_seconds=dt,
        threads=flint.ctx.threads,
        material=gram(Z, "Z"),
        strong=gram(F, "F"),
    )
    results.update(
        seconds=clock() - t,
        peak_backend_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        design_seconds=basis["seconds"],
        stieltjes=basis["stieltjes_sha256"],
        solver=basis["solver_sha256"],
        dyadic_frame_sha256=hashlib.sha256(
            json.dumps(basis["coeff"]).encode()
        ).hexdigest(),
    )
    flint.ctx.threads = 1
    return results


def backend(d, s, coeff, rays, basis):
    global omega
    setup(d, s, coeff, rays)
    omega = limbs(d["jet_qd4_hex"][3])
    outer = geometry(d, s)
    # Range tests at actual scales. Global S20v2 enclosures alone are too wide.
    shape = R(s["arch"][0]["F2"]["max_A2_r_ge_0p02_ub"])
    strip_V = shape * (R(".417") / 4) ** 2
    cap_V = shape * R(".03") ** R("1.36")
    assert strip_V > R(".002744") and cap_V > R(".005234")
    outer["rejected_ranges"] = dict(
        status="[OPEN] insufficient global curvature bounds even before differentiation",
        cap_V_upper=up(cap_V),
        strip_V_at_zero_upper=up(strip_V),
    )
    outer["strip"] = geometry_strip()
    return dict(
        status="[OPEN] incomplete C1.2, reject global use",
        unresolved=[
            "cap X and six scaled metrics above exp(-18)",
            "e24 metrics and pullbacks on |x| < 96",
            "production Grams and complete runtime",
        ],
        outer=outer,
        bits=224,
        flint=flint.__version__,
        weld=check_weld(),
        caps=caps(),
        tips=terminal_strip(),
        tile=tile(basis) if basis else None,
    )


def geometry(d, s):
    geo, channels, s1, linf = s["arch"]
    for a, b in zip(["F1", "F2"], [(".108", ".184"), (".172", ".270")]):
        assert R(geo[a]["max_grad_all_ub"]) < R(b[0])
        assert R(geo[a]["max_r_pow_0p36_D2_all_ub"]) < R(b[1])
    for ch in ("inc48", "e8"):
        g = channels[ch]
        for i in range(5):
            assert R(g["edge_run_per_order_energy_ub"][i]) + R(
                g["cap_per_order_energy_ub"][i]
            ) < R("4e-20")
    # geometry of projected endpoints
    clear = []
    for ix, v in enumerate(vertices):
        full = v + [[x, -y] for x, y in v[:0:-1]]
        minpair = min(
            norm(sub(a, b)).lower() for j, a in enumerate(full) for b in full[:j]
        )
        gap = (
            min(
                (
                    (v[1][0] - v[0][0]).lower(),
                    (v[2][0] - v[1][0]).lower(),
                    v[1][1].lower(),
                    v[2][1].lower(),
                )
            )
            if ix == 0
            else min((v[0][0] - v[1][0]).lower(), v[1][0].lower(), v[2][1].lower())
        )
        clear.append((down(minpair), down(gap)))
    signs = projected()
    farther = far()
    shift = shifted(d, s1)
    assert all(
        R(x) < R(y)
        for x, y in zip(
            geo["F2"]["per_corner_max_r_pow_0p36_D2_r_le_0p065_ub"],
            [".27", ".184", ".055"],
        )
    )
    assert all(
        R(linf[k]) < R(t)
        for k, t in zip(
            ["inc48", "e8", "ang48", "e24", "e12"],
            ["2e-17", "1e-17", "1e-14", "1e-14", "1e-14"],
        )
    )
    assert all(
        R(channels[k]["edge_run_per_order_energy_ub"][3])
        + R(channels[k]["cap_per_order_energy_ub"][3])
        < R("1e-26")
        for k in ("inc48", "e8")
    )
    replay = p.panels()
    assert R(replay["length"][1]) < R(".417")
    a, b = vertices[0][2]
    v = vertices[1][2][1]
    assert (
        2 * b > R(".58")
        and 2 * b < R(".586")
        and 2 * v > R(".318")
        and 2 * v < R(".319")
    )
    slope = R(".108") / (2 - R(".108"))
    speed = (1 + 5 * slope**2).sqrt()
    assert speed * 2 * b < R(".60")
    tip = f1frames[2]
    pv = tip.gv
    assert pv + R(".1841") * speed * b ** R(".64") / (R(".64") * R("1.64")) < 0
    s0 = limbs(d["jet_qd4_hex"][2])
    A = norm([s0, s0 - p.bk, s0 - p.ak])
    assert A > R(".48") and A / (1 - 2 * R(".108") ** 2 / R(".6")).sqrt() + R(
        "1e-9"
    ) < R(".51")
    assert R(".1841") / R(".9") ** R(".36") < R(".192")
    assert R(".2701") / R(".9") ** R(".36") < R(".281")
    assert R(".0551") / R(".9") ** R(".36") < R(".058")
    assert R(".192") * R("1.74") < R(".35") and 2 * R(".192") / R("1.72") < R(".24")
    assert R(".281") * R(".58") < R(".18") and R(".192") * R(".58") < R(".12")
    assert R(".4") * R(".031") ** R(".64") / R(".64") / R("1.64") < R(".042")
    assert R(".985") - R(".042") > R(".9")
    rr = whole_caps()
    assert R(".03") * R("1.161") < R(".035")
    return dict(
        status="[PROVED] first-order guards only, using locked S20v2 bounds",
        clearance=[
            dict(
                pair_lower=down(R(x) - R(".07")),
                other_edge_lower=down(R(y) - R(".035")),
            )
            for x, y in clear
        ],
        projected_cross_lower=signs,
        far=farther,
        shift=shift,
        e24_branch=replay,
        first_order=rr,
    )


def projected():
    P, Q = F1axes
    tests = []
    N = unit(cross(P[2], Q[2]))
    if N[0] < 0:
        N = mul(-1, N)

    # rotation of null space by the two slope perturbations.
    # sharpen via multilinear vertex evaluation
    def normal(axis, u, v):
        return sub(axis[2], add(mul(u, axis[0]), mul(v, axis[1])))

    def points(i, j, k, l):
        n = cross(normal(P, i, j), normal(Q, k, l))
        return mul(1 if dot(n, N) > 0 else -1, n)

    corners = [points(*t) for t in product([-R(".108"), R(".108")], repeat=4)]
    for (X, Y), sx, sy in zip((P[:2], Q[:2], (p.U, p.V)), (-1, 1, -1), (1, 1, -1)):
        u = min((sx * dot(n, X)).lower() for n in corners)
        v = min((sy * dot(n, Y)).lower() for n in corners)
        assert (
            u > R(".29")
            and v > R(".02")
            and max(upper(dot(n, Y)) for n in corners) < R(".93")
        )
        tests.append([down(u), down(v)])
    assert all(dot(q, N) > R(".6") for q in corners)
    assert all(
        dot(cross(normal(P, i, j), normal(Q, k, l)), N) < 0
        for i, j, k, l in product([-R(".108"), R(".108")], repeat=4)
    )
    return tests


def far():
    top = [zero] * 5
    n = 0
    for ix, sg in [(0, 0), (1, 0), (1, 1), (2, 1)]:
        ff = f1frames[ix]
        T = ff.T[sg]
        u, v = add([ff.u, ff.v], mul(hull(".024", ".031"), T))
        u, v = u + sym(R(".0018")), v + sym(R(".0018"))
        for j, sgn in [(0, 1), (1, 1), (2, 1), (1, -1), (2, -1)]:
            if j == ix and sgn == 1:
                continue
            f = f1frames[j]

            def box(u, v, depth):
                nonlocal n
                try:
                    rec = {}
                    f.chart(u, v, None, {}, rec)
                    w = rec[None][0]
                    x = f.xu * (u - f.u) + f.xv * (v - f.v) - f.ax * w
                    y = f.yu * (u - f.u) + f.yv * (v - f.v) - f.ay * w
                    _, wx, wy = f.W(x, y)
                    p.require(abs(wx * f.ax + wy * f.ay) < R(".8"))
                    z = [
                        (x * x + y * y).sqrt(),
                        abs((y / x).atan()),
                        abs(w),
                        frob([wx, wy]),
                        abs(wx * f.ax + wy * f.ay),
                    ]
                    assert z[0] > R(".35")
                    for k, q in enumerate(z):
                        top[k] = max(top[k], upper(q))
                    n += 1
                except p.Split:
                    assert depth < 12
                    if u.rad() > v.rad():
                        box(u.lower().union(u.mid()), v, depth + 1)
                        box(u.mid().union(u.upper()), v, depth + 1)
                    else:
                        box(u, v.lower().union(v.mid()), depth + 1)
                        box(u, v.mid().union(v.upper()), depth + 1)

            box(u, v * sgn, 0)
    assert all(x < R(y) for x, y in zip(top, [".85", "1.1", ".06", ".4", ".04"]))
    return dict(boxes=n, upper=list(map(up, top)))


def shifted(d, s):
    # W jet bounds on tangent annuli. scaled by s^(1.64-j) on near disk
    def conv(a, b):
        return [
            sum(comb(j, t) * a[t] * b[j - t] for t in range(j + 1)) for j in range(4)
        ]

    near = [zero] * 4
    far = [zero] * 4
    for f in f1frames:
        for t0, lo, hi, tgt in [
            (R(".031"), R(".85"), R("1.1"), near),
            (one, R(".35"), R(".85"), far),
        ]:
            vals = [zero] * 4
            for (a, b, j, k, d0, d1, kind), val in f.W.data:
                n = a + b * nu
                h = d0 + d1 * nu
                base = conv(
                    *[
                        [abs(fall((n + sg * h) / 2, i)) for i in range(4)]
                        for sg in [-1, 1]
                    ]
                )
                for q0 in [R(4)] * j + [R("1.2")] * k:
                    base = conv(base, [q0, 1, 1, 2])
                if t0 < 1:
                    assert (n - R("1.64")) * 3 > j
                vals = add(
                    vals,
                    [
                        abs(val) * t0 ** (n - R("1.64")) * hi**n * base[i] / lo**i
                        for i in range(4)
                    ],
                )
            for j in range(4):
                tgt[j] = max(tgt[j], upper(vals[j]))
    assert all(
        x < R(y)
        for x, y in zip(
            near + far, [".13", ".25", ".22", ".08", ".35", "5", "64", "880"]
        )
    )
    assert all(
        abs(f.ic) < R("1.01") and norm([f.ax, f.ay]) < R(".11") for f in f1frames
    )
    assert all(r - l > R(".96") for l, r in p.knots)
    for j in range(3):
        a = p.knots[j][0]
        b = p.knots[j + 1][1]
        assert (b - a) / 2 > 1 and (
            8 * (b - a) / 2 + R("2.75") * (a + b) / 2 - 3 * b
        ).exp() < R("1e6")
    assert (s["u_mid"], s["u_rad"], s["v_rad"], s["n_bulk"], s["c0_param"]) == (
        -0.056,
        0.39,
        0.415,
        625,
        0.45,
    )
    assert (s["rot_c"], s["rot_s"]) == (
        [math.cos(x) for x in (0, 1.153, 2.464)],
        [math.sin(x) for x in (0, 1.153, 2.464)],
    )
    assert sum(abs(limbs(q)) for q in d["c1_lin_qd4_hex"][:625]) < 4
    assert sum(abs(limbs(q)) for q in d["c1_lin_qd4_hex"][625:]) < R("1e-9")
    assert (
        max(s["ring_a"]) <= 15
        and max(s["ring_b"]) <= 25
        and max(s["bulk_i"] + s["bulk_j"]) <= 48
    )
    return list(map(up, near + far))


def whole_caps():
    # defects estimated from integrated geodesic curvature and normal variation
    data = {
        "12": (".58", ".60", ".12", ".20"),
        "24": (".415", ".417", ".18", ".29"),
        "1": (".48", ".51", ".35", ".20"),
        "2": (".48", ".51", ".24", ".21"),
        "8": (".318", ".319", "0", ".06"),
    }
    bounds = [[R(s) for s in v] for v in data.values()]
    data = dict(zip(data, bounds))
    result = {}
    for ix, pair in enumerate(
        [("1", "1"), ("1", "1"), ("12", "1"), ("24", "24"), ("24", "2"), ("8", "2")]
    ):
        t0 = clock()
        top = [zero] * 5
        det = abs(frames[ix][4])
        g = norm(frames[ix][0])
        for j in range(64):
            t = hull(j, j + 1) / 64
            theta = (t - one / 2) * alpha
            base = C(theta.cos(), theta.sin())
            for i in range(32):
                r = hull(i, i + 1) * R(".03") / 32
                pos = base
                rad = ang = C(0)
                P = R(0)
                Q = R(0)
                J = R(0)
                for h, side in enumerate(pair):
                    sign = 1 - 2 * h
                    z = t if h == 0 else 1 - t
                    T = C((alpha / 2).cos(), -sign * (alpha / 2).sin())
                    I = sign * C(0, 1) * T
                    l0, l1, k, w = data[side]
                    a = 1 / (1 + r / l0.union(l1))
                    b = a * a
                    c = b * (2 * a - 1)
                    H = (1 - z) ** 2 * (1 + 2 * z)
                    K = alpha * z * (1 - z) ** 2
                    dH = -6 * sign * z * (1 - z) / alpha
                    dK = sign * (1 - z) * (1 - 3 * z)
                    pos += T * (a - 1) * H + I * (b - 1) * K
                    rad += T * (b - 1) * H + I * (c - 1) * K
                    ang += T * (a - 1) * dH + I * (b - 1) * dK
                    # T' = k I + h nu, I' = -k T + tau nu
                    m = (r * a).abs_upper() ** R(".64") / R(".64")
                    vel = (k * k + w * w).sqrt()
                    err = (k * vel + w * w) * m / det
                    errT = w * g + err / 2
                    errN = w * g + err / 2
                    errNp = w * g + err
                    P += m * (
                        abs(H * a) * (k + errT) / R("1.64") + abs(K * b) * (k + errN)
                    )
                    rem = m * (
                        abs(H * b) * errT
                        + abs(K * c) * errN
                        + abs(K * b * b / a) * R(".64") * errNp
                        + abs(dH * a) * errT / R("1.64")
                        + abs(dK * b) * errN
                    )
                    for sg in [-1, 1]:
                        # z and zbar coefficients of DF, divided by 2 at the end
                        # compute in (T,I) with i*T=sign*I
                        x = H * b - sg * sign * dK * b
                        y = -K * c
                        charge = (
                            (
                                abs(C(y, x)) * (one - one / R("1.64"))
                                + abs(C(y - sg * sign * dH * a, x)) / R("1.64")
                                + abs(K * b * b / a) * R(".64")
                            )
                            * k
                            * m
                        )
                        if sg == 1:
                            Q += charge + rem
                        else:
                            J += charge + rem
                kmax = abs(pos).abs_upper() + P
                kmin = (abs(pos).abs_lower() - P) * det
                conformal = base + (rad - C(0, 1) * ang) / 2
                anti = (rad + C(0, 1) * ang) / 2
                U = abs(conformal).abs_upper() + J / 2
                V = abs(anti).abs_upper() + Q / 2
                u = abs(conformal).abs_lower() - J / 2
                dis = abs((rad - C(0, 1) * ang) / 2) + J / 2 + V
                assert dis < 1 and u > V and kmin > 0
                f0 = (det * U * U / kmin).sqrt()
                fg = (kmax * (u + V) / (u - V) / det).sqrt()
                vals = [dis, kmax, 1 / (det * (u - V) ** 2), f0, fg]
                top = [max(a, upper(b)) for a, b in zip(top, vals)]
        assert all(x < R(y) for x, y in zip(top, ["1", "1.161", "5", "1.194", "1.194"]))
        result[names[ix]] = dict(
            P_inverse_perturbation=up(top[0]),
            d_over_r=up(top[1]),
            abs_det_lower=down(1 / top[2]),
            force=up(max(top[3:])),
            boxes=2048,
            seconds=clock() - t0,
        )
    return result


def geometry_strip():
    t = clock()
    # normalized by lambda*rho, the modulus of the logistic derivative
    # rather than rho. theta = argument of logistic derivative
    angle = zero
    loss = zero
    defect = zero
    push = zero
    for i, j in product(range(192), range(96)):
        q = hull(i, i + 1) / 192
        y = hull(j, j + 1) * R(".9") / 96
        s, c = y.sin_cos()
        den = 1 + 2 * q * c + q * q
        # p=a/L nearer tip
        P = q * (q + c) / den
        v = q * s / den
        t1 = s / (q + c)  # v/a
        h = s * den / ((q + c) * (1 + q * c))  # v/R
        hy = den / ((q + c) * (1 + q * c))  # (v/R)/y upper
        cos = ((1 + q * q) * c + 2 * q) / den
        sin = (1 - q * q) * s / den
        # r^(-.36) at either end with d>=.52*min(s,L-s)
        # use R Lipschitz and near distance log Lipschitz
        pmax = min(upper(P), R(".5"))

        def curvature(L):
            return (L * pmax) ** R(".64") * R(".52") ** R("-.36")

        def A(L, coeff):
            # shifted p moves by a factor exp(.225) at most
            near = curvature(L) * (1 - P) * R(".225").exp()
            return coeff * min(
                upper(near), upper((L / 4) ** R(".64") * R(".52") ** R("-.36"))
            )

        a = A(R(".417"), R(".21"))
        # |A| <= (.58+.172)*.271 R d^(-.36)
        B = h * h / 2
        M = R(".36") * curvature(R(".417")) * t1
        U = R("9.844") * hy * h * a / 2
        # partial y at fixed u from dilation of kernel
        W = hy * h * a / 2 * 2
        X = M * abs(cos) + a * abs(h * sin - B * (1 - 2 * P) * cos) + U * abs(cos)
        Y = M * abs(sin) + a * abs(h * cos + B * (1 - 2 * P) * sin) + U * abs(sin) + W
        # dw/dy kernel term above is multiplied by R/|logistic'| <= 1
        assert den > 0
        minc = R(".98") * cos - R(".2") * abs(sin) - X
        loss = max(loss, upper(1 - minc))
        defect = max(defect, upper(frob([X, Y])))
        # angular claim also covers e48 on F2
        L = R(".51")
        a = A(L, R(".31"))
        push = max(push, upper((v + v * h * a / 2)))
        factor = (
            R(".4")
            * (R(".85") if pmax < R(".30") else R(".52")) ** R("-.36")
            * L ** R(".64")
            / R(".64")
        )
        I = factor * pmax ** R(".64")
        for near in [True, False]:
            if near:
                peak = I
                mean = I / R("1.64")
                tan = t1
            else:
                factor = R(".4") * R(".52") ** R("-.36") * L ** R(".64") / R(".64")
                half = R(".5")
                m = half ** R(".64")
                peak = factor * (2 * m - P.abs_lower() ** R(".64"))
                mean = (
                    factor
                    * (2 * m * (half - P) + upper(P) ** R("1.64") / R("1.64"))
                    / (1 - P)
                )
                tan = s * q / (1 + c * q)
            err = (
                upper((mean + tan * peak + tan * h * a / 2) / R(".985"))
                / (1 + tan.abs_lower() ** 2).sqrt()
            )
            new = upper(tan.atan() + err.asin())
            if new > angle:
                angle = new
    assert angle < alpha / 2 and loss < 1 and defect < R(".985")
    D, A, U = vertices[1]
    # opposite strip support along (1,1); monotone projections on 48
    root2 = R(2).sqrt()
    gap = (
        min(sum(D).lower(), sum(A).lower())
        - root2 * (R(".019") + push * (R(".417") + R(".51")))
        - A[0]
        + U[1]
    ) / root2
    axis = A[0] - push * R(".417")
    assert gap > 0 and axis > 0
    return dict(
        status="[PROVED] complete e24 first-order geometry",
        boxes=192 * 96,
        minimum_chord=down(1 - loss),
        minimum_det=down((R(".985") - defect) ** 2),
        max_angle_in_tip_frame=up(angle),
        adjacent_gap_in_tip_frame=down(alpha - 2 * angle),
        opposite_48_projection_gap=down(gap),
        axis_gap=down(axis),
        seconds=clock() - t,
    )


if __name__ == "__main__":
    print(
        json.dumps(backend(*json.load(sys.stdin)))
    ) if "--arb" in sys.argv else driver()
