#!/usr/bin/env python3
"""[PROVED] Exact rational B1 scalar and representation checks on pinned Goal A.
[CONDITIONAL] The CR threshold and coercivity require the B2 pencil checks.
[OPEN] This program does not certify any matrix inertia or rerun Goal A.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations, product
import json
from math import factorial, prod
import os
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
MASTER = "59c582ade66146af21d4ea6a1eca35ae924e2559ab93f3329c65829ce7d54f79"
CERT = Path(__file__).resolve().parents[1] / "cert"
R = F(".14")
r = F("4.502612e-8")
z = F("1.02")


def root(x, n=2):
    """[PROVED] Upper nth root to absolute error at most 1e-24."""
    x = F(x)
    assert x >= 0
    if x == 0:
        return F(0)
    s = 10**24
    a, b = 0, s
    while F(b, s)**n < x:
        b *= 2
    while b-a > 1:
        m = (a+b)//2
        if F(m, s)**n < x:
            a = m
        else:
            b = m
    assert F(b, s)**n >= x
    return F(b, s)


def display(tag, **items):
    # [PROVED] Each printed decimal is exact. Round up except for named lower bounds.
    low = {"alpha_G", "mu_cert", "c0", "L2_lower", "lambda4_projected", "c0_projected"}
    out = []
    for k, x in items.items():
        assert x >= 0
        s = 10**14
        n = (x*s)//1 if k in low else -((-x*s)//1)
        out.append(f"{k}={n//s}.{n%s:014d}")
    print(tag, *out)


def inputs():
    def read(name, digest):
        blob = (CERT/name).read_bytes()
        assert sha256(blob).hexdigest() == digest
        return json.loads(blob, parse_float=F)
    m = read("goal_a_master_cert.json", MASTER)
    a = m["closure_direct"]
    assert a["r_exist_upper"] <= r and a["L_L_upper"] <= 1629 and a["M_R_upper"] <= 5947

    def c1(name):
        f = "c1_" + name + "_cert.json"
        obj = read(f, m["pins"]["research_v2/cert/" + f])
        assert obj["bits"] == 224
        return obj
    curves, charts, bulk = map(c1, ("curves", "charts", "bulk"))
    assert bulk["replacement_status"].startswith("[PROVED]")
    assert min(map(F, bulk["coning"]["planar_mirror_lower"])) > F(".18")
    assert F(bulk["combined"]["A3_quarter"][1])*4 < F(".56")
    assert all(x <= F(y) for x, y in zip(charts["weld"]["regular"]["whole"],
                                        ["1.49e-17", "4.573e-15", "1.389e-12", "2.744e-7"], strict=True))
    g = curves["geometry"]
    for f in ("F1", "F2"):
        u = bulk["faces"][f]["upper"]
        assert u["p"] < F(".175") and u["d^.36_Hess"] < F(".225")
        assert F(bulk["faces"][f]["A"][1]) < F(".44")
        assert g[f]["support_min"] > F(".24") and g[f]["radius_max"] < F(".45")
    for k in ("12", "24", "a", "b", "2", "8"):
        assert g[k]["dev"] < F(".05") and g[k]["ka"] < F(".028")
        assert g[k]["k36"] < (F(".073") if k in ("12", "24") else F(".108"))
    for cap in curves["caps"].values():
        l, h = cap["omega"]
        assert l > F("1.85") and h/l < F("1.032")
    print("[PROVED] Goal A master and consumed C1 certificates match the pinned hashes", flush=True)


def incidence_witnesses(child=False):
    """[PROVED] Optional read-only 224-bit point checks using the pinned C1 evaluator."""
    repo = CERT.parents[1]
    master = (CERT/"goal_a_master_cert.json").read_bytes()
    assert sha256(master).hexdigest() == MASTER
    pins = json.loads(master)["pins"]
    for path in ("research_v2/cert/c1_curves_and_traces.py",
                 "research_v2/cert/c1_curves_cert.json",
                 "research_v2/verify_p8b_interval_pilot.py",
                 "experiments/scripts/s20v2_gate20a2a_certify_surrogate.py"):
        assert sha256((repo/path).read_bytes()).hexdigest() == pins[path]
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(CERT))
    import c1_curves_and_traces as g
    if child:
        g.init(*json.load(sys.stdin))
        assert g.flint.ctx.prec == 224
        tables = json.loads((CERT/"c1_curves_cert.json").read_bytes())["tables"]

        def panel(key, j):
            x, y = [g.R((m, e)) for m,e,*_ in tables[key][j:j+2]]
            assert x < y
            return (x+y)/2, y-x

        c, h = panel("48", 953)
        results = list(g.candidates("48", c, h, 32))
        assert len(results) == 1
        # [PROVED] Q is the original two-F1 root, before the normal shift.
        _, _, _, Q, _, factor, regimes, _ = results[0]
        u, v, H = g.proj("2", Q)
        gap = (g.base("2", u, v, regimes[2])[0]-H).eval(g.Z)
        assert factor < g.R(".001") and g.R("8.4095e-18") < gap < g.R("8.4096e-18")
        print("[PROVED] e48 original F2 height residual", gap)
        c, h = panel("8", 100)
        g.deg(24)
        v0 = g.corners[1][2].v
        u, v = g.TM(g.Z), g.TM(g.J([v0*c, v0*h]))
        regimes = list(g.choices("8", u, v))
        assert len(regimes) == 1
        gap = g.base("8", u, v, regimes[0], None, False)[0].eval(g.Z)
        assert g.R("-3.550e-21") < gap < g.R("-3.549e-21")
        print("[PROVED] e8 original axial height residual", gap)
        return

    # [PROVED] Reconstruct the locked coefficients as in C1.1's driver.
    sys.path.insert(0, str(repo/"experiments/scripts"))
    import mpmath as mp
    import s20v2_gate20a2a_certify_surrogate as gate
    mp.iv.prec = mp.mp.prec = g.BITS
    files = [gate.SURROGATE_JSON, gate.LTPS_JSON]
    assert [sha256(f.read_bytes()).hexdigest() for f in files] == g.SHA[:2]
    data, lt = [json.loads(f.read_bytes()) for f in files]
    orbit, check = gate.build_exact_ltps_iv(data, lt)
    assert check["status"] == "PASS"
    coeffs = [[(k, [list(map(int,w)) for w in z._mpi_]) for k,z in orbit[o][i].items()]
              for o,i in g.SITES]
    spec = [{k:v.tolist() if hasattr(v,"tolist") else v
             for k,v in gate.build_face_ring_spec_arrays(data["ansatz"], f).items()}
            for f in (0,1)]
    packages = sorted((Path.home()/".cache/uv/archive-v0").glob(
        "*/lib/python3.13/site-packages/python_flint-0.9.0.dist-info"))
    exe = Path.home()/".local/share/uv/python/cpython-3.13-macos-aarch64-none/bin/python3.13"
    if not packages or not exe.exists():
        raise RuntimeError("The optional incidence replay needs C1's cached python-flint 0.9.0")
    subprocess.run([str(exe), "-B", str(Path(__file__).resolve()), "--arb-child"],
                   input=json.dumps([data,spec,coeffs]), text=True, check=True,
                   env=dict(os.environ, PYTHONPATH=str(packages[0].parent)))


def embedding(h, rad, t):
    # [PROVED] Squared L4 and trace L4 norms in units E_planar + t² M_planar.
    a, b, c = 2/h, rad/h, F(".354")
    assert 8*c*c > 1
    v4 = c*(a/t**2+(1+b)/t)
    v6 = c*v4*(a/t+3*(1+b))
    return v4, root(a*v4**2+4*b*v6)


def bridge(weld):
    # [PROVED] weld=True compares with raw heights on *welded feet*.
    h, rad = F(".18"), F(".66")
    w0, w1, w2 = (F("2e-17"), F("7e-15"), F("3e-12")) if weld else (0, 0, 0)
    e = 2*r+w1
    q = 1/(1-e)
    flat = (F("2.8")+2*rad)*r/h
    assert flat > e
    j = 2*flat+flat**2
    g = 2*flat/(1-flat)
    display("[PROVED]", pos=F("2.8")*r+w0, curved_D=e, flat_D=flat, normal=q*e,
            inv_metric=1/(1-flat)**2-1, J_relative=j, J_absolute=z*j,
            G_relative=g, L2_lower=1-flat)
    # [PROVED] BV by zero extension. 0.354 > 1/(2 sqrt(2)).
    tr_sq = (F("1.30")/F(".70")+1)/F(".98")
    c4, ct = root(F(".354")*(1+tr_sq)), root(tr_sq)
    b4, bt = embedding(h, rad, F(1))
    display("[PROVED]", C4=c4, Ctr=ct, H1_L4=root(b4), H1_trace_L4=root(bt))
    # [PROVED] d^(-.36) moments on a pentagon, 5 disks and 10 end arcs.
    b = F(".23")
    def pow25(x, k):
        return root(x**k, 25)
    H = b*root(F(".45")*pow25(R, -36)+10*pow25(R, 14)/F(".56"), 4)
    T = b*root(3*pow25(R, -18)+10*F("1.05")*pow25(R, 7)/F(".28"))
    # [PROVED] Full face area < 1, perimeter < 3 on F1,F2.
    d4, dt = c4*r+w2, ct*r+2*w2
    dA = q**2*d4+3*q**3*e*H
    dk = q**2*dt+5*q**3*e*T
    bulk = z*((1+e)**2*dA*(2*H+dA)+(2*e+e**2)*H**2)
    edge = z*root(8)*((1+e)*dk+e*T)
    t = F(12)
    v4, vt = embedding(h, rad, t)
    loss = bulk*v4+edge*vt
    eg, em = g+z*loss, t*t*loss
    ev = j*root(2*14*F(".56"))
    display("[PROVED]", Hess_L4=H, Hess_trace_L2=T, dA=dA, dk=dk,
            bulk_L2=bulk, edge_L2=edge, eps_grad=eg, eps_mass=em, eps_vol=ev)
    return j, g, eg, em


def garding():
    # [PROVED] Uniform sign-free reference caps. The analytic checks are in §4.
    a, b = F(".004"), F(".12")
    w, beta, s = F(".84"), F(".64"), F("1.03")
    assert root(2**2*F(".23")**2/3)*root(F(".97")**-9, 25) < F(".27")
    assert F("1.032")*(F("1.032")+F(".05"))**2 < F("1.25")
    assert F("1.01")*F(".108")*root(R**16, 25)/beta < F(".049")
    assert F("2.45")*F("1.01")*F(".073")*root(R**16, 25)/beta < F(".085")
    for turn, shear in [(F(".049"), F(".05")), (F(".085"), F(".086"))]:
        assert turn/(1-turn**2/2) < shear and (1+shear)**2 < F("1.25")
    assert 1/(1-F(".1")**2/2) < F("1.01")
    assert z/(1-F(".1")**2/2) < s and F(".98")*(1-F(".1")**2/2) > F(".97")
    assert F("1.91")-2*F(".085") > 2*w
    assert s*R < F(".318")/2 and F(".5")**2+F(".416")**2 < F(".66")**2
    log_ub = F("3.402")
    assert sum(log_ub**k/factorial(k) for k in range(21)) > b/a
    # [PROVED] Discard positive c_avg. eta_ang is a free positive scalar.
    i1 = root(a**16, 25)/beta
    i2 = root(a**32, 25)/(2*beta)
    l1, l2 = i1*(log_ub+1/beta), i2*(log_ub+1/(2*beta))
    cq, ca = F(".27"), F(".23")**2
    cg, cm, eta = F(2), F(4), F(".18")
    ge = s*max(cg*(cq*l1/w+cq**2*l2/eta), eta)
    me = s*cm*(cq*i1/w+cq**2*i2/eta)/(b*b-a*a)
    cost = z*z*F("1.25")*(ge+ca*z*cg*l2)
    ann = F("1.25")*(me+ca*z*cm*i2/(b*b-a*a))
    Q = cq*root(a**-9, 25)
    V = ca*root(a**-18, 25)+ann
    split = F(".37")
    c1 = z*F(".66")*root(z)/F(".18")
    C = V+Q*2*z/F(".18")+(c1*Q)**2/split
    alpha = 1-cost-split
    display("[PROVED]", eta_cap=cost, V_ann=ann, Q_outer=Q, alpha_G=alpha, C_G=C)
    return alpha, C


def transfer(j, g, eg, em, alpha, C):
    # [PROVED] Coefficients for the actual foam independently of any inertia run.
    assert alpha > eg
    ag, cg = (alpha-eg)/(1+g), (C+em)/(1-j)
    mq = max((2-alpha+eg)/(1-g), cg)
    display("[PROVED]", alpha_G=ag, C_G=cg, M_Q=mq)
    # [CONDITIONAL] B2 target envelopes for each block, inclusive.
    def projected(lam, k, gamma, delta2):
        tau = F(".9")
        pen = 24*(1+tau)*k*gamma
        defect = 24*(1+1/tau)*((1+j)*root(delta2)+j*root(gamma))**2
        assert pen < 1
        m = lam/(1+k*lam/(1-pen))-defect
        mu = ((1-eg/alpha)*m-em-eg*C/alpha)/(1+j)
        assert mu > 0
        return mu, ag*mu/(mu+cg+ag), pen, defect

    mu, c0, pen, defect = projected(F("1.5"), F(".0005"), F("2.3"), F(".005"))
    assert mu > F("1.23928") and c0 > F(".00264677")
    display("[CONDITIONAL]", penalty=pen, defect=defect, mu_cert=mu, c0=c0)
    # [MEASURED] Rounded pilot summaries from §11, not verified enclosures.
    # [PROVED] The scalar operations applied to those inputs are exact rational bounds.
    for label, crossings in (
        ("base", ["7.607","5.978","1.818","1.820","2.371","2.160","8.062","8.062"]),
        ("stress", ["7.489","5.838","1.619","1.688","2.201","2.002","7.931","7.931"]),
    ):
        rows = [(F("2.137"), F(".00256"))]*2 + [(0,0), (F("1.07"), F(".001337"))] + [(0,0)]*4
        assert len(crossings) == len(rows)
        mu, c0, *_ = min(projected(F(x), F(".000255"), gamma, delta2)
                         for x, (gamma, delta2) in zip(crossings, rows))
        display("[MEASURED] "+label, lambda4_projected=mu, c0_projected=c0)


def uniqueness():
    m = F(5947)
    rho = m*1629*r
    full = m*1629*F("1e-7")
    assert 2*rho < 1 and full < 1
    display("[PROVED]", rho=rho, reverse=rho/(1-rho), full_ball=full)
    display("[CONDITIONAL]", inverse=m/(1-rho))


def characters():
    """[PROVED] Formal corner labels and cell permutations. No geometric rounding."""
    cells = [(0,0,0), (100,100,100), (50,0,100), (150,0,100),
             (100,50,0), (100,150,0), (0,100,50), (0,100,150)]
    # [PROVED] 4 distinct symbols, each with a free orbit under ± and +100.
    a, b, t, h = 62, 29, 39, 63
    assert len({(s*x+d) % 200 for x in (a,b,t,h,0,50)
                for s in (-1,1) for d in (0,100)}) == 20
    A, D, U = (0,b,a), (0,50,100), (t,t,t)
    S = (0,0,h)
    reps = [(((a,0,b), S, U, A), (0,2)),
            (((50,50,50), D, U, A), (2,6)),
            (((0,0,100), D, S, A), (3,2))]
    patches, sides = {}, defaultdict(list)
    group = {}
    for p in permutations(range(3)):
        parity = sum(x > y for i,x in enumerate(p) for y in p[i+1:]) % 2
        for s in product((1,-1), repeat=3):
            def move(x, p=p, s=s, parity=parity):
                return tuple((s[i]*x[p[i]]+100*parity) % 200 for i in range(3))
            perm = [cells.index(move(x)) for x in cells]
            for corners, pair in reps:
                k = tuple(map(move, corners))
                v = tuple(sorted(perm[c] for c in pair))
                assert patches.setdefault(k, v) == v
            if p[2] == 2:
                group[s+(1-2*parity,)] = move, perm
    assert len(patches) == 120
    for (u,v,w,x), pair in patches.items():
        for edge in ((u,v),(u,w),(v,x),(w,x)):
            sides[tuple(sorted(edge))].append(pair)
    assert Counter(map(len,sides.values())) == {2:72,3:112}
    for pairs in sides.values():
        assert len(set(pairs)) == len(set(sum(pairs, ()))) - (len(pairs)==2)
    rows = {
        (1,1,1,1): [(3,3,-1,-1,-1,-1,-1,-1), (0,0,1,1,1,1,-2,-2)],
        (1,1,1,-1): [(1,-1,0,0,0,0,0,0), (0,0,1,1,-1,-1,0,0)],
        (1,1,-1,-1): [(0,0,0,0,0,0,1,-1)],
    }
    data = {}
    for elem, (move, perm) in group.items():
        def sign(pair):
            return 1 if perm[pair[0]] < perm[pair[1]] else -1
        tr_p = sum(sign(pair) for k,pair in patches.items() if tuple(map(move,k)) == k)
        tr_s = 0
        for (u,v), pairs in sides.items():
            assert (move(u),move(v)) != (v,u)
            if (move(u),move(v)) != (u,v):
                continue
            if len(pairs) == 2:
                tr_s += sign(pairs[0])
            else:
                triple = sorted(set(sum(pairs, ())))
                f = sum(perm[i] == i for i in triple)
                tr_s += (-1 if f==1 else 1)*(f-1)
        data[elem] = tr_p, tr_s, sum(i==j for i,j in enumerate(perm))-1
    totals = [0]*3
    for x,y,u in product((1,-1),repeat=3):
        sig = (x,x,y,u)
        def chi(elem):
            return prod(c for c, e in zip(sig, elem) if e == -1)
        dims = [sum(chi(elem)*row[i] for elem,row in data.items()) for i in range(3)]
        assert all(d % 16 == 0 for d in dims)
        P, S, rank = (d//16 for d in dims)
        basis = rows.get(sig, [])
        assert len(basis) == rank
        for i, row in enumerate(basis):
            assert sum(row) == 0 and any(row)
            assert all(sum(a*b for a,b in zip(row,r)) == 0 for r in basis[:i])
            for elem, (_, perm) in group.items():
                assert all(row[perm[j]] == chi(elem)*v for j,v in enumerate(row))
        mult = 1 if x==y else 3
        counts = [P*(3*n*n-2*n)+S*n for n in (16,20)]
        totals = [a+mult*b for a,b in zip(totals, counts+[rank])]
        print("[PROVED]", "".join("+" if e==1 else "-" for e in sig),
              "N16, N20, rank, mult", *counts, rank, mult)
    assert totals == [360*n*n+56*n for n in (16,20)] + [7]


if __name__ == "__main__":
    if sys.argv[1:] == ["--arb-child"]:
        incidence_witnesses(child=True)
        sys.exit(0)
    if sys.argv[1:] not in ([], ["--incidence"]):
        sys.exit("usage: b1_bridge_check.py [--incidence]")
    inputs()
    if sys.argv[1:]:
        incidence_witnesses()
    characters()
    alpha, C = garding()
    for raw in (False, True):
        print("[PROVED] Reference", "raw heights on welded feet" if raw else "welded")
        transfer(*bridge(raw), alpha, C)
    uniqueness()
