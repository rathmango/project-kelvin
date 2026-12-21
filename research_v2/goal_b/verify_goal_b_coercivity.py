#!/usr/bin/env python3
"""Goal B. Replay the welded CR pencil and the one-sided integer inertia proof."""
import argparse
import bisect
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations, product
import json
from math import prod
from multiprocessing import get_context
import os
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Assertions required")
assert __debug__
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CERT = HERE.parent / "cert"
OUT = HERE / "goal_b_coercivity_cert.json"
NPZ = HERE / "goal_b_ldl_factors.npz"
MASTER = "59c582ade66146af21d4ea6a1eca35ae924e2559ab93f3329c65829ce7d54f79"
BRIDGE = "a2b0064811daf203a2a4a16e32606d90de0499243d933dfff6772387ea26a3c0"
sys.path[:0] = [str(HERE), str(CERT)]
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"


def backend():
    build = __name__ == "__main__" and not any(
        flag in sys.argv for flag in ("--verify", "--strict-resynth", "--negative-tests", "--help", "-h"))
    install = "Install python-flint==0.9.0, numpy, mpmath (and scipy for build)"
    try:
        import flint, numpy, mpmath
    except ImportError as exc:
        if __name__ != "__main__" or os.environ.get("B2_REEXEC"):
            raise RuntimeError(install) from exc
        home = Path.home()
        cache = home / ".cache/uv/archive-v0"
        exe = home / ".local/share/uv/python/cpython-3.13-macos-aarch64-none/bin/python3.13"
        if not cache.is_dir() or not exe.is_file():
            raise RuntimeError(install) from exc
        packages = ["python_flint-0.9.0", "mpmath-1.3.0", "numpy-2.5.5"]
        if build:
            packages.append("scipy-*")
        paths = []
        for key in packages:
            matches = sorted(cache.glob(f"*/lib/python3.13/site-packages/{key}.dist-info"))
            if not matches:
                raise RuntimeError(install) from exc
            paths.append(matches[0].parent)
        os.execve(exe, [str(exe), "-B", str(Path(__file__).resolve()), *sys.argv[1:]],
                  dict(os.environ, PYTHONPATH=os.pathsep.join(map(str, paths)), B2_REEXEC="1"))
    if build:
        try:
            import scipy
        except ImportError as exc:
            raise RuntimeError(install) from exc
    assert flint.__version__ == "0.9.0"
    flint.ctx.prec = 224
    flint.ctx.threads = 1


backend()
import flint
from flint import arb as R
import numpy as np
O, Z = R(1), R(0)
N = 20
half = (0, 6, 18, 38, 66, 110, 166, 230, 312, 405, 500)
T = [F(i, 1000) for i in half + tuple(1000-i for i in half[-2::-1])]
assert all(x+y == 1 for x, y in zip(T, reversed(T))) and len(T) == N+1


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def inputs():
    master = CERT/"goal_a_master_cert.json"
    assert sha(master) == MASTER and sha(HERE/"b1_bridge_check.py") == BRIDGE
    pins = json.loads(master.read_bytes())["pins"]
    assert len(pins) == 69
    for name, digest in pins.items():
        assert sha(ROOT/name) == digest, name
    import b1_bridge_check as b
    b.inputs()
    b.characters()
    for key in ("curves", "charts"):
        assert json.loads((CERT/f"c1_{key}_cert.json").read_bytes())["status"] == "[PROVED]"
    return pins


def center():
    import c1_curves_and_traces as g
    sys.path.insert(0, str(ROOT/"experiments/scripts"))
    import s20v2_gate20a2a_certify_surrogate as gate
    import mpmath as mp
    mp.iv.prec = mp.mp.prec = 224
    data, lt = [json.loads(f.read_bytes()) for f in (gate.SURROGATE_JSON, gate.LTPS_JSON)]
    orbit, check = gate.build_exact_ltps_iv(data, lt)
    assert check["status"] == "PASS"
    co = [[(k, [list(map(int,w)) for w in z._mpi_]) for k,z in orbit[o][i].items()]
          for o,i in g.SITES]
    sp = [{k:v.tolist() if hasattr(v,"tolist") else v
           for k,v in gate.build_face_ring_spec_arrays(data["ansatz"], f).items()} for f in (0,1)]
    return data, sp, co


def init(args):
    global g, nodes
    import c1_curves_and_traces as g
    g.init(*args)
    assert flint.ctx.prec == g.BITS == 224
    tables = json.loads((CERT/"c1_curves_cert.json").read_bytes())["tables"]
    nodes = {k: [fraction(R(tuple(x[:2]))) for x in rows] for k, rows in tables.items()}
    for k, tt in nodes.items():
        assert tt[0] == 0 and tt[-1] == 1
        for i, (a, b) in enumerate(zip(tt, tt[1:])):
            assert a < b
            assert (tables[k][i][6] == "T") == (a == 1-fraction(g.endpoint()) or
                                               (b == fraction(g.endpoint()) and k not in ("12", "8")))


def ar(x):
    return R(x.numerator)/x.denominator


def fraction(x):
    assert x.is_finite() and x.is_exact()
    m, e = map(int, x.man_exp())
    return F(m)*F(2)**e


def down(x, bits=48):
    assert x.is_finite()
    return F(int((x*(1 << bits)).lower().floor().unique_fmpz()), 1 << bits)


def up(x, bits=48):
    return -down(-x, bits)


def abs_hi(x):
    assert x.is_finite()
    return max((-x).upper(), x.upper())


def hull(rows):
    it = iter(rows)
    v = next(it)
    for w in it:
        v = g.hull(v, w)
    return v


def robin(k, velocity, jets):
    """Cyclic normals b,2,-a. At a mirror use n,-reflection(n),-sign(n_x)e_x."""
    normals, eta, kappas = [], [], []
    keys = "b2a" if k == "48" else [k]
    for name in keys:
        F0 = g.frames[name]
        u, v, _ = g.mv(F0, velocity)
        p, q, c, d, e = jets[name]
        # C1.2 whole-weld partial bounds, including the endpoint extension in B1 §3.
        p, q = [x+g.sym(R("4.573e-15")) for x in (p, q)]
        c, d, e = [x+g.sym(R("1.389e-12")) for x in (c, d, e)]
        sign = -1 if name == "a" else 1
        scale = (1+p*p+q*q).sqrt()
        nn = g.mul(sign/scale, g.mv(g.tr(F0), [-p, -q, O]))
        # Inverse graph metric applied to the outward planar normal.
        w = g.mul(g.side(name), [v, -u])
        z = g.dot([p, q], w)/scale**2
        x, y = w[0]-z*p, w[1]-z*q
        r = p*x+q*y
        length = (x*x+y*y+r*r).sqrt()
        eta.append(g.mv(g.tr(F0), [x/length, y/length, r/length]))
        normals.append(nn)
        kappas.append(sign*(c*x*x+2*d*x*y+e*y*y)/(length**2*scale))
    if k != "48":
        x, y, z = normals[0]
        s = 1 if k == "12" else -1
        assert s*x > R(".49")
        normals.extend(([x, -y, -z], [-s*O, Z, Z]))
        kappas.extend((-kappas[0], Z))
    q = {}
    for i, name in enumerate(keys):
        dot = g.dot(eta[i], g.sub(normals[(i+1)%3], normals[i-1]))
        # B1 §3.5: normal drift < 1e-7 and conormal drift < 4e-7.
        assert abs(dot) > R("1.7"), (k, name, dot)
        sigma = 1 if dot > 0 else -1
        if i:
            assert sigma == cycle
        cycle = sigma
        q[name] = sigma*(kappas[(i+1)%3]-kappas[i-1])/R(3).sqrt()
    if k != "48":
        q["flat"+k] = -2*q[k]
    return q, g.norm(velocity)


def terminal(k, i):
    # Read the one-sided planar velocities actually tested by pinned C1.1
    # in terminal(), via its public chord-deviation check.
    old, seen = g.deviation, {}
    names = "b2a" if k == "48" else [k]
    def capture(chord, velocity):
        seen[len(seen)] = velocity
        return old(chord, velocity)
    g.deviation = capture
    try:
        term = g.terminal(k, i)
    finally:
        g.deviation = old
    assert len(seen) == 2*len(names)
    pt = g.plane(k, g.tip(k, i))
    # Integrate from the common tip. Terminal pieces never carry regular Robin data.
    jets = {}
    for j, name in enumerate(names):
        v = seen[2*j]
        x = g.proj(name, pt)[:2]
        jets[name] = [g.add(x, g.mul(g.sym(g.endpoint()), v)), v]
    return term["root"], jets


def panel(job):
    assert flint.ctx.prec == 224
    k, i = job
    a, b = nodes[k][i:i+2]
    h, c = ar(b-a), ar((a+b)/2)
    if k == "8":
        if b != 1:
            g.axis_panel(ar(a), ar(b))
            v = g.TM(g.J([g.corners[1][2].v*c,g.corners[1][2].v*h]))
            u = g.TM(Z)
            for reg in g.choices("8",u,v):
                gap = -g.base("8",u,v,reg,None,False)[0]
                assert gap.eval(g.sym(O/2)).is_finite()
        else:
            assert a == 1-fraction(g.endpoint())
        return None
    if b == 1 or (a == 0 and k != "12"):
        root, jets = terminal(k, int(b == 1))
        return g.compress([root, root, Z, [[jets, {}, Z]]])
    # Collect raw graph jets at the shifted feet of the actual C1 continuations.
    # The F2 foot is unchanged under the exact transverse shift.
    orig, last = g.base, {}
    def capture(name, *args, **kw):
        value = orig(name, *args, **kw)
        last[name] = value
        return value
    g.base = capture
    parts = []
    n = max(1, -(-(b-a)*2048//1))
    try:
        for G, graphs, _, Q, broad, _, _, feet in g.candidates(k, c, h, 32):
            assert all(len(last[t]) == 6 for t in graphs)
            # Rebuild height discrepancies as in P4-C. C1.2 bounds their
            # complete masked extensions. No radius is assigned to a seam gap.
            for name in graphs:
                u,v,H = g.proj(name,G)
                foot = feet[name+"*" if name in ("a","b") else name]
                assert u.eval(Z).overlaps(foot[0].eval(Z)) and v.eval(Z).overlaps(foot[1].eval(Z))
                gap = (H-last[name][0]).eval(g.sym(O/2))
                assert gap.is_finite()
            pieces = []
            for j in range(n):
                z = (R(j)-R(n)/2)/n
                z1 = z+O/n
                t = z.union(z1)
                v = [x.eval(t, 1)/h for x in G]
                x = [p.eval((z+z1)/2) for p in G]
                jets = {s: [g.proj(s, x)[:2], g.mv(g.frames[s][:2], v)] for s in graphs}
                q, speed = {}, Z
                if a+(b-a)*F(j,n) < T[-2] and (k == "12" or a+(b-a)*F(j+1,n) > T[1]):
                    q, speed = robin(k, v, {s: [p.eval(t) for p in last[s][1:]] for s in graphs})
                    assert speed > 0
                pieces.append([jets, q, speed])
            parts.append([[x.eval(z) for x in Q] for z in (-O/2, O/2)] + [broad, pieces])
    finally:
        g.base = orig
    return g.compress(hull(parts))


# Square sides in order bottom, left, right, top. Negative orientation
# reverses the common physical parameter. Indexing is always exact.
SIDES = [(None, "a", "12", "-b"), (None, "8", "24", "-2"),
         (None, None, "flat24", "flat12")]
CORNERS = [(0, 0), (N-1, 0), (0, N-1), (N-1, N-1)]
SPLIT = 16
assert SPLIT & (SPLIT-1) == 0


def robin_bounds(q, speed, target=None, label=None):
    if target is None:
        pad = F(1, 1 << 28)
        return down(q, 28) - pad, up(q, 28) + pad, down(speed, 28) - pad, up(speed, 28) + pad
    q_lo, q_hi, spd_lo, spd_hi = map(ar, target)
    assert q_lo <= q.lower() and q.upper() <= q_hi, (
        "Robin coefficient",
        dict(label=label, lo_margin=float((q.lower() - q_lo).lower()),
             hi_margin=float((q_hi - q.upper()).lower())),
    )
    assert 0 < spd_lo <= speed.lower() and speed.upper() <= spd_hi, (
        "Robin speed",
        dict(label=label, lo_margin=float((speed.lower() - spd_lo).lower()),
             hi_margin=float((spd_hi - speed.upper()).lower())),
    )
    return target


def gather(results, targets=None):
    curves, edges = {}, {}
    for k in ("48", "24", "12"):
        tt = nodes[k]
        data, knots = [], [F(0)]
        last, old = None, None
        for i, (a, b) in enumerate(zip(tt, tt[1:])):
            left, right, tube, pieces = g.decompress(results[k, i])
            if last is not None:
                assert len(last) == len(left)
                assert max(g.mag(x-y) for x,y in zip(last,left)) < (old if tube == 0 else tube)/5, (k,i,last,left,tube,old)
            last, old = right, tube
            for j, row in enumerate(pieces):
                knots.append(a+(b-a)*F(j+1,len(pieces)))
                data.append(row)
        assert knots[-1] == 1 and all(x < y for x,y in zip(knots, knots[1:]))
        names = list("b2a") if k == "48" else [k,"flat"+k]
        for name in names:
            curves[name] = knots, data
        for j, (a,b) in enumerate(zip(T, T[1:])):
            if j == N-1 or (j == 0 and k != "12"):
                continue
            p = bisect.bisect_right(knots, a)-1
            r = bisect.bisect_left(knots, b)
            assert knots[p] <= a < b <= knots[r]
            Q, speed = hull([q,s] for _,q,s in data[p:r])
            assert speed > 0 and set(Q) == set(names)
            for name in names:
                target = None if targets is None else targets[name,j]
                edges[name,j] = robin_bounds(Q[name], speed, target, label=(name, j))
    assert len(edges) == 128 and (targets is None or edges.keys() == targets.keys())
    return curves, edges


def curved(curves, name, l, h):
    if name[0] == "-":
        x, v = curved(curves, name[1:], 1-h, 1-l)
        return x, g.mul(-1,v)
    if name == "8":
        d = g.corners[1][2].v
        return [Z, ar((l+h)/2)*d], [Z,d]
    if name.startswith("flat"):
        (u,v), (p,q) = curved(curves, name[4:], l,h)
        if name == "flat12":
            return [v,1-R(5).sqrt()*u], [q,-R(5).sqrt()*p]
        a, b = R(2).sqrt(), R(3).sqrt()
        return [R(1.5)-a*u-b*v,1-a*u], [-a*p-b*q,-a*p]
    tt, data = curves[name]
    t = (l+h)/2
    j = min(bisect.bisect_right(tt,t)-1,len(data)-1)
    assert tt[j] <= t <= tt[j+1]
    x,v = data[j][0][name]
    x = g.add(x,g.mul(ar(t-(tt[j]+tt[j+1])/2),v))
    if l == h:
        return x,v
    a, b = bisect.bisect_right(tt,l)-1, bisect.bisect_left(tt,h)
    assert tt[a] <= l < h <= tt[b]
    return x, hull(row[0][name][1] for row in data[a:b])


def charts(curves):
    corners = [[[m.u,m.v] for m in row] for row in g.corners]
    S = curved(curves, "12", F(0), F(0))[0]
    A = [g.bk, 1-g.ak]
    squares = [[corners[0][0], S, corners[0][1], corners[0][2]],
               [[Z,Z],corners[1][0],corners[1][2],corners[1][1]],
               [[Z,Z],[O/2,Z],[Z,1-R(5).sqrt()*S[0]], A]]
    tips = [row + [[u,-v] for u,v in row[1:]] for row in corners]
    tips.append([[O/2,Z], A, [-O/2,Z], [-A[0],A[1]], [A[0],-A[1]], [-A[0],-A[1]]])
    tables = []
    for f, sq in enumerate(squares):
        mid = [sum(row)/4 for row in zip(*sq)]
        db = []
        for name, (i,j), sign in zip(SIDES[f], ((0,1),(0,2),(1,3),(2,3)), (1,-1,1,-1)):
            chord = g.sub(sq[j],sq[i])
            if name:
                for t, point in ((F(0),sq[i]), (F(1),sq[j])):
                    x,_ = curved(curves,name,t,t)
                    assert all(a.overlaps(b) for a,b in zip(x,point)), (f,name,t,x,point)
            def sample(a,b):
                t, w = ar((a+b)/2), ar((b-a)/2)
                line = g.add(sq[i],g.mul(t,chord))
                x,v = curved(curves,name,a,b) if name else (line,chord)
                rel = g.add(g.sub(x,mid),g.mul(g.sym(w),v))
                # Strict angular increase and a fixed open half-plane for each side.
                assert sign*g.det(rel,v) > 0 and sign*g.det(rel,chord) > 0, (f,name,a)
                return [t, w, g.sub(x,line), g.sub(v,chord)]
            rows = []
            for a,b in zip(T,T[1:]):
                sub = [a+(b-a)*F(j,SPLIT) for j in range(SPLIT+1)]
                rows.append([sample(l,h) for l,h in zip(sub,sub[1:])])
            db.append(rows)
        tables.append([sq, tips[f], db])
    return tables


def planar(sq, row, col):
    # Coons = bilinear + three boundary-minus-chord corrections (bottom straight).
    s, ds, top, tv = row
    t, dt, left, lv, right, rv = col
    a,b,c,d = sq
    x, y, w = g.sub(b,a), g.sub(c,a), g.add(g.sub(d,c),g.sub(a,b))
    p = [a[k]+s*x[k]+t*y[k]+s*t*w[k]+t*top[k]+(1-s)*left[k]+s*right[k] for k in (0,1)]
    # Linked coordinates. Combine the mixed derivative before widening.
    mixed = [w[k]+tv[k]+rv[k]-lv[k] for k in (0,1)]
    U = [x[k]+t*(w[k]+tv[k])+right[k]-left[k]+g.sym(dt*mixed[k]) for k in (0,1)]
    V = [y[k]+s*w[k]+top[k]+(1-s)*lv[k]+s*rv[k]+g.sym(ds*mixed[k]) for k in (0,1)]
    det = g.det(U,V)
    assert det > 0
    box = [p[k]+g.sym(ds*U[k])+g.sym(dt*V[k]) for k in (0,1)]
    return p, box, U, V, det


def load_charts(args, raw):
    global tables
    init(args)
    tables = g.decompress(raw)


def slope(f, point):
    g.deg(12)
    u,v = map(g.TM,point)
    name = "2" if f else "b"
    jets = hull([x.eval(Z) for x in g.base(name,u,v,reg,None,False)]
                for reg in g.choices(name,u,v))
    welded = [x+g.sym(R(w)) for x,w in zip(jets,("1.49e-17","4.573e-15","4.573e-15"),strict=True)]
    assert all(x.is_finite() for x in welded)
    return welded[1:]


def heights(f, mesh, ds, dt, tips):
    # Along each image of a parameter segment the length is bounded by
    # sup ||D Phi|| times parametric length (axis-wise estimate below).
    # The argument uses the separately checked bijection of the whole chart.
    m = SPLIT//4
    for i,j in product(range(0,SPLIT,m),repeat=2):
        keys = list(product(range(i,i+m),range(j,j+m)))
        U = max(g.norm(mesh[key][2]).upper() for key in keys)
        V = max(g.norm(mesh[key][3]).upper() for key in keys)
        d = min(min(mesh[key][5]) for key in keys)
        a,b = i+m//2, j+m//2
        if d > 0:
            x,y = slope(f,mesh[a,b][0])
            H = R(".23")*d.min(R(".14"))**R("-.36")
        else:
            z = next(t for t in range(len(tips)) if min(mesh[k][5][t] for k in keys) == 0)
            assert z < 3
            x,y = g.corners[f][z].gu, g.corners[f][z].gv
        for r,s in keys:
            if d > 0:
                rad = H*((2*abs(a-r)+1)*ds*U+(2*abs(b-s)+1)*dt*V)
            else:
                radius = mesh[r,s][6][z]
                assert radius < R(".14")
                rad = R("1.05")*R(".23")*radius**R(".64")/R(".64")
            mesh[r,s].append([v+g.sym(rad) for v in (x,y)])


def tensor(mesh, keys, anchor, target=None, label=None):
    # J G = Gram(V,-U) in lifted 3-space. Prove both principal
    # minors in normalized coordinates, using det(G)=1 exactly.
    def metric(key):
        _, _, U, V, det, _, _, p = mesh[key]
        return (U+[g.dot(p,U)], V+[g.dot(p,V)], det*(1+g.dot(p,p)).sqrt())
    if target is None:
        # Only the proposal uses point midpoints. The proof uses the full
        # tangent and density balls for every subbox, including the anchor.
        u,v,J = metric(anchor)
        u_m, v_m, J_m = [x.mid() for x in u], [x.mid() for x in v], J.mid()
        a = (g.dot(v_m,v_m)/J_m).sqrt().mid()
        b = (-g.dot(u_m,v_m)/(a*J_m)).mid()
        assert a > 0
        L = tuple(down(x,40) for x in (a,b,1/a))
    else:
        L,ell,j_lo,j_hi = target
    a,b,c = map(ar,L)
    assert a > 0 and c > 0
    det = 1/(a*c)**2
    t = Z
    worst_key = None
    lower, upper = [], []
    for key in keys:
        U,V,J = metric(key)
        assert J > 0, str((J,mesh[key]))
        J_min = J.lower()
        assert J_min > 0
        lower.append(J_min)
        upper.append(J.upper())
        y = g.mul(1/a,V)
        z = g.mul(-1/c,g.add(U,g.mul(b,y)))
        # (trace/2)^2-det = ((A11-A22)/2)^2+A12^2
        r = abs_hi((g.dot(y,y)-g.dot(z,z))/2)
        s = abs_hi(g.dot(y,z))
        # Divide the norm bound by the positive lower endpoint. This
        # avoids reduced working precision on a wide denominator.
        cand = ((r*r+s*s).sqrt()/J_min).upper()
        if cand > t:
            t = cand
            worst_key = key
    trace_half = (det+t*t).sqrt()
    if target is None:
        # Conservative outward dyadic padding keeps verified margins well above
        # FLINT's 30-bit mag_t radius quantization across ARM64 and x86-64 builds.
        ell = down(trace_half-t,28)-F(1,1<<28)
        j_pad = F(1,1<<32)
        j_lo, j_hi = down(min(lower),32)-j_pad, up(max(upper),32)+j_pad
    else:
        assert ar(j_lo) <= min(lower) and max(upper) <= ar(j_hi), (
            "density containment",
            dict(label=label, lo_margin=float((min(lower)-ar(j_lo)).lower()),
                 hi_margin=float((ar(j_hi)-max(upper)).lower())),
        )
    e = ar(ell)
    det_margin = det+e*e-2*e*trace_half
    lin_margin = trace_half-t-e
    # lambda_min(A) >= trace_half-t by monotonicity. Thus A11>ell.
    assert det_margin > 0, (
        "tensor determinant",
        dict(label=label, worst_key=worst_key, ell=str(ell), t=float(t.upper()),
             det_margin=float(det_margin.lower()), lin_margin=float(lin_margin.lower())),
    )
    assert 0 < e < trace_half-t, (
        "tensor leading minor",
        dict(label=label, worst_key=worst_key, ell=str(ell), t=float(t.upper()),
             det_margin=float(det_margin.lower()), lin_margin=float(lin_margin.lower())),
    )
    return L,ell,j_lo,j_hi


def cell(job):
    assert flint.ctx.prec == 224
    (f,i,j),target = job
    sq,tips,db = tables[f]
    mesh = {}
    for r,s in product(range(SPLIT),repeat=2):
        row = db[3][i][r]
        col = db[1][j][s]+db[2][j][s][2:]
        p,box,U,V,det = planar(sq,row,col)
        low,high = [],[]
        for a,b in tips:
            x,y = box[0]-a,box[1]-b
            low.append((x.abs_lower()**2+y.abs_lower()**2).sqrt().lower())
            high.append((g.mag(x)**2+g.mag(y)**2).sqrt().upper())
        mesh[r,s] = [p,box,U,V,det,low,high]
    if f < 2:
        heights(f,mesh,row[1],col[1],tips)
    else:
        for v in mesh.values():
            v.append([Z,Z])
    return cell_bounds(mesh, (i,j) in CORNERS[1:3], target, cell_id=(f, i, j))


def cell_bounds(mesh, flip, target=None, cell_id=None):
    lower = [min(values) for values in zip(*(v[5] for v in mesh.values()), strict=True)]
    upper = [max(values) for values in zip(*(v[6] for v in mesh.values()), strict=True)]
    det_min = min(v[4].lower() for v in mesh.values())
    if target is None:
        pad = F(1, 1 << 32)
        det = down(det_min, 32) - pad
        lo = [F(0) if x == 0 else max(F(0), down(x, 32) - pad) for x in lower]
        hi = [up(x, 32) + pad for x in upper]
    else:
        det,lo,hi,metrics = target
        assert det_min >= ar(det) > 0, (
            "planar determinant",
            dict(cell=cell_id, margin=float((det_min - ar(det)).lower())),
        )
        assert all(x >= ar(y) for x,y in zip(lower,lo,strict=True)), (
            "tip lower bound",
            dict(cell=cell_id, margins=[float((x - ar(y)).lower()) for x, y in zip(lower, lo, strict=True)]),
        )
        assert all(x <= ar(y) for x,y in zip(upper,hi,strict=True)), (
            "tip upper bound",
            dict(cell=cell_id, margins=[float((ar(y) - x).lower()) for x, y in zip(upper, hi, strict=True)]),
        )
        assert len(metrics) == 2
    assert det > 0 and min(lo) >= 0
    # Each closed triangle covered by all subboxes meeting its interior,
    # including the boxes bisected by its diagonal.
    tensors = []
    for which in (0,1):
        def index(r,s):
            return r, SPLIT-1-s if flip else s
        keys = [index(r,s) for r,s in mesh if (r<=s if which else r>=s)]
        x,y = SPLIT//3,2*SPLIT//3
        anchor = index(x,y) if which else index(y,x)
        tensors.append(tensor(mesh,keys,anchor,None if target is None else metrics[which],label=(cell_id, which)))
    return det,lo,hi,tensors


CORNER_MAP = [(0,2,3),(1,3,2),(1,3)]
OUTER_RADIUS = F(".085")
PENALTY = 24
SHIFT = F(39,20)


def cap_cost(a0, flat):
    a,b = ar(a0),ar(OUTER_RADIUS)
    assert 0 < a < b
    delta = R(".35")
    cg,cm = 1+1/delta,2*(1+delta)
    area = b*b-a*a
    log = (b/a).log()
    avg = O/2-a*a*log/area
    def moments(p):
        v = a**p/p
        return v,v*(log+1/p-avg)
    I,L = moments(R(".64"))
    J,M = moments(R("1.28"))
    w,l = R(".27"),R(".84")
    h = cg*w*L/(2*l)
    eta = up(h+(h*h+cg*w*w*M).sqrt())
    assert eta > 0
    def cost(x,y):
        return w*x/l+w*w*y/ar(eta)
    z = O if flat else (1+R(".175")**2).sqrt()
    A = Z if flat else R(".23")**2*z
    ge = R("1.03")*(cg*cost(L,M)).max(ar(eta))
    me = R("1.03")*cm*cost(I,J)/area
    grad = up(R("1.25")*z*z*(ge+A*cg*M))
    mass = up(R("1.25")*(me+A*cm*J/area))
    assert 0 < grad < 1 and mass > 0
    return a0,eta,grad,mass


def disks(cells):
    caps = []
    for f, corners in enumerate(CORNER_MAP):
        group = []
        for z, corner in enumerate(corners):
            _,lo,hi,_ = cells[(f,*CORNERS[corner])]
            a = hi[z]+F(1,1<<48)
            assert lo[z] == 0 and all(x > 2*OUTER_RADIUS for t,x in enumerate(lo) if z != t)
            group.append(cap_cost(a,f==2))
        caps.append(group+([*group[1:]] if f<2 else [group[0],group[1],group[1],group[1]]))
    return caps


def weights(f,i,j,lo,caps):
    assert len(lo)==len(caps[f])
    active = [c for c,d in zip(caps[f],lo) if d <= OUTER_RADIUS]
    assert len(active) <= 1
    w = 1-max((c[2] for c in active),default=F(0))
    if (i,j) in [CORNERS[k] for k in CORNER_MAP[f]]:
        assert len(active)==1
        return w,F(0)
    assert min(lo)>0
    V = max((c[3] for c in active),default=F(0))
    if f != 2:
        V += up(R(".23")**2*ar(min(F(".14"),min(lo)))**R("-.72"))
    return w,V


def side(edge):
    (i,j),(x,y) = edge
    if j==y==0:
        return 0,i
    if i==x==0:
        return 1,j
    if i==x==N:
        return 2,j
    if j==y==N:
        return 3,i
    return None


def robin_cost(f,edge,edges):
    key = side(edge)
    if key is None:
        return F(0),F(0)
    t,j = key
    name = SIDES[f][t]
    if name is None or name=="8":
        return F(0),F(0)
    if name.startswith("-"):
        name,j = name[1:],N-1-j
    if j==N-1 or (j==0 and not name.endswith("12")):
        return F(0),F(0)
    low,_,v,V = edges[name,j]
    length = T[j+1]-T[j]
    return max(F(0),-low)*V*length,max(F(0),low)*v*length


def triangles(i,j):
    r = -1 if (i,j) in CORNERS[1:3] else 1
    t = j+int(r<0)
    a,b,c,d = (i,t),(i+1,t),(i,t+r),(i+1,t+r)
    return (a,b,d),(a,d,c)


def local(f,vertices,metric,w,V,edges):
    L,ell,J0,J1 = metric
    assert J1>=J0>0 and ell>0 and w>0
    a,b,c = L
    A,B,C = a*a,a*b,b*b+c*c
    det = A*C-B*B
    assert det>0 and A>0
    xy = [(T[i],T[j]) for i,j in vertices]
    vec = [(xy[i-1][0]-xy[i-2][0],xy[i-1][1]-xy[i-2][1]) for i in range(3)]
    area = abs(vec[0][0]*vec[1][1]-vec[0][1]*vec[1][0])/2
    assert area>0
    labels = [tuple(sorted((vertices[i-2],vertices[i-1]))) for i in range(3)]
    h2 = max((C*x*x-2*B*x*y+A*y*y)/det for x,y in vec)
    cr = F(".1893")
    ck = J1*cr**2*h2/ell
    tk = cr*(1+cr)*h2/(area*ell)
    costs = [robin_cost(f,key,edges) for key in labels]
    drain = tk*sum(r for r,_ in costs)
    ev = max(F(".02"),V*ck/(F(".20")*w))
    er = max(F(".08"),drain/(F(".35")*w))
    ak = w-(1+1/ev)*V*ck-(1+1/er)*drain
    assert ak>0, (f,vertices,ak)
    m = area*J1/3
    # Common orientation sign cancels in the gradient products.
    K = [[w*ell*(C*x*u-B*(x*v+y*u)+A*y*v)/area for u,v in vec] for x,y in vec]
    for i,(minus,plus) in enumerate(costs):
        r = (1+er)*minus
        K[i][i] += plus-r-(1+ev)*V*m
        j,k = (i+1)%3,(i+2)%3
        K[j][j] -= r/3
        K[k][k] -= r/3
        K[j][k] += r/3
        K[k][j] += r/3
    assert all(K[i][j]==K[j][i] for i,j in product(range(3),repeat=2))
    Jm,dJ = (J0+J1)/2,(J1-J0)/2
    return (labels,K,m,area*Jm/3), (area*J0,area*Jm**2/J0,area*dJ**2/J0), (ak,ck/ak,h2,ev,er)


def discretize(cells,edges,charges):
    """CR assembly uses only exact fractions after enclosure of the charges."""
    rows = [[],[],[]]
    sums = [[F(0)]*3 for _ in rows]
    bounds = []
    for (f,i,j),(_,_,_,metrics) in sorted(cells.items()):
        w,V = charges[f,i,j]
        for vertices,metric in zip(triangles(i,j),metrics,strict=True):
            row,vol,stats = local(f,vertices,metric,w,V,edges)
            bounds.append((w,V,*stats))
            rows[f].append(row)
            sums[f] = [a+b for a,b in zip(sums[f],vol)]
    counter = Counter(label for row in rows[0] for label in row[0])
    assert all(Counter(key for row in group for key in row[0])==counter for group in rows)
    assert all(count == (1 if side(label) else 2) for label,count in counter.items())
    inner = sorted(k for k in counter if not side(k))
    assert len(inner)==3*N*N-2*N
    assert {side(k) for k in counter if side(k)}==set(product(range(4),range(N)))
    assert [len(group) for group in rows]==[800]*3
    return rows,sums,inner,bounds


BLOCKS = ("++++","+++-","++-+","++--","--++","--+-","---+","----")
DIMS = (7320,7340,8520,8500,9640,9660,10760,10740)
MULT = (1,1,3,3,3,3,1,1)
RANK = (2,2,0,1,0,0,0,0)
BUDGET = (0,0,1,0,0,0,0,0)
MODES = {
    0: [(3,3,-1,-1,-1,-1,-1,-1),(0,0,1,1,1,1,-2,-2)],
    1: [(1,-1,0,0,0,0,0,0),(0,0,1,1,-1,-1,0,0)],
    3: [(0,0,0,0,0,0,1,-1)]
}


def topology():
    cells = [(0,0,0),(100,100,100),(50,0,100),(150,0,100),
             (100,50,0),(100,150,0),(0,100,50),(0,100,150)]
    a,b,t,h = 62,29,39,63
    assert len({(s*x+d)%200 for x in (a,b,t,h,0,50)
                for s in (-1,1) for d in (0,100)})==20
    A,D,U,S = (0,b,a),(0,50,100),(t,t,t),(0,0,h)
    reps = [(((a,0,b),S,U,A),(0,2)),(((50,50,50),D,U,A),(2,6)),
            (((0,0,100),D,S,A),(3,2))]
    patches,group = {},{}
    for p in permutations(range(3)):
        odd = sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2
        for s in product((1,-1),repeat=3):
            def move(x,p=p,s=s,odd=odd):
                return tuple((s[i]*x[p[i]]+100*odd)%200 for i in range(3))
            perm = tuple(cells.index(move(x)) for x in cells)
            for f,(corners,pair) in enumerate(reps):
                k = tuple(map(move,corners))
                v = f,tuple(sorted(perm[c] for c in pair))
                assert patches.setdefault(k,v)==v
            if p[2]==2:
                group[s+(1-2*odd,)] = move,perm
    assert len(group)==16 and Counter(f for f,_ in patches.values())=={0:48,1:48,2:24}
    sides,links = defaultdict(list),{}
    for patch,(f,pair) in patches.items():
        a,b,c,d = patch
        for q,uv in enumerate(((a,b),(a,c),(b,d),(c,d))):
            name = SIDES[f][q]
            reverse = bool(name and name.startswith("-"))
            key = uv[::-1] if reverse else uv
            assert key[::-1] not in sides
            sides[key].append((pair,name and name.lstrip("-"),key))
            links[patch,q] = key,reverse
    assert Counter(map(len,sides.values()))=={2:72,3:112}
    slots = {patch:[pair] for patch,(_,pair) in patches.items()}
    patterns = Counter()
    for key,occ in sides.items():
        pairs,names,orders = zip(*occ)
        if len(occ)==2:
            assert pairs[0]==pairs[1] and names==(None,None) and len(set(orders))==1
        else:
            a,b,c = sorted(set(sum(pairs,())))
            assert sorted(pairs)==[(a,b),(a,c),(b,c)] and len(set(orders))==1
            patterns[tuple(sorted(names))]+=1
        slots[key] = sorted(set(pairs))
    assert patterns=={("12","12","flat12"):24,("24","24","flat24"):24,
                      ("2","a","b"):48,("8","8","8"):16}
    assert 120*(3*N*N-2*N)+(72+2*112)*N==sum(m*d for m,d in zip(MULT,DIMS))==145120
    assert sum(m*d for m,d in zip(MULT,RANK))==7
    assert sum(m*d for m,d in zip(MULT,BUDGET))==3
    return patches,links,slots,group


def project(block,inner):
    from math import gcd
    patches,links,slots,group = topology()
    sig = [1 if s=="+" else -1 for s in BLOCKS[block]]
    modes = MODES.get(block,[])
    assert len(modes)==RANK[block]
    actions = []
    for elem,(move,perm) in group.items():
        chi = prod(x for x,y in zip(sig,elem) if y==-1)
        assert all(row[perm[i]]==chi*row[i] for row in modes for i in range(8))
        actions.append((move,perm,chi))
    for i,row in enumerate(modes):
        assert sum(row)==0 and any(row) and all(sum(a*b for a,b in zip(row,v))==0 for v in modes[:i])

    def act(key,action):
        move,perm,chi = action
        other = tuple(map(move,key))
        if len(key)==2:
            assert other!=key[::-1]
            assert other in slots
        else:
            assert patches[key][0]==patches[other][0]
        mapping = []
        for u,v in slots[key]:
            a,b = perm[u],perm[v]
            mapping.append((slots[other].index((min(a,b),max(a,b))),chi*(1 if a<b else -1)))
        return other,mapping

    # Repeat each orbit calculation for every interior edge or every
    # canonically oriented boundary segment. No stabilizer reverses a side.
    count,done,reps,coords = 0,set(),[],{}
    for key,slots0 in slots.items():
        if key in done:
            continue
        orbit = [act(key,action) for action in actions]
        keys = sorted({x for x,_ in orbit})
        assert not done.intersection(keys)
        done.update(keys)
        if len(key)==4:
            reps.append((key,len(keys)))
        size = len(inner) if len(key)==4 else N
        for other in keys:
            for pair in slots[other]:
                coords[other,pair] = []
        selected = []
        for gen in ([(1,)] if len(slots0)==1 else [(1,1,0),(0,1,1)]):
            column = {x:[0]*len(gen) for x in keys}
            for x,mapping in orbit:
                for value,(j,sg) in zip(gen,mapping):
                    column[x][j] += sg*value
            for x,values in column.items():
                if len(values)==3:
                    assert values[0]-values[1]+values[2]==0
                for action in actions:
                    y,mapping = act(x,action)
                    assert all(column[y][j]==sg*value for value,(j,sg) in zip(values,mapping))
            vec = column[key]
            scale = gcd(*vec)
            if not scale:
                assert not any(map(any,column.values()))
                continue
            if selected:
                # Images determined by restriction to one slot fiber.
                a,b = selected[0],vec
                if all(x*v==y*u for x,y in zip(a,b) for u,v in zip(a,b)):
                    continue
            selected.append(vec)
            for x,values in column.items():
                for pair,v in zip(slots[x],values):
                    assert v%scale==0
                    if v:
                        coords[x,pair].append((count,v//scale))
            count += size
    assert done==set(slots) and count==DIMS[block]
    # Explicitly check that segment indices intertwine all group elements.
    for (patch,q),(key,rev) in links.items():
        for move,_,_ in actions:
            other,rev1 = links[tuple(map(move,patch)),q]
            i,j = ((0,1),(0,2),(1,3),(2,3))[q]
            ordered = (patch[i],patch[j])
            assert (ordered[::-1] if rev else ordered)==key
            assert rev == rev1 and tuple(map(move,key))==other
    return patches,links,coords,reps,modes


def assemble(block,rows,sums,inner):
    patches,links,coords,reps,modes = project(block,inner)
    n = DIMS[block]
    integrals = [[F(0)]*3 for _ in modes]
    inner_ids = {k:j for j,k in enumerate(inner)}
    matrix = defaultdict(F)
    used = set()
    for patch,mult in reps:
        f,pair = patches[patch]
        weights = [p[pair[0]]-p[pair[1]] for p in modes]
        for row,w in zip(integrals,weights):
            for j in range(3):
                row[j] += mult*w*w*sums[f][j]

        def coeff(label):
            boundary = side(label)
            if boundary is None:
                key,j = patch,inner_ids[label]
            else:
                q,j = boundary
                key,rev = links[patch,q]
                if rev:
                    j = N-1-j
            return [(start+j,v) for start,v in coords[key,pair]]

        # Each orbit contributes identical products: both field and
        # cell weight acquire the same orientation and character signs.
        for labels,K,m,I in rows[f]:
            basis = list(map(coeff,labels))
            assert m>0
            for i,col in enumerate(basis):
                for r,x in col:
                    used.add(r)
                    for j,col2 in enumerate(basis):
                        v = K[i][j]-(SHIFT*m if i==j else 0)
                        for s,y in col2:
                            if s<=r:
                                matrix[r,s] += mult*x*y*v
                    for j,w in enumerate(weights):
                        if w:
                            matrix[n+j,r] += mult*x*w*I
    assert used==set(range(n))
    for i,(A,_,_) in enumerate(integrals):
        assert A>0
        matrix[n+i,n+i] = -A/PENALTY
    gamma = sum((G/A for A,G,_ in integrals),F(0))
    dv = sum((D/A for A,_,D in integrals),F(0))
    return n+len(modes),{key:v for key,v in matrix.items() if v},[row[0] for row in integrals],gamma,dv


GRID = 1<<80
SCALE = GRID**3
PADDING = F(1,1<<22)


def pack(values):
    # Exact signed 128-bit integers, little-endian unsigned limbs.
    data = []
    for x in values:
        n,d = float(x).as_integer_ratio()
        k = (n*GRID)//d
        assert -(1<<127) <= k < (1<<127)
        data.append([k%2**64,(k>>64)%2**64])
    return np.array(data,dtype="<u8")


def unpack(data,n):
    assert data.shape==(n,2) and data.dtype==np.dtype("<u8")
    return [x+((y+2**63)%2**64-2**63)*2**64 for x,y in data.tolist()]


def propose(n,M):
    from scipy.sparse import csc_matrix, eye
    from scipy.sparse.linalg import splu
    I,J,V = [],[],[]
    for (i,j),x in M.items():
        I.append(i)
        J.append(j)
        V.append(float(x))
        if i!=j:
            I.append(j)
            J.append(i)
            V.append(float(x))
    A = csc_matrix((V,(I,J)),shape=(n,n))-float(PADDING)*eye(n,format="csc")
    lu = splu(A,permc_spec="MMD_AT_PLUS_A",diag_pivot_thresh=0,
              options={"SymmetricMode":True,"Equil":False})
    assert np.array_equal(lu.perm_r,lu.perm_c)
    L = lu.L.tocsc()
    L.sort_indices()
    return dict(S=lu.perm_r.astype("<i4"),ptr=L.indptr.astype("<i4"),
                idx=L.indices.astype("<i4"),L=pack(L.data),D=pack(lu.U.diagonal()))


def residual(n,M,fac,budget):
    """Build all lower triangle products at scale 2^240, including fill.

    For each rational A entry p/q the scaled residual has numerator
    2^240 p - q (integer product). Row sums use exact integer ratios.
    """
    assert set(fac)=={"S","ptr","idx","L","D"}
    def indices(name,size):
        x = fac[name]
        assert x.shape==(size,) and x.dtype==np.dtype("<i4")
        return x.tolist()
    perm = indices("S",n)
    assert sorted(perm)==list(range(n))
    ptr = indices("ptr",n+1)
    assert ptr[0]==0 and all(x<y for x,y in zip(ptr,ptr[1:]))
    idx = indices("idx",ptr[-1])
    L,D = unpack(fac["L"],ptr[-1]),unpack(fac["D"],n)
    negatives = sum(x<0 for x in D)
    assert all(D) and negatives<=budget, (negatives,budget)
    # Index by the smaller endpoint for cheap Cartesian products.
    H = [{} for _ in range(n)]
    products = 0
    for k,d in enumerate(D):
        l,h = ptr[k:k+2]
        support = idx[l:h]
        assert support[0]==k and support[-1]<n and L[l]==GRID
        assert all(x<y for x,y in zip(support,support[1:]))
        products += (h-l)*(h-l+1)//2
        for a in range(l,h):
            row = H[idx[a]]
            z = d*L[a]
            for b in range(a,h):
                col = idx[b]
                row[col] = row.get(col,0)-z*L[b]
    fill = sum(map(len,H))
    for (r,s),value in M.items():
        i,j = sorted((perm[r],perm[s]))
        row = H[i]
        p,q = value.numerator,value.denominator
        row[j] = F(p*SCALE+row.get(j,0)*q,q)
    margin = [row.pop(i) for i,row in enumerate(H)]
    for i,row in enumerate(H):
        for j,v in row.items():
            assert i<j
            margin[i] -= abs(v)
            margin[j] -= abs(v)
    lower = F(min(margin),SCALE)
    assert lower>0, ("residual margin",margin.index(min(margin)),lower)
    return dict(negative=negatives,nnz_L=len(L),products=products,product_positions=fill,
                residual_positions=sum(map(len,H))+n,minimum_margin=lower)


def rounded(x,upper=True,places=16):
    s = 10**places
    return F(-((-x*s)//1) if upper else (x*s)//1,s)


def scalar():
    import b1_bridge_check as b
    alpha,C = b.garding()
    for raw in (True,False):
        j,g0,eg,em = b.bridge(raw)
        ev = j*b.root(2*14*F(".56"))
        assert eg<=F(".000010624") and em<=F(".001209") and ev<=F(".000008162")
        ag,cg = (alpha-eg)/(1+g0),(C+em)/(1-j)
        assert ag>=F(".38848") and (2-alpha+eg)/(1-g0)<=cg<=F("180.271")
    b.uniqueness()
    rho = 5947*1629*b.r
    reverse,full = rho/(1-rho),5947*1629*F("1e-7")
    assert rho<F(".4362") and reverse<F(".7737") and full<F(".9688")<1
    return dict(alpha=rounded(alpha,False),C=rounded(C),alpha_G=F(".38848"),
                C_G=F("180.271"),M_Q=F("180.271"),j=rounded(j),G_relative=rounded(g0),
                eps_grad=rounded(eg),eps_mass=rounded(em),eps_vol=rounded(ev),
                rho=rho,reverse=reverse,full_ball=full,r_exist=b.r)


def transfer(data,k,gamma,dv,lam):
    from b1_bridge_check import root
    tau = F(".9")
    j,eg,em = [data[x] for x in ("j","eps_grad","eps_mass")]
    f = PENALTY*(1+tau)*k*gamma
    d = PENALTY*(1+1/tau)*((1+j)*root(dv)+j*root(gamma))**2
    assert 0<=f<1 and d>=0
    m = lam/(1+lam*k/(1-f))-d
    alpha,C = data["alpha"],data["C"]
    assert alpha>eg and m>0
    mu = rounded(((1-eg/alpha)*m-em-eg*C/alpha)/(1+j),False)
    ag,cg = data["alpha_G"],data["C_G"]
    c0 = ag*mu/(mu+cg+ag)
    assert mu>F("1.23") and c0>F(".0026")
    return dict(k=k,Gamma_upper=gamma,Dv_upper=dv,penalty_upper=rounded(f),
                defect_upper=rounded(d),lambda_test=lam,m_lower=rounded(m,False),mu=mu,c0=c0)


def blob(x):
    def ratio(q):
        assert isinstance(q,F)
        return str(q)
    return (json.dumps(x,default=ratio,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()


def digest(x):
    return sha256(blob(x)).hexdigest()


def hexratio(x):
    # Volume sums can exceed the runtime's decimal conversion limit.
    return [hex(x.numerator),hex(x.denominator)]


def block_job(job):
    i,disc,data,k,fac = job
    assert flint.ctx.prec==224
    n,M,A,G,D = assemble(i,*disc)
    assert n==DIMS[i]+RANK[i] and len(A)==RANK[i]
    if fac is None:
        fac = propose(n,M)
    proof = residual(n,M,fac,BUDGET[i]+RANK[i])
    assert G<=F("2.3") and D<=F(".005") and k<=F(".0005")
    record = dict(status="[PROVED]",bits=224,dimension=DIMS[i],rank=RANK[i],copies=MULT[i],
                  budget=BUDGET[i],A=A,Gamma_hex=hexratio(G),Dv_hex=hexratio(D),
                  matrix_sha256=digest(sorted(M.items())),nnz_lower=len(M),**proof,
                  **transfer(data,k,rounded(G),rounded(D),SHIFT))
    return record,fac


def archive(raw):
    import io
    keys = ("S","ptr","idx","L","D")
    with np.load(io.BytesIO(raw),allow_pickle=False) as a:
        assert sorted(a.files)==sorted(f"{i}_{k}" for i in range(8) for k in keys)
        return [{key:a[f"{i}_{key}"] for key in keys} for i in range(8)]


def negative_tests():
    """Exercise the proof routines on exact, nondegenerate small fixtures."""
    global g
    import c1_curves_and_traces as g

    def reject(label, reason, check):
        try:
            check()
        except AssertionError as exc:
            detail = exc.args[0]
            assert (detail[0] if isinstance(detail,tuple) else detail) == reason, detail
            print("[REJECTED]",label)
        else:
            raise AssertionError(f"accepted mutation: {label}")

    # The two anchors are Euclidean. One shared subbox stretches U by 2,
    # so both normalized tensors have minimum eigenvalue 1/2 there.
    mesh = {}
    for i,j in product(range(SPLIT),repeat=2):
        d = R(2) if i == j == 0 else O
        mesh[i,j] = [None,None,[d,Z],[Z,O],d,[Z],[O],[Z,Z]]
    base = cell_bounds(mesh,False)
    assert cell_bounds(mesh,False,base) == base
    det,lo,hi,(first,second) = base
    L,ell,j_lo,j_hi = first
    assert ell < F(1,2) and F(1)-F(1,1<<31) <= j_lo < F(1) and F(2) < j_hi <= F(2)+F(1,1<<31)
    def altered(e=ell, high=j_hi, planar_det=det):
        return cell_bounds(mesh,False,(planar_det,lo,hi,[(L,e,j_lo,high),second]))
    reject("raised ell","tensor determinant",lambda: altered(e=F(3,4)))
    reject("lowered J_hi","density containment",lambda: altered(high=F(3,2)))
    reject("raised det","planar determinant",lambda: altered(planar_det=F(2)))
    q, speed = R(0,1), R(2)
    edge = robin_bounds(q,speed)
    assert robin_bounds(q,speed,edge) == edge
    reject("tightened q_lo","Robin coefficient",lambda: robin_bounds(q,speed,(F(0),*edge[1:])))

    # Initially M - LDL^T = I/4. L[2,1] cancels the fill at (2,1),
    # absent from M. Reversing its sign changes only that residual pair.
    M = {(0,0):F(5,4),(1,0):F(1,2),(1,1):F(3,2),(2,0):F(1,2),(2,2):F(25,16)}
    fac = dict(S=np.arange(3,dtype="<i4"),ptr=np.array([0,3,5,6],dtype="<i4"),
               idx=np.array([0,1,2,1,2,2],dtype="<i4"),
               L=pack([1,.5,.5,1,-.25,1]),D=pack([1,1,1]))
    assert residual(3,M,fac,0)["minimum_margin"] == F(1,4)
    reject("positive diagonal pivot","residual margin",
           lambda: residual(3,M,dict(fac,D=pack([2,1,1])),0))
    fill = fac["L"].copy()
    fill[4] = pack([.25])[0]
    reject("off-pattern fill","residual margin",lambda: residual(3,M,dict(fac,L=fill),0))


def stored_geometry(cert):
    cells,edges = {},{}
    for key,(det,lo,hi,metrics) in cert["cells"]:
        triangles = [(tuple(map(F,L)),F(e),F(a),F(b)) for L,e,a,b in metrics]
        cells[tuple(key)] = F(det),list(map(F,lo)),list(map(F,hi)),triangles
    for key,values in cert["robin"]:
        edges[tuple(key)] = tuple(map(F,values))
    assert len(cells) == len(cert["cells"]) == 1200
    assert len(edges) == len(cert["robin"]) == 128
    return cells,edges


def differences(old,new,path="$"):
    if isinstance(old,dict) and isinstance(new,dict):
        for k in sorted(old.keys() | new.keys()):
            child = f"{path}[{json.dumps(k)}]"
            if k in old and k in new:
                yield from differences(old[k],new[k],child)
            else:
                yield child
    elif isinstance(old,list) and isinstance(new,list):
        for i in range(max(len(old),len(new))):
            if i < min(len(old),len(new)):
                yield from differences(old[i],new[i],f"{path}[{i}]")
            else:
                yield f"{path}[{i}]"
    elif type(old) != type(new) or old != new:
        yield path


def resynth_mismatch(stored,output):
    diag = HERE/"goal_b_resynth_diag.json"
    diag.write_bytes(output)
    fresh = json.loads(output)
    paths = list(differences(stored,fresh))
    print(f"{len(paths)} differing JSON paths", *paths, sep="\n")
    if not paths:
        print("Serialization differs with identical JSON values")
    for key in ("a_min","k","mu_cert","c0"):
        print(key, fresh[key])
    for name,block in fresh["blocks"].items():
        print(name,"minimum_margin",block["minimum_margin"])
    raise SystemExit(f"Strict resynthesis mismatch. Wrote {diag.name}")


def certificates(mode,workers):
    import io
    pins = inputs()
    data = scalar()
    frozen = [None]*8
    targets = edge_targets = None
    if mode != "build":
        expected = OUT.read_bytes()
        stored = json.loads(expected)
        raw = NPZ.read_bytes()
        if mode == "verify":
            assert stored["master_sha256"] == MASTER and stored["pins"] == pins
            assert stored["bridge_sha256"] == BRIDGE and stored["source_sha256"] == sha(Path(__file__))
            assert stored["witness_sha256"] == sha256(raw).hexdigest()
            targets,edge_targets = stored_geometry(stored)
        frozen = archive(raw)
    args = center()
    init(args)
    ctx = get_context("spawn")
    jobs = [(k,i) for k in ("48","24","12","8") for i in range(len(nodes[k])-1)]
    assert len(jobs) == 5384
    print("Rebuilding",len(jobs),"C1 panels at 224 bits",flush=True)
    with ctx.Pool(workers,init,(args,)) as pool:
        results = dict(zip(jobs,pool.imap(panel,jobs,chunksize=4),strict=True))
    curves,edges = gather(results,edge_targets)
    db = g.compress(charts(curves))
    print("Rebuilding Coons cells and disk tests",flush=True)
    jobs = list(product(range(3),range(N),range(N)))
    assert targets is None or targets.keys() == set(jobs)
    tasks = [(key,None if targets is None else targets[key]) for key in jobs]
    with ctx.Pool(workers,load_charts,(args,db)) as pool:
        cells = dict(zip(jobs,pool.imap(cell,tasks,chunksize=2),strict=True))
    caps = disks(cells)
    charges = {key:weights(*key,lo,caps) for key,(_,lo,_,_) in cells.items()}
    rows,sums,inner,bounds = discretize(cells,edges,charges)
    k = rounded(max(row[3] for row in bounds))
    worst = min(row[2] for row in bounds)
    assert 0<worst and 0<k<=F(".0005")
    print("Assembling eight rational pencils and checking integer residuals",flush=True)
    jobs = [(i,(rows,sums,inner),data,k,frozen[i]) for i in range(8)]
    with ctx.Pool(min(8,workers)) as pool:
        checks = pool.map(block_job,jobs)
    blocks = {name:r for name,(r,_) in zip(BLOCKS,checks)}
    assert blocks["++++"]["negative"]<=blocks["++++"]["rank"]==2 and BUDGET[0]==0
    assert sum(block["products"] for block in blocks.values()) == 32_776_692
    if mode == "build":
        buffer = io.BytesIO()
        np.savez_compressed(buffer,**{f"{i}_{k}":v for i,(_,fac) in enumerate(checks) for k,v in fac.items()})
        raw = buffer.getvalue()
        for fac,(_,original) in zip(archive(raw),checks,strict=True):
            assert all(np.array_equal(fac[key],v) for key,v in original.items())
    uniform = transfer(data,F(".0005"),F("2.3"),F(".005"),SHIFT)
    coarse = transfer(data,F(".0005"),F("2.3"),F(".005"),F("1.5"))
    mu = min(x["mu"] for x in blocks.values())
    assert mu>=uniform["mu"]>=coarse["mu"]>F("1.23928")
    c0 = data["alpha_G"]*mu/(mu+data["C_G"]+data["alpha_G"])
    assert c0>F(".0026") and c0==min(x["c0"] for x in blocks.values())
    patches,links,_,_ = topology()
    result = dict(status="[PROVED]",goal="B",bits=flint.ctx.prec,flint=flint.__version__,
                  source_sha256=sha(Path(__file__)),bridge_sha256=BRIDGE,
                  master_sha256=MASTER,pins=pins,witness_sha256=sha256(raw).hexdigest(),
                  grid=GRID,padding=PADDING,P=PENALTY,tau=F(".9"),
                  panels={k:len(v)-1 for k,v in nodes.items()},
                  pieces={k:len(v[1]) for k,v in curves.items()},
                  patches=sorted(patches.items()),oriented_links=sorted(links.items()),
                  triangles=96000,dimension=145120,volume_rank=7,
                  knots=T,subdivisions=SPLIT,cells=sorted(cells.items()),
                  robin=sorted(edges.items()),caps=caps,local_bounds=bounds,
                  local_matrices_sha256=digest(rows),volume_rows=MODES,
                  a_min=worst,k=k,bridge=data,blocks=blocks,uniform=uniform,
                  threshold=coarse,mu_cert=mu,c0=c0,
                  uniqueness="[PROVED] ker DF(u*)=0, DF(center)^(-1)=R, unique in closed radius 1e-7")
    output = blob(result)
    if mode == "build":
        NPZ.write_bytes(raw)
        OUT.write_bytes(output)
    else:
        assert sha(NPZ)==result["witness_sha256"] and OUT.read_bytes()==expected
        if mode == "verify":
            # The geometry entries here are the proved stored rationals.
            # Compare every derived field, including all hashes, margins,
            # transfer bounds and uniqueness scalars, without comparing bytes.
            mismatch = next(differences(stored,json.loads(output)),None)
            assert mismatch is None, mismatch
            print("[PROVED] 1200 cells, 2400 triangles, 128 Robin segments and exact replay")
        else:
            if output != expected:
                resynth_mismatch(stored,output)
            print("[PROVED] byte-identical strict resynthesis")
    print("[PROVED] Goal B and Goal A full-ball uniqueness", "mu >=",mu,"c0 =",c0)
    print("certificate",sha(OUT),"witness",result["witness_sha256"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__+" By default build and replace the certificate and factors.",
                                     allow_abbrev=False)
    parser.add_argument("--workers",type=int,default=8)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--verify",dest="mode",action="store_const",const="verify",
                       help="prove containment of stored geometry and replay exact arithmetic read-only")
    modes.add_argument("--strict-resynth",dest="mode",action="store_const",const="strict",
                       help="regenerate geometry with stored factors and compare all certificate bytes")
    modes.add_argument("--negative-tests",dest="mode",action="store_const",const="negative",
                       help="check six in-memory mutations on small fixtures")
    parser.set_defaults(mode="build")
    options = parser.parse_args()
    if options.workers<1:
        parser.error("positive worker count required")
    if options.mode == "negative":
        negative_tests()
    else:
        certificates(options.mode,options.workers)

