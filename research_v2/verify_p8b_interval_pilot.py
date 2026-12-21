"""P8-B. Fail-closed Arb pilots. Run with the project Python and -B.
Only the JSON next to this file is written. See p8b_169bit_cert_blueprint.md.
"""
import sys
import os
import math
import json
import time
import subprocess
import hashlib
from pathlib import Path
from functools import lru_cache

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BITS = 224
clock = time.perf_counter
if not __debug__:
    raise RuntimeError("Do not disable assertions")


def limb_benchmark():
    """Time an exact-product candidate, not a certification of Accelerate."""
    import numpy as np
    n,b = 797,2048
    import warnings
    rng = np.random.default_rng(1124)
    flags = set()
    def gemm(A,B):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always",RuntimeWarning)
            Y = A.T@B
            flags.update(str(item.message) for item in w)
        assert np.isfinite(Y).all() and np.max(np.abs(Y)) <= 2**49
        return Y
    a = rng.integers(-(1<<19),1<<19,size=(9,b,n),dtype=np.int32).astype(np.float64)
    # Retain all digit degrees through 8. Reference expansion is signed.
    # This checks the reconstruction convention on a synthetic off-diagonal.
    check = gemm(a[0],a[0])[3,781]
    assert check == sum(int(x)*int(y) for x,y in zip(a[0,:,3],a[0,:,781]))
    start = clock()
    blocks = np.zeros((9,n,n),dtype=np.int64)
    calls = 0
    for k in range(9):
        for i in range(k//2+1):
            Y = gemm(a[i],a[k-i]).astype(np.int64)
            blocks[k] += Y
            if i != k-i:
                blocks[k] += Y.T
            calls += 1
    dt = clock()-start
    assert calls==25
    for k in range(9):
        assert int(blocks[k,3,781])==sum(int(x)*int(y) for i in range(k+1)
            for x,y in zip(a[i,:,3],a[k-i,:,781]))
    # Full-output known-answer test at exactly the same dimensions.
    # Repeated signed rows with the same permutation on both sides.
    x,y = rng.integers(-(1<<19),1<<19,size=(2,16,n),dtype=np.int64)
    signs = rng.choice([-1.,1.],size=(b,1))
    order = rng.permutation(b)%16
    assert np.array_equal(gemm(signs*x[order],signs*y[order]),(b//16)*(x.T@y))
    # For comparison use the P7-B grid sizes, not a proposed quadrature.
    nrows = 2*30475*33+4*3072+6
    return dict(status='[MEASURED] synthetic test, not a verified BLAS contract',
                width=n, rows=b, dgemm_calls=calls, seconds=dt, runtime_warnings=sorted(flags),
                exact_known_answer_entries=n*n, random_cross_digit_checks=9,
                input_bytes=a.nbytes, accumulation_bytes=blocks.nbytes,
                BLAS_GFLOP_per_s=2*n*n*b*calls/1e9/dt, proxy_rows=nrows,
                proxy_upper_triangle_MAC=nrows*n*(n+1)//2,
                proxy_dense_MAC=nrows*n*n, proxy_blocks=math.ceil(nrows/b),
                proxy_GEMM_seconds=math.ceil(nrows/b)*dt)


def main():
    t0 = clock()
    sys.path.insert(0, str(ROOT / 'experiments/scripts'))
    import s20v2_gate20a2a_certify_surrogate as gate
    import mpmath as mp
    mp.iv.prec = mp.mp.prec = BITS
    frozen = [gate.SURROGATE_JSON, gate.LTPS_JSON, gate.OUT_JSON]
    hashes = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in frozen}
    assert list(hashes.values()) == [
        "939d10af763d04fef49ff9c1b53ee2f033e8602c091069dff6e02dd1dc6375b4",
        "125e3d00f9d538130d64cc82c8c6e0a91c853b086877540d34088dddf31aa2ee",
        "681ac5e6bad58eac8e661856a5c62cb0e225b812190798714a24d6882c8044c8"]
    d, ltps, archive = (json.loads(f.read_text()) for f in frozen)
    assert archive["status"] == "PASS"
    rays = archive["corner_cap_proof_mpiv"]["ray_enclosure_cert"]["active_rays"]
    assert {"w24:ray1:e24", "w6d:ray0:e24"} <= set(rays)
    x = mp.iv.mpf('.43')
    t = clock()
    for _ in range(10000):
        mp.iv.exp(x)*mp.iv.sin(x)/(1+x*x)
    bench = clock()-t
    orbit, chk = gate.build_exact_ltps_iv(d, ltps)
    assert chk["status"] == "PASS"
    spec = gate.build_face_ring_spec_arrays(d['ansatz'], 1)
    spec = {k: v.tolist() if hasattr(v, 'tolist') else v for k, v in spec.items()}
    # Pass exact integer mantissas and binary exponents, no decimal conversions.
    coeff = [[(k, [[int(a) for a in w] for w in v._mpi_]) for k, v in orbit[o][i].items()]
             for o, i in [('w6d', 1), ('w24', 3), ('w16', 0)]]
    args = [d, spec, coeff]
    try:
        import flint
    except ImportError:
        # Read-only fallback on this host. Do not install in the shared venv.
        cache = Path.home()/'.cache/uv/archive-v0'
        packages = sorted(cache.glob('*/lib/python3.13/site-packages/python_flint-0.9.0.dist-info'))
        python = Path.home()/'.local/share/uv/python/cpython-3.13-macos-aarch64-none/bin/python3.13'
        if not packages or not python.exists():
            raise RuntimeError('Need python-flint 0.9.0 or cached uv Python 3.13 backend')
        job = subprocess.run([str(python), '-B', str(Path(__file__).resolve()), '--arb'],
                             input=json.dumps(args), stdout=subprocess.PIPE, text=True, check=True,
                             env=dict(os.environ, PYTHONPATH=str(packages[0].parent)))
        result = json.loads(job.stdout)
    else:
        result = backend(*args)
    result['limbs'] = limb_benchmark()
    result['scope'] = '[OPEN] full welded C1, exact 797 preimages, Gram thresholds and complete runtime'
    result.update(hashes=hashes, driver=sys.version.split()[0], mp_iv_version=mp.__version__,
                  wall_seconds=clock()-t0, mp_iv_10000_seconds=bench,
                  benchmark_speedup=bench/result['arb_10000_seconds'])
    output = json.dumps(result, indent=2, allow_nan=False)
    (HERE/'p8b_pilot_results.json').write_text(output+'\n')
    print(output)


def dot(a, b):
    return sum(i*j for i, j in zip(a, b))


def norm(a):
    return dot(a, a).sqrt()


def unit(a):
    d = norm(a)
    return [i/d for i in a]


def cross(a, b):
    return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]


def dyadic(w):
    sign, mantissa, exponent, _ = w
    return R(((-1)**sign*mantissa, exponent))


def limbs(row):
    return sum(R(float.fromhex(a)) for a in row)


def up(x):
    assert x.is_finite()
    y = math.nextafter(float(x.upper()), math.inf)
    assert R(y) > x
    return y


def down(x):
    return -up(-x)


def ends(x):
    return [down(x), up(x)]


def sym(r):
    return R(0, r.abs_upper())


def require(test):
    if not test:
        raise Split()


class Split(Exception):
    pass


class Polar:
    """W(log radius, angle). Separate the radial and angular dictionaries."""
    def __init__(self, data):
        rows = sorted({tuple(k[:3]) for k, _ in data})
        cols = sorted({tuple(k[3:]) for k, _ in data})
        self.rad = [(a+b*nu, p) for a, b, p in rows]
        self.ang = [(q, a+b*nu, kind) for q, a, b, kind in cols]
        self.A = M(len(rows), len(cols))
        self.data = []
        for k, v in data:
            lo, hi = map(dyadic, v)
            assert lo <= hi
            val = lo.union(hi)
            self.A[rows.index(tuple(k[:3])), cols.index(tuple(k[3:]))] = val
            self.data.append((k, val))

    def __call__(self, x, y, grad=True):
        rr = x*x+y*y
        require(rr > 0 and x > 0)
        a, b = rr.log()/2, (y/x).atan()
        u, du, v, dv = [], [], [], []
        ap, bp = [one, a, a*a, a*a*a], [one, b, b*b, b*b*b]
        for n, p in self.rad:
            e = (a*n).exp()
            u.append(e*ap[p])
            if grad:
                du.append(e*(n*ap[p]+p*ap[p-1]))
        for q, m, kind in self.ang:
            s, c = (b*m).sin_cos()
            f = s if kind else c
            v.append(bp[q]*f)
            if grad:
                dv.append(bp[q]*m*(c if kind else -s)+q*bp[q-1]*f)
        if not grad:
            return (M(1, len(u), u)*self.A*M(len(v), 1, v))[0, 0]
        z = M(2, len(u), u+du)*self.A*M(2, len(v), v+dv).transpose()
        return z[0, 0], (x*z[1, 0]-y*z[0, 1])/rr, (y*z[1, 0]+x*z[0, 1])/rr


class Frame:
    """SO(3) graph conversion via a certified fixed point for the normal height."""
    def __init__(self, p, ray1, ray2, W):
        b = unit([x+y for x, y in zip(ray1, ray2)])
        w = unit([y-x for x, y in zip(ray1, ray2)])
        n = unit(cross(b, w))
        self.u, self.v, self.h = [dot([x-half for x in p], e) for e in (U, V, N)]
        a, b0, c, d = dot(b,U), dot(w,U), dot(b,V), dot(w,V)
        det = a*d-b0*c
        self.xu, self.xv, self.yu, self.yv = d/det, -b0/det, -c/det, a/det
        self.ic = 1/dot(n,N)
        pu, pv = dot(n,U), dot(n,V)
        self.gu, self.gv = -pu*self.ic, -pv*self.ic
        self.ax, self.ay = self.xu*pu+self.xv*pv, self.yu*pu+self.yv*pv
        self.W = W

    def chart(self, u, v, key, previous, records):
        # Input rectangle. Also enclose value at its exact midpoint.
        du, dv = u.mid()-self.u, v.mid()-self.v
        x, y = self.xu*du+self.xv*dv, self.yu*du+self.yv*dv
        dx = self.xu*sym(u.rad())+self.xv*sym(v.rad())
        dy = self.yu*sym(u.rad())+self.yv*sym(v.rad())
        w = self.W
        seed = previous.get(key, (zero, zero))[1].mid()
        if not (x-seed*self.ax > 0):
            seed = zero
        for _ in range(3):
            seed = w(x-self.ax*seed, y-self.ay*seed, False).mid()
        xc, yc = x-self.ax*seed, y-self.ay*seed
        err = w(xc, yc, False)-seed
        width = (dx.abs_upper()+dy.abs_upper())*half+err.abs_upper()*2+R('1e-54')
        for _ in range(3):
            tube = sym(width)
            _, wx, wy = w(xc+dx-self.ax*tube, yc+dy-self.ay*tube)
            d = -self.ax*wx-self.ay*wy
            require(abs(d) < R('.8'))
            delta = err+wx*dx+wy*dy+d*tube
            if tube.contains_interior(delta):
                break
            width = 2*delta.abs_upper()
        else:
            raise Split()
        # Same tube proves local uniqueness. The mean value equation tightens it.
        center = seed+err/(1-d)
        su = (wx*self.xu+wy*self.yu)/(1-d)
        sv = (wx*self.xv+wy*self.yv)/(1-d)
        image = center+su*sym(u.rad())+sv*sym(v.rad())
        # Uniqueness also on the hull to zero, selecting the same
        # near-zero solution even at a newly activated outer ramp.
        whole = (seed+tube).union(zero)
        _, wx0, wy0 = w(x+dx-self.ax*whole, y+dy-self.ay*whole)
        require(abs(self.ax*wx0+self.ay*wy0)<1)
        records[key] = (seed+tube, image)
        h = self.h+self.gu*du+self.gv*dv+self.ic*center
        return h, self.gu+self.ic*su, self.gv+self.ic*sv


def setup(d, spec, coeff):
    global U,V,N,alpha,nu,frames,poly,knots,rings,ak,bk,zero,half,one,three
    zero, half, one, three = R(0), R(.5), R(1), R(3)
    ak, bk, si, om, phi = map(limbs, d['jet_qd4_hex'][:5])
    alpha = (-one/3).acos()
    nu = R.pi()/alpha
    i2, i3, i6 = (R(i).rsqrt() for i in (2,3,6))
    t = 2*i6
    U, V, N = [-i2,zero,i2], [-i3]*3, [-i6,2*i6,-i6]
    r1 = [zero,(om-alpha).cos(),(om-alpha).sin()]
    r2 = [t,-i3*(om-alpha/2).cos(),-i3*(om-alpha/2).sin()]
    r3 = [-i3/3+R(8).sqrt()/3*(phi.cos()*a+phi.sin()*b) for a,b in zip(U,N)]
    W = list(map(Polar, coeff))
    frames = [Frame([zero,half,one], [zero,-i3,-t], [t,i3,zero], W[0]),
              Frame([zero,bk,ak], r1,r2,W[1]), Frame([si]*3,[i3]*3,r3,W[2])]
    co = list(map(limbs, d['c2_lin_qd4_hex']))
    n = spec['n_bulk']
    poly = Rect(spec['bulk_i'],spec['bulk_j'],co[:n])
    assert (spec['u_mid'],spec['u_rad'],spec['v_rad'],spec['r_pow'],spec['gamma_scale'],
            spec['rot_c'][1],spec['rot_s'][1],spec['c0_param'],spec['th_half'][1]) == (
            .354,.356,.335,8,2.75,math.cos(1.859),math.sin(1.859),.88,1.08)
    a, dx, eps = [R(spec[s]) for s in ('xi0','dxi','delta')]
    knots = [(a,a+2*eps), (a+dx-eps,a+dx+eps), (a+2*dx-eps,a+2*dx+eps),
             (a+3*dx-2*eps,a+3*dx)]
    rings = []
    for i in range(6):
        j = spec['ring_off'][i]
        sl = slice(j,j+spec['ring_cnt'][i])
        rings.append(Rect(spec['ring_a'][sl],spec['ring_b'][sl],co[n:][sl]))


class Rect:
    """Translate the full tensor polynomial before range evaluation."""
    def __init__(self, i, j, c):
        a, b = max(i)+1, max(j)+1
        mat = M(a,b)
        for p,q,v in zip(i,j,c):
            mat[p,q] = v
        def power(n):
            P = [Poly([1]),Poly([0,1])]
            for _ in range(2,n):
                P.append(Poly([0,2])*P[-1]-P[-2])
            return M(n,n,[f[k] for f in P for k in range(n)])
        self.C = power(a).transpose()*mat*power(b)
        self.rows = [Poly(r) for r in self.C.tolist()]

    @lru_cache(maxsize=512)
    def translate(self, a, b):
        y, x = Poly([R(b),1]), Poly([R(a),1])
        f = [p(y) for p in self.rows]
        h = [Poly([r[k] for r in f])(x) for k in range(self.C.ncols())]
        return h, [p.derivative() for p in h]

    def value_grad(self, x, y):
        # Cache index is an arbitrary dyadic translation, included in the subtraction.
        a, b = (round(float(t.mid())*512)/512 for t in (x,y))
        p, q = self.translate(a,b)
        x, y = x-R(a), y-R(b)
        z = Poly([g(x) for g in p])
        return z(y), Poly([g(x) for g in q])(y), z.derivative()(y)


def ramp(x):
    if x <= 0:
        return zero, zero
    if x >= 1:
        return one, zero
    # Clamped value range by monotonicity. S' vanishes at the ends.
    a, b = x.lower().max(zero), x.upper().min(one)
    def s(t):
        return t**5*(126+t*(-420+t*(540+t*(-315+70*t))))
    return s(a).union(s(b)), 630*(x*(1-x))**4


def ring(index, u, v, r, xi):
    dx, dy = u-frames[index].u, v-frames[index].v
    ex, ey = dx/r, dy/r
    if index == 0:
        odd = ey/R(.88)
        th = 2*odd**2-1
        dt, do = 4*odd*ex/R(.88), ex/R(.88)
    else:
        c, s = R(math.cos(1.859)), R(math.sin(1.859))
        xx, yy = c*dx-s*dy, s*dx+c*dy
        require(xx > 0)
        th = (yy/xx).atan()/R(1.08)
        dt, odd, do = 1/R(1.08), one,zero
    val = gx = gy = zero
    for k in range(3):
        a,b = knots[k]
        c,d = knots[k+1]
        if xi <= a or xi >= d:
            continue
        rise, dr = ramp((xi-a)/(b-a))
        fall, df = ramp((d-xi)/(d-c))
        mid, scale = (a+d)/2,(d-a)/2
        factor = (8*(xi-mid)+R(2.75)*mid).exp()
        W = rise*fall*factor
        DW = 8*W+factor*(dr*fall/(b-a)-rise*df/(d-c))
        z, gx0, gy0 = rings[3*index+k].value_grad((xi-mid)/scale,th)
        vx = odd*(DW*z+W*gx0/scale)
        vy = W*(do*z+odd*gy0*dt)
        val += W*odd*z
        gx += (ex*vx-ey*vy)/r
        gy += (ey*vx+ex*vy)/r
    return val,gx,gy


def graph(u, v, previous):
    records = {}
    # Return h at midpoint and two derivatives over the entire rectangle.
    def corner(i, sign=1):
        h, p, q = frames[i].chart(u, sign*v, (i,sign), previous, records)
        return sign*h, sign*p, q
    def exterior(skip):
        x, y = (u-R(.354))/R(.356), v/R(.335)
        h, p, q = poly.value_grad(x,y)
        h0 = poly.value_grad((u.mid()-R(.354))/R(.356),v.mid()/R(.335))[0]
        p, q = p/R(.356), q/R(.335)
        for i,sign in [(0,1),(1,1),(1,-1),(2,1),(2,-1)]:
            if sign == 1 and i == skip:
                continue
            a,b,c = corner(i,sign)
            h0,p,q = h0+a,p+b,q+c
        return h0,p,q
    active = []
    for i, f in enumerate(frames):
        r2 = (u-f.u)**2+(v-f.v)**2
        require(r2 > 0)
        r = r2.sqrt()
        if not r.log() >= knots[3][1]:
            active.append((i,r))
    if not active:
        return exterior(-1),records
    require(len(active)==1 and active[0][0] in (0,1))
    i, r = active[0]
    m = frames[i]
    xi = r.log()
    uc, vc = u.mid(), v.mid()
    rc = ((uc-m.u)**2+(vc-m.v)**2).sqrt()
    h, p, q = corner(i)
    if not xi <= knots[0][0]:
        _,rx,ry = ring(i,u,v,r,xi)
        h += ring(i,uc,vc,rc,rc.log())[0]
        p,q = p+rx,q+ry
    a,b = knots[3]
    if not xi <= a:
        w, dw = ramp((xi-a)/(b-a))
        val,gu,gv = exterior(i)
        full = val+gu*sym(u.rad())+gv*sym(v.rad())
        d = full*dw/((b-a)*r*r)
        h += ramp((rc.log()-a)/(b-a))[0]*val
        p, q = p+w*gu+d*(u-m.u), q+w*gv+d*(v-m.v)
    return (h,p,q),records


def tangent(p,q):
    a = -(R(2).sqrt()+q)/(three.sqrt()+p)
    chord = (frames[1].u-frames[0].u)/frames[1].v
    require(a < 0 and (1+a*chord)>0)
    dev = abs(((a-chord)/(1+a*chord)).atan())
    # Speed excess over projection onto the physical chord.
    velocity = [a,one,-R(2).sqrt()-three.sqrt()*a]
    direction = unit([chord,one,-R(2).sqrt()-three.sqrt()*chord])
    normal = cross(velocity,direction)
    proj = dot(velocity,direction)
    require(proj>0)
    excess = sum(x.abs_lower()**2 for x in normal).union(sum(x.abs_upper()**2 for x in normal))
    return a, dev, excess/(norm(velocity)+proj)


def terminal(index, end):
    # Bound W and its gradient throughout the terminal disk directly.
    f = frames[index]
    radius = R('2e-7')
    log = -radius.log()
    G = zero
    for (a,b,p,q,c,d,k),z in f.W.data:
        n, m = a+b*nu, c+d*nu
        assert n > 1 and (n-1)*log > p
        G += abs(z)*radius**(n-1)*log**p*R.pi()**q*(n+p+abs(m)+q)
    assert G < R('.0001')
    # u-u* in [-1.1,-.5]*(v-v*). For all these rays x positive.
    e = 1 if index == 0 else -1
    slopes = R('-1.1').union(R('-.5'))
    x, y = e*(f.xu*slopes+f.xv),e*(f.yu*slopes+f.yv)
    ax,ay = f.ax,f.ay
    assert x-abs(ax)/100>0
    assert x.abs_upper()+y.abs_upper()+(abs(ax)+abs(ay))/100 < 4
    assert (1+R('1.1'))*end < R('1e-7')
    assert 4*end < radius and 4*G < one/100
    assert (abs(ax)+abs(ay))*G < half
    gu = f.gu+sym(abs(f.ic)*G*(abs(f.xu)+abs(f.yu))/(1-(abs(ax)+abs(ay))*G))
    gv = f.gv+sym(abs(f.ic)*G*(abs(f.xv)+abs(f.yv))/(1-(abs(ax)+abs(ay))*G))
    slope, dev, speed = tangent(gu,gv)
    assert slopes.contains_interior(slope) and dev < R('.06') and gu+three.sqrt()>0
    return slope,dev,speed,G


def panels():
    t0 = clock()
    D, A = frames[:2]
    assert A.u > R('.45') and D.v.contains(0)
    end = R((1,-25))
    sl, dl, vl, gl = terminal(0,end)
    sr, dr, vr, gr = terminal(1,end)
    worst = max(dl.abs_upper(),dr.abs_upper())
    length = end*(vl+vr)
    left = (D.u+sl*end, sl, {(0,1):(sym(end/100),sym(4*gl*end))})
    count, failed, max_depth, joins = 0,0,0,0
    overall = []
    def panel(a,b,prev,depth):
        nonlocal worst, length, count, failed, max_depth, joins
        u0, guess, last = prev
        v = a.union(b)
        step = v.mid()-a
        z = (u0+guess*step).mid()
        radius = 2*v.rad()+u0.rad()*2
        u = z+sym(radius)
        assert u.mid() == z
        try:
            (h,p,q), rec = graph(u,v,last)
            f0 = h+three.sqrt()*u.mid()+R(2).sqrt()*v.mid()-R(6).sqrt()/2
            fu, fv = three.sqrt()+p, R(2).sqrt()+q
            require(fu>0)
            slope, dev, speed = tangent(p,q)
            require(dev<R('.045'))
            w = 1/fu.mid()
            K = -w*(f0+fv*sym(v.rad()))+(1-w*fu)*sym(u.rad())
            require(u.contains_interior(z+K) and abs(1-w*fu)<1)
            # Previous root lies in uniqueness domain. Match each persistent
            # auxiliary SO(3) root in the intersection of the input rectangles.
            require(u.contains_interior(u0))
            for key in last.keys() & rec.keys():
                t1,r1 = last[key]
                t2,r2 = rec[key]
                require(t1.contains(r2) or t2.contains(r1))
            endpoint = z-(f0+fv*(b-v.mid()))/fu
            endpoint = endpoint.intersection(u0+slope*(b-a))
            require(endpoint.is_finite())
        except Split:
            failed += 1
            if depth >= 26:
                print('failed at',a,b,u0,guess,last,file=sys.stderr)
                raise
            c = (a+b)/2
            return panel(c,b,panel(a,c,prev,depth+1),depth+1)
        joins += len(last.keys() & rec.keys())
        length += speed*(b-a)
        worst = max(worst,dev.abs_upper())
        count += 1
        max_depth = max(max_depth,depth)
        overall.append((a,b,rec,u,endpoint))
        return endpoint,slope,rec
    cuts = [end]
    while cuts[-1] < A.v/4:
        cuts.append(2*cuts[-1])
    cuts = cuts+[A.v/2]+[A.v-t for t in reversed(cuts)]
    for a,b in zip(cuts,cuts[1:]):
        assert a < b
        left = panel(a,b,left,0)
    _,_,rec,u,endpoint = overall[-1]
    assert u.contains_interior(A.u-sr*end)
    assert rec[1,1][0].contains(sym(4*gr*end)) or sym(end/100).contains(rec[1,1][1])
    assert endpoint.overlaps(A.u-sr*end)
    chord = ((half-bk)**2+(one-ak)**2).sqrt()
    length += chord
    # Each D/A chart occurs on a contiguous chain of boxes.
    for key in {(0,1),(1,1),(1,-1),(2,1),(2,-1)}:
        ids = [k for k,row in enumerate(overall) if key in row[2]]
        assert ids and len(ids)==ids[-1]-ids[0]+1
    assert length>R('.415') and worst<R('.06')
    return dict(status='[PROVED] e24', seconds=clock()-t0, boxes=count, terminal_boxes=2, max_depth=max_depth,
                bisections=failed, matched_auxiliary_roots=joins,
                D_A_grad_majorants=[up(gl),up(gr)], terminal_v_exact='2^-25', terminal_v_upper=up(end),
                physical_chord=ends(chord), length=ends(length), tangent_radians_upper=up(worst))


def D_chart_checks():
    f = frames[0]
    # The incident mirror in tangent coordinates is n = b W, |b|<1.
    t = [zero,-three.rsqrt(),-2*R(6).rsqrt()]
    e = [2*R(6).rsqrt(),three.rsqrt(),zero]
    con = unit([x+y/3 for x,y in zip(e,t)])
    normal = unit(cross(t,con))
    assert abs(normal[0]/con[0])<1
    assert abs(f.ic)<R('1.02') and norm([f.ax,f.ay])<R('.18')
    assert f.u-R('.01')>frames[1].u and R('.00019').log()<knots[0][0]
    assert all(k[2]==k[3]==0 and k[-1]==1 for k,v in f.W.data)
    # F24 = x-axis cross oriented spatial chord, as in P4-A.
    frame = unit(cross([one,zero,zero], [zero,bk-half,ak-one]))
    assert abs(dot(normal,frame))>R('.85')


def djet(r, complex_domain=False):
    # Bound each j-linear derivative of W/r on the rescaled D graph.
    # For complex arguments this bounds componentwise partials.
    out = [zero]*5
    for (a,b,p,q,c,d,k),z in frames[0].W.data:
        n, m = a+b*nu, c+d*nu
        assert n>1
        if complex_domain:
            weight = abs(z)*r**(n-1)*2**n*(abs(m)*R('1.4')).exp()
            lo = R('.2')
        else:
            weight = abs(z)*r**(n-1)*R('1.1')**n
            lo = R('.9')
        for j in range(5):
            def fall(t,k):
                return math.prod(abs(t-i) for i in range(k))
            out[j] += weight/lo**j*sum(math.comb(j,l)*fall((n+m)/2,l)*fall((n-m)/2,j-l) for l in range(j+1))
    return out


def strip():
    t0 = clock()
    D_chart_checks()
    # In units r=L exp(x0). Polydisk widths .15 in x and .30 in y.
    r = R('.417')*R(-40).exp()
    xx, yy = R('.15'), R('.30')
    sm = R(-40).exp()
    err = 4*sm
    da = xx.exp()*yy.cosh()-1+err
    vv = xx.exp()*yy.sinh()+err
    assert da<R('.22') and vv<R('.36')
    ds = (1+da)*(yy/4).exp()-1+10*sm
    assert ds<R('.33')
    assert 1-da-vv-R('.01')>R('.4')
    eps = max((2**j*h).abs_upper() for j,h in enumerate(djet(r,True)[:3]))
    assert eps < R('1e-8')
    # See blueprint for the implicit mirror and shifted planar graph estimates.
    F = 6*eps+vv*14*eps+vv**2*50*eps/(2*R('.75'))
    assert F<20*eps and 30*eps<R('.01')
    delta = 24*eps
    h = R('.08')
    dx = 2*delta/h
    dxx = 4*delta/h**2
    # Z0 is conformal harmonic, |DZ0|_F<=2, |D^2 Z0|_F<=4.
    metric = (4+dx)*dx
    assert metric<R('.01')
    E = 2*metric/(1-2*metric-err*10)
    drift = (2+dx)/(1-metric-err*10)*(2*dxx+E*(4+dxx))
    # Two exact zeros and one exact zero respectively, use Schwarz.
    rad = R('.20')
    assert h+rad < yy and h < xx
    E2, b1 = E/rad**2, drift/rad
    assert E2<R('.007254') and b1<R('.010903')
    return dict(status='[PROVED] D-side strip on e24', seconds=clock()-t0,
                x_upper=-40, y_closed=[0,.1], eps=up(eps), E_over_y2=up(E2),
                b_over_y=up(b1), method='analytic factoring, Cauchy and Schwarz',
                comparison_global_samples=[.006253,.009399])


def arm_bounds(w,e,D,G):
    """Propagate scaled operator bounds from graph to both Hermite arm jets."""
    def check(values,ceilings):
        assert len(values)==len(ceilings)
        assert all(a<b for a,b in zip(values,ceilings)), (values,ceilings)
    # w(t)=W(t,b*w(t)). Quantities here are divided by e.
    inv = 1/(1-e*w[1])
    h1 = w[1]*inv
    q1 = 1+e*h1
    h2 = w[2]*q1**2*inv
    h3 = (w[3]*q1**3+3*w[2]*q1*h2*e)*inv
    h4 = (w[4]*q1**4+6*w[3]*q1*q1*h2*e+
          w[2]*(3*h2*h2*e**2+4*q1*h3*e))*inv
    check([h1,h2,h3,h4],list(map(R,['.27','.19','.08','.12'])))

    def normalization(a,b,c,d,factor):
        # Derivatives through 3 of ((1+factor |P|^2)^(-1/2)-1)/e.
        k,h,j,l = [e*factor*x for x in (a*a,2*a*b,2*(b*b+a*c),2*(a*d+3*b*c))]
        return [k/2,h/2,j/2+3*h*h*e/4,l/2+9*h*j*e/4+15*h**3*e**2/8]

    m0,m1,m2,m3 = normalization(h1,h2,h3,h4,2)
    check([m0,m1,m2,m3],[10*e]*4)
    dt2,dt3,dt4 = m1,m2+m1*m1*e,m3+4*m1*m2*e+m1**3*e**2
    L = R(2).sqrt()
    y = [L*w[0]+m0,L*h1+m0,
         L*(h2+h1*dt2*e)+dt2,
         L*(h3+3*h2*dt2*e+h1*dt3*e)+dt3,
         L*(h4+6*h3*dt2*e+h2*(3*dt2**2*e**2+4*dt3*e)+h1*dt4*e)+dt4]
    check(y,list(map(R,['.22','.40','.28','.12','.18'])))
    # The horizontal projection of a spatial arclength derivative costs <=1.
    p = [w[1],w[2],w[3]+w[2]*y[2]*e,w[4]+3*w[3]*y[2]*e+w[2]*y[3]*e]
    d = normalization(*p,1)
    normal = [p[j]+d[j]+sum(math.comb(j,k)*p[k]*d[j-k]*e for k in range(j+1))
              for j in range(4)]
    check(normal,list(map(R,['.27','.19','.08','.12'])))
    con = [normal[j]+y[j+1]+sum(math.comb(j,k)*normal[k]*y[j+1-k]*e
            for k in range(1,j)) for j in range(4)]
    check(con,list(map(R,['.68','.48','.21','.31'])))
    # Radial change from arclength. s(R)=R/(1+R*r/L), rho=R*s'(R).
    l = R('.0003')
    ds = [l,2*l,2*l,6*l*l*e,24*l**3*e**2]
    def change(a):
        return [a[0],a[1],a[2]+a[1]*ds[2]*e,
                a[3]+3*a[2]*ds[2]*e+a[1]*ds[3]*e]
    check([a+b for a,b in zip(change(y),ds)],D)
    n = change(con)
    rho = [ds[j+1]+j*ds[j] for j in range(4)]
    check([rho[j]+n[j]+(j*n[j-1] if j else zero)+
           e*sum(math.comb(j,k)*rho[k]*n[j-k] for k in range(j+1))
           for j in range(4)],G)


def D_sector():
    """Real full-angle Hermite D cap. Units r for coordinates and e for defects."""
    t0 = clock()
    r = R(-25).exp()
    e = R(-16).exp()
    assert nu > R('1.64') and r/R('.415') < R('.0003')*e
    assert all(a+b*nu>=R('1.64') for (a,b,*_),v in frames[0].W.data)
    w = [q/e for q in djet(r)]
    assert all(x<R(y) for x,y in zip(w,['.14','.26','.18','.072','.108']))
    # Bounds for the radial and angular Hermite errors in the blueprint.
    D = list(map(R,['.23','.41','.29','.13']))
    G = list(map(R,['.69','1.17','1.20','.96']))
    arm_bounds(w,e,D,G)
    def polar(i,j):
        return (D[i]*[1,3/alpha,12/alpha**2,24/alpha**3][j]
                + G[i]*[alpha/4,2,8/alpha,12/alpha**2][j])
    t = [sum(math.comb(j,k)*polar(k,j-k) for k in range(j+1)) for j in range(4)]
    err = [q*R('1.02') for q in [t[0],t[1],t[2]+t[1],t[3]+3*t[2]+3*t[1]]]
    assert all(x<y for x,y in zip(err,[1,3,14,73]))
    # q+gamma W(q)=P^-1 F. Derivative operator norms for X=(q,W).
    gain = 1/(1-R('.18')*w[1]*e)
    p = 1+err[1]*e
    X1 = err[1]+R('1.18')*w[1]*gain*p
    W2 = gain*(w[2]*(p*gain)**2+w[1]*err[2]*e)
    X2 = err[2]+R('1.18')*W2
    W3 = gain*(w[3]*(p*gain)**3+3*w[2]*p*gain*X2*e+w[1]*err[3]*e)
    X3 = err[3]+R('1.18')*W3
    assert X1<4 and X2<15 and X3<74
    # Frobenius cost of metric and curvature defects, deliberately rounded up.
    # Coefficients are normalized by e; see blueprint for the contractions.
    E,DE,b,Db,V0,DV = [R(x) for x in (12,65,32,250,1,1)]
    scale = 1+X1*e
    Gmax = 1/(1-X1*e)**2
    dG = 2*scale*X2*Gmax**2
    assert E>R(2).sqrt()*X1*(2+X1*e)*Gmax and DE>2*dG
    trace = 2*Gmax*X2
    assert b>Gmax*scale*trace
    dtrace = 2*(dG*X2*e+Gmax*X3)
    assert Db>R(2).sqrt()*((dG*scale+Gmax*X2)*trace*e+Gmax*scale*dtrace)
    assert V0>2*w[2]**2*e and DV>10*(w[2]*w[3]+w[1]*w[2]**3*e**2)*e
    metric = norm([E,b,V0,E,b+DE,Db+V0,DV])
    Hstar, vstar = R('21.113274'), R('9.614')
    jac = R('1.1')*metric*e*Hstar
    transport = R(50)*e*Hstar
    angle = 2000*r+40*8*e*vstar
    assert jac+transport < R('.001') and angle<R('.001')
    # A complete alternate test column uses a log quintic on [-26,-25].
    # Differentiate its flat Laplacian commutator explicitly. These are
    # loose upper bounds, not a pass test for a fitted column.
    bulk_cut = 200*(jac+transport)+R('1.1')*160*Hstar
    edge_cut = 12+angle
    return dict(status='[PROVED] full D sector u<=-25, explicit tangent extension',
                seconds=clock()-t0, exp_minus16=up(e), scaled_W_jets=list(map(up,w)),
                scaled_cap_jet_errors=list(map(up,[X1,X2,X3])),
                uncut_material_K3_sector_coordinates=up(Hstar),
                uncut_physical_Jacobi=up(jac), explicit_transport=up(transport),
                uncut_strong_F=up(jac+transport), smooth_localized_angle=up(angle),
                alternate_quintic_trial_whole_F=up(bulk_cut),
                alternate_quintic_trial_whole_angle=up(edge_cut))


def all_channels():
    # Only an implication. No sampled P6-A guard is accepted as a proof.
    guard = json.loads((HERE/'p6a_chart_results.json').read_text())['budget']['guards']['2/0.9']
    g = guard['assumed']
    E,DE,b,Db,V0,DV = map(R,g['cap_deep_metric'])
    J = R(g['cap_deep_force'])*norm([E,b,V0,E,b+DE,Db+V0,DV])
    cp = R(g['cap_deep_X'])
    v,H = R('9.614'), R('21.113274')
    r,q = R(-25).exp(),R(-16).exp()
    ell = max(R(a).upper() for a in g['ell_deep'])
    shape = max(R(a).upper() for a in g['S_deep'])
    B = max(R(a).upper() for a in g['Bdiff'])
    lift = v*R('4.657')
    common = 100*q*ell*lift
    normal = cp*(H+common)
    plane = cp*(R(g['Binfty'])+100*B*q)*lift
    coeff = {k:R(t[1]) for k,t in guard['coefficients'].items()}
    material = norm([plane,coeff['W']*normal+coeff['p']*plane])
    interior = J*q*H+4*cp*common
    angle = 2000*r+40*q*v*shape+1000*q*v*ell
    vol = coeff['volume']*(R(g['cap_d_over_r'])*r)**R('2.5')*normal
    assert material<84 and interior<R('1e-5') and angle<R('1e-5')
    return dict(status='[CONDITIONAL] P6-A deep guards, entire unit low band, pure cone only',
                competitor_material_upper=up(material), strong_before_transport=up(interior),
                localized_angle=up(angle), volume=up(vol),
                global_transport_coefficient=up(coeff['transport']),
                excludes='finite region, fitted corrections, direct block, global transport')


def mellin():
    """Independent continuous synthesis check on the D link, c=J=-1."""
    t0 = clock()
    def integral(func):
        val = C.integral(func,0,14,rel_tol=R((1,-185)),abs_tol=R((1,-185)))
        assert val.is_finite() and val.rad()<R((1,-169))
        return val

    def den(k):
        z = C(1.5)+C(0,1)*k
        f = (alpha*z).cos()
        return (z*(f-1)*(f+1)*(f+one/3)*(-3*alpha*k).exp(),z,f)

    def mass(k,analytic):
        R2 = den(k)[0]*den(k.conjugate())[0].conjugate()
        return 1/(R2*(1+k*k)*(1+k*k).sqrt(analytic=analytic))
    total = integral(mass).real
    assert total>85 and total<86
    q0 = total.rsqrt()

    def base(k,analytic):
        D,z,f = den(k)
        R2 = D*den(k.conjugate())[0].conjugate()
        Y = ((-25*C(0,1)*k).exp()*q0/
             (R.pi().sqrt()*(1+k*k)*(1+k*k).sqrt(analytic=analytic)*R2.sqrt(analytic=analytic)))
        return z,f,Y

    def field(k,analytic,mode):
        z,f,Y = base(k,analytic)
        if mode=='target':
            return Y
        if mode=='edge':
            return Y*(z*(alpha*z).cos()+z*(zero*z).cos())/(z*(f+1))
        h = Y/(z*(f+1))
        x,y = z*alpha*3/4,z*alpha/4
        if mode=='radial':
            return z*z*h*(x.sin()-y.sin())
        if mode=='angular':
            return h*((-z*z)*x.sin()+z*z*y.sin())
        return h*(x.sin()-y.sin())
    vals = {m:integral(lambda k,a: field(k,a,m)).real
            for m in ('H','target','edge','radial','angular')}
    bulk = vals['radial']+vals['angular']
    lower = vals['edge']-vals['target']
    assert 0 in bulk and 0 in lower and abs(bulk)+abs(lower)<R((1,-169))
    assert not (0 in vals['H']) and not (0 in vals['edge'])
    return dict(status='[PROVED] continuous normalized phi0, real 24, ambient polynomial basis',
                theta='alpha/4', log_phase=-25, mass=total.str(58), q0=q0.str(58),
                values={k:v.str(56) for k,v in vals.items()},
                flat_bulk_error=up(bulk.abs_upper()), flat_edge_error=up(lower.abs_upper()),
                seconds=clock()-t0)


def exact_gram():
    """A full-width deterministic alternative to floating BLAS."""
    import random
    import resource
    import flint
    n,b = 797,2048
    rng = random.Random(224)
    old = flint.ctx.threads
    flint.ctx.threads = 12
    try:
        start = clock()
        a = flint.fmpz_mat(b,n,[rng.getrandbits(192)-(1<<191) for _ in range(b*n)])
        t = clock()
        g = a.transpose()*a
        dt = clock()-t
        assert g[17,736] == sum(int(a[i,17])*int(a[i,736]) for i in range(b))
        assert g[736,17] == g[17,736] and g[0,0]>0
        return dict(status='[MEASURED] exact signed 192-bit integer Gram, synthetic input',
                    rows=b,width=n,threads=flint.ctx.threads,random_input_seconds=t-start,
                    seconds=dt,proxy_989_tile_seconds=dt*989,
                    peak_backend_maxrss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    finally:
        flint.ctx.threads = old


def arb_gram():
    p = R.pi()
    a = M(256,192,[R((i%149+1,-8))*p for i in range(256*192)])
    t = clock()
    z = a.transpose()*a
    dt = clock()-t
    assert z[18,131].overlaps(sum(a[j,18]*a[j,131] for j in range(256)))
    return dict(status='[MEASURED] synthetic dense matrix', width=192, rows=256,
                seconds=dt, dense_MAC_per_second=256*192**2/dt)


def backend(d,spec,coeff):
    import flint
    global R,C,M,Poly
    R,C,M,Poly = flint.arb,flint.acb,flint.arb_mat,flint.arb_poly
    flint.ctx.prec = BITS
    x = R('.43')
    t = clock()
    for _ in range(10000):
        x.exp()*x.sin()/(1+x*x)
    bench = clock()-t
    setup(d,spec,coeff)
    res = panels()
    assert R(res['length'][1]) < R('.417')
    return dict(arb_10000_seconds=bench, backend=sys.version.split()[0], flint=flint.__version__,
                bits=BITS, e24=res, strip=strip(), D_sector=D_sector(),
                continuous=mellin(), all_channels=all_channels(), arb_gram=arb_gram(), exact_gram=exact_gram())


if __name__ == '__main__':
    if sys.argv[1:] == ['--arb']:
        print(json.dumps(backend(*json.load(sys.stdin))))
    else:
        main()
