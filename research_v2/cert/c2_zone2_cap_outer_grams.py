#!/usr/bin/env python3
"""P11-Z2v2. Outer matched annuli of the frozen 797-column trial."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import tempfile
from functools import lru_cache
from math import comb, factorial
from multiprocessing import get_context
for name in ("VECLIB_MAXIMUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name] = "1"

if not __debug__:
    raise RuntimeError('assertions required')
assert __debug__
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
OUT = HERE / 'c2_zone2_cap_outer_cert.json'
N = 797
PINS = {
    'c2_unified_trial_design.npz': '428bea62ab85d82b04edb29a70899732b1e1950d5a580e920eeff62fd23e49b6',
    'c2_unified_tails_cert.json': '4cded647dfe97d5166d5491915490c3b104a2ec4fddbf61725d112815cc30a6f',
    'c2_unified_tails_report.md': 'f86b6f7955d3f57da8a4a6fedfecca8e9aee46c800338aae27f7ce4c64fdcb20',
    'c2_unified_design_and_tails.py': '7f11f846a252a1c7e1a01b1e81fe6d8880d241a95272419354bb6202713326e2',
    'c2_projector_and_tails.py': '92f6bc746c75fb39e108f05ee361dc0917a838bd8a95e34c6f1242628c85a1bf',
    'c1_curves_cert.json': '801fb09b99a09224eefe4b2658b4423237345094bc652559a6536bf8b399b626',
    'c1_bulk_cert.json': '0c46e5d6aabd46614c5e718fbf1e7e2b7926b4a54f9b23042e37d78f8f444996',
    'c1_charts_cert.json': '8485755889ab3d523411bc93ce176c3725af3aa2b1da69b591d67ca83dceb4e7',
    'c1_charts_complete.py': 'ca242da3aa807316e6ab1036a9889d6d73b7a3d53622569ca86528dd4116fdd3',
    'c1_curves_and_traces.py': '9c200695c939ef9a9bfee1dc48f4cadb89d9369e92cc19262854e60c134a63ff',
    'c1_bulk_residual_and_area.py': '65373da9720349b18f6484d8ce53a8f710bbba9bcbec6b05b40f4df27ad91aa7',
    'c2_interior_grams_and_closure.py': '35718375c0e8320c6756b6d84369bddda276c9538dd76ddd4f108760a37b5aa0',
    'c2_interior_closure_cert.json': 'c3acc846014f112e41778c16b424abb1af83678b4310b95514a2b385402d567d',
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sanity(workers, rule):
    """Restrict the measured Stage 1 reference grid to the physical annuli."""
    import c2_unified_design_and_tails as s
    s.load_math(workers)
    np, a = s.np, s.a
    with tempfile.TemporaryDirectory() as temp:
        s.setup_cone(Path(temp), 448+32*rule)
    with np.load(s.DESIGN, allow_pickle=False) as arch:
        frozen = {k: arch[k].view('<f8') for k in arch.files if arch[k].dtype == '<u8'}
    for k, v in s.data.items():
        assert np.array_equal(frozen[k], v)
    groups = s.v.groups

    def selected(rule, f):
        for i, z, w, j in groups(rule, f):
            radius = abs(z-a.vertices[i])
            take = (radius > 5.e-7) & (radius < .125)
            z, w, j = z[take], w[take], j[take]
            u = s.cap_inverse(f, i, z)[0]
            take = (u >= -14) & (u <= np.log(.040))
            yield i, z[take], w[take], j[take]

    s.v.groups = selected
    Z, F, direct, cone, nobubble = np.zeros((5,N,N))
    count = 0
    for f in range(2):
        Y = np.vstack([frozen['trace'], *[frozen[f'field_{f}_{j}'] for j in range(3)],
                       *[frozen[f'bubble_{f}_{i}'] for i in range(3)]])
        for i, j, z, geom, op, idx, h, material, _, _ in s.panels(rule, f):
            if j == 0:
                D4 = s.fourth(rule, f, i)
                s.log('zone 2', f, i, count)
            count += len(z)
            jet, _, w, _, wt = geom
            u, t, D, d = s.cap_inverse(f, i, z)
            H, plane = s.cone_local(f, i, u, t, True)
            J, _ = s.jacobi(jet, w, d)
            A = s.product(H, s.cutoff('D', u))
            A[:,:,356:] = s.product(H[:,:,356:], s.cutoff('B',u))
            B = a.operate(np.einsum('qni,inj->qnj', J, D), A)
            G = op @ Y[idx]
            source = G+B
            F += source.T@source
            cone += B.T@B
            direct += G.T@G
            mask = idx >= s.m+sum(s.P)+s.V[f]
            without = source-op[:,mask]@Y[idx[mask]]
            nobubble += without.T@without
            fields = s.physical_jets(u, D, H, plane, jet, D4(z), 'D')
            for l, sl in enumerate([slice(h,h+s.P[0]),slice(h+s.P[0],h+sum(s.P)),slice(h+sum(s.P),None)]):
                T = material(l) @ Y[np.r_[idx[:h],idx[sl]]]
                T += (fields[l]*wt[:,:,None]).reshape(-1,N)
                Z += T.T@T
    for name, M in zip(('Z','F','direct','cone','without bubbles'), (Z,F,direct,cone,nobubble)):
        print('[MEASURED]', name, 'all, mid, deep', *[s.b.top(Q) for Q in (M,M[:350,:350],M[356:,356:])], flush=True)
    print('[MEASURED] nodes', count, flush=True)


def backend():
    try:
        import flint
    except ImportError:
        uv = Path.home()/'.cache/uv/archive-v0'
        packages = [sorted(uv.glob('*/lib/python3.13/site-packages/'+key+'.dist-info'))[0].parent
                    for key in ['python_flint-0.9.0','numpy-2.5.5']]
        exe = Path.home()/'.local/share/uv/python/cpython-3.13-macos-aarch64-none/bin/python3.13'
        os.execve(exe, [str(exe), '-B', str(Path(__file__).resolve()), *sys.argv[1:]],
                  dict(os.environ, PYTHONPATH=os.pathsep.join(map(str, packages))))
    assert flint.__version__ == '0.9.0'
    flint.ctx.prec = 224
    flint.ctx.threads = 1
    global c, g, R, interior, base
    import c1_charts_complete as c
    import c2_interior_grams_and_closure as interior
    g, R, base = c.g, flint.arb, interior.base


def full_model(v,n):
    # The P10-B chart evaluator normally compresses each arm to degree 8.
    # For cancellation use the whole available polynomial and its analytic tail.
    p = c.aspoly(v)
    rows = []
    for j in range(n+1):
        values = p.coeffs()
        rows.append([p[0]+g.sym(v.e*math.factorial(j)*2**j),*values[1:]])
        p = p.derivative()
    return rows


def arm_panels(workers, lo, hi):
    """Use the original logit grid but only solve panels needed by these radii."""
    from multiprocessing import get_context
    inputs = base.driver_data()
    interior.bulk_math.setup(*inputs)
    c.init(*inputs, interior.read('c1_curves_cert.json')['hashes'], None)
    node_setup()
    c.model = full_model
    c.VERT = {a: g.vertices(a) for a in c.NAMES}
    c.SERIES = {}
    for k, rows in c.archive['tables'].items():
        grid = [(R(p).union(R(p+dp))/R(q).union(R(q+dq))).log()
                for _,_,p,dp,q,dq,*_ in rows if p and q]
        assert all(a < b for a,b in zip(grid,grid[1:]))
        start = next(i for i,r in enumerate(rows) if r[2] and r[4])
        assert len(grid)==len(rows)-start-int(not rows[-1][4])
        c.SERIES[k] = start, [x.lower() for x in grid], [x.upper() for x in grid]
    jobs = sorted({(c.key(a),j) for pair in c.ARMS for a,end,_ in pair
                   for j in c.node_range(a,(1-2*end)*(lo.union(hi)/c.LENGTH[a]).log())})
    jobs = sorted(set(jobs)|{(k,j) for k,j in c.edge_jobs()
        if (k=='12' and c.readrow(k,j)[0]<.36) or (k in ['24','48'] and c.readrow(k,j)[0]<.72 and c.readrow(k,j)[1]>.28)})
    assert set(jobs) <= set(c.edge_jobs())
    with get_context('fork').Pool(workers) as pool:
        c.RAW = {(k,j):v for k,j,v in pool.imap(c.edge_panel,jobs)}
    g.deg(5)
    assert sorted(c.RAW)==jobs
    return jobs


def hermite(arms,t):
    """Value divided by r and the two columns of DF in the rotating frame."""
    sn, cs = (c.AL*t).sin_cos()
    L = g.mm([[cs,sn],[-sn,cs]],arms[0][:2])
    h = [[R(0),R(0)] for _ in range(3)]
    for j,(_,_,terms) in enumerate(arms):
        z = t if not j else 1-t
        sign = 1-2*j
        H = (1+2*z)*(1-z)**2
        K = c.AL*z*(1-z)**2
        dH = 6*z*(z-1)*sign/c.AL
        dK = (1-z)*(1-3*z)*sign
        for k,(D,G) in enumerate(terms):
            h[0][k] += H*D[0]+K*G[0]
            h[1][k] += H*D[1]+K*G[1]
            h[2][k] += dH*D[0]+dK*G[0]
    return g.add(L[0],h[0]), L, h


def reference_rim(prior, f, i):
    # Enclose the image of the entire closed reference disk sector t<=.015.
    # At t=0 quotient values are unnecessary since all h vanish.
    v = base.points()[f]
    a,b = interior.pentagon()[i]
    h = R('.015')
    errors = list(map(R,prior['foundations']['geometry']['velocity_error'][f]))
    top = R(0)
    for ix in range(8):
        for iy in range(8):
            x = a+h*R(2*ix-7,1)/8
            y = b+h*R(2*iy-7,1)/8
            if (x-a)**2+(y-b)**2 > h**2:
                continue
            _,d,w,H = interior.reference(x,y)
            if any(z < 0 for z in d):
                continue
            pos = [sum(w[j]*(q[k]-v[i][k]) for j,q in enumerate(v) if j!=i) for k in (0,1)]
            # The quotient of (curve - chord) by q(1-q) is at most twice
            # the velocity error, integrating from the closer endpoint.
            top = max(top,(g.norm(pos)+2*sum(abs(p)*e for p,e in zip(H,errors))).upper())
    assert top < R('.022'),top
    return top


def collar_site(i,prior,record):
    # Extend injectivity past the requested rectangle so an incident side
    # outside the auxiliary cap cannot enter the image under consideration.
    low,high,guard = R('.030'),R('.040'),R('.060')
    assert R(record['first_order']['P_inverse_perturbation']) < R('.287')
    assert R(record['first_order']['abs_det_lower']) > R('.50')
    assert R(record['cap_d_over_r']) < R('1.025')
    pair = c.ARMS[i]
    sign = 1 if i < 3 else -1
    assert record['orientation']==sign
    top, bottom, dmax, dmin = R('.287'), R('.50'), R('1.025')*low, R(1)
    def arms(s):
        return [c.cap_arm(a,s) for a in pair]
    n, m = 48,64
    for j in range(n):
        r = (low+(guard-low)*j/n).union(low+(guard-low)*(j+1)/n)
        trial = arms(r)
        for k in range(m):
            t = R(2*k+1,1)/(2*m)
            q,L,h = hermite(trial,t)
            # Right multiplication of row vectors by P inverse.
            delta = c.size(sum(g.mm(h[1:],g.inv(trial[0][:2])),[]))
            jac = g.det(g.add(L[0],h[1]),g.add(L[1],h[2]))*sign
            top, bottom = max(top,delta.upper()),min(bottom,jac.lower())
            if j < 16:
                d = r*g.norm(q)
                dmax, dmin = max(dmax,d.upper()),min(dmin,d.lower())
    assert top < 1 and bottom > 0 and dmax < R('.048') and dmin > R('.022'),(i,top,bottom,dmax,dmin)
    outer = arms(high)
    rim = min((high*g.norm(hermite(outer,R(2*k+1,1)/(2*m))[0])).lower() for k in range(m))
    guard_arms = arms(guard)
    side = min((guard*g.norm(hermite(guard_arms,R(k))[0])).lower() for k in (0,1))
    assert side > dmax and rim > R('.032'),(i,side,rim,dmax)
    f,v = divmod(i,3)
    disk = reference_rim(prior,f,v)
    vertices = base.points()[f]
    gap = min(g.norm(g.sub(q,vertices[v])).lower() for j,q in enumerate(vertices) if j!=v)
    assert gap > R('.25') and dmax < R('.125')
    return dict(site=c.deep.names[i],orientation=sign,multiplicity=1 if v==0 else 2,
                perturbation_upper=base.upper(top), abs_det_lower=base.lower(bottom),
                outer_rim_lower=base.lower(rim),d_upper=base.upper(dmax),
                collar_d_lower=base.lower(dmin),neighbor_distance_lower=base.lower(gap),
                auxiliary_side_distance_lower=base.lower(side),bubble_disk_upper=base.upper(disk),
                auxiliary_boxes=n*m,collar_boxes=16*m,rim_intervals=m)


def node_setup():
    global M, S, Z, C, I, pairs, slots, fac, az, phi, tri, sites, verts
    M,S,Z,C,I = g.M,g.J,base.Z,g.C,base.I
    pairs = interior.indices(3)
    fac = [math.factorial(a)*math.factorial(b) for a,b in pairs]
    slots = [4*a+5*b for a,b in pairs]
    az = 2*g.pi/5
    phi = 3*g.pi/10
    tri = interior.trial
    sites = ['A','U','A','D','A','U']
    verts = base.points()


def axial(z,f,i):
    # Displacement of the exact vertex and trigonometric coefficient rows.
    trace = z['trace']
    t = base.dyadic(trace[:4]).tolist()
    A = M([[0]*N,t[0],t[1]])
    U = M([t[2]]*3)*R(3).rsqrt()
    cyc = M([[0,0,1],[1,0,0],[0,1,0]])
    F = M(g.faces[f])
    parity = M([[1,0,0],[0,-1,0],[0,0,(-1)**f]])
    motion = [F*q for q in ([cyc*A,U,A] if not f else [M(3,N),A,U])]
    motion += [parity*motion[2],parity*motion[1]]
    vectors = interior.axes()
    modes = []
    active = []
    coeff = [q.tolist() for q in motion]
    for j,name in enumerate((['a','b','12','b','a'],['24','2','8','2','24'])[f]):
        if name=='8':
            continue
        frame = M(g.frames[name])
        if j>2:
            frame = parity*frame
        k = c.key(name)
        A = frame*M(vectors[k]).transpose()
        L = z['ids_'+k]
        step = 2 if k=='12' else 1
        n = len(range(0,25,step))
        for l in range(0,25,step):
            modes.append((j,l,(-1)**((name=='b')^(j>2))))
            coeff.append((A*base.dyadic(trace[L[:,l//step]])).tolist())
        for h in (0,1):
            if j!=(i-h)%5:
                continue
            side = h^(j>2)^(name=='b')
            for ids,v in zip(L,A.transpose().tolist()):
                radial = base.dyadic(trace[ids[n+75*side:n+75*(side+1)]])
                packet = base.dyadic(trace[ids[n+150+119*side:n+150+119*(side+1)]])
                active.append((h,v,radial,packet))
    angles = list(range(20) if i else range(f,20,2))
    start = 576-24*f+[0,750,2250][i]
    polar = base.dyadic(z[f'field_{f}_2'][start:start+75*len(angles)])
    bubble = base.dyadic(z[f'bubble_{f}_{i}'])
    poly = [base.dyadic(z[f'field_{f}_{j}'][:m]) for j,m in enumerate([36,30,576-24*f])]
    return (motion[i], M([t[3]]), modes, [M(q) for q in zip(*coeff)], active,
            angles,polar,bubble,poly)



# On the P9-A model disk rescale the argument z by 5/8. The real panel
# then occupies [-4/5,4/5], leaving 1/5 of the radius for differentiation.
def source(k,j,end):
    g.deg(23)
    lo,hi,s,u,records=c.load_panel(k,j)
    h=hi-lo
    rad=R(5)/8
    sign=1-2*end
    a=1-hi if end else lo
    tm=g.TM
    def model(p):
        q=p(g.P([0,rad]))
        return tm(S(q.coeffs()),g.l1(q.right_shift(g.N))+q[0].rad()*2)
    if k=='8':
        V=c.LENGTH['8']/2
        for rec in records:
            d=tm(S([a+h/2,-h*rad]))*V
            N=g.unit([tm(R(1)),tm(R(0)),model(rec[0])])
            yield d,N[:2],R(0)
        return
    names=['b','2','a'] if k=='48' else [k]
    for Q,A,(primitive,err,speed) in records:
        pos=[model(b[0]) for b in Q]
        if end==2:
            # Nonincident fractions, in native (half-edge for 12) coordinates.
            yield tm(S([(lo+hi)/2,h*rad])),pos,R(0)
            continue
        if end in (3,4):
            # Incident normalized arc, parameterized by the fraction
            # measured from this endpoint on the full side.
            a=lo if end==3 else 1-hi
            d=tm(S([a+h/2,(7-2*end)*h*rad]))/(2 if k=='12' else 1)
            yield d,[(y-w)/d for y,w in zip(pos,endpoint(k,end-3))],R(0)
            continue
        sp0=u if end else s
        d=(model(primitive(g.P([0,R(4)/3])))-primitive(-R(2*sign)/3))*sign*h*R('.75')
        d=tm(d.p+sp0.mid(),d.e+err*h*2)
        delta=sp0.rad()
        if len(records)>1:
            # Across knots the primitive based at the endpoint need not be
            # the same analytic branch. Enclose the integral of the difference.
            for _,_,(pr,e,_) in records:
                p=(primitive-pr).derivative()(g.sym(R(2)/3))
                delta+=h*(abs(p)+err+e)
        vel=[model(b[1])/h for b in Q]
        vec=g.unit(vel)
        normals=[]
        inward=[]
        for name in names:
            x,y,z=g.mv(g.frames[name],vel)
            q=model(A[name][0][0])
            a,b=(((z-y*q)/x,q) if k=='48' else (q,(z-x*q)/y))
            n=g.unit([-a,-b,tm(R(1))])
            normals.append(g.mul(-1 if name=='a' else 1,g.mv(g.tr(g.frames[name]),n)))
            inward.extend(g.mul(g.side(name),g.cross(n,g.mv(g.frames[name],vec)))[:2])
        B=g.recovery(k,normals)[0]
        yield d,[(y-w)/d for y,w in zip(pos,endpoint(k,end))]+inward+sum(B,[]),delta


def endpoint(k,end):
    if k=='48':
        return [g.A,g.U][end]
    return g.plane(k,g.vertices(k)[end])

def curve_interval(k,side):
    if side==2:
        return (R(0),R('.35')) if k=='12' else (R('.29'),R('.71'))
    if side<2:
        return R('6e-7'),R('.039')
    return R('7e-7'),R('.14')


def curve_jobs(k,side):
    a,b=curve_interval(k,side)
    inds=[]
    for name,j in c.edge_jobs():
        if name!=k:
            continue
        x,y,s,u=c.readrow(k,j)
        if side<2:
            l,r=(u,c.readrow(k,j-1)[3] if j else R(1)) if side else (s,c.readrow(k,j+1)[2] if j+2<len(c.archive['tables'][k]) else R(1))
        else:
            l,r=(1-y,1-x) if side==4 else (x,y)
            if k=='12' and side==4:
                l,r=l/2,r/2
        if not (r<a or b<l):
            assert (name,j) in c.RAW,(k,side,j,l,r)
            inds.append(j)
    assert inds and inds==list(range(min(inds),max(inds)+1))
    return inds


def chebmat(x,n):
    a,b=R(1),x
    v=[a,b]
    for j in range(2,n):
        a,b=b,2*x*b-a
        v.append(b)
    return v


def curve_fit(k,side,n,indices):
    # Interpolate by least squares on panel centers. Quality is tested with
    # the whole P9-A holomorphic remainder below, independently of the fit.
    a,b=curve_interval(k,side)
    odd=k=='12' and side==2
    if side!=2:
        a,b=a.log(),b.log()
    if odd:
        a=-b
    x0,h=(a+b)/2,(b-a)/2
    A,Y=[],[]
    for j in indices:
        d,row,_=next(source(k,j,side))
        x=d.p[0] if side==2 else d.p[0].log()
        A.append(chebmat((x-x0)/h,n))
        Y.append([v.p[0].mid() for v in row])
        if odd:
            A.append(chebmat(-x/h,n))
            Y.append([Y[-1][0],-Y[-1][1],Y[-1][2]])
    T=M(A)
    sol=(T.transpose()*T).solve(T.transpose()*M(Y)).mid()
    P=g.P
    r=[P([1]),P([0,1])]
    for j in range(2,n):
        r.append(2*r[1]*r[-1]-r[-2])
    pol=M([[v[i] for v in r] for i in range(n)])*sol
    return x0,h,[P(row) for row in pol.transpose().tolist()],sol


def substitute_poly(p,z):
    # Translate at the exact midpoint. Applying the polynomial directly
    # to an interval argument would lose Chebyshev cancellation.
    x=z.p[0].mid()
    q=p(g.P([x,1]))
    u=z.p-x
    tail=g.delta(u)+z.e
    e=R(0)
    for j in reversed(range(1,q.degree()+1)):
        e=e*tail+abs(q[j])*j
    v=g.P([0])
    w=g.P(u.coeffs())
    rem=R(0)
    for a in reversed(q.coeffs()):
        v=v*w+a
        rem=rem*tail+g.l1(v.right_shift(g.N))
        v=v.truncate(g.N)
    return g.TM(S(v.coeffs()),rem+e*z.e)


def curve_check(k,side,j,fit):
    x0,h,pol,coeff=fit
    result=[]
    for d,row,delta in source(k,j,side):
        z=((d if side==2 else d.log())-x0)/h
        assert abs(z.p[0])<R('1.2')
        # Use Taylor coefficients in z to recover log derivatives, or
        # ordinary parameter derivatives in the nonincident case.
        r=g.sym(R('.8'))
        def deriv(t):
            p=g.P(t.p.coeffs())
            out=[]
            for m in range(4):
                out.append((p(r)+g.sym(t.e*factorial(m)*5**m))/factorial(m))
                p=p.derivative()
            return S(out)
        err=[deriv(t-substitute_poly(p,z)) for t,p in zip(row,pol)]
        v=deriv(z*h)
        v[0]=R(0)
        assert abs(v[1])>0
        rev=v.reversion()
        # An independent shift allowance is needed on a multi-branch panel
        # only. The real derivatives are compared at identical arc lengths.
        if side<2:
            diff=delta/d.real().abs_lower()
            assert diff< R('1e-16')
        else:
            diff=R(0)
        for p,t in zip(pol,err):
            e=t(rev)
            result.append([abs(e[m])*factorial(m)+diff*100 for m in range(4)])
    return [max(x.abs_upper() for x in col) for col in zip(*result)]


def curve_run(job):
    k,side=job
    inds=curve_jobs(k,side)
    n=23 if side==2 else 40
    fit=curve_fit(k,side,n,inds)
    checks=[curve_check(k,side,j,fit) for j in inds]
    E=[max(col) for col in zip(*checks)]
    interior.log('arc',job,len(inds),'panels')
    return g.compress([fit[0],fit[1],[p.coeffs() for p in fit[2]],fit[3].tolist(),E])


@lru_cache(None)
def dct(n):
    nodes=[(g.pi*(2*j+1)/(2*n)).cos() for j in range(n)]
    raw=M([[(R(j*(2*i+1))/(2*n)).cos_pi() for i in range(n)] for j in range(n)])
    return nodes,M([g.mul(R(1+(j>0))/n,row) for j,row in enumerate(raw.tolist())])


@lru_cache(None)
def chebder(n):
    return M([[j*(1+(i>0)) if i<j and (j-i)%2 else 0 for j in range(n)] for i in range(n)])


def ring_envelope(site):
    f,i=divmod(site,3)
    m=g.corners[f][i]
    b=interior.bulk_math
    B=R('.04')
    deg=36
    A,err=b.rectbulk(f,m.u,m.v,B,deg)
    for j,sg in [(0,1),(1,1),(1,-1),(2,1),(2,-1)]:
        if j==i and sg==1:
            continue
        Q,e=b.corner(g.corners[f][j],m.u,m.v,sg,f,B,deg)
        A=b.sumjet(A,Q)
        err+=e
    assert err<R('2e-23') and b.mass(A)(1)<R('.000002')
    nr,na=66,141
    ur,Dr=dct(nr)
    ua,Da=dct(na)
    s=g.spec[f]
    ca,sa=R(s['rot_c'][i]),R(s['rot_s'][i])
    ca,sa=g.unit([ca,sa])
    if i==0 and f:
        ca=-R(1)
    width=R('1.04')
    ang=[]
    for w in ua:
        y,x=(w*width).sin_cos()
        X,Y=ca*x+sa*y,ca*y-sa*x
        if i:
            p,q=R(1),w*width/R(s['th_half'][i])
        else:
            h=R(s['c0_param'])
            p=Y/h if f else R(1)
            q=2*p*p-1 if f else 2*(X-h)/(1-h)-1
        ang.append((X,Y,p,q))
    def powers(x,n):
        u=[R(1)]
        for j in range(n-1):
            u.append(x*u[-1])
        return u
    G=M([[g.dot(row,[a[d-j]*b0[j] for j in range(d+1)]) for d,row in enumerate(A)]
         for x,y,_,_ in ang for a,b0 in [(powers(x,deg+1),powers(y,deg+1))]])
    bounds=[]
    for zone in range(1,8):
        left=g.knots[zone-1]
        right=g.knots[zone] if zone<7 else R('.038').log()
        scale=(right-left)/2
        nodes=[left+scale*(1+x) for x in ur]
        ramp=[b.ramp(x,zone//2) if zone%2 else R(1) for x in nodes]
        W=M(nr,na)
        if zone==7:
            W+=M([g.mul(t/x.exp(),powers(x.exp()/B,deg+1)) for x,t in zip(nodes,ramp)])*G.transpose()
        for k in range(3):
            if not 2*k+1<=zone<=2*k+3:
                continue
            a,d=g.knots[2*k],g.knots[2*k+3]
            z=(d+a)/2
            mat=g.rect[f][1+i*3+k].C
            assert mat.nrows()<=16 and mat.ncols()<=26 and max(map(abs,mat.entries()))<R('.000001')
            U=M([g.mul((8*(x-z)+R('2.75')*z-x).exp()*(1-t if zone==2*k+3 else t),
                       powers(2*(x-z)/(d-a),mat.nrows())) for x,t in zip(nodes,ramp)])
            V=M([g.mul(p,powers(q,mat.ncols())) for _,_,p,q in ang])
            W+=U*mat*V.transpose()
        Z0=Dr*W*Da.transpose()
        vals=[]
        for h in range(4):
            Y=Z0
            for l in range(4-h):
                vals.append(sum(map(abs,Y.entries())).abs_upper())
                Y=Y*chebder(na).transpose()*(1/width)
            Z0=chebder(nr)*Z0*(1/scale)
        bounds.append(vals)
    interior.log('physical rings',site,'through order three')
    return g.compress(bounds)


def unpack_curves(fit):
    global curves
    curves={}
    for key,blob in fit.items():
        mid,h,pol,co,err=g.decompress(blob)
        curves[key]=mid,h,[g.P(row) for row in pol],co,err
        if key[1]<2:
            assert all(x<R(t) for x,t in zip(err,['1.4e-17','1.3e-15','7.5e-14','2.8e-12']))
        if key[1]==2:
            limit=R(6)
        else:
            limit=R(2)
        assert all(sum(abs(v)*limit**j for j,v in enumerate(row))<R('1e25') for row in pol)
        if key[1]<2:
            assert all(sum(abs(v)*limit**j for j,v in enumerate(row))<R('1e14') for row in pol)
            assert all(sum(abs(v)*R('1.4')**j for j,v in enumerate(row))<R(5) for row in pol)
            z=M(co)
            for j in range(5):
                assert max(sum(map(abs,row)) for row in z.transpose().tolist())<R(3 if j==0 else 1)
                z=(chebder(z.nrows())*z)*(1/h)
            assert c.LENGTH['a' if key[0]=='48' else key[0]].rad()<R('1e-19')


def arc(k,end,x):
    mid,h,pol,_,_=curves[k,end]
    z=(x-mid)/h
    return [q(z) for q in pol]


@lru_cache(None)
def frame(site):
    f,i=divmod(site,3)
    m=g.corners[f][i]
    a,end,flip=c.ARMS[site][0]
    p=[[x,y*(-1)**flip] for x,y in c.TIP[a,end]]
    W=interior.pentagon()
    name=['a','b','12','b','a'] if not f else ['24','2','8','2','24']
    T=[]; D=[]
    for h in range(2):
        j=(i-h)%5
        T.append(g.sub(W[(i+1-2*h)%5],W[i]))
        k=c.key(name[j])
        e=h^(j>2)^(name[j]=='b')
        x,y=(g.sub(verts[f][(i+1-2*h)%5],verts[f][i]) if k=='8' else
             g.mv(g.frames[name[j]],tri.homogeneous(g,k,e)[0])[:2])
        D.append([x,y*(-1 if j>2 and k!='8' else 1)])
    J=g.mm(g.inv(D),T)
    L=g.mm(p,J)
    inv=g.inv(L)
    return p,L,inv,J,name


def arm_values(site,u):
    r=u.exp()
    out=[]
    for h,(a,end,flip) in enumerate(c.ARMS[site]):
        k=c.key(a)
        q=r/(r+c.LENGTH[a].mid())
        p=(1-q)*r
        rows=arc(k,end,p.log())
        t0,n0=c.TIP[a,end]
        if k=='8':
            tg=t0
            ng=rows
            B=[]
        else:
            j=['b','2','a'].index(a) if k=='48' else 0
            n=3 if k=='48' else 1
            tg=g.mv(g.frames[a],rows[:3])[:2]
            ng=rows[3+2*j:5+2*j]
            B=rows[3+2*n:]
        def turn(x):
            return [x[0],(-1)**flip*x[1]]
        out.append((turn(g.sub(g.mul(1-q,tg),t0)),turn(g.sub(g.mul((1-q)**2,ng),n0)),B))
    return out


def cap_at(site,arm,ang):
    s,h=ang.sin_cos()
    V=g.mv(g.tr(frame(site)[0]),[h,s])
    for j,(D,G,_) in enumerate(arm):
        t=ang/c.AL if not j else 1-ang/c.AL
        V=g.add(V,g.mul((1-t)**2,g.add(g.mul(1+2*t,D),g.mul(t*c.AL,G))))
    return V


@lru_cache(None)
def ref_const(site):
    f,i=divmod(site,3)
    V=verts[f]; W=interior.pentagon()
    vals=[]
    for j,name in enumerate(frame(site)[-1]):
        a,b=g.sub(W[i],W[j])
        l=(j+1)%5
        x,y=g.sub(W[l],W[j])
        p=(x*b-y*a)/az.sin() if j!=i and l!=i else R(0)
        vals.append((a,b,p,-y/az.sin(),x/az.sin(),name))
    return vals


def reference_value(site,r,X,Y):
    f,i=divmod(site,3)
    V=verts[f]
    edges=ref_const(site)
    d=[a+r*(p*X+q*Y) for _,_,a,p,q,_ in edges]
    b=[d[(j+1)%5]*d[(j+2)%5]*d[(j+3)%5] for j in range(5)]
    B=sum(b)
    lengths=[((a+r*X)**2+(b0+r*Y)**2).sqrt() for a,b0,*_ in edges]
    out=[sum(w*(v[l]-V[i][l]) for w,v in zip(b,V)) for l in (0,1)]
    for j,(*_,name) in enumerate(edges):
        if name=='8':
            continue
        k=c.key(name)
        l=(j+1)%5
        den=lengths[j]+lengths[l]
        t=lengths[j]/den
        inv=(name=='b')^(j>2)
        if i in (j,l):
            h=int(l==i)
            a=lengths[i]/den
            side=1 if k=='12' else h^inv
            p=arc(k,3+side,a.log())
            v=g.mv(g.frames[name],p)[:2]
            if j>2:
                v[1]=-v[1]
            F=g.sub(v,g.sub(V[j if h else l],V[i]))
            factor=b[j]*d[j-1]/(1-a)
        else:
            w=1-2*t if k=='12' else 1-t if inv else t
            p=arc(k,2,w)
            v=list(g.proj(name,p)[:2])
            if j>2:
                v[1]=-v[1]
            F=g.sub(v,g.add(g.mul(1-t,V[j]),g.mul(t,V[l])))
            factor=b[j]*d[j-1]/(t*(1-t))
        out=g.add(out,g.mul(factor,F))
    return g.mul(1/(B*r),out)



def inverse_value(site,r,F):
    X,Y=g.mv(g.tr(frame(site)[3]),F)
    h=R('1e-22')
    for _ in range(7):
        A=reference_value(site,r,X,Y)
        x,y=g.sub(F,A)
        if abs(x)+abs(y)<R('1e-36'):
            return X,Y
        a,b=g.sub(reference_value(site,r,X+h,Y),A)
        c0,d=g.sub(reference_value(site,r,X,Y+h),A)
        s=h/(a*d-b*c0)
        X,Y=(X+(d*x-c0*y)*s).mid(),(Y+(a*y-b*x)*s).mid()
    raise ArithmeticError(('inverse proposal',site,r,F,X,Y))


def graph_value(m,r,F):
    x,y=m.xu*F[0]+m.xv*F[1],m.yu*F[0]+m.yv*F[1]
    w=R(0)
    for j in range(7):
        a,b=r*(x-m.ax*w),r*(y-m.ay*w)
        val,p,q=g.pilot.Polar.__call__(m.W,a,b)
        e=(val/r-w)/(1+m.ax*p+m.ay*q)
        if abs(e)<R('1e-36'):
            return w
        w=(w+e).mid()
    raise ArithmeticError('graph proposal')


def sections():
    return [R(-14),R(-7),R('.01').log(),R('.04').log()]


def rs(site,u):
    return (u.exp(),arm_values(site,u))


def fit_grid(site,k,nr,na):
    a,b=sections()[k:k+2]
    xi,Dr=dct(nr)
    tau,Da=dct(na)
    angles=[c.AL*(t+1)/2 for t in tau]
    m=g.corners[site//3][site%3]
    blocks=[[] for _ in range(5)]
    for x in xi:
        u=(a+b+(b-a)*x)/2
        r,arm=rs(site,u)
        row=[]
        for t in angles:
            F=cap_at(site,arm,t)
            X=inverse_value(site,r,F)
            W=graph_value(m,r,F)
            row.append([*X,W,*F])
        for h,v in zip(blocks,zip(*row)):
            h.append(list(v))
    return [(Dr*M(q)*Da.transpose()).mid() for q in blocks]


def strip_noise(Q,eps):
    return M([[x if abs(x)>eps else R(0) for x in row] for row in Q.tolist()])


def estimate_grid(arg):
    site,k=arg
    nr,na=[(47,48),(47,57),(48,64)][k]
    model=fit_grid(site,k,nr,na)
    return g.compress([q.tolist() for q in model])


def deriv(Q,k,a,b,restore=False):
    h=(sections()[k+1]-sections()[k])/2
    for j in range(a):
        Q=(chebder(Q.nrows())*Q)*(1/h)+(Q if restore else M(Q.nrows(),Q.ncols()))
    for j in range(b):
        Q=Q*chebder(Q.ncols()).transpose()*(2/c.AL)
    return Q


def model_residual(site,k,Q,graph=False):
    # Separate holomorphic variables. Validate the error of a derivative
    # of total order three by the weighted tensor Chebyshev tail.
    er,ea=ell(k)
    nx,ny=[math.ceil((98 if graph else 171)/float(x)) for x in (er,ea)]
    x0,A=dct(nx)
    y0,B=dct(ny)
    a,b=sections()[k:k+2]
    us=[(a+b+(b-a)*x)/2 for x in x0]
    rx=M([chebmat(v,Q[0].nrows()) for v in x0])
    ry=M([chebmat(v,Q[0].ncols()) for v in y0]).transpose()
    m=g.corners[site//3][site%3]
    if graph:
        assert sum(v*R('.08')**(a-1)*R('1.75')*20**p*3**q*(k*R('.60')).exp()
                   for a,p,q,v,k in m.W.major)<1
        W,U,V=[(rx*H*ry).tolist() for H in Q[2:]]
        E=[]
        for j,u in enumerate(us):
            r=u.exp()
            row=[]
            for x,y,w in zip(U[j],V[j],W[j]):
                z=r*(m.xu*x+m.xv*y-m.ax*w)
                t=r*(m.yu*x+m.yv*y-m.ay*w)
                row.append(g.pilot.Polar.__call__(m.W,z,t,False)/r-w)
            E.append(row)
        residual=[M(E)]
    else:
        X,Y,U,V=[(rx*H*ry).tolist() for H in [*Q[:2],*Q[3:]]]
        E,F=[],[]
        for j,u in enumerate(us):
            r=u.exp()
            out=[reference_value(site,r,x,y) for x,y in zip(X[j],Y[j])]
            E.append(g.sub([x for x,y in out],U[j]))
            F.append(g.sub([y for x,y in out],V[j]))
        residual=[M(E),M(F)]
    bound=R(0)
    for e in residual:
        D=A*e*B.transpose()
        assert sum(map(abs,D.entries()))<R('1e-20')
        # Both indices >= 1 are treated by the worse pure third derivative.
        # Actual Chebyshev endpoint derivatives, with a factor for short scales.
        h=2/(b-a)
        wt=lambda n,s: [1+j*j*s+j**4*s**2+j**6*s**3 for j in range(n)]
        wx,wy=wt(nx,h),wt(ny,2/c.AL)
        E=sum(abs(v)*(wx[i]+wy[j]) for i,row in enumerate(D.tolist()) for j,v in enumerate(row))
        bound=max(bound,E.abs_upper())
    return bound


def ell(k):
    return R(['.46','.64','.60'][k]),R('.48')


def boxgrid(n,m,eta):
    p=[]
    for i in range(n):
        a=g.pi*R(2*i+1,1)/(2*n)
        p.append([C(eta,a).__mul__(j).cosh() for j in range(m)])
    return g.flint.acb_mat(p)


def aggrid(n,m,w):
    a=boxgrid(n,m,w)
    if not w.is_zero():
        a=g.flint.acb_mat(a.tolist()+a.conjugate().tolist())
    return a


def parameters(site,k,Q,er,ea,n=32):
    nr,na=Q[0].nrows(),Q[0].ncols()
    cr=boxgrid(n,nr,er)
    ca=aggrid(2*n,na,ea) if not er.is_zero() else boxgrid(2*n,na,ea)
    a,b=sections()[k:k+2]
    t=[(r[1]+1)*c.AL/2 for r in ca.tolist()]
    u=[a+(r[1]+1)*(b-a)/2 for r in cr.tolist()]
    U=Q[3:]+Q[2:3]
    values=Q+[deriv(p,k,h,1-h,True) for h in [1,0] for p in U]
    T=[(cr*A*ca.transpose()).tolist() for A in values]
    for i,v in enumerate(u):
        for j,w in enumerate(t):
            yield v,w,[Y[i][j] for Y in T]


def orient(site,X,Y):
    s,t=(az*(site%3)).sin_cos()
    return -t*X-s*Y,s*X-t*Y


def chart_ranges(site,k,Q,er,ea,n=32):
    m=g.corners[site//3][site%3]
    f,i=divmod(site,3)
    peak=[R(0)]*28
    minima=[R(100)]*18
    edges=ref_const(site)
    def mind(j,v):
        minima[j]=min(minima[j],v.lower())
    for u,w,(x,y,z,a,b,c0,d,e,h,j,l) in parameters(site,k,Q,er,ea,n):
        def top(idx,v):
            peak[idx]=max(peak[idx],v.abs_upper())
        r=u.exp()
        J=(c0*j-d*h)*(1-2*f)
        mind(0,J.real)
        assert max(abs(c0)+abs(h),abs(d)+abs(j))<8*abs(J)
        assert J.real>R('.4') and abs(c0)+abs(d)+abs(h)+abs(j)<8
        E=1/J*(1-2*f)
        p=m.gu+m.ic*(e*j-l*d)*E
        q=m.gv+m.ic*(c0*l-h*e)*E
        mind(1,(1+p*p+q*q).real)
        ax,ay=orient(site,x,y)
        D=m.xu*a+m.xv*b
        G=m.yu*a+m.yv*b
        xx,yy=D-m.ax*z,G-m.ay*z
        T=x*x+y*y
        mind(2,T.real)
        mind(3,(a*a+b*b).real)
        mind(4,(xx*xx+yy*yy).real)
        mind(5,ax.real)
        mind(6,xx.real)
        # Packet tangent transformation (fixed orthonormal coordinates)
        X,Y=g.mv(g.tr(g.inv(frame(site)[1])),[x,y])
        ss,cc=(c.AL/2).sin_cos()
        mind(7,(X*cc+Y*ss).real)
        mind(8,(X*X+Y*Y).real)
        top(0,r); top(1,T);top(2,x);top(3,y);top(4,z);top(5,p);top(6,q)
        top(7,r*x);top(8,r*y);top(9,1/J)
        for i0,(xx0,yy0) in enumerate(((ax,ay),(xx,yy),(X*cc+Y*ss,Y*cc-X*ss))):
            for sign in (1,-1):
                z0=xx0+I*sign*yy0
                mind(9+i0,z0.real)
                top(10+i0,abs(z0))
            if not (xx0+I*yy0).contains(0) and not (xx0-I*yy0).contains(0):
                P=(xx0+I*yy0).log()
                Q0=(xx0-I*yy0).log()
                top(25+i0,((P-Q0)/2).imag)
                top(13+2*i0,((P-Q0)/2).real)
                top(14+2*i0,(u+(P+Q0)/2).imag)
        top(19,w.imag)
        top(20,u.imag)
        top(21,abs(r)*abs(T).sqrt())
        for v in g.mv(g.tr(g.inv(basis_axes(site%3))),[x,y]):
            z0=r*v/R(HALF)-1
            top(22,(abs(z0-1)+abs(z0+1))/2)
        top(23,abs(r)*(abs(x)+abs(y)))
        top(24,abs(a)+abs(b))
        for j0,(a0,b0,*_) in enumerate(edges):
            if i!=j0:
                mind(12,((a0+r*x)**2+(b0+r*y)**2).real)
    return minima[:13],peak


def bubble_edge(Q):
    a,b=sections()[1:3]
    h=(b-a)/2
    X,Y=Q[:2]
    def evaluate(a,theta):
        A=M([chebmat(x,X.ncols()) for x in theta]).transpose()
        return [(q*A).transpose().tolist() for q in a]
    # One scalar polynomial solve along every angular Gauss node.
    n=64
    y,B=dct(n)
    D=[deriv(p,1,1,0) for p in [X,Y]]
    roots=[]
    for x1,x2,x3,x4 in zip(*evaluate([X,Y,*D],y)):
        u=R(-5)
        for _ in range(7):
            v=chebmat((u-a)/h-1,X.nrows())
            t,w,p,q=[g.dot(v,row) for row in (x1,x2,x3,x4)]
            s=t*t+w*w
            u=(u-(u+s.log()/2-R('.015').log())/(1+(t*p+w*q)/s)).mid()
        roots.append([u])
    coeff=(B*M(roots)).mid().entries()
    # The independent residual check follows in verify_bubble.
    assert abs(coeff[0]+5)+sum(map(abs,coeff[1:]))<1
    return coeff


# Tensor coefficients of the smooth numerator on a parallelogram based
# at the incident corner. Unit coordinates are the two side fractions.
HALF='.070'
def basis_axes(i):
    p=interior.pentagon()
    return [g.sub(p[(i+d)%5],p[i]) for d in [1,-1]]


def smooth_coeff(site,coef):
    f,i=divmod(site,3)
    tip,_,modes,basis,*_,poly=coef
    n=55
    x,D=dct(n)
    h=R(HALF)
    p=interior.pentagon()[i]
    a,b=basis_axes(i)
    # Recurrence in tensor Chebyshev coordinates. Work degree by degree.
    x0,y0=[v+h*(l+m) for v,l,m in zip(p,a,b)]
    rows=interior.indices
    A=[M([[1]]),M(1,0)]
    last=[M(0,0),M(0,0)]
    offset=[0,0]
    for j in range(47):
        A1=[]
        for l in (0,1):
            if j:
                aa,bb=[v.tolist() for v in (A[l],A[1-l])]
                cc=last[l].tolist()
                def times(Q,k,r,s):
                    q0=[R(0)]*len(Q[0])
                    def row(r,s):
                        if min(r,s)<0 or r+s>=j:
                            return q0
                        return Q[(r+s)*(r+s+1)//2+s]
                    v=row(r,s)
                    P=g.mul((x0,y0)[k],v)
                    for dv,w in [(0,a[k]),(1,b[k])]:
                        u=row(r-1+dv,s-dv)
                        z=row(r+1-dv,s+dv)
                        P=g.add(P,g.mul(h*w/2,g.add(g.mul(2 if (r,s)[dv]==1 else 1,u),z)))
                    return P
                B=[]
                for m,(r,s) in enumerate(rows(j)):
                    v=aa[m] if m<len(aa) else [R(0)]*len(aa[0])
                    e=cc[m] if m<len(cc) else [R(0)]*last[l].ncols()
                    B.append(times(aa,0,r,s)+times(bb,1,r,s)+v+e)
                U=M(B)*base.dyadic(data[f'poly_{j}_{l}'])
            else:
                U=A[l]
            A1.append(U)
            offset[l]+=U.ncols()
        if j==0:
            record=[[[v] for v in r.tolist()] for r in A]
        else:
            for l,u in enumerate(A1):
                for m,row in enumerate(u.tolist()):
                    if m==len(record[l]):
                        record[l].append([[R(0)]*(offset[l]-len(row))])
                    record[l][m].append(row)
        if j:
            last,A=A,A1
    X=[h*(1+v) for v in x]
    PP=[[p0+l*u+m*v for u in X for v in X] for p0,l,m in zip(p,a,b)]
    xy=list(zip(*PP))
    raw=[interior.reference(*q) for q in xy]
    denom=[sum(d[(j+1)%5]*d[(j+2)%5]*d[(j+3)%5] for j in range(5)) for _,d,_,_ in raw]
    patterns=[]
    for j in range(5):
        patterns.append([d[2][j]*v for d,v in zip(raw,denom)])
    for j,k,sg in modes:
        # The complex exponential factors exactly into two 1D tables.
        def point(u,v):
            p0,q0=interior.reference(*[w+l*u+m*v for w,l,m in zip(p,a,b)])[0][j]
            return (C(-q0,sg*(p0-R('.5')))*g.pi*k).exp()
        x1=[point(q,0) for q in X]
        x2=[point(0,q)/point(0,0) for q in X]
        vals=[(v*w).imag if k%2 else (v*w).real for v in x1 for w in x2]
        patterns.append([u*d[3][j]*v for u,d,v in zip(vals,raw,denom)])
    factor=[q*math.prod(d[1]) for q,d in zip(denom,raw)]
    def coeffs(vals):
        return (D*M(n,n,vals)*D.transpose()).entries()
    # The divided polynomial has total degree 46. Multiplying by the five
    # distances and denominator leaves degree at most 54 in either variable.
    out=[]
    terms=M([coeffs(row) for row in patterns]).transpose()
    denom0=coeffs(denom)
    for l in range(3):
        m=46 if l==2 else 10
        T=M([sum(v,[])[:poly[l].nrows()] for v in record[[0,1,f][l]][:len(rows(m))]])
        V=T*poly[l]
        assert max(abs(v) for v in V.entries())<10000
        # Convolve the short common polynomial in Chebyshev coefficients.
        conf=coeffs(factor)
        assert all(abs(v)<R('1e-50') for r in range(n) for s in range(n) if r+s>8
                   for v in [conf[r*n+s]])
        mixing=M(n*n,len(rows(m)))
        for j0,(r,s) in enumerate(rows(m)):
            for x0,y0 in rows(8):
                z=conf[x0*n+y0]/4
                for A0 in (r+x0,abs(r-x0)):
                    for B0 in (s+y0,abs(s-y0)):
                        mixing[A0*n+B0,j0]+=z
        T0=terms*basis[l]-M(n*n,1,denom0)*M([tip.tolist()[l]])
        Y=T0+mixing*V
        assert max(v.rad() for v in Y.entries())<R('1e-27')
        out.append(Y)
    return out,denom0


@lru_cache(None)
def radial_table(band):
    # Use integer centers -13,-11,...,-3 for log t and half width
    # one. The last interval extends through -2.
    center=R(band)
    u,T=dct(88)
    v=[x+center for x in u]
    def row(x):
        y=x+R(2).log()
        w=x-R('.015').log()
        a=g.nu
        pw=[(a,0),(a,1),(2,0),(2*a-1,0),(2*a-1,1),(2*a-1,2),
            (a+1,0),(3*a-2,0),(2*a,0),(2*a,1),(7,0),(14,0),(25,0),(40,0)]
        raw=[(p*y-R('1.5')*x).exp()*y**k for p,k in pw]
        for l in range(62):
            m=-R('.164')*l
            raw.append((R('1.5')*(m-x)-((y-m)/R('.24272'))**2/2).exp())
        b=[]
        for l in range(51):
            m=-R('.2')-R('.195')*l
            b.append((R('1.5')*(m-x)-((w-m)/R('.26'))**2/2).exp())
        return g.mul((1-y.exp())**5,raw)+g.mul((1-w.exp())**4,b)
    D=T*M([row(x) for x in v])
    return M([z[:76] for z in D.tolist()])*base.dyadic(data['radial']),M([z[76:] for z in D.tolist()])


def floats(Q,err='1e-30'):
    np=interior.np
    rows=Q.tolist()
    assert max(v.rad() for row in rows for v in row)<R(err)
    return np.array(rows,dtype='d')


def radial_bank(coef,band,bubble):
    # Contract raw Gaussian cancellations at 224 bits before evaluation.
    np=interior.np
    _,_,_,_,active,angles,pol,bub,_=coef
    A,B=radial_table(band)
    nab=len([j for j in angles if j<14])
    if bubble:
        assert band<=-5
        A0=M([a+b for a,b in zip(A.tolist(),B.tolist())])
    banks=[]
    p,b=pol.tolist(),bub.tolist()
    for h in range(len(angles)):
        U=A0*M(p[h::len(angles)]+b[h::nab]) if bubble and h<nab else A*M(p[h::len(angles)])
        banks.append(floats(U))
    for h,v,r,w in active:
        banks.append(floats(A*r))
    return np.array(banks).transpose(1,0,2).copy()

def spectral_setup():
    global freq, synth, projection, lengths, channels
    lengths = [c.LENGTH[k] for k in ('12','24','a','b')]
    channels = [-R(1),R(1),-R(1)/3]
    a,b = R(2).rsqrt(),R(6).rsqrt()
    edge,foot = M([[a,b]]),M([[0,-2*b]])
    links = {'A':M([[0,0,a,b],[0,0,-a,b],[a,-a,0,0],[b,b,0,R(2)/3]]),
             'U':-edge.transpose()*foot-foot.transpose()*edge,'D':M([[-1]])}
    projection = {}
    for site,link in links.items():
        eye = base.eye(link.nrows())
        for j,x in enumerate(channels):
            P = eye
            for l,y in enumerate(channels):
                if j!=l:
                    P = P*(link-eye*y)*(1/(x-y))
            projection[site,j] = P.tolist()
    base.analytic()
    # Order-1216 global band quadrature. Retain the whole frame.
    freq = [base.sample(j) for j in range(base.N)]
    B,_,_ = base.synthesis(freq)
    T = base.scale(B,178)*base.dyadic(data['frame'])
    synth = M([g.mul(h[4]/g.pi.sqrt(),row) for h,row in zip(freq,T.tolist())])
    assert max(sum(abs(x) for x in row) for row in base.dyadic(data['frame']).transpose().tolist()) < 16
    assert sum(abs(x) for x in synth.entries())<32
    Q = 490*(197*base.TAU).exp()*10**6
    bound = Q*10**6*16*10**5*R(20)**3*R(16).exp()*10
    rem = 4*14*bound*(-2*base.N*base.TAU).exp()/(1-(-base.TAU).exp())
    assert rem < R('1e-75')
    assert base.N*16*R('2e-53')*10**6*20**3*10 < R('1e-37')



def freq_basis(ks,width,m):
    grid=[R(width)/2*(1+v) for v in dct(m)[0]]
    weights=[(-1)**j*(g.pi*(2*j+1)/(2*m)).sin() for j in range(m)]
    rows=[]
    for k in ks:
        A=[w/(k-t) for t,w in zip(grid,weights)]
        A=g.mul(1/sum(A),A)
        assert sum(map(abs,A))<8
        rows.append(A)
    return grid,M(rows).transpose()


def setup_frequency():
    global band,packet,kb,kp
    CM=g.flint.acb_mat
    spectral_setup()
    kb,L=freq_basis([v[1] for v in freq],14,132)
    band={}
    for t in range(3):
        for j in range(3):
            Q=[]
            for item,row in zip(freq,synth.tolist()):
                x,k,w,z,gm,_,_,h,sn,*_=item
                phase=(-I*k*(8+lengths[t].log())).exp()
                a=phase*sn/(z*h*((z*c.AL).cos()-channels[j]))
                e=(I*z*c.AL).exp()
                v=a/(1-e*e)
                Q.append([a,v,-e*v])
            # Frame synthesis includes the positive Gauss weight.
            yr=[]
            for U in g.tr(Q):
                J=M([[a*b.real for a,b in zip(row,U)] for row in L.tolist()]+
                    [[a*b.imag for a,b in zip(row,U)] for row in L.tolist()])
                yy=floats(J*synth,'1e-19')
                yr.append(yy[:len(kb)]+1j*yy[len(kb):])
            band[t,j]=yr
    grid=[R(0),R('.25')]+[R('.75')+j for j in range(61)]
    points=[(k,w) for a,b in zip(grid,grid[1:]) for k,w in base.gl(a,b,52)]
    kp,L=freq_basis([k for k,w in points],R('60.75'),398)
    rows=[]
    for k,w in points:
        z=C(R('1.5'),k)
        e=(I*z*c.AL).exp()
        v=R('.23')*(2/g.pi).sqrt()*w*(-(k*R('.23'))**2/2+I*k*R('-4.8')).exp()/(1-e*e)
        ratio=(I*k*R('.155')).exp()
        y=[v]
        for j in range(118):
            y.append(y[-1]*ratio)
        rows.append(y+g.mul(-e,y))
    U=CM(rows)
    packet=floats(L*U.real)+1j*floats(L*U.imag)


def zone_setup():
    global np
    np=interior.np
    setup_frequency()
    assert max(abs(q).max() for x in band.values() for q in x)<10 and abs(packet).max()<1

def packed_series(z):
    return [z[k]*v for k,v in zip(slots,fac)]


def multiplier(z):
    return M([[z[4*(a-i)+5*(b-j)]*s/t if i<=a and j<=b else R(0)
               for (i,j),t in zip(pairs,fac)] for (a,b),s in zip(pairs,fac)])


def radius_angle(x,y):
    assert x[0] > 0
    return (x*x+y*y).sqrt(),(y/x).atan()


def cutoff(u,deep):
    l,h = (R('.01').log(),R('.03').log()) if deep else (R(-14),R('-3.6'))
    if u>h:
        return R(0)
    if u<l:
        return R(1)
    assert l<u<h
    s = S([(h-u)/(h-l),-1/(h-l)])
    return s**4*(35+s*(-84+s*(70-20*s)))



def composition(X,Y):
    # Ordinary inputs and outputs, represented by triangular Taylor jets.
    x,y=X-X[0],Y-Y[0]
    x[0]=y[0]=R(0)
    xx=x*x
    yy=y*y
    terms=[S([1]),x,y,xx,x*y,yy,xx*x,xx*y,x*yy,y*yy]
    return M([[v[k]*f/z for v,z in zip(terms,fac)] for f,k in zip(fac,slots)])


def assemble(vals):
    x=S([0])
    for q,w,y in zip(slots,fac,vals):
        x[q]=y/w
    return x


def correction(p,q):
    # p and q are Taylor jets of h_x and h_y with order three set to zero.
    w=(1+p*p+q*q).rsqrt()
    H=R(0)
    for j,v in enumerate([p,q]):
        for i,u in enumerate([p,q]):
            z=assemble([v[k+4+i]*(1+ab[i]) if sum(ab)<2 else R(0) for ab,k in zip(pairs,slots)])
            H+=(int(i==j)*w-u*v*w**3)*z
    return M([[0,0],[2*H[8],H[9]],[H[9],2*H[10]]])


def active_data(site,coef):
    f,i=divmod(site,3)
    corner=tri.exact_corner(g,data,jets,slopes,f,i)
    mat=corner['L'].tolist()
    m=corner['corner']
    speeds=[g.norm(a+[g.dot(a,[m.gu,m.gv])]) for a in mat]
    trans=corner['T'].inv()*M([[speeds[0],0],[speeds[1]*c.AL.cos(),speeds[1]*c.AL.sin()]])
    tx=trans.transpose().tolist()
    A=corner['affine'].tolist()
    B=np.array(A,dtype=float).reshape(2,3,N)
    axes=g.tr(g.inv(basis_axes(i)))
    return speeds,tx,axes,B


def jet_node(site,u,w,ww,parts,extra,active):
    f,i=divmod(site,3)
    speeds,trans,axes,_=extra
    r=u.exp()
    X,Y,H,A,B=map(assemble,parts)
    D=composition(A,B).inv()
    jac=(A[4]*B[5]-A[5]*B[4])*(1-2*f)
    rho=g.norm([A[0],B[0]])
    assert jac>R('.5') and rho>R('.8')
    scale=(ww*(1+int(i>0))*jac).sqrt()
    wz=[scale*rho**(a+b-R('2.5'))*R(comb(a+b,b)).sqrt() for a,b in pairs]
    wf=[scale/rho.sqrt(),scale*rho.sqrt(),scale*rho.sqrt()]
    m=g.corners[f][i]
    h=m.ic*H+m.gu*A+m.gv*B
    ht=(D*M([packed_series(h)]).transpose()).entries()
    T=dict(zip(pairs,ht))
    p,q=[assemble([T.get((a+1-i0,b+i0),R(0)) for a,b in pairs]) for i0 in (0,1)]
    strong=interior.strong_matrix(T)
    W=(1+p*p+q*q).sqrt()
    corr=correction(p,q)
    # Direct numerator jets. Differentiate the shared denominator once.
    x,y=g.mv(axes,[X,Y])
    s1=r*x[0]/R(HALF)-1
    s2=r*y[0]/R(HALF)-1
    assert abs(s1)<1 and abs(s2)<1,(site,u,w,s1,s2)
    d=[a+r*(p1*X+q1*Y) for _,_,a,p1,q1,_ in ref_const(site)]
    denominator=sum(d[j]*d[j-1]*d[j-2] for j in range(5))
    assert denominator[0]>1
    smooth=D*multiplier(1/denominator)*composition(x,y)
    # The normalized polar and wave variables. Cartesian derivatives of
    # the restoring powers are included in their log derivatives.
    radius,theta=radius_angle(*orient(site,X,Y))
    v=u+radius[0].log()
    assert abs(theta[0])<phi and -14<v<-2
    L=D*composition(radius.log(),theta)*(radius[0]**R('1.5'))
    a,b=g.mv(trans,[X,Y])
    sn,cs=(c.AL/2).sin_cos()
    pr,pt=radius_angle(a*cs+b*sn,b*cs-a*sn)
    angle=pt[0]+c.AL/2
    assert 0<angle<c.AL
    wave=D*composition(pr.log(),pt)
    arr=[u,w,r.sqrt(),A[0],B[0],p[0]/W[0],q[0]/W[0],s1,s2,
         x[0],y[0],v,theta[0]/phi,angle,pr[0],*wz,*wf]
    mats=[D,smooth,L,wave,multiplier(p),multiplier(q),multiplier(W),strong,corr]
    if active:
        arm=arm_lifts(site,u)
        for vals in arm:
            arr.extend(vals)
        for deep in [False,True]:
            a=cutoff(u,deep)
            arr.extend([a[j]*factorial(j) if isinstance(a,S) else a*int(j==0) for j in range(4)])
    return [*arr,*[z for mat in mats for z in mat.entries()]]


def arm_lifts(site,u):
    # Values and ordinary log derivatives of the recovery rows B.
    out=[]
    for name,end,flip in c.ARMS[site]:
        if name=='8':
            continue
        k=c.key(name)
        r=S([u,1]).exp()
        p=r/(1+r/c.LENGTH[name].mid())
        x0,h,Q,_,_=curves[k,end]
        s=(p.log()-x0)/h
        j=['b','2','a'].index(name) if k=='48' else 0
        d=2 if k=='48' else 1
        offset=(9 if k=='48' else 5)+2*j*d
        y=s-s[0]
        y[0]=R(0)
        for l,poly in enumerate(Q[offset:offset+2*d]):
            P=poly(g.P([s[0],1])).truncate(4)
            z=P[0]+y*(P[1]+y*(P[2]+y*P[3]))
            out.append([z[m]*factorial(m)*(-1)**(flip*(l//d)) for m in range(4)])
    return out


def model_jets(Q,k):
    return [deriv(A,k,a,b,True) for A in Q for a,b in pairs]


def line_values(Q,k,angular,nodes):
    a,b=sections()[k:k+2]
    W=M([chebmat((2*u-a-b)/(b-a),Q[0].nrows()) for u in nodes])
    H=M([chebmat(2*angular/c.AL-1,Q[0].ncols())]).transpose()
    return (W*M([(q*H).entries() for q in Q]).transpose()).tolist()


def tone_bank(site,coef,extra):
    # Complex amplitudes encode Re H and the signed Im H columns.
    f,i=divmod(site,3)
    def ids(j):
        return list(range(j*50,j*50+50))+list(range(356+j*63,356+(j+1)*63))
    key=sites[site]
    fibers={'A':[0,1,2,3],'U':[2,3],'D':[1]}[key]
    full=fibers+[a+3 for a in fibers if a]
    which=np.asarray([j for r in full for j in ids(r)])
    n=len(which)
    H=np.zeros((2,len(kb),n),complex)
    planar=[]
    for h,(name,end,flip) in enumerate(c.ARMS[site]):
        if name=='8':
            continue
        k=c.key(name)
        m={'12':0,'24':1,'48':2}[k]
        j=['b','2','a'].index(name) if m==2 else 0
        d=1+(m==2)
        P=np.array([[1/np.sqrt(2),1/np.sqrt(6)],[-1/np.sqrt(2),1/np.sqrt(6)],[0,-2/np.sqrt(6)]])[j] if d==2 else np.ones(1)
        P*=(-1 if name=='a' else 1)*(-1)**(f*flip)
        group=np.zeros((d,len(kb),n),complex)
        for l,a in enumerate(fibers):
            for t0 in range(3):
                col=np.asarray([float(projection[key,t0][fibers.index(m)+w][l]) for w in range(d)])
                for dual in range(1+int(a>0)):
                    target=full.index(a+dual*3)
                    idx=slice(target*113,target*113+113)
                    sign=1 if key=='U' or (key=='A' and a==1) else -1
                    coeff=col*(-1j*sign if dual else 1)
                    Z0,A,B=band[min(a,2),t0]
                    group[:,:,idx]+=coeff[:,None,None]*Z0
                    H[h,:,idx]+=(P@coeff)*A
                    H[1-h,:,idx]+=(P@coeff)*B
        planar.append(group)
    waves=[]
    for h,v,r,p in coef[4]:
        speed=extra[0][h]
        power=np.array([complex((-I*x*speed.log()).exp()/speed**R('1.5')) for x in kp])
        A=packet*floats_identity(power)
        V=np.asarray(p.tolist(),float)
        U=A[:,:119]@V
        W=A[:,119:]@V
        waves.append((h,np.asarray(v,float),[U,W][::1-2*h]))
    return H,planar,which,waves


def floats_identity(z):
    return z[:,None]


def exponential(x):
    # |x| < 460. A polynomial followed by nine squarings, with a direct
    # absolute forward error on the unit disk for the rescaled argument.
    z=x*(1/512)
    w=1/factorial(19)
    for j in range(18,-1,-1):
        w=z*w+1/factorial(j)
    for i in range(9):
        w=w*w
    return w


def phase_rows(k,v,t):
    q=1.5+1j*k
    d=t[:,None]
    V=exponential((1j*(v+8))[:,None]*k-d*k)
    H=exponential(1j*1.5*d)*V
    return V,np.concatenate([H*q**j for j in range(4)])


def harmonic(H,L,R):
    a=(L@H[0]).reshape(4,-1,H[0].shape[1])
    b=(R@H[1]).reshape(a.shape)
    return np.stack([((a[i+j]+(-1)**j*b[i+j])*1j**j).real for i,j in pairs],axis=1)


def waves(bank,pt,s,rho,MW):
    v=np.asarray(kp,dtype=float)
    # w = log(r * rho / r) with the ray speed phase in the table.
    A=phase_rows(v,s,pt)[1]
    B=phase_rows(v,s,float(c.AL)-pt)[1]
    out=[]
    for side,vec,H in bank:
        U=harmonic(H,A,B)
        out.append((vec,(MW@U)*((rho*np.sqrt(rho)))[:,None,None]))
    return out


def prod_log(W,arr):
    # Leibniz rule on ordinary jets in increasing total order.
    return np.stack([sum(comb(a,k)*W[:,k,None]*arr[:,pairs.index((a-k,b))]
                         for k in range(a+1)) for a,b in pairs],axis=1)


def cone_rows(bank,u,th,extra,physical):
    H,P,I0,_=bank
    k=np.array(kb,float)
    A,L=phase_rows(k,u,th)
    B,R0=phase_rows(k,u,float(c.AL)-th)
    parts=[0,0,harmonic(H,L,R0)]
    pos=0
    for h,rows in enumerate(P):
        d=(th if not h else float(c.AL)-th)[:,None]
        V=A if not h else B
        eq=[]
        for a,b in pairs:
            v=(1-d/float(c.AL))*(-k)**b
            if b:
                v-=b*(-k)**(b-1)/float(c.AL)
            eq.append(V*v*(1.5+1j*k)**a*(-1)**(b*h))
        E=np.concatenate(eq)
        vs=[(E@r).real.reshape(10,len(d),-1).transpose(1,0,2) for r in rows]
        for m in range(2):
            for v in vs:
                parts[m]=parts[m]+prod_log(extra[:,pos:pos+4],v)
                pos+=4
    mid=I0<350
    for i,val in enumerate(parts):
        U=np.empty_like(val)
        U[:,:,mid]=prod_log(extra[:,pos:pos+4],val[:,:,mid])
        U[:,:,~mid]=prod_log(extra[:,pos+4:pos+8],val[:,:,~mid])
        parts[i]=physical@U
    return parts


def chebyshev(x,n):
    T=[np.ones_like(x),x]
    for i in range(2,n):
        T.append((2*x)*T[-1]-T[-2])
    return np.stack(T[:n],axis=1)


@lru_cache(None)
def table(n,scale,shift):
    d=np.asarray(chebder(n).tolist(),dtype=float)/scale+np.eye(n)*shift
    mats=[np.eye(n)]
    for j in range(3):
        mats.append(mats[-1]@d)
    return mats


def smooth_bank(sm):
    P=np.asarray([np.array(q.tolist(),float).reshape(55,55,N) for q in sm])
    mass=np.linalg.norm(P,axis=3).sum(axis=0)
    r=np.exp(.70*np.arange(55))
    assert r@mass@r<1e10
    small=mass*(mass<=1e-23)
    x=np.arange(55)**2/.07
    for j,z0 in enumerate([1100,1100,.20,.008]):
        m=max(1,j)
        assert z0*np.sum(small*(x[:,None]+x[None,:])**m)<2e-10
    assert np.max([float(v.rad()) for q in sm for v in q.entries()])<1e-27
    a,b=np.where(mass>1e-23)
    assert max(a.max(),b.max())<45
    return a,b,P[:,a,b].transpose(1,0,2).copy().reshape(len(a),-1)


def smooth_rows(sm,U,V,x,y,sq,mat):
    a,b,coef=sm
    n=max(a.max(),b.max())+1
    p=float(HALF)
    A=chebyshev(U,n)
    B=chebyshev(V,n)
    M0=table(n,p,0)
    L=[A@v for v in M0]
    R0=[B@v for v in M0]
    def diff(U):
        q=[np.zeros_like(U),np.ones_like(U)]
        for j in range(2,n):
            q.append(2*U*q[-1]-q[-2]+2*(-1)**(j-1))
        return np.stack(q,axis=1)
    # Stabilize translation by evaluating the exact divided differences.
    vals=(x[:,None]*diff(U)[:,a]*B[:,b]+y[:,None]*diff(V)[:,b]*(-1.)**a)/p
    K=[vals/sq[:,None]]
    for i,j in pairs[1:]:
        K.append(L[i][:,a]*R0[j][:,b]*(sq**(2*i+2*j-3))[:,None])
    Z0=(np.concatenate(K)@coef).reshape(10,len(x),3,N).transpose(2,1,0,3)
    return [mat@z for z in Z0]


@lru_cache(None)
def angular_table(angles,arms):
    n=22
    x,D=dct(n)
    vals=[]
    for q in x:
        P=[R(1),q]
        for j in range(2,n):
            P.append(((2*j-1)*q*P[-1]-(j-1)*P[-2])/j)
        vals.append([P[j]-P[j+2] for j in angles]+[(1+(2*h-1)*q)/2 for h in arms])
    A=floats(D*M(vals))
    return [v@A for v in table(n,float(phi),0)]


def polar_rows(bank,coef,v,theta,mat,bubble):
    angles=coef[5]
    arms=coef[4]
    n=len(angles)
    groups=np.empty((1+len(arms),len(v),10,N))
    for center,A in bank.items():
        mask=(v>=center-1)&(v<center+1)
        if not mask.any():
            continue
        B=A[bubble] if center==-5 else A
        x,y=v[mask],theta[mask]
        q=chebyshev(x-center,60)
        L=[q@z for z in table(60,1,1.5)]
        h=chebyshev(y,22)
        T=[h@z for z in angular_table(tuple(angles),tuple(u[0] for u in arms))]
        for j in range(1+len(arms)):
            keep=slice(0,n) if not j else slice(n+j-1,n+j)
            V=np.concatenate([(L[a][:,:,None]*T[b][:,None,keep]).reshape(len(x),-1) for a,b in pairs])
            W=B[:60,keep].reshape(V.shape[1],N)
            U=(V@W).reshape(10,len(x),N).transpose(1,0,2)
            groups[j,mask]=mat[mask]@U
    return groups


def rows(site,pack,blocks,active,bubble):
    coef,extra,sm,bank,tone=pack
    speeds,trans,axes,B=extra
    size=len(blocks)
    v=floats(M(blocks),'1e-29')
    u,theta,sq,x,y,px,py,s1,s2,x1,y1,z,beta,ang,rho=v[:,:15].T
    wz,wf=v[:,15:25,None],v[:,25:28,None]
    coefficients=v[:,28:-796]
    D,L,Q,W,J1,J2,J3=[a for a in v[:,-796:-96].reshape(size,7,10,10).transpose(1,0,2,3)]
    strong=v[:,-96:-6].reshape(size,3,30)
    corr=v[:,-6:].reshape(size,3,2)
    a=smooth_rows(sm,s1,s2,x1,y1,sq,L)
    b=polar_rows(bank,coef,z,beta,Q,bubble)
    a[2]+=b[0]
    for j,(vv,Y) in enumerate(waves(tone[-1],ang,np.array([float(q[0]+q[14].log()) for q in blocks]),rho,W)):
        for m in range(3):
            a[m]+=vv[m]*(b[j+1]+Y)
    stats=np.zeros(9)
    stats[:2]=arithmetic(pack,v,guard,active)
    stats[2]=np.sum((wz[:,1:3]*a[0][:,1:3])**2)+np.sum((wz[:,1:3]*a[1][:,1:3])**2)+np.sum((wz[:,1:3]*a[2][:,1:3])**2)
    stats[3]=sum(np.sum((wz[:,3:]*x0[:,3:])**2) for x0 in a)
    for m,W0 in enumerate(a):
        v0=(x[:,None]*B[0,m]+y[:,None]*B[1,m])/sq[:,None]
        stats[4]+=np.sum(((W0[:,0]-v0)*wz[:,0])**2)+np.sum(((W0[:,1:3]-B[None,:,m]/sq[:,None,None])*wz[:,1:3])**2)
    if active:
        X=tone[2]
        p0,p1,n=cone_rows(tone,u,theta,coefficients,D)
        a[0][:,:,X]+=p0
        a[1][:,:,X]+=p1
        a[2][:,:,X]+=J1@p0+J2@p1+J3@n
        h=np.stack([p0[:,0]+px[:,None]*n[:,0],p1[:,0]+py[:,None]*n[:,0]],axis=1)
        stats[5]=sum(np.sum((wz*z0)**2) for z0 in [p0,p1,n])
        stats[6]=np.sum((wz[:,0:1]*h)**2)
        stats[7]=np.sum((wz[:,0:1]*h*sq[:,None,None]**1.28)**2)
        stats[8]=np.sum((wz[:,0]*n[:,0])**2)
    force=strong@np.concatenate(a,axis=1)
    if active:
        force[:,:,X]+=corr@h
    if site<3:
        force[:,0]-=sq[:,None]*np.array(coef[1].entries(),float)
    for m,Z0 in enumerate(a):
        Z0[:,0]-=(x[:,None]*B[0,m]+y[:,None]*B[1,m])/sq[:,None]
        Z0[:,1:3]-=B[None,:,m]/sq[:,None,None]
        Z0*=wz
    result=np.concatenate(a,axis=1)
    return result,force*wf,stats


def site_bank(site):
    g.flint.ctx.threads=1
    f,i=divmod(site,3)
    coef=axial(data,f,i)
    coefficient_check(coef)
    extra=active_data(site,coef)
    sm=smooth_bank(smooth_coeff(site,coef)[0])
    bank={m:radial_bank(coef,m,m<-5) for m in [-13,-11,-9,-7,-3]}
    bank[-5]=[radial_bank(coef,-5,v) for v in [False,True]]
    tone=tone_bank(site,coef,extra)
    return coef,extra,sm,bank,tone


def radial_edges(mid):
    a,b,h,d=sections()
    return [a,b,mid,h,R('-3.6'),R('.03').log(),d]


def gaussian_line(site,pack,models,coeff,ang,aw,orders):
    x=2*ang/c.AL-1
    mid=g.dot(chebmat(x,len(coeff)),coeff)
    edges=radial_edges(mid)
    assert all(a<b for a,b in zip(edges,edges[1:]))
    for i,(n,left,right) in enumerate(zip(orders,edges,edges[1:])):
        k=[0,1,1,2,2,2][i]
        raw=list(base.gl(left,right,n))
        V=line_values(models[k],k,ang,[u for u,v in raw])
        for s0 in range(0,n,96):
            blocks=[]
            for (u,w),v in zip(raw[s0:s0+96],V[s0:s0+96]):
                blocks.append(jet_node(site,u,ang,w*aw,[v[j:j+10] for j in range(0,50,10)],pack[1],i<5))
            yield rows(site,pack,blocks,i<5,i<=1)


def signed_range(n,m):
    # Include a collar of width 2e-13 in each normalized variable.
    return M([[(R((2*i+1)*j,j)/(2*n)).cos_pi()+g.sym(R('5e-13')*j*j)
               for j in range(m)] for i in range(n)])


def real_proof(site,k,Q):
    g.deg(16)
    f,i=divmod(site,3)
    a,b=sections()[k:k+2]
    edges=ref_const(site)
    # Evaluate Chebyshev series by interval cosine sums on closed cells.
    n=30
    A=signed_range(n,Q[0].nrows())
    B=signed_range(2*n,Q[0].ncols())
    vals=[(A*U*B.transpose()).entries() for U in model_jets(Q,k)]
    top=[R(0)]*23
    low=[R(100)]*8
    for cell,v in enumerate(zip(*vals)):
        u=a+(1+A[cell//(2*n),1])*(b-a)/2
        r=u.exp()
        X,Y,Z0,P,Q0=[assemble(v[l:l+10]) for l in range(0,50,10)]
        R0=(X*X+Y*Y).sqrt()
        if not R0[0]>0:
            raise ValueError((site,k,cell))
        dx=r*X
        dy=r*Y
        d=[e+r*(s*X+t*Y) for _,_,e,s,t,_ in edges]
        w=[d[(l+1)%5]*d[(l+2)%5]*d[(l+3)%5] for l in range(5)]
        den=sum(w)
        lengths=[((x0+dx)*(x0+dx)+(y0+dy)*(y0+dy)).sqrt() for x0,y0,*_ in edges]
        lengths[i]=r*R0
        err=S([0])
        for l,(*_,name) in enumerate(edges):
            if name=='8':
                continue
            m=(l+1)%5
            key=c.key(name)
            total=lengths[l]+lengths[m]
            t=lengths[l]/total
            factor=(w[l]/den)*d[l-1]/r
            if i in (l,m):
                side=1 if key=='12' else int(i==m)^(name=='b')^(l>2)
                q=r*(R0/total)
                left,right=curve_interval(key,side+3)
                assert r.lower()*R0[0].lower()>left*total[0].upper() and r.upper()*R0[0].upper()<right*total[0].lower(),(site,k,l,q[0])
                factor/=1-q
                z=R0.log()-total.log()
                e=curves[key,3+side][-1]
            else:
                z=1-2*t if key=='12' else 1-t if (name=='b')^(l>2) else t
                left,right=curve_interval(key,2)
                assert (z[0].abs_lower()>=left and abs(z[0])<right and
                        (key=='12' or z[0]>0)),(site,k,l,z[0])
                factor/=t*(1-t)
                e=curves[key,2][-1]
            z[0]=R(0)
            err+=factor*S([g.sym(2*ee/factorial(j)) for j,ee in enumerate(e)])(z)
        h=packed_series(err)
        D=(P[4]*Q0[5]-P[5]*Q0[4])*(1-2*f)
        U,V=orient(site,X[0],Y[0])
        if cell%(2*n)==n:
            assert abs(V)<R('.9')*U
        Z=g.norm([P[0],Q0[0]])
        m=g.corners[f][i]
        T=g.spec[f]
        if i:
            x,y=R(T['rot_c'][i]),R(T['rot_s'][i])
        else:
            x,y=R(1-2*f),R(0)
        xi=P[0]*x-Q0[0]*y
        angle=(Q0[0]*x+P[0]*y)/xi
        assert xi>0
        test=[R0[0],R0[4]/R0[0],Z,D,den[0],U,r*R0[0],r*Z]
        a0,b0,c0,d0=P[4],P[5]*(1-2*f),Q0[4],Q0[5]*(1-2*f)
        op=(g.norm([a0+d0,b0-c0])+g.norm([a0-d0,b0+c0]))/2
        inv=op/D
        def frob(n):
            return sum(comb(n,b)*(v[4*a+5*b]*factorial(a)*factorial(b)).abs_upper()**2
                       for a,b in pairs if a+b==n for v in (P,Q0)).sqrt()
        high=[*test,*[max(abs(x) for x in h[m:n]) for m,n in [(0,1),(1,3),(3,6),(6,10)]],
              abs(angle.atan()),abs((V/U).atan()),r*Z,*[max(abs(x) for x in packed_series(W)) for W in (X,Y,P,Q0)],op,inv,frob(2),frob(3)]
        low=[min(m,q.lower()) for m,q in zip(low,test)]
        top=[max(m,abs(q).abs_upper()) for m,q in zip(top,high)]
    return g.compress([low,top])


def budgets(pack):
    coef,extra,sm,bank,tone=pack
    a,b,q=sm
    n=int(max(a.max(),b.max())+1)
    assert n<=45 and len(a)<1600
    m=np.linalg.norm(q,axis=1)
    d=np.array([abs(v).sum(axis=0) for v in table(n,.07,0)])
    S0=np.array([np.sum(d[i,a]*d[j,b]*m) for i,j in pairs])
    S0[0]=S0[1]+S0[2]
    L=angular_table(tuple(coef[5]),tuple(w[0] for w in coef[4]))
    D=[q.sum(axis=0) for q in table(60,1,1.5)]
    W=[q.sum(axis=0) for q in table(88,1,1.5)]
    T0=[abs(x).sum(axis=0) for x in L]
    P=[]
    for key,arr in bank.items():
        for x in arr if key==-5 else [arr]:
            v=np.linalg.norm(x,axis=2)
            P.append([np.sum(D[i][:,None]*T0[j]*v[:60]) for i,j in pairs])
            assert np.sum(v[60:])<1e-20,np.sum(v[60:])
            tail=max(np.sum(W[i][60:,None]*T0[j]*v[60:]) for i,j in pairs)
            assert tail<1e-11,tail
    H,E,U,K=tone
    def mass(X,k):
        z=np.linalg.norm(X,axis=2).sum(axis=0)
        return np.array([z@(np.abs(1.5+1j*k)**(a+b)) for a,b in pairs])
    con=mass(H,np.array(kb,float))
    plane=sum(mass(x,np.array(kb,float)) for x in E)
    wave=sum(mass(np.array(y),np.array(kp,float)) for h,v,y in K)
    assert all(np.linalg.norm(row[1])<1.01 for row in K)
    assert np.all(np.isfinite(wave+plane+con))
    return S0,np.max(P,axis=0),wave,con,plane


def arithmetic(pack,v,C0,active):
    # Absolute coefficient sums for dot products (unit real input). These
    # are only used for arithmetic errors, never for the spatial residual.
    sm,rad,wave,H,P=C0
    n=len(v)
    sq=v[:,2]
    D,L,Q,W,J1,J2,J3=abs(v[:,-796:-96]).reshape(n,7,10,10).transpose(1,0,2,3)
    U=abs(v[:,-96:-6]).reshape(n,3,30)
    C1=abs(v[:,-6:]).reshape(n,3,2)
    B=np.stack([sm[j]*(sq**(2*max(1,a+b)-3)) for j,(a,b) in enumerate(pairs)],axis=1)
    B[:,0]*=4
    ra=(L@B[:,:,None])[:,:,0]*3e-12+(Q@rad)*6e-12
    ra+=(W@wave)*(v[:,14,None]*np.sqrt(v[:,14,None]))*4e-12
    rb=ra
    ov=0.
    if active:
        A=v[:,28:-796].reshape(n,-1,4)
        lift=abs(A[:,:-2]).max(axis=1)
        cut=abs(A[:,-2:]).max(axis=1)
        def prod(X,y):
            return np.stack([sum(comb(a,j)*X[:,j]*y[:,pairs.index((a-j,b))]
                                 for j in range(a+1)) for a,b in pairs],axis=1)
        K=np.broadcast_to(P,(n,len(P)))
        K=prod(lift,K+np.array([b*P[pairs.index((a,b-1))]/float(c.AL) if b else 0 for a,b in pairs]))
        hh=prod(cut,np.broadcast_to(H,(n,len(P))))
        A0=(D@prod(cut,K)[:,:,None])[:,:,0]*3e-12
        N0=(D@hh[:,:,None])[:,:,0]*3e-12
        rb=ra+((J1+J2)@A0[:,:,None]+J3@N0[:,:,None])[:,:,0]
        ra=ra+A0
        ov=(C1.sum(axis=2))*(A0[:,:1]+N0[:,:1])
    V=np.concatenate([ra,ra,rb],axis=1)
    ez=np.sum((V*np.tile(v[:,15:25],(1,3)))**2)
    ef=np.sum((((U@V[:,:,None])[:,:,0]+ov)*v[:,25:28])**2)
    return 1.1*np.array([ez,ef])


# Factored dyadic rows have denominator 2^180. Factor out the common
# trailing zero bits before invoking fmpz_mat multiplication.
BITS=(47,61)
NR=(228,165,102,151,54,85)
NA=219


def prepare_site(site):
    # The large Arb coefficient matrices can be discarded before quadrature.
    coef,extra,sm,bank,tone=site_bank(site)
    co=list(coef)
    small=(None,co[1],None,None,[(a,v,None,None) for a,v,_,_ in co[4]],co[5])
    compact=small,extra,sm,bank,tone
    vb=budgets(compact)
    # Small lists of arbitrary precision constants must survive pickling.
    return (g.compress([co[1].entries(),[v for h,v,_,_ in co[4]],*extra[:3]]),
            [a for a,v,_,_ in co[4]],co[5],extra[3],sm,bank,tone,vb)


def unpack_site(pack):
    blob,sides,angles,B,sm,bank,tone,errors=pack
    pr,ax,speeds,trans,axes=g.decompress(blob)
    return ((None,M([pr]),None,None,[(h,v,None,None) for h,v in zip(sides,ax)],angles),
            (speeds,trans,axes,B),sm,bank,tone),errors


def gram_block(arg):
    site,first,last=arg
    global guard
    g.flint.ctx.threads=1
    g.deg(16)
    pack,guard=unpack_site(tables[site])
    Q=models0[site]
    coeff=bubble_edge(Q[1])
    mod=[model_jets(v,k) for k,v in enumerate(Q)]
    sums=[Z(N,N),Z(N,N)]
    factors=[[],[]]
    counts=[0,0]
    stats=np.zeros(9)
    def add(j):
        A=Z(np.concatenate(factors[j]).tolist())
        a=A.transpose()*A
        assert a[14,372]==sum(A[k,14]*A[k,372] for k in range(A.nrows()))
        sums[j]+=a
        factors[j].clear()
        counts[j]=0
    for l,(ang,w) in enumerate(base.gl(R(0),c.AL,NA)):
        if not first<=l<last:
            continue
        for A,B,total in gaussian_line(site,pack,mod,coeff,ang,w,NR):
            stats+=total
            for mode,F in enumerate([A,B]):
                V=np.rint(F.reshape(-1,N)*float(1<<BITS[mode]))
                assert np.max(np.abs(V))<min(2**61,2**(11+BITS[mode]))
                factors[mode].append(V.astype(np.int64))
                counts[mode]+=len(V)
                if counts[mode]>=2400:
                    add(mode)
        if (l-first+1)%20==0:
            interior.log('site',site,'angles',l+1,'of',last)
    for j in range(2):
        if counts[j]:
            add(j)
    return [base.packed(a,2*b) for a,b in zip(sums,BITS)],stats.tolist()


def blocks(workers):
    parts=workers//math.gcd(workers,6)
    jobs=[(site,NA*j//parts,NA*(j+1)//parts) for j in range(parts)
          for site in [4,2,1,0,5,3]]
    G=[Z(N,N),Z(N,N)]
    s=np.zeros(9)
    with get_context('fork').Pool(workers) as pool:
        for C0,metrics in pool.imap(gram_block,jobs):
            s+=np.array(metrics)
            for j,q in enumerate(C0):
                G[j]+=interior.unpack(q)
    return G,np.sqrt(s)


def cap_residual(site,k,Q):
    # Analytic arc surrogate and its Cartesian Chebyshev representation.
    a,b=sections()[k:k+2]
    nx=265
    ny=Q[0].ncols()
    x,A=dct(nx)
    y,B=dct(ny)
    V=M([chebmat(q,Q[0].nrows()) for q in x])
    U=M([chebmat(q,ny) for q in y]).transpose()
    arm=[arm_values(site,a+(q+1)*(b-a)/2) for q in x]
    values=[[cap_at(site,e,(q+1)*c.AL/2) for q in y] for e in arm]
    for l in [0,1]:
        T=M([[p[l] for p in row] for row in values])-V*Q[l+3]*U
        D=A*T*B.transpose()
        assert sum(map(abs,D.entries()))<R('2e-26')


def verify_bubble(Q):
    co=bubble_edge(Q)
    assert sum(j*j*abs(v) for j,v in enumerate(co))*2/c.AL<2
    n=160
    nodes,D=dct(n)
    y=M([chebmat(x,Q[0].ncols()) for x in nodes])
    z=M([chebmat(x,len(co)) for x in nodes])
    U=(z*M([co]).transpose()).entries()
    a,b=sections()[1:3]
    x=[chebmat(2*(u-a)/(b-a)-1,Q[0].nrows()) for u in U]
    X,Y=[list(map(g.dot,x,(y*q.transpose()).tolist())) for q in Q[:2]]
    defect=M([[ (u*2).exp()*(s*s+t*t)/R('.015')**2-1] for u,s,t in zip(U,X,Y)])
    assert sum(map(abs,(D*defect).entries()))<R('1e-18')
    for row in boxgrid(200,len(co),R('.48')).tolist():
        u=g.dot(row,co)
        assert abs(u-a)+abs(u-b)<(b-a)*R('.46').cosh()
    for row in signed_range(200,len(co)).tolist():
        u=g.dot(row,co)
        assert R('-5.36')<u<R('-4.70')


def validate_model(key):
    site,k=key
    Q=models0[site][k]
    g.flint.ctx.threads=1
    a,b=ell(k)
    cases=[(a,R(0)),(R(0),b)]
    if k==1:
        cases.append((R('.46'),R('.50')))
        verify_bubble(Q)
    for er,ea in cases:
        mass=chart_mass(k,Q,er,ea)
        assert all(max(row)<R(bound) for row,bound in zip(mass,['5.2','.10','1.74']))
        lo,hi=chart_ranges(site,k,Q,er,ea)
        lower=list(map(R,['.55','.98','2','.63','.60','.72','.4','.4','.59','.59','.35','.34','.75']))
        upper=list(map(R,['.046','12','3','3.5','.018','.10','.18','.10','.13','1.8',
                     '4.7','1.70','1.72','.75','1.72','.60','1.71','.63','1.72',
                     '.50','1.67','.13','1.25','.17','1.81','1.19','1.13','1.14']))
        assert all(x>y for x,y in zip(lo,lower)) and all(x<y for x,y in zip(hi,upper)),(key,[(i,float(x)) for i,(x,y) in enumerate(zip(lo,lower)) if not x>y], [(i,float(x)) for i,(x,y) in enumerate(zip(hi,upper)) if not x<y])
        if ea.is_zero():
            assert hi[13]<R('.07') and hi[25]<R('.97') and hi[27]<R('.98')
        else:
            assert hi[14]<R('.92') and hi[18]<R('.68')
    lows,tops=g.decompress(real_proof(site,k,Q))
    assert all(x>R(y) for x,y in zip(lows,['1.45','.40','.84','.60','1.6','.9','1e-6','7e-7']))
    assert all(x<R(y) for x,y in zip(tops,['3.5','1.61','1.04','1.07','1.7','2.8','.12','.039',
                 '2.8e-16','2.8e-14','2e-12','1.2e-10','1','.97','.039','3.3','3.3','1.2','1.2'])),(key,list(map(float,tops)))
    assert all(v<R(b) for v,b in zip(tops[19:],['1.1','1.5','2.1','3'])),(key,list(map(float,tops[19:])))
    cap_residual(site,k,Q)
    Y=model_residual(site,k,Q)
    W=model_residual(site,k,Q,True)
    assert Y<R('1e-15') and W<R('1e-17'), (key,float(Y),float(W))
    return dict(site=site,section=k,arc_errors=[base.upper(q) for q in tops[8:12]],
                inverse_weighted_coefficients=base.upper(Y),height_weighted_coefficients=base.upper(W))

def inputs(args):
    global jets, slopes, data
    backend()
    pins,bulk,charts,curves,prior = interior.pinned()
    for name,digest in PINS.items():
        pins[str((HERE/name).relative_to(interior.ROOT))] = digest
    inherited = interior.read('c2_interior_closure_cert.json')
    assert inherited['source_sha256']==PINS['c2_interior_grams_and_closure.py']
    assert inherited['affine']['rows']==91
    assert interior.conditions(bulk,charts,curves,prior)<R('3.211e-14')
    jobs = arm_panels(args.workers,R('2e-7'),R('.095'))
    results = [collar_site(i,prior,charts['caps'][name]) for i,name in enumerate(c.deep.names)]
    assert all(R(v['cap_d_over_r'])*R('.03')<R('.031') for v in charts['caps'].values())
    assert R('.031')<R('.032')<min(R(row['outer_rim_lower']) for row in results)
    assert R('-3.6').exp()<R('.030')
    interior.log('verified cap extension',len(jobs))
    with interior.np.load(tri.DESIGN,allow_pickle=False) as z:
        assert tri.validated_design(z)==prior['design']
        data={k:z[k] for k in z.files}
        _,jets,slopes,_=tri.tips(z)
    assert min(R(row['outer_rim_lower']) for row in results)>R('.0339092')
    assert max(R(row['d_upper']) for row in results)<R('.038')
    assert max(R(row['bubble_disk_upper']) for row in results)<min(R(row['collar_d_lower']) for row in results)
    return pins,jobs,results


def patches(workers):
    global models0
    cases=[(k,i) for k in ['48','24','12','8'] for i in range(5)
               if (k!='8' or i==1) and (k!='12' or i not in (0,3))]
    sections_all=[(j,k) for j in [5,2,0,1,3,4] for k in [2,0,1]]
    with get_context('fork').Pool(workers) as pool:
        fits=dict(zip(cases,pool.map(curve_run,cases)))
        rings=pool.map(ring_envelope,range(6))
    unpack_curves(fits)
    with get_context('fork').Pool(workers) as pool:
        meshes=dict(zip(sections_all,pool.map(estimate_grid,sections_all)))
    models0={j:[[strip_noise(M(v),R('1e-28')) for v in g.decompress(meshes[j,k])]
                for k in range(3)] for j in range(6)}
    with get_context('fork').Pool(workers) as pool:
        checks=pool.map(validate_model,sections_all)
    return rings,checks


def build(args):
    global tables
    pin=inputs(args)
    info=patches(args.workers)
    zone_setup()
    with get_context('fork').Pool(min(3,args.workers)) as pool:
        tables=pool.map(prepare_site,range(6))
    interior.log('signed quadrature',sum(NR)*NA*6,'nodes')
    gram,totals=blocks(args.workers)
    return finish(pin,info,gram,totals)
def chart_mass(k,Q,er,ea):
    """Absolute sums for every mixed derivative on a complex ellipse."""
    r=chebmat(er.cosh(),Q[0].nrows())
    a=chebmat(ea.cosh(),Q[0].ncols())
    u,v=M([r]),M([a]).transpose()
    def mass(y):
        d=M([[abs(z).abs_upper() for z in row] for row in y.tolist()])
        return (u*d*v)[0,0].abs_upper()
    return [[max(mass(deriv(m,k,i,j,True)) for m in group for i,j in pairs if i+j==n)
             for n in range(1,4)] for group in (Q[:2],Q[2:3],Q[3:])]


def coefficient_check(coef):
    *_,arms,angles,pol,bubble,poly=coef
    mat=base.dyadic(data['radial'])
    def size(A):
        return sum(sum(x*x for x in row).abs_upper().sqrt() for row in A.tolist())
    A=mat*M([sum(v,[]) for v in [pol.tolist()[j:j+len(angles)] for j in range(0,pol.nrows(),len(angles))]])
    B=[mat*q for h,v,q,p in arms]
    assert sum(size(x) for x in [A,*B])<200000
    assert sum(size(x) for x in [M(y.tolist()[14:]) for y in [A,*B]])<20000
    assert sum(size(p) for h,v,q,p in arms)<10
    assert size(bubble)<R('.0025')

def cheb_tail(n,eta,m,j,scale):
    t=R(eta)
    q=(-t).exp()
    return 4*R(m)*(R(n*n)/R(scale))**j*q**n/(1-q*(R(n+1)/n)**(2*j))


def ring_tail():
    # The radial and angular pieces are separable. Charge a single tail
    # in each factor and the product of both tails. All estimates are for
    # the height divided by d, before the Cartesian conversion.
    d0=R('.20')
    assert g.knots[6].exp()<R('.038')<g.knots[7].exp()
    for row in g.corners:
        for m in row:
            s=R('.050')
            assert g.norm([m.ax,m.ay])<R('.18')
            assert all(p<-(a-1)*s.log() for a,p,q,v,k in m.W.major)
            for j,b in enumerate(['.020','.065','.35','2.6','24']):
                z=sum(v*s**(a-1)*(-s.log())**p*R('1.4')**q*
                      math.prod(a+k+p+q+2*l for l in range(j))
                      for a,p,q,v,k in m.W.major)
                assert z<R(b)
    for z in range(1,8):
        a=g.knots[z-1]
        b=g.knots[z] if z<7 else R('.038').log()
        assert d0<(b-a)/2<R('.49')
    # Real interval, real derivative growth, complex ellipse, respectively.
    r=R('1.9')
    h=R('1.6')
    co=(R('1.04')*h.sinh()).cosh()
    assert co<6
    assert (2*(co/R('.879'))**2+1)<96
    # The normalized degree-25 angular argument has modulus <1.6 on
    # the physical interval and <96 on its ellipse.
    big=R(0)
    for c0,fr,br,fc,fa,ba,ac in [
            ('0.00084','1e4','1e3','1e20','3e5','3000','1e51'),
            ('0.000002','50','1000','1e15','1','1500','1e29')]:
        for j,k in pairs:
            f=R(fr)*R(br)**j
            a=R(fa)*R(ba)**k
            dr=cheb_tail(66,r,fc,j,d0)
            dt=cheb_tail(141,h,ac,k,1)
            big=max(big,(R(c0)*(dr*(a+dt)+f*dt)).abs_upper())
    assert big<R('1e-17'),big
    # Analytic exterior tail on the .04 disk. The ramp and normalized
    # log differentiation also apply to the tail divided by d.
    return big


def height_budget(rings):
    ring_tail()
    w=[g.decompress(row) for row in rings]
    assert len(w)==6
    out=[]
    total=R(0)
    peak=R(0)
    knots=[R('6e-7'),*[t.exp() for t in g.knots[:7]],R('.038')]
    for j,(lo,hi) in enumerate(zip(knots,knots[1:])):
        if j:
            v=[max(row[j-1][k] for row in w)+R('1e-17')+(R('3e-15') if j==7 else 0)
               for k in range(10)]
        else:
            v=[R(0)]*10
        w0,t,tt,ttt,u,ut,utt,uu,uut,uuu=v
        p=g.norm([w0+u,t])
        H=g.norm([u+uu,R(2).sqrt()*ut,w0+u+tt])
        T=g.norm([uuu+u,R(3).sqrt()*(uut+ut),R(3).sqrt()*(utt+uu+w0+tt),ttt+t+3*ut])
        # Real weld and the residual of the implicit locked height.
        d1=p+R('7e-15')+R('1e-13')
        d2=H+hi*R('2.8e-12')+R('2e-13')
        d3=T+hi**2*R('7.8e-7')+R('5e-13')
        error=d1+d2+d3
        total+=21*(1/lo-1/hi)*error**2
        peak=max(peak,error.abs_upper())
        out.append(list(map(base.upper,[d1,d2,d3])))
    assert peak<R('2.633e-8') and total.sqrt()<R('4.54e-7'),(peak,total.sqrt())
    return dict(physical_graph_errors=out,maximum=base.upper(peak),affine_weight=base.upper(total.sqrt()))


def spatial_budget():
    # Apply the positive-rule estimate in each variable in succession.
    # Normalized inverse jet on a 1e-4 polydisk in the physical plane.
    e=R('1e-4')
    l=8*e
    q=8*R('1.74')*2*l*l
    v=8*R('1.74')*(4*l*q+4*l**3/3)
    z=l+q+v
    assert z<R('.00082')
    dx=R('5.2')*(2*z+2*z*z+4*z**3/3)
    assert dx<R('.00855')
    for a,b,c0,d in [('.97','.07','1.72','.014'),('1.19','.75','.92','.028')]:
        a,b,c0,d=map(R,[a,b,c0,d])
        assert -(1-2*dx/(R(2).sqrt()*(-b).exp())).log()<d
        p=R('.942')
        t=(g.norm([a+p,b])+g.norm([a-p,b])+2*d)/(2*p)
        assert (21*t.acosh()+(c0+d)**2/(2*R('.24272')**2)).exp()<R('3.1e14')
    etas=list(map(R,['.46','.64','1.04','.69','1.97','1.24']))
    edges0=radial_edges(R('-5.36').union(R('-4.70')))
    logcost=R(0)
    angular=cheb_tail(2*NA,'.48','1e76',0,1)
    for j,(n,eta,l,h) in enumerate(zip(NR,etas,edges0,edges0[1:])):
        k=[0,1,1,2,2,2][j]
        a,b=sections()[k:k+2]
        assert l<h
        if j not in (0,1):
            assert (h-l)*(eta.cosh()-1)<(b-a)*(ell(k)[0].cosh()-1)
        else:
            assert eta.overlaps(ell(k)[0])
        logcost+=(h-l).upper()*cheb_tail(2*n,eta,'1e76',0,1)+4*angular
    total=10*c.AL*logcost
    assert total<R('2e-11'),total
    return base.upper(total)


def tail_tests():
    # For two separate ellipses bound the joint coefficient by the
    # smaller of the two one-variable estimates. Sum complete shells.
    for z,m in [(98,1),(171,10**32)]:
        k=R(z)
        b=8*m*50*(k+1)*(2*((k+1)/R('.46'))**2)**3*(-k).exp()
        b/=1-(-R(1)).exp()*((k+2)/(k+1))**7
        assert b<R('1e-19')
    for width,extent,n,eta in [(14,'6.001',132,'1.2'),('60.75','7.75',398,'1.1')]:
        h=R(eta)
        v=R(width)/2*(R(extent)*h.sinh()+c.AL*(h.cosh()-1))
        assert 4*(v-h*n).exp()/(1-(-h).exp())<R('1e-33')
    return spatial_budget()

def routing_guard(site,pack):
    coef=axial(data,*divmod(site,3))
    signed=pack[-1]
    key=sites[site]
    fibers={'A':[0,1,2,3],'U':[2,3],'D':[1]}[key]
    h0=np.zeros(len(kb))
    p0=np.zeros(len(kb))
    a0=np.zeros(len(kp))
    for name,end,flip in c.ARMS[site]:
        if name=='8':
            continue
        k=c.key(name)
        m={'12':0,'24':1,'48':2}[k]
        for l,a in enumerate(fibers):
            for j in range(3):
                mass=sum(abs(float(projection[key,j][fibers.index(m)+w][l])) for w in range(1+(m==2)))
                Z0,A,B=band[min(a,2),j]
                size=lambda X: np.linalg.norm(X,axis=1)
                h0+=2*mass*(size(A)+size(B))
                p0+=2*mass*size(Z0)
    speeds=g.decompress(pack[0])[2]
    for h,v,r,p in coef[4]:
        V=floats(p)
        k=abs(packet[:,:119])+abs(packet[:,119:])
        a0+=np.linalg.norm(k@abs(V),axis=1)/float(speeds[h].sqrt()**3)
    for q,s,k in zip((a0,h0,p0),signed[2:],(kp,kb,kb)):
        mass=np.array([q@abs(1.5+1j*np.asarray(k,float))**j for j in range(4)])
        denom=np.array([s[pairs.index((j,0))] for j in range(4)])
        assert np.all(mass<100*denom), (site,mass,denom)


def charge(controls,geometry):
    # Scaled Frobenius norms. Positive sums use strict ceilings with
    # reserve for conversion to binary64 and summation.
    bounds=['2.5e-6','1.7e-6','9500','55','30','55','3','.006','4']
    assert len(controls)==len(bounds)
    assert all(abs(x)*1.001<float(y) for x,y in zip(controls,bounds)),controls
    n=6*NA*sum(NR)
    assert g.flint.ctx.prec==224 and g.flint.ctx.threads==1
    for k,bits in enumerate(BITS):
        assert R(n*N*[30,3][k]).sqrt()*R((1,-bits-1))<R('1e-9')
    # Use exact thresholds, so a different angular partition leaves the
    # same stored integers. Every summand below is a norm, before squaring.
    p=R(geometry['maximum'])
    q=R(geometry['affine_weight'])
    F=dict(arithmetic='1.8e-5',frequency_and_series='3e-6',
           reference_inverse='4.9e-5',parameter_shift='1.2e-5',
           matched_and_recovery='9e-6',graph='8e-5',contraction='1e-7')
    assert R('8')*(140*p+R('2.4')*q)+20*55*p<R(F['graph'])
    assert R('.25')*R('1.04')**R('.64')*R('.006')<R('.0016')
    I0=R('1.5')
    h=I0**3*R('2.1')
    j0=I0**4*3+3*I0**5*R('2.1')**2
    x,y,z=R('6e-14'),R('6.03e-12'),R('4.804e-10')
    A=x*I0
    B=x*h+y*I0**2
    C=x*j0+3*y*h*I0+z*I0**3
    assert A<R('9.1e-14') and B<R('1.4e-11') and C<R('1.83e-9')
    assert R('1.04')**2*R('1.9e-9')*9500*R('2.3')<R(F['reference_inverse'])
    assert (((R(301)**2*R('6e-14')).exp()-1)*85*R('3.1'))<R(F['parameter_shift'])

    Z0=dict(arithmetic='2.6e-5',frequency_and_series='3e-6',
            reference_inverse='5e-5',parameter_shift='1.3e-5',
            matched_and_recovery='9e-6',graph='5e-5',fourth_derivative='.0016')
    return [Z0,F],bounds


def upper_form(G,j,charges,spatial):
    # Promote both signed factors to the common fixed-point exponent.
    # Factoring their powers of two out of the matrix products is exact.
    bits=360
    defect=R('3.211e-14')
    sample,price,goal=[('30.04','30.1','33.0'),('.000621','.000799','.0012')][j]
    check0=interior.spectral(G,2*BITS[j],R(sample),0,defect)
    G=G*2**(bits-2*BITS[j])
    eps=sum(map(R,charges.values()))
    delta=(2*(R(sample)**2+R(spatial)).sqrt()+eps)*eps+R(spatial)
    ticks=int((delta*R((1,bits))).upper().ceil().unique_fmpz())
    assert R((ticks,-bits))>=delta
    major=G+Z(N,N,[ticks if i==k else 0 for i in range(N) for k in range(N)])
    packed=base.packed(major,bits)
    assert interior.unpack(packed)==major
    check=interior.spectral(major,bits,R(price),0,defect)
    assert R(check['norm_upper'])<R(goal)
    return dict(matrix=packed,spectral_error=0,diagonal_included=True,
                diagonal=dict(integer=ticks,exponent=-bits),
                comparison=check,norm_upper=check['norm_upper'],
                target=goal,target_proved=True,quadrature_only=check0,
                norm_error_terms=charges,spatial_gram_error=spatial,
                row_quantum_exponent=-BITS[j])


def finish(pin,info,gram,controls):
    pins,jobs,results=pin
    rings,checks=info
    assert len(checks)==18 and all(isinstance(row,dict) for row in checks)
    assert len(tables)==6
    for j,pack in enumerate(tables):
        routing_guard(j,pack)
    geometry=height_budget(rings)
    spatial=tail_tests()
    costs,thresholds=charge(controls,geometry)
    cover=dict(status='[PROVED]',sites=results,reflection=[1,2,2],
               arm_panels=len(jobs),arm_panels_sha256=hashlib.sha256(json.dumps(jobs).encode()).hexdigest(),
               inner='-14',outer='log(.040)',angular=['0','acos(-1/3)'],auxiliary_radius='.060',
               zone1_radius='.031',rim_lower='.0339092',q_zero_above_r='.030',
               analytic_sections=checks,
               radial_breaks=['-14','-7','fitted log radius of t=.015','log(.010)','-3.6','log(.030)','log(.040)'],
               nodes=6*NA*sum(NR),panels=36)
    out={}
    for j,key in enumerate(['G_Z_zone2','G_F_zone2']):
        out[key]=upper_form(gram[j],j,costs[j],spatial)
        interior.log(key,out[key]['norm_upper'],out[key]['quadrature_only']['norm_upper'])
    assert all(v['target_proved'] for v in out.values())
    return dict(status='[PROVED]',targets='[PROVED]',source_sha256=sha(Path(__file__)),
                pins=pins,bits=224,flint=g.flint.__version__,factor_bits=192,factor_exponent=-180,
                columns=N,affine_pressure_rows_added=0,Gin_defect='3.211e-14',coverage=cover,
                quadrature=dict(spatial='positive tensor Gauss-Legendre on straightened auxiliary panels',
                                radial_orders=NR,angular_order=NA,radial_log_ellipses=['.46','.64','1.04','.69','1.97','1.24'],
                                angular_log_ellipse='.48',analytic_square_bound='1e76',cone_order=base.N,
                                cone_ellipse_log='.125',cone_elementary_error='1e-36',packet_order=52,
                                packet_panels=62,packet_limit='60.75',packet_ellipse_log='.8',
                                packet_error_before_power='1e-19',chebyshev_orders=[132,398],
                                row_synthesis='binary64 with absolute coefficient error estimates',
                                control_ceilings=thresholds,graph=geometry),**out)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=8, choices=range(1,19))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--verify', action='store_true')
    mode.add_argument('--sanity', type=int, choices=[0,1])
    args = parser.parse_args()
    for k, v in PINS.items():
        assert sha(HERE/k) == v, k
    if args.sanity is not None:
        sanity(args.workers, args.sanity)
        return 2
    record = build(args)
    assert record['status']==record['targets']=='[PROVED]'
    buf = (json.dumps(record,sort_keys=True,indent=2,allow_nan=False)+'\n').encode()
    if args.verify:
        if buf!=OUT.read_bytes():
            raise ArithmeticError('certificate byte mismatch')
        print('byte-identical replay',sha(OUT),flush=True)
    else:
        OUT.write_bytes(buf)
        print('wrote',len(buf),sha(OUT),flush=True)
    print('targets',record['targets'],flush=True)


if __name__ == '__main__':
    sys.exit(main())

