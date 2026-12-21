#!/usr/bin/env python3
"""P11-Z1v2. Validated cubature and continuum upper forms on the outer pentagons."""
import argparse
from functools import lru_cache
import hashlib
import json
import math
from multiprocessing import get_context
import os
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("run without optimization")
assert __debug__
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
OUT = HERE/'c2_zone1_bulk_cert.json'
PINS = {
    'c2_interior_closure_cert.json':'c3acc846014f112e41778c16b424abb1af83678b4310b95514a2b385402d567d',
    'c2_interior_closure_report.md':'5086ba60739ca4d9b01bfe7770b4ec26b6cf2b62702dce9055f99a284a3eda0b',
    'c2_interior_grams_and_closure.py':'35718375c0e8320c6756b6d84369bddda276c9538dd76ddd4f108760a37b5aa0',
}
for name, digest in PINS.items():
    assert hashlib.sha256((HERE/name).read_bytes()).hexdigest() == digest
for name in ('VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[name] = '1'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=8,choices=range(1,19))
    parser.add_argument('--verify',action='store_true')
    options = parser.parse_args()

# P10-C2's backend() reexecutes its own file, so select the same backend here.
try:
    import flint
except ImportError:
    uv = Path.home()/'.cache/uv/archive-v0'
    sites = [sorted(uv.glob('*/lib/python3.13/site-packages/'+n+'.dist-info'))[0].parent
             for n in ('python_flint-0.9.0','numpy-2.5.5')]
    exe = Path.home()/'.local/share/uv/python/cpython-3.13-macos-aarch64-none/bin/python3.13'
    os.execve(exe,[str(exe),'-B',str(Path(__file__).resolve()),*sys.argv[1:]],
              dict(os.environ,PYTHONPATH=os.pathsep.join(map(str,sites))))

import c2_interior_grams_and_closure as p
from c2_interior_grams_and_closure import (R,C,M,Z,P,N,pi,alpha,upper,base,norm,np,trial,
                                           log,curve_math as g,bulk_math as b)
from flint import arb_series as S
assert flint.ctx.prec == 224 and flint.__version__ == '0.9.0'
CUT,CLAMP,START = R('.031'),R('.14'),R('.047')
PHI = 3*pi/10
FACES = [['a','b','12','b','a'],['24','2','8','2','24']]
V = p.pentagon()
Y = base.points()
IJ = p.indices(3)
MUL = [math.comb(i+j,j) for i,j in IJ]
FAC = [math.factorial(i)*math.factorial(j) for i,j in IJ]
OFF = [4*i+5*j for i,j in IJ]
ZERO = R(0)
ONE = R(1)


def mag(x):
    return x.abs_upper()


def dots(a,b):
    return sum(u*v for u,v in zip(a,b,strict=True))


def length(v):
    return norm([mag(x) for x in v]).upper()


def orient(i):
    return 2*pi*i/5


def ref_xy(i,t,h):
    u,v = V[i]
    a = orient(i)+h
    return u-t*a.cos(),v-t*a.sin()


def as_jet(x,y):
    g.deg(16)
    return S([x,0,0,0,1]), S([y,0,0,0,0,1])


def entries(v):
    return [v[i]*a for i,a in zip(OFF,FAC)]


def guard_vertices(prior):
    """Work in the star t < .047. Divide vanishing factors by t before evaluation."""
    geom = prior['foundations']['geometry']
    assert geom['status']=='[PROVED]' and geom['D_lower']==1
    global VELOCITY
    VELOCITY = [[R(x) for x in r] for r in geom['velocity_error']]
    ds,_,_,_ = p.weights()
    bounds = []
    for f in range(2):
        for i in range(3):
            # q_0+t*q_1 form for each side distance.  The incident constants
            # are exactly zero, independently of the trigonometric evaluation.
            peak = ZERO
            for j in range(256):
                a = orient(i)+PHI*(R(2*j-255)/256+R(0,ONE/256))
                c,s = -a.cos(),-a.sin()
                w = [P([0 if k in (i,(i-1)%5) else
                        d[0,0]+V[i][0]*d[1,0]+V[i][1]*d[0,1],c*d[1,0]+s*d[0,1]])
                     for k,d in enumerate(ds)]
                B = [w[(l+1)%5]*w[(l+2)%5]*w[(l+3)%5] for l in range(5)]
                H = [v*w[l-1] for l,v in enumerate(B)]
                for m in range(6):
                    T = START * R(2*m+1,1)/12
                    D = sum(B)(T)
                    assert D > 1
                    chord = [sum((v[k]-Y[f][i][k])*u.right_shift(1)(T)
                                 for l,(v,u) in enumerate(zip(Y[f],B)) if l!=i) for k in range(2)]
                    assert all(v[0]==0 for v in H)
                    # |curve-secant| <= b min(q,1-q), with q the full fraction.
                    # For incident edges min(q,1-q)<=t by the triangle inequality.
                    e = sum(mag(u.right_shift(1)(T))*VELOCITY[f][l]*
                            (1/(1-START) if l in (i,(i-1)%5) else 2) for l,u in enumerate(H))
                    peak = max(peak,((length(chord)+e)/D).upper())
            bounds.append(upper(peak))
    log('tip ratios',bounds)
    assert max(map(R,bounds))<R(".65") and R('.65')*START < CUT
    return bounds


def tensor(a,m):
    return norm([mag(x)*R(k).sqrt() for x,k,ij in zip(entries(a),MUL,IJ) if sum(ij)==m])


FRACTIONS = 128


def quotient_job(arg):
    """Taylor guard for the curved-minus-secant quotient on one fraction bin."""
    f,k,j = arg
    a,c = R(j)/FRACTIONS,R(j+1)/FRACTIONS
    x = a+(c-a)*5/11
    radius = (c-x).upper()
    key = FACES[f][k]
    t = x if key not in ['12','b'] else (1-2*x if key=='12' else 1-x)
    speed = -2 if key=='12' else (-1 if key=='b' else 1)
    for mid,h,recs in EG[key]:
        if abs(t-mid)<=h/2:
            break
    else: raise ArithmeticError((key,t))
    g.deg(36)
    w=(t-mid)/h
    rows=[{key:[b.derbox(g.TM(S(v.coeffs()),e)) for v,e in row]} for row in recs]
    g.deg(5)
    result = [ZERO]*4
    for row in rows:
        q = S([x,1])
        curves = []
        for m in (0,1):
            Z0 = S([(v(w)+err)*(speed/h)**l for l,(v,err) in enumerate(row[key][m])])
            chord = (1-q)*Y[f][k][m]+q*Y[f][k+1][m]
            curves.append((Z0-chord)/(q*(1-q)))
        p0,p1,p2 = [math.factorial(r)*length([col[r] for col in curves]) for r in range(3)]
        near = a.min(1-c)
        lower = near*(1-near)
        # Differentiate Y-secant = q(1-q) Q three times. On this
        # interval |Q''| <= p2+h B, |Q'| <= p1+h p2+h^2 B/2.
        assert lower>3*radius+3*radius**2
        T = (R('.022')*near**R('-1.36')+3*p2+6*(p1+radius*p2))/(lower-3*radius-3*radius**2)
        A = p2+radius*T
        B = p1+radius*A
        for z,m in enumerate([p0+radius*B,B,A,T]):
            result[z] = max(result[z],m.upper())
    return [upper(v) for v in result]


def quotient_init(workers):
    global QUOTIENT
    n = FRACTIONS
    assert START/(1+2*START)>R(5)/n
    jobs = [(f,k,j) for f,k in [(0,0),(0,1),(0,2),(1,0),(1,1)]
            for j in range(5,n//2 if (f,k)==(0,2) else n-5)]
    with get_context('fork').Pool(workers) as pool:
        data = dict(zip(jobs,pool.imap(quotient_job,jobs,chunksize=4)))
    QUOTIENT = {}
    for f,k in [(0,0),(0,1),(0,2),(1,0),(1,1)]:
        stop = n//2 if (f,k)==(0,2) else n-5
        tab = [data[f,k,j] for j in range(5,stop)]
        if stop==n//2:
            tab += tab[::-1]
        QUOTIENT[f,k] = tab
    log('quotient guards',len(jobs))
    return [[max(row[l] for row in tab) for l in range(4)] for tab in QUOTIENT.values()]


def quotient_bound(f,k,r,s):
    # The reference Voronoi sector has every vertex at least START away.
    # Only full bins, expanded at both endpoints, are used.
    if k>2:
        r,s = s,r
        k = 4-k
    n = FRACTIONS
    q0 = (r.lower()/(r.lower()+s.upper())).max(R(5)/n)
    q1 = (r.upper()/(r.upper()+s.lower())).min(1-R(5)/n)
    a = max(5,math.floor(float(q0)*n)-1)
    c = min(n-5,math.ceil(float(q1)*n)+1)
    assert (a==5 or R(a)/n<q0) and (c==n-5 or R(c)/n>q1) and a<c
    return [R(max(col)) for col in zip(*QUOTIENT[f,k][a-5:c-5])]


def spatial_bounds(f,i,t,h):
    """Derivatives in the reference plane. Coarse boxes are refined before use."""
    x,y = ref_xy(i,t,h)
    X,B = as_jet(x,y)
    d = [(c[0,0]+c[1,0]*X+c[0,1]*B) for c in DIST]
    D = DEN[0,0]+DEN[2,0]*(X**2+B**2)
    q = [d[(k+1)%5]*d[(k+2)%5]*d[(k+3)%5] for k in range(5)]
    # Work with an expanded numerator to keep the linear part tight.
    cols = []
    for poly in NUM[f]:
        cols.append(sum(a*X**u*B**v for (u,v),a in poly.items())/D)
    u,v = cols
    own = norm([(w[0]-a).abs_lower() for w,a in zip(cols,Y[f][i])])
    other = min(norm([(w[0]-a).abs_lower() for w,a in zip(cols,tip)]).lower()
                for k,tip in enumerate(Y[f]) if k!=i)
    err = [ZERO]*4
    fee = [ZERO]*4
    rr = [t if k==i else norm([(x-a).abs_lower(),(y-c).abs_lower()]).lower().max(t.lower()).union(length([x-a,y-c]))
          for k,(a,c) in enumerate(V)]
    for k in range(5):
        vel = VELOCITY[f][k]
        if vel==0:
            continue
        a0,a1 = rr[k].lower(),rr[(k+1)%5].lower()
        m = a0.min(a1)
        Q = quotient_bound(f,k,rr[k],rr[(k+1)%5])
        # q=r/(r+s).  Dq has norm 1/(r+s)^2 by the unit edge
        # identity. Differentiate (r+s)q=r twice more. The Frobenius
        # norms of D^2 r,D^3 r are 1/r and sqrt(3)/r^2.
        inv = 1/(a0+a1).max(1)
        q1 = inv**2
        q2 = inv*(1/m+4*q1)
        q3 = inv*(R(3).sqrt()/m**2+3*q1*(1/a0+1/a1)+6*q2)
        A = [Q[0],Q[1]*q1,Q[2]*q1**2+Q[1]*q2,
             Q[3]*q1**3+3*Q[2]*q1*q2+Q[1]*q3]
        H = q[k]*d[k-1]/D
        T = [tensor(H,j) for j in range(4)]
        for j in range(4):
            err[j] += sum(math.comb(j,r)*T[r]*A[j-r] for r in range(j+1))
        q0,qA,qB,qC=[R(2).sqrt()*R(x) for x in FIT_ERR[FACES[f][k]]]
        A=[q0,qA*q1,qB*q1*q1+qA*q2,qC*q1**3+3*qB*q1*q2+qA*q3]
        for j in range(4):
            fee[j]+=sum(math.comb(j,r)*T[r]*A[j-r] for r in range(j+1))
    a,c,e,w = u[4],u[5],v[4],v[5]
    m,n = length([a+w,c-e]),length([a-w,c+e])
    small = (norm([(a+w).abs_lower(),(c-e).abs_lower()])-n if f else
             norm([(a-w).abs_lower(),(c+e).abs_lower()])-m)/2-err[1]
    large = (m+n)/2+err[1]
    bound = [norm([tensor(u,j),tensor(v,j)])+err[j] for j in (2,3)]
    return [small,large,*bound,own-err[0],other-err[0],err[0],fee]


def geometry_init():
    global DIST,DEN,NUM
    DIST,bs,_,DEN = p.weights()
    # Invariance under order-five rotation forces the cubic denominator
    # to be constant plus a multiple of x^2+y^2.
    assert all(v.contains(0) for k,v in DEN.items() if k not in [(0,0),(2,0),(0,2)])
    assert DEN[2,0].overlaps(DEN[0,2])
    NUM = [[p.p_add(*[p.p_scale(pt[j],w) for w,pt in zip(bs,face)])
            for j in range(2)] for face in Y]


def geometry_job(arg):
    f,i,side = arg
    todo = [(START,ONE/2,ZERO,PHI,0,False),(ONE/2,V[0][0],ZERO,PHI,0,True)]
    cnt = 0
    limits = [ZERO]*10
    while todo:
        a,c,l,r,depth,outer = todo.pop()
        if outer and a > ONE/2/(PHI-l).cos():
            continue
        t,h = a.union(c),l.union(r)*side
        ok = False
        if c-a < R('.12') and r-l < R('.25'):
            lo,hi,H,T,m,q,_,fee = spatial_bounds(f,i,t,h)
            ok = (lo > R('.12') and hi < R('.85') and q > CLAMP and
                  (not outer or m > CLAMP))
        if not ok:
            assert depth<25,(arg,a,c,l,r,lo,hi,H,T,m,q)
            if c-a > t.mid()*(r-l):
                z = (a+c)/2
                todo.extend([(a,z,l,r,depth+1,outer),(z,c,l,r,depth+1,outer)])
            else:
                z = (l+r)/2
                todo.extend([(a,c,l,z,depth+1,outer),(a,c,z,r,depth+1,outer)])
            continue
        cnt += 1
        for k,x in enumerate([1/lo,hi,H,T,1/q,1/m if outer else ZERO,*fee]):
            limits[k] = max(limits[k],x.upper())
    return [cnt,*map(upper,limits)]


SECTORS = [(f,i,s) for f in range(2) for i in range(3) for s in ([-1,1] if i else [-1])]


def radial(v):
    q = g.nu
    modes = [(q,0),(q,1),(2,0),(2*q-1,0),(2*q-1,1),(2*q-1,2),
             (q+1,0),(3*q-2,0),(2*q,0),(2*q,1),(7,0),(14,0),(25,0),(40,0)]
    u = [(v*a).exp()*v**j for a,j in modes]
    for j in range(62):
        y = -R('.164')*j
        sig = R('.164')*R('1.48')
        u.append((R('1.5')*y-((v-y)/sig)**2/2).exp())
    w = (1-v.exp())**5
    return [w*t for t in u]


def angular(h):
    x = h/PHI
    leg = [S([1]),x]
    for j in range(1,21):
        leg.append(((2*j+1)*x*leg[j]-j*leg[j-1])/(j+1))
    return [(1-x)/2,(1+x)/2]+[a-b for a,b in zip(leg,leg[2:])]


def trace_data(z,f):
    tr = z['trace']
    A0 = base.dyadic(tr[:4]).tolist()
    m = M([[0]*N,A0[0],A0[1]])
    u = M([A0[2]]*3)*R(3).rsqrt()
    cyc = M([[0,0,1],[1,0,0],[0,1,0]])
    par = M([[1,0,0],[0,-1,0],[0,0,(-1)**f]])
    F = M(g.faces[f])
    motion = [F*v for v in ([cyc*m,u,m] if not f else [M(3,N),m,u])]
    motion += [par*motion[2],par*motion[1]]
    coeff = [q.tolist() for q in motion]
    for j,name in enumerate(FACES[f]):
        if name=='8':
            continue
        key = name if name in ['12','24'] else '48'
        arm = M(g.frames[name])
        if j>2:
            arm = par*arm
        frame = arm*M(p.axes()[key]).transpose()
        for k in range(13 if key=='12' else 25):
            coeff.append((frame*base.dyadic(tr[z['ids_'+key][:,k]])).tolist())
    return motion,[M([q[l] for q in coeff]) for l in range(3)],M([A0[3]])


def design(z):
    global TR,POLY,RAD,TIP
    _,jets,slopes,_ = trial.tips(z)
    TR = [trace_data(z,f) for f in (0,1)]
    RAD = base.dyadic(z['radial'])
    POLY = [[base.dyadic(z[f'field_{f}_{l}'][:n]) for l,n in enumerate([36,30,576-24*f])]
            for f in range(2)]
    TIP = {}
    for f in range(2):
        for i in range(3):
            site = trial.exact_corner(g,z,jets,slopes,f,i)
            affine = site['affine'].tolist()
            affine = [M([TR[f][0][i].tolist()[l],affine[0][l*N:(l+1)*N],
                         affine[1][l*N:(l+1)*N]]) for l in range(3)]
            _,packets,speeds,_ = trial.fixed_blocks(z,site,0)
            assert all(R('.3')<s<R('.61') for s in speeds)
            rays = []
            for h in (0,1):
                j = (i-h)%5
                name = FACES[f][j]
                if name=='8':
                    rays.append([M(75,N) for _ in range(3)])
                    continue
                key = name if name in ('12','24') else '48'
                n = 13 if name=='12' else 25
                side = h^(j>2)^(name=='b')
                arms = [v for k,v,_,_ in site['arm'] if k==h]
                A = [base.dyadic(z['trace'][row[n+75*side:n+75*(side+1)]])
                     for row in z['ids_'+key]]
                rays.append([sum((a*v[l] for v,a in zip(arms,A)),M(75,N)) for l in range(3)])
            angles = list(range(20) if i else range(f,20,2))
            start = (0,750,2250)[i]+576-24*f
            direct = base.dyadic(z[f'field_{f}_2'][start:start+75*len(angles)])
            TIP[f,i] = affine,packets,speeds,rays,angles,direct


def ring_job(arg):
    """Subtract the continued outer expression BEFORE estimating the third jet."""
    f,i,j,k,count,nr,na,n=arg
    m=g.corners[f][i]
    l,r=[b.angle(g.sub(Y[f][s%5],Y[f][i])) if s is not None else pi*f
         for s in ([None,1] if not i else [i-1,i+1])[::1-2*f]]
    r=b.unwrap(l+1,r)
    assert R('.7')<r-l<R('2.2')
    l-=R('.065')
    r+=R('.065')
    angle=l+(r-l)*(2*k+1)/(2*na)
    w=(g.knots[-1]-CUT.log())/nr
    radius=CUT*((j+R('.5'))*w).exp()
    # Bound max distance directly by the cosine law at the two radial ends.
    H=max(norm([radius*(t.exp()-1),2*radius*(t/2).exp()*((r-l)/(4*na)).sin()])
          for t in (w/2,-w/2))
    B=H*R('1.25')
    u,v=m.u+radius*angle.cos(),m.v+radius*angle.sin()
    g.deg(n+1)
    (D,E),(W,G)=b.ring(f,i,7,u,v,B,n)
    A,e=b.rectbulk(f,u,v,B,n)
    for s,sg in [(0,1),(1,1),(1,-1),(2,1),(2,-1)]:
        if s==i and sg==1:
            continue
        a,z=b.corner(g.corners[f][s],u,v,sg,f,B,12)
        A=b.sumjet(A,a+[[ZERO]*(l+1) for l in range(13,n+1)])
        e+=z
    W[0][0]-=1
    Z0,er=b.guarded_product((W,G),(A,e))
    P0=b.sumjet(D,Z0)
    out=[]
    for a,c in IJ:
        val=b.mass(b.derivative(P0,a,c))(H/B)
        out.append((val+(E+er)*math.factorial(a+c)*10**(a+c))/B**(a+c))
    return [upper(max(t for ij,t in zip(IJ,out) if sum(ij)==m)) for m in range(4)]


def edge_job(arg):
    """All possible edge germs and masked derivatives in one pinned P9-A panel."""
    k,i=arg
    flint.ctx.threads=1
    a,c=b.nodes(k,i)
    needed=(c>R('.038') or k=='12') and a<1-R('.038') and k!='8'
    if k=='12':
        needed=a<1-R('.076')
    prof=k in ('48','8')
    clips={}
    curves=[]
    for rec in b.regular(k,i,36 if needed else 30):
        if needed:
            curves.append({key:[[t.p.coeffs(),t.e] for t in col[:2]] for key,col in rec.items()})
        if prof:
            for name,(u,v,y) in rec.items():
                X,F=map(b.derbox,[u,y])
                ends=[g.corners[1][2].v] if name=='8' else [pt[0] for pt in g.vertices(name)]
                n=16
                for j in range(n):
                    t=R(2*j+1-n,1)/(2*n)
                    dx=b.jet(X,t)
                    d=min((dx[0]-w).abs_lower() for w in ends)
                    if d<=R('1e-5') and any(abs(dx[0]-w)<R('1e-5') for w in ends):
                        continue
                    assert d>0
                    a0=list(map(mag,b.chain_1d(dx,b.jet(F,t))))
                    if not d>R('2e-5'):
                        a0=b.masked(a0,d)
                    clips[name]=[max(x,z) for x,z in zip(clips.get(name,[ZERO]*5),a0)]
    return g.compress([curves,clips])


def edge_jobs():
    for k in ('48','8','12','24'):
        for key,i in b.profile_jobs(k):
            a,c=b.nodes(k,i)
            # Endpoint speed in the longitudinal coordinate is < 1.
            if (k=='12' and a<R('.925') or
                k=='24' and c>R('.038') and a<R('.963') or
                k in ('48','8') and (k=='8' or c>R('9e-6')) and a<1-R('9e-6')):
                yield (k,i)

SCALE=R('3.22')
def edge_bank(workers):
    global EG
    EG={}
    peak={}
    with get_context('fork').Pool(workers) as pool:
        jobs=list(edge_jobs())
        for t,((k,i),raw) in enumerate(zip(jobs,pool.imap(edge_job,jobs))):
            curves,clips=g.decompress(raw)
            for name,r in clips.items():
                peak[name]=[max(x,z) for x,z in zip(peak.get(name,[ZERO]*5),r)]
            if curves:
                a,c=b.nodes(k,i)
                for name in curves[0]:
                    rec=[[(P(pol),e) for pol,e in val[name]] for val in curves]
                    EG.setdefault(name,[]).append(((a+c)/2,c-a,rec))
            if t%200==199:
                log('panels',t+1,len(jobs))
    t=P([0,1])
    smooth=t**6*(462+t*(-1980+t*(3465+t*(-3080+t*(1386-252*t)))))
    A,B=[[ONE]+list(map(max,b.slopes(w,h)[1:])) for w,h in
         [(smooth,R('.09')),((1-t**4)**6,R('.08'))]]
    weld=b.matmax(b.matmax(peak['a'],peak['b']),
                  g.add(b.product_norm(peak['2'],A),b.product_norm(peak['8'],B)))
    log('weld',list(map(upper,weld)))
    return list(map(upper,weld))


def secant(name):
    a,c=g.vertices(name)
    return [P([x,y-x]) for x,y in zip(a,c)]


def fit(name,n):
    # Fit the signed quotient in logit coordinates. Use even symmetry on 12.
    A=[]
    ch=secant(name)
    for j in range(n):
        z=((2*j+1)*pi/(2*n)).cos()
        q=1/(1+(-SCALE*z).exp())
        a=abs(2*q-1) if name=='12' else q
        for m,h,recs in EG[name]:
            if abs(a-m)<h*R('.50001'):
                break
        else:
            raise ArithmeticError((name,a))
        row=[]
        for l,(v,e) in enumerate(recs[0]):
            x=v((a-m)/h).mid()
            if name=='12' and l:
                row.append(ZERO)
            else:
                row.append((x-ch[l](q))/(q*(1-q)))
        A.append(row)
    C0=M([[((2*j+1)*i*pi/(2*n)).cos()*(1 if not i else 2)/n for j in range(n)]
          for i in range(n)])*M(A)
    T=[P([1]),P([0,1])]
    while len(T)<n:
        T.append(2*P([0,1])*T[-1]-T[-2])
    return [P([x.mid() for x in sum(u*y for i,(u,y) in enumerate(zip(T,row))
                                     if name!='12' or not i%2).coeffs()])
            for row in C0.transpose().tolist()]


def arc_check(job):
    name,i=job
    m,h,recs=EG[name][i]
    m,h=((1+m)/2,h/2) if name=='12' else (m,h)
    w=(m/(1-m)).log()
    if min(m,1-m)+h/2 < R('.0428'):
        return [0.]*4
    # Compare the local analytic polynomial with the fitted quotient times q(1-q).
    n=46
    g.deg(n)
    q=S([m,h])
    s=(q/(1-q)).log()/SCALE
    ch=secant(name)
    a=min(m,1-m)
    assert h/a<R('.13')
    L=R('.46')*a/h
    bound=(abs(w)-2*R('.54').log())/SCALE
    errors=[ZERO]*4
    for l,K in enumerate(ARCS[name]):
        big=2+P(list(map(abs,K.coeffs())))(bound)*4
        rem=big/L**n/(1-1/L)
        U=S([])
        for x in K.coeffs()[::-1]:
            U=U*s+x
        model=P((q*(1-q)*U).coeffs())+ch[l](P([m,h]))
        for rec in recs:
            v,e=rec[l]
            diff=v-model
            for j in range(4):
                cost=(P(list(map(abs,diff.coeffs())))(ONE/2)+
                      math.factorial(j)*2**j*(rem+e))/h**j
                errors[j]=max(errors[j],mag(cost))
                diff=diff.derivative()
    p0,p1,p2,p3=errors
    d=(a-h/2)*(1-a+h/2)
    q0=p0/d
    q1=(p1+q0)/d
    q2=(p2+2*q1+2*q0)/d
    q3=(p3+3*q2+6*q1)/d
    return list(map(upper,[q0,q1,q2,q3]))


def arc_test(workers,n):
    global ARCS
    ARCS={key:fit(key,n) for key in EG}
    global FIT_ERR
    FIT_ERR={}
    with get_context('fork').Pool(workers) as pool:
        for name in ARCS:
            results=pool.map(arc_check,[(name,j) for j in range(len(EG[name]))])
            FIT_ERR[name]=[max(row) for row in zip(*results)]
            log(name,'arc',n,FIT_ERR[name])

# Small vector kernels for python-flint 0.9.0. Compile into an automatically
# removed temporary directory. No binary or local data is part of the proof.
import ctypes as ct
import subprocess
import tempfile

KERNEL=r"""
#include <cassert>
#include <cmath>
#include <vector>
#include <algorithm>
using namespace std;
struct Ball;
using B=Ball*;
using L=long;
const L prec=224;
extern "C" {
void arb_init(B); void arb_clear(B); void arb_set(B,B);
void arb_zero(B); void arb_one(B); void arb_set_d(B,double);
void arb_add(B,B,B,L); void arb_sub(B,B,B,L); void arb_mul(B,B,B,L);
void arb_div(B,B,B,L); void arb_mul_si(B,B,L,L); void arb_neg(B,B);
void arb_log(B,B,L); void arb_exp(B,B,L); void arb_sin_cos(B,B,B,L);
void arb_sqrt(B,B,L); void arb_atan2(B,B,B,L); void arb_abs(B,B);
void arb_addmul(B,B,B,L); void arb_submul(B,B,B,L);
void arb_mul_2exp_si(B,B,L); void arb_get_mid_arb(B,B);
int arb_is_positive(B); int arb_is_finite(B);
double arf_get_d(void*,int);
}
struct Ball {
    L words[6];
    Ball(){arb_init(this);}
    ~Ball(){arb_clear(this);}
    Ball(const Ball&)=delete;
    void operator=(const Ball&)=delete;
    double dbl(){return arf_get_d(this,4);}
};
struct Mode {int r,s,t;};
extern "C" int polar(B results,B inputs,B data,B R,B T,Mode* I,
                     int n,int nr,int nt,int nm){
    // data = ax,ay, coefficient list. Inputs x0,y0, predicted w.
    vector<Ball> r(nr),c(nt),s(nt);
    Ball x,y,l,d,xx,yy,ax,ay,z,zz,v,q,dl,dd,f,p,den,a,b;
    Ball lp[4],tp[4];
    arb_one(lp);arb_one(tp);
    for(int j=0;j<n;j++){
        B out=results+4*j, in=inputs+3*j;
        arb_set(&v,in+2);
        for(int iter=0;iter<3;iter++){
            arb_set(&x,in); arb_submul(&x,data,&v,prec);
            arb_set(&y,in+1); arb_submul(&y,data+1,&v,prec);
            if(!arb_is_positive(&x))return 1;
            arb_mul(&q,&x,&x,prec);arb_addmul(&q,&y,&y,prec);
            arb_log(&l,&q,prec);arb_mul_2exp_si(&l,&l,-1);
            arb_atan2(&d,&y,&x,prec);
            for(int i=1;i<4;i++){
                arb_mul(lp+i,lp+i-1,&l,prec);arb_mul(tp+i,tp+i-1,&d,prec);
            }
            for(int i=0;i<nr;i++){
                arb_mul(&z,&l,R+i,prec);arb_exp(&r[i],&z,prec);
            }
            for(int i=0;i<nt;i++){
                arb_mul(&z,&d,T+i,prec);arb_sin_cos(&s[i],&c[i],&z,prec);
            }
            arb_zero(&f);arb_zero(&dl);arb_zero(&dd);
            for(int i=0;i<nm;i++){
                int h=I[i].r,k=I[i].s/2,odd=I[i].s%2;
                int u=I[i].t/4,g=I[i].t%4;
                B trig=odd?&s[k]:&c[k];
                arb_mul(&a,data+2+i,&r[h],prec);
                if(u)arb_mul(&a,&a,lp+u,prec);
                if(g)arb_mul(&a,&a,tp+g,prec);
                arb_mul(&z,&a,trig,prec);
                arb_add(&f,&f,&z,prec);
                if(iter==2)continue;
                arb_addmul(&dl,&z,R+h,prec);
                arb_mul(&b,&a,T+k,prec);
                if(odd)arb_addmul(&dd,&b,&c[k],prec);
                else arb_submul(&dd,&b,&s[k],prec);
                if(u){
                    arb_mul(&z,data+2+i,&r[h],prec);arb_mul(&z,&z,trig,prec);
                    arb_mul(&z,&z,lp+u-1,prec);arb_mul(&z,&z,tp+g,prec);
                    arb_mul_si(&z,&z,u,prec);arb_add(&dl,&dl,&z,prec);
                }
                if(g){
                    arb_mul(&z,data+2+i,&r[h],prec);arb_mul(&z,&z,trig,prec);
                    arb_mul(&z,&z,lp+u,prec);arb_mul(&z,&z,tp+g-1,prec);
                    arb_mul_si(&z,&z,g,prec);arb_add(&dd,&dd,&z,prec);
                }
            }
            arb_sub(&f,&f,&v,prec);
            if(iter==2)break;
            arb_mul(&a,&x,data,prec);arb_addmul(&a,&y,data+1,prec);
            arb_mul(&b,&x,data+1,prec);arb_submul(&b,&y,data,prec);
            arb_set(&den,&q);
            arb_addmul(&den,&a,&dl,prec);arb_addmul(&den,&b,&dd,prec);
            arb_mul(&f,&f,&q,prec);arb_div(&f,&f,&den,prec);
            arb_add(&v,&v,&f,prec);arb_get_mid_arb(&v,&v);
        }
        if(!arb_is_finite(&f))return 2;
        arb_set(out,&l);arb_set(out+1,&d);arb_set(out+2,&v);arb_set(out+3,&f);
    }
    return 0;
}
"""

def ptr(a):
    assert type(a) in (Z,M) and type(a).__basicsize__==56
    address,m,n,stride=(ct.c_long*4).from_address(id(a)+24)
    assert (m,n,stride)==(a.nrows(),a.ncols(),a.ncols()) and address
    return ct.c_void_p(address)


def native():
    global K
    assert flint.__FLINT_VERSION__=='3.6.0' and R.__basicsize__==72
    folder=Path(flint.__file__).resolve().parent
    lib,=(folder/'.dylibs').glob('libflint.*.dylib')
    ct.CDLL(str(lib),mode=ct.RTLD_GLOBAL)
    with tempfile.TemporaryDirectory() as path:
        path=Path(path)/'bulk.dylib'
        subprocess.run(['clang++','-O3','-std=c++17','-dynamiclib','-undefined','dynamic_lookup',
                        '-x','c++','-','-o',str(path)],input=KERNEL.encode(),check=True)
        K=ct.CDLL(str(path))


@lru_cache(None)
def parameters(m):
    a=sorted({tuple(k[:2]) for k,v in m.W.data})
    c=sorted({tuple(k[4:6]) for k,v in m.W.data})
    I=[];coeff=[m.ax,m.ay]
    for key,v in m.W.data:
        x,y,p,q,u,w,j=key
        assert 0<=p<=3 and 0<=q<=3 and j in (0,1)
        I.append([a.index((x,y)),2*c.index((u,w))+j,4*p+q])
        coeff.append(v)
    rr,tt=[M([[R(x)+y*g.nu for x,y in z]]) for z in [a,c]]
    return M([coeff]),rr,tt,np.array(I,dtype=np.int32)


def polar_grid(m,X,Y,W):
    coeff,A,T,I=parameters(m)
    count=len(X)
    V0=M(list(zip(X,Y,W,strict=True)))
    out=M(count,4)
    assert K.polar(ptr(out),ptr(V0),ptr(coeff),ptr(A),ptr(T),ct.c_void_p(I.ctypes.data),
                   count,A.ncols(),T.ncols(),len(I))==0
    s,t,v,e=out.transpose().tolist()
    assert max(map(mag,e))<R('1e-42'),max(map(mag,e))
    return s,t,v

@lru_cache(None)
def cheb(n):
    xi=[(2*j+1)*pi/(2*n) for j in range(n)]
    x=[t.cos() for t in xi]
    D=M([[(j*t).cos()*(1 if not j else 2)/n for t in xi] for j in range(n)])
    return x,D


def chart_seed(m,X,Y,n,k):
    # This is only a starting value. polar_grid verifies the scalar
    # residual on the entire tensor grid independently.
    dim=28
    def basis(n):
        a=np.cos(np.pi*(np.arange(n)+.5)[:,None]*np.arange(dim)/n)
        b=a.T*(2/n)
        b[0]*=.5
        return a,b
    A,B=basis(n)
    C,D=basis(k)
    E,F=basis(dim)
    def get(q):
        return (E@B@np.array([float(x) for x in q]).reshape(n,k)@D.T@E.T).ravel()
    x0,y0=get(X),get(Y)
    w=0.
    data,r,t,v=parameters(m)
    coeff=np.array([float(x) for x in data.entries()[2:]])
    a=np.array([float(x) for x in r.entries()])[:,None]
    c=np.array([float(x) for x in t.entries()])[:,None]
    i,j,l=v.T
    H=np.zeros((4*len(a),8*len(c)))
    H[4*i+l//4,4*j+l%4]=coeff
    for _ in range(14):
        z=x0-float(m.ax)*w+1j*(y0-float(m.ay)*w)
        u,h=np.log(np.abs(z)),np.angle(z)
        r=np.exp(a*u)
        t=np.exp(1j*c*h)
        def powers(q,p):
            return (q[:,None,:]*np.array([1+0*p,p,p**2,p**3])[None,:,:]).reshape(-1,p.size)
        rt=powers(r,u)
        ht=powers(np.stack([t.real,t.imag],axis=1).reshape(-1,h.size),h)
        w=np.sum(rt*(H@ht),axis=0)
    return (A@F@w.reshape(dim,dim)@F.T@C.T).ravel().tolist()


def arc_point(f,i,h,t):
    x,y=ref_xy(i,t,h)
    W=[q[0,0]+q[1,0]*x+q[0,1]*y for q in DIST]
    L=[(((x-u)**2+(y-v)**2).log()/2) if j!=i else t.log() for j,(u,v) in enumerate(V)]
    U=[ZERO,ZERO]
    for j,key in enumerate(FACES[f]):
        a=W[(j+1)%5]*W[(j+2)%5]*W[(j+3)%5]
        if key=='8':
            U[1]+=a*Y[f][j][1]
            continue
        z=(L[j]-L[(j+1)%5])/SCALE
        if (key=='b')^(j>2):
            z=-z
        for l,w in enumerate(ARCS[key]):
            U[l]+=a*(Y[f][j][l]+W[j-1]*w(z)*(-1 if l and j>2 else 1))
    D=DEN[0,0]+DEN[2,0]*(x*x+y*y)
    return [x,y,*L,U[0]/D,U[1]/D]


@lru_cache(None)
def cut_fit(f,i,side,mark,n=22):
    x,C0=cheb(n)
    roots=[]
    for h in x:
        h=(h+1)*side*PHI/2
        t=R(2)*R(mark)
        def defect(t):
            u,v=arc_point(f,i,h,t)[-2:]
            return norm([u-Y[f][i][0],v-Y[f][i][1]])-R(mark)
        for _ in range(6):
            t=(t-defect(t)*R('1e-10')/(defect(t+R('1e-10'))-defect(t))).mid()
        assert abs(defect(t))<R('1e-18')
        roots.append([t])
    return [v.mid() for v in (C0*M(roots)).entries()]


def series_val(co,x):
    a,b=ZERO,ZERO
    for v in co[::-1]:
        a,b=2*x*a-b+v,a
    return a-b*x


def radial_range(site,k,x):
    f,i,side=site
    h=side*PHI*(1+x)/2
    if k==3:
        return h,R('.34'),ONE/2/(PHI-h*side).cos()
    if not k:
        return h,series_val(cut_fit(*site,'.03096'),x),R('.17')
    t=series_val(cut_fit(*site,'.14'),x)
    return (h,R('.17'),t+R('1e-7')) if k==1 else (h,t-R('1e-7'),ONE/2)


class Grid:
    def __init__(self,n,k):
        self.n,self.k=n,k
        self.x,self.A=cheb(n)
        self.y,self.B=cheb(k)

    def coeff(self,vals):
        return self.A*M(self.n,self.k,vals)*self.B.transpose()

    def grid(self,site,j):
        f,i,side=site
        L=[radial_range(site,j,h) for h in self.y]
        for r in self.x:
            for h,a,b0 in L:
                t=a+(b0-a)*(1+r)/2
                yield [t,h,*arc_point(f,i,h,t)]

    def solve(self,site,j):
        Q=list(zip(*self.grid(site,j)))
        A=[self.coeff(v) for v in Q]
        U,T=Q[-2:]
        f=site[0]
        tiles=[]
        for idx,sg in ((0,1),(1,1),(1,-1),(2,1),(2,-1)):
            m=g.corners[f][idx]
            x=[m.xu*(u-m.u)+m.xv*(sg*v-m.v) for u,v in zip(U,T)]
            y=[m.yu*(u-m.u)+m.yv*(sg*v-m.v) for u,v in zip(U,T)]
            w=chart_seed(m,x,y,self.n,self.k)
            s,t,val=polar_grid(m,x,y,w)
            tiles.append([self.coeff(r) for r in (s,t,val)])
        # Outer bivariate polynomial at the enclosed positions.
        q=g.spec[f]
        xn=[(v-R(q['u_mid']))/R(q['u_rad']) for v in U]
        yn=[v/R(q['v_rad']) for v in T]
        G=g.rect[f][0].C
        def powers(q,n):
            r=[ONE,q]
            for _ in range(2,n):
                r.append(r[-1]*q)
            return r
        ax=M([powers(x,G.nrows()) for x in xn])*G
        val=[dots(r,powers(y,len(r))) for r,y in zip(ax.tolist(),yn)]
        return A,tiles,self.coeff(val)

# A posteriori interpolation proof. The auxiliary quantities are FINITE
# polynomials. Bound defects of their entire defining equations, not the
# interpolation error of an unknown analytic continuation.
INNER=R('.035')
CORNERS=((0,1),(1,1),(1,-1),(2,1),(2,-1))


def coeffabs(X):
    return M(X.nrows(),X.ncols(),list(map(mag,X.entries())))


def absnorm(X):
    return sum(map(mag,X.entries()))


def weights(n,a):
    return M([[v] for v in [(a*j).cosh() for j in range(n)]])


def polar_bound(m,s,u,t,v,grad=False):
    # s and t are constant log and angle; u and v bound their oscillations.
    x,y=abs(s)+u,abs(t)+v
    r=s+u
    assert y<20 and x<20
    return sum(w*((a-int(grad))*r+k*v).exp()*(x+int(grad))**i*(y+int(grad))**j
               *(1 if not grad else a+k+i+j) for a,i,j,w,k in m.W.major)


def interpolation_error(site,j,data):
    Q,T,H=data
    f,i,side=site
    n,k=Q[0].nrows(),Q[0].ncols()
    assert n+k<=430
    assert all(absnorm(q-q.mid())<R('1e-49') for q in Q+sum(T,[])+[H])
    s=INNER
    allq=Q+sum(T,[])+[H]
    norms=[coeffabs(q) for q in allq]
    # Evaluate weighted coefficient norms using the short direction first.
    costs=[ZERO]*5
    for axis,(a,b0) in enumerate([(n,k),(k,n)]):
        mtx=weights(b0,2*s)
        X=M([((q if not axis else q.transpose())*mtx).entries() for q in norms])
        best=[R('1e90')]*5
        for depth in range(70,171,4):
            t=R(depth)/a
            U=(X*weights(a,t)).entries()
            r,h,x,y,*L=U[:9]
            if max(U)>16: continue
            # 1. x,y and t (including the secant on the fan).
            # 2. exp(2 log r_j) = (x-a)^2 + (y-b)^2.
            # 3. D*Y = Wachspress numerator.
            e=R(8)*(-(t-s)*a).exp()/((1-(-(t-s)).exp())*(1-(-s).exp()))
            Z0=[(5+r)*(2*h).exp(),(2*max(L)).exp()+2*(1+x+y)**2]
            w=1+2*(x+y)
            alc=ZERO
            for z,name in enumerate(FACES[f]):
                if name=='8':continue
                c=(L[z]+L[(z+1)%5])/SCALE
                alc+=sum(P(list(map(abs,q.coeffs())))(c) for q in ARCS[name])
            Z0.append((10+alc)*w**4+20*max(U[9:11])*w**3)
            # 4. x0-ax*w = exp(log r)*cos(theta), likewise y;
            # w = sum of locked polar modes.
            e0=ZERO
            for p0,((ix,sg),tr) in enumerate(zip(CORNERS,T)):
                m=g.corners[f][ix]
                l,h,v=U[11+3*p0:14+3*p0]
                l0,h0=[y[0,0] for y in tr[:2]]
                z=polar_bound(m,l0,l-mag(l0),h0,h-mag(h0))
                e0=e0.max((l+h).exp()+z+10*(v+U[9]+U[10]+1))
            Z0.append(e0)
            # 5. Bivariate bulk polynomial.
            a0,c0=g.spec[f],g.rect[f][0]
            m=R(a0['u_mid'])
            u=(U[9]-mag(Q[9][0,0])+abs(Q[9][0,0]-m))/a0['u_rad']
            v=U[10]/a0['v_rad']
            Z0.append(U[-1]+P([P(list(map(abs,q.coeffs())))(v) for q in c0.rows])(u))
            best=[min(x,mag(e*y)) for x,y in zip(best,Z0)]
        costs=g.add(costs,best)
    # Nodal residuals, including scalar Newton and DCT rounding.
    return [mag(x+4*n*k*(s*(n+k)).exp()*R('1e-42' if i==3 else '1e-53'))
            for i,x in enumerate(costs)]

# Real Chebyshev models. Exact 2D Laurent convolution with a guard band.
KERNEL+=r"""
extern "C" {
L* _fmpz_vec_init(L);
void _fmpz_vec_clear(L*,L);
void _fmpz_poly_mul(L*,L*,L,L*,L);
void fmpz_set(L*,L*);
void fmpz_add(L*,L*,L*);
void fmpz_abs(L*,L*);
void fmpz_mul_2exp(L*,L*,L);
void fmpz_tdiv_q_2exp(L*,L*,L);
void arb_set_fmpz(B,L*);
int arf_get_fmpz(L*,void*,int);
void arb_mat_mul(void*,void*,void*,L);
}
extern "C" int product(B out,B error,B X,B Y,L m,L n,L prec1){
    L h=4*n-3, N=2*(m-1)*h+2*n-1, center=(N-1)/2;
    L *a=_fmpz_vec_init(N),*b=_fmpz_vec_init(N),*c=_fmpz_vec_init(2*N+2);
    Ball u;
    for(int k=0;k<2;k++){
        L* p=k?b:a;
        B t=k?Y:X;
        for(L i=0;i<m;i++)for(L j=0;j<n;j++){
            arb_mul_2exp_si(&u,t+i*n+j,prec1-int(i!=0)-int(j!=0));
            if(!arb_is_finite(&u))return 1;
            L* q=p+center+i*h+j;
            arf_get_fmpz(q,&u,0);
            if(j)fmpz_set(q-2*j,q);
            if(i)fmpz_set(q-2*i*h,q);
            if(i&&j)fmpz_set(q-2*i*h-2*j,q);
        }
    }
    L am=N,bm=N;
    while(am&&a[am-1]==0)am--;
    while(bm&&b[bm-1]==0)bm--;
    if(am&&bm){
        if(am>=bm)_fmpz_poly_mul(c,a,am,b,bm);
        else _fmpz_poly_mul(c,b,bm,a,am);
    }
    L* total=c+2*N,*tmp=total+1;
    for(L i=0;i<=2*m-2;i++)for(L j=0;j<=2*n-2;j++){
        L* q=c+2*center+i*h+j;
        if(!*q)continue;
        fmpz_mul_2exp(q,q,int(i!=0)+int(j!=0));
        if(i<m&&j<n){
            B v=out+i*n+j;
            fmpz_tdiv_q_2exp(q,q,prec1);
            arb_set_fmpz(v,q);arb_mul_2exp_si(v,v,-prec1);
        }else{
            fmpz_abs(tmp,q);fmpz_add(total,total,tmp);
        }
    }
    arb_set_fmpz(error,total);arb_mul_2exp_si(error,error,-2*prec1);
    _fmpz_vec_clear(a,N);_fmpz_vec_clear(b,N);_fmpz_vec_clear(c,2*N+2);
    return 0;
}
"""

REAL_BITS=101


def matrix(n,k,x=0):
    A=M(n,k)
    A[0,0]=x
    return A


def size(A):
    return A.nrows(),A.ncols()


class Model:
    """The real error is in C0, derivatives are made separately before truncation."""
    __slots__='P','e','r'
    def __init__(self,P,e=ZERO):
        self.P=P.mid()
        # Discarded coefficient radii are always paid in l1.
        self.e=mag(e+absnorm(P-self.P))
        self.r=absnorm(self.P)

    def __add__(self,Q):
        if not isinstance(Q,Model):
            return Model(self.P+matrix(*size(self.P),Q),self.e)
        return Model(self.P+Q.P,self.e+Q.e)
    __radd__=__add__

    def __neg__(self):return Model(-self.P,self.e)
    def __sub__(self,Q):return self+(-Q)
    def __rsub__(self,Q):return (-self)+Q

    def __mul__(self,Q):
        if not isinstance(Q,Model):
            return Model(self.P*Q,self.e*abs(Q))
        n,k=size(self.P)
        assert size(Q.P)==(n,k)
        r,z=M(n,k),M(1,1)
        assert K.product(ptr(r),ptr(z),ptr(self.P),ptr(Q.P),n,k,REAL_BITS)==0
        loss=4*n*k*R((1,-REAL_BITS))
        return Model(r,z[0,0]+loss+(self.e+loss)*(Q.r+Q.e)+(Q.e+loss)*(self.r+loss))

    __rmul__=__mul__

    def __pow__(self,n):
        assert n>=1
        if n==1:return self
        q=self**(n//2)
        return q*q if n%2==0 else q*q*self

    def sup(self):
        return mag(self.r+self.e)

    def values(self):
        n,k=size(self.P)
        return to_grid(n)*self.P*to_grid(k).transpose()

    def inverse(self,root=False):
        n,k=size(self.P)
        vals=self.values()
        W=Grid(n,k)
        C=Model(W.coeff([(v.rsqrt() if root else 1/v).mid() for v in vals.entries()]).mid())
        m=(1-self*(C*C if root else C)).sup()
        assert m<R('.01'),(m,self.r,self.e)
        if root:
            # Positive at one point and nowhere zero by the residual test.
            assert sum(C.P.entries())>0
        return Model(C.P,C.r*m/(1-m))


@lru_cache(None)
def to_grid(n):
    return M([[((2*j+1)*pi*l/(2*n)).cos() for l in range(n)] for j in range(n)])


@lru_cache(None)
def diff(n):
    return M([[(1 if i==0 else 2)*j if j>i and (j-i)%2 else 0 for j in range(n)]
              for i in range(n)])


def partial(A,i,j):
    for _ in range(i):
        A=diff(A.nrows())*A
    for _ in range(j):
        A=A*diff(A.ncols()).transpose()
    return A


def reduce_degree(A,n,k):
    return Model(M([r[:k] for r in A.tolist()[:n]]),
                 sum(mag(x) for i,row in enumerate(A.tolist()) for j,x in enumerate(row) if i>=n or j>=k))

def jet_poly(A,n,k,d=3):
    return [reduce_degree(partial(A,i,j),n,k) for i,j in p.indices(d)]


@lru_cache(None)
def rules(j):
    a,b=IJ[j]
    return [(IJ.index((x,y)),IJ.index((a-x,b-y)),math.comb(a,x)*math.comb(b,y))
            for x in range(a+1) for y in range(b+1)]


def jprod(A,B):
    return [sum(A[u]*B[v]*c for u,v,c in rules(i)) for i in range(min(len(A),len(B)))]


def jdiff(A,k):
    return [A[IJ.index((a+1-k,b+k))] for a,b in p.indices(sum(IJ[len(A)-1])-1)]


def jsub(A,B):
    return [x-y for x,y in zip(A,B)]


def jinv(A):
    r=[A[0].inverse()]
    for j in range(1,len(A)):
        r.append(-r[0]*sum(A[u]*r[v]*c for u,v,c in rules(j) if u))
    return r


def first_map(U,V):
    a,b=jdiff(U,0),jdiff(U,1)
    c,d=jdiff(V,0),jdiff(V,1)
    det=jsub(jprod(a,d),jprod(b,c))
    iv=jinv(det)
    T=[jprod(q,iv) for q in (d,[-x for x in c],[-x for x in b],a)]
    return [T[:2],T[2:]],det[0]


def differential(A,k,T):
    return [x+y for x,y in zip(jprod(T[k][0],jdiff(A,0)),jprod(T[k][1],jdiff(A,1)))]


def pullback(T,B):
    # Coefficient of each reference derivative after applying a word
    # of physical derivatives to B times the reference function.
    rows=[{(0,0):B}]
    for i,j in IJ[1:]:
        k=int(j>0)
        pred=rows[IJ.index((i+k-1,j-k))]
        terms={}
        for (a,c),q in pred.items():
            for ix,w in [((a,c),differential(q,k,T)),
                         ((a+1,c),jprod(T[k][0],q[:-sum(IJ[len(q)-1])-1])),
                         ((a,c+1),jprod(T[k][1],q[:-sum(IJ[len(q)-1])-1]))]:
                if ix in terms:
                    w=[x+y for x,y in zip(w,terms[ix])]
                terms[ix]=w
        rows.append(terms)
    return [{IJ.index(idx):v[0] for idx,v in q.items()} for q in rows]


def strong_models(H):
    # Apply the two physical derivatives with dual jets.
    h=[H[1:3],H[3:6],H[6:]]
    u,v=h[0]
    w=(1+u*u+v*v).inverse(True)
    a,b,c=w-u*u*w**3,-u*v*w**3,w-v*v*w**3
    A=[[a,b],[b,c]]
    L=h[1]
    q=[L[0]*u+L[1]*v,L[1]*u+L[2]*v]
    T=q[0]*u+q[1]*v
    G=3*w**5*T-w**3*(L[0]+L[2])
    B=[P*G-2*w**3*Q for P,Q in zip((u,v),q)]
    def coef(k):
        if k is None:
            dA,dB=None,None
        else:
            dw=-q[k]*w**3
            du,dv=L[k:k+2]
            dl=h[2][k:k+3]
            dq=[dl[0]*u+L[0]*du+dl[1]*v+L[1]*dv,
                dl[1]*u+L[1]*du+dl[2]*v+L[2]*dv]
            dT=dq[0]*u+q[0]*du+dq[1]*v+q[1]*dv
            dG=15*w**4*dw*T+3*w**5*dT-3*w**2*dw*(L[0]+L[2])-w**3*(dl[0]+dl[2])
            dB=[d*G+P*dG-6*w**2*dw*Q-2*w**3*z for d,P,Q,z in zip((du,dv),(u,v),q,dq)]
            c3=3*w**2*dw
            da=dw-2*u*du*w**3-u*u*c3
            db=-(du*v+u*dv)*w**3-u*v*c3
            dc=dw-2*v*dv*w**3-v*v*c3
            dA=[[da,db],[db,dc]]
        out=[]
        for m,pk in enumerate([u,v,-1]):
            r={}
            if k is None:
                r[1],r[2]=pk*B[0],pk*B[1]
                r[3],r[4],r[5]=pk*a,pk*(2*b),pk*c
            else:
                dp=L[m+k] if m!=2 else 0
                r[1],r[2]=dp*B[0]+pk*dB[0],dp*B[1]+pk*dB[1]
                r[3],r[4],r[5]=dp*a+pk*da,2*(dp*b+pk*db),dp*c+pk*dc
            if m!=2:
                for j in range(2):
                    for i in range(2):
                        e=L[m+i]*A[i][j] if k is None else dl[m+i]*A[i][j]+L[m+i]*dA[i][j]
                        r[1+j]+=2*e
            out.append(r)
        return out
    rows=[coef(k) for k in [None,0,1]]
    for k in (0,1):
        for m in range(3):
            for a,x in rows[0][m].items():
                q=a+sum(IJ[a])+1+k
                r=rows[k+1][m]
                r[q]=x+r.get(q,0)
    return rows


def oper(site,j,data,n,k):
    f,i,_=site
    Q,tiles,H=data
    U,V=Q[-2:]
    for (ix,sg),tr in zip(CORNERS,tiles):
        m=g.corners[f][ix]
        S0=matrix(*size(U),m.h-m.gu*m.u-m.gv*m.v)
        H+=(S0+U*m.gu+V*(sg*m.gv)+tr[2]*m.ic)*(sg if f else 1)
    A,B,C=[jet_poly(q,n,k) for q in (U,V,H)]
    T,det=first_map(A,B)
    physical=[C]
    for a,b0 in IJ[1:]:
        q=int(b0>0)
        physical.append(differential(physical[IJ.index((a+q-1,b0-q))],q,T))
    h=[x[0] for x in physical]
    jac=det*(side_sign(site))
    # Numerator fields are multiplied by the common denominator D.
    x,y=[jet_poly(q,n,k) for q in Q[2:4]]
    den=[(a+b)*DEN[2,0] for a,b in zip(jprod(x,x),jprod(y,y))]
    den[0]+=DEN[0,0]
    P=pullback(T,jinv(den))
    J=strong_models(h)
    u,v=A[0]-Y[f][i][0],B[0]-Y[f][i][1]
    near=j<2
    d=(u*u+v*v).inverse(True) if near else Model(matrix(n,k,1/CLAMP))
    area=jac*2
    scale=(area*d).inverse(True)
    q=(area*d)*scale
    w=[q*d*d,q*d,q,q*d.inverse()]
    Z0=[]
    for m,t in enumerate(P):
        W=w[sum(IJ[m])]*R(MUL[m]).sqrt()
        z={i:b*W for i,b in t.items()}
        if near and m<3:
            if not m:
                z[10],z[11],z[12]=-W,-W*u,-W*v
            else:
                z[m+10]=-W
        Z0.append(z)
    F0=[]
    for l,row in enumerate(J):
        W=q if not l else w[-1]
        r={}
        for m,block in enumerate(row):
            for t,c in block.items():
                for o,val in P[t].items():
                    ix=m*10+o
                    r[ix]=c*val+r.get(ix,0)
        r={o:W*x for o,x in r.items()}
        if not l and not f:r[30]=-W
        F0.append(r)
    return Z0,F0


def side_sign(site):
    return (2*site[0]-1)*site[2]

KERNEL+=r"""
extern "C" {
void arb_get_rad_arb(B,B); int arb_lt(B,B);
void fmpz_mul(L*,L*,L*); void fmpz_addmul(L*,L*,L*); void fmpz_sub(L*,L*,L*);
L fmpz_bits(L*);
}
int fixed1(L* out,B x,int d,int lim,int e){
    Ball z,q,h;
    if(!arb_is_finite(x))return 1;
    arb_get_rad_arb(&z,x);arb_one(&q);arb_mul_2exp_si(&q,&q,-e);
    if(!arb_lt(&z,&q))return 2;
    arb_mul_2exp_si(&h,x,d);
    arf_get_fmpz(out,&h,0);
    return fmpz_bits(out)>lim?3:0;
}
extern "C" int integer(L* out,B A,L n,int d,int lim,int e){
    for(L i=0;i<n;i++)if(int s=fixed1(out+i,A+i,d,lim,e))return s;
    return 0;
}
extern "C" int shift(L* a,L n,int b,int lim){
    for(L i=0;i<n;i++){
        fmpz_tdiv_q_2exp(a+i,a+i,b);
        if(fmpz_bits(a+i)>lim)return 1;
    }
    return 0;
}
extern "C" int mono(L* out,B A,int n,int deg,int parity,int d){
    Ball x[55],y[55],t;
    arb_one(x); arb_one(y);
    for(int k=0;k<n;k++){
        B a=A+3*k;
        for(int j=1;j<=deg;j++){
            arb_mul(x+j,x+j-1,a,prec); arb_mul(y+j,y+j-1,a+1,prec);
        }
        for(int j=0;j<=deg;j++)for(int l=parity;l<=j;l+=2){
            arb_mul(&t,x+j-l,y+l,prec); arb_mul(&t,&t,a+2,prec);
            if(int r=fixed1(out++,&t,d,191,d))return r;
        }
    }
    return 0;
}
extern "C" int wave(L* out,B A,int n,int nfreq,int d){
    // Table of the angular/phase factors exp(i k v) sinh(k*(alpha-theta)).
    Ball x,y,c,s,xx,yy,z,t,a,b,p,q;
    for(int l=0;l<n;l++){
        B f=A+5*l;
        arb_sin_cos(&s,&c,f,prec);
        arb_exp(&p,f+1,prec);arb_exp(&q,f+4,prec);
        arb_one(&x);arb_zero(&y);arb_one(&a);arb_one(&b);
        for(int j=0;j<nfreq;j++){
            if(j){
                arb_mul(&xx,&x,&c,prec); arb_submul(&xx,&y,&s,prec);
                arb_mul(&yy,&x,&s,prec); arb_addmul(&yy,&y,&c,prec);
                arb_set(&x,&xx);arb_set(&y,&yy);
                if(j%32==0){
                    arb_mul_si(&z,f,j,prec);arb_sin_cos(&y,&x,&z,prec);
                }
                arb_mul(&a,&a,&p,prec);arb_mul(&b,&b,&q,prec);
                arb_sub(&z,&a,&b,prec);arb_mul_2exp_si(&z,&z,-1);
                arb_mul(&z,&z,f+2,prec);
            }else arb_set(&z,f+3);
            arb_mul(&t,&x,&z,prec);
            if(int r=fixed1(out++,&t,d,191,d))return r;
            arb_mul(&t,&y,&z,prec);
            if(int r=fixed1(out++,&t,d,191,d))return r;
        }
    }
    return 0;
}
extern "C" void permute(L* out,L* x,L m,L n,L k){
    for(L i=0;i<m;i++)for(L j=0;j<n;j++)for(L l=0;l<k;l++)
        fmpz_set(out+(j*m+i)*k+l,x+(i*n+j)*k+l);
}
extern "C" void rowpeak(L* out,L* x,L m,L n){
    for(L i=0;i<m;i++)for(L j=0;j<n;j++)
        fmpz_addmul(out+i,x+i*n+j,x+i*n+j);
}
"""

def fixed(A,d,lim=191,e=None):
    Z0=Z(*size(A))
    check=K.integer(ptr(Z0),ptr(A),A.nrows()*A.ncols(),d,lim,e if e is not None else d)
    assert check==0,(check,d,lim,max(float(mag(x)) for x in A.entries()),max(float(x.rad()) for x in A.entries()))
    return Z0


def shrink(A,d,lim=191):
    assert 0<=d<=400 and K.shift(ptr(A),A.nrows()*A.ncols(),d,lim)==0
    return A


def perm(A,m,n):
    a,c=size(A)
    assert a*c%(m*n)==0
    k=a*c//(m*n)
    U=Z(n,m*k)
    K.permute(ptr(U),ptr(A),m,n,k)
    return U


def monomial_bank():
    # Recurrence in the normalized Cartesian monomial basis.
    orig=p.ORDER,p.POW,p.UNIT,p.BAND
    p.ORDER,p.POW,p.UNIT,p.BAND=46,p.indices(46),ONE,R('.05')
    try:
        with np.load(trial.DESIGN,allow_pickle=False) as z:
            rec,peak=p.recurrence(z)
    finally:
        p.ORDER,p.POW,p.UNIT,p.BAND=orig
    global MONO
    MONO={}
    for f in (0,1):
        for l,deg in enumerate((10,10,46)):
            parity=[0,1,f][l]
            q=M([rec[parity][u][:POLY[f][l].nrows()] for u,ij in enumerate(p.indices(deg)) if ij[1]%2==parity])
            a=q*POLY[f][l]
            log('monomial coefficients',f,l,float(base.sym_upper(a)))
            assert max(map(mag,a.entries()))<10**19
            MONO[f,l]=fixed(a,125)


def direct_packet():
    global PHASE
    # k step 1/16, analytic strip width 1.2. Shift the exponential
    # little by little between the two integer factors.
    n=16*72
    A=[]
    for j in range(n+1):
        k=R(j)/16
        z=C(0,k)
        sig=R('.23')
        a=sig*(2/pi).sqrt()/16/(1 if j else 2)*((sig*(z-R('1.5')))**2/2).exp()
        if j:
            a*=(alpha*k).exp()/(alpha*k).sinh()
        v=((z-R('1.5'))*R('3.2')).exp()*a
        w=((z-R('1.5'))*R('.155')).exp()
        row=[]
        for _ in range(119):
            row.append(v); v*=w
        A.append([t.real for t in row]);A.append([-t.imag for t in row])
    PHASE=fixed(M(A),155)


def trig_points(f,x,y):
    local,d,W,H=p.reference(x,y)
    D=DEN[0,0]+DEN[2,0]*(x*x+y*y)
    prod=D*math.prod(d)
    A=[D*w for w in W]
    for j,name in enumerate(FACES[f]):
        if name=='8':continue
        a,c=local[j]
        sign=(-1)**int((name=='b')^(j>2))
        z=C(-pi*c,(a-ONE/2)*pi*sign).exp()
        step=2 if name=='12' else 1
        q=C(D*H[j])
        z=z**step
        for k in range(0,25,step):
            A.append(q.imag if k%2 else q.real)
            q*=z
    return A,prod,D


def packet_data(i,h,speeds,side):
    a=orient(i)+h
    x,y=-a.cos(),-a.sin()
    A,B,C,D=[V[(i+1-2*j)%5][k]-V[i][k] for j in (side,1-side) for k in range(2)]
    det=A*D-B*C
    u=(x*D-y*C)/det
    c=(A*y-B*x)/det*speeds[1-side]/speeds[side]
    U,B=u-c/3,c*alpha.sin()
    r=norm([U,B])
    theta=2*(B/(r+U)).atan()
    assert 0<theta<alpha
    return r.log(),alpha-theta


def sample_table(site,j,n,k,first,count):
    f,i,side=site
    q=Grid(n,k)
    P0=[]
    U=[]
    W=[]
    direct=[]
    _,pack,speeds,rays,angles,coeff=TIP[f,i]
    packet={b0:[] for b0 in pack}
    for y in q.y[first:first+count]:
        h,a,b0=radial_range(site,j,y)
        pv={t:packet_data(i,h,speeds,t) for t in pack}
        g.deg(1)
        ang=[v[0] for v in angular(S([h]))]
        for z in q.x:
            t=a+(z+1)*(b0-a)/2
            x,y=ref_xy(i,t,h)
            A,prod,D=trig_points(f,x,y)
            U.append(A)
            P0.append([x,y,prod])
            if j==3: continue
            v=(2*t).log()
            rr=radial(v)
            W.append([D*r for r in rr])
            rim=ONE if j==0 else 1-((t-R('.17'))/R('.33'))**3*(
                10-15*(t-R('.17'))/R('.33')+6*((t-R('.17'))/R('.33'))**2)
            for s,(lr,w) in pv.items():
                assert abs(t.log()+lr)<5
                packet[s].append([(t.log()+lr)/16,(w-alpha)/16,D*rim,D*rim*w/alpha,(-w-alpha)/16])
        direct.append(ang)
    A=M(P0)
    R0=fixed(M(U),133)
    result=[]
    for l,d in enumerate([10,10,46]):
        B=Z(count*n,MONO[f,l].nrows())
        assert K.mono(ptr(B),ptr(A),n*count,d,[0,1,f][l],185)==0
        result.append(shrink(B*MONO[f,l],310-FIELD)+shrink(R0*COMMON[f][l],266-FIELD))
    if j==3:return result
    L=shrink(fixed(M(W),150)*RF,150+135-127)
    ang=fixed(M(direct),135)
    for s,P0 in packet.items():
        A=M(P0)
        B=Z(count*n,PHASE.nrows())
        assert K.wave(ptr(B),ptr(A),n*count,B.ncols()//2,128)==0
        V0=shrink(B*PHASE,128+155-127)
        for l in range(3):
            result[l]+=shrink(V0*PK[f,i,s,l],127+130-FIELD)
    # Angular synthesis acts first on the 75 x 797 row blocks.
    for l in range(3):
        inds=sorted(pack)+([2+m for m in angles] if l==2 else [])
        basis=Z([[r[m] for m in inds] for r in ang.tolist()])
        X=shrink(basis*RA[f,i,l],135+131-127)
        C=Z(n*count,N)
        K.byangle(ptr(C),ptr(L),ptr(X),count,n,75,N)
        result[l]+=shrink(C,254-FIELD)
    return result


FIELD=117


def columns():
    global COMMON,PK,RA,RF
    COMMON=[[fixed(c,133) for c in item[1]] for item in TR]
    PK={}
    RA={}
    RF=fixed(RAD,135)
    for (f,i),(_,pack,speeds,rays,angles,coeff) in TIP.items():
        for l in range(3):
            L=[]
            for s in sorted(pack):
                PK[f,i,s,l]=fixed(pack[s][l],130)
                L.append(rays[s][l].entries())
            if l==2:
                dd=coeff.tolist()
                for j in range(len(angles)):
                    L.append([x for row in dd[j::len(angles)] for x in row])
            RA[f,i,l]=fixed(M(L),131)


KERNEL+=r"""
extern "C" {
struct Mat {L* data;L m,n,stride;};
void fmpz_mat_mul(Mat*,Mat*,Mat*);
void byangle(L* out,L* x,L* y,L m,L n,L r,L k){
    for(L i=0;i<m;i++){
        Mat a={x+i*n*r,n,r,r},b={y+i*r*k,r,k,k},c={out+i*n*k,n,k,k};
        fmpz_mat_mul(&c,&a,&b);
    }
}
}
"""

KERNEL+=r"""
extern "C" {
void fmpz_get_signed_uiui(L*,L*,L*);
void fmpz_set_signed_uiui(L*,L,L);
int pack_i128(L* a,L* buf,L n){
    for(L i=0;i<n;i++){
        if(fmpz_bits(a+i)>126)return 1;
        fmpz_get_signed_uiui(buf+2*i,buf+2*i+1,a+i);
    }
    return 0;
}
void read_i128(L* out,L* buf,L m,L n,L k,L b,L s){
    for(L i=0;i<m;i++)for(L j=0;j<n;j++)for(L l=0;l<k;l++){
        L u=((i*n+j)*b+l+s)*2;
        fmpz_set_signed_uiui(out+(i*n+j)*k+l,buf[u],buf[u+1]);
    }
}
void write_i128(L* out,L* buf,L m,L n,L k,L b,L s){
    for(L i=0;i<m;i++)for(L j=0;j<n;j++)for(L l=0;l<k;l++){
        L u=((i*n+j)*b+l+s)*2;
        fmpz_get_signed_uiui(buf+u,buf+u+1,out+(i*n+j)*k+l);
    }
}
}
"""


def raw(a):
    assert a.flags.c_contiguous and a.dtype==np.int64
    return ct.c_void_p(a.ctypes.data)


def packed(A):
    a=np.empty((*size(A),2),dtype=np.int64)
    assert K.pack_i128(ptr(A),raw(a),A.nrows()*A.ncols())==0
    return a


def block(buf,a=0,w=N):
    n,k,p,d=buf.shape
    assert a+w<=p and d==2
    A=Z(n,k*w)
    K.read_i128(ptr(A),raw(buf),n,k,w,p,a)
    return A


def norms(A,n,k,d):
    assert A.ncols()*A.nrows()==n*k*d
    U=Z(n,k)
    K.rowpeak(ptr(U),ptr(A),n*k,d)
    return U


def dct_table(site,j,n,k):
    D=fixed(cheb(n)[1],122)
    grid=np.empty((3,k,n,N,2),dtype=np.int64)
    for s in range(0,k,3):
        h=min(3,k-s)
        vals=sample_table(site,j,n,k,s,h)
        for l,v in enumerate(vals):
            # reshape h,n,N -> n,h*N then permute to h,n*N.
            U=shrink(D*perm(v,h,n),122,126)
            grid[l,s:s+h]=packed(perm(U,n,h)).reshape(h,n,N,2)
        del vals,U,v
    E=fixed(cheb(k)[1],122)
    sums=[]
    for l in range(3):
        H=Z(k,n)
        for a in range(0,N,32):
            w=min(N-a,32)
            A=shrink(E*block(grid[l],a,w),122,126)
            H+=norms(A,k,n,w)
            K.write_i128(ptr(A),raw(grid[l]),k,n,w,N,a)
        sums.append(M(k,n,[R((int(x),-2*FIELD)).sqrt() for x in H.entries()]).transpose())
    return grid,sums


def jet_bounds(U,a,c):
    # Markov endpoint factors on the real reference square.
    def diffmax(j,q):
        return math.prod(j*j-i*i for i in range(q))/math.prod(R(2*i+1) for i in range(q))
    n,k=size(U)
    X=M([[diffmax(i,u) for i in range(n)] for u in range(4)])
    Y=M([[diffmax(j,v) for j in range(k)] for v in range(4)])
    W=M([[x if i>=a or j>=c else ZERO for j,x in enumerate(row)] for i,row in enumerate(U.tolist())])
    return [V[u,v] for V in [X*U*Y.transpose(),X*W*Y.transpose()] for u,v in IJ]

def estimate_order(site,j,axis):
    """Interpolate D*u, polynomial-exact in the radial coordinate for the
    raw polynomial. All other estimates are scalar ellipses with the other
    variable real."""
    f,i,side=site
    candidates=[]
    if j<3:
        co=cut_fit(*site,'.03096' if not j else '.14')
        centre,tail=co[0],sum(map(abs,co[1:]))+R('1e-7')
        lo,hi=centre-tail,centre+tail
        l,r=[(lo,R('.17')),(R('.17'),hi),(lo,ONE/2)][j]
        assert R('.05')<l and r<=ONE/2
    else:
        l,r=R('.34'),V[0][0]
    for step in range(13,49):
        t=R(step)/20
        # Extra complex excursion relative to a real reference point.
        if not axis:
            d=(r-l)/2*t.sinh()
            length0=r+d
            if j<3:
                den=(l+r)/2-(r-l)/2*t.cosh()
                if den<R('.005'):continue
                arg=((r-l)/2*t.sinh()/(((l+r)/2)**2-((r-l)/2*t.cosh())**2).sqrt()).atan()
                angular_cost=arg
        else:
            v=PHI*t.sinh()/2
            if j==3:
                # The fan endpoint lies on the perpendicular bisector.
                # Its change has modulus |tan(z)-tan(z_real)|/2.
                m=PHI*(1+t.cosh())/2
                if m>R('1.48'):continue
                d=(v.sinh()/(2*m.cos()*PHI.cos())).max(l*(v.exp()-1))
                length0=1/(2*m.cos())
            else:
                err=sum(abs(x)*(k*t).sinh() for k,x in enumerate(co))
                if err>lo*R('.75') or v>R('.67'):continue
                d=r*(v.exp()-1)+err*v.exp()
                length0=r+err
                arg=(err/lo).asin()
                angular_cost=arg+PHI*(t.cosh()-1)/2+R('.22').asin()+(R('.22')*(2*v).exp()).asin()
        C0=1+d
        # Bound each of the three output-component input rows.
        tri=R('1e5')*(2*C0)**4*(25*pi*d).exp()
        poly=R('1e23')*(2*C0)**7*C0**46 if axis else ZERO
        polar=packet=ZERO
        if j!=3:
            logbound=(1+2*length0)**5
            R0=((arg/R('.242'))**2/2).exp().max(10*(2*length0).max(1)**40)
            polar=R('1e17')*(1+length0)**2*logbound*R0*((21*t).exp() if axis else 1)
            packet=R('1e11')*(1+length0)**7*((angular_cost/R('.23'))**2/2).exp()
        bound=tri+poly+polar+packet
        n0=max(56,math.ceil(float((bound.log()+R(76))/t)))
        assert bound*(-n0*t).exp()<R('2e-33')
        candidates.append((n0,step))
    return min(candidates)


def margins(U,a,c):
    z=M([[x if i<a and j<c else ZERO for j,x in enumerate(row)] for i,row in enumerate(U.tolist())])
    # Positive upper bounds for one-axis coefficient mass of every
    # ordinary partial. Replacing degree d by larger degree d' only
    # increases the absolute quadrature tail used below.
    A=[]
    for i,j in IJ:
        X=z
        for _ in range(i):X=diff(X.nrows())*X
        for _ in range(j):X=X*diff(X.ncols()).transpose()
        A.append([(X*M([[1]]*X.ncols())).entries(),(M([[1]*X.nrows()])*X).entries()])
    return A


def gram_tail(ops,sums,a,c,j):
    rows=[margins(q,a,c) for q in sums]
    result=[[],[]]
    for t,op in enumerate(ops):
        for l,series in enumerate(op):
            for m in (range(3) if not t else range(1)):
                V=[P([]),P([])]
                for idx,u in series.items():
                    g0=m if not t else idx//10
                    X=coeffabs(u.P)
                    parents=(rows[g0][idx%10] if idx<(10 if not t else 30) else [[R(4)],[R(4)]])
                    for r0,y in enumerate([(X*M([[1]]*X.ncols())).entries(),(M([[1]*X.nrows()])*X).entries()]):
                        V[r0]+=P(y)*P(parents[r0])
                for axis,r0 in enumerate(V):
                    result[axis].append(r0*r0)
    counts=[]
    for axis,A in enumerate(result):
        q=sum(A)
        for n in range(12,300):
            if 8*g.l1(q.right_shift(2*n))<R('1e-11'):break
        else:raise ArithmeticError('tail')
        counts.append(n)
    if j==3:
        # Angular fan substitution, by a complex ellipse estimate.
        # sigma -> 1 - (1-sigma) * (1-cos)/(1-.68cos).
        # See fan_order for the complex extension.
        counts[1]=fan_order(ops,sums,a,c)
    return counts

@lru_cache(None)
def fan_bank():
    checks=[]
    for z0 in ('.34','.44','.54','.64','.74'):
        z=R(z0)
        n=256
        peak=ONE
        for i in range(n):
            h=pi*R(2*i+1,1)/(2*n)
            y=C(h.cos()*z.cosh(),h.sin()*z.sinh())
            c=(PHI*(1-y)/2).cos()
            assert c.real<R('1.4')
            r=(1-c)/(1-R('.68')*c)
            assert abs(r)<4
            peak=max(peak,(abs(r)+abs(1-r)).upper())
        checks.append((peak.acosh().upper(),z))
    return checks


def fan_order(ops,sums,a,c):
    # Joint derivative coefficients from the common retained numerator.
    field=[[] for _ in sums]
    for y,q in zip(field,sums):
        U=M([row[:c] for row in q.tolist()[:a]])
        for u,v in IJ:y.append(partial(U,u,v))
    best=10000
    for x,y in fan_bank():
        def total(A):return (weights(A.nrows(),x).transpose()*A*weights(A.ncols(),y))[0,0]
        f=[list(map(total,U)) for U in field]
        E=ZERO
        for l,op in enumerate(ops):
            for row in op:
                for m in (range(1) if l else range(3)):
                    v=ZERO
                    for ix,q in row.items():
                        a0=f[ix//10 if l else m][ix%10] if ix<(30 if l else 10) else R(4)
                        v+=total(coeffabs(q.P))*a0
                    E+=v*v
        r=64*E/(1-(-y).exp())
        n=math.ceil(float((r*10**12).log()/(2*y)))
        assert r*(-2*n*y).exp()<R('1e-11')
        best=min(best,n)
    return best


def eval_t(x,n):
    h=x.acos()
    return [(j*h).cos() for j in range(n)]


def cheb_rows(x,n,d):
    V=M([eval_t(q,n) for q in x])
    rows=[V]
    for _ in range(d):
        rows.append(rows[-1]*diff(n))
    return rows


def fan_factor(x):
    c=(PHI*(1-x)/2).cos()
    return (1-c)/(1-R('.68')*c)


KERNEL+=r"""
extern "C" void sop(L* Z,L* F,L* V,L* affine,L* phi,int* table,
                     L num,L nodes,L N,L adj){
    for(L j=0;j<num;j++){
        int o=table[3*j],r=table[3*j+1],q=table[3*j+2];
        for(L h=0;h<nodes;h++){
            L* w=phi+j*nodes+h;
            for(L m=0;m<(o?1:3);m++){
                L* u=o?F+(3*h+r)*N:Z+(30*h+m*10+r)*N;
                L* y=o?(q==30?affine+9*N:V+(q*nodes+h)*N):
                     (q>=10?affine+(m*3+q-10)*N:V+((10*m+q)*nodes+h)*N);
                for(L z=0;z<N;z++)fmpz_addmul(u+z,w,y+z);
            }
        }
    }
}
extern "C" void copyrows(L* out,L* x,L n){
    for(L i=0;i<n;i++)fmpz_set(out+i,x+i);
}
"""

BASIS=99
OUTBITS=163


def gl_grams(site,j,ops,grid,a,c,n,k):
    f,i,_=site
    X,WX=zip(*b.gauss(n));Y0,WY=zip(*b.gauss(k))
    # First evaluate the angular partials in blocks. Slice the retained
    # rectangle before forming the exact matrix product.
    D=cheb_rows(Y0,c,3)
    DY=[fixed(r,121) for r in D]
    ang=[]
    for buf in grid:
        arr=np.ascontiguousarray(buf[:c,:a])
        A=block(arr)
        tmp=np.empty((4,k,a,N,2),dtype=np.int64)
        for u,matrix0 in enumerate(DY):
            tmp[u]=packed(shrink(matrix0*A,121+FIELD-BASIS,126)).reshape(k,a,N,2)
        ang.append(tmp)
        del arr,A
    n0,k0=size(ops[0][0][0].P)
    ymat=M([eval_t(v,k0) for v in Y0])
    table=np.array([[l,r,q] for l,v in enumerate(ops) for r,w in enumerate(v) for q in w],dtype=np.int32)
    vals=M([a for l,r,q in table.tolist() for a in ops[l][r][q].P.tolist()])*ymat.transpose()
    P0=vals.transpose().tolist()
    affine=fixed(M([row for mat in [*TIP[f,i][0],TR[f][2]] for row in mat.tolist()]),BASIS)
    assert size(affine)==(10,N)
    G,H=Z(N,N),Z(N,N)
    constant=None
    strong=Z(3*n*k,N)
    for m,(y,wy) in enumerate(zip(Y0,WY)):
        if j==3 or constant is None:
            fac=fan_factor(y) if j==3 else ONE
            xx=[1-(1-x)*fac for x in X]
            assert fac>0 and all(-1<x<1 for x in xx)
            rx=cheb_rows(xx,a,3)
            D0=[fixed(M([r for d0 in range(4-l) for r in rx[d0].tolist()]),116) for l in range(4)]
            W0=M([[t*(u*fac).sqrt() for t in eval_t(x,n0)] for x,u in zip(xx,WX)])
            constant=D0,W0
        D0,W0=constant
        Phi=fixed(M(len(table),n0,P0[m])*W0.transpose()*wy.sqrt(),130)
        V=Z(30*n,N)
        for r,A in enumerate(ang):
            for l in range(4):
                e=np.ascontiguousarray(A[l,m]).reshape(a,1,N,2)
                R0=shrink(D0[l]*block(e),116)
                for d0 in range(4-l):
                    offset=(r*10+IJ.index((d0,l)))*n*N
                    K.copyrows(ct.c_void_p(ptr(V).value+8*offset),
                               ct.c_void_p(ptr(R0).value+8*d0*n*N),n*N)
        W,Q=Z(30*n,N),Z(3*n,N)
        K.sop(ptr(W),ptr(Q),ptr(V),ptr(affine),ptr(Phi),ct.c_void_p(table.ctypes.data),len(table),n,N,0)
        for q in (W,Q):
            shrink(q,BASIS+130-OUTBITS)
        G+=W.transpose()*W
        K.copyrows(ct.c_void_p(ptr(strong).value+8*m*3*n*N),ptr(Q),3*n*N)
    H=strong.transpose()*strong
    return [G,H]


@lru_cache(None)
def endpoints(n):
    return M([[(pi*i*j/64).cos() for j in range(n)] for i in range(65)])


def range_on_square(X):
    a,c=size(X)
    n,k=min(a,28),min(c,30)
    width=ZERO
    for i,row in enumerate(X.tolist()):
        width+=sum(mag(x)*(1 if i>=n or j>=k else (pi/64)**2*(i*i+j*j)/8)
                   for j,x in enumerate(row))
    sub=M([r[:k] for r in X.tolist()[:n]])
    vals=(endpoints(n)*sub*endpoints(k).transpose()).entries()
    return min(x.lower() for x in vals).union(max(x.upper() for x in vals))+g.sym(width)


def elevation(X):
    n,k=size(X)
    y=[(j*INNER).sinh() for j in range(n+k)]
    return sum(mag(q)*y[i+j] for i,row in enumerate(X.tolist()) for j,q in enumerate(row))


def polar_lipschitz(m,smax,ds,theta,dt):
    # Both continued axes include a small tube, also used for
    # comparison on the hull to zero on the real section.
    def factor(a,p):
        def cost(x):return (a*x).exp()*(-x+ds)**p
        return cost(smax.min(ds-p/a))
    w=ZERO
    for a,p,j,q,k in m.W.major:
        r=factor(a-1,p)*theta**j*(a+k)
        if p:r+=p*factor(a-1,p-1)*theta**j
        if j:r+=j*factor(a-1,p)*theta**(j-1)
        w+=r*q*(k*dt).exp()
    return mag(w*norm([m.ax,m.ay]))


def verify_cover(site,j,data):
    f,i,_=site
    Q,T,H=data
    e=interpolation_error(site,j,data)
    assert e[0]<R('1e-38') and e[1]<R('1e-38') and e[2]<R('1e-36')
    assert max(e[3:])<R('1e-32'),e
    peak=ZERO
    for A in Q[2:4]:
        assert mag(range_on_square(A))+elevation(A)<R('.95')
    for L,B in zip(Q[4:9],Q[5:9]+Q[4:5]):
        assert range_on_square(L)-elevation(L)>R('-3.5')
        assert mag(range_on_square(L-B))+elevation(L-B)<R('3.5')
    for (idx,sg),(L,D,W) in zip(CORNERS,T):
        m=g.corners[f][idx]
        l,t=range_on_square(L),range_on_square(D)
        ds,dt=elevation(L)+R('.0001'),elevation(D)+R('.0001')
        assert l-ds>-5 and t.abs_upper()+dt<R('1.55')
        assert l.lower().exp()>R('.0201') and l.upper().exp()<R('.929')
        slope=polar_lipschitz(m,l.upper()+ds,ds,mag(t)+dt,dt)
        z=norm([m.ax,m.ay])*mag(range_on_square(W))
        r=l.upper().exp()+z+R('.0001')
        assert r<1
        b0=polar_lipschitz(m,r.log(),ZERO,pi/2,ZERO)
        peak=max(peak,slope,b0)
    assert peak<R('.95'),(site,j,peak)
    U,V=Q[-2:]
    x=U-matrix(*size(U),Y[f][i][0]);y=V-matrix(*size(V),Y[f][i][1])
    if j<3:
        a=reduce_degree(x,21,29);c=reduce_degree(y,21,29)
        v=a*reduce_degree(partial(x,1,0),21,29)+c*reduce_degree(partial(y,1,0),21,29)
        assert range_on_square(v.P)-v.e>R('.00001')
        R0=a*a+c*c
        def edge(s):
            A=M([[s**k for k in range(21)]])*R0.P
            r=A[0,0]+g.sym(sum(map(mag,A.entries()[1:]))+R0.e)
            return r.sqrt()
        l,r=edge(-1),edge(1)
        if j==0:
            assert R('.0309')<l<CUT-R('1e-9') and r<CLAMP-R('1e-9')
        elif j==1:
            assert l<CLAMP-R('1e-9') and r>CLAMP+R('1e-9')
        else:
            assert l<CLAMP-R('1e-9') and r>CLAMP+R('1e-9')
    return [upper(x) for x in e],upper(peak)


def precision_bounds(ops,sums,a,c):
    # For a unit column, include projections, DCT, retained jet tail,
    # 2D model truncation and node rounding.
    er=[]
    full=[jet_bounds(q,a,c) for q in sums]
    # Extra numerical error of evaluating the retained polynomial factors
    # at the Gauss points. Keep it separate from the continuum model charge.
    def node_fee(h,index):
        u,v=IJ[index]
        w=math.prod(2*j+1 for j in range(u))
        d=sum(R(math.prod(i*i-j*j for j in range(u)))/w for i in range(a))
        e=R(29)*R((1,-BASIS))
        # Each angular output is truncated once, then multiplied by the
        # radial evaluation. Absolute errors include input Arb radii.
        return ((1+d)*(e+R((1,-120))*h[0])
                +R((1,-115))*(h[IJ.index((0,v))]+1))
    for l,rows in enumerate(ops):
        e=fee=ZERO
        for row in rows:
            for m in (range(3) if not l else range(1)):
                delta=roundoff=ZERO
                for ix,v in row.items():
                    if ix<(30 if l else 10):
                        h=full[ix//10 if l else m]
                        main,tail=h[ix%10],h[10+ix%10]+R('1e-12')
                        node=node_fee(h,ix%10)
                    else:main,tail,node=R(4),ZERO,R(29)*R((1,-BASIS))
                    roundoff+=v.sup()*node
                    assert main+node<10**17
                    delta+=main*v.e+v.sup()*tail
                # Phi rounding below 2^-129, fewer than 32 terms per row.
                fee+=roundoff**2
                e+=delta**2
        assert 2*fee.sqrt()<R('1e-9'),fee
        er.append(upper(2*e.sqrt()))
    return er

def problem(site,j):
    dimensions=[(104,106),(82,100),(88,116),(93,143)]
    order=[(40,47),(35,42),(35,46),(35,68)]
    N0,K0=dimensions[j]
    data=Grid(N0,K0).solve(site,j)
    errors,slope=verify_cover(site,j,data)
    op=oper(site,j,data,*order[j])
    return op,dict(site=site,piece=j,collocation=dimensions[j],operator=order[j],
                   scalar_defects=errors,chart_contraction=slope)


def solve_cell(arg):
    flint.ctx.threads=1
    assert flint.ctx.prec==224
    site,j=arg
    ops,rec=problem(site,j)
    (n,er),(k,et)=[estimate_order(site,j,axis) for axis in [0,1]]
    log('field',site,j,n,k)
    grid,sums=dct_table(site,j,n,k)
    a,c=min(n,55),min(k,80 if j!=3 else 104)
    fee=precision_bounds(ops,sums,a,c)
    if max(fee)>1e-6:
        a,c=min(n,69),min(k,115)
        fee=precision_bounds(ops,sums,a,c)
    assert max(fee)<1e-5,(arg,fee)
    m,r=gram_tail(ops,sums,a,c,j)
    log('Gauss',site,j,m,r,fee)
    grid=np.ascontiguousarray(grid[:,:c,:a])
    gram=gl_grams(site,j,ops,grid,a,c,m,r)
    rec.update(field=[n,k],eta_times_20=[er,et],retained=[a,c],
               gl=[m,r],row_errors=fee,
               trace_norms=[upper(R((sum(int(X[i,i]) for i in range(N)),-2*OUTBITS)).sqrt())
                            for X in gram])
    log('done',site,j,rec['trace_norms'])
    return rec,[base.packed(q,2*OUTBITS) for q in gram]


def chart_bounds():
    """Norms of the real analytic height through four, for the tiny position shift."""
    result=[]
    for m in sum(g.corners,[]):
        assert mag(m.ic)<R('1.02') and min(a for a,*_ in m.W.major)>1
        rows=[]
        assert R('.014')<norm([m.ax,m.ay])<R('.172')
        assert b.op2(m.xu,m.xv,m.yu,m.yv)<R('1.02')
        assert len({tuple(key) for key,_ in m.W.data})==len(m.W.data)
        for i in range(20,930,3):
            r,s=R(i)/1000,R(i+3)/1000
            L=[ZERO]*4
            for a,u,v,z,k in m.W.major:
                h=z*s**a*mag(r.log()).max(1)**u*(pi/2)**v
                for j in range(4):
                    h*=((a+k+u+v+j)/r)
                    L[j]+=h
            a0,b0,c,d=L
            l=norm([m.ax,m.ay])
            assert l*a0<R('.70')
            q=1/(1-l*a0)
            A=R('1.02')*q
            B=b0*A**2*q
            C=(c*A**3+3*b0*l*B*A)*q
            D=q*(d*A**4+6*c*l*B*A**2+3*b0*l*l*B**2+4*b0*l*C*A)
            rows.append(list(map(upper,[A*a0,B,C,D])))
        result.append([max(r) for r in zip(*rows)])
    return result


def rectangle_guard(f):
    C0=g.rect[f][0].C
    r=ONE
    def transform(n):
        A=[P([1])]
        for _ in range(1,n):
            q=A[-1]
            z=q.right_shift(1)+q.left_shift(1)+P([0,q[0]])
            A.append(z*(r/2))
        return M([[q[j] for q in A] for j in range(n)])
    C0=transform(C0.nrows())*C0*transform(C0.ncols()).transpose()
    u=r*R(g.spec[f]['u_rad'])
    v=r*R(g.spec[f]['v_rad'])
    return [upper(sum(math.comb(i,j)*absnorm(partial(C0,j,i-j))/u**j/v**(i-j)
                      for j in range(i+1))) for i in range(1,5)]


def scalar_guards():
    # Through order four an ordinary real height derivative is bounded
    # by this one-dimensional absolute majorant after implicit inversion.
    jets=chart_bounds()
    assert g.knots[-2].exp()<CUT<g.knots[-1].exp()<R('.0651')
    rectangles=[rectangle_guard(f) for f in range(2)]
    for h,lim in enumerate([500,80000,20000000,5000000000]):
        assert sum(R(q[h]) for q in jets)*R('2.1')+max(R(q[h]) for q in rectangles)<lim
    # Each coordinate takes its extrema on the boundary. If a chord
    # component dominates its speed defect the corresponding arc is monotone.
    for f in range(2):
        spec=g.spec[f]
        for i,err in enumerate(VELOCITY[f]):
            for j,axis in enumerate(('u','v')):
                mid=R(spec['u_mid']) if j==0 else ZERO
                a,c=[Y[f][k][j]-mid for k in (i,(i+1)%5)]
                excess=ZERO if abs(a-c)>err else err/2
                assert max(mag(a),mag(c))+excess+R('1e-12')<R(spec[axis+'_rad'])
    # The common function transformation and shifted packet kernel.
    for (f,i),(_,pack,speeds,rays,angles,coeff) in TIP.items():
        a,b0=speeds
        T=M([[V[(i+1-2*j)%5][k]-V[i][k] for k in (0,1)] for j in (0,1)]).inv()
        x,y,u,v=(T*M([[a,0],[-b0/3,b0*alpha.sin()]])).entries()
        h1,h2=norm([x+v,y-u]),norm([x-v,y+u])
        assert h1.min(h2)<R('.22')*h1.max(h2)
        assert base.sym_upper(coeff)<10
        assert all(base.sym_upper(Q)<1 for Z0 in pack.values() for Q in Z0)
        assert all(base.sym_upper(Q)<10 for Z0 in rays for Q in Z0)
        for s in (-1,1):
            if not i and s>0:continue
            for a0,l,r,t in [('.03096','.05','.105','.04'),('.14','.23','.46','.125')]:
                q=cut_fit(f,i,s,a0)
                w=sum(map(mag,q[1:]))
                assert q[0]-w>R(l) and q[0]+w<R(r)
                assert sum(mag(x)*j*j for j,x in enumerate(q))<R(t)
    assert all(base.sym_upper(Q)<2 for L in TR for Q in L[1])
    assert max(mag(q) for q in RAD.entries())<24000000
    assert all(norm(m.entries())<4 for affine,*_ in TIP.values() for m in affine)
    assert all(norm(tr[2].entries())<4 for tr in TR)
    for j in range(16):
        g.deg(48)
        d=R('2.4')/32
        rr=radial(S([-(2*j+1)*d,d]))
        U=M([[y[l] for y in rr] for l in range(48)])*RAD
        # radius 4: Re v <= .225, Im v <= .3
        assert base.sym_upper(U.transpose())<R('.01')
        assert R(76)*24000000*10**8*R(4)**(-48)*2<R('1e-8')
    for cols in ARCS.values():
        for K0 in cols:
            assert P(list(map(abs,K0.derivative().coeffs())))(R('1.1'))<3000
    assert START/(1+2*START)>R('.0428')
    return jets


def inherited():
    pins,bulk,charts,curves,prior=p.pinned()
    for name,digest in PINS.items():
        pins[str((HERE/name).relative_to(p.ROOT))]=digest
    assert p.read('c2_interior_closure_cert.json')['source_sha256']==PINS['c2_interior_grams_and_closure.py']
    assert p.read('c2_interior_closure_cert.json')['affine']['rows']==91
    defect=p.conditions(bulk,charts,curves,prior)
    assert defect<R('3.211e-14')
    caps=[R(row['cap_d_over_r']) for row in charts['caps'].values()]
    assert len(caps)==6 and max(caps)<R('1.0244')
    assert max(caps)*R('.030')<R('.03074')<CUT and R('-3.6').exp()<R('.030')
    assert sum(R(face['planar'][1]) for face in bulk['faces'].values())<1
    for face in bulk['faces'].values():
        z=face['upper']
        for key,limit in [('p','.18'),('d^.36_Hess','.23'),('d^1.36_D3','.11'),
                          ('d^2.36_D4','.25'),('d_b','.012'),('d_DA','.019'),('d^2_Db','.009')]:
            assert R(z[key])<R(limit)
    guards=prior['foundations']['geometry']['curve_guard']
    assert guards['regular']==4706
    assert all(R(a)<R(c) for a,c in zip(guards['scaled_curve_derivatives'],['.072','.022']))
    assert max(map(R,prior['coefficients']['affine']))<R('2.4')
    assert R(prior['coefficients']['translation'])<R('.48')
    assert R(prior['coefficients']['pressure'])<R('2.62')
    with np.load(trial.DESIGN,allow_pickle=False) as z:
        manifest=json.loads(z['schema'].tobytes())
        assert trial.validated_design(z)==prior['design']
        assert manifest['bubble'][0]=='.015' and R('.015')<START
        assert manifest['deep']==['log(.01)','log(.03)'] and manifest['mid']==['-14','-3.6']
    return pins,prior


def transport_guard():
    """Compare physical tensors in the weighted continuum L2 spaces.

    C2 and C1 act on the second and first derivatives of the three
    Cartesian components. DCk denotes its physical derivative.
    """
    h=CLAMP
    E0=R('3e-17')
    E1,E2,E3=map(R,('4e-14','2.1e-10','1.4e-6'))
    # Inverting Y and composing with the displacement.
    r=R('5.1')
    s=r**3*R('.82')
    t=r*(50*r**3+3*R('.82')*r*s)
    a,b0,c=map(R,('5.7e-15','6.5e-12','8.2e-9'))
    assert a*r<E1 and b0*r**2+a*s<E2 and c*r**3+3*b0*r*s+a*t<E3
    # P, B and T majorize grad h, Hess h and D3 h on the segment.
    P1,B,T=R('.181'),R('.83'),R('13')
    assert R('.23')/CUT**R('.36')+R('1e-9')<B
    assert R('.11')/CUT**R('1.36')+R('2e-6')<T
    rt=R(2).sqrt()
    dp,dB,dT=map(R,('2e-11','1e-9','2e-6'))
    assert 80000*E0+2*(R('1e-13')+R('1e-15'))+R('1e-12')<dp
    assert 20000000*E0+2*(R('1.1e-10')+R('1.3e-13'))+R('1e-11')<dB
    assert 5000000000*E0+3*(R('1.2e-7')+R('2.5e-11'))+R('2e-8')<dT
    # Operator norms in the gradient variables, Frobenius range.
    assert (rt+2)*P1+3*P1**3<1
    assert rt+2+3*(rt+5)*P1**2+15*P1**4<6
    assert (9*rt+36)*P1+(15*rt+135)*P1**3+105*P1**5<32
    dA=dp
    dDA=dB+6*B*dp
    db=rt*dDA
    dDb=rt*(dT+6*(T*dp+2*B*dB)+32*B**2*dp)
    v=(1+P1**2).sqrt()
    b1,da,Db=R('.39'),R('.62'),R('9.5')
    assert R('.012')/CUT+db<b1 and R('.019')/CUT+dDA<da and R('.009')/CUT**2+dDb<Db
    C2,C1=v*rt,v*b1+2*B
    DC2,DC1=B*rt+v*da,B*b1+v*Db+2*(T+B*da)
    L2=dp*rt+v*dA
    L1=dp*b1+v*db+2*(dB+B*dA)
    DL2=dB*rt+B*dA+dp*da+v*dDA
    DL1=dB*b1+B*db+dp*Db+v*dDb+2*(dT+T*dA+dB*da+B*dDA)
    # The raw first jet includes the affine part on the inner sector.
    M0,M1=R(23),R(550)
    assert M0+R('2.4')*CUT**R('-1.5')<M1
    # The 1e-12 allowances cover the common numerator rescaling.
    e1=E1*M1+R('1e-12')
    e2=(2+E1)*E1*M0+h*E2*M1+R('1e-12')
    e3=((1+E1)**3-1)*M0+3*h*(1+E1)*E2*M0+h*h*E3*M1+R('1e-12')
    z=e1+e2+e3+R('1e-9')
    f=L2*M0+C2*e2+h*(L1*M1+C1*e1)
    df=L2*M0+C2*e3+h*((DL2+L1)*M0+(DC2+C1)*e2)+h*h*(DL1*M1+DC1*e1)
    assert z<R('.00004') and f+df+R('1e-9')<R('.000165')
    return dict(displacement=list(map(upper,[E0,E1,E2,E3])),
                height_jet_differences=list(map(upper,[dp,dB,dT])),
                coefficient_differences=list(map(upper,[L2,L1,DL2,DL1])),
                material=upper(z),strong=upper(f+df+R('1e-9')))


def shape_guards(ratios,geom,qguard,weld,ring,jets):
    maxima=[max(x) for x in zip(*geom)]
    assert R(maxima[1])<R('5.1') and R(maxima[2])<R('.76')
    assert R(maxima[3])<R('.82') and R(maxima[4])<50
    for x,y in zip(maxima[7:],['2.4e-17','5.6e-15','6.4e-12','7.8e-9'],strict=True):
        assert R(x)<R(y)
    for x,y in zip(weld,['1.2e-17','1e-15','1.3e-13','2.5e-11','1.8e-8'],strict=True):
        assert R(x)<R(y)
    for x,y in zip(ring,['1e-16','1e-13','1.1e-10','1.2e-7'],strict=True):
        assert R(x)<R(y)
    for f in range(2):
        for j,s in enumerate(VELOCITY[f]):
            assert s<R('.05')*norm(g.sub(Y[f][j],Y[f][(j+1)%5]))
    return dict(status='[PROVED]',physical_cut='.031',clamp='.14',cap_d_over_r='1.0244',
                tip_reference_radius='.047',tip_d_over_t=ratios,cap_d_upper='.03074',
                chart='Wachspress',half_sectors=SECTORS,area_multiplier=2,
                radial_pieces=['[cut(.03096),.17]','[.17,cut(.14)+1e-7]',
                               '[cut(.14)-1e-7,.50]','[.50,1/(2 cos(phi-|h|))]'],
                geometry_guards=geom,quotient_maxima=qguard,fit_quotient_error=FIT_ERR,
                guard_order=['count','inverse','derivative','second','third','inverse_other_distance',
                             'inverse_fan_distance','fit_0','fit_1','fit_2','fit_3'],
                ring_boxes=1728,ring=ring,weld=weld,real_chart_derivatives=jets,
                transport=transport_guard())


def price(gram,records,which):
    # Absolute GL Gram charge, then L2 row errors and coordinate changes.
    bits=2*OUTBITS
    tr=R((sum(int(gram[i,i]) for i in range(N)),-bits)).sqrt()
    assert tr<(70 if not which else R('.002'))
    errors=norm([R(q['row_errors'][which]) for q in records])
    assert errors<R('.00002')
    changes=R('.00004' if not which else '.000165')
    gl=R('2e-11')*len(records)
    exact=R('1e-8')
    arithmetic=exact*(2*tr+exact)
    spatial=gl+arithmetic
    keep=180
    unit=R((1,-keep))
    storage=N*unit
    rounded=shrink(gram,bits-keep)
    # Exact positivity for the finite rule before transporting the norm.
    p0=R('22.1') if not which else R('.00015')
    initial=p.spectral(rounded,keep,p0,storage+spatial,0)
    row=changes+errors
    cost=spatial+storage+(2*p0+row)*row
    ticks=int((cost*2**keep).upper().ceil().unique_fmpz())
    assert R((ticks,-keep))>=cost.upper()
    for i in range(N):rounded[i,i]+=ticks
    data=base.packed(rounded,keep)
    assert p.unpack(data)==rounded
    final=R('22.11' if not which else '.00034')
    threshold=R('26' if not which else '.0008')
    test=p.spectral(rounded,keep,final,ZERO,R('3.211e-14'))
    assert final<threshold
    log('certified','F' if which else 'Z',test['norm_upper'])
    return dict(matrix=data,spectral_error=0,diagonal_included=True,
                diagonal=dict(integer=ticks,exponent=-keep),
                errors=dict(rule_frobenius=upper(tr),polynomial_quadrature=upper(gl),
                            factor_norm_roundoff=upper(exact),factor_gram_roundoff=upper(arithmetic),
                            interpolation_and_operator_rows=upper(errors),transfer_rows=upper(changes),
                            storage_gram_error=upper(storage),total_diagonal=upper(R((ticks,-keep)))),
                target='.0008' if which else '26',target_proved=True,
                polynomial_rule=initial,comparison=test)


def assemble(pins,cover,pieces,workers):
    records=[]
    total=[Z(N,N),Z(N,N)]
    for expected,(rec,packed0) in zip(worklist(),pieces,strict=True):
        assert (rec['site'],rec['piece'])==expected
        records.append(rec)
        for i,G0 in enumerate(packed0):
            assert G0['exponent']==-2*OUTBITS
            total[i]+=p.unpack(G0)
    assert len(records)==40
    for peak,budget in zip(map(max,zip(*(r['scalar_defects'] for r in records))),
                           ['5e-42','5e-42','4e-38','2.1e-34','2e-36'],strict=True):
        assert R(peak)<R(budget),(peak,budget)
    assert max(max(r['field']) for r in records)<=200
    assert sum(math.prod(r['gl']) for r in records)<200000
    flint.ctx.threads=workers
    matrices={'G_'+k+'_zone1':price(total[i],records,i) for i,k in enumerate('ZF')}
    assert flint.ctx.prec==224
    return dict(status='[PROVED]',targets='[PROVED]',source_sha256=p.sha(Path(__file__)),pins=pins,
                bits=224,flint=flint.__version__,factor_bits=192,factor_exponent=-OUTBITS,columns=N,
                affine_pressure_rows_added=0,Gin_defect='3.211e-14',coverage=cover,
                quadrature=dict(rule='Chebyshev models and tensor Gauss-Legendre',
                                nodes=sum(math.prod(row['gl']) for row in records),
                                graph_nodes=sum(math.prod(row['collocation']) for row in records),
                                field_nodes=sum(math.prod(row['field']) for row in records),
                                patches=records),**matrices)


def worklist():
    return [(s,k) for k in (3,0,2,1) for s in SECTORS]


def build(workers):
    pins,prior=inherited()
    b.setup(*base.driver_data())
    native()
    ratios=guard_vertices(prior)
    geometry_init()
    weld=edge_bank(workers)
    arc_test(workers,48)
    qguard=quotient_init(workers)
    with get_context('fork').Pool(workers) as pool:
        geom=pool.map(geometry_job,SECTORS)
        ring=pool.map(ring_job,[(f,i,j,k,1,12,24,24) for f in range(2) for i in range(3)
                               for j in range(12) for k in range(24)],chunksize=4)
    with np.load(trial.DESIGN,allow_pickle=False) as z:
        design(z)
    monomial_bank()
    columns()
    direct_packet()
    cover=shape_guards(ratios,geom,qguard,weld,[max(q) for q in zip(*ring)],scalar_guards())
    with get_context('fork').Pool(workers,maxtasksperchild=1) as pool:
        pieces=pool.map(solve_cell,worklist(),chunksize=1)
    return assemble(pins,cover,pieces,workers)


def publish(record,verify):
    data=(json.dumps(record,sort_keys=True,allow_nan=False,indent=2)+'\n').encode()
    if verify:
        if data!=OUT.read_bytes():
            old=json.loads(OUT.read_bytes())
            differ=[k for k,v in json.loads(data).items() if old.get(k)!=v]
            raise ArithmeticError(('certificate byte mismatch',differ))
        log('byte-identical replay',p.sha(OUT))
    else:
        OUT.write_bytes(data)
        log('certificate written',p.sha(OUT))
    log('target comparison',record['targets'])
    return 0 if record['status']==record['targets']=='[PROVED]' else 2


if __name__=='__main__':
    sys.exit(publish(build(options.workers),options.verify))
