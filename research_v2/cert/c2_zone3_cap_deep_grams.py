#!/usr/bin/env python3
"""P11-Z3. Matched deep annuli, uncut 797-column trial."""
import argparse
import hashlib
import io
import json
import math
import os
import sys
import time
from pathlib import Path

if not __debug__:
    raise RuntimeError('assertions required')
assert __debug__
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
OUT = HERE / 'c2_zone3_cap_deep_cert.json'
N = 797


def screen():
    """Nonrigorous restriction of the P10-C1v3 finite-grid diagnostic."""
    import c2_unified_design_and_tails as t
    t.load_math(4)
    np, a, b = t.np, t.a, t.b

    class Memory(io.BytesIO):
        def exists(self):
            return False

        def __truediv__(self, name):
            self.seek(0)
            return self

    t.setup_cone(Memory())
    t.incidence()
    z0 = np.load(t.DESIGN, allow_pickle=False)
    Z, F, Zc, Zg, Fc, Fg = [np.zeros((N, N)) for _ in range(6)]
    for f in range(2):
        Y = np.vstack([z0[k].view('<f8') for k in ['trace'] +
                       [f'field_{f}_{l}' for l in range(3)] + [f'bubble_{f}_{i}' for i in range(3)]])
        for i, zz, ww, jj in t.v.groups(0, f):
            D4 = t.fourth(0, f, i)
            keep = np.log(2*abs(zz-a.vertices[i])) < -12
            ux = t.cap_inverse(f, i, zz[keep])[0]
            keep[keep] = ux <= -14
            for z, w, j in t.v.batches(zz[keep], ww[keep], jj[keep], 128):
                with t.old.localize(f, i) as (r, h):
                    B = a.block(f, i, z, w, j, b.cache)
                geom = t.old.coords(f, i, z, w, j)
                jet, X, W, D, H = geom
                wave, mats, _ = t.old.wave(f, i, z, geom, h)
                bubble = t.old.bubbles(f, i, z, X)
                bubble = bubble @ Y[t.m+sum(t.P)+t.bubble_range(f, i)]
                u, v, D0, d = t.cap_inverse(f, i, z)
                J, _ = t.jacobi(jet, W, d)
                A0, plane = t.cone_local(f, i, u, v, True)
                fields = t.physical_jets(u, D0, A0, plane, jet, D4(z), 'D')
                C0 = a.operate(np.einsum('qni,inj->qnj', J, D0), A0)
                S = B['F']@Y[r] + wave@Y[h] + a.operate(D[:, :, :, 2], bubble)
                for l in range(3):
                    idx = (np.arange(t.P[l]) if l < 2 else a.layout()[0][f][i])
                    coeff = Y[t.m+sum(t.P[:l])+idx]
                    S += B['L'][l][:, :len(idx)] @ coeff
                    T = B['W'][l]@Y[r] + mats[l]@Y[h] + B['M'][[0,1,f][l]][:, :len(idx)]@coeff
                    if l == 2:
                        T += (bubble*H[:, :, None]).reshape(-1, N)
                    U = (fields[l]*H[:, :, None]).reshape(-1, N)
                    Zg += T.T@T
                    Zc += U.T@U
                    Z += (T+U).T@(T+U)
                Fc += C0.T@C0
                Fg += S.T@S
                F += (S+C0).T@(S+C0)
            t.log('screen', f, i, *[(b.top(g), np.sqrt(np.trace(g))) for g in (Z,F,Zc,Zg,Fc,Fg)])
    shell = sum(t.outer_shell(f, i, 0, 'D') for f in range(2) for i in range(3))
    t.log('screen including inner cone shell', b.top(Z+shell), b.top(F), b.top(Zc+shell), b.top(Zg))


if __name__ == '__main__' and '--screen' in sys.argv:
    screen()
    sys.exit(0)

from functools import lru_cache
from multiprocessing import get_context

os.environ['VECLIB_MAXIMUM_THREADS'] = '1'
try:
    import flint
except ImportError:
    cache = Path.home()/'.cache/uv/archive-v0'
    packages = [sorted(cache.glob('*/lib/python3.13/site-packages/'+key+'.dist-info'))[0].parent
                for key in ('python_flint-0.9.0','numpy-2.5.5')]
    exe = Path.home()/'.local/share/uv/python/cpython-3.13-macos-aarch64-none/bin/python3.13'
    os.execve(exe,[str(exe),'-B',str(Path(__file__).resolve()),*sys.argv[1:]],
              dict(os.environ,PYTHONPATH=os.pathsep.join(map(str,packages))))

import c2_interior_grams_and_closure as core
from c2_interior_grams_and_closure import (trial, base, curve_math as g, R, C, M, Z, np,
                                          pi, alpha, norm, scale, upper, log, interval)
from math import comb, factorial
from flint import arb_series as S, arb_poly as Poly, acb_mat as CM
from c2_projector_and_tails import dyadic, gl, fixed, fixed_mat, dot

PINS = {
    **core.PINS, **trial.PINS,
    'c2_interior_grams_and_closure.py':'35718375c0e8320c6756b6d84369bddda276c9538dd76ddd4f108760a37b5aa0',
    'c2_interior_closure_cert.json':'c3acc846014f112e41778c16b424abb1af83678b4310b95514a2b385402d567d',
    'c1_caps_strips_cert.json':'b7058e8f07c2715a41ad062470515bed9dc3f339e899eadfbaee5acaf6f0ff0e',
    'c1_caps_strips_and_c2_tile.py':'228c181f1ace4a3725605efc0d8d991f707614fe6b2b11150f62929cec05c229',
    'c1_bulk_residual_and_area.py':'65373da9720349b18f6484d8ce53a8f710bbba9bcbec6b05b40f4df27ad91aa7'
}
nu = pi/alpha
phi = 3*pi/10
I = C(0,1)
q = R('1.5')
sites = [(f,i) for f in range(2) for i in range(3)]
names = [['a','b','12','b','a'],['24','2','8','2','24']]
pairs = core.indices(3)
mult = [comb(i+j,i) for i,j in pairs]
length = {k:interval(d['length']) for k,d in base.P9['branches'].items()}
B = 150
ZERO = R(0)

def init(data):
    global bundle, jets, slopes
    flint.ctx.prec = 224
    flint.ctx.threads = 1
    g.init(*data)
    bundle = np.load(trial.DESIGN,allow_pickle=False)
    _, jets, slopes, _ = trial.tips(bundle)


def corner(site):
    return trial.exact_corner(g,bundle,jets,slopes,*site)


def arms(site):
    f,i = site
    for h in range(2):
        j = (i-h)%5
        name = names[f][j]
        if name=='8':
            continue
        key = '48' if name in ('a','b','2') else name
        yield h,j,name,key,h^(j>2)^(name=='b')


def rounded(a,b=B,err=R('1e-24'),bound=10**10):
    assert all(abs(x)<bound and x.rad()<err for x in a.entries())
    return fixed_mat(a.mid(),b)


def strip(a,shift):
    return Z([[int(v)>>shift for v in row] for row in a.tolist()])


def contract(kernel,X):
    A = rounded(X) if isinstance(X,M) else X
    return strip(A.transpose()*strip(kernel*A,B),B)


def upper_tick(x,bits):
    y = int((x*2**bits).upper().ceil().unique_fmpz())
    assert R((y,-bits)) >= x.upper()
    return y


def diagonal(a,x,bits=B):
    e = upper_tick(x,bits)
    for i in range(a.nrows()):
        a[i,i] += e
    return a


def symm(a):
    return strip(a+a.transpose(),1)


def tri(a):
    return b''.join(int(a[i,j]).to_bytes(24,'little',signed=True)
                    for i in range(a.nrows()) for j in range(i+1))


def untri(blob,n=N):
    assert len(blob)==12*n*(n+1)
    out = Z(n,n)
    pos = 0
    for i in range(n):
        for j in range(i+1):
            v = int.from_bytes(blob[pos:pos+24],'little',signed=True)
            out[i,j]=out[j,i]=v
            pos+=24
    return out


def estimate(a,bits=B):
    arr=np.array(a.tolist(),dtype=float)*2.**(-bits)
    return np.linalg.eigvalsh(arr)[-1]**.5, np.trace(arr)**.5


def gauss_error(n,h):
    return 4*(-2*n*R(h)).exp()/(1-(-R(h)).exp())


def legendre(theta):
    v = [[R(1),ZERO,ZERO,ZERO],[theta/phi,1/phi,ZERO,ZERO]]
    for j in range(1,21):
        v.append([((2*j+1)*(theta*v[-1][k]+k*v[-1][k-1])/phi-j*v[-2][k])/(j+1)
                  for k in range(4)])
    return [g.mul(R('.5'),g.sub(v[0],v[1])),g.mul(R('.5'),g.add(v[0],v[1]))]+[
        g.sub(v[k],v[k+2]) for k in range(20)]


# Smooth regular coefficients around a reference vertex, in units of 1/500.
UNIT = R(".002")
DEG = 9
REG = core.indices(DEG)
def smooth(site):
    f,i = site
    x,y = core.pentagon()[i]
    z=bundle
    # Compute all homogeneous shells of the divided polynomials. This avoids
    # evaluating an absolute-value recurrence through the ill-conditioned top.
    ids = core.indices(46)
    v = [M([[1]]),M(1,0)]
    prev = [M(0,0)]*2
    pieces = [[x0] for x0 in v]
    top = R(1)
    for j in range(1,47):
        rows = core.indices(j)
        w = []
        for l in (0,1):
            s, t, r = v[l].tolist(),v[1-l].tolist(),prev[l].tolist()
            def get(a,b,source,n):
                if a<0 or b<0 or a+b>n:
                    return [ZERO]*len(source[0]) if source else []
                return source[(a+b)*(a+b+1)//2+b]
            M0 = []
            for a,b in rows:
                A=get(a,b,s,j-1)
                X=g.add(g.mul(x,A),g.mul(UNIT,get(a-1,b,s,j-1)))
                Y=g.add(g.mul(y,get(a,b,t,j-1)),g.mul(UNIT,get(a,b-1,t,j-1)))
                M0.append(X+Y+A+get(a,b,r,j-2))
            Q=M(M0)*dyadic(z[f'poly_{j}_{l}'])
            top=max(top,base.sym_upper(Q.transpose()))
            pieces[l].append(Q)
            w.append(Q)
        prev,v=v,w
    assert top < 1000, top
    d=DEG+1
    g.deg(d*d)
    loc,D,W,H=core.reference(S([x]+[0]*(d-1)+[UNIT]), S([y]+[0]*d+[UNIT]))
    def extract(x):
        return [x[d*(a+b)+b] for a,b in REG]
    X = dyadic(z['trace'][:4]).tolist()
    A=M([[0]*N,X[0],X[1]])
    U=M([X[2]]*3)*R(3).rsqrt()
    cyc=M([[0,0,1],[1,0,0],[0,1,0]])
    F=M(g.faces[f])
    par=M([[1,0,0],[0,-1,0],[0,0,(-1)**f]])
    motion=[F*e for e in ([cyc*A,U,A] if not f else [M(3,N),A,U])]
    motion += [par*motion[2],par*motion[1]]
    patterns=[extract(h) for h in W]
    coeff=[a.tolist() for a in motion]
    axes=core.axes()
    trace=z['trace']
    for j,name in enumerate(names[f]):
        if name=='8':
            continue
        key='48' if name in ('a','b','2') else name
        L=M(g.frames[name])
        if j>2:
            L=par*L
        L=L*M(axes[key]).transpose()
        stride=2 if key=='12' else 1
        u,v=loc[j]
        for k in range(0,25,stride):
            a=(u-R('.5'))*(pi*k*(-1)**((name=='b')^(j>2)))
            patterns.append(extract(H[j]*(-pi*k*v).exp()*(a.sin() if k%2 else a.cos())))
            coeff.append((L*dyadic(trace[[r[k//stride] for r in z['ids_'+key]]])).tolist())
    h=math.prod(D)
    A=M([[h[d*(a+b-u-v)+b-v] if a>=u and b>=v else ZERO for u,v in REG] for a,b in REG])
    out=[]
    for l,j in enumerate([0,1,f]):
        p=[r.tolist()[:len(REG)] for r in pieces[j][:11 if l<2 else 47]]
        T=M([sum([r[m] if m<len(r) else [ZERO]*len(r[0]) for r in p],[])
             for m in range(len(REG))])
        Y=A*T*dyadic(z[f'field_{f}_{l}'][:T.ncols()])+M(patterns).transpose()*M([r[l] for r in coeff])
        out.append(Y)
    # Cauchy on radius UNIT. Compute a sharper high-order absolute bound from
    # the polynomial shells, since evaluation right at the vertex loses digits.
    g.deg(16)
    return out


def power_rows(t,sm):
    f,i=t['f'],t['i']
    z=bundle
    aa = list(range(20) if i else range(f,20,2))
    ab = list(range(14) if i else range(f,14,2))
    c = z[f'field_{f}_2'][576-24*f+[0,750,2250][i]:][:75*len(aa)].reshape(75,len(aa),N)
    trace=z['trace']
    polar = []
    for h,j,name,key,side in arms((f,i)):
        n=(13 if key=='12' else 25)+75*side
        vals=[fr for a,fr,Q,K in t['arm'] if h==a]
        for row,fr in zip(z['ids_'+key],vals):
            polar.append((h,fr,dyadic(trace[row[n:n+75]])))
    polar.extend((2+a,[ZERO,ZERO,R(1)],dyadic(c[:,k])) for k,a in enumerate(aa))
    bubble=z[f'bubble_{f}_{i}'].reshape(51,len(ab),N)
    return polar,bubble,ab


# Cartesian homogeneous derivative in the radial/transverse frame.
def columns(theta):
    out=[]
    for a,b,c,d in legendre(theta):
        out.append([[a,0,0,0],[0,a,0,0],[b,0,0,0],[0,-a,a,0],[-b,b,0,0],[c,a,0,0],
                    [0,2*a,-3*a,a],[2*b,-3*b,b,0],[-2*c,c-2*a,a,0],[d-2*b,3*b,0,0]])
    return out


def radial(v):
    t=v.exp()
    V=S([v+R(2).log(),1])
    Y=S([v-R('.015').log(),1])
    def diff(s):
        return [s[j]*factorial(j)/t**q for j in range(4)]
    p=[nu,nu,2,2*nu-1,2*nu-1,2*nu-1,nu+1,3*nu-2,2*nu,2*nu,7,14,25,40]
    r=[(V*l).exp()*V**j for l,j in zip(p,[0,1,0,0,1,2,0,0,0,1,0,0,0,0])]
    def windows(Y,n,start,h,sig):
        for k in range(start,n):
            m=-h*k if n==62 else -R('.2')-h*k
            yield (-((Y-m)**2)/(2*sig**2)+m*q).exp()
    r.extend(windows(V,62,0,R('.164'),R('.164')*R('1.48')))
    a=M([diff((1-V.exp())**5*y) for y in r])
    b=M([diff((1-Y.exp())**4*y) for y in windows(Y,51,0,R('.195'),R('.26'))])
    return a,b


def curve_bank(site,v=None):
    f,i=site
    X=core.pentagon()
    result={}
    for j,name in enumerate(names[f]):
        if name=='8':
            continue
        incident=i in (j,(j+1)%5)
        if incident != (v is not None):
            continue
        key='48' if name in ('a','b','2') else name
        if incident:
            t=v.exp()
            c=t if i==j else 1-t
            h=t*R(".09")*(2 if key=="12" else 1)
        else:
            a=norm(g.sub(X[j],X[i]))
            c=a/(a+norm(g.sub(X[(j+1)%5],X[i])))
            h=R('.001')
        if key=='12':
            c=1-2*c
            if not incident and i==0:
                assert abs(c)<R('1e-55')
                c=h/16
        elif (name=='b')^(j>2):
            c=1-c
        c,h=c.mid(),h.mid()
        m,=list(g.candidates(key,c,h,28))
        vals=[]
        for x in g.proj(name,m[0])[:2]:
            vals.append(([Poly(x.p.coeffs())],x.e))
            for k in range(1,4):
                vals[-1][0].append(vals[-1][0][-1].derivative()*(R(1)/k))
        result[j]=c,h,vals
    return result


def location(site,t,c,s,bank):
    f,i=site
    X=core.pentagon()
    V=base.points()[f]
    x,y=X[i]
    x=x+t*(c+S([0,0,0,0,1]))
    y=y+t*(s+S([0,0,0,0,0,1]))
    _,d,W,H=core.reference(x,y)
    r=[((x-a)**2+(y-b)**2).sqrt() for a,b in X]
    pos=[sum(w*(v[l]-V[i][l]) for w,v in zip(W,V)) for l in (0,1)]
    for j,(center,h,vals) in bank.items():
        k=(j+1)%5
        a=r[j]/(r[j]+r[k])
        name=names[f][j]
        b=1-2*a if name=='12' else 1-a if (name=='b')^(j>2) else a
        z=(b-center)/h
        assert abs(z[0])<R(".4"),(site,j,z[0])
        p=z-z[0]
        p[0]=ZERO
        factor=H[j]/(a*(1-a))
        for l,(pol,err) in enumerate(vals):
            b0=[y(z[0])+R(0,err*2**i0) for i0,y in enumerate(pol)]
            w=b0[0]+p*(b0[1]+p*(b0[2]+p*b0[3]))
            if j>2 and l==1:
                w=-w
            pos[l]+=factor*(w-((1-a)*V[j][l]+a*V[k][l]))
    return [v/t for v in pos]


def small_modes(m):
    keep=[]
    tail=R(0)
    for (a,b,l,h,c,d,j),u in m.W.data:
        w=a+b*nu
        if w < R('3.7'):
            keep.append((w,l,h,c+d*nu,j,u))
        else:
            tail+=abs(u)*(R('3e-6')**(w-1))*34**l*2**h*(abs(c+d*nu)*R('.2')).exp()
    assert tail<R('1e-13'),tail
    return keep


def height(m,x,y,t,terms):
    # Normalized graph in units of reference radius. Enclose its third jet
    # by a simultaneous interval inclusion in the triangular power series.
    X,Y=m.xu*x+m.xv*y,m.yu*x+m.yv*y
    ds=S([0,0,0,0,1])
    dt=S([0,0,0,0,0,1])
    X=X+m.xu*ds+m.xv*dt
    Y=Y+m.yu*ds+m.yv*dt
    coef=[(a,b,c,d,j,u*t**(a-1)) for a,b,c,d,j,u in terms]
    def evalw(w):
        r,s=X-m.ax*w,Y-m.ay*w
        v=(r*r+s*s).log()/2
        h=(s/r).atan()
        return sum(z*(v*a).exp()*((v+t.log())**b if b else 1)*(h**c if c else 1)*
                   ((h*d).sin() if j else (h*d).cos()) for a,b,c,d,j,z in coef)
    a=S([0])
    for _ in range(6):
        a=evalw(a)
    a=S([x.mid() for x in a.coeffs()])
    pred=S([a[k]+R(0,'2e-21') for k in range(16)])
    image=evalw(pred)
    assert all(pred[k].contains(image[k]) for k in range(16))
    return {(i,j):(m.gu if (i,j)==(1,0) else m.gv if (i,j)==(0,1) else ZERO)+
            m.ic*image[4*i+5*j]*factorial(i)*factorial(j) for i,j in pairs}


def linear_data(T):
    m=T['corner']
    L=T['J'].inv()
    M0=M([[m.xu,m.yu],[m.xv,m.yv]])
    AT=L*M0
    U=M0.inv()
    return L,AT,U


def factorizations(t,sm):
    z=bundle
    f,i=t['f'],t['i']
    polar,bub,ab=power_rows(t,sm)
    pidx=[*range(11),*range(71,76)]
    bidx=list(range(25,51))
    a=dyadic(z['radial'][pidx])
    # Scalar polar amplitudes with fixed spatial vectors.
    p=[a*X for k,fr,X in polar]
    b=[dyadic(bub[bidx,l]) for l in range(len(ab))]
    rows=[x for r in p+b for x in r.tolist()]
    for x in sm:
        rows+=x.tolist()[3:]
    aff=t['affine'].tolist()
    for r in aff:
        for c in range(3):
            rows.append(r[N*c:N*(c+1)])
    rows.append([ZERO]*N if f else dyadic(z['trace'][3:4]).entries())
    L,_,_=linear_data(t)
    for c in range(3):
        grad=M([r[N*c:N*(c+1)] for r in aff])
        assert max(abs(r) for r in (
                   M(sm[c].tolist()[1:3])-L*grad*UNIT).entries())<R('1e-50')
    return pidx,bidx,[(k,fr) for k,fr,_ in polar]+[(2+a,[ZERO,ZERO,R(1)]) for a in ab],M(rows)


def regular_jets(c,s):
    return M([[comb(a,i)*factorial(i)*comb(b,j)*factorial(j)*c**(a-i)*s**(b-j) if a>=i and b>=j else ZERO
               for a,b in REG[3:]] for i,j in pairs])


def direct_angle(t,theta,info):
    i=t['i']
    s,c=(theta+pi+2*pi*i/5).sin_cos()
    A=columns(theta)
    Q=trial.rotation_jet(core.eye(2),c,s)
    P=[(Q*M(A[k]),fr) for k,fr in info]
    return c,s,P,regular_jets(c,s)


def geometry(t,site,r,cs,bank,terms):
    c,s=cs
    g.deg(16)
    X=location(site,r,c,s,bank)
    d=norm([a[0] for a in X])
    jac=abs(X[0][4]*X[1][5]-X[0][5]*X[1][4])
    assert R('.31')<d<R('.61') and jac>R('.1')
    A=core.physical_pullback(X)
    T=height(t['corner'],X[0][0],X[1][0],r,terms)
    D=core.strong_matrix(T)
    return d,jac,A,D,X


def node(t,theta,bank,terms,v,rad,angle,weight):
    r=v.exp()
    c,s,Q,T=angle
    d,jac,A,D,X=geometry(t,(t['f'],t['i']),r,(c,s),bank,terms)
    w=(weight*jac/d).sqrt()
    P=M([[a*w*(1 if j==0 else d) for a in row] for j,row in enumerate(D.tolist())])
    z=P.tolist()
    F=[M([row[i:i+10] for row in z])*A for i in [0,10,20]]
    U=[[],[],[]]
    a,b,nb,sc=rad
    for l,(block,fr) in enumerate(Q):
        p=F[2] if fr[2]==1 and fr[0]==0 and fr[1]==0 else F[0]*fr[0]+F[1]*fr[1]+F[2]*fr[2]
        for u,k in zip(U,(p*block*(b if l>=len(Q)-nb else a)).tolist()):
            u.extend(k)
    for row in F:
        for u,k in zip(U,(row*T).tolist()):
            u.extend([x*y for x,y in zip(k,sc)])
    # Act on the affine gradient of the reference first Taylor polynomial.
    for x in t['J'].inv().transpose().tolist():
        for row in F:
            for u,k in zip(U,row.tolist()):
                u.append(dot(k[1:3],x)/r.sqrt())
    U[0].append(-w*r.sqrt())
    U[1].append(ZERO)
    U[2].append(ZERO)
    return U


def direct_run(site,na,nl,nh):
    t=corner(site)
    terms=small_modes(t['corner'])
    sm=smooth(site)
    pidx,bidx,info,coeff=factorizations(t,sm)
    bank=curve_bank(site)
    g.deg(16)
    angles=[]
    L,AT,U=linear_data(t)
    for x,w in gl(-phi,phi,na):
        angle=direct_angle(t,x,info)
        a=norm((M([list(angle[:2])])*AT).entries())
        assert R('.31')<a<R('.61')
        angles.append((x,w,angle,R('-13.999')-a.log()))
    @lru_cache(None)
    def near(j):
        return curve_bank(site,R(j)/16)
    n=coeff.nrows()
    G=Z(n,n)
    C0=rounded(coeff)
    cn=M([[norm([abs(x).abs_upper() for x in row])] for row in coeff.tolist()])
    log(site,'strong start',n)
    half=R("-17.5")
    grid=gl(R(-32),half,nl)+gl(R(0),R(1),nh)
    rows=[]
    err=ZERO
    def basis(v,low):
        g.deg(4)
        y,b=radial(v)
        a=M([z if not low or j<11 else [ZERO]*4 for j,z in enumerate(y.tolist()) if j in pidx]).transpose()
        c=(M(4,len(bidx)) if low else M([z for j,z in enumerate(b.tolist()) if j in bidx]).transpose())
        r=v.exp()
        return a,c,14 if site[1] else 7,[(r/UNIT)**(i+j)/r**q for i,j in REG[3:]]
    for m,(u,wt) in enumerate(grid):
        if m<nl:
            v=u
            bank.update(near(round(float(16*v))))
            rad=basis(v,True)
        for theta,w,angle,top in angles:
            if m>=nl:
                v=half+u*(top-half)
                bank.update(near(round(float(16*v))))
                rad=basis(v,False)
                w=w*(top-half)
            rows.extend(node(t,theta,bank,terms,v,rad,angle,w*wt*(1+(site[1]!=0))))
        if len(rows)>=400 or m==len(grid)-1:
            W=M(rows)
            e=(W-W.mid())*cn
            err+=sum(x.rad()**2 for x in e.entries())
            H=fixed_mat(W.mid(),138)
            G+=H.transpose()*H
            rows=[]
        if m and m%20==0:
            log(site,'radial',m,len(grid))
    K=symm(contract(strip(G,276-B),C0))
    log('strong',site,estimate(K),err.sqrt())
    return tri(K),upper(err.sqrt())


NA,NL,NH=124,94,148

def direct_block(workers):
    with get_context("spawn").Pool(min(6,workers),initializer=init,initargs=(base.driver_data(),)) as pool:
        jobs=pool.starmap_async(direct_run,[(site,NA,NL,NH) for site in sites],chunksize=1)
        vals=rays(pool)
        pieces=jobs.get()
    X=sum((untri(blob) for blob,_ in pieces),Z(N,N))
    err=norm([R(err) for _,err in pieces])
    assert err<R("1e-12")
    log('uncut direct strong',estimate(X),err)
    return X,upper(err),vals


# Exact separated moments on the cone and packet cylinders.
# Positive-k exponentials are continued to the opposite half by conjugation.
MC,MP=150,356
def frequencies(m):
    width=R(14 if m==MC else 44)
    return [width/2*(1+(pi*(2*j+1)/(2*m)).cos()) for j in range(m)]


def interpolation(ks,m):
    ks0=frequencies(m)
    width=R(14 if m==MC else 44)
    weights=[(-1)**j*(pi*(2*j+1)/(2*m)).sin() for j in range(m)]
    rows=[]
    for k in ks:
        a=[v/(k-x) for x,v in zip(ks0,weights)]
        L=g.mul(1/sum(a),a)
        assert sum(map(abs,L))<8
        rows.append(L)
    return M(rows).transpose()


def link_data():
    data=[base.sample(i) for i in range(base.N)]
    frame=base.synthesis(data)[2]*dyadic(bundle['frame'])
    assert norm(dyadic(bundle['frame']).entries())<11
    assert all(abs(x)<1e5 for x in frame.entries())
    return data,frame


def spectral_map(site):
    d,e=R(2).rsqrt(),R(6).rsqrt()
    b,c,a=M([[d,e]]),M([[-d,e]]),M([[0,-2*e]])
    label=['A','U','A','D','A','U'][sites.index(site)]
    if label=='A':
        link=M([[0,0,d,e],[0,0,-d,e],[d,-d,0,0],[e,e,0,R(2)/3]])
        ids=[0,1,2,3]
    elif label=='D':
        link=M([[-1]])
        ids=[1]
    else:
        link=-b.transpose()*a-a.transpose()*b
        ids=[2,3]
    ident=core.eye(len(ids))
    vals=[-R(1),R(1),-R(1)/3]
    projs=[]
    for j,x in enumerate(vals):
        V=ident
        for k,y in enumerate(vals):
            if k!=j:
                V=V*(link-y*ident)*(1/(x-y))
        projs.append(V)
    assert base.sym_upper(sum(projs,M(len(ids),len(ids)))-ident)<R('1e-50')
    arms0=[]
    for h,j,name,key,side in arms(site):
        p={'a':-a,'b':b,'2':c}.get(name,M([[1]]))
        if site==(1,0) and h:
            p=-p
        i=['12','24','48'].index(key)
        index=ids.index(i)
        v=g.endB(key,side)
        k={'b':0,'2':2,'a':4}.get(name,0)
        U=M([v[k],g.mul((-1 if j>2 else 1),v[k+1])])
        arms0.append((h,index,p,U))
    return label,ids,projs,arms0


def nch(l):
    return [*range(l*50,l*50+50),*range(356+l*63,356+(l+1)*63)]


def band_bank():
    data,Y=link_data()
    L=interpolation([r[1] for r in data],MC)
    phases=[(r[3]*I*alpha).exp() for r in data]
    out={}
    for key in ['12','24','48']:
        for j in range(3):
            values=[]
            for r,e in zip(data,phases):
                phase=(I*r[1]*(-23-length[key].log())).exp()
                v=r[2]*phase*r[5][j]*r[8]/pi.sqrt()
                values.append((v,v/(1-e*e),-v*e/(1-e*e)))
            for h in range(3):
                # Barycentric change on the analytic exponential only.
                u=[v[h] for v in values]
                A=M([[a*b.real for a,b in zip(row,u)] for row in L.tolist()]+
                    [[a*b.imag for a,b in zip(row,u)] for row in L.tolist()])
                T=A*Y
                assert all(abs(x)<100 and x.rad()<R('1e-19') for x in T.entries())
                out[key,j,h]=T
        log('band',key)
    return out


def cone_amplitudes(site,bank):
    label,ids,projs,ar=spectral_map(site)
    m0=g.corners[site[0]][site[1]]
    W=(1+m0.gu*m0.gu+m0.gv*m0.gv).sqrt()
    out=[M(8*MC,N) for _ in range(4)]
    for l,k in enumerate(ids):
        key=['12','24','48','48'][k]
        for h0,j,p,b in ar:
            for typ in range(3):
                h=h0^(typ==2)
                a=p if typ else b
                weights=[]
                for G in projs:
                    col=M([[G[j+r,l]] for r in range(a.ncols())])
                    c=(a*col).entries()
                    weights.append([ZERO,ZERO,W*c[0],c[0]] if typ else
                                   [*c,m0.gu*c[0]+m0.gv*c[1],ZERO])
                for i,ww in enumerate(zip(*weights)):
                    if max(map(abs,ww))<R('1e-55'):
                        continue
                    P=sum((bank[key,s,typ]*w for s,w in enumerate(ww)),M(2*MC,113))
                    offset=(h+(0 if typ else 2))*2*MC
                    right=label=='U' or (label=='A' and k==1)
                    a0=nch(k)
                    b0=nch(k+3) if k else []
                    for r,row in enumerate(P.tolist()):
                        sign=(1 if right else -1)*(1 if r>=MC else -1)
                        ri=offset+(r+MC)%(2*MC)
                        for idx,x in zip(a0,row):
                            out[i][offset+r,idx]+=x
                        if k:
                            for idx,x in zip(b0,row):
                                out[i][ri,idx]+=sign*x
    return out


def packet_bank():
    # Gaussian Fourier integral on [0,44]. The first panel avoids the pole.
    ks=[(k,w) for a,b in zip([0,R('.25'),R('.75'),*range(1,44)],
                              [R('.25'),R('.75'),*range(1,45)]) for k,w in gl(R(a),R(b),36)]
    L=interpolation([k for k,w in ks],MP)
    out={}
    for key in ['12','24','48']:
        a=1 if key=='12' else 2
        for side in range(a):
            T=g.mv(g.frames[key if key!='48' else 'b'],trial.homogeneous(g,key,1 if key=='12' else side)[0])
            speed=norm(T)
            values=[]
            for k,w in ks:
                z=q+I*k
                e=(I*alpha*z).exp()
                v=(R('.23')*(2/pi).sqrt()*w*(-(R('.23')*k)**2/2+
                    I*k*(R('3.2')-23-speed.log())).exp()/(speed**q*(1-e*e)))
                t=(I*k*R('.155')).exp()
                row=[]
                for _ in range(119):
                    row.append(v)
                    v*=t
                values.append(row+g.mul(-e,row))
            Y=CM(values)
            re,im=(L*Y.real).tolist(),(L*Y.imag).tolist()
            U=M([row[:119] for row in re+im]+[row[119:] for row in re+im])
            assert all(abs(x)<10 and x.rad()<R('1e-45') for x in U.entries())
            out[key,side]=U
    return out


def packet_amplitudes(t,bank):
    # Nonzero in each frame of the corresponding endpoint packet block.
    rows=[]
    coeff=[]
    for h,j,name,key,side in arms((t['f'],t['i'])):
        fr=[v for a,v,Q,K in t['arm'] if a==h]
        V=bank[key,0 if key=='12' else side].tolist()
        if h:
            V=V[2*MP:]+V[:2*MP]
        n=(13 if key=='12' else 25)+150+119*side
        for v,r in zip(fr,bundle['ids_'+key]):
            rows.append((v,V))
            coeff.extend(dyadic(bundle['trace'][r[n:n+119]]).tolist())
    return [M([sum([g.mul(v[l],U[i]) for v,U in rows],[]) for i in range(4*MP)]) for l in range(3)],M(coeff)


# For complex coefficient rows b use Re(b exp(ikx) A). Store Re, Im
# adjacent by blocks. Moment rows use the *sum* and *difference* frequencies.
def angular_grid(theta,ks):
    cols=[]
    for p in range(4):
        h=p%2
        u=alpha-theta if h else theta
        for k in ks:
            z=q+I*k
            if p<2:
                v=(I*z*u).exp()
                row=[v*(I*z*(-1)**h)**j for j in range(4)]
            else:
                v=(-k*u).exp()
                row=[v*((-k)**j*(1-u/alpha)-(j*(-k)**(j-1)/alpha if j else 0))*(-1)**(h*j)
                     for j in range(4)]
            cols.append(trial.combine(row,z,0))
    return CM(cols).transpose()


def angular_product(ks,n):
    r=[]
    for theta,w in gl(ZERO,alpha,n):
        v=angular_grid(theta,ks)
        r.extend([g.mul((wt*w).sqrt(),row) for row,wt in zip(v.tolist(),mult)])
    y=CM(r)
    A=fixed_mat(y.real,165)
    B0=fixed_mat(y.imag,165)
    c,e,d=(scale(x,330) for x in [A.transpose()*A,B0.transpose()*B0,A.transpose()*B0])
    return CM(c+e)+CM(d-d.transpose())*I,CM(c-e)+CM(d+d.transpose())*I


def radial_integral(h,p,x):
    if x.is_zero() and p.is_zero():
        return 2*h
    z=p+I*x
    return ((h*(z-p)).exp()-(-h*(z+p)).exp())/z


def gram_entry(V,W,ri,rj,i,j,m):
    V=V/2
    W=W/2
    ri[i][j]=(V.real+W.real)
    ri[i][j+m]=(-V.imag-W.imag)
    rj[i][j]=(V.imag-W.imag)
    rj[i][j+m]=(V.real-W.real)


def pairkernel(ks,a,b,r0,r1,x=None,y=None):
    m=len(ks)
    p=R('1.28') if r1 else ZERO
    h=R('9.001')
    # a,b indicate the two arm labels. For pure exponentials the rotating
    # angular derivatives are i^j times a falling factorial.
    def rising(k):
        z=q+I*k
        return [C(1),z,z*(z-1),z*(z-1)*(z-2)]
    H=[rising(k) for k in ks]
    e=[(I*alpha*(q+I*k)).exp() for k in ks]
    eps=(-1)**(a+b)
    rows=[[None]*(2*m) for _ in ks]
    bottom=[[None]*(2*m) for _ in ks]
    for i,k in enumerate(ks):
        for j,l in enumerate(ks):
            if x is None:
                # integrate exp(i*z*theta) from each arm. On opposite
                # arms the ordinary zero derivative also has a removable diagonal.
                if eps>0:
                    ca=(1-e[i].conjugate()*e[j])/(k+l)
                    cb=(1-e[i]*e[j])/(k+l-3*I)
                else:
                    ca=(e[j]-e[i].conjugate())/(k-l+3*I)
                    cb=(e[j]-e[i])/(k-l) if i!=j else alpha*e[i]
                w=r1 if r1 else [1]*4
                delta=sum(2**d*w[d]*H[i][d].conjugate()*H[j][d] for d in range(1,4)) if eps>0 else ZERO
                beta=sum(2**d*w[d]*H[i][d]*H[j][d] for d in range(1,4)) if eps<0 else ZERO
                ca*=w[0]+delta
                cb*=w[0]+beta
            else:
                ca,cb=x[m*a+i,m*b+j],y[m*a+i,m*b+j]
            v=radial_integral(h,p,l-k if i!=j else ZERO)*ca
            u=radial_integral(h,p,l+k)*cb
            gram_entry(v,u,rows,bottom,i,j,m)
    return rounded(M(rows+bottom))


def join(blocks):
    return Z([sum(row,[]) for block in blocks for row in zip(*(x.tolist() for x in block))])


def kernels(packet):
    m=MP if packet else MC
    ks=frequencies(m)
    if packet:
        z0,z1=[pairkernel(ks,0,h,None,None) for h in (0,1)]
        zz=symm(join([[z0,z1],[z1,z0]]))
    else:
        x,y=angular_product(ks,64)
        z0,z1,t0,t1,u0,u1=[pairkernel(ks,a,b,None,None,x,y) for a,b in [(0,0),(0,1),(0,2),(0,3),(2,2),(2,3)]]
        zz=symm(join([[z0,z1,t0,t1],[z1,z0,t1,t0],[t0.transpose(),t1.transpose(),u0,u1],
                      [t1.transpose(),t0.transpose(),u1,u0]]))
    f0,f1=[pairkernel(ks,0,h,None,WF if not packet else WP) for h in (0,1)]
    ff=symm(join([[f0,f1],[f1,f0]]))
    log('kernels',packet,zz.nrows(),ff.nrows())
    return zz,ff


WF=[1,12,6,1]
WP=[1,8,8,1]

def packet_site(site,K,L,bank):
    t=corner(site)
    V,A=packet_amplitudes(t,bank)
    C0=rounded(A)
    G=Z(A.nrows(),A.nrows())
    F=Z(A.nrows(),A.nrows())
    for v in V:
        Q=rounded(v)
        G+=contract(K,Q)
        F+=contract(L,Q)
    z=symm(contract(G,C0))*(1+(site[1]!=0))
    f=symm(contract(F,C0))*(1+(site[1]!=0))
    log('packet',site,estimate(z),estimate(f))
    return z,f


def chart_expansion(t):
    # Degrees nu and 2 after the outgoing linear map. The incident
    # nonconstant quotient terms have angular factors L_j(xi/|xi|).
    f,i=t['f'],t['i']
    v=base.points()[f]
    X=core.pentagon()
    g.deg(16)
    x,y=X[i]
    loc,D,W,H=core.reference(S([x,0,0,0,1]),S([y,0,0,0,0,1]))
    quad=[sum((v1[l]-v[i][l])*w for v1,w in zip(v,W)) for l in range(2)]
    bank=curve_bank((f,i))
    Y=[]
    for j in range(5):
        k=(j+1)%5
        if i in (j,k):
            h=int(j!=i)
            step=g.sub(t['L'].tolist()[h],g.sub(v[(i+1-2*h)%5],v[i]))
            Y.append((h,step))
        elif names[f][j]=='8':
            continue
        else:
            a=norm(g.sub(X[j],X[i]))
            a=a/(a+norm(g.sub(X[k],X[i])))
            name=names[f][j]
            p=1-2*a if name=='12' else 1-a if (name=='b')^(j>2) else a
            c,w,models=bank[j]
            u=[poly[0]((p-c)/w)+R(0,err) for poly,err in models]
            if j>2:
                u[1]=-u[1]
            step=[(z-(1-a)*b-a*d)/(a*(1-a)) for z,b,d in zip(u,v[j],v[k])]
        for l in range(2):
            quad[l]+=H[j]*step[l]
    mat=M([[h[k] for k in (8,9,10)] for h in quad])
    assert max(map(abs,mat.entries()))<1
    return mat,[g.add(t['Y'][h][1],z) for h,z in sorted(Y)]


def tangent_map(t):
    L,AT,U=linear_data(t)
    rows=t['L']*M([[t['corner'].xu,t['corner'].yu],[t['corner'].xv,t['corner'].yv]])
    d,e=rows.tolist()
    a,b=g.unit(d)
    c,s=g.unit(e)
    assert abs(a*c+b*s+R(1)/3)<R('1e-50')
    h=1 if a*s-b*c>0 else -1
    rot=M([[a,-b*h],[b,a*h]])
    return AT*rot


def direct_model(t):
    site=t['f'],t['i']
    sm=smooth(site)
    chart,ray=chart_expansion(t)
    polar,_,_=power_rows(t,sm)
    P=[nu,nu,2,2*nu-1,2*nu-1,2*nu-1,nu+1,3*nu-2,2*nu,2*nu]
    lg=[0,1,0,0,1,2,0,0,0,1]
    A=dyadic(bundle['radial'][:10])
    # Each shape represents exp((n-3/2)*(s+14)) (s+14)^l.
    # Coefficients of 2t powers are kept dyadic until the radial change.
    ang={}
    for k,fr,Q in polar:
        rows=A*Q
        if k not in ang:
            ang[k]=[M(10,N) for _ in range(3)]
        for c in range(3):
            ang[k][c]+=rows*fr[c]
    aff=t['affine'].tolist()
    slope=[M([r[l*N:(l+1)*N] for r in aff]) for l in range(3)]
    model=[]
    for j,(p,logdeg) in enumerate(zip(P,lg)):
        for h in range(logdeg+1):
            for k in sorted(ang):
                model.append((p,h,'p',k,logdeg,
                              [r.tolist()[j] for r in ang[k]]))
    for h in range(2):
        for p,value in [(nu,t['Y'][h][0]),(R(2),ray[h])]:
            model.append((p,0,'y',h,0,[(-M([value])*r).entries() for r in slope]))
    tail=R(0)
    for j,(a,b) in enumerate(REG[3:]):
        r=[M([v.tolist()[j+3]]) for v in sm]
        if a+b>3:
            # Direct physical jets at t<=2.8e-6. Include the inverse
            # angular linear map and scaled derivatives through three.
            tail+=norm([x.abs_upper() for w in r for x in w.entries()])*(R('2.8e-6')/UNIT)**(a+b)*(
                (a+b)**3*R('2.8e-6')**(-q))
            continue
        c=[x*(1/UNIT**(a+b)) for x in r]
        if a+b==2:
            for l in range(3):
                c[l]-=M([chart.transpose().tolist()[b]])*slope[l]
        model.append((R(a+b),0,'s',(a,b),0,[m.entries() for m in c]))
    log('smooth higher',site,tail)
    assert tail<R('.001')
    return model,tail


def design_angle(t,model,theta,J):
    s,c=theta.sin_cos()
    X=M([[c,s],[-s,c]])*J
    a,b=X.tolist()[0]
    rho=norm([a,b])
    u,w=a/rho,b/rho
    v=pi+2*pi*t['i']/5
    si,co=v.sin_cos()
    assert u*co+w*si>0
    beta=((w*co-u*si)/(u*co+w*si)).atan()
    L=legendre(beta)
    # Rotate tangent derivatives into radial derivatives on the reference.
    G=trial.rotation_jet(X,u,w)
    ray=(M([[u,w],[-w,u]])*t['T'].inv()).tolist()
    z=2*rho
    cols=[]
    for p,h,kind,j,k,_ in model:
        if kind=='s':
            i,l=j
            vv=[comb(i,x)*factorial(x)*comb(l,y)*factorial(y)*u**(i-x)*w**(l-y)
                if x<=i and y<=l else ZERO for x,y in pairs]
            # These derivatives are in the fixed reference axes.
            vv=(trial.rotation_jet(core.eye(2),u,-w)*M([vv]).transpose()).entries()
        elif kind=='y':
            x,y=[r[j] for r in ray]
            vv=trial.combine([x,y,-x,-y],p,0)
        else:
            b0=z.log()-14
            V=[trial.combine(L[j],p,j0) for j0 in range(k-h+1)]
            vv=[sum(comb(k,l)*comb(k-l,h)*b0**(k-l-h)*v0[l] for l in range(k-h+1))
                for v0 in zip(*V)]
        weight=(z if kind=='p' else rho)**p*(-14*(p-q)).exp()*(R(1)/4096 if kind=='p' else 1)
        cols.append([weight*y/rho**(a1+b1) for y,(a1,b1) in zip(vv,pairs)])
    return G*M(cols).transpose()


def moment(z,h,lo,hi):
    # integral of exp(z*y)*y^h over [lo,hi] with real(z)>0
    def prim(y):
        return (z*y).exp()*sum((-1)**k*(factorial(h)//factorial(h-k))*y**(h-k)/z**(k+1)
                               for k in range(h+1))
    return prim(hi)-prim(lo)


def design_products(t,model):
    # Coefficients in matched tangent coordinates. Only the product of
    # angular and radial moments enters the final rectangular Gram.
    J=tangent_map(t).inv()
    T=[]
    for theta,w in gl(ZERO,alpha,ANG):
        H=design_angle(t,model,theta,J)
        T.extend([g.mul((w*k).sqrt(),row) for row,k in zip(H.tolist(),mult)])
    T=rounded(M(T))
    V=angular_common()
    gram=scale(T.transpose()*T,2*B)
    both=scale(V.transpose()*T,2*B)
    ks=frequencies(MC)
    # Integrate through the common enlarged cylinder.
    lo,hi=R('-18.001'),R('.001')
    m=len(model)
    G=Z(m,m)
    U=Z(8*MC,m)
    cache={}
    for i,(p,h,*_) in enumerate(model):
        key=str(p),h
        if key not in cache:
            R0=[moment(p-q+I*k,h,lo,hi)*(9*I*k).exp() for k in ks]
            R1=[moment(p+y-3,h+j,lo,hi) for y,j,*_ in model]
            cache[key]=R0,R1
        R0,R1=cache[key]
        for j,y in enumerate(R1):
            r=gram[i,j]*y
            assert r.rad()<R('1e-25')
            G[i,j]=fixed(r.mid(),B)
        for a in range(4):
            for j,y in enumerate(R0):
                v=y*C(both[MC*a+j,i],both[(4+a)*MC+j,i])
                assert v.real.rad()<R('1e-25') and v.imag.rad()<R('1e-25')
                U[2*MC*a+j,i]=fixed(v.real.mid(),B)
                U[(2*a+1)*MC+j,i]=fixed(-v.imag.mid(),B)
    return G,U


ANG=145
@lru_cache(None)
def angular_common():
    ks=frequencies(MC)
    V=[]
    for theta,w in gl(ZERO,alpha,ANG):
        A=angular_grid(theta,ks)
        V.extend([g.mul((w*k).sqrt(),row) for row,k in zip(A.tolist(),mult)])
    H=CM(V)
    return join([[fixed_mat(H.real,150),fixed_mat(H.imag,150)]])


def joint_site(site,K,L,bank):
    t=corner(site)
    model,tail=direct_model(t)
    log('model',site,len(model))
    G,U=design_products(t,model)
    A=cone_amplitudes(site,bank)
    mult0=1+int(site[1]>0)
    F=symm(contract(L,M(A[3].tolist()[:4*MC])))*mult0
    Z0=Z(N,N)
    D0=Z(N,N)
    C0=Z(N,N)
    for l in range(3):
        coeff=M([g.mul(4096 if a[2]=='p' else 1,a[5][l]) for a in model])
        Q=rounded(coeff)
        W=rounded(A[l])
        D0+=contract(G,Q)
        C0+=contract(K,W)
        J=strip(W.transpose()*strip(U*Q,B),B)
        Z0+=J+J.transpose()
    Z0=symm(Z0+D0+C0)*mult0
    log('matched',site,estimate(Z0),estimate(F),estimate(D0),estimate(C0))
    return Z0,F,symm(D0)*mult0,symm(C0)*mult0,upper(tail)


def site_fields(site):
    global bundle
    flint.ctx.threads=1
    bundle=np.load(trial.DESIGN,allow_pickle=False)
    Zc,Fc,D,Q,err=joint_site(site,*cone_blocks)
    Zp,Fp=packet_site(site,*packet_blocks)
    return [tri(U) for U in [Zc,Fc,D,Q,Zp,Fp]],err


def cylinders(workers):
    global cone_blocks,packet_blocks
    init(base.driver_data())
    cone_blocks=(*kernels(False),band_bank())
    angular_common()
    packet_blocks=(*kernels(True),packet_bank())
    log("shared operators ready")
    # Only read in the children. Each archive reader owns a distinct fd.
    sums=[Z(N,N) for _ in range(6)]
    errors=[]
    with get_context('fork').Pool(min(workers,6)) as pool:
        for matrices,e in pool.imap(site_fields,sites):
            errors.append(e)
            for i,v in enumerate(matrices):
                sums[i]+=untri(v)
    angular_common.cache_clear()
    del cone_blocks,packet_blocks
    log('cylinder totals',[estimate(X) for X in sums])
    return sums,errors


def locked_bounds(m):
    def conv(x,y):
        return [sum(comb(j,k)*x[j-k]*y[k] for k in range(j+1)) for j in range(5)]
    r=R(-14).exp()
    rem=[ZERO]*5
    for (a,b,l,h,c,d,j),u in m.W.data:
        n=a+nu*b
        v=c+nu*d
        if n<R('2.1'):
            assert (a,b) in [(0,1),(2,0)]
            continue
        assert n>R('2.28') and 14*(n-R('1.64'))>l
        f=conv(*[[abs(math.prod((n+sign*v)/2-i for i in range(k))) for k in range(5)]
                 for sign in (-1,1)])
        for x in [15]*l+[R('1.1')]*h:
            f=conv(f,[x,1,1,2,6])
        rem=g.add(rem,[abs(u)*v0*r**(n-R('1.64'))*R('1.003')**n/R('.997')**k for k,v0 in enumerate(f)])
    return rem


def extend():
    import c1_caps_strips_and_c2_tile as deep
    d,sp,co=base.driver_data()
    g.init(d,sp,co)
    archive=HERE.parents[1]/'experiments/results/S20v2_gate20a2a_surrogate_certificate.json'
    assert core.sha(archive)==g.SHA[2]
    deep.setup(d,sp[1],co,core.read(archive)['corner_cap_proof_mpiv']['ray_enclosure_cert']['rays'])
    r=R(-14).exp()
    deep.capR=r
    deep.m=r**(nu-R('1.64'))
    deep.l=r**R('.36')
    deep.e=r**R('.64')
    rem=[max(v.abs_upper() for v in w) for w in zip(*(locked_bounds(g.corners[f][i]) for f,i in sites))]
    return deep,rem


def cap_guards():
    deep,rem=extend()
    r=deep.capR
    e=deep.e
    assert e<R('.000129')
    tol=list(map(R,['.000013','.00003','.00004','.000012','.000009']))
    assert all(x<y for x,y in zip(rem,tol))
    assert all(abs(c)<R('.131') and abs(q0)<R('.042') for _,c,q0,*_ in deep.frames)
    # Errors in the two Hermite coefficients about their two retained
    # powers. The arclength and logistic calculation is given in the report.
    D=list(map(R,['.001','.0011','.0013','.0016']))
    G=list(map(R,['.0016','.0029','.0045','.0075']))
    results=[]
    for j,fr in enumerate(deep.frames):
        top=[ZERO]*8
        for k in range(384):
            for inv in ([ZERO,R('2.1')] if j==0 else [ZERO]):
                v=deep.cap_test(j,R(k)/384,R(k+1)/384,D,G,inv)
                top=[max(x,t.abs_upper()) for x,t in zip(top,v)]
        results.append([upper(x) for x in top])
    deep.m=deep.l=R('1e-16')
    extra=[]
    for j in range(6):
        top=[ZERO]*8
        for k in range(64):
            v=deep.cap_test(j,R(k)/64,R(k+1)/64,D,G,ZERO)
            top=[max(x,t.abs_upper()) for x,t in zip(top,v)]
        extra.append([upper(x) for x in top])
    for rows,budget in [(results,['.45','1.16','.68','1.74','.12','.29','.68','1.41']),
                        (extra,['.014','.053','.026','.11','.003','.006','.018','.065'])]:
        assert all(max(col)<R(b) for col,b in zip(zip(*rows),budget)),rows
    return dict(cap=results,arm_errors=extra,locked=list(map(upper,rem)))


def check_ray(key,side,j):
    # Center plus half-step in the P9-A curve coordinate. The variable
    # x in [-1/2,1/2] runs over the full log-distance cell.
    lo=(-R(33)+R(j)/16).exp().lower()
    hi=(-R(33)+R(j+1)/16).exp().upper()
    h=hi-lo
    c=(lo+hi)/2
    sign=1-2*side
    if key=='12':
        start,end=g.A,[ZERO,-g.bk,g.ak]
        a,b=1-2*c,h*2
        sign=-1
    else:
        start,end=([g.D,g.A] if key=='24' else [g.A,g.U])[::sign]
        a,b=side+sign*c,h
    T,U,V=trial.homogeneous(g,key,side)
    (data,)=g.candidates(key,a,b,32)
    pos,graphs=data[:2]
    near=g.TM(S([c,sign*h]))
    pw=(near.log()*nu).exp()
    chord=g.sub(end,start)
    x=R(0,'.5')
    residual=[]
    for k,y in enumerate(pos):
        d=y-start[k]-near*T[k]-pw*U[k]-near**2*V[k]+pw*near*U[k]+near**3*(V[k]+T[k]-chord[k])
        d=d*(1/(near*(1-near)))
        residual.append([d.eval(x,l)*lo**(-R('1.28'))*(hi/h)**l for l in range(4)])
    out=[norm([a.abs_upper() for a in row]).abs_upper() for row in zip(*residual)]
    # Trace recovery on the same cell, analytic on the 3/4 disk.
    tr=g.trace_models(key,pos,graphs)[0]
    tip=g.endB(key,1 if key=='12' else side)
    delta=[z-v for a0,b0 in zip(tr,tip) for z,v in zip(a0,b0)]
    sizes=[]
    for l in range(4):
        bounds=[]
        for u in delta:
            y=Poly(u.p.coeffs())
            for _ in range(l):
                y=y.derivative()
            bounds.append((y(R(0,R(2)/3)).abs_upper()+u.e*factorial(l)*3**l)*
                          (hi/(R('.75')*h))**l/lo**R('.64'))
        sizes.append(norm(bounds).abs_upper())
    return out+sizes


def ray_job(arg):
    key,side,chunk=arg
    top=[ZERO]*8
    for j in range(chunk*41,chunk*41+41):
        h=check_ray(key,side,j)
        top=[max(a,b) for a,b in zip(top,h)]
    log('ray',key,side,chunk)
    return list(map(upper,top))


def defect_rows(deep,ix,theta,mode):
    # First variation of the harmonic operator at the matched cylinder.
    # Outgoing arm zero is the positive-angle bisector ray exactly at F2 A.
    gamma,c,y,arms0,_,_=deep.frames[ix]
    rev=ix==4
    if rev:
        theta=alpha-theta
    n=nu if mode==0 else R(2)
    t=theta/alpha
    polar=theta-alpha/2
    s,b=polar.sin_cos()
    h=[{k:ZERO for k in pairs} for l in range(2)]
    for j,(sign,arm) in enumerate(zip([-1,1],arms0)):
        T=[(alpha/2).cos(),sign*(alpha/2).sin()]
        In=g.mul(-sign,[-T[1],T[0]])
        f,a=(t if not j else 1-t),-sign/alpha
        H=[(1+2*f)*(1-f)**2,6*f*(f-1)*a,6*(2*f-1)*a*a,12*a**3]
        K=[alpha*f*(1-f)**2,alpha*(1-f)*(1-3*f)*a,alpha*(6*f-4)*a*a,6*alpha*a**3]
        v=c*sign if not mode else y
        other=ZERO
        if arm is not None:
            x,d,k=arm
            other=x*v
            if d is not None:
                z,w=k
                other+=d*(deep.frames[z][1]*w if not mode else deep.frames[z][2])
        f0,i=sites[ix]
        edge=names[f0][(i-(j^rev))%5]
        inv=1/length[edge if edge in length else '48'] if mode else ZERO
        U=g.sub(g.add(g.mul(other,In),g.mul(v,gamma)),g.mul(inv,T))
        V=g.sub(g.mul(-n*other,T),g.mul(2*inv,In))
        for l in range(2):
            for i,j1 in pairs:
                h[l][i,j1]+=deep.fall(n,i)*(U[l]*H[j1]+V[l]*K[j1])
    a0,b0=(nu*polar).sin_cos()
    vals=[c*a0,c*nu*b0,-c*nu**2*a0,-c*nu**3*b0] if not mode else [y,ZERO,ZERO,ZERO]
    for l in range(2):
        for i,j in pairs:
            h[l][i,j]-=gamma[l]*deep.fall(n,i)*vals[j]
    jets=[deep.tocart(a) for a in h]
    def val(i,j,k):
        return dot([x[i][j] for x in jets],([b,s],[-s,b])[k])
    def linear(j,k=0):
        return [[val(j,a+k,d)+val(j,d+k,a) for d in range(2)] for a in range(2)]
    def drift(j,k=0):
        return [val(j,k,l)+val(j,k+2,l) for l in range(2)]
    def row(E,b):
        return [ZERO,*b,E[0][0],2*E[0][1],E[1][1]]+[ZERO]*4
    F0=row(linear(1),drift(2))
    F=[F0]
    for k in range(2):
        a=row(linear(2,k),drift(3,k))
        for i,(x,y) in enumerate(pairs[:6]):
            a[i+1+x+y+k]+=F0[i]
        F.append(a)
    return M([[z*(-1)**(j*rev) for z,(i,j) in zip(row,pairs)] for row in F])


def force_basis(site):
    deep=cap_data
    ix=sites.index(site)
    ks=frequencies(MC)
    values=[]
    for theta,w in gl(ZERO,alpha,64):
        rv=[]
        U=CM([row[:2*MC] for row in angular_grid(theta,ks).tolist()])
        for mode in (0,1):
            D=defect_rows(deep,ix,theta,mode)
            rv.append((CM(D)*U*w.sqrt()).tolist())
        values.extend([a+b for a,b in zip(*rv)])
    Y=CM(values)
    assert all(abs(x.real)<10**5 and abs(x.imag)<10**5 and
               x.real.rad()<R('1e-18') and x.imag.rad()<R('1e-18') for x in Y.entries())
    A=fixed_mat(Y.real.mid(),158)
    B0=fixed_mat(Y.imag.mid(),158)
    c,e,d=(scale(x,316) for x in [A.transpose()*A,B0.transpose()*B0,A.transpose()*B0])
    T=CM(c+e)+CM(d-d.transpose())*I
    S0=CM(c-e)+CM(d+d.transpose())*I
    # y = u+14. The two defects have factors exp((nu-1)*u), exp(u).
    # The common e^(-14*(nu-1)) is included after contracting the form.
    Z0=Z(4*MC,4*MC)
    for a in range(2):
        for b in range(2):
            L=Z(2*MC,2*MC)
            for j in range(3):
                r=(nu-1)*(2-j)+j
                scale0=(-14*j*(2-nu)).exp()
                mat=[[None]*(2*MC) for _ in range(2*MC)]
                for h,k in enumerate(ks):
                    for i,l in enumerate(ks):
                        rows=[((2*t+a)*MC+h,(2*(j-t)+b)*MC+i) for t in range(2) if 0<=j-t<=1]
                        v=scale0*sum(T[x,y] for x,y in rows)*radial_integral(R(9),r,l-k if i!=h else ZERO)
                        u=scale0*sum(S0[x,y] for x,y in rows)*radial_integral(R(9),r,l+k)
                        gram_entry(v,u,mat,mat[MC:],h,i,MC)
                L+=rounded(M(mat))
            for i in range(2*MC):
                for j in range(2*MC):
                    Z0[2*MC*a+i,2*MC*b+j]=L[i,j]
    A=cone_amplitudes(site,force_bank)[3]
    K=symm(contract(symm(Z0),M(A.tolist()[:4*MC])))*(1+int(site[1]!=0))
    log("cone variations",site,estimate(K))
    return tri(K)


def first_variation(workers):
    global cap_data,force_bank
    cap_data,_=extend()
    force_bank=band_bank()
    with get_context('fork').Pool(min(workers,6)) as pool:
        A=sum((untri(y) for y in pool.imap(force_basis,sites)),Z(N,N))
    del force_bank
    log('joint cone variation',estimate(A))
    return A


def rays(pool):
    tasks=[('12',0),('24',0),('24',1),('48',0),('48',1)]
    parts=pool.map(ray_job,[(k,s,j) for k,s in tasks for j in range(8)],chunksize=1)
    vals=[[max(row) for row in zip(*parts[j:j+8])] for j in range(0,40,8)]
    assert all(all(R(v)<R(b) for v,b in zip(row,[
        '.015','.02','.006','.006','.007','.005','.002','.003'])) for row in vals)
    return vals


def bubble_bound():
    # Integrate through the full outer reference circle for this error only.
    V=[]
    for v,w in gl(R('-17.5'),R('-12.8'),148):
        g.deg(4)
        _,b=radial(v)
        V.append([w.sqrt()*x for row in b.tolist()[25:] for x in row])
    T=M(V)
    R0=T.transpose()*T
    A=M(56,56)
    for x,w in gl(-phi,phi,24):
        U=M([sum(row,[]) for row in zip(*columns(x)[2:16])])
        W=M([g.mul(w*k,row) for row,k in zip(U.tolist(),mult)])
        A+=U.transpose()*W
    # At reference radius t, conversion to tangent radius a*t and
    # inclusion of the area weight give a scalar majorant by order.
    prices=[]
    for f,i in sites:
        ids=list(range(14) if i else range(f,14,2))
        nr=len(ids)
        U=dyadic(bundle[f'bubble_{f}_{i}'][25*nr:])
        V=U*U.transpose()
        area=abs(tangent_map(corner((f,i))).det())
        W=M([[A[4*l+p,4*m+q] for l in ids for m in ids] for p in range(4) for q in range(4)])
        K=M([[R0[4*l+p,4*m+q] for p in range(4) for q in range(4)]
             for l in range(26) for m in range(26)])*W
        x=sum(K[j*26+k,l*nr+m]*V[j*nr+l,k*nr+m] for j in range(26) for k in range(26)
              for l in range(nr) for m in range(nr))
        # Max a^(j-5/2) ||T^-1||^j over orders 0 through 3.
        prices.append(26*(x*area*(1+(i>0))).sqrt())
    log('bubble trace',norm(prices))
    return [upper(x) for x in prices]


def flat_bounds(t):
    chart,ray=chart_expansion(t)
    L=tangent_map(t)
    h=L*L.transpose()
    a=(h[0,0]+h[1,1])/2
    b=(a*a-h.det()).sqrt()
    assert 1/(a-b).sqrt()<R('3.2') and (a+b).sqrt()<R('.60')
    assert ((a+b)/(a-b)).sqrt()<R('1.56')
    J=L.inv()
    j0=t['T'].inv()
    top=[ZERO]*4
    for k in range(256):
        x=phi*(R(2*k+1,1)/256-1)
        s,c=(pi+2*pi*t['i']/5+x).sin_cos()
        T=(M([[c,s],[-s,c]])*j0).tolist()
        rho=1/g.norm((M([[c,s]])*J.inv()).entries())
        H=trial.rotation_jet(J,c,s)
        a0=M([[c*c,2*c,2*s,2,0,0,0,0,0,0],
              [c*s,s,c,0,1,0,0,0,0,0],[s*s,0,2*s,0,0,2,0,0,0,0]])
        a0[0,2]=ZERO
        Y2=trial.rotation_jet(J,R(1),ZERO)*(chart*a0).transpose()
        ns=[]
        for l in [0,1]:
            p=nu if not l else R(2)
            v=M([trial.combine([u,w,-u,-w],p,0) for u,w in zip(*T)])
            L=M(ray if l else [x[0] for x in t['Y']])
            A=H*(L.transpose()*v).transpose()
            if l:
                A+=Y2
            ns.append([norm([A[j,h].abs_upper()*R(mult[j]).sqrt() for j in range(i*(i+1)//2,
                      (i+1)*(i+2)//2) for h in [0,1]])*rho**(p-i)*R('8.4e-7')**(p-R('1.64'))
                      for i in range(4)])
        top=[max(a,(b+c).abs_upper()) for a,b,c in zip(top,*ns)]
    return list(map(upper,top))


def checked_inputs():
    pins,bulk,charts,curves,prior=core.pinned()
    core.conditions(bulk,charts,curves,prior)
    for k,v in PINS.items():
        p=(HERE/k).resolve()
        digest=core.sha(p)
        assert digest==v,k
        pins[str(p.relative_to(core.ROOT))]=digest
    init(base.driver_data())
    assert trial.validated_design(bundle)==prior['design']
    return pins,prior


def geometry_proof():
    init(base.driver_data())
    stats=cap_guards()
    A=[flat_bounds(corner(site)) for site in sites]
    assert all(max(v)<R(b) for v,b in zip(zip(*A),['.15','.26','.20','.27'])),A
    bubbles=bubble_bound()
    assert norm(list(map(R,bubbles)))<R('.224')
    stats.update(reference=A,bubble_trace_norms=bubbles)
    return stats


DEFECT=R('3.211e-14')
def verified(X,bits,digits=2,error=ZERO):
    # The proposed threshold is disposable. Only the strict Arb congruence
    # certifies the result. No binary64 eigenvector is used in the Gram.
    k=10**digits
    price=R(math.ceil(k*estimate(X,bits)[0])+1)/k
    return core.spectral(X,bits,price,error,DEFECT)


def majorant(terms,unit,charge,common=R(1)):
    # For every input, Cauchy with the given positive weights. Round up
    # complete PSD terms, including their individual diagonal errors.
    total=sum(R(w) for _,_,_,w,_ in terms)+R(unit)
    k=80
    form=Z(N,N)
    table={}
    budget=R(charge)**2/R(unit)*total*common**2
    for name,X,c,w,eps in terms:
        a=upper_tick(c*c*common**2*total/R(w),k)
        form+=X*a
        table[name]=dict(integer=str(a),exponent=-k,gram_error=eps,weight=w,operator_factor=upper(c))
        budget+=R((a,-k))*R(eps)
    form=strip(form,k)
    # Include the N ulps needed for componentwise downward shifts.
    b=upper_tick(budget,B)+N
    for i in range(N):
        form[i,i]+=b
    pricing=dict(terms=table,common=upper(common),identity_norm=charge,identity_weight=unit,
                 diagonal_integer=str(b),diagonal_exponent=-B,spectral_error=0)
    return form,pricing


def finish(pins,prior,direct,unc,raytable,mats,err,var,workers):
    assert R(unc)<R('1e-12') and max(map(R,err))<R('1.3e-8')
    guards=geometry_proof()
    guards.update(endpoint=raytable,strong_node_radius=unc,smooth_tail=err)
    flint.ctx.threads=workers
    H,F,D,A,P,Q=mats
    reg=core.spectral(D,B,R(10),R('.00001'))
    cone=core.spectral(A,B,R(17),R('.00001'))
    guards.update(regular_gram=reg,cone_gram=cone)
    ez='3.5'
    ef='.000008'
    GZ,pz=majorant([
        ('joint',H,R(1),'17.32','.00001'),
        ('packet',P,R(1),'1.59','.00001')],ez,ez,R('1.055'))
    e=R('-8.96').exp()
    GF,pf=majorant([
        ('direct',direct,R(1),'.000382','1e-16'),
        ('linear',var,R('1.02')*(-14*(nu-1)).exp(),'.000125','.00001'),
        ('nonlinear',F,R('.19')*e,'.000215','.00001'),
        ('packet',Q,R('2.2')*e,'.000463','.00001')],ef,ef)
    log('assembled',estimate(GZ),estimate(GF))
    cert=dict(status='[PROVED]',bits=224,fixed_signed_bits=192,columns=N,
        source_sha256=core.sha(Path(__file__).resolve()),pins=pins,
        domain=dict(u=[-32,-14],theta=['0','acos(-1/3)'],faces=['F1','F2'],
                    multiplicity=[1,2,2],affine_block=False,cutoff=1),
        partition=dict(rectangles=6,cap_angular=384,cap_error_angular=64,reference_angular=256,
            endpoint_panels=[328]*5,direct_angle=NA,direct_radial=[NL,NH],
            direct_nodes=6*NA*(NL+NH),direct_join='-17.5',
            angular_cone=64,angular_mixed=ANG,cone_gauss=base.N,cone_interpolation=MC,
            packet_panels=46,packet_gauss=36,packet_interpolation=MP,
            bubble_gauss=[24,148],moments=['-32.001','-13.999']),
        guards=guards,input_gram_defect='3.211e-14',
        errors=dict(material={'coordinate':'2.25','product':'.55','regular':'.476','bubble':'.224'},
                    strong={'direct':'.000004','common':'.000002','transport':'.000002'}))
    for key,X,pricing,digits in [('G_Z_zone3',GZ,pz,2),('G_F_zone3',GF,pf,6)]:
        check=verified(X,B,digits)
        mat=base.packed(X,B)
        assert core.unpack(mat)==X and mat['signed_bytes']<=24
        cert[key]=dict(matrix=mat,spectral_error=0,pricing=pricing,**check)
        log(key,check)
    affine,aff=core.affine_rows(bundle,prior)
    tail=prior['tail']['joint']
    assert tail['spectral_error']==0 and tail['matrix']['exponent']==-155
    total=affine+GZ*2**(376-B)+core.unpack(tail['matrix'])*2**(376-155)
    check=verified(total,376,error=R('1e-48'))
    cert['material_zone3_plus_affine_and_tail']=dict(affine=aff,**check)
    log('partial sum',check)
    return (json.dumps(cert,indent=2,sort_keys=True,allow_nan=False)+'\n').encode()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    parser.add_argument('--workers',type=int,default=6,choices=range(1,19))
    parser.add_argument('--screen',action='store_true',help='run only the nonrigorous Stage 1 screen')
    args=parser.parse_args()
    w=args.workers
    pins,prior=checked_inputs()
    direct,unc,raytable=direct_block(w)
    mats,err=cylinders(w)
    var=first_variation(w)
    data=finish(pins,prior,direct,unc,raytable,mats,err,var,w)
    if args.verify:
        assert data==OUT.read_bytes(),'P11-Z3 replay mismatch'
    else:
        OUT.write_bytes(data)
    log('verified' if args.verify else 'wrote',OUT.name,len(data),hashlib.sha256(data).hexdigest())


if __name__=='__main__':
    main()
