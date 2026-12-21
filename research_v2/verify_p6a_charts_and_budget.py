"""P6-A. Local chart samples and separate 180-bit conditional implications.
Default repeats arithmetic on stored samples. --measure recomputes them. --write
writes only p6a_chart_results.json. Run with Python -B from the Kelvin venv.
"""
import argparse
import base64
import json
import math
import time
import zlib
from pathlib import Path
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import make_interp_spline
from scipy.linalg import null_space
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from scipy.special import expit
import exact_smooth_center as sc
import verify_p5b_continuum_K as P
from mpmath import mp, iv
from math import comb, factorial

assert __debug__
ROOT = Path(__file__).parent
OUT = ROOT / 'p6a_chart_results.json'
AL = np.arccos(-1/3)
D = .64
KEYS = ['12','1a','1b','24','48']
MP = sc.pc
clock = time.monotonic()
def log(*a):
    print(round(time.monotonic()-clock,2),*a,flush=True)

def spline(x,y,k=7):
    return make_interp_spline(x,y,k=k)
def norm(a):
    return np.sqrt(np.sum(a*a,axis=-1))
def unit(a):
    return a/norm(a)[...,None]
def dot(a,b):
    return (a*b).sum(-1)
def cross(a,b):
    return a[...,0]*b[...,1]-a[...,1]*b[...,0]
def op(A):
    return np.linalg.svd(A,compute_uv=False)[...,0]
def frob(A):
    return norm(A.reshape(len(A),-1))
def maxs(*a):
    return [float(np.max(x)) for x in a]
def ten(x,k):
    # Expansion of an ordinary (not divided) symmetric 2D derivative
    return x[:,np.indices((2,)*k).sum(0)]
C = np.einsum
def comp(s,d,a):
    # scalar or vector valued derivatives at the unperturbed argument
    h = s.copy()
    h[0] = 0
    q = mul(h,h)
    return C('ijn,jn...->in...',np.stack([cn(1+0*s[0]),h,q/2,mul(h,q)/6],1),
             np.stack([d(a,i) for i in range(4)]))

def cn(a):
    return np.eye(10)[:,0,None]*a
pairs = sc.ORD
products = [[(pairs.index((a,b)),pairs.index((i-a,j-b)))
             for a in range(i+1) for b in range(j+1)] for i,j in pairs]
def mul(a,b):
    return np.array([sum(a[i]*b[j] for i,j in row) for row in products])
def times(a,b):
    return mul(a[...,None],b)
def pw(a,s):
    return comp(a,lambda v,i: math.prod(s-t for t in range(i))*v**(s-i),a[0])
def logj(a):
    return comp(a,lambda v,i: np.log(v) if not i else (-1)**(i-1)*factorial(i-1)*v**(-i),a[0])
def cofun(a,func):
    return comp(a,func,a[0])

def QDcenter():
    # Same locked data as sc.center(), omit the unused polynomial predecessor.
    mp.dps=65
    specs = [MP.B3.RectBulkFaceRingSpec(f,3,2e-4,.065,48,[13,14,15],[17,21,25],[11,13,16]) for f in (0,1)]
    a=MP.R.A15RingQDSurrogate(sc.S.load_qd_lib(),MP.R.load_ring_lib(),
                             sc.S.compute_exact_homogeneous_bases(7.65),*specs,n_threads=10)
    c=sc.SmoothCenter(a,None,None,None,None,*MP.A1G.load_surrogate_qd4())
    return c

def cache():
    data=json.loads((ROOT/'p5a_preimage_results.json').read_text())['edgecache']
    return {k:np.frombuffer(zlib.decompress(base64.b64decode(x)),'<f8').reshape(s)
            for k,(s,x) in data.items()}

def prepare(c,tab):
    # Interpolate only the tiny 1D discrepancies. Compare to implicit Newton jets.
    curves={k:spline(*tab['phi'+k].T) for k in ('1a','1b','48','8')}
    checks={}
    for f in (0,1):
        for mode,l,r,_,_ in c.branches(f):
            t=expit(np.linspace(-18,18,63))
            u=l+(r-l)*t
            a=c.profiles(f,u)
            poly=curves['48' if f else mode]
            checks[mode]=maxs(*(abs(a[:,k]-poly(u,k)) for k in range(4)))
    def profiles(f,u):
        h=np.zeros((len(u),4))
        for mode,l,r,_,_ in c.branches(f):
            good=(u>l)&(u<r)
            sp=curves['48' if f else mode]
            for j in range(4):
                h[good,j]=sp(u[good],j)
        return h
    c.profiles=profiles
    c.spl=curves
    return checks

def jet(c,f,U,K=3):
    # QD evaluation in absolute coordinates, reflect the negative half analytically.
    u,v=U.T
    uq,vq=np.zeros((2,len(u),4))
    uq[:,0]=u
    vq[:,0]=abs(v)
    raw=c.ans.eval_h_t2d(c.ans.ctx,f,c.c_packs[f],uq,vq,K=K,n_threads=10)[:,:,0]
    idx=[(k-j,j) for k in range(K+1) for j in range(k+1)]
    raw[ v<0 ]*=np.array([(-1)**(j+f) for i,j in idx])
    # Exact SmoothCenter product masks. Cache axial 1D base calls separately.
    def axial(face,x,y):
        assert face==1 and np.all(x==0)
        a=np.zeros((len(y),10))
        for k,i in enumerate([0,2,5,9]):
            a[:,i]=c.spl['8'](abs(y),k)*np.sign(y)**(1+k)
        return a
    c.eval_base_jet_k3_f64=axial
    try:
        raw[:,:10]+=c.delta(f,u,v)
    finally:
        del c.eval_base_jet_k3_f64
    if K==4:
        # Differentiate mask products by centered differences of their K3 terms.
        d=distance(c,f,U)
        h=d*.0001
        G=[]
        for e in np.eye(2):
            c.eval_base_jet_k3_f64=axial
            try:
                G.append((c.delta(f,*(U+h[:,None]*e).T)[:,6:]-
                          c.delta(f,*(U-h[:,None]*e).T)[:,6:])*sc.FAC[6:]/(2*h[:,None]))
            finally:
                del c.eval_base_jet_k3_f64
        raw[:,10:]+=np.c_[G[0],G[1][:,-1]]/[24,6,4,6,24]
    out=raw*[factorial(i)*factorial(j) for i,j in idx]
    assert np.isfinite(out).all()
    return out

def verts(c,f):
    V=np.array([[c.u20_f,0],[c.u21_f,c.v21_f],[0,c.v22_f]] if f else
               [[c.u10_f,0],[c.u11_f,c.v11_f],[c.u12_f,c.v12_f]])
    return np.vstack([V,V[:0:-1]*[1,-1]])
def distance(c,f,U):
    return np.minimum(.14,norm(U[:,None]-verts(c,f)).min(1))

def fundamental(J):
    p=J[:,1:3]
    H=ten(J[:,3:6],2)
    L=ten(J[:,6:10],3)
    W=np.sqrt(1+dot(p,p))
    G=np.eye(2)-C('ni,nj->nij',p,p)/W[:,None,None]**2
    t=C('nij,nj->ni',H,p)/W[:,None]**2
    dG=-C('nia,nabk,nbj->nijk',G,C('nak,nb->nabk',H,p)+C('nbk,na->nabk',H,p),G)
    Z=G@H/W[:,None,None]
    dZ=(C('nijk,njl->nilk',dG,H)+C('nij,njlk->nilk',G,L))/W[:,None,None,None]-C('nij,nk->nijk',Z,t)
    M=C('nii->n',Z)
    dM=C('niik->nk',dZ)
    V=C('nij,nji->n',Z,Z)
    dV=2*C('nij,njik->nk',Z,dZ)
    return p,H,W,G,M,dM,V,dV

def edge_initial(k,tab):
    # Convert the cached high precision chord remainders to physical logit.
    # Use both endpoint integrals to avoid subtraction at the small right tail.
    z=np.linspace(-36,36,721)
    t=expit(z)
    ends=tab['ends'+k].copy()
    rem=tab[k]/(t*expit(-z))[:,None]
    grad=tab['p'+k].copy()
    if k=='12':
        # Re-tabulate the regular midpoint in the signed full parameter.
        x=np.linspace(-34,34,681)
        a=np.tanh(abs(x)/2)
        b=2*expit(-abs(x))
        l=np.log(np.maximum(a,1e-15))-np.log(b)
        P=spline(z,grad)(l)
        P[:,1]*=np.sign(x)
        R=4*(spline(z,rem)(l)*a[:,None]+ends[0]-ends[1])/(1+a[:,None])
        R[:,1]=0
        ends[0]=ends[1]*[1,-1]
        z,rem,grad=x,R,P
    chord=ends[1]-ends[0]
    curve=spline(z,rem,9)
    slope=spline(z,grad,9)
    u=np.linspace(-31,31,12401)
    t=expit(u)
    v=chord+(1-2*t)[:,None]*curve(u)+curve(u,1)
    speed=np.sqrt(dot(v,v)+dot(slope(u),v)**2)
    integrand=speed*t*expit(-u)
    left=cumulative_simpson(integrand,x=u,initial=0)+integrand[0]
    right=cumulative_simpson(integrand[::-1],x=-u[::-1],initial=0)[::-1]+integrand[-1]
    x=np.log(left/right)
    L=(left+right)[len(t)//2]
    q=np.linspace(-30,30,1201)
    l=spline(x,u)(q)
    a,b=expit(l),expit(-l)
    s,r=expit(q),expit(-q)
    rel=(np.where(q<0,a-s,r-b)[:,None]*chord+(a*b)[:,None]*curve(l))/(L*s*r)[:,None]
    return L,ends,spline(q,rel,9),spline(q,slope(l),9),spline(u,x)

class Edge:
    def __init__(self,k,tab):
        self.k=k
        self.f=int(k in ('24','48','8'))
        self.side=1 if k in ('12','1b','24','48') else -1
        if k=='8':
            v=tab['ends48'][1,1]
            self.L=2*v
            self.ends=np.array([[0,-v],[0,v]])
            self.side=-1
        else:
            self.L,self.ends,self.rem,self.p,self.par2x=edge_initial(k,tab)
    def rho(self,x):
        return self.L*expit(x)*expit(-x)
    def relative(self,x,which):
        ch=self.ends[1]-self.ends[0]
        return ((expit(x) if which==0 else -expit(-x))[:,None]*ch+
                (self.rho(x)[:,None]*self.rem(x) if self.k!='8' else 0))
    def pos(self,x):
        return self.ends[0]+self.relative(x,0)
    def build(self,c,knots):
        z=np.unique(np.r_[np.linspace(-27,27,271),knots])
        U=self.pos(z)
        J=jet(c,self.f,U)
        p,H,W,G,M,dM,V,dV=fundamental(J)
        ref=0 if self.f else -float(c.dp)
        self.Hcheck=maxs(abs(M-ref)*self.rho(z)**1.36,norm(dM)*self.rho(z)**2.36)
        self.warp=spline(z,(M-ref)*self.rho(z))
        self.DH=spline(z,dM*self.rho(z)[:,None]**2)
        self.ref=ref
        self.bend=spline(z,H*self.rho(z)[:,None,None])
        if self.k=='8':
            self.p=spline(z,p)
        self.pcheck=float(max(norm(self.p(z)-p)))
        x=np.linspace(-28,28,1401)
        p=self.p(x)
        if self.k=='8':
            tau=np.tile([0.,1.],(len(x),1))
        else:
            tau=(self.ends[1]-self.ends[0])/self.L+(1-2*expit(x))[:,None]*self.rem(x)+self.rem(x,1)
        T=unit(np.c_[tau,dot(p,tau)])
        if self.k in ('12','24'):
            F=np.array([MP.E2_U,MP.E2_V,MP.N2_0] if self.f else [MP.E1_U,MP.E1_V,MP.N1_0])
            T0=unit(np.cross(np.c_[-p,np.ones(len(x))],F[:,0]))
            T=T0*np.sign(dot(T,T0))[:,None]
        elif self.k!='8':
            # Incidence tangent from the two welded normal fields.
            ee=c.edges
            def normal3(name,frame):
                return unit(np.c_[-ee[name].p(x),np.ones(len(x))])@frame
            F=np.array([MP.E1_U,MP.E1_V,MP.N1_0])
            T0=unit(np.cross(normal3('1b',F),normal3('1a',F@MP.C3_MAT)))
            if self.f:
                F=np.array([MP.E2_U,MP.E2_V,MP.N2_0])
            T0=T0@(F@MP.C3_MAT if self.k=='1a' else F).T
            T=T0*np.sign(dot(T,T0))[:,None]
        normal=unit(np.c_[-p,np.ones(len(p))])
        N=self.side*np.cross(normal,T)
        self.T=spline(x,T,7)
        self.N=spline(x,N,7)
        self.speed_err=float(max(abs(np.sqrt(dot(tau,tau)+dot(p,tau)**2)-1)))
        if self.k=='8':
            return
        r=self.rho(x)[:,None]
        Hn=self.bend(x)
        proj=N[:,:2]
        W=np.sqrt(1+dot(p,p))
        d=C('nij,nj->ni',Hn,proj)
        dn=(-d+dot(p,d)[:,None]*p/(W[:,None]**2))/W[:,None]
        h=1-2*expit(x)
        RM=r*ref+self.warp(x)[:,None]
        A=-self.T(x,1)[:,:2]+RM*normal[:,:2]
        Q=(-self.N(x,2)[:,:2]+h[:,None]*self.N(x,1)[:,:2]+RM*dn
           +(2*dot(T,self.N(x,1))[:,None]*RM+dot(self.DH(x),proj)[:,None])*normal[:,:2])
        self.A=spline(x,A)
        self.Q=spline(x,Q)
    def Yjets(self,x):
        a=self.rho(x)[:,None]
        b=1-2*expit(x)[:,None]
        T=self.T
        return [self.pos(x),a*T(x)[:,:2],a*(b*T(x)+T(x,1))[:,:2],
                a*((b*b-2*a/self.L)*T(x)+2*b*T(x,1)+T(x,2))[:,:2]]
    def knotx(self,K):
        def xs(side):
            return [brentq(lambda x:norm(self.relative(np.array([x]),side))[0]-r,
                           *([0,23] if side else [-23,0])) for r in K]
        return np.array(xs(0)+xs(1))

def smooth(pol,u,y):
    # Integral of pol(u+t*y/4) against a normalized (1-t^2)^4 mask.
    # On the numerical splines differentiation also works before integration.
    nodes,weights=np.polynomial.legendre.leggauss(12)
    weights*= (1-nodes**2)**4
    weights/=sum(weights)
    a=u.copy()
    a[0]=0
    b=cn(0*y)
    b[2]=.25
    z=u[0,:,None]+nodes*y[:,None]/4
    ans=np.zeros((10,len(y),2))
    for i in range(4):
        val=pol(z,i)
        for j in range(i+1):
            m=cn(1+0*y)
            for _ in range(i-j):
                m=mul(m,a)
            for _ in range(j):
                m=mul(m,b)
            ans+=m[...,None]*(C('ntk,t->nk',val,weights*nodes**j)/(factorial(i-j)*factorial(j)))
    return ans

def strip(e,x,y,order):
    # Complex logistic, using separate complements on each half.
    z=x+1j*y
    a=np.exp(-np.abs(x)+1j*np.where(x<0,y,-y))
    s=np.where(x<0,a,1)/(1+a)
    r=np.where(x<0,1,a)/(1+a)
    v=s*r
    der=[s,v,v*(r-s),v*((r-s)**2-2*v)]
    sj=np.array([der[i+j]*1j**j/(factorial(i)*factorial(j)) for i,j in pairs])
    R=-sj.real
    R[0]=r.real
    u=logj(sj.real)-logj(R)
    h=sj.imag*e.L
    ir=pw(mul(sj.real,R)*e.L,-1)
    Y=e.Yjets(u[0])
    F=comp(u,lambda _,j:Y[j],u[0])+times(h,cofun(u,e.N)[...,:2])
    q=mul(h,ir)
    F+=times(mul(h,q)/2,smooth(e.A,u,y))
    if order==3:
        F+=times(mul(mul(h,q),q)/6,smooth(e.Q,u,y))
    return F

# Two outgoing arms in cyclic vertex order. Last flag reflects v.
ARMS=[[ [('1a',0,1),('1a',0,0)], [('1a',1,0),('1b',1,0)],
        [('1b',0,0),('12',1,0)] ],
      [ [('24',0,1),('24',0,0)], [('24',1,0),('48',0,0)],
        [('48',1,0),('8',1,0)] ]]
def cap(edges,arms,r,theta):
    z=cn(r*np.exp(1j*theta))
    z[1]=1
    z[2]=1j
    for i,(a,b) in enumerate(pairs[1:],1):
        z[i]*=r
    u=logj(z).real
    h=logj(z).imag/AL
    h2=mul(h,h)
    h3=mul(h,h2)
    L=cn(1+0*r)
    basis=[L-3*h2+2*h3,(h-2*h2+h3)*AL,3*h2-2*h3,(h3-h2)*AL]
    def side(arm):
        k,j,ref=arm
        e=edges[k]
        sign=1-2*j
        x=(u-np.log(e.L)*L)*sign
        Y=e.Yjets(x[0])
        Y[0]=e.relative(x[0],j)
        F=comp(x,lambda _,i:Y[i],x[0])
        def density(a,i):
            m=e.rho(a)
            b=1-2*expit(a)
            return [m,m*b,m*(b*b-2*m/e.L),m*b*(b*b-8*m/e.L)][i]
        N=times(cofun(x,density),cofun(x,e.N)[...,:2])
        # Tip linear part, extrapolated jointly to preserve reflection.
        frame=np.stack([sign*e.T(-sign*27)[:2],e.N(-sign*27)[:2]])
        factor=np.array([1.,1-2*ref])
        return F*factor,N*factor,frame*factor,e.ends[j]*factor
    A,B,K,origin=side(arms[0])
    U,V,M,_=side(arms[1])
    # Average both incident frames pulled back to standard coordinates.
    Q=np.array([[np.cos(AL),np.sin(AL)],[np.sin(AL),-np.cos(AL)]])
    frame=(K+Q@M)/2
    E=Q@frame
    lin=z.real[...,None]*frame[0]+z.imag[...,None]*frame[1]
    rad=pw(mul(z.real,z.real)+mul(z.imag,z.imag),.5)
    out=lin+sum(times(b,d-rad[...,None]*v) for b,d,v in
                zip(basis,[A,B,U,-V],[frame[0],frame[1],E[0],-E[1]]))
    d=norm(out[0])
    out[0]+=origin
    return out,d

def tensors(F,r,J,iscap,d):
    # Freeze r at the probe. Both in and out derivatives are in normalized
    # units, so the inverse chain and the metric derivatives stay O(1).
    f=(F[1:]*sc.FAC[1:,None,None]/r[None,:,None]).transpose(1,2,0)
    A=f[:,:,:2]
    B=f[:,:,np.indices((2,2)).sum(0)+2]
    L=f[:,:,np.indices((2,2,2)).sum(0)+5]
    inv=np.linalg.inv(A)
    det=abs(np.linalg.det(A))
    p,H,W,G0,M,dM,V,dV=fundamental(J)
    H=H*r[:,None,None]
    H3=ten(J[:,6:10],3)*r[:,None,None,None]**2
    b1=C('na,nai->ni',p,A)
    b2=C('na,naij->nij',p,B)+C('nab,nai,nbj->nij',H,A,A)
    q=C('nab,naij,nbk->nijk',H,B,A)
    b3=C('na,naijk->nijk',p,L)+C('nabc,nai,nbj,nck->nijk',H3,A,A,A)+q+q.swapaxes(2,3)+q.swapaxes(1,3)
    X=np.concatenate([A,b1[:,None]],1)
    Y=np.concatenate([B,b2[:,None]],1)
    Z=np.concatenate([L,b3[:,None]],1)
    g=C('nai,naj->nij',X,X)
    G=np.linalg.inv(g)
    dg=C('naik,naj->nijk',Y,X)
    dg+=dg.swapaxes(1,2).copy()
    dG=-C('nia,nabk,nbj->nijk',G,dg,G)
    if iscap:
        w=1+0*r
        dw=np.zeros_like(p)
    else:
        w=2/C('nii->n',G)
        dw=-C('niik->nk',dG)*w[:,None]**2/2
    U=w[:,None,None]*G
    E=U-np.eye(2)
    DE=w[:,None,None,None]*dG+C('nk,nij->nijk',dw,G)
    # Contract the second derivative of the embedding against the inverse metric.
    left=C('nij,naj->nia',G,X)
    dl=C('nijk,naj->niak',dG,X)+C('nij,najk->niak',G,Y)
    t=C('nij,naij->na',U,Y)
    dt=C('nijk,naij->nak',DE,Y)+C('nij,naijk->nak',U,Z)
    b=-C('nia,na->ni',left,t)
    Db=-C('niak,na->nik',dl,t)-C('nia,nak->nik',left,dt)
    vals=np.array([frob(E),frob(DE),norm(b),frob(Db),w*V*r**2,
            norm(dw*V[:,None]+w[:,None]*r[:,None]*C('nai,na->ni',A,dV))*r**2])
    Hinv=-C('nia,nabc,nbj,nck->nijk',inv,B,inv,inv,optimize=True)
    q=C('nabc,nbij,nck->naijk',B,Hinv,inv,optimize=True)
    Linv=-C('nia,najkl->nijkl',inv,C('nabcd,nbj,nck,ndl->najkl',L,inv,inv,inv,optimize=True)
             +q+q.swapaxes(2,4)+q.swapaxes(3,4))
    # Isometric symmetric jets. Basis columns indexed by number of second axes.
    def sym(k):
        return np.eye(k+1)[np.indices((2,)*k).sum(0)]/np.sqrt([comb(k,i) for i in range(k+1)])
    e2,e3=sym(2),sym(3)
    ratio=d/r
    scale=[np.sqrt(det)*ratio**(j-2.5) for j in range(4)]
    blocks=[np.ones((len(d),1,1)),inv.transpose(0,2,1),
        C('ijq,nkij->nqk',e2,Hinv),C('ijq,nki,nlj,klp->nqp',e2,inv,inv,e2,optimize=True),
        C('ijkq,naijk->nqa',e3,Linv),
        3*C('ijkq,naij,nbk,abp->nqp',e3,Hinv,inv,e2,optimize=True),
        C('ijkq,nai,nbj,nck,abcp->nqp',e3,inv,inv,inv,e3,optimize=True)]
    mat=np.zeros((len(r),10,10))
    rows=[]
    for (i,j),a in zip([(0,0),(1,1),(2,1),(2,2),(3,1),(3,2),(3,3)],blocks):
        v=scale[i][:,None,None]*a
        l=i*(i+1)//2
        k=j*(j+1)//2
        mat[:,l:l+i+1,k:k+j+1]=v
        rows.append(op(v))
    fg=np.sqrt(det*ratio)*op(inv)/w
    f0=np.sqrt(det/ratio+det*ratio*norm(C('ni,nij->nj',dw,inv)/w[:,None])**2)/w
    if iscap:
        force=np.maximum(f0,fg)
        cost=op(mat)
    else:
        force=np.stack([f0,fg])
        cost=np.array(rows)
    assert all(np.isfinite(v).all() for v in (vals,force,cost,det))
    return vals,force,cost,np.linalg.det(A),A,g

def exact_sum(c,e):
    # Compute the small signed sum BEFORE conversion to floats.
    S=sc.S
    z=np.r_[np.arange(-26,-9,.3125),np.arange(-9,9,.0625),np.arange(9,26.01,.3125)]
    tt=[1/(1+mp.exp(-float(t))) for t in z]
    g=c.eval_skeleton_gamma0_mp(tt)
    X=np.array(g['Gam48'],object)-np.outer(np.array(g['g48_sigma0'],object)/3,S.N2_0)
    def get(f,uv):
        _,a,b=c.ans.eval_h_vals_mp(c.ans.ctx,f,c.c_packs[f],*zip(*uv),K=1,n_threads=10)
        U,V,N=(S.E2_U,S.E2_V,S.N2_0) if f else (S.E1_U,S.E1_V,S.N1_0)
        return np.array(N,object)-np.outer(a,U)-np.outer(b,V)
    B=get(0,[S.proj_F1_mp(q)[:2] for q in X])
    A=get(0,[S.proj_F1_mp(S.apply_c3_mp(q))[:2] for q in X])[:,[1,2,0]]
    M=get(1,g['pi2_48'])
    T=np.cross(B,A)
    T-=np.outer(dot(M,T)/3,S.N2_0)
    def repair(N,U):
        V=N-np.outer(dot(T,N)/(T@np.array(U,object)),U)
        return V/np.array([mp.sqrt(t) for t in dot(V,V)],object)[:,None]
    R=(repair(get(0,g['pi1_1b']),S.E1_U)+repair(M,S.E2_U)
       -repair(get(0,g['pi1_1a'])[:,[1,2,0]],S.apply_c3T_mp(S.E1_U)))
    return spline(e.par2x(z),np.array(R,float)),len(z)

def trace(edges,c,esum,T):
    ret={}
    for k in ['12','24','48']:
        e=edges[k]
        z=np.unique(np.r_[np.arange(-25,25.001,.02),np.arange(-26,26.001,.125),
                          np.concatenate([a.knots for a in edges.values() if a.L==e.L])])
        r=e.L*np.exp(-abs(z))
        ks=[k] if k!='48' else ['1b','48','1a']
        signs=[1] if k!='48' else [1,1,-1]
        P0=np.ones((1,1)) if k!='48' else np.array([[1,-1,0],[1,1,-2]])/np.sqrt([[2],[6]])
        A=np.array([0,float(c.bk),float(c.ak)])
        if k=='12':
            R=np.array([[0.],[0.],[1.]])
        elif k=='24':
            R=unit(np.cross([1,0,0],A-[0,.5,1]))[:,None]
        else:
            R=null_space((float(c.si)-A)[None])
        normals=[]
        planar=[]
        shape=[]
        for name,sign in zip(ks,signs):
            a=edges[name]
            Q=np.array([MP.E2_U,MP.E2_V,MP.N2_0] if a.f else [MP.E1_U,MP.E1_V,MP.N1_0])
            if name=='1a':
                Q=Q@MP.C3_MAT
            p=a.p(z)
            N=unit(np.c_[-p,np.ones(len(z))])
            frame=Q@R
            normals.append(sign*N@frame)
            planar.append(frame[:2])
            tangent=frame[:2]-C('ni,nk->nik',N[:,:2],N@frame)
            shape.append(-sign*C('ni,nij,njk->nk',a.N(z)[:,:2],a.bend(z),tangent)*N[:,2,None])
        W=P0@np.stack(normals,1)
        inv=np.linalg.inv(W)
        B=np.concatenate(planar,0)@inv
        S=P0@np.stack(shape,1)@inv
        ell=(np.sqrt(3)/3*C('ni,nij->nj',esum(z)@R,inv))[:,None] if k=='48' else np.zeros_like(S)
        # Symmetric uniform table before taking derivatives. Include the knot probes
        # only as evaluation points, not near-duplicate interpolation nodes.
        iz=np.isin(z,np.arange(-25,25.001,.02))
        # B itself is O(1). Do not take three fine differences of that
        # offset in the far tails before dividing by r^.64.
        ix=np.isin(z,np.arange(-26,26.001,.125))
        b=spline(z[ix],B[ix],9)
        l,s=[spline(z[iz],v[iz]) for v in (ell,S)]
        sm=spline(z[iz],(1+r[iz]/e.L)[:,None,None]**3*S[iz])
        here=abs(z)<25.001
        deep=(r<=np.exp(1-T))&here
        def peak(a,n,small=False,lim=None):
            out=[]
            for j in range(n):
                v=a(z,j)
                if j==0 and lim is not None:
                    v-=lim
                if small:
                    v=v[deep]/r[deep,None,None]**D
                else:
                    v=v[here]
                out.append(float(op(v).max()))
            return out
        # Tip extrapolation removes the leading fractional power; use a tail
        # beyond all tested x for the independently evaluated limiting matrices.
        def endpoint(sgn):
            x=sgn*np.array([25.,26.,27.])
            mats=[]
            for name,sign in zip(ks,signs):
                a=edges[name]
                Q=np.array([MP.E2_U,MP.E2_V,MP.N2_0] if a.f else [MP.E1_U,MP.E1_V,MP.N1_0])
                if name=='1a':
                    Q=Q@MP.C3_MAT
                mats.append(sign*unit(np.c_[-a.p(x),np.ones(3)])@Q@R)
            ex=np.array([1.,0.,0.])@np.linalg.inv(np.stack([np.ones(3),np.exp(-.644267*(abs(x)-25)),np.exp(25-abs(x))],1))
            return np.concatenate(planar,0)@np.linalg.inv(P0@C('n,nij->ij',ex,np.stack(mats,1)))
        b0,b1=endpoint(-1),endpoint(1)
        lim=np.where(z[:,None,None]>0,b1,b0)
        ret[k]=dict(samples=len(z),min_sv=float(1/max(op(inv))),B=peak(b,4),Binfty=float(max(op(b0),op(b1))),
                    Bdiff=peak(b,4,True,lim),ell=peak(l,4),ell_deep=peak(l,4,True),
                    S=peak(s,3),S_deep=peak(sm,3,True),min_r=float(min(r[here])))
    return ret

def bulk(c,f,X):
    J=jet(c,f,X,4)
    # Compare interpolated 1D profiles with direct implicit welded K3 jets.
    sub=X[::24]
    fn=c.profiles
    del c.profiles
    try:
        check=c.eval_conf_jet_k3_f64(f,*sub.T)
    finally:
        c.profiles=fn
    error=abs(check-J[::24,:10])
    qd=maxs(*(np.max(error[:,i*(i+1)//2:(i+1)*(i+2)//2],axis=1) for i in range(4)))
    d=distance(c,f,X)
    p,H,W,G,M,dM,V,dV=fundamental(J)
    indices=[(k-j,j) for k in range(5) for j in range(k+1)]
    def der(i,j):
        return np.array([J[:,indices.index((i+a,j+b))]/(factorial(a)*factorial(b))
                      if i+j+a+b<=4 else d*0 for a,b in pairs])
    a,b=der(1,0),der(0,1)
    u=cn(1+0*d)
    g1=u+mul(b,b)
    g2=u+mul(a,a)
    trace=mul(mul(g1,der(2,0))+mul(g2,der(0,2))-2*mul(mul(a,b),der(1,1)),pw(g1+g2-u,-1.5))
    H2=ten((trace[3:6]*sc.FAC[3:6,None]).T,2)
    assert np.max(norm(trace[1:3].T-dM)*d**2)<1e-13
    return dict(count=len(d),direct_K3_count=len(sub),direct_K3_discrepancy=qd,area=area(c,f),maxima=maxs(norm(p),frob(H)*d**.36,
                frob(ten(J[:,6:10],3))*d**1.36,frob(ten(J[:,10:],4))*d**2.36,
                norm(dM)*d**2,frob(H2)*d**3,W))

def area(c,f):
    x=np.linspace(-25,25,20001)
    arms=[('24',1),('48',1),('8',-1)] if f else [('1a',1),('1b',-1),('12',-1)]
    # full side contributions, using even reflection for the paired sides
    total=0
    for k,sgn in arms:
        e=c.edges[k]
        rate=cross(e.pos(x),e.T(x)[:,:2])*e.rho(x)
        total+=sgn*(1 if k in ['12','8'] else 2)*cumulative_simpson(rate,x=x,initial=0)[-1]
    return abs(total)/2

def maxvec(rows):
    return np.max(rows,axis=0).tolist()

def xgrid(e):
    ks=e.knots
    z=np.unique(np.r_[np.linspace(-5,5,61),np.linspace(-20,20,37),
                      ks,ks+.0003,ks-.0003,[-23.,23.]])
    return z[z>=-1e-12] if e.k=='12' else z

widths=[.72,.81,.90]
def inspect_strip(c,e,order,bags):
    z=xgrid(e)
    ygrid=np.array([0,.01,.025,.045,.1,.18,.28,.40,.53,.63,.72,.77,.81,.90])
    if order==2:
        ygrid=ygrid[[0,1,3,5,7,9,10,12,13]]
    x,y=[v.ravel() for v in np.meshgrid(z,ygrid)]
    F=strip(e,x,y,order)
    r=e.rho(x)
    J=jet(c,e.f,F[0])
    vals,force,cost,m,A,g=tensors(F,r,J,False,distance(c,e.f,F[0]))
    q=y>0
    K=unit(e.ends[1]-e.ends[0])
    mdir=A[:,:,0]@K
    vals[:,q]/=y[q]**np.array([order,order-1,order-1,order-2,0,0])[:,None]
    boundary=maxs(frob(g[~q]-np.eye(2)),vals[2,~q],vals[3,~q])
    ret={}
    if order==3:
        bags[e.f].append(F[0][::9])
    for w in widths:
        sel=y<=w
        loc=np.where(q&sel)[0]
        ix=loc[vals[:,loc].argmax(1)]
        ret[str(w)]=dict(metric=maxvec(vals[:,loc].T),force=maxvec(force[:,sel].T),X=maxvec(cost[:,sel].T),
                 metric_argmax_xy=np.stack([x[ix],y[ix]],1).tolist(),count=int(sel.sum()),
                 oriented_det_rho2=float(min(e.side*m[sel])),min_abs_det_sample=float(min(abs(m[sel])*r[sel]**2)),
                 parallel=float(min(mdir[sel])),boundary_g_b_Db=boundary,
                 small_y=maxvec(vals[:,q&(y<=.045)].T))
    return ret

def inspect_cap(c,f,i,T,bags):
    edges=c.edges
    K=c.ans.specs[f].knots_r
    radii=list(K)+[1e-5,2e-5]
    r0=np.exp(-T)
    rs=np.unique(np.r_[np.geomspace(1.e-11,.03,36),r0,r0*.99,1.e-8,.02,.025,.029,.03,
                     np.array(radii)*.999,np.array(radii)*1.04])
    rs=rs[rs<=.03]
    r,h=[v.ravel() for v in np.meshgrid(rs,np.linspace(0,AL,13))]
    F,d=cap(edges,ARMS[f][i],r,h)
    J=jet(c,f,F[0])
    bags[f].append(F[0][::12])
    vals,force,cost,m,A,g=tensors(F,r,J,True,d)
    vals/=r**D
    deep=r<=r0
    a=A[0]
    side=(h==0)|(h==AL)
    scale=np.zeros(len(d))
    for (k,_,_),sel in zip(ARMS[f][i],[h==0,h==AL]):
        scale[sel]=(1+r[sel]/edges[k].L)**(-4)
    return dict(metric=maxvec(vals.T),deep_metric=maxvec(vals[:,deep].T),
         force=float(max(force)),deep_force=float(max(force[deep])),
         X=float(max(cost)),deep_X=float(max(cost[deep])),d_over_r=float(max(d/r)),
         min_det=float(min(abs(m))),signed_det=float(min(m*np.sign(m[0]))),
         univalence=float(max(op(np.linalg.inv(a)@(A-a)))),
         side_gram_error=float(max(frob(g[side]-scale[side,None,None]*np.eye(2)))),
         count=len(d),deep_count=int(deep.sum()),min_r=min(rs),max_distance=float(max(d)))

def separation(c,f,order):
    # Certifiable comparison *form*, applied to a point cloud only.
    # Convex separation for opposite sides, angular gaps at a shared vertex.
    E=c.edges
    codes=['24','48','8','48-','24-'] if f else ['1a','1b','12','1b-','1a-']
    V=verts(c,f)
    sides={}
    z=np.r_[np.linspace(-18,-5,56,endpoint=False),np.linspace(-5,5,181),np.linspace(5.1,18,56)]
    for k in set(name.rstrip('-') for name in codes):
        e=E[k]
        x,y=[a.ravel() for a in np.meshgrid(z,[0,.1,.2,.3,.4,.5,.6,.72,.77,.81,.86,.90])]
        if k=='8':
            p=e.pos(x)
        else:
            p=strip(e,x,y,order)[0]
        sides[k]=p
    def gaps(w):
        B=[]
        for name in codes:
            S=sides[name.rstrip('-')][y<=w]
            B.append(S*[1,-1] if name.endswith('-') else S)
        adjacent={}
        opposite={}
        clearance={}
        def gap(A,B):
            # Best separating projection on a fine grid near the closest pair.
            a=cKDTree(A)
            dist,ix=a.query(B)
            j=np.argmin(dist)
            d=unit(B[j]-A[ix[j]])
            return float(min(B@d)-max(A@d))
        for i,side in enumerate(B):
            j=(i+1)%5
            k=(i+2)%5
            v=V[j]
            m=unit(V[i]-v)+unit(V[k]-v)
            def ang(points):
                return np.arctan2(cross(m,points-v),(points-v)@m)
            a,b=ang(side),ang(B[j])
            adjacent[codes[i]+'|'+codes[j]]=float(max(min(b)-max(a),min(a)-max(b)))
            opposite[codes[i]+'|'+codes[k]]=gap(side,B[k])
            clearance[codes[i]]=min(gap(side,B[l][:len(z)]) for l in (k,(k+1)%5))
        return dict(adjacent_rad=adjacent,nonadjacent=opposite,opposite_feet=clearance)
    return {str(w):gaps(w) for w in widths}

def measure(T=18):
    c=QDcenter()
    log('locked center')
    tab=cache()
    profiles=prepare(c,tab)
    edges={k:Edge(k,tab) for k in KEYS+['8']}
    c.edges=edges
    for e in edges.values():
        e.knots=e.knotx(c.ans.specs[e.f].knots_r)
        e.build(c,e.knots)
    check={k:dict(L=e.L,speed=e.speed_err,p=e.pcheck,curvature=e.Hcheck,
                  knot_logits=e.knots.tolist()) for k,e in edges.items()}
    log('boundary samples')
    esum,n=exact_sum(c,edges['48'])
    tr=trace(edges,c,esum,T)
    log('trace',tr['48'])
    bags=[[],[]]
    strips={}
    clear={}
    for j in (3,2):
        strips[str(j)]={}
        for k in KEYS:
            row=inspect_strip(c,edges[k],j,bags)
            strips[str(j)][k]=row
            log(k,j,row['0.81']['metric'])
        clear[str(j)]=[separation(c,f,j) for f in (0,1)]
    caps={}
    materials={}
    for f in (0,1):
        for i in range(3):
            caps[f'F{f+1}.{i}']=inspect_cap(c,f,i,T,bags)
        log('caps',f)
        V=verts(c,f)
        center=np.array([.30 if f else -.04,0.])
        K=c.ans.specs[f].knots_r
        for name in (['24','48','8'] if f else ['1a','1b','12']):
            e=edges[name]
            x=xgrid(e)
            U=e.pos(x)
            bags[f].extend([(1-t)*U+t*center for t in [.01,.20,.60,.85]])
            for i in [0,1]:
                v=e.ends[i]
                z=unit(center-v)
                rr=np.r_[np.array(K)[:,None]*[.99999,1.,1.00001],
                         np.array([1e-5,2e-5])[:,None]*[.9999,1.,1.0001]].ravel()
                bags[f].append(v+rr[:,None]*z)
        X=np.vstack(bags[f])
        # sparse direct K4 validation, retain every explicit knot fan
        X=np.vstack([X[::3],*bags[f][-2:]])
        v=materials['F'+str(f+1)]=bulk(c,f,X)
        dist=norm(V[:,None,:]-V[None,:,:])+np.eye(5)
        v['min_cap_pair']=float(dist.min()-2*max(x['max_distance'] for k,x in caps.items() if k[1]==str(f+1)))
        v['min_cap_other_edge']=min(np.min(norm(e.pos(xgrid(e))-vv)) for e in edges.values() if e.f==f
                  for vv in V if min(norm(e.ends-vv))>.05)-.03
        log('bulk',f,v)
    return dict(status='[MEASURED] QD center, numerical edge and weld tables, no continuum enclosure',
        T=T,profiles=profiles,boundary=check,normal_sum_points=n,
        trace=tr,strip=strips,separation=clear,cap=caps,bulk=materials)

def reduce_samples(s,j,w):
    tr=list(s['trace'].values())
    ca=list(s['cap'].values())
    st=[v[str(w)] for v in s['strip'][str(j)].values()]
    bu=list(s['bulk'].values())
    def sup(a,key):
        return maxvec([v[key] for v in a])
    ret={key:sup(tr,key) for key in ['B','Binfty','Bdiff','ell','ell_deep','S','S_deep']}
    ret.update({'cap_'+key:sup(ca,key) for key in ['X','deep_X','force','deep_force','metric','deep_metric','d_over_r']})
    ret.update({'strip_'+key:sup(st,key) for key in ['X','force','metric']})
    ret.update(bulk=sup(bu,'maxima'),area=sup(bu,'area'))
    return ret

limits=dict(B=[1.5,1,2,5],Binfty=1.25,Bdiff=[2]*4,ell=[1e-7]*4,ell_deep=[1e-7]*4,
    S=[.16,.30,.70],S_deep=[1]*3,cap_X=5,cap_deep_X=1.08,cap_force=1.1,cap_deep_force=1.1,
    cap_metric=[6]*6,cap_deep_metric=[6]*6,cap_d_over_r=2,
    strip_X=[3,2,4,1.8,25,10,1.8],strip_force=[4.95,1.65],
    strip_metric=[.06,.20,.12,.50,.01,.1],bulk=[.175,.23,.11,.25,1e-7,1e-7,1.02],area=.45)
def table(a):
    rows=[]
    for k,x in a.items():
        for i,(v,t) in enumerate(zip(np.atleast_1d(x),np.atleast_1d(limits[k]))):
            rows.append(dict(guard=k+(f'[{i}]' if isinstance(x,list) else ''),limit=float(t),sample=float(v),
                        limit_over_sample=float(t/v) if v else None,deep_only_reference=k in ['cap_metric','cap_force']))
    return rows

I,rt,hn,mult,conv=P.I,P.rt,P.hn,P.mult,P.conv
def envelope(a):
    # Four significant digits, rounded up after a 16% enlargement.
    def up(x):
        if isinstance(x,list):
            return [up(y) for y in x]
        v=max(x,1.e-20)
        power=math.floor(math.log10(v))-3
        rounded=str(math.ceil(v*1.16/(10.**power)))+'e'+str(power)
        assert I(rounded)>I(str(x))*I('1.15')
        return rounded
    # Retain earlier larger P4-C/P5-B bulk observations too. The last
    # two use .14^.64 < .285 to convert the P5-B diagnostic weights.
    previous=[.1715724,.217404,.098624,.209151,6.15e-12*.285,1.78e-9*.285,0.]
    return {k:up(np.maximum(v,previous).tolist() if k=='bulk' else v) for k,v in a.items()}
def intervals(a):
    def convert(x):
        return list(map(I,x)) if isinstance(x,list) else I(x)
    return {k:convert(v) for k,v in a.items()}

def coefficients(a):
    p,h2,h3,h4,u,v,W=a['bulk']
    scale=I('.14')**I('.64')
    A,B,C=[z*scale for z in (h2,h3,h4)]
    def operator(t):
        L=[[comb(i,j)*t[i-j] if i>=j else I(0) for j in range(4)] for i in range(4)]
        M=[[sum(L[k][i]*L[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
        z=[I(1)]*4
        for k in range(21):
            y=[sum(i*j for i,j in zip(row,z)) for row in M]
            cost=rt(max(b/a for b,a in zip(y,z)))
            z=y
        return cost
    cp=operator([p,A,B,C])
    cw=operator([rt(1+p*p),p*A,p*B+A*A,p*C+3*A*B+3*p*A**3])
    transport=hn(u,2*A*u+v,u)
    drift=rt(2)*p*A
    jac=hn(rt(2),drift,A*A,rt(2),2*p*A+drift,rt(2)*(A*A+p*B+4*p*p*A*A)+A*A,2*A*B+6*p*A**3)
    assert jac<4
    return dict(p=cp,W=cw,transport=transport,jacobi=jac,
                volume=12*rt(a['area'])*min(W,rt(1+p*p)))

def upper_high(a,N,w,b,j):
    # P5-B §3.2 with six independent metric and nine chain-rule inputs.
    n=I(N)
    c=1/iv.cos(w/2)
    assert iv.cos(w)>0 and n*(w-b)>4
    h=[I(1),c**2/2,c**2/2,c**2/2+c**4/4]
    A=[c**3]
    m=I('1.5')
    for l in range(3):
        A.append(m*conv(h,A,l))
    amp=[A[l]+m/n*conv(h,A,l) for l in range(4)]
    poly=[1,0,0,-10,15,-6]
    cut=[I(1)]
    for l in range(1,4):
        poly=[(i+1)*v for i,v in enumerate(poly[1:])]
        mom=sum(x*y*factorial(i+k)/(2*n*b)**(i+k)
                for i,x in enumerate(poly) for k,y in enumerate(poly))
        cut.append(iv.exp(-n*(w-b))*rt(mom)/b**l)
    def F(i,p=0,l=0):
        factor=w**p if l else rt(I(factorial(2*p)))/(2*n)**p
        return (rt(I(2)**max(i-1,0))*sum(comb(i,k)*amp[k]/n**k for k in range(i+1))
                *factor*n**(i-3)*cut[l])
    def Z(i,p=0):
        return sum(comb(i,l)*F(i-l,p,l) for l in range(i+1))
    H=[Z(i) for i in range(4)]
    E,DE,d,Dd,V,DV=a['strip_metric']
    f0,f1=a['strip_force']
    def price(v,g):
        return rt(2)*(v*f0+g*f1)
    mask=price(2*F(1,0,1)+F(0,0,2),2*F(2,0,1)+3*F(1,0,2)+F(0,0,3))
    metric=price(E*Z(2,j)+d*Z(1,j-1)+V*H[0],
                 E*Z(3,j)+(d+DE)*Z(2,j-1)+Dd*Z(1,j-2)+V*H[1]+DV*H[0])
    t=[conv(a['ell'],H,l) for l in range(4)]
    G=rt(2)+E*w**j
    first=d*w**(j-1)
    common=price(G*t[2]+first*t[1]+V*t[0],
         G*t[3]+(first+DE*w**(j-1))*t[2]+(Dd*w**(j-2)+V)*t[1]+DV*t[0])
    def X(t):
        z=[rt(2)*conv(t,H,i) for i in range(4)]
        x=a['strip_X']
        return hn(x[0]*z[0],x[1]*z[1],x[2]*z[1]+x[3]*z[2],
                  x[4]*z[1]+x[5]*z[2]+x[6]*z[3])
    normal=[I(1)+a['ell'][0]]+a['ell'][1:]
    def recovered(v):
        return rt(conv(v,[1]*4,2)*conv(v,[1]*4,3))
    assert max(recovered(normal),recovered(a['B']))<10
    e=iv.exp(-P.alpha*n)
    fix=2*rt(2)*2*e*(1+e)/(1-e)**2*25*10*634
    angle=mult(3,3,I('4.5'))/n**2+mult(*a['S'])*rt(2)*(1+m*mult(1,I('.5'),I('.5'))/n)/n
    return dict(normal=X(normal)+fix,plane=X(a['B'])+fix,angle=angle+100*fix,
           interior=mask+metric+common+20*fix,value=a['strip_X'][0]*rt(2)*normal[0]*H[0]+fix,
           mask=mask,metric=metric,common=common,fix=fix,H=H)

def upper_low(a,N,T,n,t,lift):
    # Reprice the low cap only where deep comparisons are used.
    S=P.moment(N,T,n,t)
    r0=iv.exp(-I(T))
    q=r0**P.delta
    H=2*I('10.556637')
    v=2*I('4.807')
    lift=v*lift
    E,DE,d,Dd,V,DV=a['cap_deep_metric']
    J=hn(E,d,V,E,d+DE,Dd+V,DV)*a['cap_deep_force']
    c=100*max(a['ell_deep'])*lift*q
    # Same low outer reserve; verify its proof uses only dominated inputs.
    assert all(b<=I(str(x)) for b,x in zip(a['B'],limits['B']))
    assert all(b<=I(str(x)) for b,x in zip(a['S'],limits['S']))
    assert a['cap_X']<5 and max(a['ell'])<I('1e-7')
    O=I(10)**6*rt(T)*S
    cp=a['cap_deep_X']
    return dict(normal=cp*(H+c)+O,plane=cp*(a['Binfty']+100*max(a['Bdiff'])*q)*lift+O,
             interior=J*q*H+4*cp*c+O,
             angle=2000*r0+40*q*v*max(a['S_deep'])+1000*q*v*max(a['ell_deep'])+O,
             O=O,r0=r0,J=J,S=S)

def finish(a,z,k):
    mat=hn(z['plane'],k['W']*z['normal']+k['p']*z['plane'])
    i=z['interior']+k['transport']*mat
    vol=k['volume']
    if 'O' in z:
        vol*=((a['cap_d_over_r']*z['r0'])**I('2.5')*z['normal']+I('.14')**I('2.5')*z['O'])
    else:
        vol*=I('.14')**I('2.5')*z['value']
    angle=hn(vol,z['angle'])
    return dict(i=i,material=mat,volume=vol,A=angle,
                beta=angle+I('42.2')*i+I('1e-8'),b=mat+26*i+I('1e-8'))

def design(a,coeff,lo,hi,params):
    x,y=[finish(a,t,coeff) for t in (lo,hi)]
    beta=hn(x['beta'],y['beta'])
    b=hn(x['b'],y['b'])
    p=I('42.2')
    # Positive root at M=7418
    t=(rt((26*p)**2+(p*p+1)*(7418**2-26**2))-26*p)/(1+p*p)
    result={}
    for h in ('.05','.10','.15'):
        q=hn(beta,I(h))
        free=(1-q)**2*t*t-b*b
        ceiling=rt(free) if q<1 and free>0 else None
        def M(z):
            t=hn(b,I(z))/(1-q)
            return hn(26+p*t,t)
        result[h]=dict(q=q,ceiling=ceiling,M={str(z):M(z) if q<1 else None for z in (35,45,60)})
    return dict(params=params,rank=14*params['n']+6,beta=beta,b_har=b,preimages=result,
                low=x,high=y,low_trial=lo,high_trial=hi)

def comparison(a):
    return float(mp.mpf(a.b))

def tuned(N,T):
    for n in range(N*T//4+4,300):
        t=round(math.acosh(4*(n-3)/(N*T)),5)
        s=2*math.exp(N*T*math.sinh(t)/4-(n-3)*t)/(1-math.exp(-t))
        if 2.e8*math.sqrt(T*N)*(N+4.5)**3*s<.00010:
            return n,str(t)
    raise ArithmeticError('moment window')

def verify(s):
    mp.prec=iv.prec=180
    controls=P.arithmetic()
    # Recover the unmodified P5-B strip comparison before changing inputs.
    ref=intervals({k:([str(x) for x in v] if isinstance(v,list) else str(v)) for k,v in limits.items()})
    for n,j in [(16,3),(29,2)]:
        hi=upper_high(ref,n,I('.81'),I('.28'),j)
        old=P.high(n,order=j)
        for k,u in [('mask','cut'),('metric','curvature'),('plane','plane'),('normal','normal'),('angle','A')]:
            assert abs(hi[k]-old[u])<I('1e-40')
        assert hi['common']<=old['common']
    # One more positive-vector iteration than P5-B.
    assert coefficients(ref)['W']<=P.coeff_costs()[1]
    le=P.angle_lift()
    assert le<I('4.657') and s['T']==18
    assert I('.14')**P.delta<I('.285')
    assert all(v['univalence']<1 and v['signed_det']>0 for v in s['cap'].values())
    assert all(v['min_cap_pair']>0 and v['min_cap_other_edge']>0 for v in s['bulk'].values())
    assert all(v['min_sv']>0 for v in s['trace'].values())
    assert all(.415<v['L']<.592 for k,v in s['boundary'].items() if k!='8')
    # Lower bound for Frobenius r^(1-delta) radial derivative on the e8 arm.
    L8=I('.319')
    R=I('.03')
    controls['e8_radial_DE_if_L_le_319']=rt(2)*4*R**(1-P.delta)*(1+R/L8)**3/L8
    assert controls['e8_radial_DE_if_L_le_319']>6
    allcases={}
    guardsets={}
    for j in [3,2]:
        for w in widths:
            key=f'{j}/{w}'
            raw=reduce_samples(s,j,w)
            env=envelope(raw)
            a=intervals(env)
            coeff=coefficients(a)
            guardsets[key]=dict(measured=raw,assumed=env,coefficients=P.display(coeff),table=table(raw))
            rows=table(raw)
            assert all(r['sample']<=r['limit'] or r['deep_only_reference'] for r in rows),rows
            for f in s['separation'][str(j)]:
                assert min(v for group in f[str(w)].values() for v in group.values())>0
            for name,v in s['strip'][str(j)].items():
                assert min(v[str(w)]['oriented_det_rho2'],v[str(w)]['parallel'])>0
            for N in [14,15,16,17,18,20,22,24,26,29]:
                opt=[]
                for b in ('.18','.20','.22','.24','.26','.28','.30','.32','.34','.36','.38'):
                    y=upper_high(a,N,I(str(w)),I(b),j)
                    opt.append((comparison(finish(a,y,coeff)['beta']),b,y))
                _,b,hi=min(opt)
                for T in [18,19,21]:
                    n,t=tuned(N,T)
                    lo=upper_low(a,N,T,n,t,le)
                    args=dict(j=j,w=w,width=b,N=N,T=T,n=n,t=t)
                    d=design(a,coeff,lo,hi,args)
                    allcases[(j,w,N,T,n)]=d
                    if T==18 and N<=16:
                        for u in range(n-5,n):
                            tau=str(round(math.acosh(4*(u-3)/(N*T)),5))
                            small=upper_low(a,N,T,u,tau,le)
                            opts=dict(j=j,w=w,width=b,N=N,T=T,n=u,t=tau)
                            allcases[(j,w,N,T,u)]=design(a,coeff,small,hi,opts)
                if w==.81 and j==3 and N==16:
                    args=dict(j=j,w=w,width='.28',N=16,T=21,n=142,t='1.12')
                    fixed=design(a,coeff,upper_low(a,16,21,142,'1.12',le),
                              upper_high(a,16,I('.81'),I('.28'),3),args)
    def best(j,w=None,N=None,T=None,rank_first=True):
        opts=[v for (k,a,b,c,_),v in allcases.items() if k==j and
              (w is None or a==w) and (N is None or b==N) and (T is None or c==T) and v['beta']<I('.25')]
        if rank_first:
            return min(opts,key=lambda v:(v['rank'],comparison(v['beta'])))
        return min(opts,key=lambda v:comparison(v['b_har']))
    selected={'fixed_P5B':fixed,'main':best(3),'quadratic':best(2),'material':best(3,rank_first=False)}
    selected['more_moments']=allcases[(3,.9,14,18,117)]
    for w in widths:
        for j in [3,2]:
            selected[f'order{j}_w{w}']=best(j,w)
    for case in selected.values():
        assert case['beta']<I('.25')
        assert case['preimages']['.15']['M']['60']<7418
        for row in case['preimages'].values():
            threshold=row['ceiling']
            assert threshold>60
            t=hn(case['b_har'],threshold)/(1-row['q'])
            assert abs(hn(26+I('42.2')*t,t)-7418)<I('1e-38')
    grid=[{k:v[k] for k in ['params','rank','beta','b_har']} for v in allcases.values()]
    return dict(status='[CONDITIONAL] 180-bit scalar bounds only, assuming sampled envelopes globally and the P5-B hypotheses',
              interval_units='Two decimal endpoints enclose each comparison expression, not the unknown operator norm.',
              arithmetic=P.display(controls),lift=P.display(le),guards=guardsets,
              table=table(reduce_samples(s,3,.81)),cases=P.display(selected),search=P.display(grid),
              geometry_certified=False,finite_grams_certified=False,bridge='BLOCKED')

def report(b):
    print('[MEASURED] j=3, w=.81. * compares the whole cap with a deep-only limit.')
    print('Guard                       P5-B          Sample     Limit/sample')
    for row in b['table']:
        v=row['limit_over_sample']
        name=row['guard']+('*' if row['deep_only_reference'] else '')
        print(f"{name:24s} {row['limit']:9.5g} {row['sample']:15.7g} {v or math.inf:13.5g}")
    print('[MEASURED] additional strip metrics at .81 and .90')
    for key in ('2/0.81','3/0.9','2/0.9'):
        for row in b['guards'][key]['table']:
            if row['guard'].startswith('strip_'):
                print(f"{key} {row['guard']:17s} {row['limit']:9.5g} {row['sample']:15.7g} {row['limit_over_sample']:13.5g}")
    print('[CONDITIONAL] rank, beta, b_har, M(60,.15)')
    for k,v in b['cases'].items():
        print(k,v['params'],v['rank'],*[float(q[-1]) if q else None for q in
          (v['beta'],v['b_har'],v['preimages']['.15']['M']['60'])])

    print('Main case h, sufficient z below, M(35), M(45), M(60)')
    for h,row in b['cases']['main']['preimages'].items():
        print(h,float(row['ceiling'][0]),*[float(y[-1]) for y in row['M'].values()])

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--measure',action='store_true')
    ap.add_argument('--write',action='store_true')
    args=ap.parse_args()
    s=measure() if args.measure else json.loads(OUT.read_text())['samples']
    b=verify(s)
    report(b)
    if args.write:
        OUT.write_text(json.dumps(dict(samples=s,budget=b),indent=2,allow_nan=False)+'\n')
    log('done')
