"""[MEASURED] Decoupled real fibers, finite-grid P7-B preimage audit."""
import os,sys,ctypes
if sys.platform=="darwin" and os.environ.get("MallocLargeCache")!="0" and __name__=="__main__":
    os.execve(sys.executable,[sys.executable,"-B",*sys.argv],dict(os.environ,MallocLargeCache="0",VECLIB_MAXIMUM_THREADS="12"))
def release():
    if sys.platform=="darwin": ctypes.CDLL(None).malloc_zone_pressure_relief(None,0)
from pathlib import Path
import time, resource, json
import numpy as np
import scipy.linalg as la
from scipy.special import roots_legendre
import proto_p6b_hybrid_P_span as b
a,p=b.a,b.p
out=Path(__file__).with_name('p7b_full_span_results.json')
start=time.perf_counter()
def log(*args):
    print(round(time.perf_counter()-start,2),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//10**6,*args,flush=True)

def spectral(X):
    return b.top(X.T@X)

def fibers():
    global k,w
    x,w=roots_legendre(384)
    k=7*(1+x)
    w*=7/np.pi
    z=1.5+1j*k
    c=np.cos(a.alpha*z)
    D=z*(c+1)*(c-1)*(c+1/3)*np.exp(-3*a.alpha*k)
    q=np.sqrt(w)/np.abs(D)/(1+k*k)**.75
    Q=[q/la.norm(q)]
    prev=0.
    for _ in range(197):
        y=x*Q[-1]
        v=y-(Q[-1]@y)*Q[-1]-prev
        prev=la.norm(v)*Q[-1]
        Q.append(v/la.norm(v))
    Q=np.stack(Q,axis=1)
    def space(X,Q):
        t,h=roots_legendre(224)
        M=np.exp(1j*(.5*X*(1+t))[:,None]*k)*np.sqrt(.5*X*h[:,None]*w)
        return np.vstack([M.real,M.imag])@Q
    def split(X,Q,eps):
        _,s,V=la.svd(space(X,Q),full_matrices=False)
        j=int(sum(s*s>eps))
        return Q@V[:j].T,Q@V[j:].T,dict(rank=j,last=s[j-1]**2,first_out=s[j]**2)
    A,_,act=split(18.9,Q,1e-11)
    stats=dict(active=act,stieltjes_max=float(abs(Q.T@Q-np.eye(198)).max()),splits={})
    for X in [6.5,8.,5.5]:
        M,H,info=split(X,A,1e-12)
        info.update(deep_mid=spectral(space(X,H))**2,mid_outside=1-la.svdvals(space(X,M))[-1]**2,
                    gram=spectral(np.c_[M,H].T@np.c_[M,H]-np.eye(A.shape[1])))
        stats['splits'][X]=info
    log(stats)
    return M,H,stats
def spectra(Q):
    return (Q*np.sqrt(w[:,None])/(1+k[:,None]**2)**.75)
def init_seed(H):
    b.k=k
    b.z=1.5+1j*k
    b.Y=np.einsum('kf,ij->kijf',spectra(H),np.c_[np.eye(4),1j*np.eye(4)[:,1:]]).reshape(len(k),4,-1)
    realmat,z,Y,rows,L=b.realmat,b.z,b.Y,b.rows,b.L
    # Orthogonal compression of kernel rows over the finite sampled u range.
    # Include the conormal kernels. Pure translation samples lose the nearby
    # Dirichlet pole in the angular derivative, even at high radial resolution.
    phase=np.exp(1j*np.linspace(-29,-2,320)[:,None]*k)
    H=realmat(np.vstack([phase,phase*z/np.sin(z*a.alpha),phase*z/np.tan(z*a.alpha)]))
    _,s,B=la.svd(H,full_matrices=False)
    basis=B[s>1e-14*s[0]].T.copy()
    kernel_error=0.
    for d in (0.,.1,1.,a.alpha):
        for j in range(4):
            K=realmat(np.exp(1j*k*np.linspace(-26.3,-3.5,100)[:,None])*z**j*
                      (np.cos if j%2 else np.sin)((a.alpha-d)*z)/np.sin(a.alpha*z))
            kernel_error=max(kernel_error,float(la.norm(K-K@basis@basis.T)/max(1,la.norm(K))))
    assert kernel_error<1e-10
    v=[]
    for site in ['A','U','D']:
        I=rows[site]
        A=Y[:,I].copy()
        for j,r in enumerate(I):
            if (site=='U' or site=='A' and r<2):A[:,j]=A[:,j].conj()
        A*=np.exp(-1j*k[:,None]*np.log(L[I]))[:,:,None]
        c,E=la.eigh(p.capmatrix(site))
        W=E@((np.sin(z*a.alpha)/z)[:,None,None]*(E.T@A)/(np.cos(z*a.alpha)[:,None,None]-c[:,None]))
        v.extend(basis.T@np.vstack([g.real,g.imag]) for g in W.transpose(1,0,2))
    traces=np.vstack(v)
    p.log('kernel basis',basis.shape,traces.shape)
    b.traces,b.basis,b.kernel_error=traces,basis,kernel_error

def refine(M,H):
    # Restrict the response concentration test to the isometrically deep space.
    z=1.5+1j*k
    phase=np.exp(1j*np.linspace(-4.3,4.3,66)[:,None]*k)
    rows=[]
    for c in [-1,-1/3,1]:
        for d in [0.,a.alpha/2]:
            V=phase*np.sin((a.alpha-d)*z)/(z*(np.cos(z*a.alpha)-c))
            rows.extend([V@spectra(H),(V*z**2)@spectra(H)])
    W=np.vstack(rows)
    _,s,V=la.svd(np.vstack([W.real,W.imag]),full_matrices=False)
    j=int(sum(s>5.e-8))
    log('response',s[:14],j)
    return np.c_[M,H@V[:j].T],H@V[j:].T,H@V[:j].T,s.tolist()

def smooth_chart():
    # Suppress noise differentiated three times in r_ref -> s/(1-s/L).
    for key,v in b.warp.items():
        x=np.arange(-16.,-2.18,.20)
        y=v(x)
        y=y[0]+(y-y[0])*(1-p.stepdown(x,-16,-14))
        b.warp[key]=p.spline(np.r_[np.arange(-38,-16,.20)[:-1],x],
                    np.r_[np.full(len(np.arange(-38,-16,.20))-1,y[0]),y],k=7)
    for key,v in b.recover.items():
        x=np.arange(-22,-2.4,.15)
        b.recover[key]=p.spline(x,v(x),k=7)

# Additional trace variables, harmonic Gaussian lifts on the *reference* tip
# metric. No link inverse or target is used to build or fit these variables.
centers=-np.arange(3.2,21.5,.155)
sigma=.23
def setup():
    global m0,extra
    a.ng=24
    a.spacing=.164
    a.na=20
    a.degree=52
    a.pd=10
    b.load()
    b.setup_chart()
    smooth_chart()
    m0=a.m
    extra={}
    for e in p.names:
        for l,r,t in a.ids[e]:
            for j in [r,t]:
                if j[0] in extra:continue
                extra[j[0]]=np.arange(a.m,a.m+len(centers))
                a.m+=len(centers)
    a.V=[np.pad(t,((0,0),(0,0),(0,a.m-m0))) for t in a.V]
    log('trial',a.m,a.layout()[1])

def freq():
    t,g=roots_legendre(16)
    # integrate through k=37, resolving the nearby Dirichlet pole
    u=np.r_[0,.22,.7,np.arange(1.,38.,.97)]
    K=(np.diff(u)[:,None]*(t+1)*.5+u[:-1,None]).ravel()
    G=(.5*np.diff(u)[:,None]*g).ravel()
    return K,G*sigma*np.sqrt(2/np.pi)*np.exp(-.5*(sigma*K)**2)
K,GK=freq()
shift=np.exp(-1j*K[:,None]*centers)
trans=np.vstack([shift.real,-shift.imag])
def packets(f,i,pts,X,edge=False):
    count=3 if edge else 10
    M,ang=b.metrics[f,i]
    x=a.lin(pts)-a.const(a.vertices[i])
    t=x.real*(M[0,0]+1j*M[0,1])+x.imag*(M[1,0]+1j*M[1,1])
    u=a.unary(a.rad(t),lambda r,j:np.log(r) if not j else (-1)**(j-1)*a.factorial(j-1)/r**j)
    theta=a.angle(t)*a.alpha/ang
    r=a.rad(x)
    win=a.unary(r,lambda r,j:np.polynomial.Polynomial([1,0,0,-10,15,-6]).deriv(j)(
        ((r-.17)/.33).clip(0,1))/.33**j*((r>.17)&(r<.5) if j else 1))
    # Precompose physical jet transport and multiplication by the rim window.
    z=1.5+1j*K
    for h in range(2):
        e=(i-h)%5
        info=a.edgeinfo(f,e)
        if not info:continue
        ray=a.vertices[(i+1-2*h)%5]-a.vertices[i]
        v=u-a.const(np.log(la.norm(np.array([ray.real,ray.imag])@M)))
        d=theta if not h else a.const(a.alpha)-theta
        P=a.transform(v,d)/a.fac[:,None,None]
        link=a.change(X,a.mul(win[:,:,None],P)*a.fac[:,None,None])
        # The homogeneous second derivatives give both angular orders 2 and 3.
        E=np.exp(v[0,:,None]*z)*(GK/np.sin(z*a.alpha))
        A=(a.alpha-d[0,:,None])*z
        sn,co=E*np.sin(A),-E*np.cos(A)
        def dot(q):
            return np.concatenate([q.real,q.imag],axis=1)@trans
        R=[dot(sn*z**j) for j in range(2 if edge else 4)]
        T=[dot(co*z**j) for j in range(1,2 if edge else 4)]
        Y=[R[0],R[1],T[0]]
        if not edge:Y.extend([R[2],T[1],-R[2],R[3],T[2],-R[3],-T[2]])
        yield [(extra[(t if h else s)[0]],vec) for l,s,t,vec in info],a.change(
            link[:count,:,:count],np.stack(Y))

from contextlib import contextmanager

@contextmanager
def localize(f,i):
    # Retain only incident polar ramps in the large Cartesian jet tensors.
    old=a.m,a.ids,a.V
    ids=[np.arange(4)]
    for rows in a.ids.values():
        for l,_,_ in rows:ids.append(l)
    rad=[]
    for h in range(2):
        for _,s,t,v in a.edgeinfo(f,(i-h)%5):
            rad.append(t if h else s)
    R=np.unique(np.concatenate(ids+rad))
    P=np.unique(np.concatenate([extra[j[0]] for j in rad]))
    inv=np.zeros(a.m,int)
    inv[R]=np.arange(len(R))
    a.m=len(R)
    a.ids={e:[(inv[l],inv[r],inv[t]) for l,r,t in rows] for e,rows in a.ids.items()}
    a.V=[v[:,:,R] for v in a.V]
    try:yield R,P
    finally:a.m,a.ids,a.V=old

def coords(f,i,z,w,jet):
    y=a.geom(f,z,b.cache)
    jet=jet+a.weld(b.cache).delta(f,*y[0].T)*a.fac
    X,jac=a.invmap(y)
    w=w*abs(jac)
    d=np.minimum(.14,la.norm(y[0]-a.endpts(f)[i],axis=1))
    D=a.opjet(jet,w,d)
    H=np.stack([np.sqrt(w*d**(2*(k+j)-5)*a.comb(k+j,j)) for k,j in a.pairs])
    return jet,X,w,D,H

def wave(f,i,z,J,P):
    jet,X,w,D,H=J
    L=np.zeros((3*len(z),len(P)))
    B=[np.zeros((10,len(z),len(P))) for _ in range(3)]
    vol=np.zeros(len(P))
    ix=np.flatnonzero(abs(z-a.vertices[i])<.5)
    if len(ix):
        for info,R in packets(f,i,z[ix],X[:,ix]):
            for idx,v in info:
                q=np.searchsorted(P,idx)
                for c in range(3):
                    B[c][:,ix[:,None],q]+=R*v[c]
    for c in range(3):
        L+=a.operate(D[:,:,:,c],B[c])
        if not f:vol+=12*(w*(1 if c==2 else -jet[:,1+c]))@B[c][0]
        B[c]*=H[:,:,None]
        B[c]=B[c].reshape(-1,len(P))
    return L,B,vol

def groups(rule,f):
    n,r=a.rules[rule]
    z,w=a.quadrature(n,r)
    jet=a.fetch(b.data,n,f)
    for i,g in enumerate(np.split(np.arange(len(z)),[len(z)//5,3*len(z)//5])):
        yield i,z[g],w[g],jet[g]

def batches(z,w,jet,size=310):
    for ix in np.array_split(np.arange(len(z)),int(np.ceil(len(z)/size))):
        yield z[ix],w[ix],jet[ix]

def solve(K,B,eps):
    s=1/np.sqrt(K.diagonal().clip(1e-40))
    return s[:,None]*la.solve(s[:,None]*K*s+eps*np.eye(len(K)),s[:,None]*B,assume_a='pos')

def build(f):
    ind,counts=a.layout()
    pn=[len(a.planar_ids(j)) for j in [0,1]]
    cuts=np.cumsum([0,a.m,*pn,counts[f]])
    def indices(j):return np.arange(cuts[j],cuts[j+1])
    m=cuts[1]
    mat=[np.zeros((m+n,m+n)) for n in pn]
    rhs=np.zeros((cuts[-1],cuts[-1]))
    vol=np.zeros(len(rhs))
    sub=[]
    for i,zz,ww,jets in groups(0,f):
        A=None
        for z,w,jet in batches(zz,ww,jets):
            with localize(f,i) as (R,P):
                B=a.block(f,i,z,w,jet,b.cache)
            S=np.r_[R,P]
            if A is None:
                I=ind[f][i]
                ids=np.r_[S,indices(1),indices(2),cuts[3]+I]
                A=np.zeros((len(ids),len(ids)))
                Z=np.zeros((len(S)+len(I),)*2)
                Z[:len(R),:len(R)]=B['jet'].T@B['jet']
                C=[np.zeros((len(S)+n,)*2) for n in pn]
            L,W,v=wave(f,i,z,coords(f,i,z,w,jet),P)
            F=np.hstack([B['F'],L,B['L'][0][:,:pn[0]],B['L'][1][:,:pn[1]],B['L'][2]])
            A+=F.T@F
            if not f:
                vol[ids]+=np.concatenate([B['vol'],v,B['transport'][0][:pn[0]],B['transport'][1][:pn[1]],B['volz'][f]])
            for j in range(3):
                H=np.hstack([B['W'][j],W[j],B['M'][j][:,:pn[j]] if j<2 else B['M'][f]])
                if j<2:C[j]+=H.T@H
                else:Z+=H.T@H
                del H
            del B,F,W
        for j in range(2):
            ix=np.r_[S,m+np.arange(pn[j])]
            mat[j][np.ix_(ix,ix)]+=C[j]
        rhs[np.ix_(ids,ids)]+=A
        sub.append((ids,A,Z,len(S)))
        release()
        log('sector',f,i,len(ids))
    fields=[]
    G=np.zeros((m,m))
    for j in range(2):
        H=mat[j]
        U=solve(H[m:,m:],-H[m:,:m],1e-14)
        fields.append(np.pad(U,((0,counts[j]-len(U)),(0,0))))
        G+=H[:m,:m]+H[:m,m:]@U
    E=np.vstack([np.eye(m),fields[0][:pn[0]],fields[1][:pn[1]]])
    d=cuts[3]
    B=rhs[d:,:d]@E
    del mat,C,H
    release()
    V=solve(rhs[d:,d:],-B,3.e-13)
    fields.append(V)
    del rhs
    release()
    E=np.vstack([E,V])
    I=np.zeros_like(G)
    for ids,A,Z,l in sub:
        X=E[ids]
        I+=X.T@(A@X)
        X=np.vstack([X[:l],X[l+sum(pn):]])
        G+=X.T@(Z@X)
    del sub,X,A,Z
    release()
    log('trained',f)
    return dict(fields=fields,I=(I+I.T)/2,G=(G+G.T)/2,volume=vol@E,inv=np.zeros((counts[f],0)),volz=np.empty(0))

def targets(M):
    V=(np.exp(1j*p.x[:,None]*k)@spectra(M))*np.sqrt(p.step)*p.window
    U=p.fourier(V.real,1.5)
    S=p.fourier(-V.imag,1.5)
    return np.vstack([np.hstack([np.kron(np.eye(4),U),np.kron(np.eye(4)[:,1:],S),
                                 np.zeros((4*p.N,6))]),np.eye(6,7*M.shape[1]+6,k=7*M.shape[1])])

def train(M):
    fs=[build(f) for f in (0,1)]
    I,G=[sum(v[q] for v in fs) for q in ['I','G']]
    G[3,3]+=1
    a.fftgrid(1536)
    release()
    T,_,proj=a.boundary(fs,b.cache,b.arcs,np.eye(a.m))
    release()
    U=targets(M)
    R=1/np.sqrt(G.diagonal())
    B=T*R
    log('boundary',B.shape)
    Q=la.qr(B,mode='economic')[0]
    floor=spectral(U-Q@(Q.T@U))
    log('floor',floor)
    trials=[]
    failed=[]
    J=B.T@B
    D=B.T@U
    for weight in [42.2,15.,5.]:
        for lam in [0.,1e-10,1e-8,1e-6,1e-5]:
            A=J+R[:,None]*(weight**2*I+lam*G)*R
            try:X=R[:,None]*la.solve(A,D,assume_a='pos')
            except la.LinAlgError:
                failed.append(dict(weight=weight,lam=lam))
                log('not PD',weight,lam,la.eigvalsh(A,subset_by_index=(0,0)))
                continue
            E=T@X-U
            F=b.top(X.T@I@X)
            L=spectral(E)
            Z=b.top(X.T@G@X)
            trials.append(dict(weight=weight,lam=lam,F=F,G=L,Z=Z,h=L+42.2*F,z=Z+26*F))
            log('trial',trials[-1])
            if weight==42.2 and lam==1e-6:fixed=X
    return fs,proj,fixed,T@fixed-U,dict(floor=floor,sweep=trials,nonpositive=failed)

baseedge=a.edge


def bubbles(f,i,z,X):
    # Unit-side reference radius .015 maps inside the physical .01 cap.
    q=a.local(i,z)
    r=a.rad(q)
    t=a.angle(q)
    u=a.unary(r,lambda v,j:np.log(v/.015) if not j else (-1)**(j-1)*a.factorial(j-1)/v**j)
    link=np.einsum('inj,jnk->ink',X,a.transform(u,t))
    nd=14
    ind=np.arange(0,nd) if i else np.arange(f,nd,2)
    T=a.angular(t[0])[:,:,ind+2]
    x=u[0,:,None]
    centers=-np.arange(.2,10.1,.195)
    y=np.minimum(x,0.)
    g=(y-centers)/.26
    ga=np.exp(-.5*g*g+1.5*centers)
    R=[ga,-g*ga/.26,(g*g-1)*ga/.26**2,(3*g-g**3)*ga/.26**3]
    e=np.exp(y)
    W=[(1-e)**4,-4*e*(1-e)**3,4*e*(1-e)**2*(4*e-1),
       -4*e*(1-e)*(16*e**2-11*e+1)]
    R=[sum(a.comb(h,j)*W[j]*R[h-j] for j in range(h+1)) for h in range(4)]
    U=np.stack([(R[j][:,:,None]*T[l][:,None,:]).reshape(len(z),len(centers)*len(ind)) for j,l in a.pairs])
    return a.change(link,U)

def seedrows(f,i,z,J,deep):
    # Also sample the unrefined split on the very same quadrature.
    jet,X,w,D,H=J
    sel,u,V=b.seed(f,i,z,X)
    S=b.trace_map(V)
    ix=np.tile(sel,3)
    F=np.zeros((3*len(z),S.shape[1]))
    W=[]
    vol=np.zeros(deep)
    for c in range(3):
        R=np.concatenate([v[:,:,:,c] for v in V.values()],axis=2)
        F[ix]+=a.operate(D[:,:,:,c][:,sel],R)@S
        W.append((R*H[:,sel,None]).reshape(-1,len(S))@S[:,:deep])
        if not f:vol+=12*(w[sel]*(1 if c==2 else -jet[sel,1+c]))@R[0]@S[:,:deep]
    ann=ix.copy()
    ann[ix]=np.tile(u>=np.log(.01),3)
    cap=abs(z-a.vertices[i])<.015
    assert np.all(sel[cap]) and np.all(u[cap[sel]]<np.log(.01))
    U=bubbles(f,i,z[sel],X[:,sel])
    L=a.operate(D[:,:,:,2][:,sel],U)
    M=(U*H[:,sel,None]).reshape(-1,U.shape[2])
    return dict(F=F,W=W,vol=vol,ann=ann,sel=sel,L=L,M=M,volz=12*w[sel]@U[0] if not f else 0.)

def deep_edges(deep,corr):
    s=a.expit(p.x.clip(-20,20))
    result=[]
    for j,key in enumerate(p.names):
        l,inv=b.arcs[key]
        t=inv(abs(2*s-1) if not j else s)
        pieces=([(0,2,[1.])] if j==0 else [(1,0,[1.])] if j==1 else
                [(0,1,p.P[:,0]),(1,1,p.P[:,1]),(0,0,-p.P[:,2])])
        E=np.zeros((len(pieces[0][2]),p.N,2*deep))
        for f,i,weight in pieces:
            branch=a.branch(f,i)
            r=(1-t)/2 if j==0 else (1-t if branch=='1b' else t)
            v=a.vertices[i+1]-a.vertices[i]
            pts=a.vertices[i]+v*r
            y=a.geom(f,pts,b.cache)
            X,_=a.invmap(y)
            tang=np.array([v.real,v.imag])@y[1:3].transpose(1,0,2)
            pv=p.spline(np.linspace(-36,36,721),b.cache['p'+branch],k=7)(np.log(t/(1-t)))
            if j==2:pv+=a.weld(b.cache).delta(f,*y[0].T)[:,1:3]
            u,N=a.conormal(f,tang,pv)
            for site in [i] if j==0 else [i,i+1]:
                mask=np.flatnonzero(r<.1 if i==site else r>.9)
                for ind in np.array_split(mask,len(mask)//320+1):
                    sel,_,V=b.seed(f,site,pts[ind],X[:,ind],True)
                    ix=ind[sel]
                    if not len(ix):continue
                    val=np.hstack([np.einsum('inmc,ni,nc->nm',M[1:3],u[ix],N[ix],optimize=True)
                                   for M in V.values()])@b.trace_map(V)[:,:deep]
                    R=bubbles(f,site,pts[ix],X[:,ix])
                    B=N[ix,2,None]*np.einsum('ni,inm->nm',u[ix],R[1:3])
                    for g,wt in enumerate(weight):
                        E[g,ix,:deep]+=wt*val
                        E[g,ix,deep:]+=wt*(B@corr[f,site])
        for B in E:
            result.append(p.fourier(B*(p.window*np.sqrt(p.step/(l*s*(1-s)))[:,None]),1.5))
    return np.vstack(result+[np.zeros((6,2*deep))])
def stats(Z,F,E):
    G=E.T@E
    data={}
    cols={}
    for name,A in [('F',F),('G',G),('Z',Z)]:
        data[name]=b.top((A+A.T)/2)
        cols[name]=np.sqrt(A.diagonal().clip(0))
    for q in [data,cols]:
        q.update(z=q['Z']+26*q['F'],h=q['G']+42.2*q['F'])
    data['worst']={name:[int(np.argmax(t)),float(t.max())] for name,t in cols.items()}
    return data

def coupling(z,h):
    A=np.hypot(85.68,z)
    q=np.hypot(.1339,h)
    t=A/(1-q) if q<1 else None
    return dict(a=A,q=q,M=np.hypot(26+42.2*t,t) if t else None)

def audit(rule,M,H,trained,corr):
    fs,proj,X,asm,fit=trained
    m=X.shape[1]
    d=7*H.shape[1]
    size=m+d
    I=np.zeros((size,size))
    Z=np.zeros_like(I)
    Z[:m,:m]=np.outer(X[3],X[3])
    seedI=np.zeros((b.traces.shape[1],)*2)
    ann=np.zeros_like(seedI)
    seedZ=np.zeros((d,d))
    seedvol=np.zeros(d)
    corrvol=np.zeros(d)
    change=np.zeros_like(I)
    reduction=np.zeros_like(I)
    fine=[]
    homogeneous=[]
    ind,counts=a.layout()
    by_sector=[]
    for f in range(2):
        fields=[L@X for L in fs[f]['fields']]
        vol=np.zeros(m)
        delta=np.zeros((counts[f],size))
        dv=np.zeros(size)
        for i,zz,ww,jets in groups(rule,f):
            K=RHS=Km=Cross=V=0
            Kp=Rp=Mp=Cp=Vp=0
            local=0
            for j,(z,w,jet) in enumerate(batches(zz,ww,jets,295)):
                with localize(f,i) as (R,P):
                    B=a.block(f,i,z,w,jet,b.cache)
                J=coords(f,i,z,w,jet)
                L,W,v=wave(f,i,z,J,P)
                F=np.zeros((3*len(z),size))
                F[:,:m]=B['F']@X[R]+L@X[P]
                vol+=B['vol']@X[R]+v@X[P]
                if not j:
                    T=B['jet']@X[R]
                    Z[:m,:m]+=T.T@T
                has=(abs(z-a.vertices[i])<.09).any()
                if has:
                    C=seedrows(f,i,z,J,d)
                    seedI+=C['F'].T@C['F']
                    A=C['F'][C['ann']]
                    ann+=A.T@A
                    seedvol+=C['vol']
                    F[:,m:]=C['F'][:,:d]
                    sel=C['sel']
                    rows=np.tile(sel,3)
                    mask=np.tile(sel,10)
                    if rule:
                        F[rows,m:]+=C['L']@corr[f,i]
                        if not f:corrvol+=C['volz']@corr[f,i]
                for c,odd in enumerate([0,1,f]):
                    Y=fields[c][ind[odd][i]]
                    n=len(a.planar_ids(odd)) if c<2 else len(Y)
                    F[:,:m]+=B['L'][c][:,:n]@Y[:n]
                    if not f:vol+=(B['transport'][c] if c<2 else B['volz'][0])@Y
                    T=B['W'][c]@X[R]+W[c]@X[P]+B['M'][odd][:,:n]@Y[:n]
                    Z[:m,:m]+=T.T@T
                    if has:
                        A=C['W'][c]
                        seedZ+=A.T@A
                        if rule and c==2:A=A+C['M']@corr[f,i]
                        Z[m:,m:]+=A.T@A
                        Z[:m,m:]+=T[mask].T@A
                local+=F[:,:m].T@F[:,:m]
                I+=F.T@F
                if not rule and has:
                    K+=C['L'].T@C['L']
                    RHS+=C['L'].T@F[rows]
                    Km+=C['M'].T@C['M']
                    Cross+=C['M'].T@np.hstack([T[mask],A])
                    V+=C['volz']
                if rule:
                    width=a.na if i else a.na//2
                    idx=np.arange(n-a.nr*width,n).reshape(a.nr,width)[:,:14 if i else 7].ravel()
                    D=B['L'][2][:,idx]
                    U=B['M'][f][:,idx]
                    Kp+=D.T@D
                    Rp+=D.T@F
                    Mp+=U.T@U
                    Cp+=U.T@T
                    if not f:Vp+=B['volz'][0][idx]
                    if has:
                        if not j:cd=np.zeros((len(idx),d))
                        cd+=U[mask].T@A
                    del D,U
                if has:del C,A
                del B,F,T,W
            if not rule:
                U=solve(K,-RHS[:,m:],1e-10)
                corr[f,i]=U
                if not f:corrvol+=V@U
                I[:m,m:]+=RHS[:,:m].T@U
                Z[:m,m:]+=Cross[:,:m].T@U
                for gram,rhs,kmat in [(I,RHS,K),(Z,Cross,Km)]:
                    h=U.T@(rhs[:,m:]+.5*kmat@U)
                    gram[m:,m:]+=h+h.T
            else:
                U=solve(Kp,-Rp,1e-12)
                delta[ind[f][i][idx]]=U
                if not f:dv+=Vp@U
                change+=U.T@(np.hstack([Cp,cd])+.5*Mp@U)
                reduction+=U.T@(Rp+.5*Kp@U)
                del cd
            by_sector.append(b.top(local))
            release()
            log('audit',rule,f,i,by_sector[-1])
        fine.append(dict(fields=fields,volume=vol))
        homogeneous.append(dict(fields=[np.zeros((counts[t],size)) for t in [0,1]]+[delta],volume=dv))
    Z[m:,:m]=Z[:m,m:].T
    I[m:,:m]=I[:m,m:].T
    a.fftgrid(3072 if rule else 1536,.5 if rule else 0)
    if rule:
        E=a.boundary(fine,b.cache,b.arcs,X,proj)[0]-targets(M)
    else:E=asm
    L=deep_edges(d,corr)
    L[-1,:d]=seedvol
    L[-1,d:]=corrvol
    E0=L[:,:d]-targets(H)[:,:-6]
    E=np.hstack([E,E0+L[:,d:]])
    data=dict(mid=stats(Z[:m,:m],I[:m,:m],E[:,:m]),deep=stats(Z[m:,m:],I[m:,m:],E[:,m:]),
              seed=stats(seedZ,seedI[:d,:d],E0),combined=stats(Z,I,E),
              annulus=b.top(ann[:d,:d]),plain_split_annulus=b.top(ann),plain_split_seed_F=b.top(seedI),
              mid_by_sector=by_sector,cross=dict(Z=spectral(Z[:m,m:]),F=spectral(I[:m,m:]),G=spectral(E[:,:m].T@E[:,m:])))
    data['rss_prices']={t:np.hypot(data['mid'][t],data['deep'][t]) for t in ['z','h']}
    data['coupled']=coupling(data['combined']['z'],data['combined']['h'])
    log('measured',data)
    if rule:
        A=a.boundary(homogeneous,b.cache,b.arcs,np.zeros((a.m,size)),proj)[0]
        Z+=change+change.T
        I+=reduction+reduction.T
        E+=A
        data['discrete_homogeneous']=dict(mid=stats(Z[:m,:m],I[:m,:m],E[:,:m]),
            deep=stats(Z[m:,m:],I[m:,m:],E[:,m:]),combined=stats(Z,I,E))
    return data

def main():
    setup()
    M,H,info=fibers()
    M,H,H0,s=refine(M,H)
    init_seed(H)
    S=b.traces
    err=b.kernel_error
    init_seed(H0)
    b.traces=np.hstack([S,b.traces])
    result=dict(status='[MEASURED] sampled quadrature and finite trial spaces',basis=info,extra=H0.shape[1],
                response_sv=s,gram=spectral(np.c_[M,H].T@np.c_[M,H]-np.eye(99)),
                dim_mid=7*M.shape[1]+6,dim_deep=S.shape[1],kernel_error=err)
    result["energies"]=energies(H)
    result["grid"]=dict(p5a_rules=a.rules,FFT=[1536,3072],shift=[0,.5],taper=[15,20],frequency_nodes=384)
    result["trial"]=dict(unknowns=a.m,nr=a.nr,packet_count=len(centers),degree=a.degree,angular=a.na,frequency=a.ng,weight=42.2,lam=1e-6)
    result["status_coupled"]="[CONDITIONAL] sampled prices with beta=.1339 and b_har=85.68"
    trained=train(M)
    corr={}
    result.update(training=trained[-1],train_time=time.perf_counter()-start)
    for j,key in enumerate(['assembly','independent']):
        result[key]=audit(j,M,H,trained,corr)
        result.update(seconds=time.perf_counter()-start,peak_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        if j:result['ratios']={q:{r:result[key][q][r]/result['assembly'][q][r] for r in ['Z','F','G','z','h']}
                               for q in ['mid','deep','combined','seed']}
        if j:out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    log('complete')

def edge_poly(z,s):
    # Only two rows of the recurrence are needed on the boundary.
    d,_=a.ref(z)
    h=a.mul(a.mul(d[0],d[1]),a.mul(d[2],a.mul(d[3],d[4])))
    B=np.stack([h[0],np.einsum('ni,in->n',s,h[1:3])])
    q=[B[:,:,None],np.empty((2,len(z),0))]
    prev=[np.empty((2,len(z),0))]*2
    U=[[q[0][1]],[]]
    for step in a.recurrence(a.degree):
        nxt=[]
        for j,C in enumerate(step):
            X=z.real[None,:,None]*q[j]
            Y=z.imag[None,:,None]*q[1-j]
            X[1]+=s[:,0,None]*q[j][0]
            Y[1]+=s[:,1,None]*q[1-j][0]
            block=np.concatenate([X,Y,q[j],prev[j]],axis=2)@C
            nxt.append(block)
            U[j].append(block[1])
        prev,q=q,nxt
    return [np.hstack(L) for L in U]

def fast_edge(f,i,t,face,cache,A):
    key=a.branch(f,i)
    r=(1-t)/2 if key=='12' else (1-t if key=='1b' else t)
    v=a.vertices[i+1]-a.vertices[i]
    z=a.vertices[i]+r*v
    y=a.geom(f,z,cache)
    X,_=a.invmap(y)
    tangent=np.array([v.real,v.imag])@y[1:3].transpose(1,0,2)
    tab=p.spline(np.linspace(-36,36,721),cache['p'+key],k=7)
    pv=tab(np.clip(np.log(t/(1-t)),-36,36))
    if key in ('1a','1b','48'):
        pv+=a.weld(cache).delta(f,*y[0].T)[:,1:3]
    u,nt=a.conormal(f,tangent,pv)
    s=np.einsum('ni,inj->nj',u,X[1:3,:,1:3])
    fields=face['fields']
    ind,_=a.layout()
    Y=np.zeros((len(z),A.shape[1]))
    bulk_only=not A.any()
    if not bulk_only:
        P=edge_poly(z,s)
        for c,odd in enumerate([0,1,f]):
            Y+=nt[:,c,None]*(P[odd]@fields[c][:P[odd].shape[1]])
        # The global lift touches only vertex and nonpolar variables.
        m,V,ids=a.m,a.V,a.ids
        ix=np.unique(np.concatenate([np.arange(4)]+[l for L in ids.values() for l,_,_ in L]))
        J=np.zeros(m,int)
        J[ix]=np.arange(len(ix))
        a.m=len(ix)
        a.V=[v[:,:,ix] for v in V]
        a.ids={k:[(J[l],q,r) for l,q,r in L] for k,L in ids.items()}
        try:
            for g in np.array_split(np.arange(len(z)),len(z)//700+1):
                h=a.globaljet(f,z[g])
                Y[g]+=np.einsum('nj,jncm,nc->nm',s[g],h[1:3],nt[g],optimize=True)@A[ix]
        finally:
            a.m,a.V,a.ids=m,V,ids
    for site in (i,i+1):
        ix=np.flatnonzero(r<=.5 if site==i else r>.5)
        if not len(ix):continue
        q=a.local(site,z[ix])
        rad=a.rad(q)
        angle=a.angle(q)
        dr=np.einsum('ni,in->n',s[ix],rad[1:3])/rad[0]
        dt=np.einsum('ni,in->n',s[ix],angle[1:3])
        R=a.radii(np.log(2*rad[0]))[:2]@a.RC
        T=a.angular(angle[0])
        for c,odd in enumerate([0,1,f]):
            if c<2:continue   # no polar planar minimization in this section
            sel=slice(2,None) if site else slice(2+odd,None,2)
            B=(R[1,:,:,None]*(dr[:,None]*T[0,:,sel])[:,None,:]+
               R[0,:,:,None]*(dt[:,None]*T[1,:,sel])[:,None,:]).reshape(len(ix),-1)
            Y[ix]+=nt[ix,c,None]*(B@fields[c][ind[odd][site][-B.shape[1]:]])
        if bulk_only:continue
        for h in range(2):
            D=R[1]*(dr*T[0,:,h])[:,None]+R[0]*(dt*T[1,:,h])[:,None]
            for _,l,r1,v in a.edgeinfo(f,(site-h)%5):
                Y[ix]+=(nt[ix]@v)[:,None]*(D@A[r1 if h else l])
        for g in np.array_split(ix,len(ix)//340+1):
            for info,B in packets(f,site,z[g],X[:,g],True):
                D=np.einsum('ni,inm->nm',u[g],B[1:3])
                for j,v in info:Y[g]+=(nt[g]@v)[:,None]*(D@A[j])
    ends=baseedge(f,i,t[:1],face,cache,A)[1]
    return Y,ends,np.zeros((len(t),0))

def energies(H):
    result={}
    x,h=roots_legendre(160)
    for key,lo,hi in [('middle',0.,5.5)]+[(e,np.log(l/.03),np.log(l/.01)) for e,l in zip(p.names,b.L)]:
        mat=np.sqrt(h[:,None]*(hi-lo)/2*w)*np.exp(1j*((x[:,None]+1)*(hi-lo)/2+lo)*k)
        def price(V):
            return dict(common=spectral(np.vstack([V.real,V.imag]))**2,
                        cosine=2*spectral(V.real)**2,sine=2*spectral(V.imag)**2)
        result[key]=dict(lo=lo,hi=hi,isometric=price(mat@H),physical=price((mat/(1+k*k)**.75)@H))
    return result

if __name__=='__main__':
    a.edge=fast_edge
    main()
