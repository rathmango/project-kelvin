"""P4-A [MEASURED] finite section on Sigma_conf. Run with -B. --refresh rebuilds QD inputs."""
import os
for var in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[var]='1'
import json, time, sys, base64, zlib, hashlib
from pathlib import Path
import numpy as np
from scipy import linalg as la, sparse as sp
from scipy.interpolate import BSpline, make_interp_spline as spline
from scipy.special import expit, betainc
from scipy.fft import fft, ifft, fftfreq
start=time.perf_counter()
np.seterr(all="ignore")  # Accelerate raises spurious IEEE flags, check finiteness on output.
def log(*msg):print(round(time.perf_counter()-start,2),*msg,flush=True)
out=Path(__file__).with_name('p4a_schur_spectrum.json')
p=5
left=np.array([0,.001,.0027,.0068,.016,.036,.076,.14,.23,.35,.5])
grid=np.r_[left,1-left[-2::-1]]
def quad(g,order):
    z,w=np.polynomial.legendre.leggauss(order)
    r=np.diff(g)[:,None]/2
    return (g[:-1,None]+r*(1+z)).ravel(), (r*w).ravel()
def maps(cache,f,a,b,da=0,db=0):
    # Ruled interpolation plus a correction flat through order two at the seam
    l,r,t=[spline(cache['t'],cache[k],k=5) for k in
           (('1a','12','top1') if not f else ('24','8','48'))]
    def mix(x,y):
        if da>1:return np.zeros_like(x)
        if da:return y-x
        return x+(y-x)*a[:,None]
    return mix(l(b,db),r(b,db))+(t(a,da)-mix(l(1.)[None,:],r(1.)[None,:]))*(
        [1,3,6,6][db]*b[:,None]**(3-db))
def packed(cache):
    return {k:[list(v.shape),base64.b64encode(zlib.compress(np.asarray(v,'<f8').tobytes())).decode()] for k,v in cache.items()}
def unpack(raw):
    return {k:np.frombuffer(zlib.decompress(base64.b64decode(v)),'<f8').reshape(s) for k,(s,v) in raw.items()}
def refresh():
    import proto_conforming_center as pc
    from verify_p4b_guards_and_L import weld_splines
    S=pc.S
    class Center(pc.ConformingCenter):
        def _build_e48_warmstart_tables(self):pass
        def _build_knot_aligned_phi_panels(self,**kwargs):pass
    spec=[pc.B3.RectBulkFaceRingSpec(i,3,2e-4,.065,48,[13,14,15],[17,21,25],[11,13,16]) for i in range(2)]
    ans=pc.R.A15RingQDSurrogate(S.load_qd_lib(),pc.R.load_ring_lib(),S.compute_exact_homogeneous_bases(7.65),*spec,n_threads=8)
    c=Center(ans,None,None,None,None,*pc.A1G.load_surrogate_qd4())
    log('center')
    t=.5-.5*np.cos(np.linspace(0,np.pi,161))
    tt=[pc.mp.mpf(float(q)) for q in t]
    g=c.eval_skeleton_gamma0_mp(tt)
    xy={'12':list(zip(g['u12'],g['v12'])),'24':list(zip(g['u24'],g['v24'])),
        '1a':g['pi1_1a'],'1b':g['pi1_1b'],'48':g['pi2_48'],'8':list(zip(g['u8'],g['v8']))}
    jets={k:c.eval_base_jet_k3_qd_mp(int(k=='48'),*zip(*xy[k])) for k in ('1a','1b','48')}
    weld_splines(c,(np.zeros(len(t)),tt,g,xy,jets))
    data={k:np.array(v,float) for k,v in xy.items()}
    data.update(t=t,top1=data['1b'][::-1],X12=np.array(g['X12'],float),X24=np.array(g['X24'],float),
        X48=np.array(g['Gam48'],float),frame1=np.array([pc.E1_U,pc.E1_V,pc.N1_0]),
        frame2=np.array([pc.E2_U,pc.E2_V,pc.N2_0]),rot=pc.C3_MAT)
    log('weld')
    for k in ('12','24','1a','1b','48'):
        # avoid evaluating polar jets exactly at vertices
        z=t.clip(1.e-8,1-1.e-8)
        data['edge'+k]=c.eval_conf_jet_k3_f64(int(k[0]!='1'),*spline(t,data[k],k=5)(z).T)[:,1:3]
    x,w=quad(grid,5)
    a,b=[q.ravel() for q in np.meshgrid(x,x,indexing='ij')]
    data['ab']=np.c_[a,b]
    for f in range(2):
        y=maps(data,f,a,b)
        data['jet'+str(f)]=c.eval_conf_jet_k3_f64(f,*y.T)
        log('bulk',f)
    raw=packed(data)
    return raw

def times(a,M):
    return M.multiply(np.asarray(a)[:,None]).tocsr()
def grad(M,i):return M[(1-i,i)]
def hess(M,i,j):return M[(2-i-j,i+j)]
def third(M,i,j,k):return M[(3-i-j-k,i+j+k)]
ij=range(2)

def enrichment(data,f,a,b,order):
    # Harmonic leading corner functions in tangent coordinates. Normalized
    # Taylor coefficients in da,db avoid differencing singular powers.
    from math import factorial
    alpha=np.arccos(-1/3)
    t=np.pi/alpha
    pairs=[(n-j,j) for n in range(order+1) for j in range(n+1)]
    def product(F,G):
        return {(i,j):sum(F.get((k,l),0)*G.get((i-k,j-l),0)
                for k in range(i+1) for l in range(j+1)) for i,j in pairs}
    def power(F,p):
        z=F[0,0]
        c=z**p
        D={(i,j):v for (i,j),v in F.items() if i+j}
        A={(0,0):1}
        R={(0,0):c}
        for k in range(1,order+1):
            A=product(A,D)
            c=c*((p-k+1)/k)/z
            for u in pairs:R[u]=R.get(u,0)+A[u]*c
        return R
    def speed(e,end):
        return la.norm(spline(data['t'],data['X'+e],k=5)(float(end),1))
    out={u:[] for u in pairs}
    for side in ([0,1] if f else [0,1,2]):
        ea=speed('48',side if f else 1-side) if side<2 else 0.
        eb=([speed('24',1),data['8'][-1,1]] if f else
              [speed('48',1),speed('12',1)])[side] if side<2 else 0.
        if side==2:
            # phase chosen for the even seam. u_b/u_a=k(1-a) there.
            k=spline(data['t'],data['1a'],k=5)(0.,1)[0]/(data['12'][0,0]-data['1a'][0,0])
            ea=speed('48',0)*np.cos(alpha/2)/k
            c=ea*k*(1+1j*np.tan(alpha/2))
            Z={(0,0):ea*a+c*b-ea*k*a*b,(1,0):ea-ea*k*b,(0,1):c-ea*k*a,(1,1):-ea*k}
        else:
            c=eb*np.exp(1j*alpha)
            Z={(0,0):ea*(a if not side else 1-a)+c*(1-b),(1,0):ea*(1-2*side),(0,1):-c}
        r2=product(Z,{u:np.conj(v) for u,v in Z.items()})
        radius=.12 if f and side==1 else .18
        mask=(r2[0,0].real<radius**2)&(abs(Z[0,0])>1e-14)
        B={u:-v.real/radius**2 for u,v in r2.items()}
        B[0,0]+=1
        Z[0,0]=np.where(mask,Z[0,0],1.+0j)
        B[0,0]=np.where(mask,B[0,0],1.)
        F=product(power(Z,t),power(B,6))
        for i,j in pairs:
            val=F[i,j].real if side==2 else F[i,j].imag
            out[i,j].append(mask*factorial(i)*factorial(j)*val)
    return {u:np.column_stack(v) for u,v in out.items()}

def derivs(data,f,bs,a,b,bulk=False):
    at,bs=bs
    # Invert the chain rule in orders one, two and three
    order=3 if bulk else 1
    Y={}; R={}
    for k in range(order+1):
        for j in range(k+1):
            i=k-j
            Y[i,j]=maps(data,f,a,b,i,j)
            if bulk:
                z=np.unique(a)
                R[i,j]=sp.kron(sp.csr_matrix(at(z,i)),sp.csr_matrix(bs(z,j)),format='csr')
            else:
                R[i,j]=sp.csr_matrix((at(a,i)[:,:,None]*bs(b,j)[:,None,:]).reshape(len(a),-1))
    for u,V in enrichment(data,f,a,b,order).items():
        R[u]=sp.hstack((R[u],sp.csr_matrix(V)),format='csr')
    jac=np.stack([grad(Y,i) for i in ij],axis=1)
    H=np.linalg.inv(jac)
    M={(0,0):R[0,0]}
    for i in ij:M[1-i,i]=sum(times(H[:,i,u],grad(R,u)) for u in ij)
    if bulk:
        for i in ij:
            for j in range(i,2):
                R[2-i-j,i+j]-=sum(times(hess(Y,i,j)[:,u],grad(M,u)) for u in ij)
        for i in ij:
            for j in range(i,2):
                M[2-i-j,i+j]=sum(times(H[:,i,u]*H[:,j,v],hess(R,u,v)) for u in ij for v in ij)
        for l in range(4):
            i,j,k=sorted([1]*l+[0]*(3-l))
            F=R[3-l,l]-sum(times(third(Y,i,j,k)[:,u],grad(M,u)) for u in ij)
            for u in ij:
                for v in ij:
                    F-=times(sum(hess(Y,r,s)[:,u]*grad(Y,t)[:,v] for r,s,t in
                                 [(i,j,k),(j,k,i),(k,i,j)]),hess(M,u,v))
            R[3-l,l]=F
        for l in range(4):
            i,j,k=sorted([1]*l+[0]*(3-l))
            M[3-l,l]=sum(times(H[:,i,u]*H[:,j,v]*H[:,k,w],third(R,u,v,w)) for u in ij for v in ij for w in ij)
    return M,Y[0,0],np.linalg.det(jac)
def coeff(pv,H):
    W=np.sqrt(1+(pv*pv).sum(1))
    A=np.eye(2)/W[:,None,None]-pv[:,:,None]*pv[:,None,:]/W[:,None,None]**3
    Hp=(H@pv[...,None])[...,0]
    b=-(2*Hp+H.trace(axis1=1,axis2=2)[:,None]*pv)/W[:,None]**3+3*pv*(pv*Hp).sum(1)[:,None]/W[:,None]**5
    first=np.concatenate([pv[:,None,:]*b[:,:,None]+2*A@H,-b[:,:,None]],axis=2)
    second=A[:,:,:,None]*np.c_[pv,-np.ones(len(pv))][:,None,None,:]
    return first,second
def bulk_ops(jet,M,d,w):
    H=jet[:,[3,4,4,5]].reshape(-1,2,2)
    J=jet[:,[6,7,7,8,7,8,8,9]].reshape(-1,2,2,2)
    pv=jet[:,1:3]
    A,B=coeff(pv,H)
    rows=[[] for _ in range(3)]
    for k in (-1,0,1):
        if k>=0:
            U,V=[z.imag/1e-20 for z in coeff(pv+1e-20j*H[:,k],H+1e-20j*J[:,k])]
        for c in range(3):
            F=0
            for i in ij:
                F+=times(A[:,i,c],grad(M,i) if k<0 else hess(M,i,k))
                if k>=0:F+=times(U[:,i,c],grad(M,i))
                for j in ij:
                    F+=times(B[:,i,j,c],hess(M,i,j) if k<0 else third(M,i,j,k))
                    if k>=0:F+=times(V[:,i,j,c],hess(M,i,j))
            rows[c].append(times(np.sqrt(w*(1/d if k<0 else d)),F))
    return [sp.vstack(r,format='csr') for r in rows]
def material(M,y,cy,C,w,d,tip):
    import math
    rows=[]
    active=(d<.14).astype(float)
    for (i,j),A in M.items():
        k=i+j
        if k<2:
            r=times(active,C[i,j][tip])
            if k==0:
                for h in ij:r+=times(active*(y-cy[tip])[:,h],grad(C,h)[tip])
            A=A-r
        rows.append(times(np.sqrt(w*d**(2*k-5)*math.comb(k,i)),A))
    rows.extend(times(np.sqrt([1.,2.,2.]),A) for A in C.values())
    return sp.vstack(rows,format='csr')
def layout(knots):
    t=np.r_[[0]*p,knots,[1]*p]
    n=len(t)-p-1
    bs=BSpline(t,np.eye(n),p)
    g=np.array([t[i+1:i+1+p].mean() for i in range(n)])
    return n,bs,g
def skeleton(data,n,bs,g):
    # columns 0:3 vertex motion, 3:10 ray slopes, 10 pressure, rest clamped
    small=bs.t[(bs.t==0)|(bs.t>=.1399)]
    ns=len(small)-p-1
    into=BSpline(small,np.eye(ns),p)
    for k in bs.t[(bs.t>0)&(bs.t<.1399)]:into=into.insert_knot(k)
    m=11+ns-3+3*(n-4)
    I=np.eye(m)
    zero=np.zeros(m)
    A=np.array([zero,I[0],I[1]])
    U=np.tile(I[2]/np.sqrt(3),(3,1))
    E={}; frames={}; pos=11
    for e in ('12','24','48'):
        x=data['X'+e]
        if e=='12':fr=np.array([[0,0,1.]])
        elif e=='24':fr=np.array([np.cross([1,0,0],x[-1]-x[0])])
        else:fr=la.null_space((x[-1]-x[0])[None,:]).T
        frames[e]=fr=fr/np.linalg.norm(fr,axis=1)[:,None]
        if e=='12':
            V=g[:,None,None]*A[None,:,:]
            V[:,2]=I[1]
        elif e=='24':V=g[:,None,None]*A
        else:V=A[None,:,:]+g[:,None,None]*(U-A)[None,:,:]
        for j,u in enumerate(fr):
            D=np.zeros((n,m))
            if e=='12':
                Ds=np.zeros((ns,m))
                Ds[1:ns-2]=I[pos:pos+ns-3]
                Ds[0]=Ds[1]
                pos+=ns-3
                Ds[-2]=I[3]*(1-g[-2])
                D=into.c@Ds
            else:
                D[1]=I[4 if e=='24' else 6+j]*g[1]
                D[-2]=I[5 if e=='24' else 8+j]*(1-g[-2])
                D[2:-2]=I[pos:pos+n-4]
                pos+=n-4
            V+=u[None,:,None]*D[:,None,:]
        E[e]=V
    assert pos==m
    E['8']=g[:,None,None]*U
    E['1a']=data['rot']@E['48']
    E['1b']=E['48'][::-1]
    return E,frames,m

def embedding(f,frame,E,layout0,layout1,data,c):
    # Exact parity on b=0. Refine the a basis there to express products of traces
    # and shear with no loss from interpolation at a discrete set of seam nodes.
    n,bs,g=layout0
    h,at,x=layout1
    m=E['8'].shape[-1]
    odd=c==1 or (c==2 and f)
    keys=('1a','12','1b') if not f else ('24','8','48')
    left,right,top=[frame[c]@E[k] for k in keys]
    first=2+int(odd)
    q=BSpline(bs.t[1:-1],np.eye(n-1),p-1) if odd else bs
    free0=len(q.c)-3
    free=free0+(n-2)*(n-1-first)
    N=m+free
    T=np.zeros((h,n,N))
    B=np.zeros((n,n-first,N))
    B[0,:,:m]=left[first:]
    B[-1,:,:m]=right[first:]
    B[:,-1,:m]=top
    B[1:-1,:-1,m+free0:]=np.eye(free-free0).reshape(n-2,n-1-first,-1)
    change=la.inv(at(x))
    T[:,first:]= np.einsum('ij,jkl->ikl',change@bs(x),B)
    L=spline(data['t'],data[keys[0]],k=5)
    R=spline(data['t'],data[keys[1]],k=5)
    ua=R(0.)[0]-L(0.)[0]
    u=L(0.,1)[0]*(1-x)/ua
    v=L(0.,1)[1]*(1-x)+R(0.,1)[1]*x
    vv=L(0.,2)[1]*(1-x)
    w=np.zeros((len(q.c),N))
    w[2:-1,m:m+free0]=np.eye(free0)
    if odd:
        w[0,:m]=(bs(0.,1)@left)/v[0]
        w[-1,:m]=(bs(0.,1)@right)/v[-1]
        d=(bs(0.,2)@left-vv[0]*w[0,:m])/(2*u[0]*v[0])
        vals=[np.zeros((h,len(q.c))),v[:,None]*q(x), (2*u*v)[:,None]*q(x,1)+vv[:,None]*q(x)]
    else:
        w[0,:m]=left[0];w[-1,:m]=right[0]
        d=(bs(0.,1)@left)/u[0]
        vals=[q(x),u[:,None]*q(x,1)]
    w[1,:m]=(d-q(0.,1)[0]*w[0,:m])/q(0.,1)[1]
    D=np.array([bs(0.,k)[:first] for k in range(first)])
    for j,row in enumerate(la.inv(D)):
        for k,r in enumerate(row):
            if r:T[:,j]+=r*((change@vals[k])@w)
    err=max(np.max(abs(T[0,:,:m]-left)),np.max(abs(T[-1,:,:m]-right)))
    assert err<1.e-8,err
    Z=T.reshape(h*n,N)
    Z[abs(Z)<1e-13]=0
    return Z[:,:m].copy(),sp.csc_matrix(Z[:,m:])

def least(A,B):
    # Diagonal equilibration and refinement in the original rectangular rows.
    scale=1/np.sqrt(A.power(2).sum(axis=0).A1)
    Z=A@sp.diags(scale)
    factor=la.cho_factor((Z.T@Z).toarray())
    X=la.cho_solve(factor,Z.T@B)
    for _ in range(9 if np.max(scale)/np.min(scale)>1e5 else 4):
        X+=la.cho_solve(factor,Z.T@(B-Z@X))
    return scale[:,None]*X
def integrate(data,f,layout0,layout1,E,m):
    frame=data['frame'+str(f+1)]
    a,b=data['ab'].T
    _,w=quad(grid,5)
    bs=layout1[1],layout0[1]
    M,y,jac=derivs(data,f,bs,a,b,True)
    C,cy,_=derivs(data,f,bs,np.array([0.,0.,1.]),np.array([0.,1.,1.]))
    # F2: the top right is 16i, top left 24k, lower left 6d
    assert jac.min()*jac.max()>0
    w=2*np.abs(jac)*np.outer(w,w).ravel()
    dist=np.linalg.norm(y[:,None,:]-cy[None,:,:],axis=-1)
    tip=np.argmin(dist,axis=1)
    d=np.minimum(.14,dist.min(1))
    H=material(M,y,cy,C,w,d,tip)
    jet=data['jet'+str(f)]
    D=bulk_ops(jet,M,d,w)
    L=[]
    G=np.zeros((m,m))
    for c in range(3):
        T,Z=embedding(f,frame,E,layout0,layout1,data,c)
        count=3-f
        T=np.vstack([T,np.zeros((count,m))])
        Z=sp.block_diag((Z,sp.eye(count)),format='csc')
        if not f and c==1:Z=Z[:,:-1]  # the A half-sector power is even
        L.append(T-Z@least(H@Z,H@T))
    F=sum(A@V for A,V in zip(D,L))
    if f==0:F[:len(w),10]-=np.sqrt(w/d)
    B=least(D[2]@Z,F)
    delta=Z@B
    bgram=(H@delta).T@(H@delta)
    for v in L:
        r=H@v
        G+=r.T@r
    L[2]-=delta
    residual=F-D[2]@delta
    Ghom=np.zeros_like(G)
    for v in L:
        r=H@v
        Ghom+=r.T@r
    vol=12*w@(M[0,0]@L[2]-sum(jet[:,1+i,None]*(M[0,0]@L[i]) for i in ij))
    log('face',f,'weighted interior LS, max column',np.linalg.norm(residual,axis=0).max())
    return dict(Z=Z,D=D[2]@Z,H=H@Z,cross=(H@Z).T@(H@L[2]),
        volumeZ=12*w@(M[0,0]@Z),L=L,G=G,hom=Ghom,b=bgram,vol=vol,I=residual.T@residual,
        abs_jacobian_min=float(np.min(abs(jac))))

P=np.array([[1.,-1.,0.],[1.,1.,-2.]])/np.sqrt([[2],[6]])
names=['12','24','48']
N=2048
step=48/N
x=np.arange(-N//2,N//2)*step
freq=2*np.pi*fftfreq(N,step)
def fourier(y,s):
    return ifft(fft(y,axis=0)*(1+freq**2)[:,None]**(.5*s),axis=0).real
def arc(data,e):
    X=spline(data['t'],data['X'+e],k=5)
    t=np.linspace(0.,1.,8001)
    v=spline(t,np.linalg.norm(X(t,1),axis=1),k=5).antiderivative()
    total=v(1.)
    return total*(2 if e=='12' else 1),spline(v(t)/total,t,k=5)
def outward(data,e,f,t,bs,L):
    # exact material rotation: -delta N . eta = N . d_eta V
    z=np.zeros_like(t)
    a,b,sign={'1b':(1-t,1+z,1),'1a':(z,t,-1),'48':(t,1+z,-1),
              '12':(1+z,t,-1),'24':(z,t,1)}[e]
    M,_,_=derivs(data,f,bs,a,b)
    tangent=spline(data['t'],data[e],k=5)(t,1)
    tau=tangent/np.linalg.norm(tangent,axis=1)[:,None]
    n=sign*np.c_[-tau[:,1],tau[:,0]]
    # choose the sign directly by testing against an interior point
    center=maps(data,f,np.array([.5]),np.array([.5]))
    y=spline(data['t'],data[e],k=5)(t)
    n*=np.sign(((y-center)*n).sum(1))[:,None]
    pv=spline(data['t'],data['edge'+e],k=5)(t)
    W=np.sqrt(1+(pv*pv).sum(1))
    nt=np.c_[-pv,np.ones(len(t))]/W[:,None]
    pt,pn=(pv*tau).sum(1),(pv*n).sum(1)
    u=(n-(pn*pt/(1+pt*pt))[:,None]*tau)/np.sqrt(1+pn*pn/(1+pt*pt))[:,None]
    deriv=sum(times(u[:,i],grad(M,i)) for i in ij)
    if L is None:return times(nt[:,2],deriv)
    row=sum(nt[:,i,None]*(deriv@V) for i,V in enumerate(L))
    normal=nt@data['frame'+str(f+1)]
    return row,normal@data['rot'] if e=='1a' else normal
def edge_data(data,faces,bs,frames,lay):
    blocks=[]; lens=[]; end=[]; recover=[]; traces=[]; errors={}
    for e in names:
        length,inv=arc(data,e)
        lens.extend([length]*len(frames[e]))
        z=expit(x)
        r=length*z*(1-z)
        t=inv(np.r_[0,np.abs(2*z-1) if e=='12' else z,1])
        t=np.clip(t,0,1)
        t[0]=0;t[-1]=1
        if e=='48':
            raw=[outward(data,k,i,t,bs,faces[i]['L']) for k,i in [('1b',0),('48',1),('1a',0)]]
            rows=np.stack([raw[0][0],raw[1][0],-raw[2][0]],1)
            normals=np.stack([raw[0][1],raw[1][1],-raw[2][1]],1)
            errors['normal_sum']=float(np.max(np.linalg.norm(normals.sum(1),axis=1)))
            A=P@rows
            R=P@normals@frames[e].T
        else:
            f=int(e=='24')
            row,n=outward(data,e,f,t,bs,faces[f]['L'])
            A=row[:,None,:]
            R=(n@frames[e].T)[:,None,:]
        recover.append(np.linalg.inv(R[1:-1]))
        traces.append((t[1:-1],r))
        if e=='12':
            end.extend(A[-1])
            Y=A[1:-1]-A[-1]
        else:
            end.extend(A[0]);end.extend(A[-1])
            Y=A[1:-1]-(1-z[:,None,None])*A[0]-z[:,None,None]*A[-1]
        for j in range(Y.shape[1]):
            blocks.append(fourier(Y[:,j]*window/np.sqrt(r[:,None]),1.5)*np.sqrt(step))
    end=np.array(end)
    outs=[]
    # e12 at A, e24 at D and A, two e48 at A, two at U
    for idx,rank in [([1],1),([0,2,3,4],3),([5,6],1)]:
        u,s,_=la.svd(end[idx,3:10],full_matrices=False)
        errors[str(idx)]=s.tolist()
        outs.append(u[:,:rank].T@end[idx])
    T=np.vstack(blocks+outs+[faces[0]['vol']])
    return T,np.array(lens),recover,traces,errors
def center_section(data,knots):
    lay=layout(knots)
    ext=layout(np.r_[0,np.repeat(knots[1:-1],3),1])
    E,fr,m=skeleton(data,*lay)
    faces=[integrate(data,f,lay,ext,E,m) for f in ij]
    T,lens,rec,tr,err=edge_data(data,faces,(ext[1],lay[1]),fr,lay)
    G,H,B,I=[faces[0][k]+faces[1][k] for k in ('G','hom','b','I')]
    G[10,10]+=1
    H[10,10]+=1
    R=la.cholesky(H)
    ir=la.inv(R)
    U,S,Vt=la.svd(T@ir,full_matrices=False)
    log('singular',S[:3],S[-10:],'end',err,'lengths',lens)
    log('pricing',la.eigvalsh(B,G)[-1]**.5,la.eigvalsh(I,H)[-1]**.5,'gram',np.linalg.norm(H-G-B)/np.linalg.norm(H))
    return locals()

def stepdown(r,a,b):return betainc(5,5,np.clip((b-r)/(b-a),0,1))
window=stepdown(abs(x),17,23)[:,None]
def capmatrix(site):
    b,d,a=P.T
    if site=='D':return -np.eye(1)
    if site=='U':return -np.outer(b,a)-np.outer(a,b)
    return np.block([[np.zeros((2,2)),P[:,:2].T],[P[:,:2],np.outer(a,a)]])
def cone(site,input_,lengths):
    # radial variable s/(1-s/L), via translation from each logit grid
    C=capmatrix(site)
    al=np.arccos(-1/3)
    z=1.5+1j*freq
    phase=np.exp(-1j*freq[:,None]*np.log(lengths))
    F=fft(input_,axis=0)*phase[:,:,None]
    w,V=la.eigh(C)
    inverse=np.sin(al*z[:,None])/(z[:,None]*(np.cos(al*z[:,None])-w))
    Y=V@(inverse[:,:,None]*(V.T@F))
    return ifft(Y*phase.conj()[:,:,None],axis=0).real
def strip(Y,L,R,m):
    r=L*expit(-abs(x))
    A=Y*(1-stepdown(r,.5*R,R))[:,None]
    return fourier_shift(A,m)*(1-stepdown(r,.25*R,.5*R))[:,None]
def fourier_shift(Y,m):
    return ifft(fft(Y,axis=0)/np.sqrt(m*m+freq[:,None]**2),axis=0).real
def regularizer(s,R,mass=1.):
    lens=s['lens']
    U=s['U']
    Y=np.stack([fourier(y,-1.5)/np.sqrt(step) for y in np.split(U[:-6],4)],axis=1)
    W=np.stack([strip(Y[:,j],L,R,mass) for j,L in enumerate(lens)],axis=1)
    rev=(-np.arange(N))%N
    for site,ids,back in [('D',[1],False),('U',[2,3],True),('A',[0,1,2,3],None)]:
        ll=lens[ids]
        r=expit(x[:,None])*ll
        win=stepdown(r,.5*R,R)
        indices=[rev if (back if back is not None else j<2) else np.arange(N) for j in ids]
        F=np.stack([Y[ind,j] for ind,j in zip(indices,ids)],axis=1)
        V=cone(site,F*win[:,:,None],ll)*stepdown(r,R,2*R)[:,:,None]
        for k,j in enumerate(ids):
            W[indices[k],j]+=V[:,k]
            if j==0:W[:,j]+=V[:,k]
    # project displacement back into the zero-jet section in whole-logit H^2.5
    Q=np.zeros((s['m'],s['m']))
    bs=s['lay'][1]
    first=0
    proj=[]
    for e,fr,(t,r),rec in zip(names,s['fr'].values(),s['tr'],s['rec']):
        D=rec@W[:,first:first+len(fr)]
        first+=len(fr)
        V=bs(t)@s['E'][e].reshape(len(bs.c),-1)
        for j,u in enumerate(fr):
            A=fourier((u@V.reshape(N,3,-1))[:,11:]*window/r[:,None]**1.5,2.5)
            ids=np.flatnonzero(la.norm((u@s['E'][e])[:,11:],axis=0)>1.e-10)
            B=fourier(D[:,j]*window,2.5)
            # disjoint support in coefficient indices across transverse coordinates
            scale=np.linalg.norm(A[:,ids],axis=0)
            X=la.lstsq(A[:,ids]/scale,B)[0]/scale[:,None]
            Q[11+ids]=X
            proj.append(len(ids))
    assert sum(proj)==s['m']-11,proj
    return s['R']@Q
def special(lens,R,normalized=True):
    L=lens
    r=L[:,None]*expit(x)
    rho=r*expit(-x)
    t=np.pi/np.arccos(-1/3)
    A=np.zeros((4,N,5))
    A[0,:,0]=1
    A[1,:,1]=1
    A[2:4,:,:3]=P[:,None,:]*[1,1,-1]
    A[2:4,:,3]=(P[:,0]-P[:,2])[:,None]
    A[2:4,:,4]=P[:,1,None]
    d=L[:,None]*expit(-x)
    for j in range(5):
        for k in range(4):
            dist=r[k] if (j<3 and k>1) else d[k]
            amp=dist**(t-1)*stepdown(np.log(dist/R),0.,np.log(128.))
            if k==0:amp+=r[k]**(t-1)*stepdown(np.log(r[k]/R),0.,np.log(128.))
            A[k,:,j]*=amp/np.sqrt(rho[k])
    A=fourier(A.transpose(1,0,2).reshape(N,-1)*window,1.5).reshape(N,4,5).transpose(1,0,2).reshape(-1,5)
    S=np.zeros((4*N+6,15))
    S[:-6,:5]=A
    S[-6:,5:11]=np.eye(6)
    for j in range(4):
        bump=np.exp(1-1/np.maximum(1e-8,1-(x/1.5)**2))
        S[N*j:N*(j+1),11+j]=bump*np.cos((j+1)*np.pi*x/3)
    return S/np.linalg.norm(S,axis=0) if normalized else S*np.sqrt(step)
def op(A):return la.svdvals(A)[0]
def analyse(s,R,mass):
    U,S,Vt=s['U'],s['S'],s['Vt']
    Q=regularizer(s,R,mass)
    K=np.eye(len(S))-S[:,None]*(Vt@Q)
    O,dk,V=la.svd(K)
    r=int(np.sum(dk>.25))
    A=Q+Vt.T@((O[:,:r]/S[:,None]*dk[:r])@V[:r])
    q=dk[r] if r<len(S) else 0.
    log('R,mass',R,mass,'K:',dk[:3],dk[10],dk[-1],r,'Q,A,q',op(Q),op(A),q)
    return dict(R=R,mass=mass,singular_values_K=dk.tolist(),rank_025=r,rank_015=int(np.sum(dk>.15)),
                Q_norm=op(Q),a_star=op(A),q=q,MT_Neumann=op(A)/(1-q)),K

def bare_price(s):
    # Use cubic Hermite slope jets rather than end controls for the bare norm.
    n,bs,g=s['lay']
    m=s['m']
    J=np.eye(m)
    pieces=[]
    for e,(t,r) in zip(names,s['tr']):
        for j,u in enumerate(s['fr'][e]):
            D=u@s['E'][e]
            ids=np.flatnonzero(la.norm(D[:,11:],axis=0)>1.e-10)+11
            if e=='12':
                h=[(3,(1-g*g)/2)]
            else:
                i,k=(4,5) if e=='24' else (6+j,8+j)
                h=[(i,g*(1-g)**2),(k,g*g*(1-g))]
            for col,v in h:
                J[ids,col]=la.lstsq(bs(g)@D[:,ids],v-bs(g)@D[:,col])[0]
            pieces.append(fourier((bs(t)@D[:,11:])*window/r[:,None]**1.5,2.5)*np.sqrt(step))
    X=np.vstack(pieces)
    R=la.block_diag(np.eye(11),la.inv(la.cholesky(X.T@X)))
    V=J@R
    return {label:float(np.sqrt(la.eigvalsh(V.T@s[key]@V)[-1]))
            for label,key in [('K_lift','G'),('b','B'),('K_homogeneous','H')]}
def compact(s,K,cut):
    # K is represented on ran(T). Read its leading powers directly from the
    # harmonic singular coefficients of the field producing this output.
    data=s['data']
    t=np.pi/np.arccos(-1/3)
    L0,L1=(face['L'][2] for face in s['faces'])
    amp=np.stack([L0[-2],L1[-2],L0[-1],L0[-3],L1[-1]])
    for i,(e,side) in enumerate([('1b',0),('48',0),('1a',0),('1b',-1),('48',-1)]):
        amp[i]*=-t/np.sqrt(1+la.norm(data['edge'+e][side])**2)
    Z=s['U'][:-6]@K
    C=amp@s['ir']@s['Vt'].T@(K/s['S'][:,None])
    power=special(s['lens'],cut,False)[:-6,:5]
    sub=Z-power@C
    proj=Z-power@la.lstsq(power,Z)[0]
    dist=(s['lens'][:,None]*expit(-abs(x))).ravel()
    def norms(X):
        M=op(ifft(1j*freq[None,:,None]*fft(X.reshape(4,N,-1),axis=1),axis=1).real.reshape(X.shape))
        tail={str(r):op(X[dist<r]) for r in [.08,.03,.01,.003,.001,.0001,1e-5,1e-6,1e-7]}
        return dict(M1=M,tail_B_R=tail)
    return dict(power_cutoff=cut,before=norms(Z),after_leading_subtraction=norms(sub),
                after_orthogonal_projection=norms(proj),power_coefficient_norm=op(C))
def practical(s,best,cut):
    # Cost of requiring all eleven tests as captured output columns.
    Q=regularizer(s,best['R'],best['mass'])
    T=s['S'][:,None]*s['Vt']
    K=np.eye(len(T))-T@Q
    U=s['U']
    Y=U@K
    W=la.orth(special(s['lens'],cut)[:,:11])
    residual=Y-W@(W.T@Y)
    A,sv,_=la.svd(residual,full_matrices=False)
    extra=int(np.sum(sv>.25))
    W=np.hstack([W,A[:,:extra]])
    Tinv=s['Vt'].T/s['S'][None,:]
    H=Q+Tinv@((U.T@W)@(W.T@Y))
    q=op(np.eye(len(T))-T@H)
    R=1.e-6
    M=best['after_leading_subtraction']['M1']
    rank=11
    for j,L in enumerate(s['lens']):
        a=R
        while a<L/2:
            b=min(2*a,L/2)
            delta=np.log((L-a)*b/((L-b)*a))
            rank+=(1 if j==0 else 2)*int(np.ceil(M*delta/(np.pi*.20)))
            a=b
    return dict(rank_special_plus_svd=11+extra,orthogonal_tail=sv[extra],projected_defect=q,
        a_star=op(H),dyadic_rank_at_R_1e_6_eps_020=rank,
        interior_error_after_correction=np.sqrt(la.eigvalsh(H.T@s['ir'].T@s['I']@s['ir']@H)[-1]))
def preimages(s,cut):
    test=special(s['lens'],cut)
    tm=time.perf_counter()
    solve=s['ir']@s['Vt'].T/s['S'][None,:]
    colloc=s['T']@s['ir']
    J=s['ir'].T@s['I']@s['ir']
    regular=la.solve(colloc.T@colloc+J,colloc.T,assume_a='pos')
    setup=time.perf_counter()-tm
    def audit(W,u):
        return dict(rho_I=np.sqrt(max(0.,W@s['I']@W)),rho_A=la.norm(s['T']@W-u),
                    material=la.norm(s['R']@W),pressure=W[10])
    names=['24k_b','24k_2','24k_a','16i_loop','16i_axis','6d','24k_1','24k_2_endpoint',
           '24k_3','16i','volume','panel12','panel24','panel48_1','panel48_2']
    results=[]
    for name,u in zip(names,test.T):
        tic=time.perf_counter()
        W=solve@(s['U'].T@u)
        v=audit(W,u)
        v['seconds']=time.perf_counter()-tic
        tic=time.perf_counter()
        a=audit(s['ir']@(regular@u),u)
        a['seconds']=time.perf_counter()-tic
        results.append(dict(name=name,Schur=v,combined_LS=a))
    return dict(setup_seconds=setup,columns=results)
def measure(s,cut=.001):
    S=s['S']
    def upper(M):return 26+np.hypot(1,42.2)*M
    def eig(A,B):return np.sqrt(la.eigvalsh(A,B)[-1])
    trials=[]
    for m in (1.,2.,4.):
        for radius in (.02,.03,.05,.08):
            rec,K=analyse(s,radius,m)
            rec.update(compact(s,K,cut))
            rec.update(ML_scenario=upper(rec['MT_Neumann']))
            trials.append(rec)
    best=min(trials,key=lambda d:(d['rank_025'],d['after_leading_subtraction']['M1']))
    return dict(status='[MEASURED] finite section, continuum inverse OPEN',
            bare_input=bare_price(s),dimension=len(S),arc_lengths=s['lens'].tolist(),end_checks=s['err'],
            T_smallest_10=S[-10:][::-1].tolist(),T_inverse=1/S[-1],
            ML_direct_scenario=upper(1/S[-1]),homogeneous_b=0,homogeneous_lift=1,
            b_minimal_input=eig(s['B'],s['G']),K_lift_minimal_input=1.,
            K_lift_hom_from_minimal=eig(s['H'],s['G']),
            material_orthogonality_error=la.norm(s['H']-s['G']-s['B'])/la.norm(s['H']),
            interior_error_norm=eig(s['I'],s['H']),
            interior_error_after_T_inverse=eig(s['I'],s['T'].T@s['T']),
            J_orthonormality_error=op(s['U'].T@s['U']-np.eye(len(S))),
            practical=practical(s,best,cut),selection=[best['R'],best['mass']],sweep=trials,
            preimages=preimages(s,cut))

def whiten(D):
    scale=1/np.sqrt(D.power(2).sum(axis=0).A1)
    A=D@sp.diags(scale)
    R=scale[:,None]*la.inv(la.cholesky((A.T@A).toarray()))
    Y=D@R
    F=Y.T@Y
    return R@la.inv(la.cholesky(F)),op(F-np.eye(len(F)))
def coupled(s):
    # Interior rows tested on ran(D), boundary rows tested on ran(T).
    C=[]; H=[]; Hcross=[]; err=[]
    bs=s['ext'][1],s['lay'][1]
    for f,face in enumerate(s['faces']):
        R,e=whiten(face['D'])
        err.append(e)
        n=len(R)
        X=face['H']@R
        H.append(X.T@X)
        del X
        Hcross.append(R.T@face['cross']@s['ir'])
        Z=face['Z']@R
        flux=np.zeros((4*N+6,n))
        if not f:flux[-1]=face['volumeZ']@R
        for j,k,weight in ([(0,'12',[1]),(2,'1b',P[:,0]),(2,'1a',-P[:,2])]
                           if not f else [(1,'24',[1]),(2,'48',P[:,1])]):
            t,r=s['tr'][j]
            V=outward(s['data'],k,f,t,bs,None)@Z
            A=fourier(V*window/np.sqrt(r[:,None]),1.5)*np.sqrt(step)
            for jj,v in enumerate(weight):flux[(j+jj)*N:(j+jj+1)*N]+=v*A
        C.append(flux)
    H=la.block_diag(*H)
    cross=np.vstack(Hcross)
    C=np.hstack(C)
    Tinv=s['Vt'].T/s['S'][None,:]
    proj=s['U'].T@C
    B=-Tinv@proj
    J=H+B.T@B+cross@B+B.T@cross.T
    off=(B+cross.T).T@Tinv
    J=np.block([[J,off],[off.T,Tinv.T@Tinv]])
    tic=time.perf_counter()
    A=np.hstack([s['T']@s['ir'],C])
    G=A.T@A+la.block_diag(s['ir'].T@s['I']@s['ir'],np.eye(len(H)))
    chol=la.cho_factor(G)
    tests=special(s['lens'],.001)
    setup=time.perf_counter()-tic
    joint=[]
    for u in tests.T:
        tic=time.perf_counter()
        v=la.cho_solve(chol,A.T@u)
        W=v[:s['m']]
        Z=v[s['m']:]
        V=s['ir']@W
        joint.append(dict(rho_I=np.sqrt(Z@Z+V@s['I']@V),rho_A=la.norm(A@v-u),
            material=np.sqrt(W@W+Z@H@Z+2*Z@cross@W),pressure=V[10],seconds=time.perf_counter()-tic))
    return dict(joint_preimages=joint,joint_setup_seconds=setup,
        interior_dimension=len(H),D_inverse=np.sqrt(la.eigvalsh(H)[-1]),
        CD_inverse=op(C),projected_CD_inverse=op(proj),ML_projected=np.sqrt(la.eigvalsh(J)[-1]),
        whitening_defect_before_second_pass=err)

def spectral_check(s):
    # Same computed fields, twice the logit sampling density.
    global N,step,x,freq,window
    original=N,step,x,freq,window
    N*=2
    step/=2
    x=np.arange(-N//2,N//2)*step
    freq=2*np.pi*fftfreq(N,step)
    window=stepdown(abs(x),17,23)[:,None]
    try:
        d=s.copy()
        T,lens,rec,tr,err=edge_data(s['data'],s['faces'],(s['ext'][1],s['lay'][1]),s['fr'],s['lay'])
        U,S,Vt=la.svd(T@s['ir'],full_matrices=False)
        d.update(T=T,U=U,S=S,Vt=Vt,rec=rec,tr=tr)
        res,K=analyse(d,.08,1.)
        res.update(compact(d,K,.001))
        res.update(T_inverse=1/S[-1],N=N)
        return res
    finally:
        N,step,x,freq,window=original

def main():
    cert=Path(__file__).resolve().parents[1]/'structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json'
    sha=hashlib.sha256(cert.read_bytes()).hexdigest()
    if '--refresh' in sys.argv or not out.exists():raw=refresh()
    else:
        previous=json.loads(out.read_text())
        assert previous['certificate_sha256']==sha,'Changed source. Run with --refresh.'
        raw=previous['geometry']
    data=unpack(raw)
    assert np.allclose(quad(grid,5)[0],np.unique(data['ab'][:,0]),atol=1e-15,rtol=0)
    result=dict(status='[MEASURED] quadrature and finite sections only. No continuum inverse or residual certificate.',
        certificate_sha256=sha,logit_points=N,logit_spacing=step,
        face_grid=grid.tolist())
    for name,knots in [('coarse',np.delete(grid,[2,5,-3,-6])),('fine',grid)]:
        tic=time.perf_counter()
        s=center_section(data,knots)
        res=measure(s)
        res['coupled']=coupled(s)
        if name=='fine':res['double_logit_check']=spectral_check(s)
        res['seconds']=time.perf_counter()-tic
        for v in res['sweep']:
            assert v['singular_values_K'][10]>1-1e-8
        log(name,'coupled',res['coupled']['ML_projected'],res['selection'])
        result[name]=res
        del s
    eta=5.5772e-12
    reduced_eta=6.8672e-14+42.384*5.57678e-12
    result['scenarios']=dict(status='[CONDITIONAL] planning inputs, geometry and residual not enclosed',
        eta=eta,L=1629,ML_max=(2*1629*eta)**-.5,MT_needed=(7420-26)/np.hypot(1,42.2),
        reduced_eta_linear_budget=reduced_eta,LT=69614,MT_reduced_NK=(2*69614*reduced_eta)**-.5)
    result['runtime_seconds']=time.perf_counter()-start
    result['geometry']=raw
    out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    log(out)
if __name__=='__main__':main()
