"""P8-A. [MEASURED] Fixed-point concentration and floating preimage quadratures."""
import os, sys
if sys.platform == 'darwin' and __name__ == '__main__' and os.environ.get('MallocLargeCache') != '0':
    os.execve(sys.executable,[sys.executable,'-B',*sys.argv],
              dict(os.environ,MallocLargeCache='0',VECLIB_MAXIMUM_THREADS='12'))
import ctypes, math, json, time, resource
from pathlib import Path
import mpmath as mp
import numpy as np
import scipy.linalg as la
from scipy.special import roots_legendre
import proto_p7b_slepian_preimages as old
from proto_p7b_slepian_preimages import (a,b,p,log,release,spectral,stats,localize,
    batches,coords,solve,wave,targets,deep_edges,seedrows)
root=Path(__file__).parent
out=root/'p8a_797_results.json'
st=json.loads((root/'p7a_slepian_budget.json').read_text())['stieltjes']
bits=180
one=1<<bits
assert one==int(st['scale'])
diag,sub=[list(map(int,st[key])) for key in ('diag','normalizers')]
mp.mp.prec=bits+32

def fixed(x):
    return int(mp.nint(one*x))

def gauss(n):
    # Newton refine double Legendre roots with fixed-point recurrence.
    x=np.array([int(v*one) for v in roots_legendre(n)[0]],object)
    for _ in range(4):
        y,t=x*0,x*0+one
        for j in range(1,n+1):
            y,t=t,(((2*j-1)*x*t>>bits)-(j-1)*y)//j
        den=one-(x*x>>bits)
        der=(n*(y-(t*x>>bits))<<bits)//den
        x-=(t<<bits)//der
    assert max(abs(t))<10**7
    w=(14*one**4)//(den*der**2)
    return x,w

def recurrence(n):
    x,w=gauss(n)
    k=[7*(1+mp.mpf(v)/one) for v in x]
    z=[mp.mpc(1.5,v) for v in k]
    alpha=mp.acos(-mp.mpf(1)/3)
    t=[mp.exp(-alpha*v) for v in k]
    c=[mp.cos(alpha*v) for v in z]
    gamma=[[(1+v*v)**(-mp.mpf('.75')) for v in k]]
    for h in [-1,1,-mp.mpf(1)/3]:
        gamma.append([g/(u*r*(d-h)) for g,u,r,d in zip(gamma[0],z,t,c)])
    q=np.empty((n,198),object)
    q[:,0]=one**2//sub[0]
    for j in range(1,198):
        q[:,j]=((x-diag[j-1])*q[:,j-1]-(sub[j-1]*q[:,j-2] if j>1 else 0))//sub[j]
    sw=np.array([fixed(g/abs(u*r**3*(d*d-1)*(d+mp.mpf(1)/3)))
                 for g,u,r,d in zip(gamma[0],z,t,c)],object)
    return k,w,((sw[:,None]*q)>>bits),gamma,alpha,z,t

def concentration(n):
    # Every real array below carries a factor 2**180. Complex arrays are pairs.
    k,w,q,gamma,alpha,z,t=recurrence(n)
    def vec(v):return np.array([fixed(h) for h in v],object)
    def mul(x,y):return (x*y)>>bits
    def prod(x,y):return mul(x[:,None],y)
    def cmul(x,y):
        r,i=x; s,j=y
        return mul(r,s)-mul(i,j),mul(r,j)+mul(i,s)
    def scale(x,v):return mul(x[0],v),mul(x[1],v)
    def add(x,y):return x[0]+y[0],x[1]+y[1]
    def outer(v):
        r=vec([h.real for h in v]); i=vec([h.imag for h in v])
        return prod(r,r)+prod(i,i),prod(i,r)-prod(r,i)
    def divide(x,y):return (x<<bits)//y
    u=vec(k)
    h=u[:,None]+u
    dif=u[:,None]-u
    def phase(l,r):
        def phase_at(y):return outer([mp.exp(1j*y*v) for v in k])
        x,y=add(phase_at(r),scale(phase_at(l),-one))
        d=dif.copy()
        np.fill_diagonal(d,one)
        re=divide(y,d)
        np.fill_diagonal(re,fixed(r-l))
        return re,divide(-x,d)
    def windows(pad,avg):
        def window(X):
            l=mp.mpf('.5')-X-pad; r=mp.mpf('.88')+pad
            return scale(phase(l,r),fixed(1/(r-l) if avg else 1))
        return add(window(18),scale(window(6),10**7*one))
    def exp_sum(v):
        r=vec([mp.exp(x*v) for x in k])
        return prod(r,r)
    pad=mp.mpf('.1')
    decay=mul(divide(exp_sum(pad)-exp_sum(-3*alpha-pad),h),fixed(1/(mp.pi*pad**2)))
    powers=[one]
    for _ in range(3):powers.append(one+mul(prod(u,u),powers[-1]))
    identity=mul(prod(vec(gamma[0]),vec(gamma[0])),powers[2])
    links=add(add(outer(gamma[1]),outer(gamma[2])),outer(gamma[3]))
    G=scale(add((identity,0),scale(links,powers[3])),decay)
    # Angular averages: sine/sine and cosine/cosine give half the
    # difference/sum of two sinc terms, with the common t(k)t(k').
    T=vec(t); hh=mul(h,fixed(alpha))
    sinc1=divide(one-exp_sum(-2*alpha),2*hh)
    r=mul(T,T)
    sin=mul(r[:,None]+r,fixed(mp.sin(3*alpha)/2))
    cos=mul(r-r[:,None],fixed(mp.cos(3*alpha)/2))
    d=mul(dif,fixed(alpha)); c=fixed(3*alpha)
    den=mul(d,d)+mul(c,c)
    sinc2=divide(mul(c,sin)+mul(d,cos),den),divide(mul(c,cos)-mul(d,sin),den)
    # m_l = integral_0^1 x^l exp(-alpha*h*x) dx
    e=prod(T,T)
    m0=divide(one-e,hh); m1=divide(m0-e,hh); m2=divide(2*m1-e,hh)
    zz=outer(z); ss=outer([r*mp.sin(alpha*v) for r,v in zip(t,z)])
    H=(0,0); lift=0
    for j in range(4):
        arm=scale(add((sinc1,0),scale(sinc2,one if j%2 else -one)),one//2)
        for _ in range(j):arm=cmul(arm,zz)
        H=add(H,scale(arm,powers[3-j]))
        # (-1)^j k^j (1-x) + (-1)^j (j/alpha) k^(j-1)
        v=vec([x**j for x in k])
        a0=v+vec([j*x**(j-1)/alpha for x in k])
        pair=prod(a0,v)
        lift+=mul(powers[3-j],mul(prod(a0,a0),m0)-mul(pair+pair.T,m1)+mul(prod(v,v),m2))
    A=add((identity,0),cmul(links,add(H,scale(ss,lift))))
    kernel=cmul(G,windows(pad,False))[0]+cmul(A,windows(0,True))[0]//100000
    B=mul(w[:,None],q)
    C=(B.T@((kernel@B)>>bits))>>bits
    return (C+C.T)//2

def eigen(C):
    # Diagonal pivoting yields graded columns. One-sided Jacobi avoids
    # taking a binary64 eigendecomposition of the ill-conditioned Gram.
    D=C.copy()
    rows=[]
    for _ in range(len(D)):
        i=np.argmax(D.diagonal())
        if D[i,i]<one//10**33:break
        col=(D[:,i]<<bits)//math.isqrt(D[i,i]*one)
        D-=(col[:,None]*col)>>bits
        rows.append(col)
    U=np.asarray(np.array(rows,object).T/one,dtype=float,order='F')
    m,n=U.shape
    if sys.platform=='darwin':
        jacobi=ctypes.CDLL('/System/Library/Frameworks/Accelerate.framework/Accelerate').dgesvj_
    else:
        jacobi=ctypes.CDLL('liblapack.so.3').dgesvj_
    def ptr(v):return ctypes.byref(ctypes.c_int(v))
    v=np.empty(n); work=np.empty(m+n+16); err=ctypes.c_int()
    jacobi(b'G',b'U',b'N',ptr(m),ptr(n),ctypes.c_void_p(U.ctypes.data),ptr(m),
           ctypes.c_void_p(v.ctypes.data),ptr(0),ptr(0),ptr(1),
           ctypes.c_void_p(work.ctypes.data),ptr(len(work)),ctypes.byref(err))
    assert err.value==0
    lam=(v*work[0])**2
    U*=np.sign(U[0])
    return U[:,:113],lam

def frame(n):
    C=concentration(n)
    U,lam=eigen(C)
    log('concentration',n,lam[:2],lam[107:116],sum(lam>3e-14),la.norm(U.T@U-np.eye(113),2))
    return U,lam

def fiber_samples(n,U):
    k,w,q,*_=recurrence(n)
    w=np.array(w/one,float)
    Q=np.array(q/one,float)*np.sqrt(w[:,None])
    return np.array(k,float),w/np.pi,Q,Q@U

def fibers():
    V,s=frame(312)
    U,t=frame(360)
    k,w,Q,A=fiber_samples(384,U)
    old.k,old.w=k,w
    # Split by a restriction and the response, entirely within span(U).
    y,h=roots_legendre(224)
    R=np.exp(1j*2.75*(1+y[:,None])*k)*np.sqrt(2.75*h[:,None]*w)
    _,sv,W=la.svd(np.vstack([R.real,R.imag])@A,full_matrices=False)
    j=int(sum(sv**2>1e-12))
    M,H,moved,response=old.refine(A@W[:j].T,A@W[j:].T)
    T=np.c_[M,H]
    defect=la.norm(T.T@T-np.eye(113),2)
    info=dict(orders=[312,360],eigenvalues=t[:117].tolist(),
              cutoff=3e-14,above=int(sum(t>3.e-14)),retained=113,
              relative_change=max(abs(s[:114]/t[:114]-1)),
              projector_change=la.norm(U@U.T-V@V.T,2),
              stieltjes_gram=la.norm(Q.T@Q-np.eye(198),2),
              gram=defect,projector_split_delta=la.norm(T@T.T-A@A.T,2),
              initial_mid=j,moved=moved.shape[1],response=response)
    assert defect<1e-13 and t[113]<3.e-14 and info['projector_change']<1e-12
    old.deep_coeff=Q.T@H
    log('frame',info['projector_change'],defect,j,M.shape,H.shape)
    info['transform_comparison']=check_transform(U,k,w,A)
    # One extra rotation within the annulus-safe subspace. Also retain the
    # original split in the audit, evaluating the moved directions both ways.
    tail0=frozen_tail(448,20,[-25,-30])
    tail1=frozen_tail(608,26,[-25,-30])
    tr=np.einsum('iaib->ab',tail1[-25].reshape(7,63,7,63))
    _,T=la.eigh(tr)
    H=H@T
    M=np.c_[M,H[:,47:]]
    turn=np.kron(np.eye(7),T)
    old.tails=[{s:turn.T@G@turn for s,G in tail.items()} for tail in (tail0,tail1)]
    V=np.c_[M,H[:,:47]]
    info.update(frozen_rules=[[448,20],[608,26]],extra_mid=16,
                final_gram=la.norm(V.T@V-np.eye(113),2),
                final_projector_delta=la.norm(V@V.T-A@A.T,2))
    assert info['final_gram']<1.e-13
    # Minimum tapered target norm on the added real and imaginary directions.
    a.fftgrid(3072,.5)
    U=targets(M[:,-16:])
    info['added_target_extrema']=[]
    for j in [0,4]:
        sv=la.svdvals(U[:,16*j:16*(j+1)])
        info['added_target_extrema'].append([sv[-1],sv[0]])
    log('tail rotation',info['added_target_extrema'])
    return M,H,info

basegroups=old.groups
# order in angle per half sector, number of radial panels, order per panel
grids=[[(16,5,21),(18,2,18)],[(19,5,24),(22,2,22)]]

def loggrid(i,lo,hi,orders):
    ang,count,n=orders
    x,w=p.quad(np.linspace(lo,hi,count+1),n)
    h,v=p.quad(np.array([-a.phi,0.,a.phi][:3 if i else 2]),ang)
    r=.5*np.exp(x[:,None])
    z=a.vertices[i]*(1-r*np.exp(1j*h)/a.rv)
    return z.ravel(),(2*w[:,None]*r*r*v).ravel(),x,h

def groups(rule,f,extension=False):
    # Interpolate the cached center jets only. All differential operators,
    # maps and trial fields are evaluated anew at the new quadrature points.
    from scipy.interpolate import CubicSpline
    n,r=a.rules[rule]
    for i,z,w,jets in basegroups(rule,f):
        h,_=p.quad(np.array([-a.phi,0.,a.phi][:3 if i else 2]),n)
        N=len(h)*r*7
        x=np.log(2*abs(z[:N:len(h)]-a.vertices[i]))
        # scale the singular derivatives by the homogeneous leading powers
        deg=np.array([sum(g) for g in a.pairs])
        power=np.maximum(0,deg-a.nu)
        S=CubicSpline(x,jets[:N].reshape(len(x),len(h),10)*np.exp(x[:,None,None]*power))
        def panel(lo,hi,orders):
            Z,W,u,t=loggrid(i,lo,hi,orders)
            val=S(u.clip(x[0],x[-1]))
            V=CubicSpline(h,val,axis=1)(t)*np.exp(-u[:,None,None]*power)
            return Z,W,V.reshape(-1,10)
        if extension:
            yield i,*panel(-30,-25,(11,2,20))
        else:
            blocks=[panel(-25,-12,grids[rule][0]),panel(-12,-8,grids[rule][1])]
            keep=abs(z-a.vertices[i])>.5*np.exp(-8)
            blocks.append((z[keep],w[keep],jets[keep]))
            yield i,*(np.concatenate(v) for v in zip(*blocks))

def coupling(z,h):
    A=np.hypot(85.679,z)
    q=np.hypot(.113251,h)
    t=A/(1-q)
    return dict(a=A,q=q,M=np.hypot(26+42.2*t,t))

def report(Z,I,E,m):
    Z[m:,:m]=Z[:m,m:].T
    I[m:,:m]=I[:m,m:].T
    data=dict(mid=stats(Z[:m,:m],I[:m,:m],E[:,:m]),
              deep=stats(Z[m:,m:],I[m:,m:],E[:,m:]),combined=stats(Z,I,E),
              cross=dict(Z=spectral(Z[:m,m:]),F=spectral(I[:m,m:]),G=spectral(E[:,:m].T@E[:,m:])))
    data['coupled']=coupling(data['combined']['z'],data['combined']['h'])
    return data

def compare(Z,I,E,m,ann=None,seed=None,shell=None):
    orig=np.r_[np.arange(m-6).reshape(7,66)[:,:50].ravel(),np.arange(m-6,m)]
    deep=np.arange(441).reshape(7,63)[:,:47].ravel()
    pair=[]
    for ix,j in [(np.arange(m),deep),(orig,np.arange(441))]:
        ids=np.r_[ix,m+j]
        assert len(ids)==797
        d=report(Z[np.ix_(ids,ids)],I[np.ix_(ids,ids)],E[:,ids],len(ix))
        q=np.ix_(j,j)
        d.update(dim_mid=len(ix),dim_deep=len(j))
        if ann is not None:
            d.update(annulus=b.top(ann[q]),seed=stats(seed[0][q],seed[1][q],seed[2][:,j]))
        cut=-25 if shell is None else -30
        d['frozen_checks']=[]
        for tail in old.tails:
            B=tail[cut][q]
            shell0=(tail[-25]-tail[-30])[q]
            full=b.top(Z[np.ix_(m+j,m+j)]+B)
            d['frozen_checks'].append(dict(tail_Z=b.top(B),shell_Z=b.top(shell0),
                  deep_Z_with_tail=full,deep_z_with_tail=full+26*d['deep']['F']))
        if shell is not None:
            d.update(shell_deep_Z=b.top(shell[0][np.ix_(m+j,m+j)]),
                     shell_deep_F=b.top(shell[1][np.ix_(m+j,m+j)]),
                     shell_mid_Z=b.top(shell[0][np.ix_(ix,ix)]),
                     shell_mid_F=b.top(shell[1][np.ix_(ix,ix)]))
        pair.append(d)
    pair[0]['annulus_only']=pair[1]
    return pair[0]

def init_seed(H):
    k=old.k
    b.k=k
    b.z=1.5+1j*k
    b.Y=np.einsum('kf,ij->kijf',old.spectra(H),np.c_[np.eye(4),1j*np.eye(4)[:,1:]]).reshape(len(k),4,-1)
    realmat,z,Y,rows,L=b.realmat,b.z,b.Y,b.rows,b.L
    # Orthogonal compression of kernel rows over the finite sampled u range.
    # Include the conormal kernels. Pure translation samples lose the nearby
    # Dirichlet pole in the angular derivative, even at high radial resolution.
    phase=np.exp(1j*np.linspace(-34,-2,380)[:,None]*k)
    H=realmat(np.vstack([phase,phase*z/np.sin(z*a.alpha),phase*z/np.tan(z*a.alpha)]))
    _,s,B=la.svd(H,full_matrices=False)
    basis=B[s>1e-14*s[0]].T.copy()
    kernel_error=0.
    for d in (0.,.1,1.,a.alpha):
        for j in range(4):
            K=realmat(np.exp(1j*k*np.linspace(-32.3,-3.5,130)[:,None])*z**j*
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

def audit(rule,M,H,trained,corr,base=None):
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
    fine=[]
    ind,counts=a.layout()
    by_sector=[]
    bins=[]
    extension=base is not None
    for f in range(2):
        fields=[L@X for L in fs[f]['fields']]
        vol=np.zeros(m)
        for i,zz,ww,jets in groups(rule,f,extension):
            K=RHS=Km=Cross=V=0
            local=0
            radial=[0]*7
            for j,(z,w,jet) in enumerate(batches(zz,ww,jets,295)):
                with localize(f,i) as (R,P):
                    B=a.block(f,i,z,w,jet,b.cache)
                J=coords(f,i,z,w,jet)
                L,W,v=wave(f,i,z,J,P)
                F=np.zeros((3*len(z),size))
                F[:,:m]=B['F']@X[R]+L@X[P]
                vol+=B['vol']@X[R]+v@X[P]
                if not j and not extension:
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
                if not extension:
                    region=np.digitize(np.log(2*abs(z-a.vertices[i])),[-20,-16,-12,-10,-8,-1])
                    for l in np.unique(region):
                        chunk=F[np.tile(region==l,3),:m]
                        radial[l]+=chunk.T@chunk
                if not rule and has:
                    K+=C['L'].T@C['L']
                    RHS+=C['L'].T@F[rows]
                    Km+=C['M'].T@C['M']
                    Cross+=C['M'].T@np.hstack([T[mask],A])
                    V+=C['volz']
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
            if not extension:
                bins.append(list(map(b.top,radial)))
                log("radial",bins[-1])
            by_sector.append(b.top(local))
            release()
            log('audit',rule,f,i,by_sector[-1])
        fine.append(dict(fields=fields,volume=vol))
    Z[m:,:m]=Z[:m,m:].T
    I[m:,:m]=I[:m,m:].T
    if extension:
        Z[:m,:m]-=np.outer(X[3],X[3])
        E=pad_fft(base[2])
        E[-1,:m]+=fine[0]['volume']
        E[-1,m:]+=seedvol+corrvol
        data=compare(Z+base[0],I+base[1],E,m,shell=(Z,I))
        log('extension',data['combined'],data['deep'],data['frozen_checks'])
        return data
    a.fftgrid(3072 if rule else 1536,.5 if rule else 0)
    if rule:
        E=a.boundary(fine,b.cache,b.arcs,X,proj)[0]-targets(M)
    else:E=asm
    L=deep_edges(d,corr)
    L[-1,:d]=seedvol
    L[-1,d:]=corrvol
    E0=L[:,:d]-targets(H)[:,:-6]
    E=np.hstack([E,E0+L[:,d:]])
    data=compare(Z,I,E,m,ann,(seedZ,seedI,E0))
    data.update(mid_by_sector=by_sector,mid_log2r=bins)
    log('prices',rule,data['combined'],data['deep'],data['annulus'])
    return data,(Z,I,E,fine)

def main():
    a.edge=old.fast_edge
    old.groups=groups
    old.setup()
    a.degree=46
    freeze_charts()
    M,H,info=fibers()
    init_seed(H)
    result=dict(status='[MEASURED] sampled finite quadrature',basis=info,
                dim_mid=7*M.shape[1]+6,dim_deep=7*47,kernel_error=b.kernel_error,
                energies=old.energies(H[:,:47]),grid=dict(rules=a.rules,log_grids=grids,
                  FFT=[1536,3072],shift=[0,.5],taper=[15,20],frequency_nodes=384),
                status_coupled='[CONDITIONAL] sampled prices with beta=.113251 and b_har=85.679')
    trained=old.train(M)
    corr={}
    result.update(training=trained[-1],train_time=time.perf_counter()-old.start)
    for j,key in enumerate(['assembly','independent']):
        result[key],raw=audit(j,M,H,trained,corr)
        if not j:del raw
    result['ratios']={q:{r:result[key][q][r]/result['assembly'][q][r] for r in ['Z','F','G','z','h']}
                      for q in ['mid','deep','combined','seed']}
    result['annulus_only_ratios']={q:{r:result[key]['annulus_only'][q][r]/result['assembly']['annulus_only'][q][r]
                            for r in ['Z','F','G','z','h']} for q in ['mid','deep','combined','seed']}
    log('ratios',result['ratios'])
    result['trial']=dict(degree=a.degree,nr=a.nr,angular=a.na,weight=42.2,lam=1e-6)
    result['extended']=audit(1,M,H,trained,corr,raw)
    for key in ('assembly','independent','extended'):
        d=result[key]
        assert d['dim_mid']+d['dim_deep']==797
        assert d['combined']['z']<45 and d['combined']['h']<.05 and d['coupled']['M']<5000
    assert result['independent']['annulus']<1.e-6
    result.update(seconds=time.perf_counter()-old.start,peak_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    log('complete')

def pad_fft(E):
    # Undo the Bessel weight, zero extend exactly the compactly tapered
    # samples at the same half step, then reapply on the longer period.
    N=p.N
    assert N==3072
    B=np.zeros((4*4096+6,E.shape[1]))
    B[-6:]=E[-6:]
    freq=2*np.pi*p.fftfreq(4096,p.step)
    for j,e in enumerate(np.split(E[:-6],4)):
        val=p.fourier(e,-1.5)
        y=np.pad(val,((512,512),(0,0)))
        B[j*4096:(j+1)*4096]=p.ifft(p.fft(y,axis=0)*(1+freq**2)[:,None]**.75,axis=0).real
    return B

def check_transform(U,k,w,A):
    # A common independent frequency quadrature for the uncompressed
    # physical transforms on all 113 directions, before link projections.
    def table(k,w,A):
        z=1.5+1j*k
        V=A*(np.sqrt(w)/(1+k*k)**.75)[:,None]
        phase=np.exp(1j*np.linspace(-33,1,137)[:,None]*k)
        yield phase@V
        for c in [-1,-1/3,1]:
            amp=1/(z*(np.cos(a.alpha*z)-c))
            for d in [0,.12,.5*a.alpha,a.alpha]:
                S=np.sin((a.alpha-d)*z)
                C=np.cos((a.alpha-d)*z)
                for j in range(4):
                    for h in range(j+1):
                        yield phase@((amp*z**j*(C if h%2 else S))[:,None]*V)
    k2,w2,_,A2=fiber_samples(480,U)
    maxerr=0.
    for P,R in zip(table(k,w,A),table(k2,w2,A2)):
        maxerr=max(maxerr,np.max(la.norm(P-R,axis=1)))
    return dict(nodes=[384,480],y=[-33,1],samples=137,max_row_l2=maxerr)

def freeze_charts():
    # Avoid extrapolating derivative data at the bottom of the spline.
    # Match the value through a flat C3 cutoff for each frozen extension.
    for source,left in [(b.recover,-22),(b.warp,-35)]:
        for key,g in source.items():
            def flat(x,j,g=g,left=left):
                y=g(x,0)
                c=g(left,0)
                P=np.polynomial.Polynomial([0,0,0,0,35,-84,70,-20])
                shape=(-1,)+(1,)*(y.ndim-1)
                t=(x-left).clip(0,1)
                out=(y-c)*P.deriv(j)(t).reshape(shape)
                if j==0:return c+out
                for r in range(1,j+1):
                    out+=math.comb(j,r)*g(x,r)*P.deriv(j-r)(t).reshape(shape)
                return out
            source[key]=flat

def diagnose_p7b():
    """Optional read-only localization on exactly P7-B's fitted 699-space."""
    a.edge=old.fast_edge
    old.setup()
    M,H,_=old.fibers()
    M,H,*_=old.refine(M,H)
    fs,_,X,_,_=old.train(M)
    fields=[Y@X for Y in fs[1]['fields']]
    ind,_=a.layout()
    for rule in [0,1]:
        i,zz,ww,jets=next(basegroups(rule,1))
        blocks=[]
        for z,w,j in batches(zz,ww,jets):
            with localize(1,i) as (R,P):
                B=a.block(1,i,z,w,j,b.cache)
            L,W,_=wave(1,i,z,coords(1,i,z,w,j),P)
            F=B['F']@X[R]+L@X[P]
            for c,odd in enumerate([0,1,1]):
                Y=fields[c][ind[odd][i]]
                n=len(a.planar_ids(odd)) if c<2 else len(Y)
                F+=B['L'][c][:,:n]@Y[:n]
            blocks.append(F.reshape(3,len(z),-1))
            del B,W
        F=np.concatenate(blocks,axis=1)
        u=np.log(2*abs(zz-a.vertices[i]))
        for lo,hi in [(-25,-10),(-10,-9),(-9,-8),(-8,1)]:
            V=F[:,(u>=lo)&(u<hi)].reshape(-1,X.shape[1])
            log('P7-B D',rule,lo,hi,spectral(V),np.argmax(la.norm(V,axis=0)))


def frozen_symbols(f,i,k,n):
    """Map local complex traces to material jet amplitudes per unit ds.
    Work at a fixed radius where the warp is flat. Remove its translation
    so multiplying by exp(i k s) evaluates any s in the affine tip model.
    """
    s=-19.
    z,w,_,_=loggrid(i,s-.5,s+.5,(n,1,1))
    J=a.tip(f,i,b.cache)[0]
    A=la.inv(J)
    dy=z-a.vertices[i]
    d=la.norm(np.c_[dy.real,dy.imag]@A,axis=1)
    W=np.stack([np.sqrt(w*abs(la.det(A))*d**(2*(h+l)-5)*math.comb(h+l,l))
                for h,l in a.pairs])
    u,arms=b.coordinates(f,i,z)
    sym={}
    v=1.5+1j*k
    amp=np.exp(u[0,:,None]*v-1j*s*k)/np.sin(a.alpha*v)
    for theta,F,r,rec in arms:
        ang=(a.alpha-theta[0,:,None])*v
        sn,co=amp*np.sin(ang),amp*np.cos(ang)
        L=a.transform(u,theta)
        # Each component of the physical derivative is the reference
        # derivative times the affine inverse tip Jacobian.
        R=np.zeros((10,len(z),2))
        R[1:3]=J[:,None,:]
        L=np.einsum('inj,jnk->ink',a.transform(R[:,:,0],R[:,:,1]),L)
        K=np.stack([v**(h+l)*[sn,-co,-sn,co][l] for h,l in a.pairs])
        jet=(a.change(L,K)*W[:,:,None]).reshape(-1,len(k))
        for j,V in enumerate((F@rec(np.array([-22.]),0)[0]).T):
            sym[r+j]=sym.get(r+j,0)+(V[:,None,None]*jet).reshape(-1,len(k))
    return sym

def frozen_tail(N,angular,cuts):
    """Half-line energy by the Abel limit of the continuous Fourier integral."""
    k,w,Q,H=fiber_samples(N,old.deep_coeff)
    w=w*np.pi
    z=1.5+1j*k
    Y=np.einsum('kf,ij->kijf',H/np.sqrt(np.pi*w[:,None])/(1+k[:,None]**2)**.75,
                np.c_[np.eye(4),1j*np.eye(4)[:,1:]]).reshape(N,4,-1)
    # The diagonal of Im(F(k) conj(F(l)))/(k-l) is Im(F' conj(F)).
    # Barycentric differentiation acts on the whole product amplitude.
    x=k/7-1
    bary=(-1.)**np.arange(N)*np.sqrt(w*(1-x*x))
    diff=k[:,None]-k
    np.fill_diagonal(diff,np.inf)
    D=bary[None,:]/bary[:,None]/diff
    D[np.diag_indices(N)]=-D.sum(axis=1)
    P=np.diag(np.pi*w)-1j*(np.outer(w,w)/diff+((w*w)[:,None]*D).T)
    R=-1j*np.outer(w,w)/(k[:,None]+k)
    grams={s:0 for s in cuts}
    for site in ['A','U','D']:
        rows=b.rows[site]
        T=Y[:,rows].copy()
        for j,r in enumerate(rows):
            if site=='U' or (site=='A' and r<2):T[:,j]=T[:,j].conj()
        T*=np.exp(-1j*k[:,None]*np.log(b.L[rows]))[:,:,None]
        c,E=la.eigh(p.capmatrix(site))
        T=E@((np.sin(z*a.alpha)/z)[:,None,None]*(E.T@T)/(np.cos(z*a.alpha)[:,None,None]-c[:,None]))
        G1=G2=0
        for f in range(2):
            for i in range(3):
                if b.sites[f][i]!=site:continue
                S=frozen_symbols(f,i,k,angular)
                B=np.hstack([S.get(b.starts[site]+j,np.zeros_like(next(iter(S.values()))))
                             for j in range(len(rows))])
                G1+=B.T@B.conj()
                G2+=B.T@B
        G1*=np.tile(P,(len(rows),)*2)
        G2*=np.tile(R,(len(rows),)*2)
        for s in cuts:
            U=(T*np.exp(1j*k*s)[:,None,None]).transpose(1,0,2).reshape(-1,T.shape[-1])
            H0=.5*(U.T@(G1@U.conj()+G2@U)).real
            grams[s]+=(H0+H0.T)/2
        del G1,G2,B
    return grams

if __name__=='__main__':
    if '--diagnose-p7b' in sys.argv:diagnose_p7b()
    else:main()
