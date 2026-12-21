"""P6-B. Numerical experiments only, no continuum enclosures."""
import json, time, math, sys
from pathlib import Path
import numpy as np
import scipy.linalg as la
from scipy.special import roots_legendre
import mpmath as mp
import proto_p5a_enriched_preimages as a
p=a.p
out=Path(__file__).with_name("p6b_P_span_results.json")
ladder=[8,10,20,25,50,100,137,142]
def eigen():
    s=mp.sqrt
    # columns of A then U then D, in arc order
    return [([-1,-mp.mpf(1)/3,1,1],mp.matrix([
        [1/2,s(6)/4,1/2,1/s(8)],
        [-1/2,s(6)/4,-1/2,1/s(8)],
        [-1/s(2),0,1/s(2),0],
        [0,-1/2,0,s(3)/2]]),[0,1,2,3],[1,1,-1,-1]),
        ([-mp.mpf(1)/3,1],mp.matrix([[-s(3)/2,1/2],[1/2,s(3)/2]]),[2,3],[1,1]),
        ([-1],mp.matrix([[1]]),[1],[-1])]
# sign + means reflected in physical logit
def images(T,L,nodes,w,bits):
    mp.mp.prec=bits+32
    alpha=mp.acos(-mp.mpf(1)/3)
    B=np.zeros((len(nodes),7,14),object)
    for l,(x,y) in enumerate(zip(nodes,w)):
        k=8*(1+mp.mpf(float(x)))
        z=mp.mpf(1.5)+1j*k
        t=mp.cos(z*alpha)
        amp=mp.sqrt(float(y)/mp.pi)*(1+k*k)**(-mp.mpf(3)/4)*mp.exp(k*alpha)*(1<<bits)
        offset=0
        for cs,M,idx,sign in eigen():
            for j,c in enumerate(cs):
                g=amp/(z*(t-c)).conjugate()
                for i,(r,h) in enumerate(zip(idx,sign)):
                    v=g*M[i,j]*mp.exp(1j*k*(T/2+mp.log(float(L[r]))))
                    a0,b0=int(v.real),int(v.imag)
                    B[l,r,offset:offset+2]=a0,-b0
                    if r:B[l,r+3,offset:offset+2]=-h*b0,-h*a0
                offset+=2
    return B.reshape(-1,14)

def orth(G,H,b):
    # R^t R=G, H R=I. G has scale 2^(2b).
    n=len(G)
    R=G.copy()
    for i in range(n):
        d=math.isqrt(R[i,i])
        R[i,i]=d
        v=R[i,i+1:]//d
        R[i,i+1:]=v
        R[i+1:,i+1:]-=v[:,None]*v
        H[:,i]=((H[:,i]<<b)-H[:,:i]@R[:i,i])//d
    return np.triu(R),H

def gram(args):
    T,L,m,b=args
    k,w=roots_legendre(m)
    X=np.array([int(float(v)*(1<<b)) for v in k],object).repeat(7)[:,None]
    B=images(T,L,k,8*w,b)
    unit=np.eye(14,dtype=int).astype(object)*(1<<b)
    def fl(t):return np.asarray(t/(1<<b),float)
    R,H=orth(B.T@B,unit.copy(),b)
    V=(B@H)>>b
    prev=np.zeros_like(V)
    Q=[];stats={}
    allP=[]
    gl=np.polynomial.legendre.legvander(k,141)*np.sqrt(2*np.arange(142)+1)/4
    B0=(fl(B)[:,None,:]*gl.repeat(7,axis=0)[:,:,None]).reshape(m*7,-1)
    at=H.copy() # Q at x=1 in polynomial coordinates
    at0=at*0
    P=np.zeros((142,14,14))
    old=P.copy()
    P[0]=fl(H)*4
    C=np.zeros_like(unit)
    J=np.arange(1,143)
    beta=J/np.sqrt(4*J**2-1)
    # block Stieltjes, x Q_j = Q_{j-1} C^t + Q_j A + Q_{j+1} R
    for j in range(142):
        Q.append(fl(V))
        allP.append(P.reshape(-1,14))
        if j+1 in ladder:
            scale=np.max(abs(P))
            check=np.einsum('i,ijk->jk',np.sqrt(2*np.arange(142)+1)/4,P)/scale
            err=float(la.norm(check-fl(at)/scale)/la.norm(check))
            hi=max(1.,spec(B0[:,:14*(j+1)].copy()))
            lo=(1/scale)**2/spec(np.hstack(allP)[:14*(j+1)]/scale)
            stats[j+1]=dict(maximum=hi,minimum=lo,condition=hi/lo,endpoint_relative=err)
            p.log('T,n,log10 max coeff',T,j+1,np.log10(np.max(abs(P))))
        if j==141:break
        W=(X*V-prev@C.T)>>b
        A=(V.T@W)>>b
        W-=(V@A)>>b
        R,H=orth(W.T@W,unit.copy(),b)
        prev,V=V,(W@H)>>b
        u=-P@fl(A)-old@fl(C).T
        u[1:]+=P[:-1]*beta[:-1,None,None]
        u[:-1]+=P[1:]*beta[:-1,None,None]
        at0,at=at,((at-((at@A+at0@C.T)>>b))@H)>>b
        old,P=P,u@fl(H)
        C=R
    Q=np.hstack(Q)
    p.log(T,'defect',la.norm(Q.T@Q-np.eye(Q.shape[1]),np.inf))
    defect=float(la.norm(Q.T@Q-np.eye(Q.shape[1]),np.inf))
    return dict(T=T,nodes=m,bits=b,defect=defect,ladder=stats),Q

def spec(B):
    from scipy.sparse.linalg import eigsh,LinearOperator
    m=B.shape[1]
    C=LinearOperator((m,m),matvec=lambda x:B.T@(B@x),dtype=float)
    return float(eigsh(C,k=1,which='LA',v0=np.random.default_rng(4).normal(size=m),
                        return_eigenvectors=False,tol=2e-11)[0])

def load():
    global data,cache,arcs,L
    data=json.loads(a.result.read_text())
    cache=p.unpack(data['edgecache'])
    arcs={e:a.arclength(cache,e) for e in p.names}
    L=np.array([arcs[e][0] for e in ['12','24','48','48']])
    a.setup()

sites=[['A','U','A'],['D','A','U']]
rows={'A':[0,1,2,3],'D':[1],'U':[2,3]}
starts={'A':0,'U':4,'D':6}
def setup_chart():
    global recover,warp,metrics
    recover={};warp={};metrics={}
    # Spline the scalar change of radial variable on each arm.
    for site in rows:
        for e in p.names:
            if e=='12' and site!='A' or e=='24' and site=='U' or e=='48' and site=='D':continue
            l,inv=arcs[e]
            right=(site=='A' if e!='48' else site=='U')
            u=np.linspace(-22,-2.5,1201)
            h=a.expit(u-np.log(l))
            t=inv(1-2*h if e=='12' else 1-h if right else h).clip(1e-14,1-1e-14)
            rt=(1-t if right else t)/(2 if e=='12' else 1)
            x=np.log(rt)
            keep=x>-20
            x0=x[keep]
            y0=(u-x)[keep]
            # Smoothly freeze microscopic corrections before subtractive cancellation dominates.
            y0=y0[0]+(y0-y0[0])*(1-p.stepdown(x0,-19,-17))
            warp[site,e]=p.spline(np.r_[np.arange(-38,-20.05,.03),x0],np.r_[np.full(len(np.arange(-38,-20.05,.03)),y0[0]),y0],k=7)
            def normal(key):
                pv=p.spline(np.linspace(-36,36,721),cache['p'+key],k=7)(np.log(t/(1-t)))
                N=np.c_[-pv,np.ones(len(u))]
                return N/la.norm(N,axis=1)[:,None]
            if e=='48':
                M=np.stack([normal('1b')@a.data['frame1'],normal('48')@a.data['frame2'],
                            -normal('1a')@a.data['frame1']@a.data['rot']],axis=1)
                R=p.P@M@a.frames[e].T
            else:R=(normal(e)@a.data['frame1' if e=='12' else 'frame2']@a.frames[e].T)[:,:,None]
            recover[site,e]=p.spline(u,np.linalg.inv(R),k=7)
    for f in range(2):
        for i in range(3):
            key=a.branch(f,i) if a.branch(f,i)!='8' else '48'
            pv=cache['p'+key][-1 if key in ('12','1b') or (f,i)==(1,2) else 0]
            J=la.inv(a.tip(f,i,cache)[0])
            M=la.cholesky(J@(np.eye(2)+np.outer(pv,pv))@J.T,lower=True)
            def ray(h):
                x=a.vertices[i+h]-a.vertices[i]
                return np.array([x.real,x.imag])@M
            d=ray(1)
            M=M@np.array([[d[0],-d[1]],[d[1],d[0]]])/la.norm(d)
            angle=np.angle(ray(-1)@[1,1j])
            metrics[f,i]=M,angle
            p.log('chart',f,i,angle-a.alpha)

def realmat(K):return np.concatenate((K.real,-K.imag),axis=-1)
def fourier_setup(Q):
    global k,z,basis,traces,Y,kernel_error
    m=len(Q)//7
    x,w=roots_legendre(m)
    k=8*(x+1)
    z=1.5+1j*k
    # coefficient of e^(ikx) for real synthesis on the physical line
    U=Q.reshape(m,7,-1)
    Y=(U[:,:4]+1j*np.pad(U[:,4:],((0,0),(1,0),(0,0))))*(
        np.sqrt(8*w/np.pi)/(1+k*k)**.75)[:,None,None]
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

def coordinates(f,i,pts):
    M,angle=metrics[f,i]
    x=(a.lin(pts)-a.const(a.vertices[i]))
    t=x.real*(M[0,0]+1j*M[0,1])+x.imag*(M[1,0]+1j*M[1,1])
    def log(r):
        return a.unary(r,lambda x,j:np.log(x) if j==0 else (-1)**(j-1)*math.factorial(j-1)/x**j)
    u=log(a.rad(t))
    theta=a.angle(t)*a.alpha/angle
    lr=log(a.rad(x))
    arms=[]
    for h in (0,1):
        e0=(i-h)%5
        key=a.branch(f,e0)
        if key=='8':continue
        e='48' if key in ['1a','1b'] else key
        site=sites[f][i]
        w=warp[site,e]
        ray=a.vertices[(i+1-2*h)%5]-a.vertices[i]
        dl=np.log(la.norm(np.array([ray.real,ray.imag])@M))
        offset=a.compose(lr,[w(lr[0].clip(-35,-2),j) for j in range(4)])-a.const(dl)
        d=theta if not h else a.const(a.alpha)-theta
        u+=a.mul(offset,a.const(1.)-d/a.alpha)
        F=np.array([v for _,_,_,v in a.edgeinfo(f,e0)]).T
        r=starts[site]+rows[site].index(p.names.index(e))
        arms.append((d,F,r,recover[site,e]))
    return u,arms

def seed(f,i,pts,X,edge=False):
    u,arms=coordinates(f,i,pts)
    sel=u[0]<np.log(.03)
    u=u[:,sel];X=X[:,sel]
    # normalized jet times cutoff
    y=(u[0]-np.log(.01))/np.log(3)
    poly=np.polynomial.Polynomial([1,0,0,-10,15,-6])
    cut=np.stack([np.where(y<0,float(j==0),poly.deriv(j)(y)/np.log(3)**j) for j in range(4)])
    E=np.exp(u[0,:,None]*z)/np.sin(a.alpha*z)
    R=[E*sum(math.comb(j,h)*z**(j-h)*cut[h,:,None] for h in range(j+1)) for j in range(4)]
    count=3 if edge else 10
    V={}
    for d,F,r,rec in arms:
        d=d[:,sel]
        D=(a.alpha-d[0,:,None])*z
        sn,co=np.sin(D),np.cos(D)
        W=[sn,-co*z,-sn*z**2,co*z**3]
        K=np.stack([realmat(R[h]*W[l])@basis for h,l in a.pairs[:count]])
        # variable vector trace conversion, extended radially
        U=np.stack([F@rec(u[0].clip(-22,-2.5),h) for h in range(4)])
        link=np.einsum('inj,jnk->ink',X[:count,:,:count],a.transform(u,d)[:count,:,:count])
        for c in range(F.shape[1]):
            Z=np.stack([sum(math.comb(h,j)*K[a.pairs.index((h-j,l)),:,:,None]*
                        U[j,:,None,:,c] for j in range(h+1)) for h,l in a.pairs[:count]])
            B=a.change(link,Z.reshape(count,len(y),basis.shape[1]*3)).reshape(Z.shape)
            V[r+c]=V.get(r+c,0)+B
    return sel,u[0],V

def trace_map(V):
    n=basis.shape[1]
    return np.vstack([traces[n*j:n*j+n] for j in V])

def interior(f,i,pts,w,jet,material=False):
    b=a.block(f,i,pts,w,jet,cache)
    y=a.geom(f,pts,cache)
    jet=jet+a.weld(cache).delta(f,*y[0].T)*a.fac
    X,jac=a.invmap(y)
    w=w*abs(jac)
    d=np.minimum(.14,la.norm(y[0]-a.endpts(f)[i],axis=1))
    sel,u,V=seed(f,i,pts,X)
    jj=jet[sel];ww=w[sel];dd=d[sel]
    D=a.opjet(jj,ww,dd)
    sid=np.concatenate([np.arange(basis.shape[1])+j*basis.shape[1] for j in V])
    F=np.zeros((3*len(pts),len(sid)))
    vol=np.zeros(len(sid))
    rows=np.tile(sel,3)
    H=np.stack([np.sqrt(ww*dd**(2*(k+j)-5)*math.comb(k+j,j)) for k,j in a.pairs])
    MS=[]
    for c in range(3):
        R=np.concatenate([v[:,:,:,c] for v in V.values()],axis=2)
        F[rows]+=a.operate(D[:,:,:,c],R)
        if not f:vol+=12*(ww*(1 if c==2 else -jj[:,c+1]))@R[0]
        if material:MS.append((R*H[:,:,None]).reshape(-1,len(sid)))
    b.update(S=F,sid=sid,sv=vol,transition=np.tile(np.where(sel,np.arange(len(sel)),0),3),
             masks=np.tile(sel,10),MS=MS,N=np.c_[-jet[:,1:3],np.ones(len(pts))]/np.sqrt(1+(jet[:,1:3]**2).sum(1))[:,None])
    b['transition']=rows.copy()
    b['transition'][rows]=np.tile(u>=np.log(.005),3)
    return b

def cells(f,rule):
    n,q=a.rules[rule]
    pts,w=a.quadrature(n,q)
    jet=a.fetch(data,n,f)
    for i,g in enumerate(np.split(np.arange(len(w)),[len(w)//5,3*len(w)//5])):
        for j,ix in enumerate(np.array_split(g,math.ceil(len(g)/2100))):
            b=interior(f,i,pts[ix],w[ix],jet[ix],rule==1)
            if j:b['jet']*=0
            if not rule:
                # Only the global planar modes enter the training projection.
                for odd in [0,1]:
                    ids=np.intersect1d(a.layout()[0][odd][i],a.planar_ids(odd))
                    b['L'][odd]=b['L'][odd][:,ids]
                    if odd!=f:b['M'][odd]=b['M'][odd][:,ids]
            yield i,ix,j==0,b
            del b

def train(f):
    ind,counts=a.layout()
    m=a.m
    total=m+7*basis.shape[1]
    blocks=[]
    which=[]
    for i,ix,first,b in cells(f,0):
        which.append(i)
        p.log('assembly cell',f,i)
        blocks.append(b)
    ind=[[l[i] for i in which] for l in ind]
    G=sum(b['jet'].T@b['jet'] for b in blocks)
    volume=np.zeros(total)
    Y=[]
    for b in blocks:
        v=np.zeros((len(b['F']),total))
        v[:,:m]=b['F']
        v[:,m+b['sid']]=b['S']
        volume[:m]+=b['vol']
        volume[m+b['sid']]+=b['sv']
        Y.append(v)
    fields=[]
    for c,odd in enumerate([0,1,f]):
        ids=a.planar_ids(odd) if c<2 else np.arange(counts[f])
        work=[]
        K=np.zeros((len(ids),len(ids)))
        for b,I,U in zip(blocks,ind[odd],Y):
            _,j,h=np.intersect1d(I,ids,return_indices=True)
            Z=b['M'][odd][:,j] if c<2 else b['L'][2]
            K[np.ix_(h,h)]+=Z.T@Z
            work.append((Z,h,b['W'][c] if c<2 else U))
        solve=a.factor(K)
        tmp=np.zeros((len(ids),m if c<2 else total))
        for it in range(5 if c==2 else 1):
            rhs=np.zeros_like(tmp)
            # Refine all skeleton and forced columns against the actual rectangular rows.
            for Z,h,U in work:rhs[h]+=Z.T@(U+Z@tmp[h])
            tmp-=solve(rhs)
        X=np.zeros((counts[odd],total))
        X[ids,:tmp.shape[1]]=tmp
        fields.append(X)
        for b,I,U in zip(blocks,ind[odd],Y):
            j=np.flatnonzero((X[I]!=0).any(axis=1)) if c<2 else slice(None)
            U[:,:tmp.shape[1]]+=b['L'][c]@X[I[j],:tmp.shape[1]]
            R=b['W'][c]+b['M'][odd][:,j]@X[I[j],:m]
            G+=R.T@R
            if not f:volume+=(b['volz'][f] if c==2 else b['transport'][c])@X[I]
        p.log('trained',f,c)
    return dict(G=G,fields=fields,volume=volume,I=sum(U.T@U for U in Y),
                inv=np.zeros((counts[f],0)),volz=np.empty(0))

def seed_edges():
    s=a.expit(p.x.clip(-20,20))
    result=[]
    for j,key in enumerate(p.names):
        l,inv=arcs[key]
        t=inv(abs(2*s-1) if not j else s)
        pieces=([(0,2,[1.])] if j==0 else [(1,0,[1.])] if j==1 else
                [(0,1,p.P[:,0]),(1,1,p.P[:,1]),(0,0,-p.P[:,2])])
        E=np.zeros((len(pieces[0][2]),p.N,7*basis.shape[1]))
        for f,i,weight in pieces:
            branch=a.branch(f,i)
            r=(1-t)/2 if j==0 else (1-t if branch=='1b' else t)
            v=a.vertices[i+1]-a.vertices[i]
            pts=a.vertices[i]+v*r
            y=a.geom(f,pts,cache)
            X,_=a.invmap(y)
            tang=np.array([v.real,v.imag])@y[1:3].transpose(1,0,2)
            pv=p.spline(np.linspace(-36,36,721),cache['p'+branch],k=7)(np.log(t/(1-t)))
            if j==2:pv+=a.weld(cache).delta(f,*y[0].T)[:,1:3]
            u,N=a.conormal(f,tang,pv)
            for site in [i] if j==0 else [i,i+1]:
                mask=np.flatnonzero(r<.1 if i==site else r>.9)
                sel,_,V=seed(f,site,pts[mask],X[:,mask],True)
                ix=mask[sel]
                for h,M in V.items():
                    val=np.einsum('inmc,ni,nc->nm',M[1:3],u[ix],N[ix],optimize=True)
                    for g,wt in enumerate(weight):
                        E[g,ix,h*basis.shape[1]:(h+1)*basis.shape[1]]+=wt*val
        for B in E:
            result.append(p.fourier(B*(p.window*np.sqrt(p.step/(l*s*(1-s)))[:,None]),1.5))
    return np.vstack(result+[np.zeros((6,E.shape[-1]))])

def targets():
    # Subtract the synthesized target BEFORE taper and Bessel weighting.
    H=realmat(np.exp(1j*p.x[:,None]*k))
    Z=[p.fourier((H@np.vstack([T.real,T.imag]))*p.window*np.sqrt(p.step),1.5) for T in Y.transpose(1,0,2)]
    return la.block_diag(np.vstack(Z),np.eye(6))

def prepare():
    fs=[train(f) for f in range(2)]
    G=fs[0]['G']+fs[1]['G']
    G[3,3]+=1
    I=fs[0]['I']+fs[1]['I']
    a.fftgrid(1536)
    T,_,proj=a.boundary(fs,cache,arcs,np.eye(a.m,len(I)))
    T[:,a.m:]+=seed_edges()
    p.log('training boundary',T.shape)
    R=la.inv(la.cholesky(G))
    _,s,B=la.svd(T[:,:a.m]@R,full_matrices=False)
    return fs,G,I,T,proj,R@B[-1],1/s[-1]

def top(G):
    from scipy.sparse.linalg import eigsh
    t=eigsh(G,k=1,which='LA',return_eigenvectors=False,v0=np.random.default_rng(8).normal(size=len(G)),tol=2e-10)[0]
    return float(np.sqrt(max(t,0)))

def fit(setup):
    fs,G,I,T,proj,bad,price=setup
    m=a.m
    w=42.2
    U=targets()
    S=np.pad(traces,((0,0),(0,6)))
    R=la.inv(la.cholesky(G))
    B=T[:,:m]@R
    h=U-T[:,m:]@S
    K=B.T@B+w*w*(R.T@I[:m,:m]@R)
    X=R@la.solve(K,B.T@h-w*w*((R.T@I[:m,m:])@S),assume_a='pos')
    A=np.vstack((X,S))
    E=T@A-U
    assembly=dict(I=top(A.T@I@A),lower=top(E.T@E),gauge_inverse=price)
    p.log('fit',assembly)
    return A,assembly

def main():
    import concurrent.futures as cf
    start=time.perf_counter()
    load()
    setup_chart()
    m=384
    with cf.ProcessPoolExecutor(2) as pool:
        g20=pool.submit(gram,(20,L,m,504))
        g21=pool.submit(gram,(21,L,m,482))
        fourier_setup(np.zeros((7*m,1)))
        setup=prepare()
        train_time=time.perf_counter()-start
        stats,Q=g21.result()
        assert stats['defect']<1e-10
        fourier_setup(Q)
        A,asm=fit(setup)
        other=g20.result()[0]
    train_finish=time.perf_counter()-start
    results=dict(status='MEASURED',lengths=L.tolist(),gram=[other,stats],assembly=asm,
                 kernel_error=kernel_error,radial_basis=basis.shape[1],assembly_seconds=train_time,fit_and_gram_seconds=train_finish)
    out.write_text(json.dumps(results,indent=2)+'\n')
    results.update(audit(setup,A))
    results.update(seconds=time.perf_counter()-start)
    out.write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    p.log('finished',results['seconds'])

def audit(setup,A):
    fs,G,I,T,proj,bad,price=setup
    m=a.m
    # Relax the fit by ignoring the strong interior cost.
    Bs=targets()-T[:,m:]@A[m:]
    Z0=la.qr(T[:,:m],mode='economic')[0]
    free=Bs-Z0@(Z0.T@Bs)
    lower_floor=top(free.T@free)
    p.log('unpenalized lower residual',lower_floor)
    # Orthogonal compression of the computed response, preserving the original
    # order of input coordinates on expanding the Grams. Keep gauge probe separate.
    scale=la.norm(A,axis=1).clip(1.e-10)
    U,s,V=la.svd(A/scale[:,None],full_matrices=False)
    h=int(sum(s>1e-10))
    dropped=float(s[h]) if h<len(s) else 0.
    D=np.column_stack((scale[:,None]*U[:,:h]*s[:h],np.r_[bad,np.zeros(len(A)-m)]))
    p.log('audit compression',h,dropped,la.norm(A-D[:,:-1]@V[:h]))
    V=V[:h]
    X=D[:m]
    ind,counts=a.layout()
    g={j:np.zeros((h+1,h+1)) for j in ['Z','F','transition_F','seed_F','transition_seed_F']}
    gauge=dict(normal=0.,tangential=0.,planar=0.,projected_planar=0.,vertex=0.)
    gauge.update(normal_L2=0.,tangential_L2=0.)
    fine=[]
    corrected=[]
    change=np.zeros_like(g['Z'])
    g['F_reprojected']=np.zeros_like(change)
    rawvol=np.zeros(len(traces))
    pts,wt=a.quadrature(*a.rules[1])

    for f in range(2):
        fields=[B@D for B in fs[f]['fields']]
        volume=np.zeros(h+1)
        delta=np.zeros_like(fields[2])
        dv=np.zeros(h+1)
        def sumcell(key,val):
            if key in parts:parts[key]+=val
            else:parts[key]=val
        for i,idx,first,b in cells(f,1):
            if first:parts={}
            last=(idx[-1]+1 in [len(wt)//5,3*len(wt)//5,len(wt)])
            p.log('audit cell',f,i)
            ix=b['sid']
            S=D[m+ix]
            F0=b['S']@S
            F=F0+b['F']@X
            J=b['jet']@X
            g['Z']+=J.T@J
            gauge['vertex']+=J[:,-1]@J[:,-1]
            volume+=b['vol']@X+b['sv']@S
            rawvol[ix]+=b['sv']
            Rbad=[]
            for c,odd in enumerate([0,1,f]):
                I0=ind[odd][i]
                B=fields[c][I0]
                if not f:volume+=(b['volz'][f] if c==2 else b['transport'][c])@B
                use=np.flatnonzero((B!=0).any(axis=1)) if c<2 else slice(None)
                F+=b['L'][c][:,use]@B[use]
                M=b['M'][odd]
                if c==2:
                    # Independently project the residual on the polar Dirichlet image.
                    width=a.na if i else a.na//2
                    select=np.arange(M.shape[1]-a.nr*width,M.shape[1]).reshape(a.nr,width)[:,:12 if i else 6].ravel()
                    L0=b['L'][2][:,select]
                    sumcell('Kd',L0.T@L0)
                    sumcell('rhs',L0.T@F)
                    if not f:sumcell('vol',b['volz'][f][select])
                # Chunk the fine material Gram.
                mask=b['masks']
                off=0
                for j in range(0,len(M),8192):
                    sl=slice(j,j+8192)
                    W=b['W'][c][sl]@X+M[sl,use]@B[use]
                    here=mask[sl]
                    n=here.sum()
                    if n:W[here]+=b['MS'][c][off:off+n]@S
                    off+=n
                    g['Z']+=W.T@W
                    if c==2:
                        MM=M[sl,select]
                        sumcell('Km',MM.T@MM)
                        sumcell('cross',MM.T@W)
                if c==2 and last:
                    projcoef=-a.factor(parts['Kd'])(parts['rhs'])
                    delta[I0[select]]=projcoef
                    if not f:dv+=parts['vol']@projcoef
                    change+=projcoef.T@(parts['cross']+.5*parts['Km']@projcoef)
                    g['F_reprojected']+=projcoef.T@parts['rhs']
                r=b['W'][c]@bad+M@B[:,-1]
                Rbad.append(r)
                if c<2:
                    gauge['planar']+=r@r
                    # Polar bubbles only, zero on both arms with matching rim jets.
                    width=a.na if i else a.na//2
                    select=np.arange(M.shape[1]-a.nr*width,M.shape[1]).reshape(a.nr,width)[:,:12 if i else 6].ravel()
                    H=M[:,select]
                    sumcell(('Mw',c),H.T@H)
                    sumcell(('rhs',c),H.T@r)
                    gauge['projected_planar']+=r@r
                    if last:
                        rhs=parts['rhs',c]
                        gauge['projected_planar']-=rhs@a.factor(parts['Mw',c])(rhs[:,None]).ravel()
            rb=np.stack(Rbad,axis=1).reshape(10,-1,3)
            nn=np.einsum('ind,nd->in',rb,b['N'])
            gauge['normal']+=np.sum(nn**2)
            gauge['tangential']+=np.sum(rb**2)-np.sum(nn**2)
            # True normal and tangential values incl. cap-affine restoration.

            y=a.geom(f,pts[idx],cache)
            jac=abs(np.linalg.det(y[1:3].transpose(1,0,2)))
            dy=y[0]-a.endpts(f)[i]
            r=la.norm(dy,axis=1)
            if first:j0=J[:,-1]/np.sqrt(2 if i else 1)
            aff=j0[:3]+dy@j0[3:].reshape(2,3)
            value=rb[0]*np.minimum(.14,r)[:,None]**2.5+(r<.14)[:,None]*aff*np.sqrt(jac*wt[idx])[:,None]
            q2=np.sum(np.sum(value*b['N'],axis=1)**2)
            gauge['normal_L2']+=q2
            gauge['tangential_L2']+=np.sum(value**2)-q2
            for key,R in [('F',F),('seed_F',F0)]:
                g[key]+=R.T@R
                q=R[b['transition']]
                g['transition_'+key]+=q.T@q
            del b
        fine.append(dict(fields=fields,volume=volume))
        corrected.append(dict(fields=fields[:2]+[fields[2]+delta],volume=volume+dv))
    g['Z']+=np.outer(X[3],X[3])
    g['F_reprojected']+=g['F']
    g['Z_reprojected']=g['Z']+change+change.T
    a.fftgrid(3072,.5)
    B=a.boundary(fine,cache,arcs,X,proj)[0]
    edge=seed_edges()
    B+=edge@D[m:]
    E=targets()
    F=B[:,:h]@V-E
    g0=edge@A[m:]-E
    g0[-1]+=rawvol@A[m:]
    C=a.boundary(corrected,cache,arcs,X,proj)[0]+edge@D[m:]
    Fc=C[:,:h]@V-E
    gauge={key:float(np.sqrt(t)) for key,t in gauge.items()}
    gauge.update(independent_I=float(np.sqrt(g['F'][-1,-1])),independent_A=float(la.norm(B[:,-1])),
                 independent_Z=float(np.sqrt(g['Z'][-1,-1])),assembly_inverse=float(price))
    H={key:V.T@R[:h,:h]@V for key,R in g.items()}
    H['deep_seed_F']=H['seed_F']-H['transition_seed_F']
    H.update(lower=F.T@F,seed_lower=g0.T@g0,lower_reprojected=Fc.T@Fc)
    stats={}
    for n in [8,20,50,137,142]:
        ids=np.r_[0:14*n,len(A.T)-6:len(A.T)]
        d={j:top(M[np.ix_(ids,ids)]) for j,M in H.items()}
        d.update(z_price=d['Z']+26*d['F'],h_price=d['lower']+42.2*d['F'])
        d['max_column_price']=float((np.sqrt(H['lower'].diagonal()[ids])+42.2*np.sqrt(
            H['F'].diagonal()[ids].clip(0))).max())
        if n==142:
            for tag,zz,hh in [('priced',d['z_price'],d['h_price']),('projected',d['Z_reprojected'],d['lower_reprojected'])]:
                aa=np.hypot(80.693,zz)
                q=np.hypot(.239607,hh)
                t=aa/(1-q) if q<1 else None
                d[tag]=dict(a=aa,q=q,M=np.hypot(26+42.2*t,t) if t else None)
        stats[n]=d
        p.log('audit',n,d)
    p.log('gauge',gauge)
    return dict(assembly_unpenalized_lower=lower_floor,gauge=gauge,independent_T21=stats,compression_rank=h,first_dropped=dropped)

if __name__=='__main__':
    main()
