"""[MEASURED] Polar enrichment of the P4 material linearization."""
import time, json, sys
from pathlib import Path
import numpy as np
import scipy.linalg as la
from scipy.special import expit
import proto_p4a_1d_schur_test as p
from math import comb, factorial
clock=time.perf_counter
log=p.log
result=Path(__file__).with_name("p5a_preimage_results.json")
raw=json.loads(p.out.read_text())
data=p.unpack(raw["geometry"])
alpha=np.arccos(-1/3)
nu=np.pi/alpha
def center():
    import exact_smooth_center as ec
    pc=ec.pc
    class Center(ec.SmoothCenter):
        def _build_e48_warmstart_tables(self):pass
    spec=[pc.B3.RectBulkFaceRingSpec(i,3,2e-4,.065,48,[13,14,15],[17,21,25],[11,13,16]) for i in range(2)]
    ans=pc.R.A15RingQDSurrogate(pc.S.load_qd_lib(),pc.R.load_ring_lib(),pc.S.compute_exact_homogeneous_bases(7.65),*spec,n_threads=12)
    return Center(ans,None,None,None,None,*pc.A1G.load_surrogate_qd4())
def edges():
    import exact_smooth_center as ec
    pc=ec.pc
    c=center()
    log('center')
    # QD samples, using signed logit and endpoint-relative distances
    tt=[pc.mp.mpf(1)/(1+pc.mp.exp(-float(x))) for x in np.linspace(-36,36,721)]
    g=c.eval_skeleton_gamma0_mp(tt)
    xy={'12':list(zip(g['u12'],g['v12'])),'24':list(zip(g['u24'],g['v24'])),
        '1a':g['pi1_1a'],'1b':g['pi1_1b'],'48':g['pi2_48']}
    cache={}
    for k,y in xy.items():
        z=c.eval_base_jet_k3_qd_mp(int(k in ['24','48']),*zip(*y))
        # differences to chord
        Y=np.array(y,dtype=object)
        l=Y[0]-(Y[1]-Y[0])*tt[0]/(tt[1]-tt[0])
        r=Y[-1]+(Y[-1]-Y[-2])*(1-tt[-1])/(tt[-1]-tt[-2])
        cache[k]=np.array([a-l-(r-l)*t for a,t in zip(Y,tt)],float)
        cache['p'+k]=np.array(z,float)[:,1:3]
        cache['ends'+k]=np.array([l,r],float)
        log(k,cache['p'+k][[0,-1]])
    return cache
if __name__=='__main__' and '--edges' in sys.argv:
    result.write_text(json.dumps(dict(edgecache=p.packed(edges()))))
    sys.exit()
# Equal-side reference pentagon with vertical symmetry edge.
phi=.3*np.pi
rv=0.5/np.sin(.2*np.pi)
vertices=rv*np.exp(2j*np.pi*np.arange(5)/5)
vertices[0]=rv
pairs=[(k-j,j) for k in range(4) for j in range(k+1)]
products=[[(pairs.index((a,b)),pairs.index((i-a,j-b))) for a in range(i+1) for b in range(j+1)] for i,j in pairs]
fac=np.array([factorial(i)*factorial(j) for i,j in pairs])
def mul(x,y):
    return np.array([sum(x[i]*y[j] for i,j in l) for l in products])
def powers(x):
    h=x.copy()
    h[0]=0
    hh=mul(h,h)
    return np.stack([np.eye(10)[:,0,None]+np.zeros_like(x),h,hh/2,mul(h,hh)/6],axis=1)
def compose(x,d):
    return np.einsum('ikn,kn...->in...',powers(x),d)
def unary(x,f):
    return compose(x,[f(x[0],k) for k in range(4)])
def power(x,a):
    return unary(x,lambda z,k:np.prod([a-i for i in range(k)])*z**(a-k))
def const(x):
    return np.eye(10)[:,0,None]*x
def lin(z):
    x=const(z.astype(complex))
    x[1]=1
    x[2]=1j
    return x
def local(i,z):
    return (lin(z)-const(vertices[i]))*(-np.exp(-2j*np.pi*i/5))
def rad(x):
    return power(mul(x.real,x.real)+mul(x.imag,x.imag),.5)
def angle(x):
    y=unary(x,lambda z,k:np.log(z) if not k else (-1)**(k-1)*factorial(k-1)/z**k)
    return y.imag
def ref(z):
    d=[]
    for i in range(5):
        a=vertices[i]
        b=vertices[(i+1)%5]
        d.append(((lin(z)-const(a))/(b-a)).imag/np.sin(2*phi))
    B=[mul(d[(i+1)%5],mul(d[(i+2)%5],d[(i+3)%5])) for i in range(5)]
    D=power(sum(B),-1)
    W=[mul(t,D) for t in B]
    return d,W
def branch(f,i):
    return (['24','48','8','48','24'] if f else ['1a','1b','12','1b','1a'])[i]
def endpts(f):
    V=np.array([data[k][j] for k,j in ([('24',0),('24',-1),('48',-1)] if f else [('1a',0),('1a',-1),('1b',0)])])
    V[0,1]=0
    return np.vstack([V,V[:0:-1]*[1,-1]])
def table(cache,k):
    from scipy.interpolate import make_interp_spline
    # function (curve - secant)/(s*(1-s)), oriented by increasing reference index
    u=np.linspace(-36,36,721)
    t=expit(u)
    a=cache[k]/(t*expit(-u))[:,None]
    if k=='1b':a=a[::-1]
    if k=='12':
        # extend the half edge evenly and remove the full secant
        h=expit(-u)/2
        u=np.log1p(-h)-np.log(h)
        a=(cache[k]+(2*h[:,None])*(cache['ends12'][0]-cache['ends12'][1]))/(h*(1-h))[:,None]
        a[:,1]=0
        j=u>.10
        u=np.r_[-u[j][::-1],0,u[j]]
        a=np.vstack([a[j][::-1],a[0],a[j]])
    return make_interp_spline(u,a,k=9)
def geom(f,z,cache):
    # Smooth inside, exact traces with ideal edge data.
    d,W=ref(z)
    V=endpts(f)
    y=np.einsum('ikn,ij->knj',W,V)
    for i in range(5):
        k=branch(f,i)
        if k=='8':continue
        tab=table(cache,k)
        def log_r(v):
            a=rad(local(v,z))
            return unary(a,lambda t,j:np.log(t) if not j else (-1)**(j-1)*factorial(j-1)/t**j)
        x=log_r(i)-log_r((i+1)%5)
        if i>2:x=-x
        J=compose(x,np.array([tab(x[0],j) for j in range(4)]))
        if i>2:J[:,:,1]*=-1
        y+=mul(mul(W[i],d[(i-1)%5])[:,:,None],J)
    return y*fac[:,None,None]
# Voronoi half cells about each vertex
def quadrature(n,m):
    blocks=[]
    # exponential tail plus geometric grid to the edge midpoint
    rgrid=np.exp(np.r_[[-25,-22,-19,-15,-12,-10],np.arange(-8,-1.59,.8),np.linspace(-1.4,0,8)])/2
    for i in range(3):
        h,w=p.quad(np.array([-phi,0.] if i==0 else [-phi,0.,phi]),n)
        # orientation: negative angles point towards the next vertex
        R=.5/np.cos(phi-np.abs(h))
        r,v=p.quad(rgrid,m)
        a,b=p.quad(np.array([0.,1.]),n)
        radii=np.vstack([np.broadcast_to(r[:,None],(len(r),len(h))),.5+(R-.5)*a[:,None]])
        weights=np.vstack([v[:,None]*w,(R-.5)*b[:,None]*w])*radii
        z=vertices[i]*(1-radii*np.exp(1j*h)/rv)
        blocks.append((z.ravel(),weights.ravel()*2))
    return [np.concatenate(x) for x in zip(*blocks)]
rules=[(18,8),(23,11)]
def refresh():
    # Cache base jets of the locked center, double sampling of material chart.
    obj=json.loads(result.read_text())
    cache=p.unpack(obj['edgecache'])
    c=center()
    for n,m in rules:
        z,w=quadrature(n,m)
        for f in (0,1):
            Y=geom(f,z,cache)
            j=np.linalg.det(Y[1:3].transpose(1,0,2))
            log(n,f,len(z),j.min(),j.max(),abs(w@j))
            assert j.min()*j.max()>0
            points=[np.ascontiguousarray(np.column_stack([v,np.zeros((len(v),3))])) for v in Y[0].T]
            jets=c.ans.eval_h_t2d(c.ans.ctx,f,c.c_packs[f],*points,K=3,n_threads=14)[:,:,0]*fac
            obj.update(p.packed({'face%d-%d'%(n,f):jets}))
            result.write_text(json.dumps(obj))
            log('cached',f)
if __name__=='__main__' and '--refresh' in sys.argv:
    refresh()
    sys.exit()

# Jet change of coordinates, from reference (or log-polar) to physical.
def transform(X,Y):
    x=X.copy(); y=Y.copy()
    x[0]=y[0]=0
    x2=mul(x,x); y2=mul(y,y)
    return np.stack([const(np.ones(len(x[0]))),x,y,x2/2,mul(x,y),y2/2,
        mul(x2,x)/6,mul(x2,y)/2,mul(y2,x)/2,mul(y2,y)/6],2)*fac[:,None,None]
def invmap(Y):
    J=Y[1:3].transpose(1,0,2)
    M=np.zeros((10,len(J),2))
    M[1:3]=np.linalg.inv(J).transpose(1,0,2)
    for a,b in [(3,6),(6,10)]:
        V=transform(M[:,:,0],M[:,:,1])
        M[a:b]=-np.einsum('inj,njk,nkl->inl',V[a:b],Y.transpose(1,0,2),M[1:3].transpose(1,0,2))/fac[a:b,None,None]
    return transform(M[:,:,0],M[:,:,1]),np.linalg.det(J)
def change(X,A):
    return (X.transpose(1,0,2)@A.transpose(1,0,2)).transpose(1,0,2)
def radii(x):
    # Input log(2r) with unit-radius truncation. Include the shifted t and 1 roots.
    powers_=[(nu,0),(nu,1),(2.,0),(2*nu-1,0),(2*nu-1,1),(2*nu-1,2),
             (nu+1,0),(3*nu-2,0),(2*nu,0),(2*nu,1)]
    G=[]
    u=np.minimum(x,0)
    powers_ += [(j,0) for j in (7,14,25,40)]
    for a,k in powers_:
        G.append(np.array([np.exp(a*u)*sum(comb(i,j)*a**(i-j)*factorial(k)/factorial(k-j)*u**(k-j)
                          for j in range(min(k,i)+1)) for i in range(4)]))
    for v in -np.arange(0.,10.1,spacing):
        h=spacing*1.48
        t=(u-v)/h
        g=np.exp(-.5*t*t+1.5*v)
        G.append(np.array([g,-t*g/h,(t*t-1)*g/h**2,(3*t-t**3)*g/h**3]))

    # stable near the rim
    y=np.exp(u)
    g=1-y; k=rim
    W=np.array([g**k,-k*y*g**(k-1),k*y*g**(k-2)*(k*y-1),
        -k*y*g**(k-3)*((k*y)**2-(3*k-1)*y+1)])
    H=np.stack(G,axis=2)
    return np.stack([sum(comb(i,j)*W[j,:,None]*H[i-j] for j in range(i+1)) for i in range(4)])
def angular(t):
    # Legendre bubbles and the two nodal traces.
    from numpy.polynomial.legendre import legvander, legder
    s=t/phi
    U=np.eye(na+2)
    A=np.c_[.5*(U[:,0]-U[:,1]),.5*(U[:,0]+U[:,1]),U[:,:-2]-U[:,2:]]
    out=[]
    for i in range(4):
        C=legder(A,i,scl=1/phi)
        out.append(legvander(s,len(C)-1)@C)
    return np.stack(out)
def setup():
    global RC, nr, m, frames, ids, V, gidx, ridx
    r=np.linspace(-25,0,501)
    B=(radii(r)*np.exp(-1.5*r[None,:,None])).reshape(4*len(r),-1)
    A,s,H=la.svd(B,full_matrices=False)
    nr=int(sum(s>2e-10*s[0]))
    RC=H[:nr].T/s[:nr]*np.sqrt(20.)
    _,frames,_=p.skeleton(data,*p.layout(p.grid))
    m=4
    ids={}
    for e,F in frames.items():
        ids[e]=[]
        for k in range(len(F)):
            b=ng//2+1 if e=='12' else ng+1
            l=np.arange(m,m+b)
            m+=b
            a=np.arange(m,m+nr)
            m+=nr
            z=a if e=='12' else np.arange(m,m+nr)
            if e!='12':m+=nr
            ids[e].append((l,a,z))
    I=np.eye(m)
    A=np.stack([I[0]*0,I[0],I[1]])
    U=np.tile(I[2]/np.sqrt(3),(3,1))
    V=[]
    for f in (0,1):
        R=data['frame'+str(1+f)]
        par=np.array([1,-1,(-1)**f])[:,None]
        b,c,d=[R@q for q in ([0*A,A,U] if f else [data['rot']@A,U,A])]
        V.append(np.stack([b,c,d,d*par,c*par]))
    log('setup',nr,m)
def edgeinfo(f,i):
    k=branch(f,i)
    if k=='8':return []
    e='48' if k.startswith('1') and k!='12' else k
    F=frames[e].T
    if k=='1a':F=data['rot']@F
    F=data['frame'+str(1+f)]@F
    if i>2:F*=np.array([1,-1,(-1)**f])[:,None]
    out=[]
    for (l,a,b),v in zip(ids[e],F.T):
        if (k=='1b')^(i>2):a,b=b,a
        out.append((l,a,b,v))
    return out
def globaljet(f,z):
    d,W=ref(z)
    # Compress to active indices separately for each spatial component later
    A=np.einsum('ikn,ijm->knjm',W,V[f],optimize=True)
    for i in range(5):
        info=edgeinfo(f,i)
        if not info:continue
        k=branch(f,i)
        t=(lin(z)-const(vertices[i]))/(vertices[(i+1)%5]-vertices[i])
        u=t.real-const(.5)
        if (k=='1b')^(i>2):u=-u
        x=1j*u-t.imag
        h=mul(W[i],d[(i-1)%5])
        for j in range(0,ng+1,2 if i==2 else 1):
            w=j*np.pi
            a=np.exp(w*x[0])
            T=compose(x,[a*w**l for l in range(4)])
            H=mul(h,T.real if j%2==0 else T.imag)
            for l,_,_,v in info:
                A[:,:,:,l[j//2 if i==2 else j]]+=H[:,:,None]*v
    return A
def cap(f,i,z,X):
    # angular endpoint modes in the same frames as the two incident edges
    q=local(i,z)
    x=rad(q)
    y=angle(q)
    a=unary(x,lambda r,j:np.log(2*r) if not j else (-1)**(j-1)*factorial(j-1)/r**j)
    R=radii(a[0])@RC
    T=angular(y[0])
    link=np.einsum('inj,jnk->ink',X,transform(a,y))
    parity=np.array([0,1,f])
    A=np.zeros((10,len(z),3,m))
    for k in range(2):
        e=i if not k else (i-1)%5
        for l,s,t,v in edgeinfo(f,e):
            indices=t if k else s
            H=np.stack([R[a_]*T[b_,:,k,None] for a_,b_ in pairs])
            A[:,:,:,indices]+=change(link,H)[:,:,None,:]*v[None,None,:,None]
    Z=[]
    for parity_ in ([0,1] if i==0 else [0]):
        ind=np.arange(parity_ if i==0 else 0,na,2 if i==0 else 1)
        H=np.stack([(R[a_,:,:,None]*T[b_][:,None,2+ind]).reshape(len(z),-1) for a_,b_ in pairs])
        Z.append(change(link,H))
    return A,Z

def tip(f,i,cache):
    # limiting first jets from the two ray derivatives
    z=vertices[i]
    pts=[]; directions=[]
    for j in (1,-1):
        a=(vertices[(i+j)%5]-z)
        directions.append([a.real,a.imag])
        pts.append(z+a*1.e-13)
    G=globaljet(f,np.array(pts))[1:3].mean(1)
    A=[]
    for j in (1,-1):
        k=branch(f,i if j==1 else (i-1)%5)
        b=endpts(f)[(i+j)%5]-endpts(f)[i]
        if k!='8':
            u=table(cache,k)
            v=np.array([28.,31.,34.])
            coeff=la.solve(np.stack([np.ones(3),np.exp(-(nu-1)*(v-28)),np.exp(-(v-28))]),np.array([1.,0,0]))
            b+=coeff@u((-v if j==1 or i==0 else v))*[1,-1 if i==0 and j==-1 else 1]
        A.append(b)
    return np.linalg.inv(np.array(A))@np.array(directions),G
def opjet(jet,w,d):
    pv=jet[:,1:3]
    H=jet[:,[3,4,4,5]].reshape(-1,2,2)
    J=jet[:,[6,7,7,8,7,8,8,9]].reshape(-1,2,2,2)
    A,B=p.coeff(pv,H)
    G=np.zeros((3,len(d),10,3))
    for h in (-1,0,1):
        q=h+1
        if q:U,T=[z.imag/1e-22 for z in p.coeff(pv+1j*1e-22*H[:,h],H+1j*1e-22*J[:,h])]
        for i in (0,1):
            G[q,:,3+i+h if q else 1+i]+=A[:,i]
            if q:G[q,:,1+i]+=U[:,i]
            for j in (0,1):
                G[q,:,6+i+j+h if q else 3+i+j]+=B[:,i,j]
                if q:G[q,:,3+i+j]+=T[:,i,j]
        G[q]*=np.sqrt(w*(d if q else 1/d))[:,None,None]
    return G
def operate(D,V):
    return np.concatenate([np.einsum('ni,inm->nm',r,V) for r in D])
def layout():
    ind=[]; counts=[]
    for odd in (0,1):
        h=sum((degree-j)//2+1 for j in range(odd,degree+1))
        L=[]
        start=h
        for i in range(3):
            n=nr*(na if i else len(range(odd,na,2)))
            L.append(np.r_[0:h,start:start+n])
            start+=n
        ind.append(L)
        counts.append(start)
    return ind,counts
def block(f,i,z,w,jet,cache,audit_data=None):
    y=geom(f,z,cache)
    delta=weld(cache).delta(f,*y[0].T)*fac
    jet=jet+delta
    X,jac=invmap(y)
    w=w*abs(jac)
    a=vertices[i]
    r=abs(z-a)
    dy=y[0]-endpts(f)[i]
    dist=la.norm(y[0][:,None]-endpts(f)[None],axis=2).min(1)
    assert np.max(np.where(dist<.14,abs(la.norm(dy,axis=1)-dist),0))<1e-9
    d=np.minimum(.14,dist)
    D=opjet(jet,w,d)
    J,G=tip(f,i,cache)
    B=np.einsum('ij,jkl->ikl',J,G)
    # small-distance subtraction in the zeroth material row
    small=r<2.e-7
    q=np.stack([(z-a).real,(z-a).imag],axis=1)
    Ylin=q@la.inv(J)
    rem=dy-Ylin
    rem[small]=(np.einsum('nj,jnk->nk',q[small],y[1:3,small])-Ylin[small])/nu
    H=np.stack([np.sqrt(w*d**(2*(k+j)-5)*comb(k+j,j)) for k,j in pairs])
    V0=globaljet(f,z)
    A,C=cap(f,i,z,X)
    U=poly(z)
    if audit_data is not None:
        probes,fields=audit_data
        ind,_=layout()
        count=probes.shape[1]
        F=np.zeros((3*len(z),count))
        jet0=np.concatenate([V[f][i],B.reshape(6,m)])@probes
        G=(2 if i else 1)*jet0.T@jet0
        vol=np.zeros(count)
        for c,odd in enumerate([0,1,f]):
            T=(V0[:,:,c,:]@probes)*fac[:,None,None]
            coeff=fields[c][ind[odd][i]]
            extra=A[:,:,c]@probes+C[odd if i==0 else 0]@coeff[U[odd].shape[-1]:]
            T+=(U[odd]@coeff[:U[odd].shape[-1]])*fac[:,None,None]
            R=change(X,T)+extra
            F+=operate(D[:,:,:,c],R)
            if f==0:vol+=12*(w*(1 if c==2 else -jet[:,1+c]))@R[0]
            ix=d<.14
            grad=B[:,c]@probes
            R[0,ix]-=jet0[c]+dy[ix]@grad
            R[0,small]=extra[0,small]-rem[small]@grad+.5*np.einsum('ni,inm->nm',q[small],T[1:3,small]-(la.inv(J)@grad)[:,None])
            R[1:3,ix]-=grad[:,None]
            Q=(R*H[:,:,None]).reshape(-1,count)
            G+=Q.T@Q
        if f==0:F[:len(z)]-=np.sqrt(w/d)[:,None]*probes[3]
        return F.T@F,G,vol
    Z=[np.concatenate([change(X,T*fac[:,None,None]),C[odd if i==0 else 0]],axis=2)
       for odd,T in enumerate(U)]
    F=0
    W=[]
    vol=np.zeros(m)
    for c in range(3):
        T=V0[:,:,c,:]*fac[:,None,None]
        R=change(X,T)+A[:,:,c]
        F+=operate(D[:,:,:,c],R)
        if f==0:vol+=12*(w*(1 if c==2 else -jet[:,1+c]))@R[0]
        ix=d<.14
        R[0,ix]-=V[f][i,c]+dy[ix]@B[:,c]
        R[0,small]=A[0,small,c]-rem[small]@B[:,c]+.5*np.einsum('ni,inm->nm',q[small],T[1:3,small]-G[:,None,c])
        R[1:3,ix]-=B[:,None,c]
        W.append((R*H[:,:,None]).reshape(-1,m))
    if f==0:F[:len(z),3]-=np.sqrt(w/d)
    L=[operate(D[:,:,:,c],Z[[0,1,f][c]]) for c in range(3)]
    M=[(t*H[:,:,None]).reshape(-1,t.shape[-1]) for t in Z]
    volz=[12*w@T[0] for T in Z] if not f else None
    return dict(M=M,L=L,W=W,F=F,vol=vol,volz=volz,
        transport=[-12*(w*jet[:,1+j])@Z[j][0] for j in (0,1)],jet=np.concatenate([V[f][i],B.reshape(6,m)])*np.sqrt(2 if i else 1))
def factor(G):
    s=1/np.sqrt(G.diagonal())
    H=s[:,None]*G*s
    try:
        C=la.cho_factor(H)
    except la.LinAlgError:
        log('regularization',len(G),la.eigvalsh(H,subset_by_index=(0,0)))
        C=la.cho_factor(H+5e-13*np.eye(len(G)))
    return lambda R:s[:,None]*la.cho_solve(C,s[:,None]*R)
def gram(blocks,key,c,odd):
    ind,counts=layout()
    G=np.zeros((counts[odd],counts[odd]))
    for b,I in zip(blocks,ind[odd]):
        X=b[key][c]
        G[np.ix_(I,I)]+=X.T@X
    return G
def face(f,cache,n,m0,jet,training=None,probes=None):
    z,w=quadrature(n,m0)
    if training is not None:
        fields=[v@probes for v in training]
        R=[]
        for i,g in enumerate(np.split(np.arange(len(z)),[len(z)//5,3*len(z)//5])):
            R.append(block(f,i,z[g],w[g],jet[g],cache,(probes,fields)))
            log('audit',f,i)
        return dict(zip(['I','G','volume'],map(sum,zip(*R))),fields=fields)
    blocks=[]
    for i,g in enumerate(np.split(np.arange(len(z)),[len(z)//5,3*len(z)//5])):
        blocks.append(block(f,i,z[g],w[g],jet[g],cache))
        log(f,i,'jets')
    ind,counts=layout()
    A=np.eye(m)
    G=sum((b['jet']@A).T@(b['jet']@A) for b in blocks)
    # Material minimum on the planar trial subspaces.
    fields=[]
    Y=[b['F']@A for b in blocks]
    volume=sum(b['vol'] for b in blocks)@A
    for c,odd in enumerate([0,1,f]):
        ids0=planar_ids(odd) if c<2 else np.arange(counts[odd])
        work=[]
        K=np.zeros((len(ids0),len(ids0)))
        for b,I,U in zip(blocks,ind[odd],Y):
            _,j,h=np.intersect1d(I,ids0,return_indices=True)
            Z=b['M'][odd][:,j] if c<2 else b['L'][2]
            K[np.ix_(h,h)]+=Z.T@Z
            work.append((Z,h,b['W'][c] if c<2 else U))
        solve=factor(K)
        tmp=np.zeros((len(ids0),m))
        for _ in range(5 if c==2 else 1):
            RHS=np.zeros_like(tmp)
            for Z,h,Y0 in work:
                RHS[h]+=Z.T@(Y0+Z@tmp[h])
            tmp-=solve(RHS)
        X=np.zeros((counts[odd],m))
        X[ids0]=tmp
        fields.append(X)
        if c==2:
            cross=np.zeros((counts[odd],A.shape[1]))
            volz=np.zeros(counts[odd])
        for b,I,U in zip(blocks,ind[odd],Y):
            j=np.flatnonzero((X[I]!=0).any(axis=1)) if c<2 else slice(None)
            U+=b['L'][c][:,j]@X[I[j]]
            H=b['M'][odd][:,j]
            R=b['W'][c]@A+H@X[I[j]]
            G+=R.T@R
            if c==2:
                cross[I]+=H.T@R
                if not f:volz[I]+=b['volz'][f]

        log('lift',f,c)
    if not f:
        volume+=volz@fields[2]
        for c in range(2):
            for b,I in zip(blocks,ind[c]):
                volume+=b['transport'][c]@fields[c][I]
    result=dict(fields=fields,Y=Y,G=G,volume=volume,I=sum(U.T@U for U in Y))
    R=la.cholesky(K+1e-11*np.diag(K.diagonal()))
    inv=la.solve_triangular(R,np.eye(len(R)))
    test=0
    for b,I in zip(blocks,ind[f]):
        R0=b['L'][2]@inv[I]
        test+=R0.T@R0
    # Recover independent rectangular directions, pruning unresolved overlaps.
    d,W=la.eigh(test)
    keep=d>1.e-5
    inv=inv@(W[:,keep]/np.sqrt(d[keep]))
    log('bulk directions kept',len(d),sum(keep))
    result.update(inv=inv,H=inv.T@gram(blocks,'M',f,f)@inv,cross=inv.T@cross,volz=volz@inv)
    return result
spacing=.30
ng=11
degree=49
na=20
rim=5

def arclength(cache,k):
    # integrate speed with the exact chart parameter (QD chord corrections).
    from scipy.interpolate import make_interp_spline
    from scipy.integrate import cumulative_simpson
    x=np.linspace(-26,26,10401)
    t=expit(x); r=t*expit(-x)
    h='1b' if k=='48' else k
    tab=make_interp_spline(np.linspace(-36,36,721),cache[h]/(expit(np.linspace(-36,36,721))*expit(-np.linspace(-36,36,721)))[:,None],k=7)
    uv=cache['ends'+h][1]-cache['ends'+h][0]+(1-2*t[:,None])*tab(x)+tab(x,1)
    grad=make_interp_spline(np.linspace(-36,36,721),cache['p'+h],k=7)(x)
    speed=np.sqrt((uv**2).sum(1)+(uv*grad).sum(1)**2)
    s=cumulative_simpson(r*speed,x=x,initial=0)+r[0]*speed[0]
    L=s[-1]+r[-1]*speed[-1]
    return (2 if k=='12' else 1)*L,make_interp_spline(s/L,t,k=5)
def conormal(f,tau,pv):
    tau=tau/la.norm(tau,axis=1)[:,None]
    n=(1-2*f)*np.c_[-tau[:,1],tau[:,0]]
    # F1 positive reference orientation is reversed by the planar chart
    W=np.sqrt(1+(pv*pv).sum(1))
    nt=np.c_[-pv,np.ones(len(pv))]/W[:,None]
    pt,pn=(pv*tau).sum(1),(pv*n).sum(1)
    u=(n-(pn*pt/(1+pt*pt))[:,None]*tau)/np.sqrt(1+pn*pn/(1+pt*pt))[:,None]
    return u,nt
def edge(f,i,t,face,cache,A):
    # t in [0,1] is the P4 parameter; e12 uses positive half only
    key=branch(f,i)
    tab=p.spline(np.linspace(-36,36,721),cache['p'+key],k=7)
    r=(1-t)/2 if key=='12' else (1-t if key=='1b' else t)
    v=vertices[i+1]-vertices[i]
    z=vertices[i]+r*v
    y=geom(f,z,cache)
    X,j=invmap(y)
    tangent=np.array([v.real,v.imag])@y[1:3].transpose(1,0,2)
    pv=tab(np.clip(np.log(t/(1-t)),-36,36))
    if key in ('1a','1b','48'):
        pv+=weld(cache).delta(f,*y[0].T)[:,1:3]
    u,nt=conormal(f,tangent,pv)
    h=globaljet(f,z)
    H=np.einsum('nj,jncm->ncm',np.einsum('ni,inj->nj',u,X[1:3,:,1:3]),h[1:3])
    fields=face['fields']
    ri='inv' in face
    count=face['inv'].shape[1] if ri else 0
    Y=np.zeros((len(t),A.shape[1]))
    C=np.zeros((len(t),count))
    ind,counts=layout()
    P=poly(z)
    for c,odd in enumerate([0,1,f]):
        s=np.einsum('ni,inj->nj',u,X[1:3,:,1:3])
        B=np.einsum('ni,inm->nm',s,P[odd][1:3])
        Y+=nt[:,c,None]*(H[:,c]@A+B@fields[c][:B.shape[1]])
        if c==2 and ri:C+=nt[:,c,None]*(B@face['inv'][:B.shape[1]])
    for site in (i,i+1):
        ix=(r<=.5 if site==i else r>.5)
        if not np.any(ix):continue
        U,Z=cap(f,site,z[ix],X[:,ix])
        for c,odd in enumerate([0,1,f]):
            R=Z[0 if site else odd]
            B=np.einsum('ni,inm->nm',u[ix],R[1:3])
            ids0=ind[odd][site][-B.shape[1]:]
            L=np.einsum('ni,inm->nm',u[ix],U[1:3,:,c])
            Y[ix]+=nt[ix,c,None]*(L@A+B@fields[c][ids0])
            if c==2 and ri:C[ix]+=nt[ix,c,None]*(B@face['inv'][ids0])
    ends=[]
    for k in ([2] if i==2 else ([i+1,i] if key=='1b' else [i,i+1])):
        J,G=tip(f,k,cache)
        slope=np.array([v.real,v.imag])@la.inv(J)
        sg=1 if k==2 and i==2 else (1 if k==i+1 else -1)*(-1 if key=='1b' else 1)
        b=np.array([28.,31.,34.])
        coeff=la.solve(np.stack([np.ones(3),np.exp(-(nu-1)*(b-28)),np.exp(-(b-28))]),np.array([1.,0,0]))
        ue,ne=conormal(f,slope[None,:],(coeff@tab(b*sg))[None,:])
        ends.append(np.einsum('i,ij,jkm,k->m',ue[0],J,G,ne[0]))
    return Y,np.array(ends),C
def fftgrid(N,shift=0):
    p.N=N;p.step=48/N;p.x=(np.arange(-N//2,N//2)+shift)*p.step
    p.freq=2*np.pi*p.fftfreq(N,p.step)
    p.window=p.stepdown(abs(p.x),15,20)[:,None]
def boundary(faces,cache,arcs,A,proj=None):
    training=proj is None
    counts=[v['inv'].shape[1] if training else 0 for v in faces]
    x=p.x.clip(-20.,20.)
    s=expit(x)
    T=[];ends=[]
    Crows=[]
    for k,name in enumerate(p.names):
        L,inv=arcs[name]
        t=inv(abs(2*s-1) if k==0 else s).clip(1e-14,1-1e-14)
        pieces=([(0,2,[1.])] if k==0 else [(1,0,[1.])] if k==1 else
                [(0,1,p.P[:,0]),(1,1,p.P[:,1]),(0,0,-p.P[:,2])])
        dim=2 if k==2 else 1
        M=np.zeros((dim,p.N,A.shape[1]))
        F=np.zeros((dim,p.N,sum(counts)))
        end=np.zeros((dim,1 if not k else 2,m))
        for f,i,weights in pieces:
            Y,B,C=edge(f,i,t,faces[f],cache,A)
            for j,a in enumerate(weights):
                M[j]+=a*Y
                end[j]+=a*B
                F[j,:,sum(counts[:f]):sum(counts[:f+1])]+=a*C
        ends.extend(end.transpose(1,0,2).reshape(-1,m))
        for j in range(dim):
            U=M[j]-(end[j,0]@A+s[:,None]*((end[j,-1]-end[j,0])@A))
            def four(V):
                return p.fourier(V*(np.sqrt(p.step/(L*s*(1-s)))[:,None]*p.window),1.5)
            T.append(four(U))
            if training:Crows.append(four(F[j]))
    ends=np.array(ends)
    if training:
        proj=[]; stats=[]
        for idx,rank in [([1],1),([0,2,3,4],3),([5,6],1)]:
            # Unit P4 inward slopes from the leading polynomial coefficients
            D=np.zeros((m,7))
            for j,e in enumerate(['12','24','48']):
                for c,(l,_,_) in enumerate(ids[e]):
                    if e=='12':D[l[0],0]=2
                    else:
                        for h in (0,1):
                            a=(1+h if j==1 else 3+c+2*h)
                            D[l[0],a]=.5
                            D[l[1],a]=h-.5
            u,sv,_=la.svd(ends[idx]@D,full_matrices=False)
            proj.append(u[:,:rank].T@np.eye(7)[idx])
            stats.append(sv.tolist())
        proj=np.vstack(proj)
        log('endpoint checks',stats)
    T.extend([proj@ends@A,faces[0]['volume'][None,:]])
    if training:
        Crows.append(np.zeros((6,sum(counts))))
        Crows[-1][-1,:counts[0]]=faces[0]['volz']
    return np.vstack(T),np.vstack(Crows) if training else None,proj
def targets(arcs):
    lens=np.array([arcs[k][0] for k in ['12','24','48','48']])
    U=p.special(lens,.001)[:,:11]
    names=['A_b','A_2','A_a','U_return','U_axis','6d','24k_1','24k_2','24k_3','16i','volume']
    cols=[U]
    for j in range(4):
        for k in range(1,9 if j==0 else 8):
            w=.65*k
            # Smooth Gaussian panel cosines in the physical (pre-Bessel) logit chart
            B=np.zeros((4*p.N+6,1))
            h=np.exp(-.5*(p.x/1.3)**2)*np.cos(w*p.x)
            B[j*p.N:(j+1)*p.N]=p.fourier(h[:,None],1.5)
            cols.append(B/la.norm(B))
            names.append(['12','24','48_1','48_2'][j]+'-cos'+str(k))
    return np.hstack(cols),names
def fetch(a,n,f):
    return p.unpack({'v':a['face%d-%d'%(n,f)]})['v']
def build(a):
    setup()
    n,q=rules[0]
    cache=p.unpack(a['edgecache'])
    arcs={k:arclength(cache,k) for k in p.names}
    log('arc lengths',[v[0] for v in arcs.values()])
    faces=[face(f,cache,n,q,fetch(a,n,f)) for f in (0,1)]
    I,G=[sum(v[k] for v in faces) for k in ('I','G')]
    G[3,3]+=1
    fftgrid(1536)
    T,C,proj=boundary(faces,cache,arcs,np.eye(m))
    U,names=targets(arcs)
    log('shapes',T.shape,C.shape)
    return dict(cache=cache,arcs=arcs,faces=faces,I=I,G=G,T=T,C=C,proj=proj,U=U,names=names)
def coupled(s,cut=None,span=None):
    T,G,C=[s[k] for k in 'TGC']
    H=la.block_diag(*[v['H'] for v in s['faces']])
    cross=np.vstack([v['cross'] for v in s['faces']])
    R=la.inv(la.cholesky(G))
    if span is not None:
        R=span@la.inv(la.cholesky(span.T@G@span))
    if cut is not None:
        d,W=la.eigh(R.T@s['I']@R)
        R=R@W[:,d<cut**2]
    U,S,B=la.svd(T@R,full_matrices=False)
    L=B.T/S
    Y=-L@(U.T@C)
    W=cross@R
    J=H+Y.T@Y+W@Y+Y.T@W.T
    F=(Y.T+W)@L
    A=np.block([[J,F],[F.T,L.T@L]])
    # Extremal eigenpair by symmetric Krylov iteration
    from scipy.sparse.linalg import eigsh
    def eig(A):return float(np.sqrt(eigsh(A,k=1,which='LA',return_eigenvectors=False,tol=1e-10,v0=np.ones(len(A)))[0]))
    bad=R@B[-1]
    return dict(T_inverse=1/S[-1],coupled_inverse=eig(A),D_inverse=eig(H),
                worst_T_mode_interior=float(np.sqrt(abs(bad@s['I']@bad))),
                reduced_dim=len(S),bulk_dim=len(H),projected_CD=eig((U.T@C)@(U.T@C).T))
k_est=next(v['singular_values_K'][0] for v in raw['fine']['sweep']
           if [v['R'],v['mass']]==raw['fine']['selection'])
def metrics(I,A,G):
    def norm(X):return float(np.sqrt(max(0.,la.eigvalsh(X)[-1])))
    g,h=norm(I),norm(A)
    return dict(int_gram_norm=g,lower_gram_norm=h,HV_3p5=3.5*(h+42.2*g),
                HV_P4A_K=k_est*(h+42.2*g),weighted_I=42.2*np.sqrt(max(np.diag(I))),
                max_I=np.sqrt(max(np.diag(I))),max_A=np.sqrt(max(np.diag(A))),
                max_mat=np.sqrt(max(np.diag(G))))
def audit(a,s,X):
    n,r=rules[1]
    faces=[face(f,s['cache'],n,r,fetch(a,n,f),s['faces'][f]['fields'],X) for f in (0,1)]
    fftgrid(3072,.5)
    T,_,_=boundary(faces,s['cache'],s['arcs'],X,s['proj'])
    U,names=targets(s['arcs'])
    Y=T.copy()
    j=T.shape[1]-1
    Y[:,:j]-=np.tile(U,(1,j//U.shape[1]))
    I,G=[sum(v[k] for v in faces) for k in ('I','G')]
    G+=np.outer(X[3],X[3])
    return I,Y.T@Y,G

from functools import lru_cache
@lru_cache(None)
def recurrence(order):
    # Block three-term recurrence in an L²-orthonormal pentagon basis.
    r,w=p.quad(np.array([0.,1.]),order+2)
    z=np.hstack([((vertices[i]+r*(vertices[(i+1)%5]-vertices[i]))*r[:,None]).ravel() for i in range(5)])
    weight=np.tile(np.outer(w*r,w).ravel(),5)
    x,y=z.real,z.imag
    q=[np.sqrt(weight[:,None]/weight.sum()),np.empty((len(z),0))]
    prev=[np.empty((len(z),0))]*2
    mats=[]
    for n in range(1,order+1):
        nxt=[];step=[]
        for k in range(2):
            H=np.column_stack([x[:,None]*q[k],y[:,None]*q[1-k]])
            Q=np.column_stack([q[k],prev[k]])
            W=Q.T@H
            A=H-Q@W
            rank=(n-k)//2+1
            u,s,b=la.svd(A,full_matrices=False)
            nxt.append(u[:,:rank])
            a=b[:rank].T/s[:rank]
            step.append(np.vstack([a,-W@a]))
        mats.append(step)
        prev,q=q,nxt
    return mats
def poly(z):
    d,_=ref(z)
    h=mul(mul(d[0],d[1]),mul(d[2],mul(d[3],d[4])))
    q=[h[:,:,None],np.empty((10,len(z),0))]
    prev=[np.empty((10,len(z),0))]*2
    U=[[q[0]],[]]
    for step in recurrence(degree):
        nxt=[]
        for k,a in enumerate(step):
            X=z.real[None,:,None]*q[k]
            Y=z.imag[None,:,None]*q[1-k]
            for j,(l,b) in enumerate(pairs):
                if l:X[j]+=q[k][pairs.index((l-1,b))]
                if b:Y[j]+=q[1-k][pairs.index((l,b-1))]
            t=np.concatenate([X,Y,q[k],prev[k]],axis=2)
            w=(t.reshape(-1,len(a))@a).reshape(10,len(z),-1)
            nxt.append(w)
            U[k].append(w)
        prev,q=q,nxt
    return [np.concatenate(v,axis=2) for v in U]
pd=9
pa=0
def planar_ids(odd):
    idx,counts=layout()
    ix=list(range(sum((pd-j)//2+1 for j in range(odd,pd+1))))
    for i in range(3):
        width=na if i else len(range(odd,na,2))
        keep=pa if i else len(range(odd,pa,2))
        ix.extend(idx[odd][i][-nr*width:].reshape(nr,width)[:,:keep].ravel())
    return np.array(ix,int)

class SharedSolve:
    """All columns in this trial space use one scaled reduced Cholesky LS solve."""
    def __init__(self,s,weight):
        self.faces=s['faces']
        self.R=la.inv(la.cholesky(s['G']))
        self.T=s['T']@self.R
        self.chol=la.cho_factor(self.T.T@self.T+weight**2*(self.R.T@s['I']@self.R))
    def solve(self,U):
        return self.R@la.cho_solve(self.chol,self.T.T@U)
    def full(self,U):
        q=self.solve(U)
        return q,[[L@q for L in face['fields']] for face in self.faces]

def fit_gram(s,X):
    E=s['T']@X-s['U']
    # Form with the rectangular rows to retain small column residuals.
    D=[B@X for f in s['faces'] for B in f['Y']]
    return sum(W.T@W for W in D),E.T@E,X.T@s['G']@X
def record(grams,s):
    I,A,G=grams
    R=la.inv(la.cholesky(s['U'].T@s['U']))
    def entry(k):
        return dict(rho_I=float(np.sqrt(I[k,k])),rho_A=float(np.sqrt(A[k,k])),
                    material=float(np.sqrt(G[k,k])))
    return dict(summary=metrics(I,A,G),columns=[entry(k) for k in range(len(I))],
                orthonormalized=metrics(*[R.T@Y@R for Y in grams]),
                special_11=metrics(*[Y[:11,:11] for Y in grams]),
                G_int=I.tolist(),G_lower=A.tolist(),G_material=G.tolist())
def benchmark(s,weights):
    U=s['U']
    out={};X={}
    for w in weights:
        t=clock()
        fac=SharedSolve(s,w)
        setup_time=clock()-t
        X[w]=fac.solve(U)
        d=record(fit_gram(s,X[w]),s)
        out[w]=dict(setup=setup_time,summary=d['summary'])
        log('weight',w,d['summary'])
    return X,out
def timings(s,w):
    U=s['U']
    f=SharedSolve(s,w)
    f.full(U)
    times=[]
    for j in range(U.shape[1]):
        t=clock()
        for _ in range(5):f.full(U[:,j])
        times.append((clock()-t)*200)
    t=clock()
    for _ in range(8):f.full(U)
    cost=(clock()-t)/8
    return times,cost
def save(a,s,X,trials,checks,chosen,inv,elapsed):
    w=chosen
    ms,cost=timings(s,w)
    training=record(fit_gram(s,X[w]),s)
    audit0=record(checks[w],s)
    rows=[dict(name=k,solve_ms=t,pressure=float(z),training=b,independent=c)
            for k,t,z,b,c in zip(s['names'],ms,X[w][3],training.pop('columns'),audit0.pop('columns'))]
    diagnostics=dict(status='[MEASURED] finite quadrature, sampled geometry, no enclosure',
        certificate_sha256=raw['certificate_sha256'],K_P4A=k_est,theta=nu,root_n=2*nu-1,
        arc_lengths=[v[0] for v in s['arcs'].values()],
        shape=dict(radial=nr,degree=degree,angles=na,rim=rim,frequency=ng,planar_degree=pd,
                   planar_angles=pa,radial_spacing=spacing,unknowns=m,
                   bulk_rules=rules,half_nodes=[len(quadrature(*r)[0]) for r in rules],
                   FFT=[1536,3072],window=[15,20],independent_shift=.5),
        projected_sections=inv,weight=w,weight_sweep=trials,
        independent_weights={v:metrics(*g) for v,g in checks.items()},
        columns=rows,target_gram=(s['U'].T@s['U']).tolist(),training=training,independent=audit0,
        batch_40_seconds=cost,batch_ms_per_rhs=cost*25,median_single_ms=float(np.median(ms)),
        cached_runtime_seconds=elapsed,
        projections=dict(status='[CONDITIONAL] fixed factor, linear batch time, solve only',
                 solve_seconds={n:n*cost/40 for n in [50,200,500]}))
    diagnostics.update({k:a[k] for k in ['edgecache']+['face%d-%d'%(n,f) for n,r in rules for f in (0,1)]})
    result.write_text(json.dumps(diagnostics,indent=2,allow_nan=False)+'\n')
    log('audit',audit0['summary'],audit0['orthonormalized'])
    log('cost',cost,elapsed)
    for r in rows:
        d=r['independent']
        print('%s %.4g %.4g %.4g %.3f'%(r['name'],d['rho_I'],d['rho_A'],d['material'],r['solve_ms']))

def weld_inputs():
    import exact_smooth_center as ec
    S=ec.S
    c=center()
    mp=ec.mp
    tt=[mp.mpf(1)/(1+mp.exp(-float(x))) for x in np.linspace(-25,25,1001)]
    g=c.eval_skeleton_gamma0_mp(tt)
    out={}
    for k in ['1a','1b','48']:
        f=int(k=='48')
        us,vs,hs=zip(*[(S.proj_F2_mp(x) if f else S.proj_F1_mp(S.apply_c3_mp(x) if k=='1a' else x)) for x in g['Gam48']])
        h,=c.ans.eval_h_vals_mp(c.ans.ctx,f,c.c_packs[f],us,vs,K=0,n_threads=8)
        out['phi'+k]=np.array(sorted([(u,H-a) for u,H,a in zip(us,hs,h)]),float)
    v=[c.v22*t for t in tt]
    h,=c.ans.eval_h_vals_mp(c.ans.ctx,1,c.c_packs[1],[mp.mpf(0)]*len(v),v,K=0,n_threads=8)
    out['phi8']=np.array(list(zip(v,h)),float)
    return out
def merge_weld(inputs):
    a=json.loads(result.read_text())
    a['edgecache'].update(p.packed(inputs))
    result.write_text(json.dumps(a))

def weld(cache):
    import exact_smooth_center as ec
    class Cached(ec.SmoothCenter):
        def __init__(self):
            self.u10_f,self.u11_f,self.u12_f=endpts(0)[:3,0]
            self.v11_f,self.v12_f=endpts(0)[1:3,1]
            self.u21_f,self.v21_f=endpts(1)[1]
            self.v22_f=endpts(1)[2,1]
            self.w8=.08
            self.interp={}
            for k in ['1a','1b','48','8']:
                x,y=cache['phi'+k].T
                self.interp[k]=p.spline(x,y,k=7)
        def profiles(self,f,u):
            v=np.zeros((len(u),4))
            for k,l,r,_,_ in self.branches(f):
                ix=(l<u)&(u<r)
                curve=self.interp['48' if f else k]
                for j in range(4):v[ix,j]=curve(u[ix],j)
            return v
        def eval_base_jet_k3_f64(self,f,u,v):
            jet=np.zeros((len(v),10))
            for j,i in enumerate([0,2,5,9]):
                jet[:,i]=self.interp['8'](abs(v),j)*np.sign(v)**(1+j)
            return jet
    return Cached()

def main():
    if '--weld' in sys.argv:
        merge_weld(weld_inputs())
        return
    a=json.loads(result.read_text())
    s=build(a)
    X,trials=benchmark(s,[.25,1.,3.,5.,8.,12.,20.,42.2])
    inv={}
    for cut in [None,1.e-4,1.e-5]:
        inv[str(cut)]=coupled(s,cut)
        log('projected inverse',cut,inv[str(cut)])
    inv['benchmark_span']=coupled(s,span=X[42.2])
    compare=[42.2,12.]
    blocksize=s['U'].shape[1]
    R=la.inv(la.cholesky(s['G']))
    worst=R@la.svd(s['T']@R,full_matrices=False)[2][-1]
    Y=audit(a,s,np.column_stack([X[v] for v in compare]+[worst]))
    inv['None']['worst_independent_norms']=dict(zip(['rho_I','rho_A','material'],
                                                   [np.sqrt(M[-1,-1]) for M in Y]))
    checks={}
    for j,w in enumerate(compare):
        ind=slice(j*blocksize,(j+1)*blocksize)
        checks[w]=[M[ind,ind] for M in Y]
        log('independent',w,metrics(*checks[w]))
    save(a,s,X,trials,checks,compare[0],inv,clock()-p.start)
if __name__=='__main__':main()
