"""C2, projector and tail certificates. Python -B, see c2_projector_tails_report.md."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import sys
import time

assert __debug__
if not __debug__:
    raise RuntimeError('verification requires assertions')
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
DESIGN = HERE/'c2_trial_design.npz'
CERT = HERE/'c2_projector_tails_cert.json'
START = time.monotonic()


def propose():
    """One-time offline proposal. No part of the verification trusts this solve."""
    import numpy as np
    import proto_p8a_exact_797_solver as p8
    a, old = p8.a, p8.old
    a.edge = old.fast_edge
    old.groups = p8.groups
    old.setup()
    a.degree = 46
    p8.freeze_charts()
    U, _ = p8.frame(360)
    k, w, Q, A = p8.fiber_samples(384, U)
    old.k, old.w = k, w
    y, h = p8.roots_legendre(224)
    B = np.exp(1j*2.75*(1+y[:, None])*k)*np.sqrt(2.75*h[:, None]*w)
    _, s, V = p8.la.svd(np.vstack([B.real, B.imag])@A, full_matrices=False)
    j = int(sum(s**2 > 1e-12))
    M, H, *_ = old.refine(A@V[:j].T, A@V[j:].T)
    assert M.shape[1] == 50 and H.shape[1] == 63
    frame = Q.T@np.c_[M, H]
    comp = p8.la.qr(frame, mode='full')[0][:, 113:]
    p8.init_seed(H)
    trained = old.train(M)
    corr = {}
    # P8-A comparison assumes an extra rotation which is intentionally absent.
    p8.compare = lambda *args: dict(combined=None, deep=None, annulus=None)
    p8.audit(0, M, H, trained, corr)
    fs, proj, X, _, _ = trained
    assert X.shape == (1450, 356)
    rows = dict(frame=frame, complement=comp, axes=proj, radial=a.RC, trace=X)
    for f in range(2):
        for c, b in enumerate(fs[f]['fields']):
            t = b@X
            if c < 2:
                n = len(a.planar_ids(c))
                assert not np.any(t[n:])
                t = t[:n]
            rows[f'field_{f}_{c}'] = t
        for i in range(3):
            rows[f'bubble_{f}_{i}'] = corr[f, i]
    for j, step in enumerate(a.recurrence(46), 1):
        for k, t in enumerate(step):
            rows[f'poly_{j}_{k}'] = t
    for i, (key, value) in enumerate(a.ids.items()):
        rows['ids_'+key] = np.array([np.concatenate([l, s, t, old.extra[s[0]], old.extra[t[0]]])
                                     for l, s, t in value], dtype='<i4')
    for key, t in list(rows.items()):
        assert np.all(np.isfinite(t))
        if t.dtype.kind == 'f':
            rows[key] = np.ascontiguousarray(t, dtype='<f8').view('<u8')
    rows['schema'] = np.frombuffer(json.dumps(dict(
        version=1, dyadics='IEEE754 binary64 finite bits as little-endian uint64',
        order=['12','Re24','Re48_1','Re48_2','Im24','Im48_1','Im48_2'],
        split=[50, 6, 63], stieltjes='p7a_slepian_budget.json#stieltjes',
        radial='P5A raw, spacing .164, rim 5', angular=20, degree=46,
        packet=['3.2','.155',119,'.23','.17','.5'],
        deep='P6A Hermite + P5B E, log quintic .01:.03',
        bubble=['.015','.2','.195',51,'.26',14,4],
        volume='12 int_F1(z-p.w) - e355',
    ), sort_keys=True).encode(), dtype=np.uint8)
    np.savez_compressed(DESIGN, **dict(sorted(rows.items())))


if __name__ == '__main__' and sys.argv[1:] == ['--propose']:
    if DESIGN.exists():
        raise RuntimeError('The trial is frozen. Proposal generation never overwrites the archive.')
    propose()
    sys.exit()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def stage_one():
    """Floating diagnostics. Never used as enclosures by the Arb backend."""
    import numpy as np
    import scipy.linalg as la
    import proto_p8a_exact_797_solver as p8
    a,b,old,p = p8.a,p8.b,p8.old,p8.p
    log = old.log
    old.setup()
    a.degree = 46
    p8.freeze_charts()
    archive = np.load(DESIGN,allow_pickle=False)
    d = {key:archive[key].view('<f8') for key in archive.files if archive[key].dtype==np.uint64}
    a.RC = d['radial']
    a.recurrence = lambda n:[[d[f'poly_{j}_{i}'] for i in (0,1)] for j in range(1,n+1)]
    X = d['trace']
    early = '--early' in sys.argv
    R0,R1 = (12,15) if early else (15,20)
    assert not (early and '--freeze-stage1' in sys.argv)
    k,w,Q,T = p8.fiber_samples(448,d['frame'])
    old.k,old.w = k,w
    F = old.spectra(T)
    log('frame',la.norm(T.T@T-np.eye(113)))
    def spectral(A):
        return float(la.eigvalsh(A,subset_by_index=[len(A)-1]*2)[0]**.5)
    fs = []
    for f in (0,1):
        fs.append(dict(fields=[]))
        for c,odd in enumerate([0,1,f]):
            field = d[f'field_{f}_{c}']
            if c<2:
                field = np.pad(field,[(0,a.layout()[1][odd]-len(field)),(0,0)])
            fs[-1]['fields'].append(field)
    def conormals(f,i,site):
        J,G = a.tip(f,site,b.cache)
        edge = a.vertices[i+1]-a.vertices[i]
        tau = np.array([edge.real,edge.imag])@la.inv(J)
        key = a.branch(f,i)
        side = ((i!=site)^(key=='1b')) if key!='12' else True
        pv = b.cache['p'+key][-1 if side else 0]
        u,N = a.conormal(f,tau[None],pv[None])
        grad = np.einsum('ij,jck,kl->icl',J,G,X,optimize=True)
        return np.einsum('j,jcl->cl',u[0],grad),grad,N[0]
    def snap(t):
        y = np.clip(t,0,1)
        return y**4*(35+y*(-84+y*(70-20*y)))
    def cone(site):
        ids=b.rows[site]
        z=1.5+1j*k
        c,E=la.eigh(p.capmatrix(site))
        off=(np.sin(z*a.alpha)/z)[:,None]/(np.cos(z*a.alpha)[:,None]-c)
        B=(E*off[:,None,:])@E.T
        result=np.zeros((len(k),len(ids),7,113),complex)
        for j,r in enumerate(ids):
            L=B[:,:,j]*np.exp(-1j*k[:,None]*np.log(b.L[r]))
            result[:,:,r]=L[:,:,None]*F[:,None]
            if r:
                right = site=='U' or (site=='A' and r==1)
                result[:,:,r+3]=(-1j if right else 1j)*result[:,:,r]
        return result
    cones={site:cone(site) for site in b.rows}
    coords=np.concatenate([np.arange(113*i,113*i+50) for i in range(7)]+
                          [np.arange(113*i+50,113*i+113) for i in range(7)])
    def blocked(A):
        return np.insert(A.reshape(*A.shape[:-2],791)[...,coords],[350]*6,0.,axis=-1)
    def edge_test(h):
        x=np.arange(-32+.5*h,32,h)
        s=a.expit(x)
        Y=np.exp(1j*x[:,None]*k)@F
        G=[]
        for j,key in enumerate(p.names):
            L,inv=b.arcs[key]
            s0=a.expit(x.clip(-20,20))
            t=inv(abs(2*s0-1) if not j else s0).clip(1e-15,1-1e-15)
            pieces=([(0,2,[1.])] if j==0 else [(1,0,[1.])] if j==1 else
                    [(0,1,p.P[:,0]),(1,1,p.P[:,1]),(0,0,-p.P[:,2])])
            n=len(pieces[0][2])
            raw=np.zeros((n,len(x),356))
            affine=np.zeros_like(raw)
            endpoints=np.zeros((n,2,356))
            u=np.log(L)-abs(x)
            far=snap((-u-R0)/(R1-R0))
            near=np.flatnonzero(far<1)
            for f,i,weights in pieces:
                B,ends,_=old.fast_edge(f,i,t[near],fs[f],b.cache,X)
                branch=a.branch(f,i)
                N=np.c_[-p.spline(np.linspace(-36,36,721),b.cache['p'+branch],k=7)(
                    np.log(t/(1-t))),np.ones(len(t))]
                N/=la.norm(N,axis=1)[:,None]
                for g,wt in enumerate(weights):
                    raw[g,near]+=wt*B
                    endpoints[g]+=wt*ends@X
                    for side in range(2):
                        site=i+int((side==1)^(branch=='1b')) if j else i
                        D,grad,n0=conormals(f,i,site)
                        ix=x>=0 if side else x<0
                        affine[g,ix]+=wt*((N[ix]-n0)@D)*np.exp((a.nu-1)*np.minimum(0,20-abs(x[ix])))[:,None]
            U=endpoints[:,0,None]+s[None,:,None]*(endpoints[:,1,None]-endpoints[:,0,None])
            affine+=np.where((x>=0)[None,:,None],endpoints[:,1,None],endpoints[:,0,None])-U
            denom=np.sqrt(L*s*a.expit(-x))
            for q in range(n):
                g=j+q
                y=np.zeros((len(x),7,113))
                y[:,g]=Y.real
                if g:y[:,g+3]=-Y.imag
                target=blocked(y)
                error=np.zeros_like(target)
                error[:,:356]=((1-far[:,None])*(raw[q]-U[q])/denom[:,None]
                                +far[:,None]*affine[q]/denom[:,None]-target[:,:356])
                power=(1+np.exp(-abs(x)))**3
                error[:,:356]+=far[:,None]*power[:,None]*target[:,:356]
                z0=np.clip((np.log(.03)-u)/np.log(3),0,1)
                mask=z0**3*(10-15*z0+6*z0*z0)
                error[:,356:]=(mask*power-1)[:,None]*target[:,356:]
                G.append(error)
        return x,G
    x,edge=edge_test(1/32)
    log('direct edge l2',spectral(sum(U.T@U for U in edge)/32))
    for sub in [slice(0,350),slice(350,356),slice(356,None)]:
        log('edge l2',sub,spectral(sum(U[:,sub].T@U[:,sub] for U in edge)/32))
    def incident(f,i,h):
        e=(i-h)%5
        key=a.branch(f,e)
        inc=a.edgeinfo(f,e)
        if not inc:return
        idx=(2 if key in ['1b','1a','48'] else int(key=='24'))
        loc=b.rows[b.sites[f][i]].index(idx)
        ray=a.vertices[(i+1-2*h)%5]-a.vertices[i]
        speed=la.norm(np.array([ray.real,ray.imag])@b.metrics[f,i][0])
        # limiting signed normals on the three copies
        proj={'1b':p.P[:,0],'48':p.P[:,1],'1a':-p.P[:,2]}.get(key,[1.])
        if i==0 and f and h:proj=[-1.]
        return inc,speed,loc,proj
    def normal(f,i):
        e=i if a.branch(f,i)!='8' else i-1
        key=a.branch(f,e)
        side=((i!=e)^(key=='1b')) if key!='12' else True
        N=np.r_[-b.cache['p'+key][-1 if side else 0],1.]
        return N/la.norm(N)
    def mode(f,i,u):
        # First angular sine projection of the normal gap, frozen sector.
        nu=a.nu
        N=normal(f,i)
        direction=b.metrics[f,i][0]
        z=1.5+1j*k
        H=cones[b.sites[f][i]]
        m,n=len(u),40
        t,w=p8.roots_legendre(n)
        theta=(t+1)*a.alpha/2
        wt=w*a.alpha/2*np.sin(nu*theta)
        rays=np.c_[np.cos(theta),np.sin(theta)]@la.inv(direction)
        radius=la.norm(rays,axis=1)
        angle=np.angle((rays@[1,1j])*(-np.exp(-2j*np.pi*i/5)))
        T=a.angular(angle)[0]
        ti=u[:,None]+np.log(2*radius)
        R=(a.radii(ti.ravel())[0]@a.RC).reshape(m,n,-1)*np.exp(-1.5*u[:,None,None])
        def polar(phi):
            return ((R.transpose(0,2,1)@(wt[:,None]*phi)).reshape(m,-1))
        ind=a.layout()[0][f][i]
        phi=T[:,2:] if i else T[:,2+f::2]
        D=polar(phi)
        mid=N[2]*(D@d[f'field_{f}_2'][ind[-D.shape[1]:]])
        seed=np.zeros((len(k),7,113),complex)
        for h in (0,1):
            side=incident(f,i,h)
            if not side:continue
            inc,speed,loc,proj=side
            for j,c in enumerate(proj):seed+=c*H[:,loc+j]
            L=polar(T[:,h:h+1])
            v=1.5+1j*old.K
            A=np.exp(1j*(u[:,None]-np.log(speed))*old.K)*(old.GK*nu/(nu**2-v**2))/speed**1.5
            B=np.hstack([A.real,A.imag])@old.trans
            for _,l,r,y in inc:
                ix=r if h else l
                mid+=(N@y)*(L@X[ix]+B@X[old.extra[ix[0]]])
        C=blocked(((np.exp(1j*u[:,None]*k)*(nu/(nu**2-z**2)))@seed.reshape(len(k),-1)).real.reshape(m,7,113))
        return (C[:,:356]-mid)*(2/a.alpha)**.5
    u=np.arange(-25+1/128,-10,1/64)
    gaps={(f,i):mode(f,i,u) for f in range(2) for i in range(3)}
    def obstruction(lo,hi,end):
        t=(-u-lo)/(hi-lo)
        Q=np.polynomial.Polynomial([0,0,0,0,35,-84,70,-20])
        D=-Q.deriv()(t)/(hi-lo)
        D2=Q.deriv(2)(t)/(hi-lo)**2
        a0=1.5-a.nu
        h=np.where((t>0)&(t<1),(2*a.nu*D-D2)*np.exp(a0*u),0.)
        h/=64*((np.exp(-10*2*a0)-np.exp(-end*2*a0))/(2*a0))**.5
        R=np.stack([h@q for q in gaps.values()])
        sv=la.svdvals(R[:,:350])[0]
        return sv,la.svdvals(R)[0],np.max(la.norm(R[:,:350],axis=0)),np.argmax(la.norm(R[:,:350],axis=0))
    for lo,hi in [(12,13),(12,14),(12,15),(12,16),(12,17),(15,20)]:
        log('compact forcing lower, model',lo,hi,obstruction(lo,hi,25),obstruction(lo,hi,32))

    from scipy.interpolate import BSpline
    # Polynomial collocation in angle and local radial differences.
    # This diagnostic uses the tangent sector throughout the annulus.
    def diffmat(t):
        V=t[:,None]-t[None]
        np.fill_diagonal(V,1.)
        W=1/np.prod(V,axis=1)
        D=W[None,:]/W[:,None]/V
        D-=np.diag(D.sum(1))
        return D
    nu=a.nu
    h=1/16
    u=np.arange(-25+h/2,-10,h)
    m=len(u)
    knots=np.r_[[-25.]*5,np.arange(-25,-9.9,.25),[-10.]*5]
    bs=BSpline(knots,np.eye(len(knots)-6)[:,4:-4],5,extrapolate=False)
    B,B1,B2=[bs(u,j) for j in range(3)]
    phi,w0=p8.roots_legendre(28)
    theta=(1+phi)*a.alpha/2
    w0=w0*a.alpha/2
    n=len(theta)
    dt=diffmat(theta)
    dr=np.zeros((m,m))
    width=11
    local=diffmat(u[:width])
    for j in range(m):
        lo=max(0,min(j-width//2,m-width))
        dr[j,lo:lo+width]=local[j-lo]
    def radial(D,U):
        return (D@U.reshape(m,-1)).reshape(U.shape)
    Gm=np.zeros((797,797))
    Gf=np.zeros((356,356))
    frozen={}
    def annulus(f,i,R0,R1):
        N=normal(f,i)
        direction=b.metrics[f,i][0]
        site=b.sites[f][i]
        rays=np.c_[np.cos(theta),np.sin(theta)]@la.inv(direction)
        radius=la.norm(rays,axis=1)
        angle=np.angle((rays@[1,1j])*(-np.exp(-2j*np.pi*i/5)))
        angular=a.angular(angle)[0]
        ti=u[:,None]+np.log(2*radius)
        R=(a.radii(ti.ravel())[0]@a.RC).reshape(m,n,-1)*np.exp(-1.5*u[:,None,None])
        ind=a.layout()[0][f][i]
        poly=angular[:,2:] if i else angular[:,2+f::2]
        W=d[f'field_{f}_2'][ind[-75*poly.shape[1]:]].reshape(75,poly.shape[1],-1)
        M=np.zeros((3,m,n,356))
        for t in range(n):
            M[2,:,t]=R[:,t]@np.einsum('h,ahj->aj',poly[t],W)
        H=np.zeros((m,n,797))
        P=np.zeros((2,m,n,797))
        z=1.5+1j*k
        za=1.5+1j*old.K
        phase=np.exp(1j*u[:,None]*k)
        for side in (0,1):
            info=incident(f,i,side)
            if not info:continue
            inc,speed,loc,proj=info
            phi0=theta if not side else a.alpha-theta
            K0=np.exp(1j*(u[:,None]-np.log(speed))*old.K)*old.GK/(speed**1.5*np.sin(a.alpha*za))
            A0=(K0[:,None]*np.sin((a.alpha-phi0[:,None])*za)).reshape(m*n,-1)
            gauss=(np.hstack([A0.real,A0.imag])@old.trans).reshape(m,n,-1)
            key=p.names[b.rows[site][loc]]
            rec=np.column_stack([row[-1] for row in inc])@b.recover[site,key](np.array([-24.]),0)[0]
            harmonic=phase[:,None]*(np.sin((a.alpha-phi0[:,None])*z)/np.sin(a.alpha*z))
            planar=phase[:,None]*((1-phi0/a.alpha)[:,None]*np.exp(-phi0[:,None]*k))
            for j,(_,left,right,v) in enumerate(inc):
                ix=right if side else left
                V=R@X[ix]*angular[:,side,None]+gauss@X[old.extra[ix[0]]]
                M+=v[:,None,None,None]*V
                amp=cones[site][:,loc+j].reshape(len(k),-1)
                def inv(K):
                    return blocked((K.reshape(m*n,-1)@amp).real.reshape(m,n,7,113))
                H+=proj[j]*inv(harmonic)
                P+=rec[:2,j,None,None,None]*inv(planar)
        t0=(-u-R0)/(R1-R0)
        ramp=np.polynomial.Polynomial([0,0,0,0,35,-84,70,-20])
        chi,dchi,d2chi=[ramp.deriv(j)(t0.clip(0,1))*(-1/(R1-R0))**j for j in range(3)]
        gap=H[:,:,:356]-np.einsum('c,cmnj->mnj',N,M)
        source=(d2chi+3*dchi)[:,None,None]*gap+2*dchi[:,None,None]*radial(dr,gap)
        correction=np.zeros_like(source)
        residual=source.copy()
        modes=range(1+f if not i else 1,9,2 if not i else 1)
        for j in modes:
            s0=np.sin(nu*j*theta)
            rhs=np.einsum('n,mnj->mj',s0*w0*2/a.alpha,source)
            L=B2+3*B1+(2.25-(j*nu)**2)*B
            C=-la.lstsq(L,rhs,lapack_driver='gelsy')[0]
            name=f'far_{f}_{i}_{j}'
            if name in d and not early:
                C=d[name]*N[2]
            frozen[name]=C/N[2]
            correction+=s0[:,None]*(B@C)[:,None]
            residual+=s0[:,None]*(L@C)[:,None]
            for side in (0,1):
                info=incident(f,i,side)
                if not info:continue
                inc,speed,loc,proj=info
                base=b.rows[site][loc]
                right=site=='U' or (site=='A' and base<2)
                if i==0 and side:continue
                X0=np.log(b.L[base])+x*(1 if base==0 or not right else -1)
                if base==0:X0=np.log(b.L[base])-abs(x)
                mask=(X0>=-25)&(X0<=-10)
                sign=(-1)**j if side else -1
                flux=sign*nu*j*(bs(X0[mask])@C)
                for k0,weight in enumerate(proj):
                    edge[base+k0][mask,:356]+=weight*flux
        # Frozen planar projection of the spatial tangent axes.
        map0=la.inv(direction)@la.inv(a.tip(f,i,b.cache)[0])
        xy=rays@la.inv(a.tip(f,i,b.cache)[0])
        dist=la.norm(xy,axis=1)
        W0=h*w0*abs(la.det(map0))*(2 if i else 1)
        # The strong test keeps the commutator plus the correction.
        # Each component carries its own angular derivative factor.
        R1=radial(dr,residual)-.5*residual
        R2=dt@residual
        J=la.inv(map0)
        for j in range(3):
            U=residual if j==0 else ((J[j-1,0]*np.cos(theta)+J[j-1,1]*np.sin(theta))[:,None]*R1+
                  (-J[j-1,0]*np.sin(theta)+J[j-1,1]*np.cos(theta))[:,None]*R2)
            Q=(U*np.sqrt(W0*dist**(-1 if j==0 else 1))[:,None]).reshape(-1,356)
            Gf[:]+=Q.T@Q
        Z=(H-N[0]*P[0]-N[1]*P[1])/N[2]
        plane=np.concatenate([P,Z[None]])
        plane[:,:,:,:356]=M*(1-chi[:,None,None])+plane[:,:,:,:356]*chi[:,None,None]
        plane[2,:,:,:356]+=correction/N[2]
        r=a.const(np.exp(1j*theta)).astype(complex)
        r[1]=J[0,0]+1j*J[0,1]
        r[2]=J[1,0]+1j*J[1,1]
        U=a.unary(a.rad(r),lambda y,j:np.log(y) if not j else (-1)**(j-1)*math.factorial(j-1)/y**j)
        transform=a.transform(U,a.angle(r))
        # Rotation and binomial multiplicities in the projected metric.
        vals=np.stack([np.sqrt(W0*dist**(2*(l+j)-5)*math.comb(l+j,l)) for l,j in a.pairs])
        Rj=dr+1.5*np.eye(m)
        TR=[np.linalg.matrix_power(Rj,j) for j in range(4)]
        TT=[np.linalg.matrix_power(dt,j) for j in range(4)]
        for v in plane:
            rows=np.stack([TT[j]@radial(TR[l],v) for l,j in a.pairs])
            for j in range(n):
                A=(transform[:,j]*vals[:,j,None])@rows[:,:,j].reshape(10,-1)
                A=A.reshape(-1,797)
                Gm[:]+=A.T@A
        log('annulus',f,i,spectral(Gm),spectral(Gf),spectral(Gf[:350,:350]))
    for f in range(2):
        for i in range(3):
            annulus(f,i,R0,R1)
    # Positive-frequency moments, with the analytic leading extrapolation
    # E(32) exp(-(nu-1.5)(|x|-32)) at the artificial quadrature endpoints.
    freq,w0=p8.roots_legendre(1088)
    freq=(1+freq)*20
    F0=np.exp(1j*freq[:,None]*x)
    full=np.zeros_like(Gm)
    for A0 in edge:
        B0=(F0@A0)/32
        B0+=((F0[:,0]/(nu-1.5+1j*freq))[:,None]*A0[0]+
             (F0[:,-1]/(nu-1.5-1j*freq))[:,None]*A0[-1])
        T0=np.sqrt(20*w0/np.pi*(1+freq**2)**1.5)[:,None]*B0
        full+=(T0.conj().T@T0).real
    log('estimated whole edge',spectral(full),'Z',spectral(Gm),'F',spectral(Gf))
    def joint_halfline():
        # Abel limit of the two real Fourier quadratures on u<=-32.
        # P8-A's diagonal removal, with P5-B's planar E and normal H.
        dk=np.pi*w
        x0=k/7-1
        bary=(-1.)**np.arange(len(k))*np.sqrt(dk*(1-x0*x0))
        diff=k[:,None]-k
        np.fill_diagonal(diff,np.inf)
        D=bary[None,:]/bary[:,None]/diff
        D[np.diag_indices(len(k))]=-D.sum(axis=1)
        K=np.diag(np.pi*dk)-1j*(np.outer(dk,dk)/diff+((dk*dk)[:,None]*D).T)
        R=-1j*np.outer(dk,dk)/(k[:,None]+k)
        res=np.zeros((791,791))
        z=1.5+1j*k
        for site,ids in b.rows.items():
            T=cones[site]*np.exp(-32j*k[:,None,None,None])/dk[:,None,None,None]
            T=T.transpose(1,0,2,3).reshape(-1,791)
            for f in range(2):
                for i in range(3):
                    if b.sites[f][i]!=site:continue
                    N=normal(f,i)
                    J=a.tip(f,i,b.cache)[0]@b.metrics[f,i][0]
                    phi,w0=p8.roots_legendre(28)
                    theta=(1+phi)*a.alpha/2
                    w0=w0*a.alpha/2*(2 if i else 1)/abs(la.det(J))
                    r=a.const(np.exp(1j*theta)).astype(complex)
                    r[1]=J[0,0]+1j*J[0,1]
                    r[2]=J[1,0]+1j*J[1,1]
                    U=a.unary(a.rad(r),lambda y,j:np.log(y) if not j else (-1)**(j-1)*math.factorial(j-1)/y**j)
                    G=a.transform(U,a.angle(r))
                    dist=la.norm(np.c_[np.cos(theta),np.sin(theta)]@la.inv(J),axis=1)
                    W=np.stack([np.sqrt(w0*dist**(2*(l+j)-5)*math.comb(l+j,l)) for l,j in a.pairs])
                    terms={}
                    for side in (0,1):
                        info=incident(f,i,side)
                        if not info:continue
                        inc,speed,loc,proj=info
                        key=p.names[ids[loc]]
                        rec=np.column_stack([row[-1] for row in inc])@b.recover[site,key](np.array([-24.]),0)[0]
                        d0=(theta if not side else a.alpha-theta)[:,None]
                        def eh(j):
                            E=(-k)**j*(1-d0/a.alpha)
                            if j:E-=j*(-k)**(j-1)/a.alpha
                            H=np.sin((a.alpha-d0)*z+j*np.pi/2)*(-z)**j/np.sin(a.alpha*z)
                            return np.stack([np.exp(-d0*k)*E,H])*(-1)**(side*j)
                        amp=[eh(j) for j in range(4)]
                        E,H=[(a.change(G,np.stack([amp[j][c]*z**l for l,j in a.pairs]))*W[:,:,None])
                             .reshape(-1,len(k)) for c in range(2)]
                        for j in range(len(inc)):
                            X0,Y0=rec[:2,j,None,None]*E
                            Z0=(H*proj[j]-N[0]*X0-N[1]*Y0)/N[2]
                            terms[loc+j]=terms.get(loc+j,0)+np.vstack([X0,Y0,Z0])
                    idx=sorted(terms)
                    B0=np.hstack([terms[j] for j in idx])
                    T0=np.vstack([T[j*len(k):(j+1)*len(k)] for j in idx])
                    A1=(B0.T@B0.conj())*np.tile(K,(len(idx),)*2)
                    A2=(B0.T@B0)*np.tile(R,(len(idx),)*2)
                    raw=.5*(T0.T@(A1@T0.conj()+A2@T0)).real
                    res+=(raw+raw.T)/2
        log('joint halfline',spectral(res),'transition plus halfline',
            spectral(res[np.ix_(coords,coords)]+np.delete(np.delete(Gm,np.s_[350:356],0),np.s_[350:356],1)))
    joint_halfline()
    if '--freeze-stage1' in sys.argv:
        # Keep the legacy coefficient entries unmodified. Mark the extension
        # as a rejected regression fixture in a separate manifest.
        import io
        import zipfile
        raw=DESIGN.read_bytes()
        assert hashlib.sha256(raw).hexdigest()=='fb6d49f1ce87438f49f11a86720d36312c4a085b4985882a26e045f69e0b3da9'
        schema=dict(version=2,status='REJECTED',base_sha256=hashlib.sha256(raw).hexdigest(),
                    order='same as v1',middle=[0,356],scalar=[350,356],cone=[0,350,356,797],
                    chi_far=[15,20,0,0,0,0,35,-84,70,-20],cone_cut='middle chi_far, deep v1',
                    affine='cap linear in Cartesian sector coordinates',
                    far=['F2 D antisymmetric','r^1.5 B(u) sin(j pi theta/alpha)','vertical',
                         '5th degree B-splines, step .25, -25:-10, clamped, omit first and last four'],
                    legacy_bytes=len(raw))
        extra={key:np.ascontiguousarray(t,dtype='<f8').view('<u8') for key,t in frozen.items()}
        extra['repair_schema']=np.frombuffer(json.dumps(schema,sort_keys=True).encode(),dtype='u1')
        buf=io.BytesIO(raw)
        with zipfile.ZipFile(buf,'a') as Z:
            for key,value in sorted(extra.items()):
                block=io.BytesIO()
                np.save(block,value,allow_pickle=False)
                Z.writestr(zipfile.ZipInfo(key+'.npy'),block.getvalue(),compress_type=zipfile.ZIP_DEFLATED)
        with np.load(io.BytesIO(buf.getvalue()),allow_pickle=False) as check:
            assert all(np.array_equal(check[key],archive[key]) for key in archive.files)
            assert all(np.array_equal(check[key],val) for key,val in extra.items())
        DESIGN.write_bytes(buf.getvalue())
        log('frozen rejection',hashlib.sha256(buf.getvalue()).hexdigest())


if __name__=='__main__' and '--stage1' in sys.argv:
    stage_one()
    sys.exit()


def boot():
    # As in P9-A, the installed front end and the Arb ABI can be different.
    try:
        import flint
        import mpmath
        import numpy
    except ImportError as exc:
        message = "Install python-flint==0.9.0, numpy, mpmath"
        home = Path.home()
        uv = home / ".cache/uv/archive-v0"
        exe = home / ".local/share/uv/python/cpython-3.13-macos-aarch64-none/bin/python3.13"
        if not uv.is_dir() or not os.access(exe, os.X_OK):
            raise RuntimeError(message) from exc
        packages = []
        for key in ("python_flint-0.9.0", "numpy-2.5.5", "mpmath-*"):
            matches = sorted(uv.glob(f"*/lib/python3.13/site-packages/{key}.dist-info"))
            if not matches:
                raise RuntimeError(message) from exc
            packages.append(matches[0].parent)
        path = os.pathsep.join(map(str, packages))
        if sys.executable == str(exe) and os.environ.get("PYTHONPATH") == path:
            raise RuntimeError(message) from exc
        os.execve(exe, [str(exe), "-B", str(Path(__file__).resolve()), *sys.argv[1:]],
                  dict(os.environ, PYTHONPATH=path))
    assert flint.__version__ == '0.9.0'
    flint.ctx.prec = 224


boot()
import numpy as np
from flint import arb as R, acb as C, arb_mat as M, fmpz_mat as Z
from multiprocessing import get_context

PI = R.pi()
A = (-R(1)/3).acos()
I = C(0, 1)
N = 1216
J = 198
TAU = R('.125')
P7 = read(ROOT/'p7a_slepian_budget.json')
P9 = read(HERE/'c1_curves_cert.json')
G = read(ROOT/'p6a_chart_results.json')['budget']['guards']['2/0.9']['assumed']


def log(*args):
    print(round(time.monotonic()-START, 2), *args, flush=True)


def upper(v):
    assert v.is_finite() and v >= 0
    if v.is_zero():
        return 0
    u = math.nextafter(float(v.upper()), math.inf)
    assert v < R(u) and math.isfinite(u)
    return u


def norm(v):
    return sum(t*t for t in v).sqrt()


def eye(n):
    return M([[int(i == j) for j in range(n)] for i in range(n)])


def sym_upper(x):
    return max(sum(v.abs_upper() for v in row).upper() for row in x.tolist())


def dyadic(a):
    assert a.dtype == np.dtype('<u8')
    return M(a.view('<f8').tolist())


def fixed(x, b):
    """Nearest dyadic, ties toward positive infinity. Verify before return."""
    m, e = map(int, x.mid().man_exp())
    e += b
    a = m << e if e >= 0 else ((m >> (-e-1))+1) >> 1
    assert abs(a) < 1 << 191 and x.rad() < R((1, -b-1))
    return a


def fixed_mat(a, b):
    return Z([[fixed(x, b) for x in r] for r in a.tolist()])


def scale(z, bits):
    return M(z)*R((1, -bits))


def stieltjes():
    st = P7['stieltjes']
    s = int(st['scale'])
    assert s == 2**180
    last, work, rows = [], [s], []
    for j, (b, p) in enumerate(zip(map(int, st['normalizers']), map(int, st['diag']))):
        u = [v*s//b for v in work]
        assert b > 0 and u[-1] > 0 and sum(map(abs, u)) < 490*s
        rows.append(u+[0]*(J-j-1))
        t = [((u[k-1] if k else 0)+(u[k+1] if k < j else 0)+(u[0] if k == 1 else 0))//2
             for k in range(j+2)]
        work = [(v*s-(p*u[k] if k <= j else 0)-(b*last[k] if k < j else 0))//s
                for k, v in enumerate(t)]
        last = u
    assert len(rows) == J
    return Z(rows)


def analytic():
    # The ellipse is simply connected. All possible zeros are on the imaginary axis.
    assert 7*TAU.sinh()**2/TAU.cosh() < PI/A-R('1.5')
    assert 7*TAU.sinh() < R('.88') and 7*(TAU.cosh()-1) < R('.055')
    for j in range(4096):
        v = PI*R(2*j+1, 1)/8192
        k = 7*(1-C(v.cos()*TAU.cosh(), v.sin()*TAU.sinh()))
        t = (-A*k).exp()
        assert abs(1+k*k) > R('.1')
        for sign in [1, -1]:
            z = R('1.5') + sign*I*k
            h = (A*z).cos()
            fs = [t*(h-c) for c in [-1, 1, -R(1)/3]]
            assert abs(z*math.prod(fs)) > R('1e-5')
            assert all(abs(z*y) > R('1e-5') for y in fs)
    # M follows by maximum modulus, |phi| <= Q on the ellipse.
    Q = 490*(197*TAU).exp()*10**6
    tail = 2*(-2*N*TAU).exp()/(1-(-TAU).exp())
    mass_error = 28*tail*Q**2
    # |Gamma| <= 1e6, normalized derivatives cost <= 3*16^3,
    # radial decay and phase bounded jointly by exp(.1*15+6*.055+18*.88).
    assert (R('.1')*15+6*R('.055')+18*R('.88')).exp() < 10**8
    assert (A*3+R('.2')) < 6
    cerror = 4*14**2*tail*Q**2 * (3*16**3*10**14)**2 * 100*4000*10000001
    assert mass_error < R('1e-58') and cerror < R('1e-29')
    return mass_error, cerror


def sample(i):
    x, w = R.legendre_p_root(N, N-1-i, weight=True)
    k, w = 7*(1+x), 7*w
    z = C(R('1.5'), k)
    t = (-A*k).exp()
    cs = (A*z).cos()
    F = [t*(cs-h) for h in (-1, 1, -R(1)/3)]
    gamma = (1+k*k)**R('-.75')
    amp = gamma/abs(z*math.prod(F))
    return (x, k, w, z, gamma, [gamma/(z*f) for f in F], amp, t, t*(A*z).sin(),
            (k/10).exp(), (-(3*A+R('.1'))*k).exp(),
            [(I*k*R(a)).exp() for a in ['.98', '-17.6', '-5.6', '.88', '-17.5', '-5.5']])


def kernel_rows(pair):
    lo, hi = pair
    data = [sample(j) for j in range(hi)]
    result = []
    for j in range(lo, hi):
        _, k, _, z, g, f, _, t, s, e, b, u = data[j]
        line = []
        for m in range(j+1):
            _, l, _, q, a, d, _, r, v, h, y, p = data[m]
            w = k*l
            pw = [1, 1+w, 1+w+w*w, 1+w+w*w+w**3]
            id0 = g*a*pw[2]
            link = sum(x*o.conjugate() for x, o in zip(f, d))
            if j == m:
                phase = R('18.58')+65800000
                avg = 10000001
            else:
                e0, e1, e2, e3, e4, e5 = [x*o.conjugate() for x, o in zip(u, p)]
                phase = ((e0-e1)+10**7*(e0-e2))/(I*(k-l))
                avg = ((e3-e4)/R('18.38')+10**7*(e3-e5)/R('6.38'))/(I*(k-l))
            Gx = (id0+link*pw[3])*(e*h-b*y)*100/((k+l)*PI)
            eta = A*(k+l)
            sinc1 = (1-(t*r)**2)/(2*eta)
            sinc2 = t*r*(A*(z+q.conjugate())).sinc()
            m0 = (1-t*r)/eta
            m1 = (m0-t*r)/eta
            m2 = (2*m1-t*r)/eta
            zz = z*q.conjugate()
            H = (sinc1-sinc2)/2*(pw[3]+zz**2*pw[1])+(sinc1+sinc2)/2*(zz*pw[2]+zz**3)
            # Radial and angular lift moments.
            E = sum(pw[3-i]*(w**i*(m0-2*m1+m2) +
                    (i*w**(i-1)*((k+l)*(m0-m1)/A+i*m0/A**2) if i else 0))
                    for i in range(4))
            Ax = id0+link*(H+s*v.conjugate()*E)
            val = (phase*Gx+avg*Ax/100000).real
            line.append(fixed(val, 132))
        result.append(line)
    return result


def synthesis(data):
    # Use exactly the dyadic P7-A Chebyshev recurrence. First contractions are exact.
    u = stieltjes()
    t = Z([[fixed((j*x[0].acos()).cos(), 189) for j in range(J)] for x in data])
    p = scale(t*u.transpose(), 369)
    rows = [[a*r[6] for a in row] for row, r in zip(p.tolist(), data)]
    assert all(x.rad() < R('1e-59') and abs(x) < 10**4 for row in rows for x in row)
    B = Z([[fixed(x*r[2], 178) for x in row] for row, r in zip(rows, data)])
    H = Z([[fixed(x*r[2].sqrt(), 178) for x in row] for row, r in zip(rows, data)])
    # The ignored quantization in t contributes <=490 * 2^-189 * 17.
    assert all(r[2] < 1 and r[6] < 17 for r in data)
    err = 490*R((1, -189))*17+R((1, -178))
    assert err < R('2e-53')
    return B, H, M(rows)


def prove_projector(bundle, workers):
    mass_error, cerror = analytic()
    log('ellipse errors', mass_error, cerror)
    jobs = [(j, j+32) for j in range(0, N, 32)]
    with get_context('spawn').Pool(workers) as pool:
        pending = pool.map_async(kernel_rows, jobs[::-1], chunksize=1)
        data = list(map(sample, range(N)))
        B, H, values = synthesis(data)
        mass = scale(H.transpose()*H, 356)
        merr = mass_error+N*20001*R('2e-53')
        defect = sym_upper(mass-eye(J))+J*merr
        assert defect < R('1e-42')
        log('Stieltjes defect', defect)
        kernel = sum(pending.get()[::-1], [])
    for j in range(N):
        kernel[j].extend(kernel[i][j] for i in range(j+1, N))
    # Check sharper |B| and kernel bounds before propagating errors.
    assert max(map(abs, B.entries())) < 2**180
    assert max(abs(a) for row in kernel for a in row) < 2**188
    err = cerror+N*N*(R((1, -132))*16+9*R('2e-53')*(2**56+1))
    assert err < R('1e-28')
    exact = B.transpose()*(Z(kernel)*B)
    D = scale(exact, 488)
    assert D.transpose().overlaps(D)
    log('concentration contracted', err)
    T, V = (dyadic(bundle[a]) for a in ['frame', 'complement'])
    gin = T.transpose()*mass*T
    gram_err = sym_upper(gin-eye(113))+2*J*merr
    assert gram_err < R('1e-13')
    # Orthogonalize V against T in coordinate Euclidean metric. Charge the
    # change to true functional orthogonality below.
    W = V-T*((T.transpose()*T).inv()*(T.transpose()*V))
    wd = sym_upper(W.transpose()*W-eye(85))
    assert wd < R('1e-13')
    wm = W.transpose()*D*W
    upper_trace = wm.trace()+86*J*err
    assert upper_trace > 0 and D.trace()+J*err < 10**13
    eps = ((upper_trace/(1-wd)).sqrt()+R('1e7')*defect)**2/(1-defect)
    assert eps < R('3e-14')
    assert J*err+R('1e13')*100*defect < R('2e-26')
    # Inertia on the active compression by midpoint LDL and an exact
    # residual. A relative eigenvalue bound on T^t T corrects the shift.
    lower = R('2.40e-14')
    test = T.transpose()*D*T-(lower+R('1e-25'))*eye(113)
    positive(test, 2*J*err+R('1e-26'))
    log('complement and Gram bounds', eps, gram_err)
    info = dict(status='[PROVED]', route='verified alternative, exact orthogonal complement',
                stieltjes_defect=upper(defect), stieltjes_order=J, exact_gram='I',
                n=N, log_ellipse='0.125', mass_GL=upper(mass_error), concentration_GL=upper(cerror),
                concentration_entry_error=upper(err), exact_stieltjes_operator_error='2e-26', concentration_dyadic=packed(exact, 488),
                compression_113_lower='2.40e-14', discarded_85_upper=upper(eps),
                epsilon_budget='3e-14', gram_defect=upper(gram_err), input_dimension=797,
                input_gram_block=pack_ball(gin, 160, 2*J*merr), repeats=7, scalars=6)
    return info, data, values*T


def positive(mat, err):
    # A numerical inverse congruence is sufficient. The Cholesky proposal
    # only chooses a change of coordinates, never an acceptance criterion.
    n = mat.nrows()
    a = mat.mid().tolist()
    for j in range(n):
        assert a[j][j] > 0
        root = a[j][j].sqrt().mid()
        for i in range(j, n):
            a[i][j] = (a[i][j]/root).mid()
        for i in range(j+1, n):
            for l in range(j+1, i+1):
                a[i][l] = (a[i][l]-a[i][j]*a[l][j]).mid()
    L = M([[a[i][j] if i >= j else 0 for j in range(n)] for i in range(n)])
    assert sym_upper(mat-L*L.transpose())+err < 1/sym_upper((L*L.transpose()).inv())


def packed(z, b):
    import base64
    import zlib
    n = z.nrows()
    assert n == z.ncols() and z == z.transpose()
    a = [int(z[i, j]) for i in range(n) for j in range(i+1)]
    size = (max(map(abs, a)).bit_length()+8)//8
    raw = b''.join(v.to_bytes(size, 'little', signed=True) for v in a)
    return dict(n=n, exponent=-b, signed_bytes=size,
                lower_triangle_le_zlib_base64=base64.b64encode(zlib.compress(raw)).decode())


def pack_ball(a, b, op_error):
    S = (a+a.transpose())/2
    Z0 = fixed_mat(S.mid(), b)
    return dict(matrix=packed(Z0, b), spectral_error=upper(op_error+sym_upper(S-scale(Z0, b))))

SURROGATE = ROOT.parent/'structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json'


def points():
    assert sha(SURROGATE) == P9['hashes'][SURROGATE.name]
    a, b, s, om, phi = [sum(R(float.fromhex(x)) for x in row)
                        for row in read(SURROGATE)['jet_qd4_hex'][:5]]
    y = [[((-2*a+b)/R(5).sqrt(), R(0)), (-s/R(5).sqrt(), s), (a/R(5).sqrt(), b)],
         [(R(2).rsqrt(), R(0)), (a/R(2).sqrt(), (R(3)/2-b-a)/R(3).sqrt()),
          (R(0), (R(3)/2-3*s)/R(3).sqrt())]]
    return [v+[(x, -t) for x, t in v[:0:-1]] for v in y]


def speed_bounds():
    out = {}
    for e in ['12','24','48']:
        rows = [x for x in P9['tables'][e] if len(x) == 10]
        k = 2 if e == '12' else 1
        # Terminal speed change: integrate the curvature and use the parameter
        # projection. The tiny weld derivative is separately covered on 48.
        out[e] = R(k*min(r[8] for r in rows)-1e-7).union(R(k*max(r[9] for r in rows)+1e-7))
    return out


def velocity_error(f, i):
    v = points()[f]
    key = [['a','b','12','b','a'], ['24','2','8','2','24']][f][i]
    if key == '8':
        return R(0)
    rec = P9['geometry'][key]
    w = speed_bounds()[key if len(key) == 2 else '48']*R(rec['m']).union(1)
    chord = norm([v[i][j]-v[(i+1)%5][j] for j in range(2)])
    return norm([(w-chord).abs_upper(), (2*w*chord*(1-R(rec['dev']).cos())).sqrt().upper()]).upper()


def wachspress():
    sin = (2*PI/5).sin()
    r = 1/(2*(PI/5).sin())
    v = [(r*(2*PI*i/5).cos(), r*(2*PI*i/5).sin()) for i in range(5)]
    dd = [[(y-v[(i+1)%5][1])/sin, (v[(i+1)%5][0]-x)/sin] for i, (x, y) in enumerate(v)]
    Y = points()
    # Subtract the centroid in the numerator before differentiating.
    Y = [[(x-sum(p[0] for p in y)/5, t) for x,t in y] for y in Y]
    b = [[velocity_error(f, i) for i in range(5)] for f in range(2)]
    log('chord derivative errors', [[float(t) for t in z] for z in b])
    boxes = [(R(0,1), R('.5','.5'), 0)]
    count = 0
    while boxes:
        x,y,j = boxes.pop()
        dx = [x-a for a,_ in v]
        dy = [y-a for _,a in v]
        d = [h*dx[i]+g*dy[i] for i,(h,g) in enumerate(dd)]
        if any(z < 0 for z in d):
            continue
        d = [z.nonnegative_part() for z in d]
        B = [d[(i+1)%5]*d[(i+2)%5]*d[(i+3)%5] for i in range(5)]
        D = sum(B)
        if D > 1:
            db = [[sum(dd[(i+t)%5][k]*d[(i+1+t%3)%5]*d[(i+1+(t+1)%3)%5] for t in range(1,4))
                   for k in range(2)] for i in range(5)]
            wd = [sum(q[k] for q in db) for k in range(2)]
            w = [z/D for z in B]
            dw = [[(db[i][k]-w[i]*wd[k])/D for k in range(2)] for i in range(5)]
            rho = [norm([a.abs_lower(), t.abs_lower()]) for a,t in zip(dx,dy)]
            factors = []
            for i in range(5):
                l = (i+1)%5
                dh = norm([(dw[i][k]*d[i-1]+w[i]*dd[i-1][k]).abs_upper() for k in range(2)])
                g = d[(i+2)%5]*d[(i+3)%5]/D
                for t,z in [(d[i-1],rho[i]), (d[l],rho[l])]:
                    g *= min((t/z).upper(), (1/sin).upper()) if z > 0 else 1/sin
                factors.append((dh+g)*2)
            for f in range(2):
                (a,c),(e,h) = [[sum(v0[k]*p[t] for v0,p in zip(dw,Y[f])) for k in range(2)]
                               for t in range(2)]
                det = (a*h-c*e)*(2*f-1)
                fro = norm([v0.abs_upper() for v0 in (a,c,e,h)])
                err = sum(s*t for s,t in zip(b[f],factors))
                if not det > fro*(err+R('.01')):
                    break
            else:
                count += 1
                continue
        assert j < 30, (x,y,D,det,fro,err)
        if j%2 == 0:
            boxes += [(x.mid()+R((1,-j//2-1))*R(s,1),y,j+1) for s in (-1,1)]
        else:
            boxes += [(x,y.mid()+R((1,-(j+1)//2-1))*R(s,1),j+1) for s in (-1,1)]
    return dict(status='[PROVED]', boxes=count, D_lower=1, sigma_min_lower='.01',
                det_abs_lower='.0001', signs=[-1,1], velocity_error=[[upper(s) for s in t] for t in b],
                boundary='exact chord-fraction interpolation, 12 signed v, 24 v, 48 welded')


def witness(bundle):
    # Unit odd whole-line functional, supported on |x| >= X.
    X, T, K = 700, 2200, R('.25')
    n, tau = 1664, R('.048')
    h = K/2
    # On this smaller ellipse bound the Chebyshev polynomials by the
    # original global ellipse. Use a separating linear functional for poles.
    assert h*(tau.sinh()**2)/tau.cosh() < R(1)/T
    assert h*(R(2)*tau.cosh()).sqrt()*tau.sinh() < R('.01')
    assert h*(tau.cosh()-1) < R('.001')
    assert ((1+R('.001')/7)/TAU.cosh())**2+(R('.01')/(7*TAU.sinh()))**2 < 1
    # Distance of +/-i/T from the ellipse by testing +/-Im k-Re k.
    sep = 1/R(T)-h*((tau.sinh()**2+tau.cosh()**2).sqrt()-1)
    assert sep > R('.0001')*R(2).sqrt()
    # |integrand per phi| <= Q * Gamma * exp(X*.01) * 2e4, either sign.
    Q = 490*(197*TAU).exp()*10**6
    rem = 4*K*Q*10**6*(R(X)*R('.01')).exp()*20000*(-2*n*tau).exp()/(1-(-tau).exp())
    assert rem < R('1e-30')
    y = [R(0)]*J
    for j in range(n):
        z,w = R.legendre_p_root(n, j, weight=True)
        k = h*(1+z)
        a = C(R('1.5'), k)
        d = (A*a).cos()
        D = abs(a*(d**2-1)*(d+R(1)/3)*(-3*A*k).exp())
        v = 2*h*w*((I*k*X).exp()/(R(1)/T-I*k)).imag/((PI*T).sqrt()*(1+k*k)**R('1.5')*D)
        t = (k/7-1).acos()
        for l in range(J):
            y[l] += v*(l*t).cos()
    B = M([y])*scale(stieltjes().transpose(),180)*dyadic(bundle['frame'][:,:50])
    a = norm(B.entries())
    # High band contribution by Cauchy on K < k < 14.
    loss = 2*((1/K-R(1)/14)/(PI*T)).sqrt()
    lb = (a-16*rem)/R('1.000000000001')-loss-R('1e-5')
    log('whole-edge witness', a, loss, lb)
    assert lb > R('.50')
    assert R(math.nextafter(float(lb.lower()), -math.inf)) < lb
    return dict(status='[PROVED]', fiber='Im24', X=X, decay_length=T, low_K='.25',
                n=n, error_per_phi=upper(rem), high_loss=upper(loss), trial_allowance='1e-5',
                projection=pack_ball(B.transpose()*B, 156, 50*rem),
                lower_form='tip.T tip + (1-d) projection_Im24 - (1/d-1) loss^2 G_in',
                d='.1', loss=upper(loss+R('1e-5')),
                lower=math.nextafter(float(lb.lower()), -math.inf))


def multiplier(t):
    L = M([[math.comb(i,j)*t[i-j] if i >= j else 0 for j in range(4)] for i in range(4)])
    K = L.transpose()*L
    x = M([[1]]*4)
    for _ in range(30):
        y = K*x
        assert all(z > 0 for z in x.entries())
        c = max((a/b).upper() for a,b in zip(y.entries(),x.entries()))
        x = y
    return c.sqrt()


def transfer():
    p,h2,h3,h4,u,v,W = map(R,G['bulk'])
    a,b,c = [t*R('.14')**R('.64') for t in (h2,h3,h4)]
    cp = multiplier([p,a,b,c])
    ctr = norm([u,v+2*a*u,u])
    assert cp < R('.41') and ctr < R('1e-9')
    d = P7['budgets']['2/0.9']
    assert d['guards'] == G and d['active']['rank'] == 797
    beta, bh = [R(d['active'][key][1]) for key in ('beta','b_har')]
    assert beta < R('.170458') and bh < R('85.686')
    return dict(status='[PROVED] implication, [CONDITIONAL] bulk and global P7-A hypotheses',
                cp=upper(cp), ctr=upper(ctr), scale=upper((1+cp**2).sqrt()), bulk=G['bulk'],
                beta=upper(beta), b_har=upper(bh))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def deep_gram(data, frame, joint=False):
    p9b = read(HERE/'c1_caps_strips_cert.json')
    assert len(p9b['caps']) == 6 and p9b['script_sha256'] == sha(HERE/'c1_caps_strips_and_c2_tile.py')
    for c in p9b['caps'].values():
        assert c['status'].startswith('[PROVED]') and R(c['X']) < R('1.046')
        assert R(c['force']) < R('1.015') and R(c['d_over_r']) < R('1.001')
        assert all(R(x) < R(y) for x,y in zip(c['metric'],G['cap_deep_metric']))
    for e,t in zip(('12','24','48'),('.520','.478','1.034')):
        assert R(P9['traces'][e]['Binfty']) < R(t)
    X, q = R('1.046'), R('-20.48').exp()
    v, H, lift = map(R, ['9.614','21.113274','4.657'])
    # Coordinate, not generalized, form. Include the input-frame gain.
    v *= R('1.000000000001')
    H *= R('1.000000000001')
    ell = max(R(t).upper() for t in G['ell_deep'])
    bd = max(R(t).upper() for t in G['Bdiff'])
    common = 100*q*ell*v*lift
    normal = X*(H+common)
    # v_c multiplier relative to H^5/2. Bound the nonresonant channels
    # separately by the exact modulus on monotone hyperbolic boxes.
    d = -(A*R('1.5')).cos()
    for j in range(14*256):
        l,k = R(j)/256, R(j+1)/256
        x = R((A*l).cosh().lower()).union((A*k).cosh().upper())
        for c in [-R(1)/3, R(1), -R(1)]:
            h = x*x-1+d*d+2*d*x*c+c*c
            assert h > 0
            val = (1+k*k)/(R('2.25')+l*l)*(x*x-d*d)/h
            if c == -1:
                # Avoid cancellation in the resonant denominator.
                val = (1+k*k)/(R('2.25')+l*l)*(x+d)/(x-d)
            assert val < (R('4.82') if c == -1 else R('1.4'))**2
    # Single-frequency compressed |v_-|^2 L_k^2. Charge ellipses
    # for v and its analytic reflection using the common D_c test.
    nf,dim = (113,797) if joint else (63,441)
    Y = frame if joint else M([v0[50:] for v0 in frame.tolist()])
    assert all(abs(a) < 10**5 and a.rad() < R('1e-57') for a in Y.entries())
    m = [r[2]*(1+r[1]**2)*abs(r[8]*r[5][0]/r[4])**2 for r in data]
    W = M([[m0*a for a in row] for m0,row in zip(m,Y.tolist())])
    S = scale(fixed_mat(Y,170).transpose()*fixed_mat(W,164),334)
    S = (S+S.transpose())/2
    assert all(z < 24 for z in m)
    # A finite positive subinterval mean for one D arm, both fibers.
    L = R(P9['branches']['24']['length'][0]).union(R(P9['branches']['24']['length'][1]))
    assert R('.415') < L < R('.42')
    means = []
    for r in data:
        _,k,wt,z,g,f,_,t,s,*_ = r
        angular = (A*k+(-A*k).exp()-1)/(A*k**2)
        phase = (-I*k*L.log()).exp()*(1-(-I*k).exp())/(I*k)
        value = wt*s*f[0]*angular*phase/(PI*A).sqrt()
        means.append((value.real,-value.imag))
    row = M(list(map(list,zip(*means))))*Y
    v0 = M([[*row.tolist()[0], *row.tolist()[1]]])
    assert all(t.rad() < R('1e-20') for t in v0.entries())
    e = R('1.000000000001')
    # B_A restricted to its -1 direction. U has no -1 channel.
    a = (R('.52')**2+R('.478')**2)/4+R('1.034')**2/2
    b = (R('1.034')*R('1.4'))**2
    gain = R('4.82')**2
    maxp2 = 2*lift**2*((a+R('.478')**2)*gain+b)*e
    assert R('.478')**2*gain > b
    # Full-line minus D mean. We use the same conservative form on
    # the other fibers by retaining the U reserve if it dominates D.
    ar = [a, a+R('.478')**2, a, a, a+R('.478')**2, a, a]
    br = [b, b, 2*b, 2*b, b, 2*b, 2*b]
    delta = X*100*q*bd*v*lift
    # Product rule with the guard vector. Using full bulk constants is
    # sufficient here. The comparison is also implied by local deep jets.
    p,h2,h3,h4 = map(R,G['bulk'][:4])
    a2,a3,a4 = [t*R('.14')**R('.64') for t in (h2,h3,h4)]
    cp = multiplier([p,a2,a3,a4])
    cw = multiplier([(1+p*p).sqrt(),p*a2,p*a3+a2*a2,p*a4+3*a2*a3+3*p*a2**3])
    plane = X*maxp2.sqrt()+delta
    norm_z = norm([plane,cw*normal+cp*plane])
    log('material',norm_z,plane,normal)
    assert norm_z < R('49.102') and plane > 0 and normal > 0
    # Tangent upper affine function of squared planar lift (before
    # pullback). Compute coefficients by differentiation at maxp2.
    slope = X*((1+cp**2)*plane+cp*cw*normal)/maxp2.sqrt()
    bias = norm_z**2-slope*maxp2
    assert bias > 0 and slope > 0
    blocks = [(bias+R('1e-10'))*eye(nf)+slope*(2*lift**2)*(a0*S+e*b0*eye(nf))
              for a0,b0 in zip(ar,br)]
    Ztail = M(dim,dim)
    r0 = [R(0)]*dim
    assert v0.ncols()==2*nf
    for i,block in enumerate(blocks):
        ids = list(range(63*i,63*i+63))
        if joint:
            ids = [*range(50*i,50*i+50),*[j+356 for j in ids]]
        assert len(ids)==nf
        for j,row_index in enumerate(ids):
            for k,col_index in enumerate(ids):
                Ztail[row_index,col_index] = block[j,k]
            if i in (1,4):
                r0[row_index] = v0[0,j+(nf if i==4 else 0)]
    # Deduct one D ray after applying the two-arm inequality.
    row = M([r0])
    Ztail -= slope*R('.4')**2*(row.transpose()*row)
    if joint:
        # Include the single tail form in the requested 797-coordinate order.
        for j in range(350,356):
            Ztail[j,j] = R('1e-10')
    # Independent GL budget on the same ellipse for the weighted
    # Parseval, H2 and finite-mean integrals.
    T0 = 490*(197*TAU).exp()*10**6*16
    error = 56*(-2*N*TAU).exp()/(1-(-TAU).exp())*T0**2*R('1e25')
    assert error < R('1e-50')
    assert R('1e-10') > dim*R('1e-16')
    # The matrix includes 1e-10 I for quantization and integration.
    zm = pack_ball(Ztail,150,R(0))
    assert zm['spectral_error'] < 1e-16
    E,DE,b,Db,V,DV = map(R,G['cap_deep_metric'])
    raw = q*H*R('1.015')*norm([E,b,V,E,DE+b,Db+V,DV])+4*X*common
    r = R(-32).exp()
    angle = 2001*r+40*q*v*max(map(R,G['S_deep']))+1000*q*v*ell
    volume = 12*R('.5073').sqrt()*R('1.177')*(R('1.001')*r)**R('2.5')*normal
    assert raw < R('1e-7') and angle < R('5e-8') and volume < R('1e-32')
    assert slope < 5 and norm(v0.entries()) < 100
    return dict(status='[PROVED] cone, before global transport', U=32, columns=dim, cone_columns=7*nf,
                material_upper_matrix=zm, material_norm_upper=upper(norm_z+R('1e-9')),
                strong=upper(raw), localized_angle=upper(angle), volume=upper(volume),
                plane=upper(plane), normal=upper(normal), common=upper(common),
                subtracted_interval=[-1,0], mean_rows=pack_ball(v0.transpose()*v0,150,R('1e-14')))


def unit(v):
    w = norm(v)
    return [x/w for x in v]


def cross(a,b):
    return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]


def add(a,b):
    return [x+y for x,y in zip(a,b)]


def mul(x,v):
    return [x*t for t in v]


def lower(v):
    assert v>0 and v.is_finite()
    value=math.nextafter(float(v.lower()),-math.inf)
    assert R(0)<R(value)<v
    return value


def spline_row(u):
    """The 57 interior quintic B-splines, u strictly between two knots."""
    knots=[R(-25)]*5+[R(j)/4 for j in range(-100,-39)]+[R(-10)]*5
    vals=[]
    for x,y in zip(knots,knots[1:]):
        assert u<x or u>y or x<u<y
        vals.append(R(int(x<u<y)))
    for j in range(1,6):
        def coeff(q,v):
            return q/v if not v.is_zero() else R(0)
        vals=[coeff(u-knots[i],knots[i+j]-knots[i])*vals[i]+
              coeff(knots[i+j+1]-u,knots[i+j+1]-knots[i+1])*vals[i+1]
              for i in range(len(vals)-1)]
    assert len(vals)==65 and abs(sum(vals)-1)<R('1e-9')
    return M([vals[4:-4]])


def bubble_point(bundle,jets,slopes,E):
    # The D tip scalar on e24 has zero edge target and no Mellin input.
    import c1_curves_and_traces as g
    entry,=[v for v in P9['tables']['24'] if v[:2]==[21,-32]]
    t=R((21,-32))
    s=R(entry[2]).union(R(entry[2]+entry[3]))/10**40
    L=R(P9['branches']['24']['length'][0]).union(R(P9['branches']['24']['length'][1]))
    r=s/(1-s/L)
    rho=s*(1-s/L)
    u=r.log()
    assert R('-20.04')<u<R('-20.03')
    # One small analytic panel is sufficient to get the welded normal.
    panel=g.panel('24',t,R((1,-52)),32)
    x,y,z=(M(g.frames['24'])*M([[v[0] for v in panel['V']]]).transpose()).entries()
    p=panel['g']['24'][0][0]
    n=unit([-p,-(z-p*x)/y,R(1)])
    C0,C1=jets[1,0][3]
    D=(-C0/3-C1)*slopes*(1/A.sin())
    J=E*slopes
    affine=((r/rho)*(M([n])*D)[0,350]-J[1,350]-(s/L)*(J[2,350]-J[1,350]))/rho.sqrt()
    T=spline_row(u)
    v=sum(j*(T*dyadic(bundle[f'far_1_0_{j}'][:,350:351]))[0,0] for j in (2,4,6,8))
    bubble=-(PI/A)*v*n[2]*(r/rho)**R('1.5')
    y=affine+bubble
    bound=PI.sqrt()*abs(y)
    log('D point',u,affine,bubble,y,bound)
    assert bound>R('.07695163')
    return dict(status='[PROVED] whole-edge lower bound',edge='24',column=350,
                t=[21,-32],u=[-20.04,-20.03],affine_abs_upper=upper(abs(affine)),
                correction_abs_lower=lower(abs(bubble)),absolute_value_lower=lower(abs(y)),
                H_3_2_lower=lower(bound))


def sector_material(jets, slopes):
    """Tail of the formal sector-linear ansatz after physical jet subtraction.

    See the P9-B proof of the 5 r^.64 bound on all four scaled planar
    perturbation jets. Each local residual pulls back as -B (F-P).
    """
    squares = R(0)
    bounds = []
    for (f, i), (face, _, rays, velocities) in jets.items():
        if (f,i)==(1,1):
            rays = rays[::-1]
        T = M([(face*M([t]).transpose()).entries()[:2] for t in rays])
        B = T.inv()*M([(a*slopes).entries() for a in velocities])
        h = norm(B.entries())
        bounds.append(upper(h))
        squares += (1 if i==0 else 2)*h*h
    assert squares < R('6.01')**2
    caps = read(HERE/'c1_caps_strips_cert.json')['caps']
    for entry in caps.values():
        assert R(entry['X']) < R('1.046') and R(entry['d_over_r']) < R('1.001')
        assert all(R(x)<b for x,b in zip(entry['linear_bounds'][4:],[1,1,1,2]))
    weight = R('1.046')*10*(A/R('.28')).sqrt()*R('-4.48').exp()
    assert weight*squares.sqrt() < R('1.87')
    # Young inequality with parameter 1/25. Use the slightly larger
    # round constants so the matrix representation is independent of
    # any binary64 conversion of the auxiliary numbers.
    price = (R('1.04')*R('49.102')**2+26*R('1.87')**2).sqrt()
    assert 26*187**2 == 909194 and price < R('50.975')
    translations = norm(slopes.tolist()[0]+slopes.tolist()[1]+slopes.tolist()[2])
    assert translations < R('.5')
    radius = R(-32).exp()
    assert translations + 20*radius/A.sin() < R('.51')
    assert (1+R('.175')**2).sqrt() < R('1.02')
    area = 5*PI*(R('1.001')*radius)**2
    volume = 12*R('1.02')*R('.51')*area+R('1e-32')
    assert volume < R('1.6e-26')
    return dict(status='[PROVED] formal v2 material and volume, without admissibility',
                U=32,columns=797,gradient_frobenius=bounds,
                total_gradient_frobenius=upper(squares.sqrt()),
                sector_cost=upper(weight*squares.sqrt()),translations=upper(translations),
                matrix='repair.cone_tail.material_upper_matrix including its spectral error',
                matrix_multiplier='1.04',identity_addend='90.9194',
                material_norm_upper=upper(price),volume_upper=upper(volume),
                strong='[OPEN] sector-linear strong residual plus pressure')



def affine_test(bundle,jets,slopes,E):
    """Check the terminal prescription on the welded mirror and triple."""
    import c1_curves_and_traces as g
    g.init(*driver_data())
    def jet(f,r):
        face,normal,rays,V=jets[f,r]
        C=[v*slopes for v in V]
        if (f,r)==(1,1):rays=rays[::-1]
        tangent=M([(face*M([t]).transpose()).entries()[:2] for t in rays])
        grad=[
            tangent.inv()*M([c.tolist()[j] for c in C]) for j in range(3)]
        ambient=face.transpose()
        D=(-C[0]/3-C[1])*(1/A.sin())
        return (normal,ambient,grad,D)
    n,_,_,D=jet(0,2)
    t=1-R((1,-45))
    h=R((1,-50))
    def point(k,c):
        models=list(g.candidates(k,c,h,32))
        assert len(models)==1
        return [x.eval(R(0)) for x in models[0][0]]
    corner=g.A
    def motion(P,name,j):
        delta=add(P,mul(-1,corner))
        y=(M(g.frames[name])*M([delta]).transpose()).entries()[:2]
        _,_,B,_=j
        return M(g.frames[name]).transpose()*M([(M([y])*v).entries() for v in B])
    def mx(x):
        values=[abs(a) for a in x]
        j=max(range(len(x)),key=lambda i:float(values[i]))
        return j,values[j]
    P=point('12',t)
    mirror=motion(P,'12',jet(0,2)).tolist()[0]
    triple=point('48',1-t)
    gap=motion(triple,'b',jet(0,2))-motion(triple,'2',jet(1,1))
    assert abs(mirror[122])>R('2.26e-27')
    assert abs(gap[2,23])>R('4.86e-26')
    # e48: take a second point so that even the common -32 subcap
    # is tested. Its arclength is the prefix stored in P9-A.
    t48=R((1,-46))
    prefix,=[z for z in P9['tables']['48'] if z[:2]==[1,-46]]
    s48=R(prefix[2]).union(R(prefix[2]+prefix[3]))/10**40
    assert s48/(1-s48/R('.415'))<R(-32).exp()
    h=R((1,-52))
    P48=point('48',t48)
    gap48=motion(P48,'b',jet(0,2))-motion(P48,'2',jet(1,1))
    assert abs(gap48[2,23])>R('1.55e-26')
    log('affine x12 and z48 defects',abs(mirror[122]),abs(gap48[2,23]))
    def length(t):
        m,e=[int(x) for x in t.man_exp()]
        row,=[v for v in P9['tables']['12'] if v[:2]==[m,e]]
        return R(row[4]).union(R(row[4]+row[5]))/10**40
    L=R(P9['branches']['12']['length'][0]).union(R(P9['branches']['12']['length'][1]))
    s=length(t)
    d=s/(1-s/L)
    log('cap e12',d,'u',d.log())
    rhs=(1-t)-d*abs(jets[0,2][2][0][1])/g.bk
    longitudinal=abs(rhs*slopes[0,172])
    assert d<R(-32).exp() and longitudinal>R('1.4e-27')
    panels=0
    total=[R(0)]*356
    for job in g.jobs():
        if job[:2]!=('12',1) or not 2**-47<=job[2]<2**-45:continue
        k,pack,why=g.execute(job)
        assert pack,why
        for panel in g.decompress(pack):
            panels+=1
            left=length(panel['c']-panel['h']/2)
            right=length(panel['c']+panel['h']/2)
            s=left.union(right)
            r=s/(1-s/L)
            rho=s*(1-s/L)
            assert r<R(-32).exp()
            v=M(g.frames[k])*M([[x[0] for x in panel['V']]]).transpose()
            x,y,z=v.entries()
            p=panel['g'][k][0][0]
            q=(z-p*x)/y
            N=unit([-p,-q,R(1)])
            diff=add(mul((1+r/L)**2,N),mul(-1,n))
            Y=(M([diff])*D).entries()
            dx=((left/(L-left))/(right/(L-right))).log()
            assert dx>0
            for j,a in enumerate(Y):
                total[j]+=a.abs_lower()**2*dx/rho
    a=[v.sqrt() for v in total]
    log('cap linear L2 lower',mx(a[:350]),mx(a))
    assert panels==32 and a[73]>R('3e-5') and a[352]>R('.001')
    # Re24 input in slot 73 has zero 12 target. Remove the full
    # localized cone reserve before normalizing by the input Gram.
    tail=(a[73]-R('1e-7'))/R('1.000000000001')
    assert tail>R('3e-5')
    for f,r in jets:
        V=jets[f,r][-1]
        assert all(norm((v*slopes).entries())<10 for v in V)
    assert norm(slopes.entries())<10
    return dict(status='[PROVED] both affine prescriptions rejected',
                physical=dict(t12='1-2^-45',column12=122,x12_abs_lower=lower(abs(mirror[122])),
                              t48='2^-46',column48=23,b_minus_2_z_abs_lower=lower(abs(gap48[2,23]))),
                sector_linear=dict(t12='1-2^-45',column=172,y12_gauge_abs_lower=lower(longitudinal),
                                   panels=panels,delta_t=['2^-47','2^-45'],
                                   column73_tail_L2_lower=lower(tail),column352_tail_L2_lower=lower(a[352])),
                joint_tail=sector_material(jets,slopes),edge=bubble_point(bundle,jets,slopes,E))


def tips(bundle):
    a,b,s,om,phi = [sum(R(float.fromhex(x)) for x in row)
                    for row in read(SURROGATE)['jet_qd4_hex'][:5]]
    o = R(0)
    d,e,l,p = (R(t).rsqrt() for t in [2,3,5,6])
    # P9-A welded first jets. Columns of R48 are the Householder complement.
    F = [M([[-2*l,o,l],[o,1,o],[l,o,2*l]]),M([[-d,o,d],[-e,-e,-e],[-p,2*p,-p]])]
    rot = M([[0,0,1],[1,0,0],[0,1,0]])
    V = [o,b,a]
    chord = [s-t for t in V]
    c24 = [o,b-R('.5'),a-1]
    v = unit(add(unit(chord),[1,0,0]))
    C48 = (eye(3)-2*M([v]).transpose()*M([v])).tolist()
    B = {'48':C48[1:], '24':[unit(cross([1,0,0],c24))], '12':[[o,o,R(1)]]}
    # Lower bound used in the D-arm subtraction.
    assert norm((F[1]*M(B['24']).transpose()).entries()[:2]) > R('.4')
    i = [e]*3
    j = add(mul(-R(1)/3,i),mul(R(8).sqrt()/3,add(mul(phi.cos(),F[1].tolist()[0]),
                                                        mul(phi.sin(),F[1].tolist()[2]))))
    x = [o, om.cos(), om.sin()]
    y = [o, (om-A).cos(), (om-A).sin()]
    z = [2*p, -e*(om-A/2).cos(), -e*(om-A/2).sin()]
    cyc = lambda r: r[-1:]+r[:-1]
    rays = [[(cyc(z), cyc([-z[0],*z[1:]])), (j,cyc(j)), (x,z)],
            [([o,-e,-2*p],[2*p,e,o]), (y,z), (i,j)]]
    # Directed reference edges 0,1,2. Physical parameter at the start.
    legs = [[('48',0),('48',1),('12',1)], [('24',0),('48',0),('8',1)]]
    # Output slope matrix acts on ten columns (3 translations, 7 inward derivatives).
    Id = eye(10).tolist()
    Av = M([[o]*10,Id[0],Id[1]])
    Uv = M([mul(e,Id[2])]*3)
    Z0 = M(3,10)
    tips = [[rot*Av,Uv,Av],[Z0,Av,Uv]]
    jets, ft = {}, {}
    for f in range(2):
        par = M([[1,0,0],[0,-1,0],[0,0,(-1)**f]])
        motion = [F[f]*u for u in tips[f]]
        motion += [par*motion[2],par*motion[1]]
        for r in range(3):
            n = unit(cross(*rays[f][r]))
            n = (F[f]*M([n]).transpose()).entries()
            if n[2] < 0:
                n = mul(-1,n)
            assert n[2] > R('.98')
            velocities, vector = [], []
            for sign in (1,-1):
                edge = r if sign == 1 or r == 0 else r-1
                key,side = legs[f][edge]
                if sign == -1 and r:
                    side = 1-side
                fr = F[f]*(rot if (f,edge) == (0,0) else eye(3))
                if r == 0 and sign == -1:
                    fr = par*fr
                L = motion[(r+sign)%5]-motion[r]
                if key == '8':
                    speed = 2*points()[1][2][1]
                else:
                    idx = {'12':[3], '24':[4+side], '48':[6+2*side,7+2*side]}[key]
                    L += fr*M(B[key]).transpose()*M([Id[j] for j in idx])
                    if key == '12':
                        speed = 2*b/abs(x[1])
                    elif key == '24':
                        speed = points()[1][1][1]/abs(dot(y if side else rays[1][0][0],F[1].tolist()[1]))
                    else:
                        speed = dot(chord,chord)/abs(dot(j if side else z,chord))
                assert R('.3') < speed < R('.61')
                vector.append(L*(1/speed))
                velocities.append(M([n])*vector[-1])
            jets[f,r] = F[f], n, rays[f][r], vector
            for h in [0,1]:
                ft[f,r,h] = (-velocities[h]/3-velocities[1-h])*(1/A.sin())
    P = M([[d,-d,o],[p,p,-2*p]])
    def triple(rows):
        return (P*M([u.entries() for u in rows])).tolist()
    E = M([ft[0,2,0].entries(),ft[1,0,0].entries(),ft[1,1,1].entries()] +
          triple([ft[0,2,1],ft[1,1,0],-ft[0,0,0]])+
          triple([ft[0,1,0],ft[1,2,1],-ft[0,1,1]]))
    axes = []
    for y0,cids in zip(dyadic(bundle['axes']).tolist(), [[4],[3,5,6,7],[3,5,6,7],[3,5,6,7],[8,9]]):
        # Choose the image basis by Gram-Schmidt on the projected proposals.
        B = M([[row[j] for j in cids[:-1] if cids != [4]] or [row[4]] for row in E.tolist()])
        t = (B*(B.transpose()*B).inv()*B.transpose()*M([y0]).transpose()).entries()
        for r in axes:
            t = add(t,mul(-dot(t,r),r))
        axes.append(unit(t))
    axes = M(axes)
    assert sym_upper(axes*axes.transpose()-eye(5)) < R('1e-40')
    assert max(v.abs_upper() for v in ((eye(7)-axes.transpose()*axes)*E).entries()) < R('1e-40')
    Tr = bundle['trace'].view('<f8')
    slopes = dyadic(bundle['trace'][:3]).tolist()
    for k in ['12','24','48']:
        ids = bundle['ids_'+k]
        for side in ([0] if k == '12' else [0,1]):
            for row in ids:
                ind = row[:13 if k == '12' else 25]
                factors = [(-1)**j if k == '12' else
                           ((-1)**(j//2))*(1 if j%2 == 0 or side else -1) for j in range(len(ind))]
                slopes += (M([factors])*M(Tr[ind].tolist())).tolist()
    check = affine_test(bundle,jets,M(slopes),E)
    target = M([[int(j == 350+i) for j in range(356)] for i in range(5)])
    residual = axes*E*M(slopes)-target
    err = norm(residual.entries())
    log('tip residual Frobenius',err)
    assert err < R('.01')
    return dict(status='[PROVED]', terminal_check=check, axes=pack_rect(axes), residual=pack_rect(residual),
                frobenius_upper=upper(err), support=[0,356])


def pack_rect(x):
    z = fixed_mat(x.mid(),166)
    return dict(shape=[x.nrows(),x.ncols()], exponent=-166, integers=[[str(v) for v in row] for row in z.tolist()],
                error_frobenius=upper(norm((x-scale(z,166)).entries())))


def gl(a,b,n):
    v,h = (a+b)/2,(b-a)/2
    assert h > 0
    return [(v+h*x,h*w) for x,w in (R.legendre_p_root(n,j,weight=True) for j in range(n))]


def mask(t,dt):
    return (1-t**3*(10-15*t+6*t*t), -30*t*t*(1-t)**2*dt,
            -60*t*(1-t)*(1-2*t)*dt**2)


def prod2(q,p):
    return [q[0]*p[0], q[1]*p[0]+q[0]*p[1], q[2]*p[0]+2*q[1]*p[1]+q[0]*p[2]]


def edge_panels():
    # Shared positive half-axis. Both input parities are restored exactly.
    L = [R(P9['branches'][s]['length'][0]).log().mid() for s in ('12','24','48')]
    cuts = sorted([R(0), R(5)]+[(v-R(t).log()).mid() for v in L for t in ('.01','.03')])
    assert cuts[1] > R('2.5') and cuts[-2] < 5
    assert all(R(b['length'][1])-R(b['length'][0]) < R('1e-24') for b in P9['branches'].values())
    one = (R(1),R(0),R(0))
    for a,b in zip(cuts+[R(32)],cuts[1:]+[R(32),R(33)]):
        n = 416 if a == 5 else 192 if a == 0 else 144
        tau = R('.5')
        y = (b-a)/2*tau.sinh()
        # Ellipse sup for H2 and continuous Fourier rows. On the one
        # long panel the cap is constant. On short ones |t| < 2.
        q = 4*(b-a)*R('1e24')*(28*y-2*n*tau).exp()/(1-(-tau).exp())
        assert q < R('1e-22'), (a,b,q)
        for x,w in gl(a,b,n):
            chi = mask(x-32,R(1)) if a == 32 else one
            coeff = [mul(-1,chi)]
            m = (-x).exp()
            power = [(1+m)**3, -3*m*(1+m)**2,3*m*(1+m)*(1+3*m)]
            for ell in L:
                u = (x-ell+R('.03').log())/R(3).log()
                z = one if u > 1 else [R(0)]*3 if u < 0 else add(one,mul(-1,mask(u,1/R(3).log())))
                h = add(prod2(power,z),mul(-1,one))
                coeff.append(prod2(h,chi))
            yield x,w,coeff


def basis_synthesis(data, frame, grid):
    # 192-bit factors are contracted before rounding. No periodic extension.
    B = [[],[],[]]
    for r,row in zip(data,frame.tolist()):
        for j in range(3):
            g = r[1]**j*r[2]*r[4]/PI.sqrt()
            B[j].append([fixed(g*z,162) for z in row])
    T = Z([a+b+c for a,b,c in zip(*B)])
    out = []
    for start in range(0,len(grid),64):
        P = []
        for x,_,_ in grid[start:start+64]:
            sc = [(x*r[1]).sin_cos() for r in data]
            P.extend([[fixed(v[j],188) for v in sc] for j in [1,0]])
        E = scale(Z(P)*T,350).tolist()
        for a,b in zip(E[::2],E[1::2]):
            out.append(([a[:113],mul(-1,b[113:226]),mul(-1,a[226:])],
                        [mul(-1,b[:113]),mul(-1,a[113:226]),b[226:]]))
    assert len(out) == len(grid)
    return out


def edge_moments(data, frame):
    # Reference flux: exact band targets on ALL fibers and the exact
    # primary conormal response on the deep part. Enclose other terms
    # separately in H2. K=2 is sufficient for a rejection certificate.
    grid = list(edge_panels())
    log('whole-edge nodes',len(grid))
    jets = basis_synthesis(data,frame,grid)
    Y = M([v[:50] for v in frame.tolist()])
    weights = [r[2]*(1+r[1]**2).sqrt() for r in data]
    full2 = scale(fixed_mat(Y,168).transpose()*fixed_mat(M([mul(a,v) for a,v in zip(weights,Y.tolist())]),168),336)
    # Components 0...49 are the 50 shared middle functions. Three copies
    # of the deep main response use their distinct lengths. Each of the
    # seven row restrictions below selects a 113-column submatrix.
    low = gl(R(0),R(2),192)
    assert 8*R('1e24')*(66*R('.5').sinh()-192).exp()/(1-(-R('.5')).exp()) < R('1e-22')
    values = []
    for parity in [0,1]:
        lower,whole,fun = [],[],[]
        for (x,w,cs),pair in zip(grid,jets):
            y = pair[parity]
            for j in range(3):
                u = (w*(4 if j==1 else 2)).sqrt()
                if x < 32:
                    lower.append([fixed(u*z,172) for z in y[j][:50]])
                v = []
                for i,c in enumerate(cs):
                    v.extend(sum(math.comb(j,t)*c[t]*y[j-t][l] for t in range(j+1))
                             for l in (range(50) if i == 0 else range(50,113)))
                whole.append([fixed(u*z,172) for z in v])
                if j == 0:
                    fun.append([fixed(2*w*z,172) for z in v])
        lower,whole,fun = Z(lower),Z(whole),Z(fun)
        half = full2-scale(lower.transpose()*lower,344)
        # Even pairs and odd pairs. Off-parity entries vanish on the full line.
        log('uncancelled H2 tail trace',parity, half.trace())
        assert half.trace() > R('.1')
        a = Z([[fixed((k*x).sin() if parity else (k*x).cos(),188) for x,_,_ in grid] for k,_ in low])
        y = scale(a*fun,360).tolist()
        def spectral(degree):
            vals = Z([[fixed(z*(w/PI).sqrt()*(1+k*k)**R(degree),170)
                       for z in row] for (k,w),row in zip(low,y)])
            return scale(vals.transpose()*vals,340)
        low32,low2 = spectral('.75'),spectral('1')
        h2 = scale(whole.transpose()*whole,344)
        tail2 = h2-low2
        bound = low32+tail2/R(5).sqrt()
        assert bound.trace() > 0 and tail2.trace() > 0
        values.append(dict(parity=['cos','negative_sin'][parity],
                           tail_H2_full_minus_inner=pack_ball(half,158,R('1e-12')),
                           tail_H2_operator_squared=upper(sym_upper(half)+R('1e-12')),
                           band32=pack_ball(low32,158,R('1e-12')),
                           band2=pack_ball(low2,158,R('1e-12')),
                           complete2=pack_ball(h2,158,R('1e-12')),
                           finite_upper=pack_ball(bound,158,R('3e-12')),
                           finite_norm_upper=upper((sym_upper(bound)+R('3e-12')).sqrt())))
    return dict(status='[PROVED] leading part, exact continuous Fourier moments with ball remainder',
                order=['mid50','deep12','deep24','deep48'], matrix_dimension=239, half_axis_nodes=len(grid),
                K=2, spectral_GL=192, inner=[-32,32], outer=[-33,33], blocks=values)


def driver_data():
    """Reconstruct the pinned P9-A coefficients in the active interpreter."""
    import c1_curves_and_traces as g
    import mpmath as mp
    scripts = str(g.ROOT / 'experiments/scripts')
    if scripts not in sys.path:
        sys.path.insert(0, scripts)
    import s20v2_gate20a2a_certify_surrogate as gate

    mp.iv.prec = mp.mp.prec = 224
    files = [gate.SURROGATE_JSON, gate.LTPS_JSON, gate.OUT_JSON]
    assert [sha(path) for path in files] == g.SHA
    data, lt, archive = map(read, files)
    orbit, check = gate.build_exact_ltps_iv(data, lt)
    assert archive['status'] == check['status'] == 'PASS'
    co = [[[list(k), [list(map(int, w)) for w in z._mpi_]] for k, z in orbit[o][i].items()]
          for o, i in g.SITES]
    sp = [{k: v.tolist() if hasattr(v, 'tolist') else v
           for k, v in gate.build_face_ring_spec_arrays(data['ansatz'], f).items()} for f in (0, 1)]
    return [data, sp, co]


def arm_init(args):
    global curves
    import c1_curves_and_traces as curves
    curves.init(*args)


def arm_job(job):
    k, data, reason = curves.execute(job)
    assert data is not None,reason
    result = []
    for p in curves.decompress(data):
        t = p['c']+R(0,p['h']/2)
        b = ((1-t)/2 if k=='12' else t.min(1-t)).abs_upper()
        speed = p['speed']*(2 if k=='12' else 1)
        assert R('.39') < speed < R('.6')
        vals = [norm([(v[j]*(2 if k=='12' else 1)**(j+1)*math.factorial(j)).abs_upper()
                      for v in p['V']])*b**(R(j)-R('.64')) for j in (1,2)]
        assert all(v < 10 for v in vals)
        result.append(list(map(upper,vals)))
    return result


def curve_guard(workers):
    import c1_curves_and_traces as g
    args = driver_data()
    jobs = list(g.jobs())
    assert len(jobs)==P9['initial_panels']
    with get_context('spawn').Pool(workers, initializer=arm_init,initargs=(args,)) as pool:
        rows = [pair for block in pool.imap(arm_job,jobs,4) for pair in block]
    assert len(rows)==sum(P9['branches'][k]['panels'] for k in ['12','24','48'])
    assert max(max(r) for r in rows) < .1
    return dict(status='[PROVED]',regular=len(rows),orders=[2,3],scaled_curve_derivatives=list(map(max,zip(*rows))))


def inspect_design(bundle):
    shapes = dict(axes=(5,7), radial=(76,75), trace=(1450,356), frame=(198,113), complement=(198,85))
    limits = dict(axes=2, radial=3*10**7, trace=3, frame=2, complement=2)
    for f in range(2):
        for i,n in enumerate((36,30,4326-24*f)):
            key = f'field_{f}_{i}'
            shapes[key],limits[key] = (n,356),1
            key = f'bubble_{f}_{i}'
            shapes[key],limits[key] = (714 if i else 357,441),R('1e-8')
    repair=json.loads(bundle['repair_schema'].tobytes())
    assert repair['version']==2 and repair['status']=='REJECTED'
    assert repair['chi_far']==[15,20,0,0,0,0,35,-84,70,-20]
    assert repair['cone']==[0,350,356,797] and repair['scalar']==[350,356]
    for f in range(2):
        for i in range(3):
            for j in range(1+f if i==0 else 1,9,2 if i==0 else 1):
                key=f'far_{f}_{i}_{j}'
                shapes[key],limits[key]=(57,356),R('.08')
    rank = [1,0]
    prev = [0,0]
    for j in range(1,47):
        nxt = [(j-k)//2+1 for k in (0,1)]
        for k in (0,1):
            key = f'poly_{j}_{k}'
            shapes[key] = (sum(rank)+rank[k]+prev[k],nxt[k])
            limits[key] = 10
            mat = dyadic(bundle[key])
            assert all(sum(map(abs,row)) < 10 for row in mat.transpose().tolist())
        prev,rank = rank,nxt
    for key,shape in shapes.items():
        a = bundle[key]
        assert a.shape == shape and a.dtype == np.dtype('<u8')
        # Every finite binary64 bit pattern defines an exact dyadic here.
        # Comparing unsigned magnitudes also rejects infinity and NaN.
        u = int((a & np.uint64((1<<63)-1)).max())
        assert u < 0x7ff0000000000000
        assert R(float(np.uint64(u).view('<f8'))) < limits[key]
    c = 4
    p = 617
    for e in ['12','24','48']:
        rows = []
        for _ in range(2 if e == '48' else 1):
            n = 13 if e == '12' else 25
            t = c+n
            m = 0 if e == '12' else 75
            r = 0 if e == '12' else 119
            rows.append([*range(c,t), *range(t,t+75), *range(t+m,t+m+75),
                         *range(p,p+119), *range(p+r,p+r+119)])
            c,p = t+m+75,p+r+119
        assert np.array_equal(bundle['ids_'+e],rows)
    assert (c,p)==(617,1450)
    assert set(bundle.files)==set(shapes)|{'ids_12','ids_24','ids_48','schema','repair_schema'}
    return dict(status='[PROVED] finite dyadics, v2 rejected', repair=repair,
                sha256=sha(DESIGN), schema=json.loads(bundle['schema'].tobytes()), shapes=shapes,
                bytes=DESIGN.stat().st_size, volume_column=355)


def analytic_fields():
    # See report for tensor, Cauchy, product and chain-rule majorants.
    nu = PI/A
    assert nu > R('1.644')
    assert (A*R('1.64')).sin() > R('.007')
    assert R(10)**46*32*6000*60*100*(10**4)**3 < R('1e69')
    assert 3*10**7*60*75*22*76 < 10**15
    # Continuous Gaussian shifted-line moments. |k|^m on the pair of halves.
    sig = R('.23')
    moments = [R(1),(2/PI).sqrt()/sig,1/sig**2,2*(2/PI).sqrt()/sig**3]
    packet = (R('.14')*R('21.5')+sig**2*R('.14')**2/2).exp()*300*sum(
        math.comb(3,j)*2**(3-j)*v for j,v in enumerate(moments))
    assert packet < R('1e7')
    # Bound first-order trial output beyond |x|=700. This is independent
    # of the bulk guard set and of any fit conditioning.
    s = R(-700).exp()
    assert R('1e69')*(2*s)**R('.36') < 1
    point = R('1e34')
    far = point*(s**R('.14'))/R('.14').sqrt()
    assert far < R('1e-6')
    # Bound all derivatives on either face. t is radius in the reference
    # pentagon. Use the lower singular value .01, including at a corner.
    K = R('1e25')
    H = R('1e70')
    inv1 = R(100)
    inv2 = K*inv1**3
    inv3 = K*inv1**4+3*inv2**2/inv1
    D = H*max(1,inv1,inv2+inv1**2,inv3+3*inv1*inv2+inv1**3)
    # Global normalized angle derivative envelope via arclength.
    angle = D*R('1e12')
    assert angle < R('1e149')
    # Independent cutoff far enough for the analytic cylinder bound for
    # middle powers, log powers and shifted packets to be inexpensive.
    U = 1850
    u = R(-U).exp()
    assert 100*u < R('1e-500') and 100*u*K < R('1e-100')

    assert K*(1000*u)**R('.64') < R('1e-50')
    assert 1000*R('-20.48').exp() < R('.01')
    assert max(R(z) for z in read(HERE/'c1_caps_strips_cert.json')['weld'])*4 < R('1e-5')
    # On these cylinders t/r in [.01,1000]. 10^18 includes copies,
    # coordinate conversions, all 0:3 rows and angular integration.
    angular_price = R('1e18')*u**R('.14')/R('.28').sqrt()
    mid = angular_price*H
    strong = mid*10**8
    packet_tail = angular_price*R('1e30')
    assert mid < R('1e-4') and strong < R('1e-5')
    # Fitted bubble: reference radius t <= 1000 r, v=log(t/.015).
    # Include the normalized t^-1.5 weight, all three derivatives, rim,
    # angular polynomials, C and the worst global inverse bounds.
    T = 32
    h = R(T)-(R(1000)/R('.015')).log()
    width = R('.26')
    g = (h-10)/width
    assert g > 40 and g/width-3/(width*g)-R('1.5') > 10
    bubble = R('1e135')*(1+g)**3*(-g**2/2+R('1.5')*h).exp()
    assert bubble < R('1e-40')
    return dict(status='[PROVED]', U=U, material=upper(mid), packet_material=upper(packet_tail),
                strong=upper(strong), volume=upper(10*mid*(2*u)**R('2.5')) if 10*mid*(2*u)**R('2.5') > R('1e-300') else '1e-300',
                gaussian_shift='.14', gaussian_bubble_U=T, bubble_all_rows=upper(bubble),
                far_trial_angle_L2=upper(far), far_X=700,
                all_mid_trial_H2=upper(angle))


def lower_gram(fourier, trial, test, tip, deep):
    # Upper form. Let B be the exact block diagonal leading finite
    # reference, padded by zeros in the six scalar input columns. Cross
    # terms with all uncertain rows are retained by operator inequalities.
    b = max(R(x['finite_norm_upper']) for x in fourier['blocks'])
    tail2 = max(R(x['tail_H2_operator_squared']) for x in fourier['blocks'])
    # Reflected even/odd tails are H2-orthogonal. Integer product rule.
    outside = 11*tail2.sqrt()
    # Common and shape, including both ends. No periodic continuation.
    shape = max(map(R,G['S']))
    ell = max(map(R,G['ell']))
    # Each log derivative through 2 of the product of the two masks
    # and the power is <= 200. Side derivative of E costs <=16 in band.
    extra = 4*200*16*R('9.614')*(shape+16*ell)+R('1e-10')
    # Include full physical trial upper enclosures on both sides of
    # the partition. Both norms enter before the fractional triangle.
    m0 = R(trial['all_mid_trial_H2'])
    # The bubble is unprojected and zero-trace but its conormal is
    # generally nonzero. Apply the same global jet majorant separately.
    bubble = m0
    d0 = extra+R(deep['localized_angle'])+bubble
    assert R(trial['far_trial_angle_L2']) < R('1e-6')
    assert R(deep['localized_angle']) < R('1e-6')
    assert R(trial['bubble_all_rows']) < R('1e-40')
    q = R(test['lower'])
    assert q > R('.50')
    # Check the obstruction against the explicitly requested P7-A pricing.
    t = R('85.686')/(1-norm([R('.170458'),q]))
    cost = norm([26+R('42.2')*t,t])
    assert cost > 7418
    assert R(math.floor(float(cost.lower()))-1) < cost
    # G <= G_tip + 2B + 4 diag( (m0+outside)^2, d0^2 ).
    price = (2*b**2+4*max((m0+outside)**2,d0**2)+R(tip['frobenius_upper'])**2).sqrt()
    return dict(status='[PROVED] two-sided enclosure, rejection',
                dimension=797, includes_volume=False, finite=fourier,
                upper_form='tip.T tip + 2 B + diag(mid_inflation I356, deep_inflation I441)',
                mid_inflation=upper(4*(m0+outside)**2), deep_inflation=upper(4*d0**2),
                untapered_mid_target_H2=upper(outside), deep_shape_common_H2_finite=upper(extra), bubble_H2_global=upper(bubble),
                tip=tip, witness=test, lower_operator_norm=test['lower'],
                upper_operator_norm=upper(price*R('1.000000000001')),
                pricing_at_Z0_F0_lower=math.floor(float(cost.lower()))-1)


PINS = {
    'p7a_decoupled_slepian_theorem.md': '05c2960f773cb10881eacb2876a639d4462fa04cc11127df6a88bc18b3ef101a',
    'verify_p7a_slepian_budget.py': '555df7913ffa7f4e2c5d27a25da0a0cebb57bab5a5f128a5abeb20a07404d133',
    'p7a_slepian_budget.json': '409a2dc3d8b525541b5d34589361538a3d19b128cfec827afc915686c18e7da4',
    'p8a_exact_797_closure.md': '3203be92dd6a94eeda4c937e368efaca45d30caee4523517b6f0cff3c1ebc000',
    'proto_p8a_exact_797_solver.py': '5fe6726b9e1996fd86d0b9f6c93bb8fb455b80f68d7e1036be22fd937d937115',
    'p8a_797_results.json': '13efba371143cfff0d13c04c0924e14c03c67bf42727b102a5ffdbebbcb51421',
    'p8b_169bit_cert_blueprint.md': 'd8dfb29e348c49020aca7c4b38689ecde4a7410857eddfca16887bf1fac97e8b',
    'cert/c1_curves_and_traces.py': '9c200695c939ef9a9bfee1dc48f4cadb89d9369e92cc19262854e60c134a63ff',
    'cert/c1_curves_cert.json': '801fb09b99a09224eefe4b2658b4423237345094bc652559a6536bf8b399b626',
    'cert/c1_curves_report.md': 'a9d36cbd0cae3b5a7714c2752d96d34d83c3de4cad999f1795f7007d7842a210',
    'p6a_chart_results.json': '8aa9f1a9ce1ab38080f8ecacca0318edf5b510e60fc4e9a1fb70670370f5f575',
    'cert/c1_caps_strips_and_c2_tile.py': '228c181f1ace4a3725605efc0d8d991f707614fe6b2b11150f62929cec05c229',
    'cert/c1_caps_strips_cert.json': 'b7058e8f07c2715a41ad062470515bed9dc3f339e899eadfbaee5acaf6f0ff0e',
    'cert/c1_caps_strips_report.md': '2429de21c244b9aef366148b656e3c041276da178d89f1f24c128bdbe49ce95b',
    'cert/c2_trial_design.npz': 'd4a97b18aa5616a05e3d64344620fc5a741b603857bd4cb35a84b94fa2905692',
    'brief_p10c1v2_mid_far_cone_repair.md': 'f36bcc79b392be7989eff5c68a880be0387e5745c3727be32749bfe96213a864',
    'verify_p8b_interval_pilot.py': '11ba482e46c2fb0e9782b515ae5c11e88a64c25c0297a53767b98e6c250bc080',
    'proto_p4a_1d_schur_test.py': '4d87433bd50648016c58551bb24a8774a3be2dfc706fe74a9d20e8d5d9dbf72b',
    'proto_p5a_enriched_preimages.py': '7f400fe4d3ca3788c9136bee2b98905f70d5e09ed3515af5519ecd587e9030c3',
    'proto_p6b_hybrid_P_span.py': 'b4bb667d034ebb9a9d9ed739c6a6c219f6e0b1bd6342be7261dde23feefae72d',
    'proto_p7b_slepian_preimages.py': '682bb4bc110f535c5cb6591dcb6943db30270f2e73fbed37c5d98c144dc6e32b',
    'p5a_preimage_results.json': 'bf8c9b4af51501c6355ec07d737051380ba28b4ea0538e6de58ae7af32d36c7e',
    'p4a_schur_spectrum.json': '77a286ac260259afc6be10c79fa14f1e50adf77fd29f0a3fcfce9e1327748cc7',
    'p5b_continuum_compact_K_proof.md': 'fbdc2aa76f2f098f7b495a1a5743083066155db584a0b7711c524f03624e6c28',
    'p6a_actual_charts_audit.md': '43e4e30a76980190b486583cc1467d3e8ba3d9f744cdc5f468b3d04301fa8d36',
    'p4a_explicit_Q_and_compact_K_spec.md': '279b83aba098285ed1353d66596b123bf836c50dd5409e05410d12d441783ad3',
    'p3a_sharp_tier1_and_K_budget.md': '67acebaf3e2d8d695555e494405e3c7a113daaa5124cfa0fef742d16949e0a5a',
    'core_lemma_h52_dtn_audit.md': 'a06a075c77dab2528b097436fa51750cc4b0b28ae11ea3d5a722ad6941fb4d6e',
    '../experiments/scripts/s20v2_gate20a2a_certify_surrogate.py': '2ab57457a01807732a910901faed0255eb1a0a5b7458d7c84214a028697ac777',
}


def reference_point(f,x,y,edge):
    """Exact reference-map value away from vertices, for downstream evaluation.

    edge(f,i,t) returns the welded planar position in reference order.
    The caller supplies the P9-A curve oracle, including reversals.
    Use the limiting jets at the five exact vertices.
    """
    v = points()[f]
    r = 1/(2*(PI/5).sin())
    p = [(r*(2*PI*j/5).cos(),r*(2*PI*j/5).sin()) for j in range(5)]
    d = []
    for i,(a,b) in enumerate(p):
        c,h = p[(i+1)%5]
        d.append(((c-a)*(y-b)-(h-b)*(x-a))/(2*PI/5).sin())
    B = [math.prod(d[(i+j)%5] for j in (1,2,3)) for i in range(5)]
    S = sum(B)
    assert S > 0
    w = [u/S for u in B]
    result = [dot(w,z) for z in zip(*v)]
    rho = [norm([x-a,y-b]) for a,b in p]
    for i in range(5):
        if f == 1 and i == 2:
            continue
        h = (i+1)%5
        assert rho[i] > 0 and rho[h] > 0
        t = rho[i]/(rho[i]+rho[h])
        secant = add(mul(1-t,v[i]),mul(t,v[h]))
        delta = add(edge(f,i,t),mul(-1,secant))
        result = add(result,mul(w[i]*d[i-1]/(t*(1-t)),delta))
    return result


def cone_symbol(site, k, u, theta, lengths):
    """Rows from the seven real fibers, before g(k) dk and r^1.5.

    Output keys v, H and E are trace, incident harmonic and incident planar
    extension symbols for an angular distance theta from this arm. The
    opposite arm is evaluated at alpha-theta. No discrete Mellin sum.
    """
    d,e = R(2).rsqrt(),R(6).rsqrt()
    P = M([[d,-d,0],[e,e,-2*e]])
    b,_,a = (M([q]) for q in P.transpose().tolist())
    if site == 'D':
        ids,link,channels = [1],M([[-1]]),[-1]
    elif site == 'U':
        ids,link,channels = [2,3],-b.transpose()*a-a.transpose()*b,[-R(1)/3,1]
    else:
        assert site == 'A'
        ids,channels = [0,1,2,3],[-1,-R(1)/3,1]
        link = M([[0,0,d,e],[0,0,-d,e],[d,-d,0,0],[e,e,0,R(2)/3]])
    n = len(ids)
    z = C(R('1.5'),k)
    B = [[C(0) for _ in range(n)] for _ in range(n)]
    for c in channels:
        Q = eye(n)
        for t in channels:
            if not R(c).overlaps(R(t)):
                Q = Q*(link-t*eye(n))/(R(c)-t)
        for j in range(n):
            for l in range(n):
                B[j][l] += Q[j,l]/(z*((A*z).cos()-c))
    rows = [[C(0) for _ in range(7)] for _ in range(n)]
    for j in range(n):
        for l,r in enumerate(ids):
            h = (I*k*(u-lengths[r].log())).exp()/(PI.sqrt()*(1+k*k)**R('.75'))
            rows[j][r] = B[j][l]*h
            if r:
                right = site=='U' or (site=='A' and r==1)
                rows[j][r+3] = rows[j][r]*(-I if right else I)
    ss = (A*z).sin()
    return {name:[mul(mult,v) for v in rows] for name,mult in [
        ('v',ss),('H',((A-theta)*z).sin()),('E',ss*(1-theta/A)*(-k*theta).exp())]}


def apply_volume(integrals, coefficients):
    """Integrals of 12(z-p.w) for the F1 local basis, before outer product."""
    assert coefficients.ncols()==797 and coefficients.nrows()==integrals.ncols()
    assert integrals.nrows()==1
    row = integrals*coefficients
    row[0,355] -= 1
    return row


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--verify',action='store_true')
    args.add_argument('--workers',type=int,default=6,choices=range(1,19))
    opts = args.parse_args()
    script = sha(Path(__file__))
    assert all(sha(ROOT/path)==v for path,v in PINS.items())
    assert P9['bits']==224 and P9['status']=='[PROVED]'
    assert sha(HERE/'c1_curves_and_traces.py')==P9['source_sha256']
    with np.load(DESIGN,allow_pickle=False) as bundle:
        manifest = inspect_design(bundle)
        gauge = transfer()
        proj,data,frame = prove_projector(bundle,opts.workers)
        tip = tips(bundle)
        rejection = tip.pop('terminal_check')
        joint = deep_gram(data,frame,joint=True)
        # The affine continuation charges in this calculation concern
        # the spatial Im24 regression witness only, not all of H^2.
        assert R(joint['material_norm_upper']) < R('49.102')
        assert R(joint['volume'])+R('1e-100') < R('1e-32')
        assert R(joint['localized_angle']) < R('5e-8')
        affine_far = R('1e7')*R(-98).exp()
        assert affine_far < R('1e-30')
        far = (R(joint['localized_angle'])+affine_far)*R('1.000000000001')
        assert far < R('1e-7')
        rejection['Im24'] = dict(status='[PROVED] old witness removed on formal v2 flux',
                                   support_abs_x_ge=700,normalized_witness_upper=upper(far))
        rejection['U'] = 32
        rejection['compact_rim'] = [-25,-10]
        rejection['angle_pass'] = False
        rejection['admissible'] = False
        rejection['full_trial_upper_gram'] = None
        rejection['cone_tail'] = joint
        rejection['material_scope'] = 'cone_tail plus sector-linear remainder via joint_tail'
        rejection['tip'] = tip
        test = witness(bundle)
        trial = analytic_fields()
        deep = deep_gram(data,frame)
        chart = wachspress()
        moment = edge_moments(data,frame)
    lower = lower_gram(moment,trial,test,tip,deep)
    log('edge bounds',lower['lower_operator_norm'],lower['upper_operator_norm'],
        'P7-A price lower at Z=F=0',lower['pricing_at_Z0_F0_lower'])
    log('checking welded derivative guards')
    chart['curve_guard'] = curve_guard(opts.workers)
    assert script == sha(Path(__file__))
    assert all(sha(ROOT/path)==v for path,v in PINS.items())
    assert R(trial['bubble_all_rows'])<R('1e-100')
    result = dict(status='[PROVED] rejection of v2 affine closure and frozen transition fit',
                  bits=224,integer_bits=192,flint='0.9.0',sha256=PINS,source_sha256=sha(Path(__file__)),
                  design=manifest,projector=proj,geometry=chart,deep_tail=deep,repair=rejection,
                  legacy_keys=['edge','other_tails','deep_tail'],
                  other_tails=trial,edge=lower,transfer=gauge,
                  volume='[OPEN] integrate 12*(z-p.w) on F1 in factored coordinates before subtracting e355',
                  global_hypotheses='[CONDITIONAL] bulk and standing P7-A hypotheses')
    out = json.dumps(result,sort_keys=True,indent=2,allow_nan=False)+'\n'
    if opts.verify:
        assert CERT.read_bytes()==out.encode(), 'certificate mismatch'
    else:
        CERT.write_text(out)
    log('verified' if opts.verify else 'generated',sha(CERT),'workers',opts.workers,
        'maxrss self',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'child',resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)


if __name__ == '__main__':
    main()
