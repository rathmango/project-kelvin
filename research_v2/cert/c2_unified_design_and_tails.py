"""P10-C1v3. Unified uncut trial. Stage one calculations are numerical."""
import argparse
import base64
import json
from functools import reduce
import math
import os
from pathlib import Path
import sys
import tempfile
import zlib

assert __debug__
if not __debug__:
    raise RuntimeError('assertions required')
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
LEGACY = HERE / 'c2_trial_design.npz'
N = 797
CUTS = {'A': (-10., -4.), 'B': (math.log(.01), math.log(.03)), 'C': (-14., -6.), 'D': (-14., -3.6), 'E': (-13., -4.), 'F': (-12., -3.55)}


def load_math(workers):
    global np, la, v, a, b, p, old, log, c, data, P, V, m
    os.environ['VECLIB_MAXIMUM_THREADS'] = str(workers)
    os.environ['OMP_NUM_THREADS'] = str(workers)
    import numpy as np
    import scipy.linalg as la
    import proto_p8a_exact_797_solver as v
    import verify_p6a_charts_and_budget as c
    a, b, p, old, log = v.a, v.b, v.p, v.old, v.log
    old.setup()
    a.degree = 46
    with np.load(LEGACY, allow_pickle=False) as archive:
        data = {t: archive[t].view('<f8') for t in archive.files if t in
                ('axes','frame','complement','radial') or t.startswith('poly_')}
        for key, items in a.ids.items():
            ids = np.stack([np.r_[l, r, s, old.extra[r[0]], old.extra[s[0]]] for l,r,s in items])
            assert np.array_equal(ids, archive['ids_'+key])
    a.RC = data['radial']
    a.recurrence = lambda n: [[data[f'poly_{j}_{i}'] for i in (0,1)] for j in range(1,n+1)]
    P = [len(a.planar_ids(h)) for h in range(2)]
    V = a.layout()[1]
    m = a.m
    assert m == 1450 and V == [4326,4302] and P == [36,30]


def bubble_range(f,i):
    base = V[f]
    return base+np.arange(*[(0,357),(357,1071),(1071,1785)][i])


def panels(rule,f):
    for i,zz,ww,jets in v.groups(rule,f):
        for j,(z,w,t) in enumerate(v.batches(zz,ww,jets,285)):
            with old.localize(f,i) as (r,h):
                glob = a.block(f,i,z,w,t,b.cache)
            geom = old.coords(f,i,z,w,t)
            jet,X,W,D,H = geom
            wave, mat, vol = old.wave(f,i,z,geom,h)
            S = np.r_[r,h]
            Y = a.layout()[0][f][i]
            idx = np.r_[S, m+np.arange(sum(P)), m+sum(P)+Y]
            cols = [glob['F'], wave, *[glob['L'][l][:,:P[l]] for l in range(2)], glob['L'][2]]
            integ = []
            if not f:
                integ = [glob['vol'],vol,*[glob['transport'][l][:P[l]] for l in range(2)],glob['volz'][0]]
            mask = abs(z-a.vertices[i]) < .015
            bubble = None
            if mask.any():
                bubble = old.bubbles(f,i,z,X)
                idx = np.r_[idx,m+sum(P)+bubble_range(f,i)]
                cols.append(a.operate(D[:,:,:,2],bubble))
                if not f:
                    integ.append(12*W@bubble[0])
            block = np.hstack(cols)
            del cols
            def material(l):
                basis = [glob['W'][l],mat[l]]
                if l != 2:
                    basis.append(glob['M'][l][:,:P[l]])
                else:
                    basis.append(glob['M'][f])
                    if bubble is not None:
                        basis.append((bubble*H[:,:,None]).reshape(10*len(z),-1))
                return np.hstack(basis)
            yield i,j,z,geom,block,idx,len(S),material,np.concatenate(integ) if integ else 0.,glob['jet']
            del block,glob,wave,mat,bubble


def assembly(folder,f):
    """Normal matrices with local indexing. The vertical solve includes 51 radial bubbles."""
    d = m+sum(P)
    n = d+V[f]+1785
    H = [np.zeros((m+l,)*2) for l in P]
    A = np.zeros((n,n))
    B = np.zeros((n-sum(P),)*2)
    vol = np.zeros(n)
    for i,j,z,geom,F,idx,s,material,row,tips in panels(0,f):
        if not j:
            log('assemble',f,i)
            r = idx[:tips.shape[1]]
            B[np.ix_(r,r)] += tips.T@tips
        if not f:
            vol[idx] += row
        A[np.ix_(idx,idx)] += F.T@F
        for l in range(3):
            t = np.r_[idx[:s],m+np.arange(P[l]) if l<2 else idx[s+sum(P):]-sum(P)]
            M = material(l)
            G = H[l] if l<2 else B
            G[np.ix_(t,t)] += M.T@M
            del M
        np.savez(folder/f'panel_{f}_{i}_{j}',idx=idx,F=F,z=z,jet=geom[0],w=geom[2],D=geom[3])
    plan = [old.solve(G[m:,m:],-G[m:,:m],1e-14) for G in H]
    E = np.vstack([np.eye(m),*plan])
    Gp = sum(G[:m,:m]+G[:m,m:]@L for G,L in zip(H,plan))
    R = A[d:,:d]@E
    Y = old.solve(A[d:,d:],-R,3e-13)
    Q = np.vstack([np.eye(m),Y])
    G = Gp+Q.T@(B@Q)
    I = E.T@(A[:d,:d]@E)+R.T@Y+Y.T@(R+A[d:,d:]@Y)
    np.savez(folder/f'build{f}',E=E,Y=Y,vol=vol,G=(G+G.T)/2,I=(I+I.T)/2,
             L=A[d:,d:],R=R,mat=B[m:]@Q,B=B[m:,m:])
    log('assembled',f,la.norm(Y),la.norm(I))


def setup_cone(folder,nk=448):
    global arms, frames, edge, k, amp, spec, link, nodes, order, lifts
    old.k,old.w,_,Q = v.fiber_samples(nk,data['frame'])
    spec = old.spectra(Q)
    k = old.k
    assert la.norm(Q.T@Q-np.eye(113)) < 1.e-11
    v.init_seed(Q)
    order = np.concatenate([np.r_[50*i:50*i+50,356+63*i:356+63*(i+1)] for i in range(7)])
    link = np.zeros((7,b.basis.shape[1],N))
    link[:,:,order] = b.traces.reshape(7,-1,791)
    amp = 1.5+1j*k
    edge = {key:c.Edge(key,b.cache) for key in c.KEYS+['8']}
    nodes = np.linspace(-30.,30.,1201)
    if not (folder/'axis.npy').exists():
        c.mp.dps = 72
        q = a.center()
        Z = edge['8'].pos(nodes)
        A = np.zeros((2,len(nodes),4))
        A[:,:,0] = Z.T
        A[1,:,0] = abs(A[1,:,0])
        J = q.ans.eval_h_t2d(q.ans.ctx,1,q.c_packs[1],*A,K=3,n_threads=8)[:,:,0]
        np.save(folder/'axis',J[:,1]*np.sign(Z[:,1]))
    edge['8'].p = c.spline(nodes,np.c_[np.load(folder/'axis.npy'),np.zeros(len(nodes))])
    for key,e in edge.items():
        slope = e.p(nodes)
        if key == '8':
            tau = np.tile([0.,1.],(len(nodes),1))
        else:
            tau = (e.ends[1]-e.ends[0])/e.L+(1-2*a.expit(nodes))[:,None]*e.rem(nodes)+e.rem(nodes,1)
        T = c.unit(np.c_[tau,c.dot(tau,slope)])
        e.T = c.spline(nodes,T)
        e.N = c.spline(nodes,e.side*np.cross(c.unit(np.c_[-slope,np.ones(len(nodes))]),T))
    arms,frames,lifts = {},{},{}
    # P6-A uses reverse order. Here theta=0 points to vertex i+1.
    u = np.linspace(-31.,-1.5,591)
    for f in [0,1]:
        for i in range(3):
            site = b.sites[f][i]
            frame = la.inv(b.metrics[f,i][0])@la.inv(a.tip(f,i,b.cache)[0])
            frames[f,i] = frame
            terms, lift = [],[]
            for h,(name,j,ref) in enumerate(reversed(c.ARMS[f][i])):
                e = edge[name]
                sig = 1-2*j
                x = sig*(u-np.log(e.L))
                vec = [1,1-2*ref]
                D = e.relative(x,j)*vec
                G = e.rho(x)[:,None]*e.N(x)[:,:2]*vec*(1-2*h)
                angle = h*a.alpha
                H = np.array([[np.cos(angle),np.sin(angle)],[-np.sin(angle),np.cos(angle)]])@frame
                terms.extend([D/np.exp(u[:,None])-H[0],G/np.exp(u[:,None])-H[1]])
                if name=='8':
                    continue
                key = '48' if name in ['1a','1b'] else name
                idx = p.names.index(key)
                r = b.starts[site]+b.rows[site].index(idx)
                proj = {'1b':p.P[:,0],'48':p.P[:,1],'1a':-p.P[:,2]}.get(name,np.ones(1))
                if f and not i and h:
                    proj = -proj
                info = a.edgeinfo(f,(i-h)%5)
                C = np.column_stack([row[-1] for row in info])
                def normal(branch):
                    return c.unit(np.c_[-edge[branch].p(x),np.ones(len(x))])
                if key=='48':
                    F = np.stack([normal('1b')@a.data['frame1'],normal('48')@a.data['frame2'],
                                  -normal('1a')@a.data['frame1']@a.data['rot']],axis=1)
                    R = np.linalg.inv(p.P@F@a.frames[key].T)
                else:
                    R = 1/(normal(name)@a.data['frame'+str(1+f)]@a.frames[key].T)[:,:,None]
                spatial = C@R
                nn = (-1)**(f*ref)*normal(name)*[1,1-2*ref,(-1)**(f*ref)]
                common = np.einsum('ni,nij->nj',nn,spatial)-proj
                H = c.spline(u,np.concatenate([spatial[:,:2],common[:,None]],axis=1))
                lift.append((h,proj,link[r:r+len(proj)],H))
            arms[f,i] = c.spline(u,np.stack(terms,axis=1))
            lifts[f,i] = lift


def cap_geometry(f,i,u,t,n=4):
    """Y(u,t) and ordinary derivatives of the matched Hermite chart."""
    chart = arms[f,i]
    h = t/a.alpha
    pol = np.polynomial.Polynomial
    ps = [pol([1,0,-3,2]),a.alpha*pol([0,1,-2,1]),pol([0,0,3,-2]),a.alpha*pol([0,0,-1,1])]
    T = [np.stack([q.deriv(j)(h)/a.alpha**j for q in ps],axis=1) for j in range(n)]
    R = [chart(u,j) for j in range(n)]
    U = [sum(math.comb(j,l)*R[l] for l in range(j+1)) for j in range(n)]
    E = [np.c_[np.cos(t+j*np.pi/2),np.sin(t+j*np.pi/2)]@frames[f,i] for j in range(n)]
    return np.exp(u[:,None])*np.stack([E[l]+np.einsum('ni,nij->nj',T[l],U[j])
                                        for j,l in a.pairs if j+l<n])


def cap_inverse(f,i,z):
    dy = a.geom(f,z,b.cache)[0]-a.endpts(f)[i]
    q = z-a.vertices[i]
    xi = np.c_[q.real,q.imag]
    # Relative coordinates at small r avoid evaluating the difference of two O(1) vectors.
    mask = abs(q)<1e-6
    if mask.any():
        J = la.inv(a.tip(f,i,b.cache)[0])
        Y = a.geom(f,z[mask],b.cache)[1:3]
        dy[mask] = xi[mask]@J+np.einsum('ni,inj->nj',xi[mask],Y-J[:,None])/a.nu
    y = dy@la.inv(frames[f,i])
    u,t = np.log(c.norm(y)),np.angle(y@[1,1j])
    for _ in range(5):
        G = cap_geometry(f,i,u,t,2)
        du,dt = ((dy-G[0])[:,None]@np.linalg.inv(G[1:3].transpose(1,0,2)))[:,0].T
        u += du
        t += dt
    H = cap_geometry(f,i,u,t)
    assert max(c.norm(H[0]-dy)*np.exp(-u))<1e-8
    return u,t,a.invmap(H)[0],c.norm(dy)


def jacobi(jet,w,d):
    field,H,W,g,M,dM,V0,dV = c.fundamental(jet)
    S = np.zeros((3,len(d),10))
    drift = M[:,None]*field/W[:,None]
    for l in range(2):
        S[0,:,1+l] += drift[:,l]
        for j in range(2):
            S[0,:,3+l+j] -= g[:,l,j]
    S[0,:,0] -= V0
    for h in range(2):
        dp = H[:,h]
        dg = -g@(dp[:,:,None]*field[:,None,:]+field[:,:,None]*dp[:,None,:])@g
        db = (dM[:,h,None]*field+M[:,None]*(dp-field*(c.dot(dp,field)/W**2)[:,None]))/W[:,None]
        S[1+h,:,0] -= dV[:,h]
        S[1+h,:,1+h] -= V0
        for l in range(2):
            S[1+h,:,1+l] += db[:,l]
            S[1+h,:,3+l+h] += drift[:,l]
            for j in range(2):
                S[1+h,:,3+l+j] -= dg[:,l,j]
                S[1+h,:,6+l+j+h] -= g[:,l,j]
    S *= np.sqrt(np.stack([w/d,w*d,w*d]))[:,:,None]
    return S,W


def cutoff(key,u):
    lo,hi = CUTS[key]
    t = np.clip((hi-u)/(hi-lo),0.,1.)
    p0 = np.polynomial.Polynomial([0,0,0,0,35,-84,70,-20])
    return np.stack([p0.deriv(j)(t)/(lo-hi)**j for j in range(4)])


def product(jet,der):
    return np.stack([sum(math.comb(h,j)*der[j][:,None]*jet[a.pairs.index((h-j,l))]
                         for j in range(h+1)) for h,l in a.pairs])


def cone_local(f,i,u,t,planar):
    """Sum harmonic normal plus the common component and the P5-B planar extension."""
    phase = np.exp(u[:,None]*amp)
    def proj(K):
        return b.realmat(K)@b.basis
    normal = 0.
    plane = [0.,0.]
    for h,P0,L,rec in lifts[f,i]:
        d = (t if h==0 else a.alpha-t)[:,None]
        arg = (a.alpha-d)*amp
        sn,co = np.sin(arg),np.cos(arg)
        R = [(phase/np.sin(a.alpha*amp))*amp**j for j in range(4)]
        kernel = np.stack([proj(R[j+l]*[sn,-co,-sn,co][l])*(-1)**(h*l) for j,l in a.pairs])
        normal = normal+kernel@np.einsum('i,ijk->jk',P0,L)
        if not planar:
            continue
        coeff = [rec(u,j) for j in range(4)]
        ex = phase*np.exp(-k*d)
        def planar_jet(j,l):
            K = (-k)**l*(1-d/a.alpha)
            if l:
                K -= (l/a.alpha)*(-k)**(l-1)
            return proj(amp**j*ex*K)*(-1)**(h*l)
        E = np.stack([planar_jet(j,l) for j,l in a.pairs])
        for col,T in enumerate(L):
            U = E@T
            for l in range(2):
                plane[l] += product(U,[row[:,l,col] for row in coeff])
            normal += product(U,[row[:,2,col] for row in coeff])
    return normal,plane


def force(f,i,z,w,jet,keys):
    u,t,D,d = cap_inverse(f,i,z)
    J,W = jacobi(jet,w,d)
    H,_ = cone_local(f,i,u,t,False)
    T = np.einsum('qni,inj->qnj',J,D)
    cuts = {'B':cutoff('B',u)}
    for key in keys:
        cuts[key] = cutoff(key,u)
    out = {}
    for key,C in cuts.items():
        hh = product(H,C)
        F = a.operate(T,hh)
        V0 = 12*(W*w)@hh[0] if not f else np.zeros(N)
        out[key] = (F,V0)
    for key in keys:
        for x,y in zip(out[key],out['B']):
            x[...,356:] = y[...,356:]
    return {key:out[key] for key in keys}


def particulars(folder,f,keys):
    d = m+sum(P)
    archive = np.load(folder/f'build{f}.npz')
    E,Y,L,R = [archive[t] for t in ['E','Y','L','R']]
    n = len(L)
    rhs = {q:np.zeros((d+n,N)) for q in keys}
    gram = {q:np.zeros((N,N)) for q in keys}
    vol = {q:np.zeros(N) for q in keys}
    for i in range(3):
        for path in sorted(folder.glob(f'panel_{f}_{i}_*.npz')):
            with np.load(path) as bundle:
                z = bundle['z']
                ix = abs(z-a.vertices[i])<.095
                if not ix.any():
                    continue
                g = force(f,i,z[ix],bundle['w'][ix],bundle['jet'][ix],keys)
                idx = bundle['idx']
                T = bundle['F'][np.tile(ix,3)]
                for key,(F,row) in g.items():
                    rhs[key][idx] += T.T@F
                    gram[key] += F.T@F
                    vol[key] += row
        log('particular',f,i,{key:b.top(g) for key,g in gram.items()})
    for key in keys:
        A = rhs[key]
        U = old.solve(L,-A[d:],3e-13)
        C = A[d:]+L@U
        defect = gram[key]+U.T@(A[d:]+C)
        cross = E.T@A[:d]+R.T@U+Y.T@C
        np.savez(folder/f'part{f}_{key}',U=U,defect=(defect+defect.T)/2,cross=cross,
                 volume=vol[key]+archive['vol'][d:]@U)
        log('particular fit',key,f,b.top(defect),la.norm(U))


def sectors(j):
    return ([(0,2,[1.])] if j==0 else [(1,0,[1.])] if j==1 else
            [(0,1,p.P[:,0]),(1,1,p.P[:,1]),(0,0,-p.P[:,2])])


def edge_coordinate(j,x):
    L,inv = b.arcs[p.names[j]]
    s = a.expit(x)
    return inv(abs(2*s-1) if j==0 else s).clip(1e-15,1-1e-15)


def edge_basis(f,i,j,x):
    """Direct and bubble physical conormals on a single branch, in P4 order."""
    t = edge_coordinate(j,x)
    name = a.branch(f,i)
    r = (1-t)/2 if j==0 else 1-t if name=='1b' else t
    v0 = a.vertices[i+1]-a.vertices[i]
    z = a.vertices[i]+v0*r
    y = a.geom(f,z,b.cache)
    X,_ = a.invmap(y)
    tang = np.array([v0.real,v0.imag])@y[1:3].transpose(1,0,2)
    pv = p.spline(np.linspace(-36,36,721),b.cache['p'+name],k=7)(np.log(t/(1-t)))
    if j==2:
        pv += a.weld(b.cache).delta(f,*y[0].T)[:,1:3]
    u,nt = a.conormal(f,tang,pv)
    s = np.einsum('ni,inj->nj',u,X[1:3,:,1:3])
    n = len(z)
    B = np.zeros((n,m+sum(P)+V[f]+1785))
    poly = old.edge_poly(z,s)
    col = m
    for l,odd in enumerate((0,1,f)):
        size = P[l] if l<2 else poly[odd].shape[1]
        B[:,col:col+size] = nt[:,l,None]*poly[odd][:,:size]
        col += size
    d = m+sum(P)
    # Keep only the vertex and trigonometric variables in the smooth lift.
    with old.localize(f,i) as (idx,_):
        for g in np.array_split(np.arange(n),n//165+1):
            J = a.globaljet(f,z[g])
            H = np.einsum('nj,jncm,nc->nm',s[g],J[1:3],nt[g],optimize=True)
            B[np.ix_(g,idx)] += H
    for site in ([i] if not j else [i,i+1]):
        ii = np.flatnonzero(r<=.5 if site==i else r>.5)
        if not len(ii):
            continue
        q = a.local(site,z[ii])
        rad = a.rad(q)
        angle = a.angle(q)
        dr = np.einsum('ni,in->n',s[ii],rad[1:3])/rad[0]
        dt = np.einsum('ni,in->n',s[ii],angle[1:3])
        R = a.radii(np.log(2*rad[0]))[:2]@a.RC
        T = a.angular(angle[0])
        sel = slice(2,None) if site else slice(2+f,None,2)
        C = (R[1,:,:,None]*(dr[:,None]*T[0,:,sel])[:,None,:]+
             R[0,:,:,None]*(dt[:,None]*T[1,:,sel])[:,None,:]).reshape(len(ii),-1)
        ind = a.layout()[0][f][site][-C.shape[1]:]
        B[np.ix_(ii,d+ind)] += nt[ii,2,None]*C
        for h in range(2):
            D = R[1]*(dr*T[0,:,h])[:,None]+R[0]*(dt*T[1,:,h])[:,None]
            for _,l,r1,vec in a.edgeinfo(f,(site-h)%5):
                B[np.ix_(ii,r1 if h else l)] += (nt[ii]@vec)[:,None]*D
        for g in np.array_split(ii,len(ii)//275+1):
            for info,U in old.packets(f,site,z[g],X[:,g],True):
                D = np.einsum('ni,inm->nm',u[g],U[1:3])
                for q0,vec in info:
                    B[np.ix_(g,q0)] += (nt[g]@vec)[:,None]*D
            U = old.bubbles(f,site,z[g],X[:,g])
            C = nt[g,2,None]*np.einsum('ni,inm->nm',u[g],U[1:3])
            B[np.ix_(g,d+bubble_range(f,site))] += C
    placeholder = dict(fields=[np.zeros((V[o],1)) for o in (0,1,f)])
    ends = old.baseedge(f,i,t[:1],placeholder,b.cache,np.zeros((m,1)))[1]
    return B,ends


def projected_edges(folder,keys,x,rule):
    """Factor the exact same flux rows through the homogeneous and particular solves."""
    paths = [np.load(folder/f'build{f}.npz') for f in range(2)]
    T = [np.vstack([a0['E'],a0['Y']]) for a0 in paths]
    U = [np.hstack([np.load(folder/f'part{f}_{q}.npz')['U'] for q in keys]) for f in range(2)]
    ends = []
    for j,key in enumerate(p.names):
        pieces = sectors(j)
        dim = len(pieces[0][2])
        ee = np.zeros((dim,2 if j else 1,m))
        raw = np.zeros((dim,len(x),m))
        vert = np.zeros((dim,len(x),N*len(keys)))
        for f,i,weights in pieces:
            B,ep = edge_basis(f,i,j,x)
            J = B@T[f]
            K = B[:,m+sum(P):]@U[f]
            for l,r in enumerate(weights):
                raw[l] += r*J
                vert[l] += r*K
                ee[l] += r*ep
            del B,J,K
        ends.extend(ee.transpose(1,0,2).reshape(-1,m))
        s = a.expit(x)
        dens = np.sqrt(b.L[j]*s*a.expit(-x))[:,None]
        for l in range(dim):
            lin = ee[l,0]+s[:,None]*(ee[l,-1]-ee[l,0])
            np.save(folder/f'trace{rule}_{j+l}',(raw[l]-lin)/dens)
            for q,Z in zip(keys,np.split(vert[l],len(keys),axis=1)):
                np.save(folder/f'vert{rule}_{q}_{j+l}',Z/dens)
        log('edge basis',j,rule)
    np.save(folder/f'tips{rule}',data['axes']@np.stack(ends))
    np.save(folder/f'vol{rule}',paths[0]['vol']@T[0])


def lin_grid(rule):
    h = [1/24,1/40][rule]
    return (np.arange(-round(25/h),round(25/h))+.5)*h


def shape_jets(rule):
    """Interpolate the scaled Hessian from inside each incident P5-A sector."""
    from scipy.interpolate import CubicSpline
    out = {}
    n,r = a.rules[rule]
    for f in (0,1):
        for i,z,w,jet in v.basegroups(rule,f):
            ang,wt = p.quad(np.array([-a.phi,0.,a.phi][:3 if i else 2]),n)
            length = n*r*20*(2 if i else 1)
            R = abs(z[:length:len(ang)]-a.vertices[i])
            H = jet[:length,3:6].reshape(len(R),len(ang),3)*R[:,None,None]**(2-a.nu)
            for h in range(1+int(bool(i))):
                B = CubicSpline(ang,H,axis=1)((2*h-1)*a.phi)
                out[f,i,h] = CubicSpline(np.log(R),B)
    return out


def angle_data(x,rule):
    """Full projected cone angle minus input on each physical copy."""
    H = shape_jets(rule)
    wave = np.exp(1j*x[:,None]*k)@spec
    target = np.zeros((4,len(x),N))
    for j in range(4):
        target[j][:,order[113*j:113*(j+1)]] = wave.real
        if j:
            target[j][:,order[113*(j+3):113*(j+4)]] = -wave.imag
    shape = np.zeros_like(target)
    for j,key in enumerate(p.names):
        L = b.L[j]
        for f,i,wts in sectors(j):
            name = a.branch(f,i)
            e = edge[name]
            for site in ([i] if not j else [i,i+1]):
                h = int(site!=i)
                u0 = np.log(L)-abs(x)
                mask = (u0<np.log(.03))
                if j:
                    mask &= ((x>0)==bool(h^(name=='1b')))
                u = u0[mask]
                xx = abs(x[mask]) if not j else x[mask]
                t = edge_coordinate(j,xx.clip(-25.,25.))
                r = (1-t)/2 if not j else (1-t if name=='1b' else t)
                if h:
                    r = 1-r
                outer = abs(xx)>25.
                if outer.any():
                    r[outer] = end_coordinate(j,int((xx[outer]>0).all()),abs(xx[outer]))
                pv = e.p(xx.clip(-25.,25.))
                W = np.sqrt(1+c.dot(pv,pv))
                jet = H[f,site,h](np.log(r).clip(-26.,0.))*r[:,None]**(a.nu-2)
                jet += (a.weld(b.cache).delta(f,*e.pos(xx.clip(-25.,25.)).T)*a.fac)[:,3:6]
                bend = -np.einsum('nij,nj->ni',c.ten(jet,2),e.N(xx.clip(-25.,25.))[:,:2])/W[:,None]
                phase = np.exp(1j*u[:,None]*k)
                V0 = b.realmat(phase)@b.basis
                B = np.zeros((len(u),N))
                for side,pr,L0,rec in lifts[f,site]:
                    coeff = rec(np.maximum(u,-26.))
                    symbol = k+1/a.alpha if side==h else -np.exp(-k*a.alpha)/a.alpha
                    E = b.realmat(phase*symbol)@b.basis
                    for l,T in enumerate(L0):
                        B += coeff[:,2,l,None]*(E@T)
                        if side==h:
                            tan = coeff[:,:2,l]+(pr[l]+coeff[:,2,l])[:,None]*pv/W[:,None]
                            B += (e.rho(xx)*c.dot(bend,tan))[:,None]*(V0@T)
                for l,wt in enumerate(wts):
                    shape[j+l,mask] += wt*B
    return target,shape


def edge_rhs(j,key,x,target,shape):
    u = np.log(b.L[j])-abs(x)
    Q = cutoff(key,u)[0]
    R = cutoff('B',u)[0]
    power = (1+np.exp(-abs(x)))**3
    W = np.where(np.arange(N)<356,Q[:,None],R[:,None])*power[:,None]
    return (W-1)*target[j]+W*shape[j]


def exterior_transform(x,B,asym=False):
    """Exponential end fit of the normalized residual, without tapering the sampled flux."""
    import scipy.fft as fft
    h = x[1]-x[0]
    tail = round(47/h)
    n = len(x)+2*tail
    g = np.arange(tail)*h+h
    delta = a.nu-1.5
    def modes(y):
        return np.column_stack([np.exp(-delta*y),y*np.exp(-delta*y),np.exp(-.5*y)])
    fit = round(1.5/h)
    design = la.pinv(modes(h*np.arange(1-fit,1)))
    a0,a1 = design@B[fit-1::-1], design@B[-fit:]
    if asym:
        return a0,a1
    field = np.vstack([modes(g[::-1])@a0,B,modes(g)@a1])
    F = fft.rfft(field,axis=0,workers=2)
    w = (1+(2*np.pi*fft.rfftfreq(n,h))**2)**.75*np.sqrt(2*h/n)
    w[[0,-1]] /= np.sqrt(2.)
    T = F*w[:,None]
    return np.vstack([T.real,T.imag])


def prices(Z,F,G):
    strong = F+9.e-9*Z
    z = 1.07645*Z+26*strong
    h = G+42.2*strong
    q = np.hypot(.170473,h)
    if q>=1:
        return dict(z=float(z),strong=float(strong),G=float(G),h=float(h),M=None)
    t = np.hypot(85.6852,z)/(1-q)
    return dict(z=float(z),strong=float(strong),G=float(G),h=float(h),M=float(np.hypot(26+42.2*t,t)))


def fit(folder,keys,weight=42.2,penalty=1e-6):
    G,I = [sum(np.load(folder/f'build{f}.npz')[t] for f in range(2)) for t in ['G','I']]
    G[3,3] += 1
    x = lin_grid(0)
    angles = angle_data(x,0)
    J = np.zeros_like(G)
    B = {q:0. for q in keys}
    K = {q:0. for q in keys}
    for j in range(5):
        if j<4:
            T = exterior_transform(x,np.load(folder/f'trace0_{j}.npy'))
        else:
            T = np.vstack([np.load(folder/'tips0.npy'),np.load(folder/'vol0.npy')])
        J += T.T@T
        for key in keys:
            if j<4:
                U = np.load(folder/f'vert0_{key}_{j}.npy')+edge_rhs(j,key,x,*angles)
                Y = exterior_transform(x,U)
            else:
                Y = -np.eye(6,N,k=350)
                Y[-1] += np.load(folder/f'part0_{key}.npz')['volume']
            B[key] += T.T@Y
            K[key] += Y.T@Y
    for key in keys:
        C,H = [sum(np.load(folder/f'part{f}_{key}.npz')[t] for f in range(2)) for t in ['cross','defect']]
        X = old.solve(J+weight**2*I+penalty*G,-B[key]-weight**2*C,1e-14)
        Ge = K[key]+X.T@(J@X+B[key])+B[key].T@X
        F = H+X.T@(I@X+C)+C.T@X
        Z = X.T@G@X
        log('fit',key,'global only Z',b.top(Z),'est F',b.top(F),'G',b.top(Ge),
            'worst',np.argmax(F.diagonal()),np.argmax(Ge.diagonal()),'X',la.norm(X))
        np.savez(folder/f'fit_{key}',X=X,F=F,G=Ge,Z=Z)


def trial(folder,f,key):
    build = np.load(folder/f'build{f}.npz')
    part = np.load(folder/f'part{f}_{key}.npz')
    X = np.load(folder/f'fit_{key}.npz')['X']
    return np.vstack([build['E']@X,build['Y']@X+part['U']])


def audit_strong(folder,rule,keys):
    grams = {q:np.zeros((N,N)) for q in keys}
    vol = {q:-np.eye(N)[355] for q in keys}
    for f in range(2):
        Y = {q:trial(folder,f,q) for q in keys}
        sectors = {q:np.zeros((3,N,N)) for q in keys}
        bands = {q:np.zeros((8,N)) for q in keys}
        for i,j,z,geom,A,idx,s,material,row,tips in panels(rule,f):
            if not j:
                log('audit',rule,f,i)
            jet,_,W,_,_ = geom
            r = abs(z-a.vertices[i])
            mask = r<.095
            if mask.any():
                g = force(f,i,z[mask],W[mask],jet[mask],keys)
            region = np.tile(np.digitize(np.log(2*r),[-22,-17,-14,-10,-8,-6,-3]),3)
            for key in keys:
                U = A@Y[key][idx]
                if not f:
                    vol[key] += row@Y[key][idx]
                if mask.any():
                    U[np.tile(mask,3)] += g[key][0]
                    vol[key] += g[key][1]
                for l in np.unique(region):
                    bands[key][l] += np.sum(U[region==l]**2,axis=0)
                sectors[key][i] += U.T@U
        for key in keys:
            grams[key] += sectors[key].sum(axis=0)
            log('sectors',key,f,[b.top(G) for G in sectors[key]],
                'band worst',np.sqrt(bands[key].max(axis=1)))
    for key in keys:
        log('independent strong',key,b.top(grams[key]),'volume',la.norm(vol[key]))
        np.savez(folder/f'audit{rule}_{key}',F=grams[key],volume=vol[key])


def tail_matrix():
    bundle = json.loads((HERE/'c2_projector_tails_cert.json').read_bytes())
    cone = bundle['repair']['cone_tail']
    assert cone['columns']==N and cone['U']==32 and cone['material_norm_upper']<49.102
    pack = cone['material_upper_matrix']
    matrix = pack['matrix']
    raw = zlib.decompress(base64.b64decode(matrix['lower_triangle_le_zlib_base64']))
    l = matrix['signed_bytes']
    tri = [int.from_bytes(raw[i:i+l],'little',signed=True) for i in range(0,len(raw),l)]
    H = np.zeros((N,N))
    H[np.tril_indices(N)] = np.ldexp(np.asarray(tri,float),matrix['exponent'])
    H += np.tril(H,-1).T
    H += float(pack['spectral_error'])*np.eye(N)
    assert b.top(H)<49.102
    return H


def fourth(rule,f,i):
    """Derivative of cached scaled third jets for material sampling only."""
    from scipy.interpolate import CubicSpline
    n,r = a.rules[rule]
    _,z,w,jet = next(row for row in v.basegroups(rule,f) if row[0]==i)
    ang,wt = p.quad(np.array([-a.phi,0.,a.phi][:3 if i else 2]),n)
    length = n*r*20*(2 if i else 1)
    R = abs(z[:length:len(ang)]-a.vertices[i])
    Y = jet[:length,6:].reshape(len(R),len(ang),4)*R[:,None,None]**(3-a.nu)
    S = CubicSpline(np.log(R),Y)
    def values(z):
        q = z-a.vertices[i]
        t = np.angle(q*(-np.exp(-2j*np.pi*i/5)))
        x = np.log(abs(q)).clip(np.log(R[0]),np.log(R[-1]))
        vals = S(x)
        phi = CubicSpline(ang,vals,axis=1)
        # The evaluations use one azimuth per point.
        ind = np.arange(len(t))
        dt = phi(t,1)[ind,ind]
        dr = CubicSpline(ang,S(x,1)-(3-a.nu)*vals,axis=1)(t)[ind,ind]
        Y = a.geom(f,z,b.cache)[1:3]
        B = np.stack([np.c_[q.real,q.imag],np.c_[-q.imag,q.real]],axis=1)@Y.transpose(1,0,2)
        A = np.linalg.inv(B)@np.stack([dr,dt],axis=1)
        return np.c_[A[:,0],A[:,1,-1]]*abs(q[:,None])**(a.nu-3)
    return values


def physical_jets(u,D,H,plane,jet,D4,key):
    C = cutoff(key,u)
    deep = cutoff('B',u)
    def physical(U):
        V0 = product(U,C)
        V0[:,:,356:] = product(U[:,:,356:],deep)
        return a.change(D,V0)/a.fac[:,None,None]
    W = physical(H)
    pv = []
    J = np.c_[jet,D4]
    for l in range(2):
        p0 = J[:,[1+l,3+l,4+l,6+l,7+l,8+l,10+l,11+l,12+l,13+l]].T/a.fac[:,None]
        pv.append(p0)
    normal = a.power(a.const(1.)+sum(a.mul(h,h) for h in pv),.5)
    Z = a.mul(normal[:,:,None],W)
    out = []
    for B,A in zip(plane,pv):
        V0 = physical(B)
        Z += a.mul(A[:,:,None],V0)
        out.append(V0*a.fac[:,None,None])
    out.append(Z*a.fac[:,None,None])
    return out


def outer_shell(f,i,rule,key):
    """Cone continuation from the last reference ring to log physical radius -32."""
    h,w = p.quad(np.array([-a.phi,0.,a.phi][:3 if i else 2]),[16,21][rule])
    rays = -a.vertices[i]/a.rv*np.exp(1j*h)
    xy = np.c_[rays.real,rays.imag]@b.metrics[f,i][0]
    top = -25+np.log(.5*c.norm(xy))
    t = np.angle(xy@[1,1j])
    y,wt = p.quad(np.array([0.,.5,1.]),[20,25][rule])
    u = -32+y[:,None]*(top+32)
    w0 = 2*(top+32)*w*wt[:,None]*abs(la.det(b.metrics[f,i][0]))/c.norm(xy)**2
    theta = np.broadcast_to(t,u.shape).ravel()
    u,w0 = u.ravel(),w0.ravel()
    G = np.zeros((N,N))
    for ix in np.array_split(np.arange(len(u)),1+len(u)//220):
        t,x = theta[ix],u[ix]
        h,z = cone_local(f,i,x,t,True)
        A = frames[f,i]
        Y = np.stack([np.c_[np.cos(t+l*np.pi/2),np.sin(t+l*np.pi/2)]@A
                      for j,l in a.pairs])*np.exp(x[:,None])
        D,jac = a.invmap(Y)
        d = c.norm(Y[0])
        W = np.stack([np.sqrt(w0[ix]*abs(jac)*d**(2*(j+l)-5)*math.comb(j+l,j))
                      for j,l in a.pairs])
        p0 = a.branch(f,i)
        pv = b.cache['p'+p0][-1 if p0 in ['12','1b','8'] else 0] if p0!='8' else b.cache['p48'][-1]
        J = np.zeros((len(x),10))
        J[:,1:3] = pv
        for R in physical_jets(x,D,h,z,J,np.zeros((len(x),5)),key):
            T = (R*W[:,:,None]).reshape(-1,N)
            G += T.T@T
    return G


def full_audit(folder,rule,key):
    Z,F = [np.zeros((N,N)) for _ in range(2)]
    shell = np.zeros_like(Z)
    vol = -np.eye(N)[355]
    for f in range(2):
        Y = trial(folder,f,key)
        if not f:
            Z += np.outer(Y[3],Y[3])
        for i,j,z,geom,A,idx,s,material,row,tips in panels(rule,f):
            if not j:
                tj = tips@Y[idx[:tips.shape[1]]]
                Z += tj.T@tj
                D4 = fourth(rule,f,i)
                log('material',rule,f,i)
            jet,_,w,_,weights = geom
            r = abs(z-a.vertices[i])
            mask = r<.095
            source = A@Y[idx]
            if not f:
                vol += row@Y[idx]
            if mask.any():
                zz = z[mask]
                u,t,D,d = cap_inverse(f,i,zz)
                H,plane = cone_local(f,i,u,t,True)
                J,W = jacobi(jet[mask],w[mask],d)
                hh = product(H,cutoff(key,u))
                hh[:,:,356:] = product(H[:,:,356:],cutoff('B',u))
                source[np.tile(mask,3)] += a.operate(np.einsum('qni,inj->qnj',J,D),hh)
                if not f:
                    vol += 12*(W*w[mask])@hh[0]
                fields = physical_jets(u,D,H,plane,jet[mask],D4(zz),key)
                del H,plane,hh
            F += source.T@source
            for l in range(3):
                part = [slice(s,s+P[0]),slice(s+P[0],s+sum(P)),slice(s+sum(P),None)][l]
                C = np.r_[idx[:s],idx[part]]
                T = material(l)@Y[C]
                if mask.any():
                    T[np.tile(mask,10)] += (fields[l]*weights[:,mask,None]).reshape(-1,N)
                Z += T.T@T
            if mask.any():
                del fields
        log('finite',rule,f,b.top(Z),b.top(F),la.norm(vol))
        for i in range(3):
            shell += outer_shell(f,i,rule,key)
    tail = tail_matrix()
    log('material summary',rule,key,b.top(Z),b.top(shell),b.top(Z+shell),b.top(tail),b.top(Z+shell+tail),b.top(F))
    np.savez(folder/f'full{rule}_{key}',F=F,Z=Z,shell=shell,volume=vol)


def tip_center(f,i,rule,angles):
    """Estimate the leading locked homogeneous jet separately at each azimuth."""
    from scipy.interpolate import BarycentricInterpolator
    _,z,_,J = next(r for r in v.basegroups(rule,f) if r[0]==i)
    n,rad = a.rules[rule]
    theta,_ = p.quad(np.array([-a.phi,0.,a.phi][:3 if i else 2]),n)
    R = abs(z[:rad*6*len(theta):len(theta)]-a.vertices[i])
    ind = (R>1e-10)&(R<1e-6)
    s = np.log(R[ind])
    coeff = np.stack([np.ones_like(s),np.exp((2-a.nu)*s),np.exp((a.nu-1)*s),s*np.exp((a.nu-1)*s)],axis=1)
    wt = la.pinv(coeff)[0]
    block = J[:rad*6*len(theta)].reshape(-1,len(theta),10)[ind]
    scaled = block[:,:,3:]*np.exp(s[:,None,None]*(np.r_[2,2,2,3,3,3,3]-a.nu))
    A = np.einsum('i,ijk->jk',wt,scaled)
    # Interpolate half-sectors separately.
    B = np.zeros((len(angles),7))
    for side in range(1+int(bool(i))):
        mask = (angles>0)==bool(side)
        sel = (theta>0)==bool(side)
        B[mask] = BarycentricInterpolator(theta[sel],A[sel],rng=0)(angles[mask])
    return B


def angle_power(f,i,rule,theta,trial_rows):
    """Leading coefficient of the global field after affine subtraction.

    At unit reference radius form both coefficients in R^nu (A+B log R).
    The chart's homogeneous correction must be subtracted on all components.
    """
    nu = a.nu
    rays = -a.vertices[i]/a.rv*np.exp(1j*theta)
    q = a.lin(rays)
    J,G = a.tip(f,i,b.cache)
    R = a.rad(q)
    X = trial_rows[:m]
    affine = np.einsum('ij,jck,kl->icl',J,G,X,optimize=True)
    h0 = np.array([[r.real,r.imag] for r in
         [a.vertices[(i+1)%5]-a.vertices[i],a.vertices[(i-1)%5]-a.vertices[i]]])
    M = b.metrics[f,i][0]
    R0 = a.power(R,nu)
    L = a.unary(R,lambda r,j:np.log(2*r) if not j else (-1)**(j-1)*math.factorial(j-1)/r**j)
    out = np.zeros((6,3,10,len(theta),N))
    h = a.angle(q*(-np.exp(-2j*np.pi*i/5)))
    T = a.angular(theta)
    Y = q.real*(M[0,0]+1j*M[0,1])+q.imag*(M[1,0]+1j*M[1,1])
    phi = a.power(Y,nu).imag
    def append(l,coeff,ang):
        L0 = a.mul(R0,ang)*(2**nu)
        L1 = a.mul(L0,L)
        out[0,l] += L0[:,:,None]*coeff[0]+L1[:,:,None]*coeff[1]
        out[1,l] += L0[:,:,None]*coeff[1]
        U = 2*nu-1
        D = a.mul(a.power(R,U),ang)*(2**U)
        DL = a.mul(D,L)
        out[2,l] += a.mul(a.power(R,2.),ang)[:,:,None]*(4*coeff[2])
        out[3,l] += D[:,:,None]*coeff[3]+DL[:,:,None]*coeff[4]+a.mul(DL,L)[:,:,None]*coeff[5]
        out[4,l] += D[:,:,None]*coeff[4]+DL[:,:,None]*(2*coeff[5])
        out[5,l] += D[:,:,None]*coeff[5]
    for side in (0,1):
        e = (i-side)%5
        name = a.branch(f,e)
        if name=='8':
            continue
        speed = la.norm(h0[side]@M)
        radial = -np.linspace(16.,24.,17)
        model = np.stack([np.ones_like(radial),np.exp((nu-1)*radial),
                          np.exp(radial),np.exp((2*nu-2)*radial)],axis=1)
        B = a.table(b.cache,name)(radial*(1-2*(side^(e>2))))*[1,-1 if e>2 else 1]
        shift = la.lstsq(model,B)[0][1]
        h1 = la.inv(h0)[:,side]
        g = a.mul(h1[0]*q.real+h1[1]*q.imag,a.power(R,nu-1))
        out[0] -= g[:,:,None]*np.einsum('i,icj->cj',shift,affine)[:,None,None,:]
        ang = a.compose(h,T[:,:,side])
        for _,left,right,vec in a.edgeinfo(f,e):
            ids = right if side else left
            coeff = a.RC[:6]@X[ids]
            # First pole at k=-i(nu-1.5), from the two-sided integral.
            d = nu-1.5
            weights = old.sigma*np.sqrt(2*np.pi)/a.alpha*(
                np.exp(.5*(old.sigma*d)**2-d*old.centers)/speed**nu)
            packet = weights@X[old.extra[ids[0]]]
            for l in range(3):
                append(l,vec[l]*coeff,ang)
                out[0,l] += vec[l]*phi[:,:,None]*packet
    ind = a.layout()[0][f][i]
    indices = list(range(f,a.na,2)) if not i else list(range(a.na))
    coef = trial_rows[m+sum(P)+ind[-len(indices)*a.nr:]].reshape(a.nr,len(indices),-1)
    raw = np.einsum('ij,jkl->ikl',a.RC[:6],coef,optimize=True)
    for pos,l in enumerate(indices):
        append(2,raw[:,pos],a.compose(h,T[:,:,l+2]))
    J0 = np.zeros((10,len(theta),2))
    J0[1:3] = J[:,None,:]
    mapping = a.transform(J0[:,:,0],J0[:,:,1])
    out = np.stack([[a.change(mapping,R0*a.fac[:,None,None]) for R0 in block] for block in out])
    H = tip_center(f,i,rule,theta)
    j = np.zeros((len(theta),10))
    j[:,3:] = H
    e = i if a.branch(f,i)!='8' else i-1
    name = a.branch(f,e)
    side = ((i!=e)^(name=='1b')) if name!='12' else True
    j[:,1:3] = b.cache['p'+name][-1 if side else 0]
    xy = np.c_[rays.real,rays.imag]@la.inv(J)
    return out,j,affine,xy,abs(la.det(J))**-1


def tail_global(folder,rule,key):
    """Leading affine/locked-polar half-line diagnostic, separate from a certificate."""
    pieces = {q:np.zeros((N,N)) for q in ('Z','F','Z32','F32')}
    nu = a.nu
    for f in [0,1]:
        U = trial(folder,f,key)
        for i in range(3):
            theta,wt = p.quad(np.array([-a.phi,0.,a.phi][:3 if i else 2]),[16,19][rule])
            out,j,aff,xy,det = angle_power(f,i,rule,theta,U)
            d = c.norm(xy)
            w = 2*wt*det
            H = np.stack([np.sqrt(w*d**(2*(k+l)-5)*a.comb(k+l,l)) for k,l in a.pairs])
            J0 = j.copy()
            J0[:,3:] = 0.
            Op = a.opjet(J0,w,d)
            K = np.stack([sum(a.operate(Op[:,:,:,l],Q[l]) for l in range(3)).reshape(3,len(w),N)
                          for Q in out])
            # Only the first variation in the singular center derivatives contributes.
            h = j[:,[3,4,4,5]].reshape(-1,2,2)
            jac = j[:,[6,7,7,8,7,8,8,9]].reshape(-1,2,2,2)
            for l,B in enumerate([h,jac[:,0],jac[:,1]]):
                coeff = p.coeff(j[:,1:3],B)[0]
                K[0,l] += np.sqrt(w*(d if l else 1/d))[:,None]*np.einsum('nic,icj->nj',coeff,aff)
            u = -32-np.log(c.norm(np.c_[(-a.vertices[i]/a.rv*np.exp(1j*theta)).real,
                                         (-a.vertices[i]/a.rv*np.exp(1j*theta)).imag]@b.metrics[f,i][0]))
            # Fit only the smooth order-two coefficient to the last radial slice.
            _,z0,w0,jets = next(row for row in v.groups(rule,f) if row[0]==i)
            n = len(w)
            assert n==[16,19][rule]*(2 if i else 1)
            z0 = z0[:n]
            R0 = abs(z0-a.vertices[i])
            z0w = R0**2*wt*2
            with old.localize(f,i) as (rr,pp):
                block = a.block(f,i,z0,z0w,jets[:n],b.cache)
            wave = old.wave(f,i,z0,old.coords(f,i,z0,z0w,jets[:n]),pp)[0]
            ref = block['F']@U[rr]+wave@U[pp]
            ind = a.layout()[0][f][i]
            for l,sel in enumerate([slice(m,m+P[0]),slice(m+P[0],m+sum(P)),m+sum(P)+ind]):
                ref += block['L'][l][:,:len(U[sel])]@U[sel]
            powers = np.array([nu,nu,2.,2*nu-1,2*nu-1,2*nu-1])-1.5
            logs = np.array([0,1,0,0,1,2])
            def trial_modes(x):
                return np.exp(x[...,None]*powers)*x[...,None]**logs
            ref = ref.reshape(3,n,N)
            actual_angles = np.angle((z0-a.vertices[i])*(-np.exp(-2j*np.pi*i/5)))
            assert np.max(abs(actual_angles-theta))<3e-5
            exp0 = trial_modes(np.log(R0))
            err = ref-np.einsum('ij,jkil->kil',exp0,K)
            K[2] += err/np.sqrt(R0[:,None])
            for q,B in [('F',K),('Z',out*H[:,:,None])]:
                B = B.reshape(len(powers),-1,len(w),N)
                for suffix,cut in [('',-25-math.log(2)+0*u),('32',u)]:
                    # Factor the six by six scalar moment Gram at each angle.
                    v0,w0 = p.quad(np.array([0.,4.,12.,32.,72.,200.]),24)
                    mat = trial_modes(cut[:,None]-v0)*np.sqrt(w0[:,None])
                    _,tri = np.linalg.qr(mat,mode='reduced')
                    for row in tri.transpose(1,0,2):
                        W = np.einsum('ij,jkil->kil',row,B).reshape(-1,N)
                        pieces[q+suffix] += W.T@W
    norms = {q:b.top(B) for q,B in pieces.items()}
    log('global end',rule,norms)
    np.savez(folder/f'tail{rule}_{key}',**pieces)
    return norms


def tip_direction(f,i,side):
    e = (i-side)%5
    name = a.branch(f,e)
    x = -np.linspace(16,24,25)
    mat = np.stack([np.ones_like(x),np.exp((a.nu-1)*x),np.exp(x),np.exp((2*a.nu-2)*x)],axis=1)
    y = a.table(b.cache,name)(x*(1-2*(side^(e>2))))*[1,-1 if e>2 else 1]
    return la.lstsq(mat,y)[0][1]


def leading_edges(folder,rule,key):
    coeff = np.zeros((4,2,2,N))
    U = [trial(folder,f,key) for f in range(2)]
    for j,edge_name in enumerate(p.names):
        for f,i,weights in sectors(j):
            name = a.branch(f,i)
            ray = a.vertices[i+1]-a.vertices[i]
            for site in ([i] if j==0 else [i,i+1]):
                h = int(site!=i)
                A,J,grad,xy,det = angle_power(f,site,rule,np.array([(2*h-1)*a.phi]),U[f])
                shift = tip_direction(f,site,h)
                M = np.array([ray.real,ray.imag])@b.metrics[f,site][0]
                speed = la.norm(M)
                p0 = J[0,1:3]
                tau0 = xy[0]*(1-2*h)
                def value(t):
                    # First variation of endpoint ambient normal and graph conormal.
                    pv = p0+t*J[0,[3,4,4,5]].reshape(2,2)@xy[0]/(a.nu-1)
                    tau = tau0+t*(1-2*h)*a.nu*shift
                    v0,q = a.conormal(f,tau[None],pv[None])
                    return np.einsum('i,icj,c->j',v0[0],grad,q[0],optimize=True)
                v0,q = a.conormal(f,tau0[None],p0[None])
                Q = np.einsum('i,lcij,c->lj',v0[0],A[:2,:,1:3,0],q[0],optimize=True)
                Q[0] += (value(1e-5)-value(-1e-5))/2e-5
                d = np.log(b.L[j]/speed)
                Q[0] += d*Q[1]
                Q[1] *= -1
                Q *= np.exp((a.nu-1.5)*d)/np.sqrt(speed)
                for l,r in enumerate(weights):
                    coeff[j+l,h^(name=='1b')] += r*Q
    coeff[0,1] = coeff[0,0]
    return coeff


def rest_edge(folder,key,y):
    """Further power terms in R from the full radial matrix, measured in flat tangent coordinates."""
    out = np.zeros((4,2,len(y),N))
    U = [trial(folder,f,key) for f in range(2)]
    for j in range(3):
        for f,i,weights in sectors(j):
            name = a.branch(f,i)
            v0 = a.vertices[i+1]-a.vertices[i]
            v0 = np.array([v0.real,v0.imag])
            for site in ([i] if not j else [i,i+1]):
                h = int(site!=i)
                speed = la.norm(v0@b.metrics[f,site][0])
                J = a.tip(f,site,b.cache)[0]
                pv = b.cache['p'+name][-1 if j==0 or (h^(name=='1b')) else 0]
                eta,normal = a.conormal(f,(v0@la.inv(J))[None],pv[None])
                e0 = v0*(1-2*h)
                dr,dt = eta[0]@J@np.array([e0,[-e0[1],e0[0]]]).T
                r = np.log(2*b.L[j]/speed)-y
                R = a.radii(r)[:2]
                R[:,:,:2] = 0.
                R = (R@a.RC)*np.exp(-1.5*(r-np.log(2))[:,None])/np.sqrt(speed)
                T = a.angular(np.array([(2*h-1)*a.phi]))
                X = U[f]
                H = 0.
                for side in (0,1):
                    D = R[1]*(dr*T[0,0,side])+R[0]*(dt*T[1,0,side])
                    for _,left,right,vec in a.edgeinfo(f,(site-side)%5):
                        H += (normal[0]@vec)*(D@X[right if side else left])
                sel = slice(2,None) if site else slice(2+f,None,2)
                C = (R[0,:,:,None]*(dt*T[1,0,sel])).reshape(len(y),-1)
                ind = a.layout()[0][f][site][-C.shape[1]:]
                H += normal[0,2]*(C@X[m+sum(P)+ind])
                for l,r0 in enumerate(weights):
                    out[j+l,h^(name=='1b')] += r0*H
    out[0,1] = out[0,0]
    return out


def uncut_angle(folder,rule,key):
    """H^1.5 on an expanding window, with a separately computed half-line expansion."""
    from scipy.fft import rfft,rfftfreq
    x = lin_grid(rule)
    step = x[1]-x[0]
    X = np.load(folder/f'fit_{key}.npz')['X']
    full = np.load(folder/f'full{rule}_{key}.npz')
    tips = np.load(folder/f'tips{rule}.npy')@X-np.eye(5,N,k=350)
    w = full['volume']
    angles = angle_data(x,rule)
    end = leading_edges(folder,rule,key)
    t = 21*2.**-32
    testx = float(edge['24'].par2x(np.log(t/(1-t))))
    # Direct e24 point on the global trial. The cone vanishes on scalar 350.
    test,lims = edge_basis(1,0,1,np.array([testx]))
    J = trial(folder,1,key)
    s = a.expit(testx)
    point = (test[0]@J[:,350]-((1-s)*lims[0]+s*lims[1])@X[:,350])/np.sqrt(b.L[1]*s*(1-s))
    diagnostics = dict(point=float(point),point_x=testx,point_u=testx+math.log(b.L[1]),
                       tip=b.top(tips.T@tips),volume=la.norm(w))
    size = round([96,120][rule]/step)
    y = (np.arange(size)+.5)*step
    mask = y>=24.
    high = y[mask]
    R = rest_edge(folder,key,high)
    xfar = high[high<32.]
    physical = end_physical(folder,key,xfar)
    xx = np.r_[-xfar[::-1],xfar]
    near = xx
    # The constant cap region has unit mask. Evaluate the small corrections in logit coordinates.
    geom = angle_data(near,rule)
    for j in range(4):
        extra = edge_rhs(j,key,near,*geom)
        physical[j,0] += extra[len(xfar)-1::-1]
        physical[j,1] += extra[len(xfar):]
    discrepancy = 0.
    G = np.zeros((N,N))
    G2 = G.copy()
    tail = G.copy()
    tail2 = 0.
    for j in range(4):
        clean = np.load(folder/f'trace{rule}_{j}.npy')@X+np.load(folder/f'vert{rule}_{key}_{j}.npy')
        response = edge_rhs(j,key,x,*angles)
        raw = clean+response
        rows = []
        for side in range(2):
            B = raw[len(x)//2:] if side else raw[len(x)//2-1::-1]
            C = end[j,side]
            E = (C[0]+high[:,None]*C[1])*np.exp((1.5-a.nu)*high[:,None])+R[j,side]
            # Subleading regular order-two term. Estimate the constant from the
            # final half unit of overlap, not by continuing endpoint differences.
            n = len(B)-sum(~mask)
            Q = (B[-n:]-E[:n])*np.exp(high[:n,None]/2)
            E += np.exp(-.5*high[:,None])*Q[n//2:].mean(axis=0)
            L = len(xfar)
            discrepancy += step*la.norm(physical[j,side]-E[:L])**2
            # Continue the small regular remainder at the handoff.
            E[L:] += np.exp(-.5*(high[L:]-high[L-1]))[:,None]*(physical[j,side,-1]-E[L-1])
            E[:L] = physical[j,side]
            # Join the two evaluations of the same residual in their overlap.
            z = high[:n,None]-24.
            blend = z**3*(10-15*z+6*z*z)
            E[:n] = E[:n]*blend+(1-blend)*B[-n:]
            A = np.vstack([B[:-n],E])
            rows.append(A)
            h = y>=32+math.log(b.L[j])
            T = A[h]
            tail += step*T.T@T
            tail2 += step*(la.norm(T)**2+2*la.norm(np.diff(T,axis=0)/step)**2+
                          la.norm(np.diff(T,n=2,axis=0)/step**2)**2)
            if not j:
                diagnostics['e12_peak_tail'] = float(la.norm(T,axis=1).max())
            if j==1:
                dx = a.nu-1.5
                u = (C[0]+700*C[1])*np.exp(-700*dx)
                v0 = np.exp(-700*dx)*C[1]
                val = ((la.norm(u+v0/(2*dx))**2+la.norm(v0/(2*dx))**2)/(2*dx))
                diagnostics['witness_squared'] = diagnostics.get('witness_squared',0.)+float(val)
        values = np.vstack([rows[0][::-1],rows[1]])
        freq = 2*np.pi*rfftfreq(len(values),step)
        Y = rfft(values,axis=0,workers=2)*np.sqrt(2*step/len(values))
        Y[[0,-1]] /= np.sqrt(2.)
        T = Y*(1+freq**2)[:,None]**.75
        G += T.real.copy().T@T.real.copy()+T.imag.copy().T@T.imag.copy()
        T = Y*(1+freq**2)[:,None]
        G2 += T.real.copy().T@T.real.copy()+T.imag.copy().T@T.imag.copy()
    diagnostics.update(direct_end_difference=math.sqrt(discrepancy),edge=b.top(G),edge_h2=b.top(G2),trace_h2=np.sqrt(np.trace(G2)),
                       G=b.top(G+tips.T@tips+np.outer(w,w)),end_L2=b.top(tail),
                       end_H2_frobenius=math.sqrt(tail2),witness=math.sqrt(diagnostics.pop('witness_squared')))
    log('uncut flux',rule,diagnostics)
    return diagnostics


def evaluate(folder,key):
    tests = []
    for rule in (0,1):
        setup_cone(folder,448+32*rule)
        stats = uncut_angle(folder,rule,key)
        full = np.load(folder/f'full{rule}_{key}.npz')
        glob = np.load(folder/f'tail{rule}_{key}.npz')
        Z0 = b.top(full['Z']+full['shell']+tail_matrix())
        Z = Z0+b.top(glob['Z'])
        F = b.top(full['F']+glob['F'])+5.962e-8
        tests.append(dict(flux=stats,Z=Z,F=F,G=stats['G'],finite_Z=b.top(full['Z']),
                          finite_F=b.top(full['F']),continuation_Z=b.top(full['shell']),
                          global_Z=b.top(glob['Z']),global_F=b.top(glob['F']),
                          global_tail_Z=b.top(glob['Z32']),global_tail_F=b.top(glob['F32']),
                          combined_Z_before_global_end=Z0,price=prices(Z,F,stats['G'])))
    ratios = {key:tests[1][key]/tests[0][key] for key in ['Z','F','G']}
    result = dict(cut=key,fit=tests[0],fine=tests[1],ratios=ratios)
    log('screen',json.dumps(result))
    for t in tests:
        r = t['price']
        assert r['z']<=75 and r['strong']<=.002 and r['G']<=.05 and r['M']<=6300
        assert abs(t['flux']['point'])*math.sqrt(math.pi)<.05 and t['flux']['witness']<1e-7
    assert ratios['F']<1.25 and max(ratios['Z'],ratios['G'])<1.02
    return result


def end_coordinate(j,side,y):
    """Interpolate the log distance using the certified prefix and suffix table."""
    from scipy.interpolate import CubicSpline
    name = p.names[j]
    rows = json.loads((HERE/'c1_curves_cert.json').read_bytes())['tables'][name]
    table = []
    for m0,e0,left,dl,right,dr,*_ in rows:
        if not left or not right:
            continue
        t = math.ldexp(m0,e0)
        s = math.log((right+dr*.5)/(left+dl*.5))*(-1 if side else 1)
        if s>12:
            table.append((s,math.log((1-t if side else t)/(2 if not j else 1))))
    x,u = np.array(sorted(table)).T
    keep = np.r_[True,np.diff(x)>1e-8]
    assert x[0]<min(y) and max(y)<x[-1]
    return np.exp(CubicSpline(x[keep],u[keep]+x[keep])(y)-y)


def end_physical(folder,key,y):
    """Use a translated reference origin. Only the polynomial is in absolute coordinates."""
    shape = np.zeros((4,2,len(y),N))
    fields = [trial(folder,f,key) for f in [0,1]]
    for j in range(3):
        for f,i,weights in sectors(j):
            name = a.branch(f,i)
            ray = a.vertices[i+1]-a.vertices[i]
            dv = np.array([ray.real,ray.imag])
            for site in ([i] if not j else [i,i+1]):
                side = int(site!=i)
                right = 1 if j==0 else side^(name=='1b')
                R = end_coordinate(j,right,y)
                z = R*ray*(1-2*side)
                rp = R*(2 if j==0 else 1)
                pv = p.spline(np.linspace(-36,36,721),b.cache["p"+name],k=7)((2*right-1)*(np.log1p(-rp)-np.log(rp)))
                J,G = a.tip(f,site,b.cache)
                tip = b.cache['p'+name]
                h = np.array([28.,31.,34.])
                weights0 = la.solve(np.stack([np.ones(3),np.exp(-(a.nu-1)*(h-28)),np.exp(-(h-28))]),[1.,0.,0.])
                N0 = weights0@p.spline(np.linspace(-36,36,721),tip,k=7)((2*right-1)*h)
                eta0,n0 = a.conormal(f,(dv@la.inv(J))[None],N0[None])
                s0 = eta0[0]@J
                center = a.vertices[site]
                # The recurrence is not translation invariant. All other fields are.
                ref = a.vertices
                U = fields[f]
                grad = np.zeros((2,len(y),3,N))
                try:
                    a.vertices = ref-center
                    Y = a.geom(f,z,b.cache)
                    X,_ = a.invmap(Y)
                    tang = dv@Y[1:3].transpose(1,0,2)
                    eta,n = a.conormal(f,tang,pv)
                    s = np.einsum('ni,inj->nj',eta,X[1:3,:,1:3])
                    # Fit the small *geometric differences* in R^(nu-1),R and
                    # R^(2nu-2) before dividing them by sqrt(rho).  The reference
                    # chord remainders use rounded endpoint ordinates at logit 36.
                    # Continuing their quotient naively causes a growing affine bias.
                    probe = np.linspace(14.,21.,32)
                    rr = end_coordinate(j,right,probe)
                    yp = a.geom(f,rr*ray*(1-2*side),b.cache)
                    tr = dv@yp[1:3].transpose(1,0,2)
                    ep,np0 = a.conormal(f,tr,edge[name].p((2*right-1)*probe))
                    sp = np.einsum('ni,inj->nj',ep,a.invmap(yp)[0][1:3,:,1:3])
                    def series(r):
                        return (r[:,None]*np.exp(14))**np.array([0.,a.nu-1,1.,2*a.nu-2,a.nu])
                    coeff = la.lstsq(series(rr),np.c_[sp,np0])[0]
                    off = series(R)[:,1:]@coeff[1:]
                    ds,dn = off[:,:2],off[:,2:]
                    s,n = s0+ds,n0+dn
                    with old.localize(f,site) as (idx,_):
                        T0 = a.globaljet(f,np.array([0j]))[1:3,0]@U[idx]
                        for ii in np.array_split(np.arange(len(y)),len(y)//140+1):
                            grad[:,ii] = a.globaljet(f,z[ii])[1:3]@U[idx]
                    q = a.local(site,z)
                    dr = np.einsum('ni,in->n',s,a.rad(q)[1:3])/R
                    dt = np.einsum('ni,in->n',s,a.angle(q)[1:3])
                    Q = a.radii(np.log(2*R))[:2]@a.RC
                    T = a.angular(np.array([(2*side-1)*a.phi]))
                    term = np.einsum('ni,incj,nc->nj',s,grad-T0[:,None],n,optimize=True)
                    term += np.einsum('ni,icj,nc->nj',ds,T0,n,optimize=True)
                    term += np.einsum('i,icj,nc->nj',s0,T0,dn,optimize=True)
                    for l in (0,1):
                        D = Q[1]*(dr*T[0,0,l])[:,None]+Q[0]*(dt*T[1,0,l])[:,None]
                        for _,left,rt,vec in a.edgeinfo(f,(site-l)%5):
                            term += (n@vec)[:,None]*(D@U[rt if l else left])
                    sel = slice(2,None) if site else slice(2+f,None,2)
                    C = (Q[0,:,:,None]*(dt[:,None]*T[1,0,sel])[:,None]).reshape(len(y),-1)
                    ind = a.layout()[0][f][site][-C.shape[1]:]
                    term += n[:,2,None]*(C@U[m+sum(P)+ind])
                    for ii in np.array_split(np.arange(len(y)),1+len(y)//256):
                        for info,L0 in old.packets(f,site,z[ii],X[:,ii],True):
                            D = np.einsum('ni,inm->nm',eta[ii],L0[1:3])
                            for q0,vec in info:
                                term[ii] += (n[ii]@vec)[:,None]*(D@U[q0])
                finally:
                    a.vertices = ref
                # On the boundary the zero-trace polynomial's product rule has
                # only the differentiated d_i factor. Divide that factor out.
                # The undifferentiated polynomial at the endpoint is obtained
                # by differentiating both incident distance factors.
                base = a.poly(np.array([center]))
                v0 = dv*(1-2*side)
                for l,odd in enumerate([0,1,f]):
                    length = P[l] if l<2 else base[odd].shape[-1]
                    col = m+sum(P[:l])
                    coeff = base[odd][[3,4,4,5],0,:length].reshape(2,2,length)*np.array([[2,1],[1,2]])[:,:,None]
                    val = np.einsum('i,ijk,kq->jq',v0,coeff,U[col:col+length],optimize=True)
                    term += (R*n[:,l])[:,None]*(s@val)
                if j:
                    placeholder = dict(fields=[np.zeros((V[o],1)) for o in (0,1,f)])
                    ends = old.baseedge(f,i,np.array([.5]),placeholder,b.cache,np.zeros((m,1)))[1]
                    term += a.expit(-y)[:,None]*((ends[right]-ends[1-right])@U[:m])
                norm = np.sqrt(b.L[j]*a.expit(-y)*a.expit(y))
                for l,r in enumerate(weights):
                    shape[j+l,right] += r*term/norm[:,None]
    shape[0,0] = shape[0,1]
    return shape


DESIGN = HERE/'c2_unified_trial_design.npz'
CERT = HERE/'c2_unified_tails_cert.json'


def incidence():
    """Construction checks. The gauge is in exact frames, never in rounded Cartesian copies."""
    for j,edge_name in enumerate(p.names):
        for f,i,_ in sectors(j):
            face = a.branch(f,i)
            for side in [0,1]:
                tip = i+side if j else i
                for k0,(_,left,right,v0) in enumerate(a.edgeinfo(f,i)):
                    idx = a.ids[edge_name][k0][1+(side^(face=='1b'))]
                    assert np.array_equal(idx,right if side else left)
                    assert np.array_equal(old.extra[idx[0]],old.extra[(right if side else left)[0]])
                assert any(h==(side if j else 0) for h,*_ in lifts[f,tip])
    assert np.array_equal(a.ids['12'][0][1],a.ids['12'][0][2])
    assert not a.edgeinfo(1,2)
    assert all(np.max(abs(H(np.array([-20.,-10.,-4.]))[:,2,:]))<2e-12
               for L in lifts.values() for _,_,_,H in L)
    assert not link[:,:,350:356].any()
    for key in CUTS:
        lo,hi = CUTS[key]
        assert lo<hi<=math.log(.03)
        assert np.array_equal(cutoff(key,np.array([lo,hi]))[0],[1.,0.])


def freeze(folder,result):
    """Serialize dyadic factors without saving a sampled Mellin sum."""
    import io
    import zipfile
    key = result['cut']
    incidence()
    rows = {}
    with np.load(LEGACY,allow_pickle=False) as original:
        for name in original.files:
            if name in ('axes','frame','complement','radial') or name.startswith(('poly_','ids_')):
                rows[name] = original[name]
    X = np.load(folder/f'fit_{key}.npz')['X']
    rows['trace'] = X
    for f in (0,1):
        Y = trial(folder,f,key)
        assert np.array_equal(Y[:m],X)
        for l,r in enumerate([slice(m,m+P[0]),slice(m+P[0],m+sum(P)),slice(m+sum(P),m+sum(P)+V[f])]):
            rows[f'field_{f}_{l}'] = Y[r]
        for i in range(3):
            rows[f'bubble_{f}_{i}'] = Y[m+sum(P)+bubble_range(f,i)]
    manifest = dict(version=3,dyadics='little-endian IEEE754 binary64 as uint64',
                    columns=N,split=[50,6,63],order=['12','Re24','Re48_1','Re48_2','Im24','Im48_1','Im48_2'],
                    cone='P6-A Hermite, P5-B E and H, exact continuous band [0,14]',
                    mid=['-14','-3.6'],deep=['log(.01)','log(.03)'],scalar=[350,356],
                    q=[0,0,0,0,35,-84,70,-20],global_cut=False,degree=[10,10,46],angular=20,
                    radial=['.164',5],packet=['3.2','.155',119,'.23','.17','.5'],
                    bubble=['.015','.2','.195',51,'.26',14,4],volume='12 int_F1(z-p.w) - e355')
    assert key=='D'
    rows['schema'] = np.frombuffer(json.dumps(manifest,sort_keys=True).encode(),dtype='u1')
    buf = io.BytesIO()
    with zipfile.ZipFile(buf,'w') as Z:
        for name,value in sorted(rows.items()):
            if value.dtype.kind=='f':
                assert np.all(np.isfinite(value))
                value = np.ascontiguousarray(value,dtype='<f8').view('<u8')
            block = io.BytesIO()
            np.save(block,value,allow_pickle=False)
            Z.writestr(zipfile.ZipInfo(name+'.npy'),block.getvalue(),compress_type=zipfile.ZIP_DEFLATED)
    with DESIGN.open('xb') as file:
        file.write(buf.getvalue())


def stage_one(workers,propose=False):
    load_math(workers)
    with tempfile.TemporaryDirectory(prefix='unified-') as base:
        folder = Path(base)
        setup_cone(folder)
        incidence()
        for f in range(2):
            assembly(folder,f)
            particulars(folder,f,CUTS)
        for rule in (0,1):
            projected_edges(folder,CUTS,lin_grid(rule),rule)
        fit(folder,CUTS)
        for rule in [0,1]:
            setup_cone(folder,448+32*rule)
            full_audit(folder,rule,'D')
            tail_global(folder,rule,'D')
        result = evaluate(folder,'D')
        if propose:
            freeze(folder,result)


def options():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--stage1',action='store_true',help='measured fit and independent audit only')
    group.add_argument('--verify',action='store_true',help='recompute the interval record without writing')
    parser.add_argument('--workers',type=int,default=8,choices=range(1,17))
    return parser.parse_args()


if __name__=='__main__':
    args = options()
    if args.stage1 or not DESIGN.exists():
        if args.verify:
            raise FileNotFoundError(DESIGN)
        if sys.platform=='darwin' and os.getenv('MallocLargeCache')!='0':
            os.execve(sys.executable,[sys.executable,'-B',*sys.argv],dict(os.environ,MallocLargeCache='0'))
        stage_one(args.workers,propose=not args.stage1)
        if args.stage1:
            sys.exit(0)


def exact_setup():
    """Select the same 224-bit Arb backend as the pinned P9-A and P10-C1 certificates."""
    global np,base,R,M,Z,C,PI,A,eye,read,SURROGATE,unit,add,mul,dot,norm,cross,dyadic,sym_upper
    try:
        import flint
    except ImportError:
        path = Path.home()/'.cache/uv/archive-v0'
        pkgs = [sorted(path.glob('*/lib/python3.13/site-packages/'+d+'.dist-info'))[0].parent
                for d in ['python_flint-0.9.0','numpy-2.5.5']]
        exe = Path.home()/'.local/share/uv/python/cpython-3.13-macos-aarch64-none/bin/python3.13'
        os.execve(exe,[str(exe),'-B',str(Path(__file__).resolve()),*sys.argv[1:]],
                  dict(os.environ,PYTHONPATH=os.pathsep.join(map(str,pkgs))))
    import numpy as np
    assert flint.__version__=='0.9.0'
    flint.ctx.prec=224
    import c2_projector_and_tails as base
    R,M,Z,C,PI,A = base.R,base.M,base.Z,base.C,base.PI,base.A
    eye,read,SURROGATE = base.eye,base.read,base.SURROGATE
    unit,add,mul,dot,norm = base.unit,base.add,base.mul,base.dot,base.norm
    cross,dyadic,sym_upper = base.cross,base.dyadic,base.sym_upper


PINS = {
    'c2_unified_trial_design.npz':'428bea62ab85d82b04edb29a70899732b1e1950d5a580e920eeff62fd23e49b6',
    'c2_projector_and_tails.py':'92f6bc746c75fb39e108f05ee361dc0917a838bd8a95e34c6f1242628c85a1bf',
    'c2_projector_tails_cert.json':'fc00c68c9b3c721eea0f9cfe99fe62ee85b7ade9ba967e55daf9657618bd32db',
    'c1_bulk_cert.json':'0c46e5d6aabd46614c5e718fbf1e7e2b7926b4a54f9b23042e37d78f8f444996',
    'c1_curves_cert.json':'801fb09b99a09224eefe4b2658b4423237345094bc652559a6536bf8b399b626',
    'c1_charts_cert.json':'8485755889ab3d523411bc93ce176c3725af3aa2b1da69b591d67ca83dceb4e7',
    'c2_trial_design.npz':'d4a97b18aa5616a05e3d64344620fc5a741b603857bd4cb35a84b94fa2905692'
}


def validated_design(bundle):
    for path,sha in PINS.items():
        assert base.sha(HERE/path)==sha,path
    for path,sha in base.PINS.items():
        assert base.sha(ROOT/path)==sha,path
    old = np.load(LEGACY,allow_pickle=False)
    expected = {name for name in old.files if name!='repair_schema' and not name.startswith('far_')}
    assert set(bundle.files)==expected and len(bundle.files)==len(expected)
    manifest = json.loads(bundle['schema'].tobytes())
    assert manifest['version']==3 and not manifest['global_cut']
    assert manifest['mid']==['-14','-3.6'] and manifest['q']==[0,0,0,0,35,-84,70,-20]
    assert manifest['deep']==['log(.01)','log(.03)']
    shapes = {}
    norms = {}
    for name in sorted(expected-{'schema'}):
        t = bundle[name]
        if name.startswith(('ids_','poly_')) or name in ['axes','frame','complement','radial']:
            assert np.array_equal(t,old[name])
        else:
            assert t.shape==(old[name].shape[0],N)
        shapes[name] = list(t.shape)
        if not name.startswith('ids_'):
            assert t.dtype==np.dtype('<u8')
            x = t&0x7fffffffffffffff
            assert x.max()<0x7ff0000000000000
            if not name.startswith('poly_'):
                norms[name]=base.upper(R(float(x.max().view('<f8'))))
    assert bundle['trace'].shape==(1450,N)
    return dict(sha256=base.sha(DESIGN),bytes=DESIGN.stat().st_size,shapes=shapes,schema=manifest,max_entry=norms)


def inherit():
    ancestor = read(HERE/'c2_projector_tails_cert.json')
    assert ancestor['bits']==224
    projector = ancestor['projector']
    assert projector['stieltjes_defect']<1.e-40 and projector['discarded_85_upper']<3.e-14
    assert projector['input_dimension']==797 and projector['gram_defect']<3.211e-14
    assert projector['stieltjes_order']==198
    cone = ancestor['repair']['cone_tail']
    assert cone['U']==32 and cone['columns']==797 and cone['material_norm_upper']<49.102
    assert cone['strong']<5.962e-8 and cone['localized_angle']<4.22e-8
    assert cone['volume']<4.02e-33
    return dict(projector={k:v for k,v in projector.items() if k!='concentration_dyadic'},
                geometry=ancestor['geometry'],continuous_cone=cone)


def transfer():
    bulk = read(HERE/'c1_bulk_cert.json')
    assert bulk['bits']==224 and bulk['P7A']['rank']==797
    assert bulk['P7A']['guard_change']==['2e-10','8e-9']
    guards = list(base.G['bulk'])
    guards[4:6] = bulk['P7A']['guard_change']
    p,h2,h3,h4,u,v,W = map(R,guards)
    a0,b0,c0 = [t*R('.14')**R('.64') for t in (h2,h3,h4)]
    cp = base.multiplier([p,a0,b0,c0])
    ctr = norm([u,v+2*a0*u,u])
    scale = (1+cp**2).sqrt()
    assert cp<R('.398428') and ctr<R('9e-9') and scale<R('1.07645')
    assert R(bulk['P7A']['after']['beta'][1])<R('.170473')
    assert R(bulk['P7A']['after']['b_har'][1])<R('85.6852')
    return dict(cp=base.upper(cp),ctr=base.upper(ctr),scale=base.upper(scale),bulk=guards,
                price=bulk['P7A']['after'])


# Same tangent image calculation as P10-C1, now with all 797 input columns.
def tips(bundle):
    points = base.points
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
    target = M([[int(j==350+i) for j in range(N)] for i in range(5)])
    residual = axes*E*M(slopes)-target
    err = norm(residual.entries())
    assert err < R('.002')
    quant = base.fixed_mat(residual.mid(),192)
    rho = norm((residual-base.scale(quant,192)).entries())
    assert rho<R('1e-50')
    return (dict(status='[PROVED]',axes=base.pack_rect(axes),residual=base.pack_rect(residual),
                 frobenius_upper=base.upper(err),support=[0,N],
                 gram=base.packed(quant.transpose()*quant,384),gram_error=base.upper((2*err+rho)*rho)),
            jets,M(slopes),E)


def regression(g):
    """Confirm regular welded branches and prefix/suffix placement at the old witnesses."""
    rows = {}
    for k,t in [('12',1-R((1,-45))),('48',R((1,-46))),('24',R((21,-32)))]:
        models = list(g.candidates(k,t,R((1,-52)),32))
        assert len(models)==1
        G = [v.eval(R(0)) for v in models[0][0]]
        i,j = [int(v) for v in t.man_exp()]
        row, = [q for q in base.P9['tables'][k] if q[:2]==[i,j]]
        b = 4 if k=='12' else 2
        s = R(row[b]).union(R(row[b]+row[b+1]))/10**40
        L = base.P9['branches'][k]['length']
        u = (s/(1-s/R(L[0]).union(R(L[1])))).log()
        if k in ['12','48']:
            assert u < -32
        else:
            assert R('-20.04')<u<R('-20.03')
        if k=='12':
            assert G[0].contains(0) and G[1].overlaps(t*g.bk)
        if k=='48':
            assert all(q.is_finite() for q in G)
        rows[k] = dict(t=[i,j],upper_log_radius=-base.lower(-u),incidence=0,gauge=0)
    return rows


def distance_frame():
    r = 1/(2*(PI/5).sin())
    return [C((2*PI*i/5).cos(),(2*PI*i/5).sin())*r for i in range(5)]


def arc24_point(g,t):
    panel = g.panel('24',t,R((1,-52)),32)
    V = [v[0] for v in panel['V']]
    x,y,z = g.mv(g.frames['24'],V)
    p = panel['g']['24'][0][0]
    n = unit([-p,-(z-p*x)/y,R(1)])
    eta = mul(-1,cross(n,unit([x,y,z])))
    # All nonlocal terms need only the curve *values* at this point.
    pts = distance_frame()
    z0 = pts[0]+t*(pts[1]-pts[0])
    D = [pts[(l+1)%5]-pts[l] for l in range(5)]
    d = [((z0-pts[l])/D[l]).imag/(2*PI/5).sin() for l in range(5)]
    d[0] = R(0)
    B = [math.prod(d[(l+j)%5] for j in [1,2,3]) for l in range(5)]
    W = [q/sum(B) for q in B]
    v = base.points()[1]
    offsets = []
    for l,name in enumerate(['24','48','8','48','24']):
        if name=='8':
            offsets.append([R(0),R(0)])
            continue
        a0,b0 = abs(z0-pts[l]),abs(z0-pts[(l+1)%5])
        q = a0/(a0+b0)
        param = q if l<3 else 1-q
        models = list(g.candidates(name,param.mid(),R((1,-52)),32))
        assert len(models)==1 and param.rad()<R('1e-54')
        G = [r.eval((param-param.mid())*2**52) for r in models[0][0]]
        Y = list(g.proj('2' if name=='48' else name,G)[:2])
        if l>2:
            Y[1] = -Y[1]
        offsets.append([(Y[j]-(1-q)*v[l][j]-q*v[(l+1)%5][j])/(q*(1-q)) for j in range(2)])
    def deriv(direction):
        dd = [(direction/w).imag/(2*PI/5).sin() for w in D]
        dB = [sum(dd[(l+j)%5]*math.prod(d[(l+h)%5] for h in [1,2,3] if h!=j)
                  for j in [1,2,3]) for l in range(5)]
        dw = [(q-w*sum(dB))/sum(B) for q,w in zip(dB,W)]
        h1 = [dw[l]*d[l-1]+W[l]*dd[l-1] for l in range(5)]
        return dw,h1,dd[0]*math.prod(d[1:])
    tangent = [x,y]
    # On edge zero, displacement along i*D has zero derivative of the
    # distance ratio. Therefore the quotient's derivative drops out.
    normal = C(0,1)*D[0]
    dw,dh,_ = deriv(normal)
    N0 = [sum(w*y[j]+s*b[j] for w,y,s,b in zip(dw,v,dh,offsets)) for j in range(2)]
    u0,u1 = (M([eta[:2]])*M([tangent,N0]).inv()).entries()
    direction = D[0]*u0+normal*u1
    return z0,pts,direction,n,*deriv(direction)


def radial_point(v):
    nu = PI/A
    e = v.exp()
    w = (1-e)**5
    dw = -5*e*(1-e)**4
    rows = []
    for l,j in [(nu,0),(nu,1),(2,0),(2*nu-1,0),(2*nu-1,1),(2*nu-1,2),
                (nu+1,0),(3*nu-2,0),(2*nu,0),(2*nu,1),(7,0),(14,0),(25,0),(40,0)]:
        t = (l*v).exp()*v**j
        rows.append((w*t,(dw+w*(l+j/v))*t))
    for j in range(62):
        y = -j*R('.164')
        sig = R('.164')*R('1.48')
        g = ((-(v-y)**2/(2*sig**2))+R('1.5')*y).exp()
        rows.append((w*g,(dw-w*(v-y)/sig**2)*g))
    return M(rows).transpose()


def packet_point(t,coeff,arms,dv,dtheta):
    """Both D arms have equal speed. Evaluate the harmonic Gaussian integrals."""
    sigma = R('.23')
    val = R(0)
    mult = C(0,1)
    logt = t.log()
    # Full real Fourier integral by conjugation. Bernstein log ellipse 0.5
    # on panels of width .25 stays at most .066 away from the real axis.
    nodes = base.gl(R(0),R('.25'),48)
    assert R('.125')*R('.5').sinh()<R('.066')
    assert 60*R('1e7')*(-R(48)).exp()*10<R('1e-10')
    for j in range(240):
        for s,w in nodes:
            k0 = s+R(j)/4
            z = R('1.5')+mult*k0
            inc = (mult*k0*(logt+R('3.2'))).exp()
            factor = (mult*k0*R('.155')).exp()
            series = C(0)
            for t0 in reversed(coeff):
                series = series*factor+t0
            s0,c0 = (A*z).sin_cos()
            val += w*((inc*series*z*(arms[0]*(dv-dtheta*c0/s0)+arms[1]*dtheta/s0)).real
                        *(-(sigma*k0)**2/2).exp())
    value = sigma*(2/PI).sqrt()*t**R('1.5')*val
    assert max(map(abs,coeff))<1 and abs(dv*t)<20 and abs(dtheta*t)<20
    assert max(map(abs,arms))<2
    # 1e-10 on the normalized unit-radius integrals, including the Gaussian tail.
    return value+R(0,R('1e-10')*t.sqrt())


def scalar350(bundle,g,jets,slopes,E):
    t = R((21,-32))
    x,pts,direction,n,dw,dh,dp = arc24_point(g,t)
    o = R(0)
    vals = lambda key:[R(float(z)) for z in bundle[key][:,350].view('<f8')]
    trace = vals('trace')
    I = {key:bundle['ids_'+key] for key in ('24','48')}
    u = [g.si-y for y in g.A]
    w = unit(add(unit(u),[1,0,0]))
    F48 = (eye(3)-2*M([w]).transpose()*M([w])).tolist()[1:]
    F24 = [unit(cross([1,0,0],g.sub(g.A,g.D)))]
    F = M(g.faces[1])
    def image(V,flip=False):
        v = (F*M([V]).transpose()).entries()
        return v if not flip else [v[0],-v[1],-v[2]]
    av = [o,trace[0],trace[1]]
    uv = [trace[2]/R(3).sqrt()]*3
    motion = [[o]*3,image(av),image(uv),image(uv,True),image(av,True)]
    main = sum(d*dot(n,y) for d,y in zip(dw,motion))
    for i in (0,1,3,4):
        key = '24' if i in [0,4] else '48'
        v = pts[(i+1)%5]-pts[i]
        q = (x-pts[i])/v
        dq = direction/v
        X = C(-q.imag,(q.real-R('.5'))*(1 if i<2 else -1))
        dX = C(-dq.imag,dq.real*(1 if i<2 else -1))
        for ids,row in zip(I[key],F24 if key=='24' else F48):
            L = dot(n,image(row,i>2))
            for j,k0 in enumerate(ids[:25]):
                factor = (j*PI*X).exp()*(dh[i]+(t*(1-t)*j*PI*dX if i==0 else 0))
                main += L*trace[k0]*(factor.imag if j%2 else factor.real)
    q = [[dp],[]]
    prev = [[],[]]
    poly = [[dp],[]]
    for j in range(1,47):
        cur = []
        for l in (0,1):
            y = mul(x.real,q[l])+mul(x.imag,q[1-l])+q[l]+prev[l]
            tmp = (M([y])*dyadic(bundle[f'poly_{j}_{l}'])).entries()
            cur.append(tmp)
            poly[l].extend(tmp)
        prev,q = q,cur
    fields = [vals(f'field_1_{l}') for l in range(3)]
    for l,odd in enumerate([0,1,1]):
        main += n[l]*dot(poly[odd],fields[l])
    radial = radial_point((2*t).log())*dyadic(bundle['radial'])
    phi = 3*PI/10
    local = direction/(x-pts[0])
    ds,dt = local.real,local.imag
    L = [dot(n,image(F24[0],h)) for h in (0,1)]
    ids = I['24'][0]
    for h in (0,1):
        for j,idx in enumerate(ids[25:100]):
            main += L[h]*trace[idx]*((1-h)*ds*radial[1,j]+(2*h-1)*dt/(2*phi)*radial[0,j])
    # On theta=-phi the derivative of P_j-P_{j+2} is (-1)^j(2j+3)/phi.
    baseidx = len(poly[1])
    for j in range(75):
        main += n[2]*dt*radial[0,j]*sum(-(2*l+3)/phi*fields[2][baseidx+10*j+(l-1)//2]
                                        for l in range(1,20,2))
    B = vals('bubble_1_0')
    y = (t/R('.015')).log()
    for j in range(51):
        center = -R('.2')-R('.195')*j
        coeff = (-(y-center)**2/(2*R('.26')**2)+R('1.5')*center).exp()*(1-t/R('.015'))**4
        main += n[2]*dt*coeff*sum(-(2*l+3)/phi*B[7*j+(l-1)//2] for l in range(1,14,2))
    ray = pts[1]-pts[0]
    other = pts[4]-pts[0]
    a0,b0 = (M([[direction.real,direction.imag]])*
             M([[z.real,z.imag] for z in (ray,other)]).inv()).entries()
    main += packet_point(t,[trace[i] for i in ids[175:294]],L,(a0-b0/3)/t,A.sin()*b0/t)
    entry, = [v for v in base.P9['tables']['24'] if v[:2]==[21,-32]]
    s = R(entry[2]).union(R(entry[2]+entry[3]))/10**40
    length = base.P9['branches']['24']['length']
    L = R(length[0]).union(R(length[1]))
    J = E*slopes
    val = (main-J[1,350]-(s/L)*(J[2,350]-J[1,350]))/(s*(1-s/L)).sqrt()
    base.log('e24 scalar point',val)
    assert abs(val)<R('.00002')
    return dict(t=[21,-32],column=350,absolute_upper=base.upper(abs(val)),
                scaled_upper=base.upper(abs(val)*PI.sqrt()))


def local_polynomial_bounds(z):
    """Polynomial after dividing out the common boundary product.

    Taylor through total degree six, with a complex polydisk majorant for
    discarded orders. The recurrence is the one frozen in the archive.
    """
    rad = R('1e-9')
    terms = [(i,d-i) for d in range(7) for i in range(d+1)]
    matrices = [[dyadic(z[f'poly_{j}_{l}']) for l in (0,1)] for j in range(1,47)]
    for pair in matrices:
        for mat in pair:
            assert sym_upper(mat.transpose()) < 10
    maxima = []
    for vertex in distance_frame()[:3]:
        x,y = vertex.real,vertex.imag
        assert max(abs(x),abs(y))+rad < 1
        q = [[[R(int(i+j==0))] for i,j in terms],[[] for _ in terms]]
        prev = [[[] for _ in terms] for _ in range(2)]
        tail = R(0)
        bound = R(1)
        for mats in matrices:
            step = []
            top = R(0)
            for l,mat in enumerate(mats):
                a,b = q[l],q[1-l]
                rows = []
                for pos,(i,j) in enumerate(terms):
                    X,Y = mul(x,a[pos]),mul(y,b[pos])
                    if i:
                        X = add(X,a[terms.index((i-1,j))])
                    if j:
                        Y = add(Y,b[terms.index((i,j-1))])
                    rows.append(X+Y+a[pos]+prev[l][pos])
                for block in (a,b):
                    if block[0]:
                        top = max(top,max(sum(col).upper() for col in
                            zip(*[[abs(v) for v in row] for row in block[-7:]])))
                step.append((M(rows)*mat).tolist())
            tail = (10*(tail+top*rad**7)).upper()
            prev,q = q,step
            for block in q:
                assert max(abs(v) for row in block[1:3] for v in row)<10**7
                bound = max(bound,max(sum(col).upper()+tail for col in zip(*[
                    [abs(v)*rad**(i+j) for v in row] for (i,j),row in zip(terms,block)])))
        assert bound<10**9
        maxima.append([base.upper(bound),base.upper(tail)])
    return maxima


def row_norms(x):
    """Exact dyadic inputs. Use ball multiplication only on the diagonal."""
    assert x.dtype==np.dtype('<u8') and x.shape[1]==N
    return [norm([R(v) for v in row]) for row in x.view('<f8').tolist()]


def coefficient_bounds(z,jets,slopes):
    polys = local_polynomial_bounds(z)
    base.log('local polynomial bounds',polys)
    # Aggregate in the unscaled physical powers before taking norms.
    k0 = dyadic(z['radial'][:10])
    T = z['trace']
    trace = row_norms(T)
    pol = []
    packet = []
    sums = []
    shifted = []
    angular = []
    nu = PI/A
    d = nu-R('1.5')
    sigma = R('.23')
    K = M([[sigma*(2*PI).sqrt()/A*((sigma*d)**2/2+
                 d*(R('3.2')+R('.155')*j)).exp() for j in range(119)]])
    for key in ['12','24','48']:
        n = 13 if key=='12' else 25
        for ids in z['ids_'+key]:
            for h in range(1 if key=='12' else 2):
                rows = T[ids[n+75*h:n+75*(h+1)]]
                pol.append([norm(row) for row in (k0*dyadic(rows)).tolist()])
                picks = ids[n+150+119*h:n+150+119*(h+1)]
                packet.append(norm((K*dyadic(T[picks])).entries()))
                sums.append(sum(trace[i] for i in picks))
                shifted.append([sum(trace[i]*(a*(R('3.2')+R('.155')*j)).exp() for j,i in enumerate(picks))
                                for a in [2*nu-R('1.5'),R(3)]])
    cart = []
    for f in range(2):
        for l in range(3):
            n = [36,30,576-24*f][l]
            cart.append(sum(row_norms(z[f'field_{f}_{l}'][:n])))
        U = z[f'field_{f}_2'][n:]
        for i in range(3):
            m = 20 if i else 10
            rows = U[:75*m].reshape(75,m,N)
            U = U[75*m:]
            block = []
            for j in range(m):
                block.append([norm(r) for r in (k0*dyadic(rows[:,j,:])).tolist()])
            angular.append(block)
        assert len(U)==0
    # j-th derivative maximum via the exact Legendre endpoint derivatives.
    def deriv(n,j):
        return R(math.factorial(n+j))/(2**j*math.factorial(j)*math.factorial(n-j))/(3*PI/10)**j if j<=n else R(0)
    arows = []
    for j in range(4):
        for f in range(2):
            for i in range(3):
                inds = range(f,20,2) if not i else range(20)
                block = angular[3*f+i]
                row = []
                for p in range(10):
                    val = sum((deriv(l,j)+deriv(l+2,j))*arr[p] for l,arr in zip(inds,block))
                    if j<=1:
                        val += 4*max(a[p] for a in pol)
                    row.append(val)
                arows.append(row)
    modes = [[max(row[p].upper() for row in arows[j*6:(j+1)*6]) for p in range(10)] for j in range(4)]
    affine = []
    for (f,i),(F,_,rays,vel) in jets.items():
        if (f,i)==(1,1):
            rays = rays[::-1]
        P = M([(F*M([r]).transpose()).entries()[:2] for r in rays])
        B = P.inv()*M([(v*slopes).entries() for v in vel])
        affine.append(norm(B.entries()))
    return dict(radial_by_derivative=[list(map(base.upper,row)) for row in modes],
                polynomial_unit_disks=polys,cartesian_row_sums=list(map(base.upper,cart)),
                translation=base.upper(norm(trace[:3])),pressure=base.upper(trace[3]),
                affine=list(map(base.upper,affine)),packet_poles=list(map(base.upper,packet)),
                packet_sums=list(map(base.upper,sums)),packet_shifted=[list(map(base.upper,row)) for row in shifted],max_trace_row=base.upper(max(trace)),
                max_ramp_row=base.upper(max(trace[:617])))


def dyadic_upper_matrix(cone,epsilon,bits=10):
    """Young inflation of the entire signed cone Gram, including off-diagonal terms."""
    b = cone['material_upper_matrix']
    gram = b['matrix']
    assert gram['n']==N and gram['exponent']==-150
    s = gram['signed_bytes']
    data = zlib.decompress(base64.b64decode(gram['lower_triangle_le_zlib_base64']))
    assert len(data)==N*(N+1)*s//2
    # Represent (1+1/k) G + (k+1) epsilon^2 I, with the spectral radius
    # of G included on the diagonal. Round the positive diagonal upwards.
    m = 1<<bits
    drift = R(m+1)*(epsilon**2+R(b['spectral_error'])/m)
    shift = int((drift*2**(150+bits)).upper().ceil().unique_fmpz())
    assert R((shift,-150-bits)) >= drift
    size = s+2
    out = bytearray()
    k = 0
    for i in range(N):
        for j in range(i+1):
            x = int.from_bytes(data[k:k+s],'little',signed=True)
            y = (m+1)*x+(shift if j==i else 0)
            out.extend(y.to_bytes(size,'little',signed=True))
            k += s
    assert k==len(data)
    value = (R(m+1)/m*R(cone['material_norm_upper'])**2+R((shift,-150-bits))).sqrt()
    assert value<R('50.5')
    return dict(matrix=dict(n=N,exponent=-150-bits,signed_bytes=size,
                            lower_triangle_le_zlib_base64=base64.b64encode(zlib.compress(out)).decode()),
                spectral_error=0,diagonal_integer=shift,material_norm_upper=base.upper(value))


def far_enclosure(bundle,coef,cone):
    """Global estimates for deep subcaps, kept separate from the finite shell."""
    nu = PI/A
    assert R('1.644') < nu < R('1.645')
    assert R('1.64')*A < PI
    assert max(coef['affine'])<3 and max(coef['packet_sums'])<1
    assert max(coef['packet_poles'])<1 and coef['pressure']<3 and coef['translation']<.48
    assert max(coef['cartesian_row_sums'])<1 and max(t[0] for t in coef['polynomial_unit_disks'])<154
    assert coef['max_trace_row']<3
    assert max(max(row[:2]) for row in coef['radial_by_derivative'])<4
    assert all(r[1]<.13 for r in coef['radial_by_derivative'])
    assert max(max(r) for r in coef['radial_by_derivative'])<3*10**7
    for f in range(2):
        for i in range(3):
            assert np.max(np.abs(bundle[f'bubble_{f}_{i}'].view('<f8')))<1e-4
    assert max(abs(v) for v in dyadic(bundle['radial']).entries())<3*10**7
    assert R(1)/(R(1).exp()*(nu-R('1.64')))<92
    # Actual contributing polar modes and the shifted harmonic Gaussian integral.
    sigma = R('.23')
    m3 = (1+(2/PI).sqrt()/sigma+1/sigma**2+2*(2/PI).sqrt()/sigma**3)
    assert (sigma**2*R('.5')**2/2+R('21.5')/2).exp()*m3*100 < R('1e10')
    assert abs((2*A).sin())>R('.6')
    t32 = 1000*R(-32).exp()
    assert t32 < R('1.3e-11')
    # Zeroth order costs only, no inverse derivative on the volume integrand.
    # On the reference pentagon W is a convex partition. At a vertex
    # each h=W_i d_{i-1} has at least one vanishing factor.
    assert R(2)*t32<R('1e-9')
    assert 22*76*75*R(3*10**7)*90*2*(2*t32)**R('1.5')<1
    value = (R('.48')+200*3*16*t32+3*154*16*t32**2+1+
             4*(40*t32)**nu+4*10**10*(40*t32)**2+R('1e-30'))
    assert value<2
    volume = 12*R('1.02')*value*5*PI*(R('1.001')*R(-32).exp())**2+R('1e-32')
    assert volume<R('1e-24')
    U = 320
    radius = R(-U).exp()
    t = 1000*radius
    assert t<R('1e-130')
    # Curve quotient derivatives in reference corner distance t.
    # jth entries in lists below use raw derivatives, scaled by t^j.
    E = [R(x) for x in (200,200,100,100)]
    div = [sum(math.comb(j,i)*E[i]*math.factorial(j-i) for i in range(j+1))+1
           for j in range(4)]
    # With q the nearer chord-fraction, t/q=1+O(t).
    D = [div[0],2*div[1],4*div[2]+5*div[1],8*div[3]+30*div[2]+30*div[1]]
    K = 5*max((2*D[j]+2*j*D[max(j-1,0)]+10) for j in range(4))
    assert K<10**7
    # Smooth maps, including the remaining divided differences, are O(t^2).
    assert R('1e23')*t**R('.36')<1 and K*t**R('.64')<R('1e-60')
    # Through three at rate t^1.64 in the reference disk.
    polar = R('1e6')
    # A log term takes at most 92 times its dyadic coefficient.
    assert 4*2**3*(4+R('.13')*92+3)*300 < polar
    assert R('1e40')*t**R('.36')<1
    packet = R('1e6')
    assert 4*6*40**2<packet and R('1e24')*t**R('.36')<1
    H = 3*K+polar+packet+10
    # The limiting linear map and inverse have norms below 2 and 10,
    # respectively. On the deep subcap inverse terms of higher order
    # are negligible in the scaled coordinates. Allow 11 for the first.
    D0 = 1500*H
    assert 11**3+3*11+1 < 1500
    # d/t lies in (1/11,2). Integrate over the containing planar disks.
    price = (20*PI/R('.28')).sqrt()*(R('1.001')*radius)**R('.14')
    mat = 2*D0*11**R('1.64')*price
    F = 3*mat+10*price+3*(10*PI*R('1.001')*radius).sqrt()
    # Moving frames, arclength interpolation and two logit derivatives.
    # On one outgoing ray .39 t <= s <= .6 t, rho >= .1 t.
    angle_constant = 10**5*D0
    angle = angle_constant*(R(8)/R('.28')).sqrt()*(3*radius)**R('.14')
    witness = angle_constant*R(-98).exp()*(R(2)/R('.28')).sqrt()*3**R('.14')
    assert mat < R('1e-5') and F<R('1e-5') and angle<R('5e-4')
    assert witness<R('1e-20')
    joint = dyadic_upper_matrix(cone,mat+R('1e-40'))
    del joint['matrix']
    return dict(status='[PROVED] restricted subcaps only',U_global=U,U_cone=32,
                material_global=base.upper(mat),strong_global=base.upper(F),
                strong_upper=base.upper(F+R('5.962e-8')),angle_global_H2=base.upper(angle),
                angle_upper=base.upper(angle+R('4.22e-8')),volume_U=32,volume_upper=base.upper(volume),
                reference_chart=base.upper(K),reference_remainder=base.upper(H),
                physical_remainder=base.upper(D0),angle_constant=base.upper(angle_constant),
                im24=dict(X=700,global_L2=base.upper(witness),total_L2=base.upper(witness+R('4.22e-8'))),
                joint=joint)


def homogeneous(g,key,side):
    """First, nu and second coefficients of outgoing spatial displacement."""
    names = ['b','a'] if key=='48' else [key]
    indices = {'b':[2,1],'a':[0,1],'12':[2,2],'24':[0,1]}
    corners = [g.corners[int(name=='24')][indices[name][side]] for name in names]
    eq = [g.sub(add(mul(m.gu,g.frames[a][0]),mul(m.gv,g.frames[a][1])),g.frames[a][2])
          for m,a in zip(corners,names)]
    if key=='48':
        chord = g.sub(g.U,g.A)
        eq += [chord]
        z = dot(chord,chord)
    else:
        eq += [[1,0,0],g.frames[key][1]]
        z = -2*g.bk if key=='12' else g.corners[1][1].v
    W = M(eq).inv()
    assert sum(norm(r) for r in W.transpose().tolist()[:len(names)])<R("2.31")
    v = (W*M([[0],[0],[z*(1 if key=='12' else 1-2*side)]])).entries()
    assert R('.39')<norm(v)<R('.61')
    def term(row,m,p):
        x,y = g.mv(g.frames[row][:2],v)
        t = C(m.xu*x+m.xv*y,m.yu*x+m.yv*y)
        assert t.real>0
        return -m.ic*sum(val*((t**g.nu).imag if not p else abs(t)**2) for a,val in m.W.data
                         if a==([2,0,0,0,0,0,0] if p else [0,1,0,0,0,1,1]))
    def solve(p):
        return (W*M([[term(row,m,p)] for row,m in zip(names,corners)]+[[0]]*(3-len(names)))).entries()
    return v,solve(0),solve(1)


def exact_corner(g,z,jets,slopes,f,i):
    F,_,rays,vel = jets[f,i]
    if (f,i)==(1,1):
        rays = rays[::-1]
    m0 = g.corners[f][i]
    pos = distance_frame()
    origin = pos[i]
    V = base.points()[f]
    a,b = origin.real,origin.imag
    arm = []
    T = []
    L = []
    Y = []
    trace = z['trace']
    radial = dyadic(z['radial'][:6])
    delta = g.nu-R('1.5')
    sigma = R('.23')
    kc = M([[sigma*(2*PI).sqrt()/A*((sigma*delta)**2/2+
                 delta*(R('3.2')+R('.155')*j)).exp() for j in range(119)]])
    chord = g.sub(g.U,g.A)
    e = unit(add(unit(chord),[1,0,0]))
    B = {'12':[[0,0,1]],'24':[unit(cross([1,0,0],g.sub(g.A,g.D)))],
         '48':(eye(3)-2*M([e]).transpose()*M([e])).tolist()[1:]}
    for h in [0,1]:
        j = (i-h)%5
        ray = pos[(i+1-2*h)%5]-origin
        T.append([ray.real,ray.imag])
        name = [['a','b','12','b','a'],['24','2','8','2','24']][f][j]
        key = '48' if name in ['a','b','2'] else name
        side = h^(j>2)^(name=='b')
        P = M(g.frames[name]) if name!='8' else F
        if j>2:
            P = M([[1,0,0],[0,-1,0],[0,0,(-1)**f]])*P
        if key=='8':
            dq = g.sub(V[(i+1-2*h)%5],V[i])
            T0,b1,b2 = [*dq,R(0)],[R(0)]*3,[R(0)]*3
        else:
            T0,b1,b2 = [(P*M([v]).transpose()).entries() for v in homogeneous(g,key,side)]
        speed = norm(T0)
        assert max(abs(x/speed-y) for x,y in zip(T0,g.mv(g.faces[f],rays[h]))) < R('1e-45')
        L.append(T0[:2])
        Y.append([b1[:2],b2[:2]])
        if key!='8':
            n = 13 if key=='12' else 25
            for ids,vec in zip(z['ids_'+key],B[key]):
                fr = (P*M([vec]).transpose()).entries()
                Q = radial*dyadic(trace[ids[n+75*side:n+75*(side+1)]])
                K = (kc*dyadic(trace[ids[n+150+119*side:n+150+119*(side+1)]]))*(1/speed**g.nu)
                arm.append((h,fr,Q,K))
    J = M(L).inv()*M(T)
    projected = M([(F*M([v]).transpose()).entries()[:2] for v in rays])
    affine = projected.inv()*M([(v*slopes).entries() for v in vel])
    angles = list(range(20) if i else range(f,20,2))
    start = [0,750,2250][i]+576-24*f
    Z0 = z[f'field_{f}_2'][start:start+75*len(angles)].reshape(75,len(angles),N)
    for j,angle in enumerate(angles):
        arm.append((2+angle,[0,0,1],radial*dyadic(Z0[:,j,:]),None))
    return dict(g=g,f=f,i=i,J=J,affine=affine,arm=arm,T=M(T),L=M(L),Y=Y,corner=m0)


def combine(mode,p,derivative):
    # Jets in the rotating orthonormal frame. Derivatives of rho
    # account for the log powers without differentiating a fitted array.
    a,b,c,d = mode
    if derivative==0:
        return [a,p*a,b,p*(p-1)*a,(p-1)*b,p*a+c,
                p*(p-1)*(p-2)*a,(p-1)*(p-2)*b,(p-2)*(p*a+c),(3*p-2)*b+d]
    if derivative==1:
        return [a*0,a,b*0,(2*p-1)*a,b,a,(3*p*p-6*p+2)*a,(2*p-3)*b,(2*p-2)*a+c,3*b]
    assert derivative==2
    return [a*0,a*0,b*0,2*a,b*0,a*0,(6*p-6)*a,2*b,2*a,b*0]


def rotation_jet(J,c,s):
    # D_phys -> (D_radial, D_transverse) at reference radius 1
    W = J*M([[c,-s],[s,c]])
    (a,b),(d,e) = W.tolist()
    block = []
    for n in range(4):
        for m in range(n+1):
            row = [R(0)]*10
            for l in range(n-m+1):
                for j in range(m+1):
                    row[n*(n+1)//2+l+j] += (math.comb(n-m,l)*math.comb(m,j)*
                        a**(n-m-l)*b**l*d**(m-j)*e**j)
            block.append(row)
    return M(block)


def homogeneous_jet(Z,U,V,p,imag):
    def term(n,m):
        val = Z**(p-n)*U**(n-m)*V**m*math.prod(p-h for h in range(n))
        return val.imag if imag else val.real
    return [term(n,m) for n in range(4) for m in range(n+1)]


def corner_coeff(t,power):
    """Endpoint trace weights, packets, angular bubbles, chart subtraction."""
    g,f,i = t['g'],t['f'],t['i']
    deg = [1,0,2][power]
    first = [0,2,3][power]
    p = [g.nu,R(2),2*g.nu-1][power]
    C0 = [[[R(0)]*N for _ in range(3)] for j in range(22*(deg+1)+3)]
    # The first two slots are the nodal traces. Use unshifted log(t).
    for j,fr,Q,K in t['arm']:
        vals = Q.tolist()
        for h in range(deg+1):
            b = (M([[2**p*math.comb(l,h)*R(2).log()**(l-h) for l in range(h,deg+1)]])*
                 M(vals[first+h:first+deg+1])).entries()
            for l in range(3):
                idx = h*22+j
                C0[idx][l] = add(C0[idx][l],mul(fr[l],b))
        if K is not None and power==0:
            for l in range(3):
                C0[-1][l] = add(C0[-1][l],mul(fr[l],K.entries()))
    if power<2:
        for h in [0,1]:
            w = t['Y'][h][power]
            if power==1:
                V = base.points()[f]
                chord = g.sub(V[(i+1-2*h)%5],V[i])
                w = add(w,g.sub(t['L'].tolist()[h],chord))
            v = (-M([w])*t['affine']).entries()
            C0[h-3] = [v[l*N:(l+1)*N] for l in range(3)]
    return p,deg,[M([r[l] for r in C0]) for l in range(3)]


def angular_columns(t,theta,p,deg,power):
    g,i,J = t['g'],t['i'],t['J']
    phi = 3*PI/10
    alpha = PI+2*PI*i/5+theta
    s,c = alpha.sin_cos()
    H = rotation_jet(J,c,s)
    a0 = M([[c,s],[-s,c]])*t['T'].inv()
    h0,h1 = a0.tolist()
    m0 = t['corner']
    x,y = (M([[c,s]])*J.inv()).entries()
    U,V = C(m0.xu,m0.yu),C(m0.xv,m0.yv)
    W = U*x+V*y
    assert W.real>0
    # Legendre recurrence with four angular derivatives.
    P = [[R(1),R(0),R(0),R(0)],[theta/phi,1/phi,R(0),R(0)]]
    for j in range(1,21):
        line = [(P[j][r]*theta+r*P[j][r-1])/phi for r in range(4)]
        P.append(mul(1/R(j+1),g.sub(mul(2*j+1,line),mul(j,P[-2]))))
    T = [mul(R('.5'),g.sub(P[0],P[1])),mul(R('.5'),add(P[0],P[1]))]
    T.extend([g.sub(P[j],P[j+2]) for j in range(20)])
    cols = [combine(row,p,j) for j in range(deg+1) for row in T]
    cols.extend([combine([u,v,-u,-v],p,0) for u,v in zip(h0,h1)])
    R0 = H*M(cols).transpose()
    harmonic = homogeneous_jet(W,U,V,g.nu,False)
    rows = M([r+[v] for r,v in zip(R0.tolist(),harmonic)])
    return rows,(x*x+y*y).sqrt(),W,U,V


def frozen_force(t,W,U,V,power):
    m0 = t['corner']
    g = t['g']
    u,v = m0.gu,m0.gv
    p = [u,v]
    w = (1+dot(p,p)).sqrt()
    a = [[(int(i==j)-p[i]*p[j]/w**2)/w for i in range(2)] for j in range(2)]
    R0 = [R(0)]*3
    if power==0:
        c = sum(z for k,z in m0.W.data if k==[0,1,0,0,0,1,1])
        H = mul(c*m0.ic,homogeneous_jet(W,U,V,g.nu,True))
    elif power==1:
        q = sum(z for k,z in m0.W.data if k==[2,0,0,0,0,0,0])
        H = [R(0)]*3+mul(2*q*m0.ic,[abs(U)**2,(U*V.conjugate()).real,abs(V)**2])+[R(0)]*4
    else:
        H = [R(0)]*10
    # Multiply these six coefficients by the flattened affine slope rows.
    h = []
    for n in [3,6,7]:
        B = [[H[n],H[n+1]],[H[n+1],H[n+2]]]
        bp = g.mv(B,p)
        b = add(mul(-1/w**3,add(mul(2,bp),mul(B[0][0]+B[1][1],p))),mul(3*dot(p,bp)/w**5,p))
        l = g.mm(a,B)
        h.append([z for j in range(2) for z in add(mul(b[j],p),mul(2,l[j]))+[-b[j]]])
    return [a[0][0],2*a[0][1],a[1][1]],M(h)


def power_grams(t,power):
    p,deg,r = corner_coeff(t,power)
    a = t['affine'].tolist()
    B = M([row[j*N:(j+1)*N] for row in a for j in range(3)])
    m0 = t['corner']
    s = (r[0]*m0.gu+r[1]*m0.gv-r[2]).tolist()
    W = M(s+B.tolist())
    return p,deg,sum((v*v.transpose() for v in r),M(len(s),len(s))), W*W.transpose()


def shell_moments(t,power,rule):
    p,deg,G,L = power_grams(t,power)
    J = t['J']
    # This full angular interval also handles both parity halves at vertex zero.
    phi = 3*PI/10
    radius = R("3.3")*R(-32).exp()
    h = 2*p-3
    v = radius.log()
    moments = [radius**h*sum(math.comb(j,i)*v**(j-i)*(-1)**i*math.factorial(i)/h**(i+1)
                        for i in range(j+1)) for j in range(2*deg+1)]
    num = G.nrows()
    Zs = Fs = R(0)
    for theta,weight in rule:
        B,d,W,U,V = angular_columns(t,theta,p,deg,power)
        a,M0 = frozen_force(t,W,U,V,power)
        rows = B.tolist()
        force = [(M([a])*M(rows[i:i+3])).entries() for i in [3,6,7]]
        zeta = []
        flux = []
        for j in range(deg+1):
            def extend(row):
                return ([R(0)]*(22*j)+
                    [math.comb(i,j)*v for i in range(j,deg+1) for v in row[22*(i-j):22*(i-j+1)]]+
                    (row[-3:] if not j else [R(0)]*3))
            zeta.extend([extend(r) for r in rows])
            flux.extend([extend(r)+(s if not j else [R(0)]*6) for r,s in zip(force,M0.tolist())])
        q = M(zeta)
        b = M(flux)
        A0,F0 = q*G*q.transpose(),b*L*b.transpose()
        wz = [math.comb(n,i)*d**(2*n-5) for n in range(4) for i in range(n+1)]
        wf = [1/d,d,d]
        for i in range(deg+1):
            for j in range(deg+1):
                wt = moments[i+j]*weight/abs(J.det())
                Zs += wt*sum(w*A0[10*i+k,10*j+k] for k,w in enumerate(wz))
                Fs += wt*sum(w*F0[3*i+k,3*j+k] for k,w in enumerate(wf))
    return Zs,Fs


def smooth_hessian(t,z):
    """Regular quadratic jets after physical affine subtraction."""
    g,f,i = t['g'],t['f'],t['i']
    x = distance_frame()
    D = [x[(j+1)%5]-v for j,v in enumerate(x)]
    u = x[i]
    V = base.points()[f]
    X = dyadic(z['trace'])
    Y = X.tolist()
    null = [R(0)]*N
    a = M([null,Y[0],Y[1]])
    b = M([mul(1/R(3).sqrt(),Y[2])]*3)
    cyc = M([[0,0,1],[1,0,0],[0,1,0]])
    par = M([[1,0,0],[0,-1,0],[0,0,(-1)**f]])
    F = M(g.faces[f])
    v0 = [F*e for e in ([cyc*a,b,a] if not f else [M(3,N),a,b])]
    v0 += [par*v0[2],par*v0[1]]
    chord = g.sub(g.U,g.A)
    e = unit(add(unit(chord),[1,0,0]))
    B = {'12':[[0,0,1]],'24':[unit(cross([1,0,0],g.sub(g.A,g.D)))],
         '48':(eye(3)-2*M([e]).transpose()*M([e])).tolist()[1:]}
    U = []
    for j in range(5):
        name = [['a','b','12','b','a'],['24','2','8','2','24']][f][j]
        key = '48' if name in ['a','b','2'] else name
        if key=='8':
            U.append(([R(0)]*2,[]))
            continue
        if i in [j,(j+1)%5]:
            h = int(i!=j)
            eq = g.sub(t['L'].tolist()[h],g.sub(V[(i+1-2*h)%5],V[i]))
        else:
            r = abs(u-x[j])
            q = r/(r+abs(u-x[(j+1)%5]))
            p = 1-q if (name=='b')^(j>2) else q
            if name=='12':
                p = R((1,-20)) if i==0 else abs(1-2*q)
            models = list(g.candidates(key,p.mid(),R((1,-49)),32))
            assert len(models)==1 and p.rad()<R('1e-54')
            val = [r.eval((p-p.mid())*2**49) for r in models[0][0]]
            pos = list(g.proj(name,val)[:2])
            if name=='12' and i==0:
                pos[0]+=R(0,R((1,-20)))
                pos[1]=R(0)
            if j>2:
                pos[1] = -pos[1]
            eq = [(y-(1-q)*a-q*b)/(q*(1-q)) for y,a,b in zip(pos,V[j],V[(j+1)%5])]
        assert norm(eq)<1
        P = M(g.frames[name])
        if j>2:
            P = par*P
        w = (u-x[j])/D[j]
        sign = 1-2*((name=='b')^(j>2))
        co = C(-w.imag,sign*(w.real-R('.5')))
        trig = []
        for row,vec in zip(z['ids_'+key],B[key]):
            k = (P*M([vec]).transpose())
            stride = 2 if key=='12' else 1
            a = dyadic(z['trace'][row[:24//stride+1]])
            h = [(PI*m*co).exp() for m in range(0,25,stride)]
            def eval_part(l):
                return k*M([[(y.imag if j*stride%2 else y.real) for j,y in enumerate(l)]])*a
            trig.append((eval_part(h),eval_part([PI*(j*stride)*v for j,v in enumerate(h)]),
                         eval_part([C(0,sign)*PI*(j*stride)*v for j,v in enumerate(h)])))
        U.append((eq,trig))
    p = [[[R(1)],[]]]
    prev = [[],[]]
    for j in range(1,47):
        a = []
        for l in (0,1):
            y = p[-1]
            w = mul(u.real,y[l])+mul(u.imag,y[1-l])+y[l]+prev[l]
            a.append((M([w])*dyadic(z[f'poly_{j}_{l}'])).entries())
        prev = p[-1]
        p.append(a)
    pp = []
    for j,l in enumerate([0,1,f]):
        q = [v for e in p[:11 if j!=2 else 47] for v in e[l]]
        pp.append((M([q])*dyadic(z[f'field_{f}_{j}'][:len(q)])).entries())
    C0 = M(pp)
    def jet(x0,y0):
        r,s = (M([[x0,y0]])*t['J']).entries()
        w = C(r,s)
        d = [g.P([((u-x[j])/D[j]).imag/(2*PI/5).sin(),(w/D[j]).imag/(2*PI/5).sin()]) for j in range(5)]
        num = [math.prod(d[(j+k)%5] for k in range(1,4)) for j in range(5)]
        den = sum(num)
        uv = [R(0),R(0)]
        VV = C0*(2*math.prod(d)[2])
        for j in range(5):
            b0 = num[j][0]/den[0]
            b1 = (num[j][1]-den[1]*b0)/den[0]
            b2 = (num[j][2]-den[1]*b1-den[2]*b0)/den[0]
            h = d[j-1]*g.P([b0,b1,b2])
            assert abs(h[0])<R('1e-60')
            eq,trig = U[j]
            uv = add(uv,add(mul(2*b2,V[j]),mul(2*h[2],eq)))
            VV += v0[j]*(2*b2)
            for H,Hx,Hy in trig:
                du = w/D[j]
                VV += H*(2*h[2])+(Hx*(-du.imag)+Hy*du.real)*(2*h[1])
        affine = (M([uv])*t['affine']).entries()
        return VV-M([affine[j*N:(j+1)*N] for j in range(3)])
    xx,yy = jet(1,0),jet(0,1)
    xy = (jet(1,1)-xx-yy)*R('.5')
    v = t['corner']
    p = [v.gu,v.gv]
    w = (1+dot(p,p)).sqrt()
    A0 = (eye(2)-M([p]).transpose()*M([p])*(1/w**2))*(1/w)
    pressure = M([[R(0)]*N] if f else [Y[3]])
    S = M([[*p,-1]])*(xx*A0[0,0]+xy*(2*A0[0,1])+yy*A0[1,1])-pressure
    return norm([v.abs_upper() for v in xx.entries()+yy.entries()+2*xy.entries()]),norm([v.abs_upper() for v in S.entries()])


def angle_terms(t,power):
    """Unprojected outgoing rays with j=0,1,2 in log reference radius."""
    p,deg,R0 = corner_coeff(t,power)
    g,f,i = t['g'],t['f'],t['i']
    nu = g.nu
    m = t['corner']
    P = [m.gu,m.gv]
    n = unit([-m.gu,-m.gv,R(1)])
    gradient = t['affine']
    B = gradient.tolist()
    def at(v,y):
        return (M([[a*b for a in v[:2] for b in y]])*M([r[j*N:(j+1)*N] for r in B for j in range(3)]))
    totals = R(0)
    for j in (0,1):
        if f==1 and i==2 and not j:
            continue
        if i==0 and j:
            continue
        D,d,W,U,V = angular_columns(t,3*PI/10*(2*j-1),p,deg,power)
        y = t['L'].tolist()[j]
        tau = y+[dot(P,y)]
        speed = norm(tau)
        tau = unit(tau)
        sign = (1-2*f)*(1-2*j)
        eta = mul(sign,cross(n,tau))
        Z = sum((r*w for r,w in zip(R0,n)),M(R0[0].nrows(),N))
        C0 = (M([eta[:2]])*M(D.tolist()[1:3])).entries()
        poly = []
        for k in range(deg+1):
            row = ([R(0)]*(22*k)+
                   [math.comb(i,k)*v for i in range(k,deg+1) for v in C0[22*(i-k):22*(i-k+1)]]+
                   (C0[-3:] if not k else [R(0)]*3))
            poly.append(M([row])*Z)
        if power<2:
            if power==0:
                c = sum(z for k,z in m.W.data if k==[0,1,0,0,0,1,1])
                H = mul(c*m.ic,homogeneous_jet(W,U,V,g.nu,True))
            else:
                c = sum(z for k,z in m.W.data if k==[2,0,0,0,0,0,0])
                H = mul(c*m.ic,[abs(W)**2,2*(W*U.conjugate()).real,2*(W*V.conjugate()).real])
            dy = t['Y'][j][power]
            v = mul(p/speed,[*dy,H[0]+dot(P,dy)])
            dt = g.sub(v,mul(dot(tau,v),tau))
            dn = [-H[1],-H[2],R(0)]
            dn = mul(n[2],g.sub(dn,mul(dot(dn,n),n)))
            de = mul(sign,add(cross(dn,tau),cross(n,dt)))
            poly[0] += at(eta,dn)+at(de,n)
        v = (R('3.3')*R(-32).exp()).log()
        lam = p-R('1.5')
        mom = [(2*lam*v).exp()*sum(math.comb(j,i)*v**(j-i)*(-1)**i*math.factorial(i)/(2*lam)**(i+1)
                              for i in range(j+1))/speed for j in range(2*deg+1)]
        for factor in [1,2,1]:
            G = M([q.entries() for q in poly])
            gram = G*G.transpose()
            totals += factor*sum(gram[r,s]*mom[r+s] for r in range(deg+1) for s in range(deg+1))
            poly = [lam*w+((k+1)*poly[k+1] if k<deg else M(1,N)) for k,w in enumerate(poly)]
    return totals


def kernel_guards(t,z):
    """Upper bounds at the center of a scaled reference circle."""
    J = t['J']
    g,i,f = t['g'],t['i'],t['f']
    m = t['corner']
    for P,limit in [(J,'3.2'),(J.inv(),'.60'),(t['T'].inv(),'1.22')]:
        H = eye(2)*(R(limit)**2)-P.transpose()*P
        assert H[0,0]>0 and H.det()>0
    assert 1/abs(J.det())<R('.35')
    T = M([[m.xu,m.yu],[m.xv,m.yv]])
    for P in [T,T.inv()]:
        H = eye(2)*(R('1.02')**2)-P.transpose()*P
        assert H[0,0]>0 and H.det()>0
    assert norm([m.ax,m.ay])<R('.18')
    for w,q in t['Y']:
        assert norm(w)<R('.04') and norm(q)<R('.02')
    assert norm(t['affine'].entries())<R('2.4')
    # Remainder of the locked tangent graph (before solving the implicit jet).
    nu = g.nu
    r = R('4.3e-14')
    C0 = [R(0)]*4
    for (a,b,p,q,c,d,k),v in m.W.data:
        h = a+nu*b
        if (a,b)==(0,1):
            assert [p,q,c,d,k]==[0,0,0,1,1] and abs(v)<R('.131')
            continue
        if (a,b)==(2,0):
            assert [p,q,c,d,k]==[0,0,0,0,0] and abs(v)<R('.042')
            continue
        assert h>R('2.28') and -(h-R('2.28'))*r.log()>p
        for j in range(4):
            if p==q==0 and (a,b)==(c,d):
                val = abs(v)*r**(h-R('2.28'))*max((R(x)**(h-j)).upper() for x in ['.29','.66'])
                C0[j] += val*abs(math.prod(h-l for l in range(j)))
            else:
                # Product in log-radius and argument, with normalized
                # Cartesian derivatives of log z bounded by (j-1)!/.29^j.
                val = abs(v)*r**(h-R('2.28'))*R('.66')**h*33**p*2**q
                C0[j] += val*math.factorial(j)*((h+abs(c+d*nu)+p+q+2)/R('.29'))**j
    assert all(e<R(x) for e,x in zip(C0,['.06','.17','.4','.35'])),C0
    return list(map(base.upper,C0))


def certified_shell_site(t,z):
    f,i = t['f'],t['i']
    H = kernel_guards(t,z)
    cart = smooth_hessian(t,z)
    assert cart[0]<15 and cart[1]<5
    phi = 3*PI/10
    # The angular integral is over a fixed reference disk containing
    # the full curved cap. All radial integrations have closed forms.
    rule = base.gl(-phi,phi,420)
    assert phi*R('.33').sinh()<R('.32')
    assert 100*R('1e90')*(-2*420*R('.33')).exp()<R('1e-27')
    records = []
    for power in [0,1,2]:
        a,b = shell_moments(t,power,rule)
        angle = angle_terms(t,power)
        records.append([base.upper(a+R('1e-27')),base.upper(b+R('1e-27')),base.upper(angle)])
    return dict(f=f,i=i,locked=H,quadratic=list(map(base.upper,cart)),terms=records)


def prepare_shell():
    global shell_input
    exact_setup()
    import c1_curves_and_traces as g
    z = np.load(DESIGN,allow_pickle=False)
    g.init(*base.driver_data())
    _,jets,slopes,_ = tips(z)
    shell_input = (g,z,jets,slopes)


def shell_task(site):
    t = exact_corner(*shell_input,*site)
    q = certified_shell_site(t,shell_input[1])
    base.log('certified moments',site,q['terms'])
    return q


def moments_all(workers):
    from multiprocessing import get_context
    with get_context('spawn').Pool(min(6,workers),initializer=prepare_shell) as pool:
        return list(pool.imap(shell_task,[(f,i) for f in range(2) for i in range(3)]))


def subleading_cost(coef):
    t = R('4.3e-14')
    nu = PI/A
    # All quantities here are in t^(2.28-j) units for derivative j.
    assert max(v[0] for v in coef['packet_shifted'])<3.1e12
    assert max(v[1] for v in coef['packet_shifted'])<2.4e23
    assert abs((R('4.5')*A).sin())>R('.7')
    # Second pole at 2 nu, followed by the line Re z = 4.5.
    sig = R('.23')
    m = [R(1),(2/PI).sqrt()/sig,1/sig**2,2*(2/PI).sqrt()/sig**3]
    m3 = sum(math.comb(3,j)*7**(3-j)*v for j,v in enumerate(m))
    pole = 4*R('3.1e12')*t**(2*nu-R('2.28'))*3**4*12
    line = 4*R('2.4e23')*t**R('2.22')*3**5*8*m3
    assert pole+line<1000,(pole,line)
    # The nu+1 mode is the largest omitted radial power.
    c = coef['radial_by_derivative']
    modes = [[R(row[j])*2**p*t**(p-R('2.28'))*(32 if j==9 else 1)
             for j,p in enumerate([nu+1,3*nu-2,2*nu,2*nu],6)] for row in c]
    assert all(sum(row)<v for row,v in zip(modes,[7,14,35,300]))
    assert all(sum(row[1:])<R('.1') for row in modes)
    # Rotating jets via combine, with binomial multiplicities.
    H = combine([R(7),R(14),R(35),R(300)],R('2.65'),0)
    assert norm([v*R(math.comb(j,l)).sqrt()
                 for j in range(4) for l,v in enumerate(H[j*(j+1)//2:(j+1)*(j+2)//2])])<450
    # Smooth jet remainders (local polynomial quotient and smooth trace).
    assert 2*10**7*t+154*4*(t/R('1e-9'))**2 < R('3e-6')
    assert 10**10*t**R('.72')<3
    # Account for the common rim and the Gaussian rows.
    assert t**R('.36')*10**6<20
    assert 3*10**7*90*75*76*10**15*t**(7-R('2.28'))<R('1e-30')
    assert (-(t/R('.015')).log()-10)/R('.26') > 60
    return dict(second_pole=base.upper(pole),shifted_line=base.upper(line),
                polar=list(map(lambda row:base.upper(sum(row)),modes)))


def tail_32(rows,coef,cone,far):
    """Disk-enlarged estimates. Unprojected ray squares majorize the projected sum."""
    guard = subleading_cost(coef)
    assert len(rows)==6
    def moment(k,l):
        return sum((R(row['terms'][k][l])*
                    ((1+(row['i']!=0)) if l!=2 else (1+(row['f']==0 and row['i']==2))))
                   for row in rows).sqrt()
    exact = [[moment(k,l) for k in range(3)] for l in range(3)]
    z,f,g = map(sum,exact)
    assert z<R('1.221') and f<R('.000633') and g<R('.00276')
    r = R('4.3e-14')
    assert R('3.3')*R(-32).exp()<r
    e = r**R('.64')
    J = R('3.21')
    assert e<R('2.9e-9')
    # Remainder majorants are detailed in the report. Derivative entries
    # are multilinear Frobenius norms, scaled by t^j at radius t.
    chart = [50,200,600,2200]
    direct = [1500,1500,1500,2000]
    rem = [R('2.4')*u+v for u,v in zip(chart,direct)]
    # Inverse composition through three, D^2 and D^3 corrections below 1
    # in scaled jets, absorbed in the spare between 3.2 and 3.21.
    d = [R('.31'),R('.31'),R('.31'),R('.61')]
    J0 = norm([row*J**j*d[j]**(R(j)-R('2.5')) for j,row in enumerate(rem)])
    ring = (20*PI*R('.36')).sqrt()
    norm28 = ring*r**R('.78')/R('1.56').sqrt()
    norm2 = ring*r.sqrt()
    quad = 30*norm2/R('.31').sqrt()
    regular = 5*norm2/R('.31').sqrt()
    # The smooth quadratic and its pressure are computed in physical
    # linearized coordinates. The chart difference acts on all model jets.
    nonlinear = 500*e*(z+quad)
    remZ = J0*norm28
    material = (z+quad+nonlinear+remZ)*R('1.000001')
    # P10-A actual center derivative bounds, smaller than the weight lists.
    c1 = 5*R('.23')
    c1d = 5*R('.11')+22*R('.23')**2*e
    assert c1<R('1.16') and c1d<R('.56')
    strong = R('1.000001')*(f+regular+2*(nonlinear+remZ)+
                        50*e*material+10**5*norm28+R('5.962e-8'))
    # Two logit derivatives. The end partition, if required, must
    # separately pay for derivatives of its cutoff.
    a1 = R(10**6)*r**R('.78')/R('1.56').sqrt()
    a2 = 40*r.sqrt()
    angle = R('1.00001')*g+20*(a1+a2)+R('4.22e-8')
    assert material<R('1.23') and strong<R('.001') and angle<R('.005')
    joint = dyadic_upper_matrix(cone,material+R('1e-40'),5)
    return dict(status='[PROVED] disk and ray estimates',U=32,columns=N,
                joint=joint,volume_upper=far['volume_upper'],strong_upper=base.upper(strong),
                angle_H2_restriction=base.upper(angle),material_global=base.upper(material),
                smooth_material=base.upper(quad),smooth_strong=base.upper(regular),
                chart_distortion=base.upper(nonlinear),remainder_material=base.upper(remZ),
                moments=[list(map(base.upper,row)) for row in exact],sites=rows,remainder=guard,
                transport='charged once over the complete domain using transfer.ctr')


def export_series(path,H,exp=144):
    import marshal
    V = []
    for row in H.tolist():
        assert all(x.rad()<R((1,-exp-1)) for x in row),max(x.rad() for x in row)
        V.append([base.fixed(x,exp) for x in row])
    path.write_bytes(marshal.dumps((exp,V)))


def import_series(path):
    import marshal
    exp,V = marshal.loads(path.read_bytes())
    return base.scale(Z(V),exp)


def angular_bank(folder,workers):
    """Germs in y = x or y = u-log L. Real then imaginary outputs."""
    from multiprocessing import get_context
    data = [base.sample(j) for j in range(base.N)]
    B,_,_ = base.synthesis(data)
    Q = base.scale(B,178)*dyadic(np.load(DESIGN,allow_pickle=False)['frame'])
    T = M([mul(h[4]/PI.sqrt(),r) for h,r in zip(data,Q.tolist())])
    export_series(folder/'spec',T)
    jobs = [(str(folder),n,l) for n in [-1,0,1,2] for l in range(-83,5,4)]
    with get_context('spawn').Pool(workers,initializer=bank_init,initargs=(str(folder),)) as pool:
        list(pool.imap(bank_worker,jobs))


def bank_init(folder):
    global bank_data
    exact_setup()
    data = [base.sample(j) for j in range(base.N)]
    T = import_series(Path(folder)/'spec')
    vals = []
    for r in data:
        z = C(1)
        terms = []
        for j in range(48):
            terms.append(z)
            z *= C(0,r[1]/(4*(j+1)))
        s,c = (A*r[3]).sin_cos()
        vals.append((r[1],terms,[C(1)]+[s/(r[3]*(c-x)) for x in [-1,1,-R(1)/3]]))
    bank_data = T,vals


def bank_worker(arg):
    folder,n,l = arg
    T,vals = bank_data
    for j in range(l,l+4):
        W = []
        for k,terms,a in vals:
            q = a[n+1]*C(0,k*R('.4')*j).exp()
            v = [q*b for b in terms]
            W.append([x.real for x in v]+[x.imag for x in v])
        Q = M(W).transpose()*T
        export_series(Path(folder)/f'spec_{n}_{j}',Q)


def gaussian_bank(folder):
    """Shift-invariant packet side derivatives as Taylor germs of log radius."""
    xs = [R(0),R('.25'),R('.75')]+[R(j)+R('.75') for j in range(1,61)]
    A0 = []
    B0 = []
    for lo,hi in zip(xs,xs[1:]):
        for k,w in base.gl(lo,hi,60):
            z = C(R('1.5'),k)
            sn,cs = (A*z).sin_cos()
            g = w*R('.23')*(2/PI).sqrt()*(-(R('.23')*k)**2/2).exp()
            trig = []
            for j in range(-217,153):
                trig.append(C(0,R('.155')*k*j).exp())
            A0.append([v.real for v in trig]+[-v.imag for v in trig])
            L = []
            for x in [-z*cs/sn,z/sn,z]:
                b = x*g
                for j in range(64):
                    L.append(b)
                    b *= C(0,k/(8*(j+1)))
            B0.append([v.real for v in L]+[v.imag for v in L])
    D = M(A0).transpose()*M(B0)
    rows = D.tolist()
    H = M([add(a[:192],b[192:]) for a,b in zip(rows[:370],rows[370:])])
    export_series(folder/'gauss',H)


def edge_list():
    for k in ('12','24','48'):
        rows = base.P9['tables'][k]
        for n,(l,h) in enumerate(zip(rows,rows[1:])):
            a,b = R(tuple(l[:2])),R(tuple(h[:2]))
            # The rest has r=L*s/(L-s) <= e^-32 by the P9-A table.
            near = R(h[2])+h[3] if k!='12' else R(10**40)
            near = min(near,R(l[4])+l[5])/10**40
            if near*(1+R('1e-9')) < R(-32).exp():
                continue
            assert a >= 0 and b>a
            yield k,n


def prime_edge(args):
    global gg,tmpdir
    exact_setup()
    import c1_curves_and_traces as gg
    gg.init(*base.driver_data())
    tmpdir = Path(args)


def curve_cache(job):
    k,n = job
    g = gg
    l,h = base.P9['tables'][k][n:n+2]
    a,b = R(tuple(l[:2])),R(tuple(h[:2]))
    file = tmpdir/f'curve_{k}_{n}'
    def item(x):
        return x.p.coeffs(),x.e
    out = []
    for q in g.candidates(k,(a+b)/2,b-a,32):
        G,F = q[:2]
        out.append(([item(x) for x in G],{j:list(map(item,row)) for j,row in F.items()}))
    assert len(out)>0
    file.write_bytes(g.compress(out))
    return len(out)


def curve_sweep(folder,workers):
    from multiprocessing import get_context
    jobs = list(edge_list())
    with get_context('spawn').Pool(workers,initializer=prime_edge,initargs=(str(folder),)) as pool:
        for i,r in enumerate(pool.imap(curve_cache,jobs,3)):
            if not i%250:
                base.log('welded',i,len(jobs))


def tangent_polynomials(z,f,i):
    # Restriction of the divided polynomial to an edge. Use the exact
    # degree to recover its Chebyshev series by finite cosine identities.
    pts = distance_frame()
    theta = [PI*(2*j+1)/96 for j in range(48)]
    T = [q.cos() for q in theta]
    X = [pts[i]+(pts[i+1]-pts[i])*(1+t)/2 for t in T]
    C0 = M([[(2 if j else 1)*(q*j).cos()/48 for q in theta] for j in range(47)])
    Q = [[[R(1)] for _ in X],[[] for _ in X]]
    last = [[[] for _ in X],[[] for _ in X]]
    full = [[list(row) for row in v] for v in Q]
    for i0 in range(1,47):
        H = []
        for j in [0,1]:
            V = [mul(x.real,a)+mul(x.imag,b)+a+c for x,a,b,c in zip(X,Q[j],Q[1-j],last[j])]
            B = M(V)*dyadic(z[f'poly_{i0}_{j}'])
            H.append(B.tolist())
            for r,s in zip(full[j],H[-1]):
                r.extend(s)
        last,Q = Q,H
    out = []
    for j,l in enumerate([0,1,f]):
        n = [36,30,576-24*f][j]
        m0 = 11 if j<2 else 47
        V = M([row[:n] for row in full[l]])
        out.append(M(C0.tolist()[:m0])*V*dyadic(z[f'field_{f}_{j}'][:n]))
        assert sym_upper(out[-1])<10**5
    return out


def fixed_blocks(z,t,h):
    f,i = t['f'],t['i']
    trace = z['trace']
    # reference radial traces and first angular derivatives on the ray
    phi = 3*PI/10
    r = [[M(75,N) for _ in range(3)] for _ in range(2)]
    angular = list(range(20) if i else range(f,20,2))
    index = [0,750,2250][i]+576-24*f
    X = z[f'field_{f}_2'][index:index+75*len(angular)].reshape(75,len(angular),N)
    def edge_derivative(j):
        return ((-1)**j if not h else -1)*(2*j+3)/phi
    for l,j in enumerate(angular):
        r[1][2] += dyadic(X[:,l])*edge_derivative(j)
    basis = {}
    speed = []
    for j in range(2):
        e = (i-j)%5
        a = t['L'].tolist()[j]
        u = t['corner']
        speed.append(norm(a+[dot(a,[u.gu,u.gv])]))
        name = [['a','b','12','b','a'],['24','2','8','2','24']][f][e]
        if name=='8':
            continue
        key = name if name in ['12','24'] else '48'
        n = 13 if key=='12' else 25
        side = j^(e>2)^(name=='b')
        vals = [v for k,v,Q,K in t['arm'] if k==j]
        assert len(vals)==len(z['ids_'+key])
        B = [M(119,N) for _ in range(3)]
        for row,v in zip(z['ids_'+key],vals):
            x = dyadic(trace[row[n+75*side:n+75*(side+1)]])
            P0 = dyadic(trace[row[n+150+119*side:n+150+119*(side+1)]])
            for l in range(3):
                if j==h:
                    r[0][l] += x*v[l]
                r[1][l] += x*(v[l]*(2*j-1)/(2*phi))
                B[l] += P0*v[l]
        basis[j] = B
    A0 = dyadic(z['radial'])
    ang = list(range(14) if i else range(f,14,2))
    X = z[f'bubble_{f}_{i}'].reshape(51,len(ang),N)
    bubble = sum((dyadic(X[:,l])*edge_derivative(j) for l,j in enumerate(ang)),M(51,N))
    assert sym_upper(bubble*bubble.transpose())<1
    return [[A0*w for w in v] for v in r],basis,speed,bubble


def arc_init(folder):
    global tile_data,archive,loaded,calib,factors,raw_anchor,indices,par,spatial,edge_geom
    global kernel_lookup,packet_lookup,regular,ray_cache
    prime_edge(folder)
    z = archive = np.load(DESIGN,allow_pickle=False)
    _,jets,slopes,E = tips(z)
    raw_anchor = E*slopes
    d,p = R(2).rsqrt(),R(6).rsqrt()
    par = M([[d,-d,0],[p,p,-2*p]])
    b0,d0,a0 = par.transpose().tolist()
    K = M([[0,0,*b0],[0,0,*d0],[b0[0],d0[0],a0[0]**2,a0[0]*a0[1]],
           [b0[1],d0[1],a0[0]*a0[1],a0[1]**2]])
    U = -(M([b0]).transpose()*M([a0])+M([a0]).transpose()*M([b0]))
    edge_geom = {}
    for key,G in [('A',K),('U',U),('D',M([[-1]]))]:
        Id = eye(G.nrows())
        a = [-R(1),R(1),-R(1)/3]
        proj = []
        for j,q in enumerate(a):
            H = Id
            for l,p in enumerate(a):
                if j!=l:
                    H = H*(G-Id*p)*(1/(q-p))
            proj.append(H.tolist())
        assert max(v.abs_upper() for v in ((G+Id)*(G-Id)*(G+Id*(R(1)/3))).entries())<R('1e-45')
        edge_geom[key] = proj
    tile_data = {k:(R(v['length'][0]).union(R(v['length'][1])),
                   [R(tuple(row[:2])) for row in base.P9['tables'][k]],
                   [R(a).union(R(b)) for a,b in v['knots'].values()])
                for k,v in base.P9['branches'].items() if k in ['12','24','48']}
    factors = {(f,i):exact_corner(gg,z,jets,slopes,f,i) for f in (0,1) for i in range(3)}
    X = dyadic(z['trace']).tolist()
    a = M([[R(0)]*N,X[0],X[1]])
    u = M([mul(R(3).rsqrt(),X[2])]*3)
    rot = M([[0,0,1],[1,0,0],[0,1,0]])
    spatial = {}
    for f in [0,1]:
        F = M(gg.faces[f])
        W = M([[1,0,0],[0,-1,0],[0,0,(-1)**f]])
        T = [F*v for v in ([rot*a,u,a] if not f else [M(3,N),a,u])]
        T.extend([W*T[2],W*T[1]])
        spatial[f] = T
    indices = {name:z['ids_'+name] for name in ['12','24','48']}
    loaded,calib,kernel_lookup,ray_cache = {},{},{},{}
    packet_lookup = import_series(tmpdir/'gauss').tolist()
    regular = dyadic(z['trace'][:617]).tolist()


def restore_panel(k,n):
    if (k,n) not in loaded:
        if len(loaded)>70:
            loaded.clear()
        loaded[k,n] = gg.decompress((tmpdir/f'curve_{k}_{n}').read_bytes())
    def val(row):
        return gg.TM(gg.J(row[0]),row[1])
    return [([val(r) for r in G],{name:list(map(val,rows)) for name,rows in F.items()})
            for G,F in loaded[k,n]]


def eval_tm(p,z):
    v = gg.TM(R(0))
    for a in reversed(p.p.coeffs()):
        v = v*z+a
    assert z.ub()<1
    v.e += p.e
    return v


def other_foot(f,j,q):
    import bisect
    g = gg
    name = [['a','b','12','b','a'],['24','2','8','2','24']][f][j]
    if name=='8':
        return [g.TM(R(0)),g.TM(R(0))]
    v = base.points()[f]
    key = name if name in ['12','24'] else '48'
    x = 1-q if (name=='b')^(j>2) else q
    if key=='12':
        x = (1-2*q)*(1 if q.p[0]<R('.5') else -1)
    t = x.p[0]
    _,grid,knots = tile_data[key]
    k = min(len(grid)-2,max(0,bisect.bisect_right(grid,t)-1))
    c = (grid[k]+grid[k+1])/2
    w = grid[k+1]-grid[k]
    z = (x-c)/w
    if (z.ub()<1 and all(not a.overlaps(c+g.sym(w)) or
                        (c-w/2<=a<=c+w/2) for a in knots) and
                        (tmpdir/f'curve_{key}_{k}').exists()):
        G0 = [row[0] for row in restore_panel(key,k)]
    else:
        c = t.mid()
        w = 2*(g.delta(x.p)+x.e+t.rad()).upper()
        # Stay inside an original asymptotic end and include the full real image.
        w = max(w,(min(1-c,c if key!='12' else R(1))*R('1e-10')).mid())
        z = (x-c)/w
        G0 = [q[0] for q in g.candidates(key,c,w,32)]
    values = []
    for G1 in G0:
        a,b = g.proj(name,[eval_tm(r,z) for r in G1])[:2]
        if key=='12':
            b = g.TM(R(0))
            w0 = a-(1-q)*v[j][0]-q*v[(j+1)%5][0]
            values.append([w0/(q*(1-q)),b])
        else:
            if j>2:
                b = -b
            values.append([(r-(1-q)*u-q*s)/(q*(1-q)) for r,u,s in zip((a,b),v[j],v[(j+1)%5])])
    if len(values)==1:
        return values[0]
    return [g.TM(g.J([reduce(lambda a,b:a.union(b),[r.p[l] for r in row]) for l in range(g.N)]),
                 max(s.e for s in row)) for row in zip(*values)]


def tm_rows(T):
    return M([x.p.coeffs()+[R(0)]*(gg.N-len(x.p.coeffs())) for x in T]).transpose()


class Flux:
    def __init__(self):
        self.Y = M(gg.N,N)
        self.e = R(0)

    def add(self,S,Q,limit):
        self.Y += tm_rows(S)*Q
        self.e += sum(r.e for r in S)*limit


def corner_radials(d):
    g = gg
    v = (2*d).log()
    nu = PI/A
    val,diff = [],[]
    w = (1-2*d)**5
    dw = -10*d*(1-2*d)**4
    for a,j in [(nu,0),(nu,1),(R(2),0),(2*nu-1,0),(2*nu-1,1),(2*nu-1,2),
                (nu+1,0),(3*nu-2,0),(2*nu,0),(2*nu,1),(R(7),0),(R(14),0),(R(25),0),(R(40),0)]:
        b = (a*v).exp()
        val.append(b*w*v**j)
        diff.append(b*((dw+a*w)*v**j+(w*j*v**(j-1) if j else 0)))
    width = R('.164')*R('1.48')
    for j in range(62):
        c = -R('.164')*j
        s = (v-c)/width
        y = (-s*s/2+R('1.5')*c).exp()
        val.append(w*y)
        diff.append((dw-w*s/width)*y)
    return val,diff


def tm_powers(t,n):
    v = [gg.TM(R(1))]
    for j in range(n-1):
        v.append(v[-1]*t)
    return v


def packet_bank(j0,op):
    assert -217<=j0<=34
    return M([row[64*op:64*(op+1)] for row in packet_lookup[217+j0:217+j0+119]]).transpose()


def panel_polar(t,j0,h,d,dr,da,normal,out):
    f,i = t['f'],t['i']
    key = (f,i,h)
    if key not in ray_cache:
        ray_cache[key] = fixed_blocks(archive,t,h)
    r,basis,speeds,bubble = ray_cache[key]
    val,diff = corner_radials(d)
    # The reference gradient in log/angle coordinates, including the exact
    # conormal direction recovered from the welded geometry.
    for j,series in enumerate([diff,val]):
        a = (dr if not j else da)/d
        b = [x*a for x in series]
        for l in range(3):
            q = [x*normal[l] for x in b]
            out.add(q,r[j][l],R('1e13'))
    v = d.log()
    if j0<R('.015'):
        y = v-R('.015').log()
        win = (1-d/R('.015'))**4*da/d*normal[2]
        B = []
        for l in range(51):
            c = -R('.2')-R('.195')*l
            s = (y-c)/R('.26')
            B.append(win*(-s*s/2+R('1.5')*c).exp())
        out.add(B,bubble,1)
    win = gg.TM(R(1))
    dw = gg.TM(R(0))
    if j0>R('.17'):
        w = (d-R('.17'))/R('.33')
        win = 1-w**3*(10-15*w+6*w*w)
        dw = -30*w*w*(1-w)**2/R('.33')
    # Re-express the metric polar derivatives in the two outgoing rays.
    # da points in increasing reference angle. Reverse signs at the other side.
    phi = 3*PI/5
    b = da*(1-2*h)/phi.sin()
    a = dr-b*phi.cos()
    du = a-b*speeds[1-h]/(3*speeds[h])
    dt = b*speeds[1-h]*A.sin()/speeds[h]
    moments = [R(1),(2/PI).sqrt()/R('.23')]
    for j in range(1,64):
        moments.append(j*moments[-2]/R('.23')**2)
    major = [10*(2*moments[j]+moments[j+1])/(math.factorial(j)*8**j)+R('1e-31') for j in range(64)]
    for j,rows in basis.items():
        angle = h!=j
        ratio = speeds[h]/speeds[j]
        u = v+ratio.log()+R('3.2')
        index = round(float(u.p[0]/R('.155')))
        y = (u-R('.155')*index)*8
        assert y.ub()<R('1.25'),y.ub()
        pp = tm_powers(y,64)
        # The last symbol z is the outgoing log derivative.  The rim
        # term uses the closed Gaussian trace instead.
        scale = win*d.sqrt()*ratio**R('1.5')
        Q = packet_bank(index,int(angle))
        A0 = tm_rows([x*scale*dt for x in pp])*Q
        err = sum((x*scale*dt).e*a for x,a in zip(pp,major))*2
        if not angle:
            A0 += tm_rows([x*scale*du for x in pp])*packet_bank(index,2)
            err += sum((x*scale*du).e*a for x,a in zip(pp,major))*2
            if j0>R('.17'):
                S = []
                for z in range(119):
                    v0 = (u+R('.155')*z)/R('.23')
                    S.append(dr*dw*d**1*d.sqrt()*(-v0*v0/2).exp())
                A0 += tm_rows(S)
                err += sum(x.e for x in S)
        # Multiply the Taylor columns by the current moving normal.
        for l in range(3):
            values = [gg.TM(gg.J(row))*normal[l] for row in A0.transpose().tolist()]
            out.add(values,rows[l],1)
            out.e += (err+R('1e-18')*(scale.ub()+R('1e-20'))*(dt.ub()+du.ub()))*4


def exp_affine(a,b):
    """Holomorphic real and imaginary parts of exp(a+bz)."""
    g = gg
    q = a.exp()
    cols = [q]
    for j in range(1,g.N):
        cols.append(cols[-1]*(b/j))
    assert abs(b)<8
    err = abs(q)*abs(b)**g.N/math.factorial(g.N)*2
    return [g.TM(g.J([r.real for r in cols]),err),g.TM(g.J([r.imag for r in cols]),err)]


def branch_flux(name,t0,G,F,k,primary_position):
    g = gg
    f,i = {'12':(0,2),'b':(0,1),'a':(0,0),'24':(1,0),'2':(1,1)}[name]
    r = (1-t0)/2 if name=='12' else (1-t0 if name=='b' else t0)
    drdt = R('-.5') if name=='12' else R(-1) if name=='b' else R(1)
    h = int(r.p[0]>R('.5'))
    d = 1-r if h else r
    tip = i+h
    t = factors[f,tip]
    pts,V = distance_frame(),base.points()[f]
    rays = [pts[(j+1)%5]-v for j,v in enumerate(pts)]
    edge = rays[i]
    x,y,z = g.mv(g.frames[name],G)
    slope = F[name][0]
    if k=='48':
        p,q = (z-slope*y)/x,slope
    else:
        p,q = slope,(z-slope*x)/y
    normal = g.unit([-p,-q,g.TM(R(1))])
    eta = mul(-g.side(name),cross(normal,g.unit([x,y,z])))
    tang = [x/drdt,y/drdt]
    D,Dn = [],[]
    L0,L1 = [],[]
    for j,a in enumerate(rays):
        z0,z1 = (pts[i]-pts[j])/a,edge/a
        u,v = z0.real+r*z1.real,z0.imag+r*z1.imag
        L0.append([u,v])
        L1.append([z1.real,z1.imag])
        D.append(v/(2*PI/5).sin() if i!=j else g.TM(R(0)))
        Dn.append(z1.real/(2*PI/5).sin())
    B = [math.prod(D[(j+l)%5] for l in [1,2,3]) for j in range(5)]
    b = sum(B)
    W = [g.TM(R(0)) for _ in range(5)]
    W[i],W[i+1] = 1-r,r
    dB = [sum(Dn[(j+l)%5]*math.prod(D[(j+a)%5] for a in [1,2,3] if a!=l)
          for l in [1,2,3]) for j in range(5)]
    Nw = [(v-w*sum(dB))/b for v,w in zip(dB,W)]
    Nh = [Nw[j]*D[j-1]+W[j]*Dn[j-1] for j in range(5)]
    Pn = Dn[i]*math.prod(y for j,y in enumerate(D) if j!=i)
    Y = [sum(z*v[l] for z,v in zip(Nw,V)) for l in range(2)]
    for j in range(5):
        if j==i:
            X = g.proj(name,primary_position)[:2]
            eq = [(w-(1-r)*V[j][l]-r*V[j+1][l])/(r*(1-r)) for l,w in enumerate(X)]
        else:
            def dist(p):
                if p%5==i:
                    return r
                if p%5==i+1:
                    return 1-r
                w = (pts[i]-pts[p%5])/edge
                return ((w.real+r)**2+w.imag**2).sqrt()
            a = dist(j)
            eq = other_foot(f,j,a/(a+dist(j+1)))
        Y = add(Y,mul(Nh[j],eq))
    # Tangential and transverse derivatives in the unit pentagon.
    det = g.det(tang,Y)
    a = g.det(eta,Y)/det
    b = g.det(tang,eta)/det
    ds = [w*b for w in Nw]
    ds[i] -= a
    ds[i+1] += a
    Pn *= b
    out = Flux()
    for w,v in zip(ds,spatial[f]):
        out.add([w*q for q in normal],v,1)
    if (f,i) not in calib:
        calib[f,i] = tangent_polynomials(archive,f,i)
    P = [g.TM(R(1)),2*r-1]
    for j in range(2,47):
        P.append(2*(2*r-1)*P[-1]-P[-2])
    for j,C0 in enumerate(calib[f,i]):
        w = normal[j]*Pn
        out.add([w*x for x in P[:C0.nrows()]],C0,10**5)
    for j in range(5):
        face = [['a','b','12','b','a'],['24','2','8','2','24']][f][j]
        if face=='8':
            continue
        key = face if face in ['12','24'] else '48'
        sign = 1-2*((face=='b')^(j>2))
        stride = 2 if key=='12' else 1
        mat = g.direction(key)
        if key=='48':
            w = unit(add(unit(g.sub(g.U,g.A)),[1,0,0]))
            mat = g.tr((eye(3)-2*M([w]).transpose()*M([w])).tolist()[1:])
        Z0 = mul(b,Nh)[j]
        if j==i:
            Z0 += (1-2*r)*a
        z0,z1 = L0[j]
        l0,l1 = C(-z1.p[0],sign*(z0.p[0]-R('.5'))),C(-z1.p[1],sign*z0.p[1])
        block = []
        for m in range(0,25,stride):
            re,im = exp_affine(PI*m*l0,PI*m*l1)
            v = im if m%2 else re
            y = v*Z0
            if j==i:
                y += r*(1-r)*PI*m*(sign*a*(re if m%2 else -im)-b*v)
            block.append(y)
        for row,vec in zip(indices[key],g.tr(mat)):
            d0 = g.mv(g.frames[face],vec)
            if j>2:
                d0 = [d0[0],-d0[1],(-1)**f*d0[2]]
            p0 = dot(normal,d0)
            out.add([v*p0 for v in block],M([regular[l] for l in row[:len(block)]]),3)
    panel_polar(t,d.p[0],h,d,a*(1-2*h),b*(1-2*h),normal,out)
    return out


def restrict_model(y,alpha,beta):
    if alpha.contains(0) and beta.contains(1):
        return y
    g = gg
    assert (abs(alpha)+abs(beta))<R('1.00001')
    # The original analytic error is valid on the larger disk. Recenter
    # only the polynomial. Actual smaller disks must be strictly internal.
    assert abs(alpha)+abs(beta)<1
    return g.TM(g.J(g.P(y.p.coeffs())(g.P([alpha,beta])).coeffs()),y.e)


def arc_model(k,n,index,lo,hi,shape=False):
    g = gg
    g.deg(32)
    a,b = tile_data[k][1][n:n+2]
    c,h = (a+b)/2,b-a
    G,F = restore_panel(k,n)[index]
    alpha,beta = (lo+hi)/2,3*(hi-lo)/4
    def restrict(x):
        return restrict_model(x,alpha,beta)
    V = [restrict(x.shrink(1)/h) for x in G]
    Y = [restrict(x.shrink()) for x in G]
    F0 = {key:[restrict(row[0].shrink())] for key,row in F.items()}
    models = None
    if shape:
        _,S,_,_,_ = g.trace_models(k,G,F)
        models = [[restrict(x) for x in row] for row in S]
    s,w = c+alpha*h*R('.75'),beta*h*R('.75')
    u = g.TM(g.J([s,w]))
    return u,V,F0,Y,models


def physical_job(job):
    import traceback
    g = gg
    k,n = job
    result = []
    path = tmpdir/f'physical_{k}_{n}'
    try:
        g.deg(32)
        a,b = tile_data[k][1][n:n+2]
        mid,h = (a+b)/2,b-a
        cuts = [-R(2)/3,R(2)/3]
        for c in map(R,['.015','.17','.5']):
            for pos in ([1-2*c] if k=='12' else [c,1-c]):
                if a<pos<b:
                    cuts.append((pos-mid)/(h*R('.75')))
        cuts.sort()
        def segment(index,lo,hi,l):
            try:
                t,V,F,Y,_ = arc_model(k,n,index,lo,hi)
                cols = {name:branch_flux(name,t,V,F,k,Y) for name in F}
                vals = []
                for weights in (par.tolist() if k=='48' else [[R(1)]]):
                    rows = [('b',weights[0]),('2',weights[1]),('a',-weights[2])] if k=='48' else [(k,R(1))]
                    W = sum((cols[j].Y*w for j,w in rows),M(g.N,N))
                    err = sum(cols[j].e*abs(w) for j,w in rows)
                    vals.append([W.tolist(),err])
                result.append([index,lo,hi,vals])
            except (g.Split,g.pilot.Split,AssertionError,ValueError,ZeroDivisionError):
                if l>=10:
                    raise
                p = (lo+hi)/2
                segment(index,lo,p,l+1)
                segment(index,p,hi,l+1)
        for index,_ in enumerate(restore_panel(k,n)):
            for lo,hi in zip(cuts,cuts[1:]):
                segment(index,lo,hi,0)
        path.write_bytes(g.compress(result))
        return len(result)
    except Exception:
        return (job,traceback.format_exc())


def physical_sweep(folder,workers,resume=False):
    from multiprocessing import get_context
    jobs = [(k,n) for k,n in edge_list() if not resume or not (folder/f'physical_{k}_{n}').exists()]
    jobs.sort(key=lambda p:p[1]%97)
    failures = []
    with get_context('spawn').Pool(workers,initializer=arc_init,initargs=(str(folder),)) as pool:
        for i,r in enumerate(pool.imap_unordered(physical_job,jobs)):
            if not i%100:
                base.log('physical flux',i,len(jobs),'failures',len(failures))
            if isinstance(r,tuple):
                failures.append(r)
                if len(failures)<5:
                    base.log('failed',r[0],r[1][-750:])
    return failures


def physical_geometry(k,n,index,lo,hi):
    g = gg
    L,grid,_ = tile_data[k]
    a,b = grid[n:n+2]
    t,V,F,Y,S = arc_model(k,n,index,lo,hi,True)
    h = (b-a)*R('.75')
    alpha,beta = (lo+hi)/2,3*(hi-lo)/4
    G0 = restore_panel(k,n)[index][0]
    speed = g.norm([q.shrink(1)*R('.75') for q in G0])
    I = g.P(speed.p.coeffs()).integral()
    P = I(g.P([alpha,beta]))
    e = P.right_shift(32)
    I0 = g.TM(g.J(P.truncate(32).coeffs()),g.l1(e)+2*speed.e)
    left,right = base.P9['tables'][k][n:n+2]
    a = R(left[2]).union(R(left[2]+left[3]))/10**40
    b = R(right[4]).union(R(right[4]+right[5]))/10**40
    p = I0-I(-R(2)/3)+a
    q = b+I(R(2)/3)-I0
    assert (p.p[0]+q.p[0]-L).abs_lower()<R('1e-20')
    x = (p/q).log()
    rho = p*q/L
    rate = rho/(t.p[1]*g.norm(V))
    # S uses inward conormals. Its denominator rho belongs here.
    return [x,rho,rate,p/L,[[v*rho for v in row] for row in S]]


def harmonic_kernel(y,op):
    g = gg
    j = round(float(y.p[0]/R('.4')))
    key = op,j
    if key not in kernel_lookup:
        if len(kernel_lookup)>60:
            kernel_lookup.clear()
        kernel_lookup[key] = import_series(tmpdir/f'spec_{op}_{j}').tolist()
    H = kernel_lookup[key]
    # Output row for the real inputs, then the imaginary inputs.
    V = M([a+b for a,b in zip(H[:48],H[48:])])
    shift = 4*(y-R('.4')*j)
    assert shift.ub()<R('1.3'),(shift.ub(),op,y.p[0])
    P = tm_powers(shift,48)
    # Bounds in input Euclidean norm by the certified Stieltjes Gram
    # and the band Cauchy inequality.
    error = sum(v.e*100*R('3.5')**l/math.factorial(l) for l,v in enumerate(P))+R('1e-21')
    return tm_rows(P)*V,error


def product_series(Y,err,Q):
    """Truncated product and scalar bound for the vector holomorphic remainder."""
    g = gg
    # Remainder from omitted terms using row norms, plus both input errors.
    gram = Y*Y.transpose()
    weights = [gram[i,i].abs_upper().sqrt() for i in range(g.N)]
    B = []
    error = err*Q.ub()+sum(weights)*Q.e
    row = Q.p.coeffs()+[R(0)]*g.N
    for j in range(g.N):
        B.append([R(0)]*j+row[:g.N-j])
        error += weights[j]*sum(map(abs,row[g.N-j:g.N]))
    return M(B).transpose()*Y,error


def edge_bands(k,geometry):
    x,rho,rate,s,S = geometry
    j0 = {'12':0,'24':1,'48':2}[k]
    home = [j0,j0+1] if j0==2 else [j0]
    sign = 1 if x.p[0]>0 else -1
    u = tile_data[k][0].log()-sign*x
    corner = 'A' if j0==0 else ('D' if sign<0 else 'A') if j0==1 else ('A' if sign<0 else 'U')
    order = {'A':[0,1,2,3],'U':[2,3],'D':[1]}[corner]
    # Kernel at the input: Y(x). The exponential sign is undone only
    # on inputs incident to a right end, before taking the real part.
    main = harmonic_kernel(x,-1) if x.p[0]<0 else harmonic_kernel(-x,-1)
    mask = u.p[0]-gg.delta(u.p)-u.e < R('.03').log()
    out = []
    power = (1+(-sign*x).exp())**3 if mask else gg.TM(R(0))
    tables = {}
    for a,i in enumerate(home):
        fibers = []
        uncertainty = R(0)
        for j in range(4):
            Y = M(gg.N,226)
            if j==i:
                Y = main[0]
                uncertainty += main[1]
                if sign>0:
                    Y = M([v[:113]+mul(-1,v[113:]) for v in Y.tolist()])
            corr = M(gg.N,226)
            if mask and j in order:
                key = ['12','24','48','48'][j]
                v = u-tile_data[key][0].log()
                for l,P in enumerate(edge_geom[corner]):
                    B = sum(w*P[order.index(h)][order.index(j)] for w,h in zip(S[a],home))
                    if B.ub()<R('1e-42'):
                        continue
                    if (key,l) not in tables:
                        tables[key,l] = harmonic_kernel(v,l)
                    D,r = product_series(*tables[key,l],B)
                    corr += D
                    uncertainty += r
                if corner=='U' or corner=='A' and j<2:
                    corr = M([v[:113]+mul(-1,v[113:]) for v in corr.tolist()])
            fibers.append((Y.tolist(),corr.tolist()))
        def array(vectors):
            pieces = []
            for i in range(gg.N):
                a = [v[i][:113] for v in vectors]+[v[i][113:] for v in vectors[1:]]
                pieces.append([x for r in a for x in r[:50]]+[R(0)]*6+[x for r in a for x in r[50:]])
            return M(pieces)
        full = array([v for v,_ in fibers])
        if mask:
            Q = array([v for _,v in fibers])
            Q = M([[x*(1 if i<200 or 356<=i<608 else -1) for i,x in enumerate(row)] for row in Q.tolist()])
            full = M([[x*(1 if i<200 or 356<=i<608 else -1) for i,x in enumerate(row)] for row in full.tolist()])
            W,err = product_series(full+Q,uncertainty,power)
            out.append((full,uncertainty,W,err))
        else:
            full = M([[x*(1 if i<200 or 356<=i<608 else -1) for i,x in enumerate(row)] for row in full.tolist()])
            out.append((full,uncertainty,None,None))
    return u,out


def weight_cases(u):
    g = gg
    # A straddling panel can use either analytic arm of a polynomial join.
    cuts = []
    for a,b in [(R(-14),R('-3.6')),(R('.01').log(),R('.03').log())]:
        x = (b-u)/(b-a)
        arm = x**4*(35-84*x+70*x**2-20*x**3)
        r = x.eval(R(0,R(2)/3))
        cuts.append(([g.TM(R(0))] if not r>0 else [])+
                    ([arm] if not (r<0 or r>1) else [])+
                    ([g.TM(R(1))] if not r<1 else []))
    for a in cuts[0]:
        for b in cuts[1]:
            yield a,b


def residual_series(k,raw,geometry):
    x,rho,rate,s,S = geometry
    u,targets = edge_bands(k,geometry)
    result = []
    endpoints = raw_anchor.tolist()
    for j,(T,band) in enumerate(zip(raw,targets)):
        g = gg
        right,left = [0,0] if k=='12' else [2,1] if k=='24' else [5+j,3+j]
        W = M(T[0])-tm_rows([1-s,s])*M([endpoints[left],endpoints[right]])
        G,err = product_series(W,T[1],1/rho.sqrt())
        main,dt,H,dp = band
        E = G-main
        if H is None:
            result.append([(E,err+dt)])
        else:
            rows = []
            V = H.tolist()
            L = M([v[:356] for v in V])
            R0 = M([v[356:] for v in V])
            for a,b in weight_cases(u):
                I0,el = product_series(L,dp,a)
                I1,er = product_series(R0,dp,b)
                rows.append((E+M([x+y for x,y in zip(I0.tolist(),I1.tolist())]),err+dt+el+er))
            result.append(rows)
    return result


def interval_squares(pair,rate):
    Q,err = pair
    # Fixed-point row coefficients. The Gram below is the smaller product
    # used by cyclic invariance of the trace. It carries all 797 columns.
    z = base.fixed_mat(Q.mid(),188)
    D = Q-base.scale(z,188)
    C0 = D*D.transpose()
    err += sum(C0[i,i].abs_upper().sqrt() for i in range(gg.N))
    H = base.scale(z*z.transpose(),376).tolist()
    r = R(2)/3
    moments = [2*r**(j+1)/(j+1) if not j%2 else R(0) for j in range(2*gg.N)]
    terms = []
    for l in range(3):
        val = sum(x*moments[i+j-2*l]*(math.prod(range(i-l+1,i+1))*math.prod(range(j-l+1,j+1)))
                  for i,line in enumerate(H) for j,x in enumerate(line) if min(i,j)>=l and not (i+j)%2)
        terms.append(val.abs_upper().sqrt()+err*(2*r).sqrt()*math.factorial(l)*3**l)
    vel = rate.eval(R(0,r))
    deriv = rate.eval(R(0,r),1)
    # g.TM.eval uses the half-disk derivative error. Correct it here.
    deriv += R(0,rate.e)
    assert vel>0
    v,w = vel.upper(),deriv.abs_upper()
    return [(x*x/vel.lower()).upper() for x in
            (terms[0],v*terms[1],v**2*terms[2]+v*w*terms[1])]


def panel_squares(job):
    import traceback
    k,n = job
    path = tmpdir/f'physical_{k}_{n}'
    try:
        rows = gg.decompress(path.read_bytes())
        nums = [R(0)]*3
        tests = []
        for index,lo,hi,T in rows:
            geo = physical_geometry(k,n,index,lo,hi)
            val = residual_series(k,T,geo)
            total = [R(0)]*3
            for group in val:
                for pair in group:
                    total = add(total,interval_squares(pair,geo[2]))
            nums = add(nums,total)
            tests.append([float(geo[0].p[0]),[len(t) for t in val],list(map(base.upper,total))])
        return k,n,list(map(base.upper,nums)),tests
    except Exception:
        return k,n,None,traceback.format_exc()


def finite_squares(folder,workers,jobs):
    from multiprocessing import get_context
    results = []
    with get_context('spawn').Pool(workers,initializer=arc_init,initargs=(str(folder),)) as pool:
        for i,r in enumerate(pool.imap(panel_squares,jobs)):
            if not i%100:
                base.log('edge integral',i,len(jobs))
            if r[2] is None or sum(r[2])>1.e-6:
                base.log('review',r[:3],str(r[3])[-300:])
            results.append(r)
    return results


def analytic_kernel_errors():
    # Tail of Taylor interpolation on k in [0,14], including three links.
    y = R('1.3')/4*14
    e = y**48/math.factorial(48)*y.exp()*100
    assert e<R('1e-21')
    # Spectral quadrature inherited from the analytic Stieltjes ellipse.
    # The link reciprocal is bounded by the same ellipse check as in P10-C1.
    a = base.TAU
    Q = 490*(197*a).exp()*10**6
    tail = 2*(-2*base.N*a).exp()/(1-(-a).exp())
    band = 28*tail*Q*R('1e12')*(R('36')*R('.88')+5).exp()
    assert band<R('1e-50')
    # Gaussian side derivatives. The short initial complex ellipse
    # does not touch the closest pole on the imaginary axis.
    b = R('.8')
    assert R('.125')*b.sinh()<R('.112') and R('.75')-b.cosh()/2>0
    assert (A*R('1.612')).sin()>R('.06')
    # First omitted Taylor coefficient integrated against the full
    # Gaussian majorant. Higher powers are bounded by the next term ratio.
    sig = R('.23')
    m = [R(1),(2/PI).sqrt()/sig]
    for j in range(1,65):
        m.append(j*m[-2]/sig**2)
    # Conservative GL bound for 64 coefficients on each disk. The
    # Gaussian constant absorbs a complex height of at most .45.
    gl = 4*61*R('1e5')*(36*R('.45')+R('1.25')*61/8-2*60*b).exp()/(1-(-b).exp())
    trunc = 10*(2*m[64]+m[65])*(R('1.25')/8)**64/math.factorial(64)
    far = 10*(-(60*sig)**2/2).exp()/sig**2
    assert (gl+trunc+far)*119<R('1e-18')
    assert 119*R((1,-144))*64*R('1.25')**63<R('1e-27')
    ell = max(map(R,base.G['ell']))
    common = 8*200*16*R('9.614')*ell
    assert common<R('1e-6')
    return dict(link_Gauss=base.upper(band),link_Taylor=base.upper(e),
                packet_Gauss=base.upper(gl),packet_Taylor=base.upper(trunc),
                packet_high=base.upper(far),common=base.upper(common))


def price_edge(results,tip,tail):
    """Bound a continuous Fourier form with the positive low-pass correction.

    Parseval is applied only after joining the entire field, never to a
    discontinuous zero extension in H^2. Kernel domination in the correction
    uses only the L^2 restriction of each end.
    """
    kernel = analytic_kernel_errors()
    assert len(results)==len(list(edge_list()))
    outcomes = {tuple(q[:2]):q for q in results}
    assert set(outcomes)==set(edge_list())
    cards = {}
    sums = [R(0)]*3
    for key in ('12','24','48'):
        tasks = [outcomes[k,n] for k,n in edge_list() if k==key]
        assert len(tasks)>0 and all(row[2] is not None for row in tasks)
        b = min(x[1] for x in tasks)
        c = max(x[1] for x in tasks)
        assert len(tasks)==c-b+1 and (key!='12' or b==0)
        arcs = base.P9['tables'][key]
        L = R(base.P9['branches'][key]['length'][1])
        bounds = []
        for row in [arcs[b],arcs[c+1]]:
            length = [R(row[j]).union(R(row[j]+row[j+1]))/10**40 for j in (2,4)]
            bounds.append((length[0]/length[1]).log())
            assert abs(bounds[-1])<33
        total = [sum(R(row[2][j]) for row in tasks) for j in range(3)]
        sums = add(sums,mul(2 if key=='12' else 1,total))
        cards[key] = dict(panels=len(tasks),slices=sum(len(v[3]) for v in tasks),
                          index=[b,c+1],squares=list(map(base.upper,total)),
                          logit_abs=list(map(lambda v:base.upper(v.abs_upper()),bounds)))
    reserve = R('1e-6')
    L2 = sums[0].sqrt()+reserve
    H2 = (sums[0]+2*sums[1]+sums[2]).sqrt()+reserve
    end = R(tail['angle_H2_restriction'])
    k = R('.5')
    b = (1+k*k).rsqrt()
    # Integral of ((1+k^2)^1.5 - b (1+k^2)^2) / pi on [0,K].
    moment = (k*(1+k*k)**R('1.5')/4+3*(k/b+k.asinh())/8-b*(k+2*k**3/3+k**5/5))/PI
    assert 0<moment<R('.02') and b>R('.75')
    # The correction is decreasing on this interval.
    low = ((66*moment).sqrt()*L2+(1-b).sqrt()*end)**2
    full = b*(H2**2+end**2)+low
    total = (full+R(tip['frobenius_upper'])**2).sqrt()
    total *= R('1.000000000001')
    base.log('whole-edge H2 and final norm',H2,total)
    assert total<R('.05')
    return dict(status='[PROVED]',columns=N,volume=False,intervals=cards,
                finite_L2=base.upper(L2),finite_H2=base.upper(H2),kernels=kernel,
                Fourier=dict(K='.5',moment=base.upper(moment),high_multiplier=base.upper(b),
                             low_correction=base.upper(low)),
                form='edge_identity * I797 + tips.gram + tips.gram_error * I797',
                edge_identity=base.upper(full),norm_upper=base.upper(total),
                finite_jobs=len(results),squares={k:[outcomes[name,n][2] for name,n in edge_list() if k==name]
                                                  for k in cards})


def boundary_certificate(z,workers):
    import c1_curves_and_traces as g
    design = validated_design(z)
    data = inherit()
    assert data['geometry']['boxes']==3961
    assert data['projector']['status'].startswith('[PROVED]')
    # Recovery domains and the q joins are checked independently of any fit.
    assert R('-3.6').exp()<R('.03')
    c = design['schema']['q']
    for j in range(4):
        assert c[j]==0
        assert sum(v*math.prod(i-l for l in range(j)) for i,v in enumerate(c))==int(not j)
    assert all(z[k].shape[1]==N for k in z.files if k.startswith(('field_','bubble_')))
    assert np.array_equal(z['ids_12'][:,13:88],z['ids_12'][:,88:163])
    assert np.array_equal(z['ids_12'][:,163:282],z['ids_12'][:,282:401])
    g.init(*base.driver_data())
    reg = regression(g)
    tip,jets,slopes,E = tips(z)
    scalar = scalar350(z,g,jets,slopes,E)
    coef = coefficient_bounds(z,jets,slopes)
    cone = data['continuous_cone']
    far = far_enclosure(z,coef,cone)
    shell = moments_all(workers)
    tails = tail_32(shell,coef,cone,far)
    return dict(status='[PROVED] boundary and tails, finite interior pending',
                bits=224,gram_signed_bits=192,source_sha256=base.sha(Path(__file__).resolve()),
                pins=PINS,design=design,foundations=data,transfer=transfer(),tips=tip,
                regression=reg,scalar350=scalar,coefficients=coef,far=far,tail=tails)


def assemble_certificate(header,results,verify):
    header['edge'] = price_edge(results,header['tips'],header['tail'])
    obj = (json.dumps(header,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
    if verify:
        assert CERT.read_bytes()==obj,'byte comparison failed'
    else:
        CERT.write_bytes(obj)
    base.log('verified' if verify else 'built',CERT.name,base.sha(CERT))


def run(options):
    exact_setup()
    if options.verify:
        previous = read(CERT)
        assert previous['source_sha256']==base.sha(Path(__file__).resolve())
    with np.load(DESIGN,allow_pickle=False) as z:
        header = boundary_certificate(z,options.workers)
    with tempfile.TemporaryDirectory(prefix='uncut-arc-') as path:
        folder = Path(path)
        gaussian_bank(folder)
        angular_bank(folder,options.workers)
        curve_sweep(folder,options.workers)
        failures = physical_sweep(folder,options.workers)
        assert not failures,failures[:1]
        rows = finite_squares(folder,options.workers,list(edge_list()))
        assemble_certificate(header,rows,options.verify)


if __name__=='__main__':
    run(args)
