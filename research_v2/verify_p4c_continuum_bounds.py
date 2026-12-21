"""P4-C. Run with -B. No results file or changes to earlier audits."""
import argparse
import math
import mpmath as mp
import numpy as np
import exact_smooth_center as sc
import verify_p4b_guards_and_L as b


def measurements(rate=48, order=32):
    c = sc.center()
    data = b.samples(c,rate)
    g = data[2]
    assert min(g['u12'])>c.u12 and min(g['u24'])>c.u21
    assert min(v for u,v in g['pi2_48'])>c.v22
    ds,angles = b.edge_data(c,data)
    bulk = b.interior(c,data,order)
    ang = b.spectral(data,ds,angles)['J_1024_direction']['angle']
    eta = math.hypot(ang,*(x['K'] for x in bulk),2.686854e-17)
    b.log('[MEASURED] angle and combined (archived volume proxy)',ang,eta)
    guards = screen(c,data,ds)
    b.audit(guards)
    b.log('[MEASURED] guards passed')


def incidence():
    S = sc.S
    c = sc.center()
    t = [mp.mpf(i)/32 for i in range(1,32)]
    for a in ['1e-15','1e-10','1e-7','.00001','.00004999','.00005','.00005001','.0001','.001']:
        t.extend([mp.mpf(a),1-mp.mpf(a)])
    g = c.eval_skeleton_gamma0_mp(t)
    for name,k,f in [('12','X12',0),('24','X24',1),('8','X8',1),
                     ('1b','Gam48',0),('1a','Gam48',0),('2','Gam48',1)]:
        P = S.proj_F2_mp if f else S.proj_F1_mp
        xyz = g[k]
        pts = [P(S.apply_c3_mp(x) if name=='1a' else x) for x in xyz]
        h = sc.height_mp(c,f,[x[:2] for x in pts])
        err = max(abs(a-z[2]) for a,z in zip(h,pts))
        if k in ['X12','X24']:
            err = max(err,max(abs(x[0]) for x in xyz))
        print('[MEASURED]',name,len(t),mp.nstr(err,7))
        assert err < mp.mpf('1e-30')
    print('[MEASURED] raw e48 discrepancy',[(mp.nstr(x,6),mp.nstr(y,6))
          for x,y in zip(t[31:],g['g48_sigma0'][31:])])


# Adapted from P4-B geometry, thinned bulk fan for the direct QD solve.
def screen(c,data,ds):
    from scipy.interpolate import CubicSpline
    from scipy.spatial.distance import cdist
    from verify_p3a_bounds import dot,norm,cross
    import verify_p4b_guards_and_L as audit
    prev,pc,log,R = audit.prev,sc.pc,audit.log,audit.R
    z,t,g,xy,jets=data
    report={}
    keep=abs(z)<=19
    for f,seq in enumerate([['1a','1b','12'],['24','48','8']]):
        cn=np.array([-.04 if not f else .30,0])
        halfv=np.array([[c.u10_f,0],[c.u11_f,c.v11_f],[c.u12_f,c.v12_f]] if not f else
                       [[c.u20_f,0],[c.u21_f,c.v21_f],[0,c.v22_f]])
        vertices=np.vstack([halfv,halfv[-1:0:-1]*[1,-1]])
        def weight(x):
            return np.minimum(R,norm(x[...,None,:]-vertices).min(axis=-1))
        res={}
        mx=[]
        def collect(J,d):
            A=prev.coef(J)
            assert np.all(np.isfinite(A))
            mx.append(np.max(np.column_stack([A[:,0],A[:,1]*d,A[:,1]*d**.36,
                        A[:,2]*d,A[:,3]*d**2,A[:,4]*d**.36,A[:,5]*d**1.36]),axis=0))
        half=[]
        support,radius=1.,0.
        sides=[]
        for k in seq:
            sign=1 if k in ('12','1b','24','48') else -1
            x=np.array(xy[k],float)[keep]
            v,a,j=ds[k][:,keep]
            speed=norm(v)
            tau=v/speed[:,None]
            out=sign*np.column_stack([tau[:,1],-tau[:,0]])
            support=min(support,dot(x-cn,out).min())
            radius=max(radius,norm(x-cn).max())
            kap=sign*cross(v,a)/speed**3
            dk=sign*(cross(v,j)/speed**4-3*cross(v,a)*dot(v,a)/speed**6)
            d=weight(x)
            jj=jets[k][keep]
            collect(jj,d)
            Hess=jj[:,[3,4,4,5]].reshape(-1,2,2)
            Third=jj[:,[6,7,7,8,7,8,8,9]].reshape(-1,2,2,2)
            apply=lambda a,b:np.einsum('nij,nj->ni',a,b)
            if k in ['12','24','8']:
                # Do not differentiate the regular e12 midpoint with a shrinking step.
                if k=='8':
                    kap=dk=np.zeros_like(d)
                else:
                    U,V,N=(pc.E1_U,pc.E1_V,pc.N1_0) if k=='12' else (pc.E2_U,pc.E2_V,pc.N2_0)
                    g1=jj[:,1:3]+np.array([U[0],V[0]])/N[0]
                    r1=-g1[:,1]/g1[:,0]
                    ray=np.column_stack([r1,np.ones_like(r1)])
                    r2=-dot(ray,apply(Hess,ray))/g1[:,0]
                    r3=-(np.einsum('nijk,ni,nj,nk->n',Third,ray,ray,ray)+
                         3*apply(Hess,ray)[:,0]*r2)/g1[:,0]
                    kap=-r2/norm(ray)**3
                    dk=-r3/norm(ray)**4+3*r1*r2**2/norm(ray)**6
                    tau=ray/norm(ray)[:,None]
                    out=sign*np.column_stack([tau[:,1],-tau[:,0]])
            p=jj[:,1:3]
            m=1/np.sqrt(1+dot(p,tau)**2)
            beta=1/m/(1+dot(p,p))
            sp=speed/m
            # The omitted endpoints have exponentially small parameter length.
            F=CubicSpline(z[keep],sp).antiderivative()
            s=F(z[keep])-F(-19)+sp[0]
            L=s[-1]+sp[-1]
            if k in ('12','8'):
                s+=L
                L*=2
            rho=s*(1-s/L)
            ell=np.minimum(R,np.minimum(s,L-s))
            td=-kap[:,None]*out
            tdd=-dk[:,None]*out-kap[:,None]**2*tau
            pd=apply(Hess,tau)
            pdd=apply(Hess,td)+np.einsum('nijk,nj,nk->ni',Third,tau,tau)
            q=dot(p,tau)
            qd=dot(pd,tau)+dot(p,td)
            qdd=dot(pdd,tau)+2*dot(pd,td)+dot(p,tdd)
            md=-m**3*q*qd
            W2=1+dot(p,p)
            ld=q*qd*m*m-2*dot(p,pd)/W2
            ldd=((qd**2+q*qdd)*m*m+2*q*qd*m*md
                 -2*(dot(pd,pd)+dot(p,pdd))/W2+4*(dot(p,pd)/W2)**2)
            bx=rho*m*beta*ld
            bxx=(1-2*s/L+rho*md)*bx+(rho*m)**2*beta*(ld**2+ldd)
            depths=np.linspace(0,.7,33)
            ratios=weight(x[:,None,:]-out[:,None,:]*d[:,None,None]*depths[None,:,None])/d[:,None]
            res[k]=dict(L=L,km=max(0.,max(-kap*d**.36)),kn=max(0.,max(-kap*d)),
              ka=max(abs(kap)*d),kp=max(abs(d*d*dk)),rho_d=[min(rho/d),max(rho/d)],
              rho_ell=[min(rho/ell),max(rho/ell)],m=[min(m),max(m)],mx=max(abs(rho*m*md)),k36=max(abs(kap)*d**.36),kp136=max(abs(dk)*d**1.36),
              bx=max(abs(bx)),bxx=max(abs(bxx)),strip=[ratios.min(),ratios.max()])
            if k in ['12','1b','8']:
                x,tau,m=x[::-1],-tau[::-1],m[::-1]
            half.append(x)
            sides.append((x,tau,m))
        path=np.vstack(half)
        res['area']=abs(cross(path,np.roll(path,1,axis=0)).sum())
        res['lambda_FK']=np.pi*2.4048**2/res['area']
        res.update(support=support,radius=radius,S=radius/support)
        arcs=sides[:2]+[tuple(np.concatenate([a,a[::-1]*b]) for a,b in zip(sides[2],([1,-1],[-1,1],1)))]+[
            tuple(a[::-1]*b for a,b in zip(side,([1,-1],[-1,1],1))) for side in sides[1::-1]]
        phi=[]; gaps=[]; chordangles=[]
        from scipy.spatial.distance import cdist
        for i,(x,tau,m) in enumerate(arcs):
            chord=vertices[(i+1)%5]-vertices[i]
            direction=chord/norm(chord)
            phi.append(max(abs(np.arcsin(cross(tau,direction)))))
            gaps.append(cdist(x[::12],arcs[(i+2)%5][0][::12]).min())
            a=vertices[i-1]-vertices[i]
            chordangles.append(np.arccos(a@direction/norm(a)))
        res.update(tangent_angle=max(phi),min_chord_angle=min(chordangles),nonadjacent=min(gaps))
        knots=np.array(c.ans.specs[f].knots_r)
        radii=np.unique(np.r_[np.geomspace(1e-8,R,160),np.linspace(.04,R,50),
                              (knots[:,None]*[1-1e-7,1,1+1e-7]).ravel()])
        cappts=[]
        for i,origin in enumerate(halfv):
            arms=[]; maxspeed=0
            for k,rev in [(i-1,True),(i,False)]:
                x,tau,m=arcs[k]
                if rev: x,tau,m=x[::-1],-tau[::-1],m[::-1]
                dist=norm(x-origin)
                h=np.argmax(dist>.141)
                assert h>0 and np.all(np.diff(dist[:h])>0)
                y=(x[:h]-origin)/dist[:h,None]
                maxspeed=max(maxspeed,max(1/(m[:h]*dot(y,tau[:h]))))
                arms.append(CubicSpline(dist[:h],np.column_stack([y,tau[:h]]))(radii))
            a,b=arms
            om=np.arccos(np.clip(dot(a[:,:2],b[:,:2]),-1,1))
            normal=np.arccos(np.clip(abs(dot(a[:,2:],b[:,2:])),0,1))
            res['tip'+str(i)]=dict(omega=[min(om),max(om)],mu=np.pi/max(om),line=min(normal/om),dsdr=maxspeed)
            vv=a[:,None,:2]*(1-np.arange(1,16)[None,:,None]/16)+b[:,None,:2]*(np.arange(1,16)[None,:,None]/16)
            cappts.append((origin+radii[:,None,None]*vv/norm(vv)[:,:,None]).reshape(-1,2))
        # Uniformly spaced boundary feet for the star fan.
        s=np.r_[0,np.cumsum(norm(np.diff(path,axis=0)))]
        u=np.linspace(0,s[-1],361)
        boundary=np.column_stack([np.interp(u,s,a) for a in path.T])
        fan=cn+(boundary-cn)[:,None,:]*np.linspace(0,1,41)[None,:,None]
        points=np.vstack([p[::17] for p in cappts]+[fan.reshape(-1,2)[::23]])
        collect(c.eval_conf_jet_k3_f64(f,*points.T),weight(points))
        res['bulk_nodes']=len(points)
        res['bulk']=dict(zip(['p','b0','bs','A1','b1','H36','D336'],np.max(mx,axis=0)))
        report['F'+str(f+1)]=res
        log('geometry',res)
    return report



I,rt = b.prev.I,b.prev.root
iv = mp.iv
choose = math.comb


def disk():
    import json
    from fractions import Fraction
    caps = json.loads((b.HERE.parent/'experiments/results/S20v2_gate20a2a_surrogate_certificate.json'
                      ).read_text())['corner_cap_proof_mpiv']['ray_enclosure_cert']['rays']
    assert len(caps)==6
    for row in caps.values():
        p = row['premises']
        assert all(t['holds'] for t in p.values())
        assert p['true_curve_in_neighbourhood']['margin_lb']>9e-13
        assert p['gradient_bound_on_neighbourhood']['lhs_ub']<.31
        assert p['hessian_bound_on_neighbourhood']['lhs_ub']<.28
        assert p['arclength_disk_mapping']['lhs_ub']<.721
        C = row['channels']
        assert C['Mh_inc_main_ub']<.023 and C['Mh_ang_main_ub']<.22
        assert C['Mh_inc_sub_ub']<1e-49 and C['Mh_ang_sub_ub']<1e-49
    a,beta = [sum(iv.mpf(float(y)) for y in x) for x in sc.pc.A1G.load_surrogate_qd4()[0][3:5]]
    v = a-iv.atan2(rt(8),I(-1))/2
    r = [rt(I(2)/3),-iv.cos(v)/rt(3),-iv.sin(v)/rt(3)]
    U = [-1/rt(2),I(0),1/rt(2)]
    N = [-1/rt(6),2/rt(6),-1/rt(6)]
    q = [-1/rt(27)+rt(8)/3*(iv.cos(beta)*x+iv.sin(beta)*y) for x,y in zip(U,N)]
    for x in [r,q]:
        assert min(abs((-2*x[0]+x[2])/rt(5)),abs((-2*x[2]+x[1])/rt(5)),
                   abs((x[2]-x[0])/rt(2)))>I(.51)
    def normal_slope(x,y,n):
        cross = [x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]
        c = abs(sum(v*w for v,w in zip(cross,n)))*3/rt(8)
        assert c>I(.98) and c*c*(1+I(.179)**2)>1
    N1 = [1/rt(5),0,2/rt(5)]
    turn = lambda x: [x[2],x[0],x[1]]
    mirror = lambda x: [-x[0],x[1],x[2]]
    alpha = iv.atan2(rt(8),I(-1))
    assert iv.sin(a)/rt(5)>I(.04)
    normal_slope([0,iv.cos(a),iv.sin(a)],r,N1)
    normal_slope(turn(r),turn(mirror(r)),N1)
    normal_slope([0,iv.cos(a-alpha),iv.sin(a-alpha)],r,N)
    normal_slope(q,turn(q),N1)
    normal_slope(q,[1/rt(3)]*3,N)
    assert -sum(q)/rt(3)>I(.33) and -sum(r)/rt(3)<-I(.33)
    pair = Fraction(-1,3)
    assert (pair-pair**2)/(1-pair**2)==Fraction(-1,2)
    # Original arclength disk |w-s| <= .5s, derivative disk .25s.
    assert I(.023)*I(1.5)**I(4.5)<I(.15)
    assert I(.1)*I(1.5)**I(2.9)<I(.4)
    assert I(.22)*I(1.5)**I(3.5)<1
    assert I(.31)*I('2e-15')**I(.64)<I('1e-9')
    assert I(.4)*(I('1e-15')**I(3.5)+I('1e-48')*I('1e-15')**I(1.9))<I('1e-51')
    assert I(.1)+I(1.25)*I('1e-40')<I(.25)
    assert 20*(3+3*I(30))<I(10000)
    print('[PROVED] locked tip scalar comparisons, 180-bit interval arithmetic')


def profiles():
    # Bernstein convex hull in delta = 1/(.8 lambda), on the extended z interval.
    out = []
    for base in [[1,1],[0,1]]:
        rows = []
        for i,p in enumerate([I(1),0,-I(10)/3,0,I(5),-I(8)/3]):
            rows.append([I(0)]*i+[p*x for x in base]+[I(0)]*(5-i))
        mx = [[I(0)]*4 for _ in range(4)]
        for j in range(4):
            # L^2 Gram of monomials, then the norm of each Bernstein control.
            hi = I(5)/4
            for k in range(34):
                lo = hi*I(.875) if k<33 else I(0)
                end = 1/lo if k<33 else None
                decay = iv.exp(-2*end) if k<33 else I(0)
                moments = [(1-decay)/2]
                for n in range(1,19):
                    moments.append((n*moments[-1]-(end**n*decay if k<33 else 0))/2)
                for m in range(6):
                    w = [sum(choose(i,l)*lo**(i-l)*(hi-lo)**l*choose(m,l)/choose(5,l)
                             for l in range(min(m,i)+1)) for i in range(6)]
                    poly = [sum(x*y for x,y in zip(w,col)) for col in zip(*rows)]
                    for power in range(4):
                        sq = sum(x*y*moments[a+b+2*power] for a,x in enumerate(poly) for b,y in enumerate(poly))
                        sq *= (I(.8)*hi)**(2*power)
                        if sq.b>mx[j][power].b:
                            mx[j][power] = sq.b
                hi = lo
            rows = [[(n+1)*y-x for n,(x,y) in enumerate(zip(row,row[1:]+[0]))] for row in rows]
        out.append([[min(rt(x),I(.8)**k*rt(row[0])) for k,x in enumerate(row)] for row in mx])
    return out


def lift():
    R = I(.14)
    H = I(.23)*R**I(.64)
    J = I(.11)*R**I(.64)
    p,k,dk = I(.175),I(.028),I(.016)
    T2 = dk+k*k
    q1 = H+p*k
    q2 = J+3*H*k+p*T2
    m1 = p*q1
    m2 = q1*q1+p*q2
    y2 = I(1.06)*(m1+k)
    y3 = I(1.06)**2*(m1*(m1+k)+m2+2*m1*k+T2)
    assert y2<I(.05) and y3<I(.07)
    h0 = I(.06)+p*p/2
    h1 = k+H*p+p*q1
    h2 = T2+(J+k*H)*p+2*H*q1+p*q2
    assert h0<I(.08) and I(1.06)*(h1+m1*h0)<I(.08)
    assert I(1.06)*(1+I(.02))*(h1+m1*h0)+I(1.06)**2*(h2+2*m1*h1+m2*h0)<I(.18)
    B = rt(I(.16)*I(.42))*(1+I(1.5)*rt(I(1.5)*I(2.5)))
    l = I(.8)
    a = I(.98)*iv.cos(I(.06))
    c = l+I(.06)
    inv = I(1.73)
    # Norm of [[1/a,0],[c/a,1]]
    assert (inv**2-(1+c*c)/a**2)*(inv**2-1)>(c/a)**2
    assert iv.cos(I(.06))/I(1.06)>I(.94)
    assert I(.06)+iv.atan2(l*I(1.06),I(1))<I(.89)
    assert I(.06)+iv.atan2(l*I(1.06),iv.cos(I(.06)))<I(.89)
    assert 2*l*I(.148)<I(.29)-2*I(.019)
    assert 1/(1-I(.14)/I(.31))<I(1.83)
    assert I(1.83)**2+l*l+2*l*I(.06)*I(1.83)<I(2.06)**2
    # Invert in chord coordinates (eta, z) first, using the triangular structure.
    A = 1/a
    s2 = y2*A**3
    s3 = y3*A**4+3*y2*y2*A**5
    slope = iv.tan(I(.06))
    z2 = y2*A**2+I(.06)*s2
    z3 = y3*A**3+3*y2*A*s2+I(.06)*s3
    b2 = 2*A**2+s2
    b3 = 6*A**3+6*A*s2+s3
    from itertools import product
    def invjet(n):
        k = sum(n)
        if len(n)==1:
            return ((0,0),(1,0)) if k else ((A,0),(slope,A))
        if k>=2:
            return ((0,0),(0,0))
        if len(n)==2:
            return ((0,0),(A,0)) if k else ((A*A+s2,0),(z2+2*slope*A,b2))
        return ((0,0),(b2,0)) if k else ((2*A**3+3*A*s2+s3,0),(z3+3*z2*A+3*slope*b2,b3))
    f,g = profiles()
    weight = list(map(I,[1,1.5,3,7.5]))
    def cost(a,j,power):
        return sum(choose(a,k)*weight[k] for k in range(a+1))*(f[j][power]+B*g[j][power])
    def component(indices):
        partitions = [[(i,) for i in indices]]
        if len(indices)>1:
            partitions.append([indices])
        if len(indices)==3:
            partitions += [[(x,),indices[:i]+indices[i+1:]] for i,x in enumerate(indices)]
        total = I(0)
        for part in partitions:
            for factors in product((0,1),repeat=len(part)):
                for powers in product((0,1),repeat=len(part)):
                    total += cost(len(part)-sum(factors),sum(factors),sum(powers))*math.prod(
                        invjet(chunk)[k][power] for chunk,k,power in zip(part,factors,powers))
        return total
    D = [rt(sum(choose(m,j)*component((0,)*(m-j)+(1,)*j)**2 for j in range(m+1)))
         for m in range(4)]
    K = rt(sum(x*x*(I(.94) if i<3 else I(2.06))**(2*i-5) for i,x in enumerate(D)))
    # affine part phi(z)=(1-z)^3(1+3z), z=r/R, differentiated in orthonormal polar frame
    def diff(x):
        return {i-1:i*v for i,v in x.items() if i}
    def shift(x,d):
        return {i+d:v for i,v in x.items()}
    def sq(x,k):
        return sum(I(a)*b/(i+j+2*k-3) for i,a in x.items() if a for j,b in x.items() if b)
    p0 = {2:-6,3:8,4:-3}
    p1,p2,p3 = diff(p0),diff(diff(p0)),diff(diff(diff(p0)))
    aff = [sq(p0,0),sq(p1,1),sq(p2,2)+sq(shift(p1,-1),2),
           sq(p3,3)+3*sq(diff(shift(p1,-1)),3)]
    a2 = [rt(2*z/R**3) for z in aff]
    Ka = rt(1+sum(x*x for x in a2)+1+R**2*sum((a2[i]+(i*a2[i-1] if i else 0))**2 for i in range(4)))
    # product r*phi is used in the slope column. For the extra term i D^(i-1) phi
    # the difference at i=1 is phi-1. All terms gain R since r<=R.
    KE = rt(Ka**2+K**2)
    def moment(t):
        return rt(I(.45)*R**(-t)+10*R**(2-t)/(2-t))
    A1,A2 = I(3.415),I(12.829)
    J0 = I(.23)*moment(I(1.72))
    J1 = I(.11)*moment(I(1.72))
    E = I(.23)**2*moment(I(.44))
    DL = rt(2)+(2*A1*H)+2*(A1*rt(J0**2+J1**2)+A2*E)
    assert K<I(468) and Ka<I(428) and KE<I(634) and DL<I(13.577) and DL*KE<I(8603)
    print('[CONDITIONAL] lift',*[float(x.b) for x in [B,*D,K,Ka,KE,DL,DL*KE]])
    return KE,DL


def budgets():
    K,D = lift()
    d,c = I(26),I(42.2)
    # Unconditional arithmetic on conditional material budgets.
    for a in (20,50,100,105,106):
        t = I(a)/I(.6)
        M = rt((d+c*t)**2+t**2)
        print('[CONDITIONAL]',a,'at q=.40',float(M.b))
        assert (M<7416 if a<=105 else M>7416)
    assert 2*7416**2*1629*I('5.58e-12')<1
    u,v,w = [iv.mpf([x,y]) for x,y in [('.63989','.63990'),('.29294','.29295'),('.40804','.40805')]]
    assert rt((I(.5)-v)**2+(1-u)**2)<I(.49)
    assert rt(w*w+(w-v)**2+(w-u)**2)<I(.49)
    assert I(.49)/I(.98)/iv.cos(I(.06))<I(.511)
    for R in (.015,.001):
        for M in (10,20,30):
            rank = 11
            for L,m in [(.592,1),(.511,2),(.511,4)]:
                n = M*iv.log((I(L)-I(R))/I(R))/(iv.pi*I(.20))
                assert int(n.a)==int(n.b)
                rank += m*(1+int(n.b))
            print('[CONDITIONAL] R, M1, rank',R,M,rank)
    assert rt(I(.20)**2+I(.15)**2)+I(.15)<I(.40001)


def weighted():
    # D in nondivergence form, log W = -sigma sum(log r_i)
    sig = I('.0005')
    j,k,l = 5*sig,5*rt(2)*sig,20*sig
    L0 = 2*j
    L1 = 2*(I(.022)*j+k)
    P0 = rt(2)*(j*j+k)+I(.019)*j
    P1 = I(.022)*(j*j+k)+rt(2)*(2*j*k+l)+I(.009)*j+I(.019)*k
    comm = rt(P0**2+L0**2+P1**2+(P0+L1)**2+L0**2)
    gain = I(42.2)/(1-26*comm)
    l1 = sig+I(1.06)*j
    l2 = I(1.06)**2*k+I(1.06)*I(1.05)*j
    multiplier = 1+2*l1+l2+l1**2
    print('[CONDITIONAL] weighted commutator, flux, multiplier',*[float(x.b) for x in (comm,gain,multiplier)])
    assert comm<I(.020756) and gain<I(91.67) and multiplier<I(1.02)
    for R in (.015,.001):
        X = iv.log((I(.415)-I(R))/I(R))
        print('[PROVED] two-tail factor',R,float((rt(2)*(1+sig**2)**I(.75)*iv.exp(-sig*X)).b))


def mask_tests():
    # Check mixed derivatives inside the taper using scalar differentiation.
    for x,y in [(1.37e-5,7.3e-5),(-1.63e-5,-.00011),(1e-6,5e-6)]:
        test = sc.cone(np.array([x]),np.array([y]),0,0)[:,0]*sc.FAC
        expected = [float(mp.diff(sc.cap_mask,(mp.mpf(x),mp.mpf(y)),o)) for o in sc.ORD]
        np.testing.assert_allclose(test,expected,rtol=1e-10,atol=1e-10)
    assert not sc.cone(np.array([1e-90]),np.array([.2]),0,0).any()
    for t in [.001,.024,.073,-.061]:
        axial = lambda x: (1-(x/mp.mpf('.08'))**4)**6
        np.testing.assert_allclose(sc.axial_jet(t,.08),
                                   [float(mp.diff(axial,t,j)) for j in range(4)],rtol=1e-11)
    print('[MEASURED] mixed cone and axial jet tests passed')


def geometry_only():
    c = sc.center()
    z = np.arange(-20*16,20*16+1)/16
    t = [1/(1+mp.exp(-float(q))) for q in z]
    g = c.eval_skeleton_gamma0_mp(t)
    assert min(g['u12'])>c.u12 and min(g['u24'])>c.u21
    assert min(v for u,v in g['pi2_48'])>c.v22
    xy = {'12':list(zip(g['u12'],g['v12'])),'24':list(zip(g['u24'],g['v24'])),
          '1a':g['pi1_1a'],'1b':g['pi1_1b'],'48':g['pi2_48'],'8':list(zip(g['u8'],g['v8']))}
    jets = {k:c.eval_base_jet_k3_qd_mp(int(k[0]!='1'),*zip(*p)) for k,p in xy.items()}
    data = z,t,g,xy,jets
    ds,_ = b.edge_data(c,data)
    b.audit(screen(c,data,ds))
    b.log('[MEASURED] geometry guards passed')


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--incidence',action='store_true')
    parser.add_argument('--geometry',action='store_true')
    parser.add_argument('--measure',action='store_true')
    parser.add_argument('--rate',type=int,default=48)
    parser.add_argument('--order',type=int,default=32)
    args = parser.parse_args()
    iv.prec = 180
    b.chord_proof()
    for i in range(2):
        b.prev.bound(i)
    disk()
    budgets()
    weighted()
    mask_tests()
    if args.incidence:
        incidence()
    if args.geometry:
        geometry_only()
    if args.measure:
        measurements(args.rate,args.order)
