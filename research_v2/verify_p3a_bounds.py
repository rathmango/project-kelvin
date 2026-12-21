#!/usr/bin/env python3
"""P3-A. Run with -B. MP geometry probes are diagnostics, never continuum bounds."""
import argparse
import json
import math
from pathlib import Path
import numpy as np
import mpmath as mp

HERE = Path(__file__).resolve().parent
R0 = .14
T = math.pi / math.acos(-1/3)

def center():
    import proto_conforming_center as p
    a0,j0,f1,f2,_ = p.P.load(40)
    a0.prepare_jet(j0,recompute_mask=7)
    c1,c2 = a0.reconstruct_poly_coeffs(p.S._state_of(a0),f1,f2)
    spec = [p.B3.RectBulkFaceRingSpec(i,3,2e-4,.065,48,[13,14,15],[17,21,25],[11,13,16]) for i in range(2)]
    a = p.R.A15RingQDSurrogate(a0.lib,p.R.load_ring_lib(),a0.hom_bases,*spec,nu_max=7.65,k_herm=7,n_threads=8)
    return p.ConformingCenter(a,a0,c1,c2,j0,*p.A1G.load_surrogate_qd4())

def norm(x):
    return np.linalg.norm(x,axis=-1)

def dot(x,y):
    return (x*y).sum(axis=-1)

def cross(x,y):
    return x[...,0]*y[...,1]-x[...,1]*y[...,0]

def curves(cc,t):
    g = cc.eval_skeleton_gamma0_mp(t)
    return { '12': list(zip(g['u12'],g['v12'])), '1a': g['pi1_1a'], '1b': g['pi1_1b'],
             '24': list(zip(g['u24'],g['v24'])), '48': g['pi2_48'],
             '8': list(zip(g['u8'],g['v8'])) }

def coef(j):
    p = j[:,1:3]
    H = j[:,[3,4,4,5]].reshape(-1,2,2)
    L = j[:,[6,7,7,8,7,8,8,9]].reshape(-1,2,2,2)
    g = 1+dot(p,p)
    w = 1/np.sqrt(g)
    q = (H@p[...,None])[...,0]
    d = H.trace(axis1=1,axis2=2)
    m = dot(p,q)
    b = -w[:,None]**3*(2*q+d[:,None]*p)+3*(m*w**5)[:,None]*p
    Dq = H@H + np.einsum('nijk,nk->nij',L,p)
    Dd = L.trace(axis1=1,axis2=2)
    Dm = (H@q[...,None] + Dq@p[...,None])[...,0]
    outer = lambda x,y: x[:,:,None]*y[:,None,:]
    Db = (-w[:,None,None]**3*(2*Dq+outer(p,Dd)+d[:,None,None]*H)
          +3*w[:,None,None]**5*(outer(2*q+d[:,None]*p,q)+outer(p,Dm)+m[:,None,None]*H)
          -15*(m*w**7)[:,None,None]*outer(p,q))
    DA = (-w[:,None,None,None]**3*(q[:,:,None,None]*np.eye(2)+H[:,:,:,None]*p[:,None,None,:]+H[:,:,None,:]*p[:,None,:,None])
          +3*w[:,None,None,None]**5*q[:,:,None,None]*outer(p,p)[:,None,:,:])
    return np.column_stack([norm(p),norm(b),norm(DA.reshape(-1,8)),norm(Db.reshape(-1,4)),norm(H.reshape(-1,4)),norm(L.reshape(-1,8))])

def geometry(cc,n,step):
    # Symmetric centered nine point differences BEFORE conversion to doubles.
    rr = np.unique(np.r_[np.geomspace(2e-9,.06,n),np.linspace(.06,.5,n),.0002/.483,.0025/.483,.000072/.483,.000075/.483])
    t = np.r_[rr,1-rr[-2::-1]]
    h = [mp.mpf(float(step*min(x,1-x))) for x in t]
    nodes = [mp.mpf(float(x))+k*y for x,y in zip(t,h) for k in range(-4,5)]
    pts = curves(cc,nodes)
    ends = curves(cc,[mp.mpf(0),mp.mpf(1)])
    D = mp.inverse(mp.matrix([[k**a for k in range(-4,5)] for a in range(9)]))
    W = np.array([[D[k,a]*math.factorial(a) for k in range(9)] for a in [1,2,3]],object)
    arcs = {}
    for name,xy in pts.items():
        sign = 1 if name in ('12','1b','24','48') else -1
        f = int(name[0]!='1')
        data = np.array(xy,object).reshape(-1,9,2)
        x = np.array(data[:,4],float)
        v,a,j = [np.array(y,float) for y in (W@data/np.array(h,object)[:,None,None]**np.arange(1,4)[None,:,None]).transpose(1,0,2)]
        speed = norm(v)
        k = sign*cross(v,a)/speed**3
        dk = sign*(cross(v,j)/speed**4-3*cross(v,a)*dot(v,a)/speed**6)
        ep = np.array(ends[name],float)
        r = norm(x-ep[1]) if name in ('12','8') else np.minimum(norm(x-ep[0]),norm(x-ep[1]))
        d = np.minimum(r,R0)
        cn = np.array([-.04 if not f else .30,0])
        out = sign*np.column_stack([v[:,1],-v[:,0]])/speed[:,None]
        jet = cc.eval_conf_jet_k3_f64(f,*x.T)
        A = coef(jet)
        print(name,'support,R',dot(out,x-cn).min(),norm(x-cn).max(),'k endpoints',k[0],k[-1],
              'r^.36 k-, r^1.36 |dk|',np.max(-k*d**.36),np.max(abs(dk)*d**1.36),
              'r k,r² dk',np.max(abs(k)*d),np.max(abs(dk)*d*d))
        print('  r>=.0025 |dk|',abs(dk[r>=.0025]).max(),'at r~.0002 (r,k,dk)',[(r[i],k[i],dk[i]) for i in (np.argmin(abs(r[:n]-.0002)),len(t)-1-np.argmin(abs(r[::-1][:n]-.0002)))])
        print('  P, r^.36 b, r DA, r² Db, r^.36 H, r^1.36 L',np.max(A*d[:,None]**[0,.36,1,2,.36,1.36],axis=0))
        if name=='1a':
            print('  bracket', [(r[i],dk[i]) for i in np.where((r<8e-5)&(r>6e-5)&(t<.1))[0]])
        # arclength and conormal along the welded graph. Expand each curve
        # by its values on the 9-point grid and differentiate there.
        p=jet[:,1:3]
        tau=v/speed[:,None]
        m=1/np.sqrt(1+dot(tau,p)**2)
        sp=speed/m
        edges=np.r_[0,t,1]
        segments=np.diff(edges)*(.5*(np.r_[sp[0],sp]+np.r_[sp,sp[-1]]))
        s=np.cumsum(segments)[:-1]
        le=segments.sum()
        if name in ('12','8'):
            s+=le
            le*=2
        rho=s*(1-s/le)
        print('  L,rho/d min,max',le,min(rho/d),max(rho/d))
        # 9-point differentiation of the unit conormal and its first two
        # derivatives using the physical arclength Taylor chain rule.
        sub=np.where((r>2e-6)&(t>(.04 if name in ('12','8') else .0001))&(t<.9999))[0]
        zz=data[sub]
        hh=np.array(h,object)[sub]
        first=mp.matrix([[0 if i==0 else i*k**(i-1) for i in range(9)] for k in range(-4,5)])*D.T
        deriv=np.array(first.tolist(),object)
        vraw=np.array((deriv@(zz-zz[:,4:5]))/hh[:,None,None],float).reshape(-1,2)
        jet9=cc.eval_conf_jet_k3_f64(f,*np.array(zz,float).reshape(-1,2).T)
        pp=jet9[:,1:3]
        tt=vraw/norm(vraw)[:,None]
        nn=sign*np.column_stack([tt[:,1],-tt[:,0]])
        q=dot(tt,pp)
        ht=dot(nn,pp)
        m9=1/np.sqrt(1+q*q)
        beta9=(1/m9)/(1+dot(pp,pp))
        con=(nn-(ht*q*m9**2)[:,None]*tt)/np.sqrt(1+ht**2*m9**2)[:,None]
        fields=np.column_stack([con,beta9,m9,norm(vraw)/m9]).reshape(-1,9,5)
        a1,a2,a3=(np.array(W,float)@(fields-fields[:,4:5])/np.array(hh,float)[:,None,None]**np.arange(1,4)[None,:,None]).transpose(1,0,2)
        f0=fields[:,4,-1:]
        f1=a1[:,-1:]
        f2=a2[:,-1:]
        b_s=a1/f0
        b_ss=(a2-b_s*f1)/f0**2
        b_sss=(a3-b_s*f2-3*b_ss*f0*f1)/f0**3
        scale=d[sub]
        print('  beta_x, beta_xx, m_x',max(abs(rho[sub]*b_s[:,2])),
              max(abs(rho[sub]**2*b_ss[:,2]+rho[sub]*(1-2*s[sub]/le)*b_s[:,2])),
              max(abs(rho[sub]*b_s[:,3])))
        print('  conormal weighted orders 1-3', [max(norm(der[:,:2])*scale**(ii-.64)) for ii,der in enumerate((b_s,b_ss,b_sss),1)])
        arcs[name]=(x,out,ep)
    for f,seq in enumerate([['1a','1b','12'],['24','48','8']]):
        # CCW positive half in either traversal direction, close by reflection.
        def arc(key):
            x,out,e=arcs[key]
            y=np.vstack((e[0],x,e[1]))
            return y[::-1] if key in ('1b','12','8') else y
        vertices=np.array([arc(key)[0] for key in seq])
        half=np.vstack([arc(key)[:-1] for key in seq]+[arc(seq[-1])[-1:]])
        full=np.vstack([half,half[-2:0:-1]*[1,-1]])
        print('vertices, area',vertices,abs(cross(full,np.roll(full,1,axis=0)).sum())*.5)
        for z in vertices:
            dist=norm(full-z)
            m=(dist<.141)&(dist>1e-10)
            vec=(full[m]-z)/dist[m,None]
            th=np.arctan2(cross(vec.mean(axis=0),vec),vec@vec.mean(axis=0))
            print(' angle enclosure sample',th.max()-th.min(), 'lambda',math.pi/(th.max()-th.min()))
        # Normal collar weight checks. Injectivity is a separate hypothesis.
        allv=np.vstack((vertices,vertices[1:]*[1,-1]))
        for key in seq:
            x,out,ep=arcs[key]
            d=np.minimum(R0,norm(x[:,None,:]-allv).min(axis=1))
            B=x[:,None,:]-.70*out[:,None,:]*d[:,None,None]*np.linspace(0,1,9)[None,:,None]
            ratios=np.minimum(R0,norm(B[:,:,None,:]-allv).min(axis=2))/d[:,None]
            print(key,'collar ell ratios',ratios.min(),ratios.max())
        # Off-edge checks across every ring knot in a fixed interior direction.
        knots=np.array(cc.ans.specs[f].knots_r)
        for eps in [1e-5,1e-7]:
            dif=[]
            for z in vertices:
                ray=vertices.mean(axis=0)-z
                uv=z+(knots[:,None,None]*(1+np.array([-eps,eps])[None,:,None]))*(ray/norm(ray))
                d=cc.eval_base_jet_k3_f64(f,*uv.reshape(-1,2).T).reshape(-1,2,10)[:,:,6:]
                dif.extend(norm(d[:,1]-d[:,0])*knots**1.36)
            print(' knot scaled D3 two-sided diff',eps,max(dif))
        # Fan integration, no Coons determinant.
        cn=np.array([-.04 if not f else .30,0])
        gl,gw=np.polynomial.legendre.leggauss(14)
        u=1-((1+gl)/2)**3
        wt=gw*1.5*((1+gl)/2)**2*u
        L4=0
        mx=[]
        for key in seq:
            y=arc(key)
            z=(y[1:]+y[:-1])/2-cn
            area=np.abs(cross(z,np.diff(y,axis=0)))
            xy=(cn+u[:,None,None]*z[None,:,:]).reshape(-1,2)
            A=coef(cc.eval_conf_jet_k3_f64(f,*xy.T))
            L4+=2*(A[:,1]**4@np.outer(wt,area).ravel())
            d=np.minimum(R0,norm(xy[:,None,:]-vertices).min(axis=1))
            mx.append(np.max(A*d[:,None]**[0,.36,1,2,.36,1.36],axis=0))
        print(' fan L4, scaled maxima',L4**.25,np.max(mx,axis=0))

# Candidate continuum envelopes. None follows from a finite sample.
# slope, lambda_1, star ratio, angle frequency, k-, |d b|, d^.36 b, d DA,
# d^2 Db, d k-, d |k|, d² |k'|. Here d b in the comment means d*|b|.
ENV = [
    (.11,41,1.37,1.595,.11,.011,.024,.010,.006,.025,.028,.016),
    (.175,59,1.66,1.63,.045,.019,.050,.022,.009,.014,.023,.011),
]
mp.iv.prec=180
def I(x):
    return mp.iv.mpf(str(x))

def root(x):
    return mp.iv.sqrt(x)

def hyp(x,y):
    return root(x*x+y*y)

def bound(i):
    p,lam,star,mu,km,b0,bs,A1,b1,kn,ka,kp=map(I,ENV[i])
    R=I(.14)
    a=(1+p*p)**I(-1.5)
    E=hyp(1-a,1-(1+p*p)**I(-.5))
    G=1/(a*root(lam))
    M=bs*(I(.45 if not i else .32)*R**I(-1.44)+10*R**I(.56)/I(.56))**I(.25)
    delta=I(.02)
    D=I(1.05)*km*delta**I(.64)*(I(1.2)/I(.55)**2+2/I(.55))
    B=km*delta**I(-.36)*2*star*G
    H0,Q0,H,V=map(I,[(1.19,1.05,9.37,21.75),(1.166,1.105,7.85,19.97)][i])
    assert Q0>1+E*H0+M*root((2*G*H0+2*star*G*Q0)/(2*root(2)))
    assert (1-D)*H0**2>Q0**2+B*Q0
    gap=a*mu**2-I(2.25)
    assert gap>0
    Ue=G/(root(lam)*R*R)
    Ze=G/R
    Uc=root((1+root(1+4*(gap*Ue)**2))/(2*gap**2))
    U=hyp(Uc,Ue)
    y=I(3.4)
    assert (I(4.5)/a+I(1.5)/y-I(1.5)*y*gap/a)>0
    P=root(Ze**2+(U+I(4.5)*Uc**2)/a+I(1.5)/y*Uc**2+I(1.5)*y*(U-gap*Uc**2)/a)
    w=I(.70)
    j=1-w*ka
    l=I(1.30)
    gg=(l**3/w*P**2+2*l**2*P*H)/j
    Q=1+E*H+b0*P
    assert H**2>Q**2+P*(H/root(2)+Q/2)+kn*gg
    h=root(2)*H
    De=l*hyp(1/w,(1+2*ka)/j)
    Q1=1+E*V+(A1+b0)*H+b1*P
    L=root(2)*V
    hh=(l/w*h**2+2*h*L)/j
    rhs=Q1**2+h*L/2+(Q1+Q/2)*(L+(De+I(.5))*h)+2*kn*hh+2*(kp+ka/2)*root(gg*hh)
    assert V**2>rhs
    d=root(U**2+P**2+H**2+V**2)
    zeta=I(.65)
    stretch=I(1.06)
    hmin=I(.98)
    jmin=hmin*j
    ratio=I(2.1)
    assert stretch*zeta < w
    trace=(1+w*ka)**2+zeta**2+1
    cmat=root((trace+root(trace**2-4*(1+w*ka)**2))/2)
    cut=I(.04)
    Y0=root(I(1.05)*(I(1.2)*P**2+2*P*H)/(1-I(1.05)*cut/I(.415))**2
            +2*star*G*R*Q0/(hmin*(cut*(1-cut/I(.415)))**2))
    Y1=root(hh)/2+Y0/2
    Yhalf=root(Y0*hyp(Y0,Y1))
    A0=root(l*ratio/jmin)*H/root(2)
    Agrad=cmat*root(stretch/I(.96)/jmin)*V/root(3)+(I(.56)+2*ka*stretch)*A0
    Ah=hyp(root(hh)/2,Agrad)
    Z0=root(I(1.03))*Yhalf
    Zd=Ah+root(I(.03)*I(.09))*Yhalf
    vol=12*root(I(.45))*G*root(R/lam) if not i else I(0)
    c=hyp(hyp(Z0,Zd),vol)
    ray=root(stretch**2*Y0**2+(root(hh/hmin)/2+I(.03)*Y0)**2+I(1.5)*ratio*Zd**2+vol**2)
    for label,arr in [('H0 Q0 M',[H0,Q0,M]),('Uc U P H Q g',[Uc,U,P,H,Q,root(gg)]),
                      ('V Q1 hh^.5 d0',[V,Q1,root(hh),d]),('Y0 Yhalf Ah vol clog cray',[Y0,Yhalf,Ah,vol,c,ray])]:
        print(label,*(round(float(v.b),7) for v in arr))
    assert d<I([26,23.4][i]) and c<I([42.2,37.1][i]) and ray<I([63.8,56.2][i])

def collar():
    # Exact rational Bernstein enclosure for (s z/2)(1-z²)^5 b(s), z=2y/s.
    from math import comb
    from fractions import Fraction as F
    def diff(P):
        return [(i+1)*x for i,x in enumerate(P[1:])] + [0]
    def bern(P):
        n=len(P)-1
        def piece(a):
            c=[sum(P[j]*comb(j,i)*F(a,16)**(j-i)/16**i for j in range(i,n+1)) for i in range(n+1)]
            return max(abs(sum(c[j]*F(comb(i,j),comb(n,j)) for j in range(i+1))) for i in range(n+1))
        return max(piece(a) for a in range(16))
    env=[F(v,100) for v in (22,13,8,9)]
    for m in range(4):
        bound2=F(0)
        for j in range(m+1):
            P=[F(0)]*12
            for k in range(6):
                P[1+2*k]=F((-1)**k*comb(5,k),2)
            for _ in range(j):
                P=[2*a for a in diff(P)]
            polys=[P]
            for i in range(m-j):
                nxt=[[F(0)]*12 for _ in range(i+2)]
                for k,Q in enumerate(polys):
                    for n,x in enumerate(Q):
                        nxt[k][n]+=(1-j-i+k-n)*x
                        nxt[k+1][n]+=x
                polys=nxt
            bound2+=comb(m,j)*sum(bern(P)*env[k] for k,P in enumerate(polys))**2
        top=math.ceil(math.sqrt(bound2)*1000)
        assert F(top,1000)**2>=bound2
        print('scaled collar bound D',m,top/1000)

def scenarios():
    from fractions import Fraction
    from verify_p2b_tier2 import rank
    for r in [Fraction(3,200),Fraction(1,500),Fraction(1,1000)]:
        print('sizing if B<=.15',float(r),[rank(r,m,'.15') for m in (1,5,10,20)])
    for b in (0,2,5):
        for q in (.40,.55,.85):
            d,c,mt=26,42.2,20/(1-q)
            ml=d+math.hypot(1,c)*math.hypot(1,b)*mt
            eta=1.06e-11
            eta_t=9.034e-12+c*5.549e-12
            coeff=math.hypot(1,c)*(1+b*b)
            print('trial b q MT ML, tests at L=1000 (coupled,reduced), Lmax coupled',
                  b,q,mt,ml,2*ml**2*1000*eta,2*mt**2*coeff*1000*eta_t,1/(2*ml**2*eta))
    for eta in [1.06e-11,5.16e-13]:
        print('M ceilings for L=100,1000,10000 at eta',eta,[1/math.sqrt(2*eta*L) for L in (100,1000,10000)])

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--geometry',action='store_true')
    parser.add_argument('--n',type=int,default=40)
    parser.add_argument('--step',type=float,default=.004)
    args=parser.parse_args()
    data=json.loads((HERE/'p2a_dirichlet_bounds.json').read_text())
    for i in [0,1]:
        name='F'+str(i+1)
        print(name,'P2A max dkap',max(z['dkap'] for z in data['measured_face_geometry'][name]['ext_by_R2'].values()))
        bound(i)
    collar()
    scenarios()
    if args.geometry:
        geometry(center(),args.n,args.step)
