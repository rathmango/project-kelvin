"""P4-B. QD/MP sampling diagnostics, whole-line spectral tests and interval comparisons.
Run with /Users/mingyu/project-kelvin/.venv/bin/python -B verify_p4b_guards_and_L.py
"""
import math, json, time
from pathlib import Path
import numpy as np
import mpmath as mp
from scipy.interpolate import CubicSpline, make_interp_spline
from scipy.special import expit
import proto_conforming_center as pc
import verify_p3a_bounds as prev
from verify_p3a_bounds import norm, dot, cross
S=pc.S
HERE=Path(__file__).resolve().parent
R=.14
names=['12','24','1a','1b','48','8']
stamp=time.monotonic()
def log(*args):
    print(round(time.monotonic()-stamp),*args,flush=True)

def samples(c,rate=256):
    # Nonuniform tails, constant logit parameter step in the oscillatory region.
    right=np.r_[np.arange(12*rate+1)/rate,np.arange(12.0625,42.01,.0625)]
    z=np.r_[-right[:0:-1],right]
    t=[1/(1+mp.exp(-float(q))) for q in z]
    log('solving',len(z))
    g=c.eval_skeleton_gamma0_mp(t)
    log('skeleton')
    xy={'12':list(zip(g['u12'],g['v12'])),'24':list(zip(g['u24'],g['v24'])),
        '1a':g['pi1_1a'],'1b':g['pi1_1b'],'48':g['pi2_48'],'8':list(zip(g['u8'],g['v8']))}
    jets={}
    for k in names:
        f=int(k[0]!='1')
        jets[k]=c.eval_base_jet_k3_qd_mp(f,*zip(*xy[k]))
        log('jets',k)
    return z,t,g,xy,jets

def deriv(z,y):
    # differentiate in parameter logit, with MP stencils even when the spacing changes
    y=np.asarray(y,object)
    tab={}
    out=[]
    for i in range(len(z)):
        a=min(max(0,i-4),len(z)-9)
        offsets=tuple(z[a:a+9]-z[i])
        if offsets not in tab:
            W=mp.inverse(mp.matrix([[mp.mpf(float(k))**j for k in offsets] for j in range(9)]))
            tab[offsets]=np.array([[W[l,j]*math.factorial(j) for l in range(9)] for j in (1,2,3)],object)
        out.append(tab[offsets]@(y[a:a+9]-y[i]))
    return np.array(out,object).transpose(1,0,2)

def edge_data(c,data):
    z,t,g,xy,jets=data
    ds={}
    for k in names:
        v,a,j=deriv(z,xy[k])
        ds[k]=(v,a,j)
    # Along Gamma the two F1 normals must annihilate Gamma'. Phi only affects hu.
    # Compute tangent using the ORIGINAL two-surface intersection, then differentiate
    # the height mismatch. This avoids differentiating a numerical angle residual.
    X=np.array(g['Gam48'],object)-np.outer(np.array(g['g48_sigma0'],object)/3,S.N2_0)
    def raw(f,uv):
        h,hu,hv=c.ans.eval_h_vals_mp(c.ans.ctx,f,c.c_packs[f],*zip(*uv),K=1,n_threads=8)
        return normal(f, np.array([hu,hv],object).T)
    def normal(f,p):
        N,U,V=(S.N1_0,S.E1_U,S.E1_V) if not f else (S.N2_0,S.E2_U,S.E2_V)
        return np.array(N,object)-np.outer(p[:,0],U)-np.outer(p[:,1],V)
    def unit(a):
        return a/np.array([mp.sqrt(q) for q in dot(a,a)],object)[:,None]
    Nb=raw(0,[S.proj_F1_mp(x)[:2] for x in X])
    Na=raw(0,[S.proj_F1_mp(S.apply_c3_mp(x))[:2] for x in X])[:,[1,2,0]]
    N2=normal(1,np.array(jets['48'],object)[:,1:3])
    tangent=np.cross(Nb,Na)
    tangent-=np.outer(dot(N2,tangent)/3,S.N2_0)
    if dot(tangent[len(z)//2],np.array([c.si,c.si-c.bk,c.si-c.ak],object))<0:
        tangent=-tangent
    T=unit(tangent)
    A={}
    for k in names:
        f=int(k[0]!='1')
        p=np.array(jets[k],object)[:,1:3].copy()
        if k in ['48','1a','1b']:
            U,V,N=(S.E2_U,S.E2_V,S.N2_0) if f else (S.E1_U,S.E1_V,S.N1_0)
            tloc=T[:,[2,0,1]] if k=='1a' else T
            p[:,0]=(tloc@N-p[:,1]*(tloc@V))/(tloc@U)
        if k=='8':
            p[:,1]=0
        A[k]=unit(normal(f,p))
        jf=np.array(jets[k],float)
        jf[:,1:3]=np.array(p,float)
        if k in ['48','1a','1b']:
            ph=(c.eval_phi2_48_jet if f else c.eval_phi1_jet)(np.array(xy[k],float)[:,0])
            jf[:,[3,6]]+=ph[:,2:]
        if k=='8':
            jf[:,[0,2,5,9]]=0
        jets[k]=jf
    r=A['1b']+A['48']-A['1a'][:,[1,2,0]]
    eta=np.cross(A['1b'],T)
    g12=(A['12'][:,0]-mp.mpf('.5'))*2/mp.sqrt(3)
    g24=(A['24'][:,0]+mp.mpf('.5'))*2/mp.sqrt(3)
    g48=np.column_stack([dot(r,A['1b']),dot(r,eta)])
    # Orthogonal mean-free direction coordinates, using a signed rotation to each
    # signed normal from Nb, then the orthonormal basis (1,-1,0),(1,1,-2).
    Y=[]
    for n in (A['48'],-A['1a'][:,[1,2,0]]):
        theta=np.array([mp.atan2(y,x) for x,y in zip(dot(A['1b'],n),dot(eta,n))],object)
        Y.append(theta-mp.sign(theta[len(z)//2])*2*mp.pi/3)
    ang=np.column_stack([-Y[0]/mp.sqrt(2),(Y[0]-2*Y[1])/mp.sqrt(6)])
    vals={'12':np.array(g12,float)[:,None],'24':np.array(g24,float)[:,None],
          '48':np.array(np.column_stack([g48,ang]),float)}
    for k in names:
        ds[k]=np.array(ds[k],float)
    log('edge derivatives and angles')
    return ds,vals

def geometry(c,data,ds):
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
        points=np.vstack(cappts+[fan.reshape(-1,2)])
        for q in np.array_split(points,6):
            collect(c.eval_conf_jet_k3_f64(f,*q.T),weight(q))
        res['bulk_nodes']=len(points)
        res['bulk']=dict(zip(['p','b0','bs','A1','b1','H36','D336'],np.max(mx,axis=0)))
        report['F'+str(f+1)]=res
        log('geometry',res)
    return report

def spectral(data,ds,vals):
    z,t,g,xy,jets=data
    result={}
    for k,y in vals.items():
        if k in ('12','24'):
            center_cos=mp.mpf('.5')*(1 if k=='12' else -1)
            exact=[float(mp.acos(center_cos)-mp.acos(center_cos+float(x)*mp.sqrt(3)/2)) for x in y[:,0]]
            y=np.column_stack([y,exact])
        v=ds[k][0]
        speed=np.sqrt(dot(v,v)+dot(v,jets[k][:,1:3])**2)
        # On 48 use a spatial tangent directly to bypass any numerical weld interpolation.
        if k=='48':
            speed=norm(np.asarray(deriv(z,g['Gam48'])[0],float))
        F=make_interp_spline(z,speed,k=5).antiderivative()
        B=make_interp_spline(-z[::-1],speed[::-1],k=5).antiderivative()
        s=F(z)-F(z[0])+speed[0]
        b=B(-z)-B(z[0])+speed[-1]
        L=s[-1]+speed[-1]
        if k=='12':
            s+=L
            L*=2
        xx=np.log(s/b)
        if k=='12':
            idx=xx>1e-6
            xx=np.r_[-xx[idx][::-1],xx[idx]]
            y=np.concatenate([y[idx][::-1],y[idx]])
        y=y.T
        y=y/np.sqrt(L*expit(xx)*expit(-xx))
        res=dict(L=L,tail={str(r):np.max(abs(y[:,abs(xx)>r]),axis=1).tolist() for r in [10,15,20,25,30,35,40]})
        for rate in [128,256,512,1024]:
            h=1/rate
            x=np.arange(-48*rate,48*rate)*h
            N=len(x)
            # Downsample near the energetic part for a genuine input-resolution comparison.
            take=np.ones(len(xx),bool)
            if rate==128:
                take[1::2]=False
            w=np.zeros((len(y),N))
            ix=abs(x)<38
            w[:,ix]=make_interp_spline(xx[take],y[:,take].T,k=5)(x[ix]).T
            freq=2*np.pi*np.fft.fftfreq(N,h)
            Y=np.fft.fft(w)
            J2=h/N*(abs(Y)**2@(1+freq**2)**1.5)
            u=expit(x)
            rho=L*u*expit(-x)
            ell=np.minimum(R,L*expit(-abs(x)))
            ell_s=np.where(ell==R,0.,-np.sign(x))
            r=1-2*u
            wx=np.fft.ifft(1j*freq*Y).real
            wxx=np.fft.ifft(-freq**2*Y).real
            # g_s = q/sqrt(rho); a = sqrt(ell) g_s. No ill-conditioned physical differences.
            q=wx+r*w/2
            qx=wxx+r*wx/2-rho*w/L
            a=np.sqrt(ell/rho)*q
            ax=np.sqrt(ell/rho)*(qx+(.5*ell_s*rho/ell-.5*r)*q)
            m01=h*np.sum((rho/ell*w)**2+q*q,axis=1)
            fa=np.fft.fft(a)
            symbol=np.zeros(N)
            symbol[1:]=freq[1:]/np.tanh(np.pi*freq[1:])-1/np.pi
            frac=h/N*(abs(fa)**2@symbol)
            # Linear, zero-padded autocorrelation implements the double integral on the entire grid.
            # Extend by zero on both ends. Summing over lags includes the two exterior cross terms.
            ac=np.fft.ifft(abs(np.fft.fft(a,n=2*N))**2).real[:,:N]
            weights=.25/np.sinh(.5*h*np.arange(1,N))**2
            frac2=h*h/(2*np.pi)*(4*((ac[:,0:1]-ac[:,1:])@weights)+np.sum(ax*ax,axis=1))
            res[str(rate)]=dict(J=np.sqrt(J2).tolist(),ray=np.sqrt(m01+frac2).tolist(),
                ray_symbol=np.sqrt(m01+frac).tolist(),hf_fraction=((abs(Y[:,abs(freq)>300])**2@
                (1+freq[abs(freq)>300]**2)**1.5)*h/N/J2).tolist())
        result[k]=res
        log('spectral',k,res)
    arch=json.loads((HERE/'conforming_center_audit.json').read_text())['sigma_conf_welded']
    interior=arch['interior_totals']['K1_3_2_ell_full_pentagons']
    vol=arch['abs_volume_err']
    for key in ['J','ray','ray_symbol']:
        for r in ['128','256','512','1024']:
            a,b=result['12'][r][key][0],result['24'][r][key][0]
            c,d,e,f=result['48'][r][key]
            for label,ang in [('P1',math.hypot(a/math.sqrt(2),b,c,d)),('full',math.hypot(a,b,c,d)),
                              ('direction',math.hypot(result['12'][r][key][1],result['24'][r][key][1],e,f))]:
                result[key+'_'+r+'_'+label]=dict(angle=ang,combined=math.hypot(ang,interior,vol))
    return result

def weld_splines(c,data):
    # Reconstruct each Phi from ONE interpolant of the value, with high precision
    # subtraction before rounding. Do not interpolate the derivative columns independently.
    z,t,g,xy,jets=data
    source={}
    for k in ['1a','1b','48']:
        P=S.proj_F2_mp if k=='48' else S.proj_F1_mp
        G=g['Gam48']
        val=np.array([float(P(S.apply_c3_mp(y) if k=='1a' else y)[2]-j[0])
                      for y,j in zip(G,jets[k])])
        mask=abs(z)<=15
        x=np.array(xy[k],float)[mask,0]
        ix=np.argsort(x)
        source[k]=make_interp_spline(x[ix],val[mask][ix],k=7)
    def phi(k,q):
        p=source[k]
        valid=(q>=p.t[0])&(q<=p.t[-1])
        a=np.zeros((len(q),4))
        a[valid]=np.column_stack([p(q[valid],nu=i) for i in range(4)])
        return a
    c.eval_phi1_jet=lambda q:phi('1a',q)+phi('1b',q)
    c.eval_phi2_48_jet=lambda q:phi('48',q)

def interior(c,data,n):
    z,t,g,xy,jets=data
    x,w=np.polynomial.legendre.leggauss(n)
    u=(1+x)/2
    w=w/2
    out=[]
    for f,seq in enumerate([['1a','1b','12'],['24','48','8']]):
        cn=np.array([-.04 if not f else .30,0])
        vertices=np.array([[c.u10_f,0],[c.u11_f,c.v11_f],[c.u12_f,c.v12_f]] if not f else
                       [[c.u20_f,0],[c.u21_f,c.v21_f],[0,c.v22_f]])
        Q=[]; wt=[]
        for k in seq:
            xy0=np.array(xy[k],float)[abs(z)<20]
            b=make_interp_spline(np.array(t,float)[abs(z)<20],xy0,k=5)
            V=b(u)-cn
            J=abs(cross(V,b(u,1)))
            v=1-(1-u)**2
            Q.append((cn+V[:,None,:]*v[None,:,None]).reshape(-1,2))
            wt.append(2*np.outer(J*w,2*(1-u)*v*w).ravel())
        Q=np.vstack(Q)
        wt=np.concatenate(wt)
        d=np.minimum(R,norm(Q[:,None,:]-vertices).min(axis=1))
        sq=0
        dp=np.array(S.mp_to_qd4(c.dp),float) if not f else np.zeros(4)
        for ids in np.array_split(np.arange(len(Q)),8):
            pts=Q[ids]
            m=len(pts)
            U,V=[np.column_stack([a,np.zeros((m,3))]) for a in pts.T]
            jet=np.zeros((m,15,4))
            jet[:,:10]=c.ans.eval_h_t2d(c.ans.ctx,f,c.c_packs[f],U,V,K=3,n_threads=8)
            delta=c.eval_delta_jet_t2d4_qd(f,*pts.T)
            h=np.empty_like(jet)
            c.ans.lib.a15_qd_add_arr(15*m,S.dp_ptr(jet),S.dp_ptr(delta),S.dp_ptr(h))
            pde=np.empty((m,6,4))
            c.ans.lib.a15_eval_pde_t2d2_from_h_t2d4(m,S.dp_ptr(h),S.dp_ptr(dp),S.dp_ptr(pde))
            sq+=wt[ids]@(pde[:,0,0]**2/d[ids]+d[ids]*np.sum(pde[:,1:3,0]**2,axis=1))
        out.append(dict(K=math.sqrt(sq),area=wt.sum()))
        log('interior',n,f,out[-1])
    return out

def constants(rad,eta):
    # All scalar upper comparisons use decimal strings and 180-bit mp.iv.
    mp.iv.prec=180
    I,rt,hyp=prev.I,prev.root,prev.hyp
    r,R=I(rad),I(.14)
    q=I(1.00001)
    a=I(.8)
    u=I(2)
    assert 1+R/I(.55)*((1+a)**3/a**2+(1+a)/2+(-a-mp.iv.log(1-a))/2)<u*u
    assert 1/(1-u*r)<q and rt(1+I(.175)**2)+u*r<I(1.02)
    def conv(a,b):
        return [sum(math.comb(k,j)*a[j]*b[k-j] for j in range(k+1)) for k in range(4)]
    P=[q,q**2,6*q**3,34*q**4]
    G=[rt(2)*q**2,2*q**3,6*q**4,32*q**5]
    N=[I(1),q,2*q*q,10*q**3]
    z=I(1.02)
    T=[I(1),z*q,3*z*z*q*q+q,15*(z*q)**3+9*z*q*q]
    _,A,B,C=conv(G,N)
    _,b1,b2,b3=conv(conv(N,N),conv(P,T))
    w=I(.7)
    j=I(.98)
    l=I(1.30)
    ka=I(.028)
    assert j<1-w*ka
    def moment(t):
        return rt(I(.45)*R**(-t)+10*R**(2-t)/(2-t))
    J=moment(I(1.72))
    JJ=moment(I(.44))
    lady=rt(R)*(1+(l/w+1)/j)/(2*rt(2))
    h,g=I(.23),I(.11)
    # X1,X2,XX,XY are weighted norms of first, second, squared first and
    # first times the derivative of a unit direction, respectively.
    def costs(a,b):
        x1=a*J+r
        x2=b*J+r
        xy=a*R**I(.64)+r*lady
        xx=a*a*JJ+2*r*a*R**I(.64)+r*r*lady
        return x1,x2,xx,xy
    H,D,HH,HY=costs(h,g)
    H0=hyp(H,D)
    a1=A+(B*HY*u+A*lady)/u
    a2=B+(C*HH*u*u+2*B*HY*u)/(H0*u*u)
    bulk=a2*H0*u**2+2*a1*u
    h1=I(.13)
    h2=I(.1)
    x1,x2,xx,xy=costs(h+h1*l**I(.36)/j,g+(h2+2*h1**2*R**I(.64))*l**I(1.36)/j**3)
    Hf=b2*x1*u**2+2*b1*u
    Df=(b3*xx+b2*x2)*u**2+4*b2*xy*u+2*b1*(u+lady)
    def trace(H,D):
        j0=I(.98)*j
        Q=rt((l/w*H**2+2*H*D)/j)
        A0=rt(l*I(2.1)/j0)*H
        Ag=I(1.42)*rt(I(1.06)/I(.96)/j0)*D+(I(.53)+ka*I(1.06))*A0
        return rt(Q*rt(4*Q**2+Q**2)*2+Q**2+(Ag+rt(I(.65))*Q/2)**2)
    angle=hyp(trace(Hf,Df),rt(2)*b1)
    we=hyp(trace(I(1),I(1)),rt(2))
    p2=angle/we**2
    v2=12*I(.45)*I(2.8)*rt(2)*z*u
    L=rt(bulk**2+angle**2+v2**2)
    d,c=I(26),I(42.2)
    assert d*L*r<1
    cr=(c+d*L*r)/(1-d*L*r)
    LT=hyp(1,cr)*L/(1-d*L*r)**2
    ceiling=1/rt(2*L*I(eta))
    area=6*I(.77)*(rt(2)*z*u*r+(u*r)**2)+6*I(1.01)*I(2.8)*r*(1+u*r)
    assert L<I(1629) and LT<I(78326 if rad==1e-6 else 69614)
    assert area<I(30.30)*r
    vals=locals()
    keys='u A B C b1 b2 b3 J JJ lady H D HH HY H0 a1 a2 bulk x1 x2 xx xy Hf Df angle we p2 v2 L cr LT ceiling area'
    return {k:float(vals[k].mid) for k in keys.split()}

def chord_proof():
    # Boxes containing the exact dyadic vertex parameters.
    iv=mp.iv
    iv.prec=180
    I,rt=prev.I,prev.root
    a,b,s=[iv.mpf([v,u]) for v,u in [('.63989','.63990'),('.29294','.29295'),('.40804','.40805')]]
    rows=pc.A1G.load_surrogate_qd4()[0]
    for x,y in zip(rows,[a,b,s]):
        assert sum(iv.mpf(float(limb)) for limb in x) in y
    vertices=[[((-2*a+b)/rt(5),I(0)),(-s/rt(5),s),(a/rt(5),b)],
        [(1/rt(2),I(0)),(a/rt(2),(I(1.5)-b-a)/rt(3)),(I(0),rt(3)*(I(.5)-s))]]
    def sub(x,y):return x[0]-y[0],x[1]-y[1]
    def ip(x,y):return x[0]*y[0]+x[1]*y[1]
    def length(x):return rt(ip(x,x))
    for v in vertices:
        v.extend([(x,-y) for x,y in v[:0:-1]])
        for i in range(5):
            U,V=sub(v[i-1],v[i]),sub(v[(i+1)%5],v[i])
            assert length(V)<I(.60) and length(V)>I(.31)
            assert ip(U,V)/(length(U)*length(V))<iv.cos(I(1.80))
            e=(v[i],v[(i+1)%5])
            h=(v[(i+2)%5],v[(i+3)%5])
            def away(e,h):
                x,y=sub(*e)
                return all(abs(ip((-y,x),sub(p,e[0])))/length((x,y))>I(.29) for p in h) and (
                    ip((-y,x),sub(h[0],e[0]))*ip((-y,x),sub(h[1],e[0]))>0)
            assert away(e,h) or away(h,e)
    assert I(.3)*iv.tan(I(.06))<I(.019)
    assert I(1.49)+I(1.4)*iv.sin(I(.12))<I(1.30)**2
    assert iv.cos(I(.12))>I(.96) and I(.98)*iv.cos(I(.12))*I(1.05)>1
    assert I(.45)*iv.sin(I(.55))<I(.24)
    # Spatial endpoint chords give length lower bounds. Chord-direction and
    # graph-slope bounds give upper bounds; e12 uses a direct mirror derivative.
    for L in (2*b,rt((I(.5)-b)**2+(1-a)**2),rt(s*s+(s-b)**2+(s-a)**2)):
        assert L>I(.415)
    assert 2*b*rt(1+I(.131)**2)<I(.592)
    assert I(.5)/I(.98)/iv.cos(I(.06))<I(.592)
    assert I(.592)/4/I(.14)<I(1.06)
    p,k,kp=I(.175),I(.028),I(.016)
    H=I(.23)*I(.14)**I(.64)
    D=I(.11)*I(.14)**I(.64)+k*H
    M=p*(H+p*k)
    B=2*p*H+p*p*k
    assert (H+p*k)**2+4*p*p*H*H<2*H*H
    BB=2*H*H+2*p*D+p*(2*H*k+p*(kp+k*k))+B*B
    assert I(1.06)*M<I(.02) and I(1.06)*B<I(.03)
    assert I(1.06)*B*(1+I(1.06)*M)+I(1.06)**2*BB<I(.06)
    # Alternating-series lower sums for J0(2.4048) and 2 J1(x)/x
    # on 0<x<=2.4048. J0 decreases until at least this point.
    w=I(2.4048)**2/4
    assert 1-w/2>0
    assert sum((-w)**j/math.factorial(j)**2 for j in range(10))>0
    assert iv.pi*I(2.4048)**2>I(.305)*59 and iv.pi*I(2.4048)**2>I(.44)*41

def audit(h):
    for i,seq in enumerate([['12','1a','1b'],['24','48','8']]):
        f=h['F'+str(i+1)]
        p,lam,star,mu,km,b0,bs,A1,b1,kn,ka,kp=prev.ENV[i]
        assert f['area']<(.44,.305)[i] and f['lambda_FK']>lam and f['S']<star
        assert f['support']>.24 and f['radius']<.45 and f['tangent_angle']<.06
        for key,limit in zip(['p','b0','bs','A1','b1','H36','D336'],[p,b0,bs,A1,b1,.23,.11]):
            assert f['bulk'][key]<limit,(key,f['bulk'][key],limit)
        for j in range(3):
            t=f['tip'+str(j)]
            assert t['omega'][0]>5/3 and t['omega'][1]<2 and t['mu']>mu and t['line']>.55 and t['dsdr']<1.05
        for k in seq:
            e=f[k]
            for key,limit in zip(['km','kn','ka','kp','mx','bx','bxx','k36','kp136'],[km,kn,ka,kp,.02,.03,.06,.13,.10]):
                assert e[key]<limit,(k,key,e[key],limit)
            assert e['strip'][0]>.96 and e['strip'][1]<1.30
            assert e['m'][0]>.98 and e['m'][1]<=1
            if k!='8':
                assert .415<e['L']<.6
                for key in ('rho_d','rho_ell'):
                    assert e[key][0]>1/2.1 and e[key][1]<1.06
        prev.bound(i)
    chord_proof()

def assemble(h,r,i):
    audit(h)
    arch=json.loads((HERE/'conforming_center_audit.json').read_text())['sigma_conf_welded']
    moment={}
    for n,rr in i.items():
        integ=math.hypot(*(a['K'] for a in rr))
        moment[str(n)]={'I':integ}
        for key in ['P1','full','direction']:
            moment[str(n)][key]=math.hypot(integ,r['J_1024_'+key]['angle'],arch['abs_volume_err'])
    eta=moment['88']['direction']
    bud={str(rad):constants(rad,eta) for rad in [1e-6,1e-7]}
    # Factored analytic tail implication for a unit C^1 taper on [37,38].
    I=prev.I
    tail=I('1e10')*(mp.iv.exp(-3*I(37))+I('1e-48')*mp.iv.exp(-I(1.4)*37))
    assert tail<I('1e-38')
    sup=json.loads((HERE.parent/'experiments/results/S20v2_gate20a2a_surrogate_certificate.json').read_text())
    caps=sup['corner_cap_proof_mpiv']['ray_enclosure_cert']['rays']
    for row in caps.values():
        C=row['channels']
        assert C['Mh_inc_main_ub']<.023 and C['Mh_ang_main_ub']<.22
        assert C['Mh_inc_sub_ub']<1e-49 and C['Mh_ang_sub_ub']<1e-49
    from fractions import Fraction
    pair=Fraction(-1,3)
    cosine=(pair-pair**2)/(1-pair**2)
    assert cosine==Fraction(-1,2)
    endpoint_error=cosine+Fraction(1,2)
    tip_samples={k:r[k]['tail']['40'] for k in ('12','24','48')}
    assert max(max(y) for y in tip_samples.values())<1e-40
    rep={'angle_tail_conditional_upper':1e-38,
         'locked_model_projected_endpoints':{k:[float(endpoint_error)]*n for k,n in [('16i',1),('24k',3),('6d',1)]},
         'tip_samples_abs_J_input_logit_beyond_40':tip_samples,
         'P3A_conditional_d_clog_cray':[[26,42.2,63.8],[23.4,37.1,56.2]],
         'status':'[CONDITIONAL] measurements, no continuum enclosure. Scalar comparisons at 180 bits.',
         'geometry':h,'spectral_with_archived_bulk':r,'independent_bulk':i,'combined':moment,
         'material_direction_budget':bud}
    (HERE/'p4b_results.json').write_text(json.dumps(rep,indent=2,allow_nan=False)+'\n')
    log('combined',moment)
    log('budgets',bud)

if __name__=='__main__':
    c=prev.center()
    data=samples(c)
    weld_splines(c,data)
    ds,y=edge_data(c,data)
    r=spectral(data,ds,y)
    h=geometry(c,data,ds)
    i={n:interior(c,data,n) for n in [40,64,88]}
    assemble(h,r,i)
