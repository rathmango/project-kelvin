"""P5-B. 180-bit interval implications. Optional QD/MP diagnostics are separate.
Run with -B. Only p5b_continuum_K_budget.json is written, and only on --write.
"""
import argparse
import json
import math
from pathlib import Path
from mpmath import mp, iv

assert __debug__
iv.prec = mp.prec = 180
I, rt = iv.mpf, iv.sqrt
HERE = Path(__file__).resolve().parent
OUTPUT = HERE / 'p5b_continuum_K_budget.json'


def probe():
    """No samples used by the inequalities. Implicit curves, direct K3, differences."""
    import numpy as np
    import exact_smooth_center as sc
    import verify_p3a_bounds as prev
    mp.dps = 65
    c = sc.center()
    norm, dot, cross = prev.norm, prev.dot, prev.cross
    z = np.unique(np.r_[np.geomspace(2e-8, .06, 31), np.linspace(.06,.5,29)])
    t = np.r_[z,1-z[-2::-1]]
    h = [mp.mpf(float(min(x,1-x)*.003)) for x in t]
    curves = prev.curves(c,[mp.mpf(float(x))+j*b for x,b in zip(t,h) for j in range(-4,5)])
    D = mp.inverse(mp.matrix([[k**j for k in range(-4,5)] for j in range(9)]))
    W = np.array([[D[k,j]*math.factorial(j) for k in range(9)] for j in (1,2,3,4)],object)
    a = np.array([[c.u10_f,0],[c.u11_f,c.v11_f],[c.u12_f,c.v12_f]])
    b = np.array([[c.u20_f,0],[c.u21_f,c.v21_f],[0,c.v22_f]])
    result = dict(status='[MEASURED] MP nine-point parameter, centered K3 differences, no enclosure',
                  curve_parameters=len(t), edge={}, face={})
    for f,vs in enumerate((a,b)):
        vertices = np.vstack((vs,vs[1:]*[1,-1]))
        def dist(x):
            return np.minimum(.14,norm(x[:,None,:]-vertices).min(axis=1))
        fan = []
        for name,xy in curves.items():
            if int(name[0]!='1')!=f:
                continue
            y = np.asarray(xy,object).reshape(-1,9,2)
            v,a2,j,l = np.array((W@(y-y[:,4:5]))/np.array(h,object)[:,None,None]**
                              np.arange(1,5)[None,:,None],float).transpose(1,0,2)
            speed,va=norm(v),dot(v,a2)
            kpp=((cross(v,l)+cross(a2,j))/speed**5 -
                (7*cross(v,j)*va+3*cross(v,a2)*(dot(a2,a2)+dot(v,j)))/speed**7+
                18*cross(v,a2)*va**2/speed**9)
            X = np.array(y[:,4],float)
            d = dist(X)
            result['edge'][name] = float(np.max(d**2.36*abs(kpp)))
            ctr=np.array([.30 if f else -.04,0.])
            fan.extend([X+(ctr-X)*d[:,None]*.012, X[::5]*.8+ctr*.2, X[::8]*.4+ctr*.6])
        if f:
            result['edge']['8']=0.
        X = np.vstack(fan)
        d = dist(X)
        rows = []
        for eps in [.001,.0005]:
            step=eps*d[:,None]
            pts=np.vstack([X+step*e for e in [[1,0],[-1,0],[0,1],[0,-1]]])
            J=c.eval_conf_jet_k3_f64(f,*pts.T)
            # Differentiate A:D2 h. In particular d_u h_vv is h_uvv.
            p=J[:,1:3]
            A=J[:,[3,4,4,5]].reshape(-1,2,2)
            B=J[:,[6,7,7,8,7,8,8,9]].reshape(-1,2,2,2)
            W2=1+dot(p,p)
            Ap=(A@p[...,None])[...,0]
            g=np.eye(2)-p[:,:,None]*p[:,None,:]/W2[:,None,None]
            bA=-(2*Ap+(A.trace(axis1=1,axis2=2)-3*dot(p,Ap)/W2)[:,None]*p)/W2[:,None]**1.5
            G=np.einsum('nij,nijk->nk',g,B)/np.sqrt(W2[:,None])+(A@bA[...,None])[...,0]
            def differentiate(A):
                B=A.reshape(4,len(X),-1)
                return (B[::2]-B[1::2])/(2*step)
            fourth=differentiate(J[:,6:10])
            D4=(fourth**2*[1,3,3,1]).sum(axis=(0,2))**.5
            GG=norm(G.reshape(4,len(X),2)).max(axis=0)
            G2=(differentiate(G)**2).sum(axis=(0,2))**.5
            rows.append(dict(eps=eps,scaled_D4=float(max(D4*d**2.36)),
                             scaled_DH=float(max(GG*d**1.36)),scaled_D2H=float(max(G2*d**2.36))))
        result['face'][str(f+1)]=dict(count=len(d),tests=rows)
        print('[MEASURED]',result,flush=True)
    mp.prec=iv.prec=180
    return result

m=I('1.5')
alpha=iv.atan2(rt(8),-1)
tstar=iv.pi/alpha
delta=I('.64')
def hn(*a):
    return rt(sum(z*z for z in a))
def mult(a,b,c):
    return rt((a+b)*(a+2*b+c))
def conv(a,b,j):
    return sum(math.comb(j,k)*a[k]*b[j-k] for k in range(j+1))
def angle_lift():
    # From one boundary times sqrt(2). Angular integrals of (1-theta/a)^p.
    peak=I(0)
    for i in range(512):
        # j/64 to 8. Bound exponential moments by lower endpoint.
        l=I(i)/64
        k=l+I(1)/64
        e=iv.exp(-2*l*alpha)
        if i:
            y0=(1-e)/(2*l)
            y1=(1-y0/alpha)/(2*l)
            y2=(1-2*y1/alpha)/(2*l)
        else:
            y0,y1,y2=alpha,alpha/2,alpha/3
        U=m*m+k*k
        B=I('.25')+k*k
        c=1/alpha
        def sq(p,q):
            return p*p*y2+2*p*q*y1+q*q*y0
        s=((1+U+U*B*(1+B))*y2+(1+2*B+3*B**2)*sq(k,c)
           +(1+3*B)*(sq(k*k+m,2*k*c)+k*k*y2)
           +sq(k**3+I('2.5')*k,(3*k**2+I('2.5'))*c)+9*k*k*sq(k,c))
        peak=max(peak,rt(2*s/(1+l*l)**I('2.5')))
    # k >= 8, divide the expression by k^6 and integrate exp(-2k theta)
    q=I(1)/8
    U,B=1+(m*q)**2,1+(q/2)**2
    p=1+q/alpha
    tail=rt(q**6+U*q**4+U*B*(q*q+B)+(q**4+2*B*q*q+3*B*B)*p*p+
            (q*q+3*B)*((1+m*q*q+2*q/alpha)**2+q*q)+
            (1+I('2.5')*q*q+(3+I('2.5')*q*q)*q/alpha)**2+9*q*q*p*p)
    return max(peak,tail)

def high(N,depth='.81',width='.28',scale='1',order=3):
    n,w,b=I(N),I(depth),I(width)
    a=w-b
    sec=1/iv.cos(w/2)
    # rho(z)^m / rho(x)^m, h(z) and product majorants
    h=[1,sec**2/2,sec**2/2,sec**2/2+sec**4/4]
    A=[sec**3]
    for j in range(3):
        A.append(m*conv(h,A,j))
    amp=[A[j]+m/n*conv(h,A,j) for j in range(4)]
    # Polynomial derivatives of quintic, integrated against exp(-2nt).
    poly=[1,0,0,-10,15,-6]
    cutoff=[I(1)]
    assert a*n>4
    for j in range(1,4):
        poly=[(i+1)*v for i,v in enumerate(poly[1:])]
        mom=sum(x*y*math.factorial(i+l)/(2*n*b)**(i+l)
                for i,x in enumerate(poly) for l,y in enumerate(poly))
        cutoff.append(iv.exp(-n*a)*rt(mom)/b**j)
    def F(j,p=0,c=0):
        # norm of cutoff^(c) y^p D^j H. For c>0 use y<=w.
        C=rt(2) if j==0 else rt(I(2)**j)
        s=sum(math.comb(j,l)*amp[l]/n**l for l in range(j+1))
        factor=w**p if c else rt(I(math.factorial(2*p)))/(2*n)**p
        return C*s*factor*n**(j-3)*cutoff[c]/rt(2)
    def B(j,p=0):
        return sum(math.comb(j,c)*F(j-c,p,c) for c in range(j+1))
    H=[B(j) for j in range(4)]
    # Defect of omega^2 Delta, and its full Cartesian (x,y) derivative.
    E,DE,dr,Ddr,pot,Dpot=[I(v) for v in ('.06','.20','.12','.50','.01','.1')]
    E,DE,dr,Ddr=[I(scale)*v for v in (E,DE,dr,Ddr)]
    flat=2*F(1,0,1)+F(0,0,2)
    dflat=2*F(2,0,1)+3*F(1,0,2)+F(0,0,3)
    r=E*B(2,order)+dr*B(1,order-1)+pot*H[0]
    dr1=E*B(3,order)+(DE+dr)*B(2,order-1)+Ddr*B(1,order-2)+pot*H[1]+Dpot*H[0]
    def frc(f,g):
        return rt(2)*I('1.65')*(g+3*f)
    fcut,fcurv=frc(flat,dflat),frc(r,dr1)
    # extra unprojected common scalar and its derivatives through 3
    eps=I('1e-7')
    # Check the full common product before simplifying its coefficients.
    hcommon=[conv([1,1,1,1],H,j) for j in range(4)]
    actual=rt(2)+E*w**order
    first=dr*w**(order-1)
    assert actual*hcommon[2]+first*hcommon[1]+pot*hcommon[0] < 2*H[2]+H[1]+H[0]
    assert (actual*hcommon[3]+(first+DE*w**(order-1))*hcommon[2]+
            (Ddr*w**(order-2)+pot)*hcommon[1]+Dpot*hcommon[0] <
            3*H[3]+10*H[2]+12*H[1]+5*H[0])
    fcommon=eps*frc(2*H[2]+H[1]+H[0],3*H[3]+10*H[2]+12*H[1]+5*H[0])
    trace=rt(2)*(1+m*mult(1,I('.5'),I('.5'))/n)
    ang=mult(3,3,I('4.5'))/n**2+mult(I('.16'),I('.30'),I('.70'))*trace/n
    # differences of exact and uncoupled outgoing model values.
    e=iv.exp(-alpha*n)
    q=2*e*(1+e)/(1-e)**2
    # Two tips, full copies, projection recovery and output multiplier.
    fix=2*rt(2)*q*I(25)*I(10)
    # high patch material K3 and L2 transfer, separately bound common scalar
    def mat(t):
        z=[rt(2)*conv(t,H,j) for j in range(4)]
        return hn(3*z[0],2*z[1],I('1.8')*z[2]+4*z[1],
                  I('1.8')*z[3]+10*z[2]+25*z[1])
    norm=mat([1+eps,eps,eps,eps])+634*fix
    plane=mat([I('1.5'),1,2,5])+634*fix
    return dict(N=N,H=H,cut=fcut,curvature=fcurv,common=fcommon,fix_trace=fix,
                I=fcut+fcurv+fcommon+20*634*fix,A=ang+I(100)*634*fix,
                normal=norm,plane=plane,value=3*rt(2)*(1+eps)*H[0]+634*fix)

def moment(N,T,n,t):
    # [-T,0]. Positive-frequency signed data on [0,N]. Both real moments.
    tau=I(t)
    sh=(iv.exp(tau)-iv.exp(-tau))/2
    assert 3*alpha<=I(T)/2 and 3*alpha*sh<I(T)
    assert 14<=N<=29 and 18<=T<=24 and n>3
    d=-iv.cos(m*alpha)
    assert m*(1-d*d)/2>I('.05') and (d-I(1)/3)/2>I('.1')
    eps=2*iv.exp(N*I(T)*sh/4-(n-3)*tau)/(1-iv.exp(-tau))
    return 200*rt(N)*(m+N+3)**3*eps

def coeff_costs():
    r=I('.14')**delta
    p,a,b,c=I('.175'),I('.23')*r,I('.11')*r,I('.25')*r
    def op(t):
        # Collatz on B^t B with a fixed positive vector
        M=[[math.comb(i,j)*t[i-j] if i>=j else I(0) for j in range(4)] for i in range(4)]
        A=[[sum(M[l][i]*M[l][j] for l in range(4)) for j in range(4)] for i in range(4)]
        u=[I(1)]*4
        for _ in range(20):
            v=[sum(x*y for x,y in zip(row,u)) for row in A]
            cost=rt(max(x/y for x,y in zip(v,u)))
            u=v
        return cost
    return op([p,a,b,c]),op([rt(1+p*p),p*a,p*b+a*a,p*c+3*a*b+3*p*a**3])

def low(N,T,n,t,le):
    S=moment(N,T,n,t)
    small=iv.exp(-delta*T)
    r=iv.exp(-T)
    # in cap r<=e^-T, extend coefficients slightly farther for H^1,H^2
    H=2*I('10.556637')
    v=2*I('4.807')
    E=v*le
    # Tiny signed common trace extension, two source ends, scaled polar products.
    common=I('1e-7')*100*E*small
    outer=I(10)**6*rt(T)*S
    plane=I('1.08')*(I('1.25')+200*small)*E+outer
    normal=I('1.08')*(H+common)+outer
    # Pointwise norm bounds on the two rows of the Jacobi defect
    interior=25*H*small+I(20)*common+outer
    # direct angle error on deep part, small cover transition
    angle=(I(1000)*r*2+I(40)*small*v+I('1e-7')*1000*v*small+outer)
    return dict(T=T,n=n,t=t,S=S,small=small,H=H,E=E,outer=outer,plane=plane,
                normal=normal,I=interior,A=angle,value=normal,deep_radius=r)

def finish(x,coeff,is_low):
    p,W=coeff
    Z=W*x['normal']+p*x['plane']
    mat=hn(x['plane'],Z)
    transport=I('3e-7')*mat
    F=x['I']+transport
    if is_low:
        vol=12*rt(I('.45'))*I('1.02')*((2*x['deep_radius'])**I('2.5')*x['normal']
                                         +I('.14')**I('2.5')*x['outer'])
    else:
        vol=12*rt(I('.45'))*I('1.02')*I('.14')**I('2.5')*x['value']
    a=hn(x['A'],vol)
    return dict(material=mat,vertical=Z,transport=transport,volume=vol,F=F,
                A=a,beta=a+I('42.2')*F,homogeneous=mat+26*F)

def combine(lo,hi,coeff):
    x,y=finish(lo,coeff,True),finish(hi,coeff,False)
    # Debit both bands an absolute reserve for optional localized constraints.
    for z in [x,y]:
        for key in ['A','F','material','beta','homogeneous']:
            z[key]+=I('1e-8')
    a,b=x['homogeneous'],y['homogeneous']
    l,h=x['beta'],y['beta']
    beta=hn(l,h)
    s=a*l+b*h
    if beta>=1:
        return dict(beta=beta)
    cost=(s+rt(s*s+(1-beta**2)*(a*a+b*b)))/(1-beta**2)
    assert hn(l+a/(cost+I('1e-20')),h+b/(cost+I('1e-20')))<1
    return dict(beta=beta,rank=14*lo['n']+6,K=hn(1,beta),A=hn(1,x['A'],y['A']),
                I=hn(x['F'],y['F']),mat=hn(x['material'],y['material']),
                homogeneous=hn(a,b),summed=cost,Ksummed=1/rt(1-beta**2),
                low=x,high=y)

def cap(mu):
    # Unit norms in the auxiliary single Dirichlet transfer experiment.
    # At mu>2.14 an ADDITIONAL total source hypothesis is essential.
    M=I(mu)
    sigma=M-m
    R=I('.14')
    assert M>tstar and M<2*tstar and sigma<1
    ch=lambda v: (iv.exp(v)+iv.exp(-v))/2
    sh=lambda v: (iv.exp(v)-iv.exp(-v))/2
    c=abs(iv.cos(M*alpha))
    # sharpness is not needed. Bound squared flux norm by L2 angular kernels.
    low=rt(2)*(sh(alpha)/2+1/(2*M))/(1-c)
    hi=rt(2)*(sh(alpha)/2+1/(2*M))/(ch(alpha)-1)
    flux=rt(max(low,hi))
    L=iv.log(2)
    d,e,f=I('1.875')/L,6/L**2,60/L**3
    U=100*26
    # norm H^1 of e^(-sigma t) r^(2-m) Delta u, before cutting.
    G=100+100*R**delta*U
    if sigma>delta:
        # equal numerical hypothesis on improved solution after explicit lifting
        # used only to exhibit the price of the transfer; no inference.
        tag='[CONDITIONAL extra] total improved source, after specified subtraction'
    else:
        tag='[CONDITIONAL] scaled coefficient and weighted source guards'
    comm=2**sigma*((1+sigma)*(2*d*(1+m)+e)+2*e*(1+m)+f)*U
    source=(1+d)*G+comm
    # whole edge, both ends with a second log cutoff psi
    b=mult(1,d,e)
    local=50*b*flux*source
    opposite=mult(1,2*sigma,4*sigma**2)
    mid=4**sigma*mult(1,d+sigma,e+2*d*sigma+sigma**2)*I('42.2')
    coef=rt(2)*(1+sigma**2)**I('.75')*((1+opposite)*local+mid)
    Lmin=I('.415')
    ratio=(I('.15')/coef)**(1/sigma)
    cutoff=R*ratio/(1+R*ratio/Lmin)
    def tail(s):
        return coef*(I(s)/(1-I(s)/Lmin)/R)**sigma
    return dict(status=tag,mu=mu,flux=flux,source=source,commutator=comm,
                G=G,coefficient=coef,cutoff=cutoff,at_001=tail('.001'),at_01=tail('.01'))

def arithmetic():
    L=iv.log(3)
    assert rt((1+2*I('1.875')/L+6/L**2)*(1+3*I('1.875')/L+18/L**2+60/L**3))<25
    assert rt(I('5.5')*I('15.5'))<10
    assert (1+I('.175')**2)**m<I('1.08')
    assert (1+I('.175')**2)**I('.5')<I('1.02')
    assert I('1.875')<2 and 10/rt(3)<6
    assert iv.cos(I('.81'))>0
    assert 1+3+3*(1+rt(2))+1+3*rt(2)+4<25
    # Cone joint row and cutoff bookkeeping in the text.
    assert hn(6,6,6,6,12,12,6)*I('1.1')<25
    assert iv.exp(1)*mult(10,30,110)<1000
    assert (1+2/alpha)*40*2<1000
    assert 200>2*rt(2)/rt(2*iv.pi)*20*4
    # Bounds on log derivatives per source after the cutoff and recovery.
    p0=[I(1),I(2),I(6),I(60)]
    p1=[I('1.5'),I(1),I(2),I(5)]
    p2=[conv(p0,p1,j) for j in range(4)]
    C=[sum(math.comb(j,l)*p2[l]*(1+m)**(j-l) for l in range(j+1)) for j in range(4)]
    # Cartesian polar tensor bounds on a restored field.
    polar=hn(C[0],rt(2)*C[1],2*(C[2]+C[1]),rt(8)*(C[3]+3*C[2]+2*C[1]))
    assert 2*rt(2*alpha)*5*4*polar < I('1e6')
    assert rt(2)*100*(1+30+180+60)<I('1e6')
    # Conservative pointwise Jacobi defect bound with the listed chart coefficients.
    assert I('1.08')*hn(6,6,6,6,12,12,6)<25
    # inverse-metric smooth coefficients in planar scalar Jacobi and transport
    r=I('.14')**delta
    a,b=I('.23')*r,I('.11')*r
    drift=rt(2)*I('.175')*a
    ddrift=rt(2)*(a*a+I('.175')*b+4*I('.175')**2*a*a)
    v=a*a
    dv=2*a*b+6*I('.175')*a**3
    jac=hn(rt(2),drift,v,rt(2),2*I('.175')*a+drift,ddrift+v,dv)
    assert jac<4 and hn(1,1+2*a,1)<3
    # cutoff giving H^1 compact support for the optional finite row space
    D=I('1e80')
    attenuated_derivative=2+4*alpha*(m+29)
    numerator=4*(m+29+3)**3
    amplitude=numerator*(20+29*((24+3*alpha+8)*20+400*attenuated_derivative))
    assert 100*amplitude<I('1e14')
    assert hn(rt(2)*I('1e15'),I('1e16')*rt(1+2*D/iv.pi)/D) < I('1e18')
    assert iv.log(I('.415'))>-1
    # Inner multiplier bounds, including leaky overlap of log transition.
    R=iv.exp(-17)
    s=R/I('.415')
    assert (3+3*s+s*s)/I('.415')<10
    assert (3+12*s+9*s*s)/I('.415')<10
    assert (1+s)**3+20*R<2
    assert rt(2)+I('.12')*I('.81')**3<2
    assert I('1e18')/rt(D)*10**6*rt(26)*1000<I('1e-8')
    # checks for the deep cap multiplier with a one-unit log transition
    assert mult(1,3,11)*iv.exp(delta)<40
    assert rt(I(8)/3)<2
    assert 2*25*634*20*rt(2)*10*2*iv.exp(-alpha*14)*(1+iv.exp(-alpha*14))/(1-iv.exp(-alpha*14))**2 < I('.001')
    return dict(jacobi=jac,optional_half_log_length=D)

def design(N,T,n,t,le,coeff,order=3,scale='1'):
    lo,hi=low(N,T,n,t,le),high(N,order=order,scale=scale)
    combined=combine(lo,hi,coeff)
    beta=combined['beta']
    assert beta<1
    # Orthogonal complement inverse versus the one-step row error.
    test=I('.15')
    q=hn(beta,test)
    a=hn(combined['homogeneous'],I(60))
    def M(cost,q):
        return hn(26+I('42.2')*cost/(1-q),cost/(1-q))
    # Ideal moment subspace has exact real dimension 14n, plus 6 scalar rows.
    # It is bandlimited. Even after subtracting 10 arbitrary directions the
    # restriction to all central boxes has at most the indicated trace.
    def tail_lower(radius):
        D=iv.log((I('.592')-I(radius))/I(radius))
        return rt(1-8*D*N/(iv.pi*(14*n-10)))
    limit=iv.pi*(14*n-10)*(1-I('.15')**2)/(8*N)
    assert I('.5')*T+iv.log(I('.415'))>0
    result=dict(tail_lower_at_001=tail_lower('.001'),tail_lower_at_01=tail_lower('.01'),
                radius_necessary=I('.592')/(1+iv.exp(limit)),
                M1_exact_moments_summed=N*combined['Ksummed'],
                inputs=dict(N=N,T=T,n=n,t=t,order=order,scale=scale),
                profiles=dict(low=lo,high=hi),bounds=combined,
                rank_budget=14*n+6,one_more_error=beta**2,tenfold_steps=next(j for j in range(1,200) if beta**j<I('.1')),
                M1_summed=(N+1)*combined['Ksummed'],
                conditional_preimage_test=dict(preimage_homogeneous=60,error=test,
                          q=q,a=a,M=M(a,q),M_at_40=M(a,I('.4')),
                          allowed_at_105=rt(105**2-combined['homogeneous']**2)))
    return result

def display(x):
    if isinstance(x,dict):
        return {k:display(z) for k,z in x.items()}
    if isinstance(x,(list,tuple)):
        return [display(z) for z in x]
    if x is None or isinstance(x,(int,str,float,bool)):
        return x
    # Serialize outward by rounding both endpoints and padding two decimal ulps.
    y=mp.mpf(x.b)
    if not y:
        assert x.a==0
        return ['0','0']
    exp=int(mp.floor(mp.log10(abs(y))))-15
    unit=I(10)**exp
    left=int(mp.floor(mp.mpf((x/unit).a)))-1
    right=int(mp.ceil(mp.mpf((x/unit).b)))+1
    assert I(left)*unit<x and x<I(right)*unit
    return [str(left)+'e'+str(exp),str(right)+'e'+str(exp)]

def verify():
    le=angle_lift()
    coeff=coeff_costs()
    assert le<I('4.657')
    out=dict(status='[CONDITIONAL] No verified chart guards or finite preimage Grams.',
             arithmetic='mpmath.iv 180 bits. Arrays of decimal strings enclose scalar comparison expressions.',
             checks=arithmetic(),lift=le,coefficients=coeff,
             cap=[cap(mu) for mu in ('1.95','2.1','2.45')])
    params=[
        (16,21,142,'1.12',3,'1'),(15,21,140,'1.12',3,'1'),
        (20,22,181,'1.1',3,'1'),(29,22,243,'.98',2,'1'),
        (21,22,194,'1.1',2,'1'),(18,22,165,'1.12',3,'2'),
        (16,20,137,'1.1048',3,'1'),(14,19,118,'1.1443',3,'1')]
    data=[design(N,T,n,t,le,coeff,order,scale) for N,T,n,t,order,scale in params]
    B=data[0]['bounds']
    assert B['beta']<I('.239607') and B['I']<I('.002902') and B['A']<I('1.007264')
    assert B['K']<I('1.028305') and B['mat']<I('80.64433') and B['homogeneous']<I('80.69281')
    assert data[0]['tail_lower_at_001']>I('.93195')
    assert data[0]['tail_lower_at_01']>I('.95723')
    assert data[0]['radius_necessary']<I('1.455e-21')
    assert data[0]['conditional_preimage_test']['allowed_at_105']>I('67.18')
    assert data[0]['conditional_preimage_test']['M']<I('5943.37')
    assert data[0]['conditional_preimage_test']['M_at_40']<7418
    assert data[1]['one_more_error']<I('.25')
    assert data[2]['bounds']['beta']<I('.15')
    assert data[3]['bounds']['beta']<I('.25')
    assert data[4]['one_more_error']<I('.25')
    assert data[6]['bounds']['beta']<I('.25')
    assert data[7]['one_more_error']<I('.25')
    out['cases']=data
    out['P5B_conclusions']=dict(Gram_validated=False,actual_a_star=None,
                                 actual_M=None,Goal_A_ready=False)
    return display(out)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--measure',action='store_true')
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    results=verify()
    if args.measure:
        results['diagnostics']=probe()
    elif OUTPUT.exists():
        results['diagnostics']=json.loads(OUTPUT.read_text()).get('diagnostics')
    s=json.dumps(results,indent=2,ensure_ascii=False)+'\n'
    if args.write:
        OUTPUT.write_text(s)
    else:
        print(s,end='')
