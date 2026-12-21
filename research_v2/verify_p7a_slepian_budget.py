"""P7-A real |D| cone concentration. Run with -B, --write updates only P7-A JSON."""
import argparse
import json
import math
from pathlib import Path

from mpmath import iv, mp
import verify_p6a_charts_and_budget as C
P = C.P
I, rt, hn = P.I, P.rt, P.hn
mp.prec = iv.prec = BITS = 180
assert __debug__
A = P.alpha
Z = I('1.5')
Q = 1 << BITS
ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'p7a_slepian_budget.json'
J = 230
PAD = I('.10')
MAJOR = [('400000','10'),('6000','3'),('12','1'),('.012','.38')]
D = -iv.cos(Z*A)
S = iv.sin(Z*A)


def dyadic(t):
    return int(mp.mpf(t.a)*Q)


def real_weight(k):
    t = iv.exp(-A*k)
    a, b = (1+t*t)/2, (1-t*t)/2
    # |F_-| |F_+| |F_(-1/3)|, avoid subtraction near k=0
    dm = ((1-t)**2)/2+(1-D)*t
    dp = a+D*t
    dn = hn(D*a-t/3,S*b)
    den = hn(Z,k)*dm*dp*dn
    w = 1/((1+k*k)**Z*den**2)
    return den, w


def quadrature():
    """Covariance in output space, Loewner majorant, degree 2J-1 exact."""
    tau = I(1)
    sh, ch = (iv.exp(tau)-iv.exp(-tau))/2, (iv.exp(tau)+iv.exp(-tau))/2
    # Product of two entire kernels. The X interval is [-17.6,.98].
    kmax = 7*(1+ch)
    X = I('17.6')
    def h(b):
        return 7*(hn(2*X*sh,b*ch)-b)
    a, b = -2*PAD, 22*A+2*PAD+10
    assert h(b)<h(a)
    # R=(z zbar)*prod(F Fbar), R/Dc=zbar*prod(five Fs)
    # f0 has derivatives 0:2, fc 0:3. Coefficients individually <= given l1 bounds.
    s0 = (Z+kmax)**2 * (2*2*I(4)/3)**2 * kmax**2
    sc = (Z+kmax) * (2*2*I(4)/3)*4*kmax**3
    area = (X+1)*(3*A+2*PAD)
    W = sum(I(c) for c,t in MAJOR)
    # Covariance of realification: triangle over exponential coefficients works
    # also after taking real and imaginary components separately.
    price = 2*(3*s0*s0+12*sc*sc)*area/(iv.pi*PAD**2)
    err = (14*iv.pi*price*W*2*iv.exp(h(a)-2*J*tau)/(1-iv.exp(-tau)))
    assert err<I('1e-42')
    return dict(n=J,tau=tau,start=a,stop=b,exp_bound=h(a),quadrature_error=err)


def node(k):
    t = iv.exp(-A*k)
    # F_c=(cos(alpha z)-c)*exp(-alpha k)
    dr = -D*(1+t*t)/2
    di = -S*(1-t*t)/2
    d,w = real_weight(k)
    a = rt(7*sum(I(c)*iv.exp(-I(b)*k) for c,b in MAJOR)/J)/PAD
    r = d**2*a
    v = []
    for c in [-1,1,-I(1)/3]:
        x,y = Z*(dr-c*t)-k*di,k*(dr-c*t)+Z*di
        u = r/(x*x+y*y)
        v.append((u*x,-u*y))
    return (r,v,iv.exp(PAD*k), iv.exp(-(3*A+PAD)*k))


def fixed_matrix():
    """Separate x endpoints by sin/cos addition. Absolute 2^-180 fixed point."""
    grid = [7*(1-iv.cos(iv.pi*(2*j+1)/(2*J))) for j in range(J)]
    rows = [node(k) for k in grid]
    coeff = []
    for i,x in enumerate(grid):
        r,v,e,f = rows[i]
        line = []
        for j in range(i+1):
            y = grid[j]
            s,w,g,h = rows[j]
            z = x*y
            a = 1+z+z*z
            t = a+z**3
            real = a*r*s+t*sum(p*q+b*c for (p,b),(q,c) in zip(v,w))
            imag = t*sum(b*q-p*c for (p,b),(q,c) in zip(v,w))
            integral = (e*g-f*h)/(x+y)
            scale = integral/(x-y) if i!=j else integral
            pair = [real*scale,imag*scale]
            # No entry of this stage is subsequently divided by a small number.
            assert all(abs(b)<I('1e8') and b.delta<I('2e-42') for b in pair)
            line.append(tuple(dyadic(b) for b in pair))
        coeff.append(line)
    return grid, coeff


def endpoint(grid,coef,endpoint_x):
    """Antiderivative of Re(c_ij exp(i x (ki-kj)))."""
    u = [endpoint_x*k for k in grid]
    raw = [(iv.sin(z),iv.cos(z)) for z in u]
    assert all(z.delta<I('1e-50') for pair in raw for z in pair)
    sc = [(dyadic(s),dyadic(c)) for s,c in raw]
    assert abs(endpoint_x)<18 and endpoint_x.delta<I('1e-50')
    t = dyadic(endpoint_x)
    result = []
    for i,(s,c) in enumerate(sc):
        r = []
        for j,(a,b) in enumerate(coef[i][:-1]):
            p,q = sc[j]
            r.append((a*(s*q-c*p)+b*(c*q+s*p)) >> (2*BITS))
        r.append((coef[i][i][0]*t) >> BITS)
        result.append(r)
    return result


def inertia_upper(mat,threshold):
    """Signed square-root elimination with explicit backward error.
    Each pivot column is paid in full, remaining submatrix updates rounded down.
    """
    n = len(mat)
    lam = dyadic(I(threshold))
    M = [row[:] for row in mat]
    for i in range(n):
        M[i][i] -= lam
    active = list(range(n))
    pos = 0
    err = 0
    while active:
        p = max(active,key=lambda j:abs(M[j][j]))
        d = M[p][p]
        sign = 1 if d>0 else -1
        pos += d>0
        pivot = math.isqrt(abs(d)*Q)
        assert pivot>0
        v = [(M[max(i,p)][min(i,p)]*sign*Q)//pivot for i in active]
        v[active.index(p)] = pivot
        maxerr = 0
        for ix,i in enumerate(active):
            r = M[i]
            b = v[ix]*sign
            for jx in range(ix+1):
                j = active[jx]
                r[j] -= (b*v[jx]) >> BITS
        maxerr = max(maxerr,max(abs(M[max(i,p)][min(i,p)]) for i in active))
        err += 1+maxerr
        active.remove(p)
    residual = n*I(err)/Q
    assert residual<I('1e-40')
    return pos, residual


WINDOWS = [6,8,10,11,12,13,14,15,16,17,18]


def measure():
    """P6-A probes at additional split radii. No output files besides the P7-A JSON."""
    import numpy as np
    c = C.QDcenter()
    tab = C.cache()
    C.prepare(c,tab)
    edges = {k:C.Edge(k,tab) for k in C.KEYS+['8']}
    c.edges = edges
    for e in edges.values():
        e.knots=e.knotx(c.ans.specs[e.f].knots_r)
        e.build(c,e.knots)
    esum,n = C.exact_sum(c,edges['48'])
    data = {}
    for T in WINDOWS:
        tr = list(C.trace(edges,c,esum,T).values())
        row = {k:C.maxvec([v[k] for v in tr]) for k in ('Bdiff','ell_deep','S_deep')}
        data[str(T)] = row
    for f in (0,1):
        for i in range(3):
            K = c.ans.specs[f].knots_r
            rs = np.unique(np.r_[np.geomspace(1.e-11,.03,71),1.e-8,.02,.025,.029,.03,
                                 np.exp(-np.array(WINDOWS)),np.array(K)*.999,np.array(K)*1.04,
                                 1e-5,2e-5])
            rs = rs[rs<=.03]
            r,h = [v.ravel() for v in np.meshgrid(rs,np.linspace(0,C.AL,13))]
            F,d = C.cap(edges,C.ARMS[f][i],r,h)
            y = C.jet(c,f,F[0])
            v,force,cost,*_ = C.tensors(F,r,y,True,d)
            v /= r**C.D
            for T in WINDOWS:
                row = data[str(T)]
                mask = r<=np.exp(-T)*(1+1e-12)
                for key,val in [('cap_deep_metric',v[:,mask].max(axis=1)),
                                ('cap_deep_X',cost[mask].max()),('cap_deep_force',force[mask].max())]:
                    row[key] = np.maximum(row.get(key,0.),val).tolist()
    mp.prec = iv.prec = BITS
    return data


def weights():
    # Adaptive bisection for every denominator and both dynamic ranges.
    stack = [(I(0),I(14))]
    count = 0
    dmin,wmin,wmax = I('.05904'),I('.00011675'),I('285.11')
    while stack:
        x,y = stack.pop()
        k = I([x,y])
        d,w = real_weight(k)
        major = sum(I(c)*iv.exp(-I(b)*k) for c,b in MAJOR)
        if d>dmin and w>wmin and w<wmax and w/d**2<major:
            count += 1
            continue
        assert y-x>I('1e-12')
        t = (x+y)/2
        stack.extend([(x,t),(t,y)])
    assert real_weight(I('.0644'))[0]<I('.059046')
    assert real_weight(I('.063'))[1]>I('285.10')
    assert real_weight(I(14))[1]<I('.00011676')
    ratio = wmax/wmin
    return dict(boxes=count,lower_D=dmin,weight_min_lower=wmin,weight_max_upper=wmax,
                legendre_condition_upper=ratio,synthesis_upper=rt(ratio),
                dynamic_range_lower=I('285.10')/I('.00011676'))


def symbols(k):
    """Complex analytic continuations on an arc. Second entry with k reflected."""
    i = iv.mpc(0,1)
    t = iv.exp(-A*k)
    ans = []
    for s in (1,-1):
        z = Z+s*i*k
        c = (-D-s*i*S+(-D+s*i*S)*t*t)/2
        b = (-D+s*i*S)*t
        fs = ((1+b)**2/2,(1-b)**2/2,c+t/3)
        ans.append((abs(z),[abs(v) for v in fs]))
    return ans


def arc(phi,tau):
    sh,ch = (iv.exp(tau)-iv.exp(-tau))/2,(iv.exp(tau)+iv.exp(-tau))/2
    return iv.mpc(7*(1-iv.cos(phi)*ch), 7*iv.sin(phi)*sh)


def stieltjes(m=198):
    """Certify Chebyshev coefficients of a candidate 3-term recurrence by its Gram."""
    n = 1536
    tau = I('.10')
    M = I('1e12')
    for j in range(2048):
        k = arc(I([j,j+1])*iv.pi/2048,tau)
        den = abs(1+k*k)**Z
        for z,fs in symbols(k):
            den *= z*math.prod(fs)
        assert den*M>1
    assert 7*(iv.exp(tau)-iv.exp(-tau))/2 < 1
    assert (iv.exp(tau)+iv.exp(-tau))/2 < rt(1+((P.tstar-Z)/7)**2/4)+(P.tstar-Z)/14
    eps = 4*M*iv.exp(-tau*n)/(1-iv.exp(-tau))
    assert eps<I('1e-51')
    qcos = [iv.cos(iv.pi*j/(2*n)) for j in range(4*n)]
    ws = [real_weight(7*(1+qcos[2*j+1]))[1] for j in range(n)]
    assert all(v.delta<I('1e-47') and abs(v)<286 for v in ws)
    assert all(v.delta<I('1e-51') for v in qcos)
    ws = list(map(dyadic,ws))
    cs = list(map(dyadic,qcos))
    # DCT of w, then exact Chebyshev product integrals with dk=7 dx.
    a = [(1 if j==0 else 2)*sum(w*cs[(j*(2*i+1))%(4*n)] for i,w in enumerate(ws))//(n*Q)
         for j in range(n)]
    assert max(map(abs,a))<600*Q
    # Each a within 3e-47 of the discrete coefficient, including truncation.
    assert 2*(I('1.1e-47')*2+286*I('1.1e-51'))+1/I(Q)<I('5e-47')
    r = [0 if j%2 else (7*Q)//(1-j*j) for j in range(n+2*m)]
    mu = [sum(x*(r[i+j]+r[abs(i-j)]) for i,x in enumerate(a))//Q for j in range(2*m)]
    err = 14*(eps+n*I('5e-47'))+I(1200*n+5)/Q
    assert err<I('2e-42')
    G = [[(mu[i+j]+mu[abs(i-j)])//2 for j in range(m)] for i in range(m)]
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    def shift(x):
        return [((x[j-1] if j else 0)+(x[j+1] if j+1<len(x) else 0)
                 +(x[0] if j==1 else 0))//2 for j in range(len(x)+1)]
    def action(x):
        return [dot(row,x) for row in G]
    last,work = [],[Q]
    coeff = []
    diag,sub = [],[]
    for j in range(m):
        b = math.isqrt(dot(work,action(work))//Q)
        u = [v*Q//b for v in work]
        t = shift(u)
        p = dot(t,action(u))//(Q*Q)
        coeff.append(u)
        diag.append(p)
        sub.append(b)
        work = [(v*Q-(p*u[l] if l<len(u) else 0)-(b*last[l] if l<len(last) else 0))//Q
                for l,v in enumerate(t)]
        last = u
    one = max(sum(map(abs,r)) for r in coeff)
    residual = 0
    for j,v in enumerate(coeff):
        p = action(v)
        residual = max(residual,max(abs(dot(p,u)-(Q**3 if j==l else 0))
                                     for l,u in enumerate(coeff)))
    eta = m*(I(residual)/Q**3+err*(I(one)/Q)**2)
    assert eta<I('1e-28')
    # Real Chebyshev test polynomials. Float eigenvectors are only proposals.
    import numpy as np
    from scipy.linalg import eigh
    U = [[r[i+j]+r[abs(i-j)] for i in range(m)] for j in range(m)]
    guess = eigh(np.asarray(G,float)/float(Q),np.asarray(U,float)/float(Q))[1]
    def witness(x):
        y = [int(v*(1<<50)) for v in x]
        e = I(sum(map(abs,y)))**2
        numerator = I(dot(y,action(y)))/Q+I([-1,1])*err*e
        denominator = I(dot(y,[dot(v,y) for v in U]))/Q+I([-2,2])*e/Q
        assert denominator>0
        return numerator/denominator
    lo,hi = witness(guess[:,0]),witness(guess[:,-1])
    assert lo<I('.000118') and hi>270
    return dict(min_eigen_upper_rayleigh=lo,max_eigen_lower_rayleigh=hi,
                legendre_condition_lower=hi/lo,m=m,n=n,ellipse=tau,sup=M,weight_error=eps,entry_error=err,
                gram_eigen_deviation=eta,coefficient_l1=I(one)/Q,
                gram_condition_excess=2*eta/(1-eta),exact_condition=1,
                scale=str(Q),diag=list(map(str,diag)),normalizers=list(map(str,sub)),
                weight_mass=I(mu[0])/Q+I([-1,1])*err)


def bernstein(m,mass):
    # Literal complex moments. Product coefficients in powers of exp(-alpha k).
    assert iv.log(I('.415'))>I('-.88') and iv.log(I('.592'))<I('-.5')
    c = iv.mpc(-D,-S)/2
    factors = [[c,iv.mpc(-u,0),iv.mpc(-D,S)/2] for u in [-1,1,-I(1)/3]]
    rows = []
    width = I('17.5')
    tau = I('1.04')
    sh,ch = (iv.exp(tau)-iv.exp(-tau))/2,(iv.exp(tau)+iv.exp(-tau))/2
    assert 7*A*sh<2*width
    for j in range(3):
        x,y = [u for l,u in enumerate(factors) if l!=j]
        coeff = [abs(sum(x[b]*y[l-b] for b in range(3) if 0<=l-b<3)) for l in range(5)]
        assert sum(coeff)<=I('2.667')
        rows.append(dict(moduli=coeff,coefficient_sum=sum(coeff)))
    ce = 2*iv.exp(7*width*sh-(m-3)*tau)/(1-iv.exp(-tau))
    literal = 2*rt(2/iv.pi)*rt(mass)*rt(3)*2*I('5.334')*I('18.5')**3*ce

    # Real representation uses |D|. Deform the circle and include its sole pole.
    eta = P.tstar-Z
    a = I('.25')
    sinh,cosh = (iv.exp(a)-iv.exp(-a))/2,(iv.exp(a)+iv.exp(-a))/2
    assert eta<7*sinh**2/cosh<I('.5')
    assert iv.cos(I('.27'))*cosh<1
    sigma = iv.log((rt(4+(eta/7)**2)+eta/7)/2+
                   rt(((rt(4+(eta/7)**2)+eta/7)/2)**2-1))
    res = rt((Z-eta)/(Z+eta))*4*D*S/A*rt(I(2)/3*(2*D*D-1-I(1)/3))
    # Uniform derivative price at pole for H and E, including linear-factor derivative.
    jres = max((Z+eta)**3,1+3/A)
    pole = (2*res*jres*iv.exp(I('.88')*eta-m*sigma)/
            (7*rt((eta/7)*rt(4+(eta/7)**2))*(1-iv.exp(-sigma))))
    n = 2048
    total = I(0)
    for j in range(n):
        phi = I([j,j+1])*iv.pi/n
        def ht(t):
            return min(I('1.05'),max(a,t-I('.02')))
        t = I([ht(phi.a).a,ht(phi.b).b])
        k = arc(phi,t)
        terms = symbols(k)
        den = rt(math.prod(z*math.prod(fs) for z,fs in terms))
        assert den>0
        r = abs(k)
        zmax = Z+r.b
        angular = max(zmax**3,max(I(1),r.b)**3*(1+3/A))
        mult = max(I(1), r.b*r.b, *((angular/(z*f)).b for z,fs in terms for f in fs))
        e = width*abs(k.imag)+3*A*max(I(0),-k.real.a)
        total += den*mult*iv.exp(e-m*t)/(1-iv.exp(-t))
    contour = 2*rt(2)*total/n
    # Pole occurs only for c=-1. Other errors sum in squares over c.
    real = 2*rt(2/iv.pi)*rt(mass)*2*(pole+rt(3)*contour)
    return dict(m=m,complex_multipliers=rows,b_upper=7*A,tau=tau,exp_error=ce,
                literal_complex_S=literal,sigma=sigma,residue=res,pole=pole,
                contour=contour,real_S=real)


def split_spectrum(T, fixed, upper, short, quad, target, factor):
    left = endpoint(*fixed,-I(T)+I('.5')-PAD)
    mat = [[(x-y)+factor*(x-z) for x,y,z in zip(a,b,c)] for a,b,c in zip(upper,left,short)]
    rank,eta = inertia_upper(mat,target)
    err = (1+factor)*(J*I('2e-40')+quad['quadrature_error'])+eta
    eig = I(target)+err
    return dict(X=T,rank=rank,target=target,factor=factor,rounding=eta,total_error=err,
                eig_upper=eig,S=29*rt(eig),cut_S=29*rt(eig/factor))


def cap_j(a,full=False):
    key = 'cap_' if full else 'cap_deep_'
    E,F,d,g,V,B = a[key+'metric']
    return hn(E,d,V,E,F+d,g+V,B)*a[key+'force']


def checks(a):
    # Copy, Re/Im, both arms, all derivative combinations.
    scale = 4*rt(2/iv.pi)
    assert 63*hn(1,3*Z,3*Z**2,Z**3)**2 < 5000
    assert scale*hn(1,3*Z,3*Z**2,Z**3)*rt(I('1.05'))<29
    assert scale*(1+3/A)*rt(I('1.05'))<29
    r = iv.exp(-5)
    s = r/I('.415')
    assert (3+12*s+9*s*s)/I('.415')<10
    assert (1+s)**3+20*r<2
    assert P.mult(1,3,11)*iv.exp(P.delta)<40
    assert iv.exp(1)*P.mult(10,30,110)<1000
    assert iv.exp(-5)<I('.01')
    assert C.coefficients(a)['jacobi']<I('2.01')
    def polar(t,mask):
        b = [P.conv(mask,t,i) for i in range(4)]
        v = [I('2.5')**i for i in range(4)]
        x,y,z,t = [P.conv(b,v,i) for i in range(4)]
        return hn(x,rt(2)*y,2*(z+y),rt(8)*(t+3*z+2*y))
    plain = [I(1),0,0,0]
    mask = [I(1),2,6,60]
    radial = iv.exp(-6*P.delta)/rt(2*P.delta)
    for cut,ma,F,H,L in [(True,mask,3100,7300,6300),(False,plain,520,1300,110)]:
        norm = polar(plain,ma)
        common = 2*polar(a['ell'],ma)*rt(A)*a['cap_X']
        assert norm*rt(A)*a['cap_X']+common<F
        assert 2*polar(a['B'],ma)*rt(A)*a['cap_X']<H
        if cut:
            assert F*I('2.01')<L
        else:
            # common charged separately by sqrt(T) in this test.
            assert norm*rt(A)*cap_j(a,True)*radial+I('2.01')*rt(18)*common<L
    assert polar(plain,plain)<113
    # Physical angle after taking out the inner log mask.
    u = I('.03')/I('.415')
    assert (1+u)**3 < 2 and 3*u+12*u**2+9*u**3<1
    assert max(a['S'])<I('.03') and max(a['ell'])<I('1e-12')
    # q and the log ramp have disjoint transition zones. Crude common
    # bound allowing even simultaneous derivatives of both ramps.
    def prod(x,y):
        return [P.conv(x,y,i) for i in range(3)]
    t = prod([2,1,1],[1,1,1])
    v = prod(prod(mask,mask),t)
    # main, shape and two common contributions, including central Y
    v = [x*I('1.25')+y for x,y in zip(v,prod(mask,[1,1,1]))]
    assert 2*hn(v[0],rt(2)*v[1],v[2])<500
    return dict(mask_derivative_factor=scale*hn(1,3*Z,3*Z**2,Z**3),
                polar=polar(plain,plain),cap_J_full=cap_j(a,True),angle=500)


def charges(t,s,c):
    deep = rt(t-6)*s
    outer = rt(6)*c
    return dict(normal=520*deep+3100*outer,plane=1300*deep+7300*outer,
                interior=110*s+6300*outer,angle=500*(deep+outer))


def low18(a,le,extra):
    # P6-A upper_low, remove its old Bernstein allowance exactly.
    z = C.upper_low(a,14,18,114,'1.16706',le)
    O = z['O']
    for k,v in extra.items():
        z[k] += v-O
    z.update(O=extra['normal'],extra=extra)
    del z['S']
    return z


def design(a,le,j,w,r,extra):
    coeff = C.coefficients(a)
    hi = C.upper_high(a,14,I(w),I('.22'),j)
    lo = low18(a,le,extra)
    d = C.design(a,coeff,lo,hi,dict(j=j,w=w,width='.22',N=14,T=18,n=0))
    del d['params']['n']
    d['rank'] = 7*r+6
    assert d['beta']<I('.25') and d['preimages']['.15']['M']['60']<7418
    return d


def weighted_source(a,T,s):
    E,DE,d,Dd,V,DV = a['cap_deep_metric']
    # Bound the first two Cartesian derivatives by the next derivative
    # via the trace at u=-T and the harmonic identity in the note.
    h = 2*I('10.556637')
    b = 1/(2*rt(2)*P.delta)
    value = hn(V,d*b,E*b)
    grad = hn(DV,(Dd+V)*b,E+(d+DE)*b)
    boundary = 113*rt(A/(2*P.delta))*s
    return iv.exp(-T*P.delta)*(hn(value,grad)*h+
                       hn(d+E,Dd+V+d+DE)*boundary)


def local_constants():
    # Core fiber identity and Young with 49 on the broken F' row.
    import sympy as sy
    x,y=sy.symbols('x y')
    B=x+sy.Rational(1,4)
    U=x+sy.Rational(9,4)
    v=sy.Rational('2.70')+y
    f=(sy.Rational(3,2)-v)**2+x
    sv=(v-sy.Rational(9,4))**2+2*(v+sy.Rational(9,4))*x+x*x
    a=1+U+U*B*(1+B)+(1+2*B+3*B**2)*v+(1+3*B)*f
    poly=sy.Poly(49*(1+B)*sv-a-sy.Rational(49,48)*B**2*v,x,y)
    assert all(c>=0 for c in poly.coeffs())
    assert P.tstar**2>I('2.70')
    # Direct Dirichlet angle: 1/64 boxes through k=8.
    def ch(a):
        return (iv.exp(a)+iv.exp(-a))/2
    def sh(a):
        return (iv.exp(a)-iv.exp(-a))/2
    M=I(0)
    for j in range(512):
        k,l = I(j)/64,I(j+1)/64
        u = hn(1,l)*(sh(A*l)/(2*l)+1/(2*Z))/(ch(A*k)-D)
        M=max(M,rt(u))
    assert rt(rt(2)*(sh(8*A)/2+8/(2*Z))/(ch(8*A)-1))<M<7
    # Scaled Cartesian derivatives of the one-unit output mask and
    # multiplier on the exact flux of w. Interior correction sign irrelevant.
    assert 2+6+2*rt(2)<12
    assert 60+3*6*rt(2)+2*4<95
    assert 1+3*2+3*12+95<150
    # Scalar log derivative bound of power minus one on u<=-6.
    v=iv.exp(-6)/I('.415')
    b=3*v+12*v**2+9*v**3
    assert b<I('.019')
    # H² tail norm of an outgoing exponential on both sides, relative
    # to the full K3 norm for u>=1-T, before exp(-lambda*gap).
    t=P.tstar
    assert 2/rt(A)*(1/t**2+(1+Z/t)**2)/rt(8)<3
    return dict(inverse=7,flux=M,excess=P.mult(b,3*b,11*b),lambda0=t+Z)


def deep_trial(a,a6,le,spec,k,lc):
    T,s,c = spec['X'],spec['S'],spec['cut_S']
    q = iv.exp(-P.delta*T)
    r = iv.exp(-I(T))
    X = a['cap_deep_X']
    H,v = 2*I('10.556637'),2*I('4.807')
    E = v*le
    common = 100*max(a['ell_deep'])*q*E
    shape = 40*q*v*max(a['S_deep'])
    extra = charges(T,s,c)
    g = weighted_source(a,T,s)
    z = dict(normal=X*(H+common)+extra['normal'],
             plane=X*(a['Binfty']+100*max(a['Bdiff'])*q)*E+extra['plane'],
             interior=a['cap_deep_force']*g+4*X*common+extra['interior'],
             angle=2000*r+shape+1000*q*v*max(a['ell_deep'])+extra['angle'],
             r0=r,O=extra['normal'])
    f = C.finish(a,z,k)
    # Cutoff-region contribution to the direct and post-Dirichlet residual.
    cut = charges(6,I(0),c)
    cut.update(O=cut['normal'],r0=I(0))
    ann = C.finish(a,cut,k)
    assert ann['beta']<I('1e-6')
    # Include transport from the GLOBAL minimum planar lift in the raw local row.
    raw = hn(cut['interior']+k['transport']*f['material'],cut['angle'])
    assert raw<I('1e-6')
    row = dict(T=T,radius=r,spectrum=spec,annulus=ann,raw_local=raw,zero=f,details=z,raw_source=g)
    if T<10:
        row['correction']=None
        return row
    # Local one-step: solve on straight Dirichlet sectors and cut on [-7,-6].
    # eta*metric error in the transition [-T,1-T] costs at most 3*110*s.
    source = g+330*s
    w = lc['inverse']*source
    gap = T-8
    lam = lc['lambda0']
    e = iv.exp(-lam*gap)
    x6,f6 = a6['cap_deep_X'],a6['cap_deep_force']
    # Flat cutoff cost on exponentially decaying exterior solution.
    tail = 150*e*w
    expw = rt(lam/(lam-P.delta))*iv.exp(P.delta*(1-T))*w
    # Jacobi(q w) = Delta w + (Jacobi-Delta) w + Jacobi((q-1) w).
    cv = cap_j(a6)*expw+4*x6*tail
    # Use disjoint deep and transition regions, allow the discarded source there.
    physical = cv+extra['interior']+330*f6*s+4*X*common
    flux_tail = 3*e*w/rt(1-iv.exp(-2*P.tstar*gap))
    angle = rt(2)*((1+lc['excess'])*lc['flux']*source+11*flux_tail)
    nz = dict(z,normal=z['normal']+x6*(w+tail),interior=physical,angle=z['angle']+angle,
              r0=iv.exp(-6))
    row['correction'] = dict(charge=C.finish(a,nz,k),flux=angle,
             scaled_w=expw,w=w,tail=tail,trial=nz,source=source)
    return row


def verify(measured):
    data = json.loads((ROOT/'p6a_chart_results.json').read_text())
    guards = data['budget']['guards']
    P.arithmetic()
    le = P.angle_lift()
    assert le<I('4.657')
    n = 198
    ranges = weights()
    gram = stieltjes(n)
    mass = gram['weight_mass']
    poly = bernstein(n,mass)
    assert poly['real_S']<I('2e-10')
    lc = local_constants()
    quad = quadrature()
    fixed = fixed_matrix()
    upper = endpoint(*fixed,I('.88')+PAD)
    short = endpoint(*fixed,-I('5.6'))
    def spec(T,target,factor):
        return split_spectrum(T,fixed,upper,short,quad,target,factor)
    active = spec(18,'3e-14',10**7)
    assert active['rank']==113
    old = charges(18,poly['real_S'],poly['real_S'])
    new = charges(18,active['S'],active['cut_S'])
    mixed = {k:hn(old[k],new[k]) for k in old}
    budgets = {}
    for j in (2,3):
        for w in ('.81','.90'):
            key = str(j)+'/'+str(float(w))
            inputs = guards[key]['assumed']
            assert inputs==C.envelope(C.reduce_samples(data['samples'],j,float(w)))
            a = C.intervals(inputs)
            budgets[key]=dict(guards=inputs,checks=checks(a),
                   poly=design(a,le,j,w,n,old),active=design(a,le,j,w,active['rank'],mixed))
    k=C.coefficients(a)
    deep=[]
    full=guards['3/0.9']['assumed']
    caps={t:C.envelope(v) for t,v in measured.items()}
    assert all(v==full[key] for key,v in caps['18'].items())
    a6=C.intervals({**full,**caps['6']})
    for t in WINDOWS:
        if t>16:
            continue
        aT=C.intervals({**full,**caps[str(t)]})
        sp=spec(t,'1e-15',10**12)
        assert sp['rank']<active['rank']
        row=deep_trial(aT,a6,le,sp,k,lc)
        row.update(mid=7*sp['rank']+6,deep=7*(active['rank']-sp['rank']))
        deep.append(row)
    assert next(x['T'] for x in deep if x['zero']['beta']<I('.08'))==16
    assert next(x['T'] for x in deep if x['correction'] and x['correction']['charge']['beta']<I('.08'))==14
    result = dict(status='[CONDITIONAL] P6-A global geometry, extensions, Dirichlet and index hypotheses. No preimage Grams validated.',
                  arithmetic='180-bit intervals, exact scaled integers. Scalar pairs enclose comparison expressions.',
                  fiber_order=['12','Re24','Re48_1','Re48_2','Im24','Im48_1','Im48_2'],
                  original_complex_rank=14*n+6,real_modulus_rank=7*n+6,
                  active_rank=7*active['rank']+6,ranges=ranges,stieltjes=gram,bernstein=poly,
                  covariance=dict(quad,jet_weight='1e-5',padding='.10',exponential_majorant=MAJOR,
                      basis='real modulus, exact Stieltjes, descending spectrum, ordered projected-coordinate MGS within ties'),
                  active=active,poly_outer=old,discarded_outer=new,
                  combined_outer=mixed,budgets=budgets,local=lc,cap_guards=caps,split=deep,
                  measured_status='[MEASURED] P6-A sampling methods on additional radii.',
                  geometry_certified=False,preimages_certified=False)
    return dict(P.display(result),measurements=measured)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write',action='store_true')
    p.add_argument('--measure',action='store_true')
    args = p.parse_args()
    probes = measure() if args.measure or not OUT.exists() else json.loads(OUT.read_text())['measurements']
    results = verify(probes)
    raw = json.dumps(results,indent=2,allow_nan=False)+'\n'
    if args.write:
        OUT.write_text(raw)
    else:
        print(raw,end='')
