"""P2-B. Read-only 169-bit model checks and conditional cost tables.
Run /Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/verify_p2b_tier2.py
This does not validate the center, a curved operator bound, or a global inverse.
"""
from fractions import Fraction as Q
from pathlib import Path
import json
import math
from mpmath import iv, mp

assert __debug__
iv.prec = mp.prec = 169
I = iv.mpf
a = iv.atan2(iv.sqrt(8), -1)
t = iv.pi / a
m = I("1.5")
d = -iv.cos(m*a)
root = Path(__file__).resolve().parents[1]


def cosh(x):
    return (iv.exp(x)+iv.exp(-x))/2


def sinh(x):
    return (iv.exp(x)-iv.exp(-x))/2


def show(x):
    return mp.nstr(mp.mpf(x.mid), 12)


def cone():
    # Bounds in the three frequency regions of section 2.
    assert (a*a*d/(cosh(a*I(".4"))**2-d*d)).a > (I(4)+I(4)/9).b
    num = sinh(a)/2+iv.sin(m*a)/3
    assert (num/(cosh(a*I(".4"))-d)*I(5)/6).b < I("4.22").a
    assert (num*I(5)/6).b < I(2).a
    tail = iv.sqrt(2)*(sinh(a)/(2*(cosh(a)-1))+iv.sin(m*a)/(3*(cosh(a)-1)))
    assert tail.b < I(2).a
    assert (iv.tan(m*a/2)-I("7.209768521")).b < 0
    for s, lo, hi in [(1, "4.430217", "4.430218"), (0.5, "2.377850", "2.377851")]:
        k = I(1) if s == 1 else I(".25")
        factor = (4/a)*k*m*m*iv.tan(m*a/2)**2
        N = 256
        total = I(0)
        for n in range(0, N+1, 2):
            V = (t*n)**2
            total += factor/(2 if not n else 1)/((V-m*m)**2*(I("1.25")+V)**s)
        # For omitted n, V-m^2 >= V/2, majorize even indices by all integers.
        assert (t*N)**2 > 2*m*m
        power = int(4+2*s)
        err = 4*factor/(t**power*(power-1)*I(N)**(power-1))
        assert iv.sqrt(total).a > I(lo).b and iv.sqrt(total+err).b < I(hi).a
        hp = iv.sqrt(I(3)/8 if s == 1 else 4/(3*iv.pi))
        print("s", s, "cone flux in", lo, hi, "half-plane", show(hp),
              "interior budget if boundary=.10", show(I(".35")/I(hi)), show(I(".35")/hp))
    # Decay of leading flux and next admissible line after extraction.
    assert (t-I("1.5")).a > I(".144").b
    assert I("2.1").b < min((2*t).a, (I("1.5")+I(".64")).a)
    print("t", show(t), "no subtraction, dyadic depth to .125",
          show(iv.log(8)/((t-m)*iv.log(2))))


def lengths():
    raw = json.loads((root/"experiments/results/S20v2_gate20a2a_surrogate_certificate.json")
                     .read_text())["hmrr_robin_and_edge_bounds"]
    # Independently represented ends per full curve, including parity at e12.
    return [(Q(raw[key]["length_hi"])*mult, copies)
            for key, mult, copies in (("e12", 2, 1), ("e24", 1, 2), ("e48", 1, 4))]


def rank(R, M, B, delta=Q(1,5)):
    # Hypotheses: derivative budget M, discarded norm <= B at radius R.
    # Logit interval lengths. The last interval on each half ends at the midpoint.
    blocks = columns = 0
    for L, repeats in lengths():
        left = R
        while left < L/2:
            right = min(2*left, L/2)
            r = right*(L-left)/(left*(L-right))
            width = iv.log(I(r.numerator)/r.denominator)
            z = width*M*delta.denominator/(iv.pi*delta.numerator)
            n = math.ceil(float(z.b))
            assert z.a > n-1 and z.b <= n
            columns += n*repeats
            blocks += repeats
            left = right
    assert Q(B)**2 + delta**2 <= Q(1,4)**2
    return blocks, columns+5+6


def costs():
    print("Conditional sizing for B=.15 and M=1, 5, 10, 50")
    for R in (Q(1,25000), Q(1,1000), Q(1,500), Q(3,200), Q(3,100)):
        out = [rank(R, M, ".15") for M in [1,5,10,50]]
        print(float(R), "patches", out[0][0], "columns", [v for _,v in out])
    for r in (100, 500, 1000, 5000):
        print(r, "triangle, HS (V norm=10), equal split interior (c=5)",
              .15/(10*r), .15/(10*math.sqrt(r)), .15/(100*math.sqrt(r)))
    for A, d_inv, b, c, L in ((10,10,1,5,100), (20,10,2,5,100), (20,10,2,5,1000)):
        for q in (.85, .40):
            mt = A/(1-q)
            ml = d_inv+math.sqrt((1+b*b)*(1+c*c))*mt
            lt = math.sqrt(1+c*c)*(1+b*b)*L
            print("scenario", A,d_inv,b,c,L,q, "Mt ML Lt", mt,ml,lt,
                  "products at 1e-10, coupled then reduced", 2e-10*ml*ml*L,2e-10*mt*mt*lt)
    for L in (10,100,1000,10000):
        print("Newton ceilings L", L, [1/math.sqrt(2*eta*L) for eta in (1e-11,1e-10)])


def dirichlet():
    # Ordered by increasing powers of X. V=t^2+Y. Check all mixed coefficients.
    beta, cap = I(".023"), I("6.60577")
    assert 1/beta < cap**2

    def mul(p, q):
        out = [I(0)]*(len(p)+len(q)-1)
        for i,x in enumerate(p):
            for j,y in enumerate(q):
                out[i+j] += x*y
        return out

    v, w, b, u = t*t, [I("1.25"),1], [I(".25"),1], [m*m,1]
    b2 = mul(b,b)
    a2 = [1+3*b[0],3]
    a1 = [I("1.5"),2,0]
    a1 = [x+(3+1/(1-beta))*y for x,y in zip(a1,b2)]
    pieces = [
        (0, cap**2, mul(w, [(v-m*m)**2, 2*(v+m*m), 1])),
        (1, cap**2, mul(w, [2*(v-m*m),2])),
        (2, cap**2, w),
        (0, -1, [1+m*m,1]), (0,-1,mul(u,mul(b,w))),
        (0,-v,a1), (1,-1,a1),
        (0,-1,mul(a2,[(v-m)**2,1])), (1,-2*(v-m),a2), (2,-1,a2)]
    coeff = [[I(0)]*(4-j) for j in range(3)]
    for j,c,p in pieces:
        for i,x in enumerate(p):
            coeff[j][i] += c*x
    assert all(x.a>0 for row in coeff for x in row)
    print("Dirichlet all V>=t^2 all X>=0", [[show(x) for x in row] for row in coeff])


def samples():
    # F2+ at 6d, read during execution of M2 part2. Float diagnostics only.
    for r,p,h,j in (
        (.0001,.00056984532965,.00052485483098,.00013276702049),
        (.0005,.00162021151697,.00148255005248,.00037391541250),
        (.001,.00253742239008,.00232016073873,.00058365132068),
        (.002,.00397304850688,.00363368060191,.00091034643699),
        (.01,.01126922213375,.01035571579832,.00254009225827),
        (.04,.02786293876061,.02590203046259,.00604677991653),
        (.08,.04404755677613,.04139496089787,.00927224052520)):
        rb=10.556637*2.5*(p+h+j)*2.961504
        ri=10.556637*(p*p+2*p*h+(p+3*h+4*j)*1.902274)
        print("M2 sensitivity", r, rb, ri, 4.430218*ri, rb+4.430218*ri)


if __name__ == "__main__":
    cone()
    dirichlet()
    costs()
    samples()
