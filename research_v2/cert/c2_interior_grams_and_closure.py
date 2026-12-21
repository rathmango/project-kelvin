#!/usr/bin/env python3
"""P10-C2. Replay of the finite trial calculation on the pinned P4-C center."""
import argparse
import base64
import hashlib
import json
import math
import os
import resource
import sys
import time
import zlib
from functools import lru_cache
from pathlib import Path
from multiprocessing import get_context

if not __debug__:
    raise RuntimeError("assertions required")
assert __debug__
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / 'c2_interior_closure_cert.json'
START = time.monotonic()
N = 797
PINS = {
    'c2_projector_tails_report.md': '55bc3e988777863dcc8a63931e57c7ad39c8b6172e78decdf25b8446241b5871',
    'c1_bulk_cert.json': '0c46e5d6aabd46614c5e718fbf1e7e2b7926b4a54f9b23042e37d78f8f444996',
    'c1_charts_cert.json': '8485755889ab3d523411bc93ce176c3725af3aa2b1da69b591d67ca83dceb4e7',
    'c1_curves_cert.json': '801fb09b99a09224eefe4b2658b4423237345094bc652559a6536bf8b399b626',
    'c1_bulk_report.md': 'cbbc9d828d6afd25ff7ae06554af71eaab1bda2309d583462b11b23be144b5dc',
    'c1_charts_report.md': 'f59e70cedc7d2f264de45522b0513f52e83feb647e7acb4fd12bd769f6627c46',
    'c2_unified_trial_design.npz': '428bea62ab85d82b04edb29a70899732b1e1950d5a580e920eeff62fd23e49b6',
    'c2_unified_design_and_tails.py': '7f11f846a252a1c7e1a01b1e81fe6d8880d241a95272419354bb6202713326e2',
    'c2_unified_tails_cert.json': '4cded647dfe97d5166d5491915490c3b104a2ec4fddbf61725d112815cc30a6f',
    'c2_unified_tails_report.md': 'f86b6f7955d3f57da8a4a6fedfecca8e9aee46c800338aae27f7ce4c64fdcb20',
    '../verify_p3a_bounds.py': '4a90b67ddf7d77052d4caf9efafc70a3840f7192ab449a8ca2f16a366f31ee0c',
    '../verify_p4b_guards_and_L.py': 'a0f3265176a5503f6cca300822bd05ba467b790f49c38889df9dddf787d1696b'
}


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(key):
    return json.loads((HERE / key).read_bytes())


def pinned():
    pins = {}

    def check(folder, mapping):
        for rel, digest in mapping.items():
            p = (folder / rel).resolve()
            name = str(p.relative_to(ROOT))
            if name not in pins:
                pins[name] = sha(p)
            assert pins[name] == digest, (name, pins[name], digest)

    check(HERE, PINS)
    bulk, charts, curves, prior = [read(x + '_cert.json') for x in
                                    ['c1_bulk', 'c1_charts', 'c1_curves', 'c2_unified_tails']]
    check(ROOT, bulk['dependencies'])
    check(HERE, charts['dependencies_sha256'])
    check(HERE, prior['pins'])
    check(HERE, {'c1_charts_complete.py': charts['script_sha256'],
                 'c1_bulk_residual_and_area.py': bulk['source_sha256'],
                 'c1_curves_and_traces.py': curves['source_sha256'],
                 'c2_unified_design_and_tails.py': prior['source_sha256']})
    import c2_projector_and_tails as base
    check(HERE.parent, base.PINS)
    return pins, bulk, charts, curves, prior


def backend():
    try:
        import flint
    except ImportError:
        uv = Path.home() / '.cache/uv/archive-v0'
        packages = [sorted(uv.glob('*/lib/python3.13/site-packages/' + key + '.dist-info'))[0].parent
                    for key in ['python_flint-0.9.0', 'numpy-2.5.5']]
        exe = Path.home() / '.local/share/uv/python/cpython-3.13-macos-aarch64-none/bin/python3.13'
        os.execve(exe, [str(exe), '-B', str(Path(__file__).resolve()), *sys.argv[1:]],
                  dict(os.environ, PYTHONPATH=os.pathsep.join(map(str, packages))))
    assert flint.__version__ == '0.9.0'
    flint.ctx.prec = 224
    flint.ctx.threads = 1


backend()
import flint
import numpy as np
from flint import arb as R, arb_mat as M, fmpz_mat as Z, acb as C, arb_poly as P
import c2_unified_design_and_tails as trial
import c1_bulk_residual_and_area as bulk_math
import c1_curves_and_traces as curve_math
trial.exact_setup()
base = trial.base
upper, norm, eye, scale = base.upper, base.norm, base.eye, base.scale
pi, alpha = base.PI, base.A


def log(*args):
    print(f'{time.monotonic()-START:.2f}', *args, flush=True)


def interval(pair):
    a, b = map(R, pair)
    assert a <= b or a.overlaps(b)
    return a.union(b)


def endpoints(x, bits=180):
    def tick(z):
        return int((z * 2**bits).upper().ceil().unique_fmpz())
    lo, hi = -tick(-x), tick(x)
    assert R((lo, -bits)) <= x.lower() and R((hi, -bits)) >= x.upper()
    return dict(lower=lo, upper=hi, exponent=-bits)


def unpack(a):
    n, size = a['n'], a['signed_bytes']
    raw = zlib.decompress(base64.b64decode(a['lower_triangle_le_zlib_base64'], validate=True))
    assert len(raw) == n*(n+1)*size//2
    vals = [[0]*n for _ in range(n)]
    pos = 0
    for i in range(n):
        for j in range(i+1):
            vals[i][j] = vals[j][i] = int.from_bytes(raw[pos:pos+size], 'little', signed=True)
            pos += size
    return Z(vals)


def conditions(bulk, charts, curves, prior):
    assert all(d['bits'] == 224 for d in (bulk, charts, curves, prior))
    assert curves['status'] == charts['status'] == '[PROVED]'
    assert bulk['replacement_status'].startswith('[PROVED]')
    assert bulk['P7A']['guard_change'] == ['2e-10', '8e-9']
    assert bulk['P7A']['rank'] == N and bulk['P7A']['bits'] == 180
    assert not charts['repricing_required']
    count = 0
    for comp in charts['comparison'].values():
        assert comp['strict']
        def flat(v):
            return v if isinstance(v, list) else [v]
        for x, y in zip(flat(comp['upper']), flat(comp['assumed']), strict=True):
            assert R(x) < R(y)
            count += 1
    assert count == 32
    assert prior['transfer'] == trial.transfer()
    for key,val in prior['design']['max_entry'].items():
        if key.startswith('bubble_'):
            assert R(val)<R('1e-4')
        elif key.startswith('field_'):
            assert R(val)<R('.321')
    assert max(map(R, prior['coefficients']['cartesian_row_sums'])) < 1
    assert R(curves['trace_limits']['ell'][0]) < R('1e-12')
    assert R(bulk['faces']['F1']['upper']['W']) < R('1.006')
    assert prior['edge']['columns'] == prior['tail']['columns'] == N
    assert prior['edge']['status'] == '[PROVED]' and prior['edge']['volume'] is False
    assert prior['tail']['U'] == 32 and prior['tail']['status'].startswith('[PROVED]')
    proj = prior['foundations']['projector']
    assert proj['stieltjes_order'] == 198 and R(proj['stieltjes_defect']) < R('9.64e-44')
    assert proj['input_dimension'] == N and proj['repeats'] == 7 and proj['scalars'] == 6
    assert R(proj['discarded_85_upper']) < R('5.983e-15')
    assert prior['foundations']['geometry']['status'] == '[PROVED]'
    assert prior['foundations']['geometry']['boxes'] == 3961
    inp = proj['input_gram_block']
    block = scale(unpack(inp['matrix']), -inp['matrix']['exponent'])
    assert block.ncols() == 113
    defect = base.sym_upper(block-eye(113)) + R(inp['spectral_error'])
    assert defect < R('3.211e-14') and R(proj['gram_defect']) < R('3.211e-14')
    assert bulk['coning']['degree'] == 1 and R(bulk['coning']['ball_radius']) > R('1e-7')
    assert R(bulk['combined']['Kelvin_margin'][0]) > R('.017937')
    assert R(bulk['combined']['abs_v12_minus_one'][1]) < R('6.735e-14')
    assert R(bulk['combined']['eta_JK'][1]) < R('5.92003e-12')
    assert R(prior['transfer']['cp']) < R('.398428')
    assert R(prior['transfer']['scale']) < R('1.07645')
    assert R(prior['transfer']['ctr']) < R('8.034e-9')
    assert R(prior['edge']['norm_upper']) < R('.010904')
    assert R(prior['tail']['strong_upper']) < R('.000716')
    assert R(prior['tail']['volume_upper']) < R('4.58e-26')
    joint = prior['tail']['joint']
    assert R(joint['material_norm_upper']) < R('50.354') and joint['spectral_error'] == 0
    assert joint['matrix']['n'] == N and joint['matrix']['exponent'] == -155
    return defect


def partition(bulk, charts, curves):
    # Restricted P10-A cells, using P10-B's orientation on the excised arcs.
    result = {}
    r = R(-32).exp()
    for f in (0, 1):
        face = f'F{1+f}'
        record = bulk['faces'][face]
        assert record['primary_boxes'] == sum(record['by_zone'].values())
        assert record['by_zone']['-1'] == 3
        assert record['full_boxes'] == 2*record['primary_boxes']
        assert record['planar_P9A'] == curves['areas'][face+'_planar']
        fan = interval(record['planar'])
        green = interval(record['planar_P9A'])
        assert fan.contains(green)
        lower = R(0)
        upper0 = R(0)
        for label, m in zip([['rotated A', 'U', 'A'], ['D', 'A', 'U']][f], [1, 2, 2]):
            t = charts['caps'][face+' '+label]
            assert t['status'] == '[PROVED]' and t['orientation'] == 1-2*f
            deep = t['deep']
            assert R(deep['P_inverse_perturbation']) < R('.001')
            assert R(deep['d_over_r']) < R('1.001')
            assert R(deep['abs_det_lower']) > R('.97')
            # |det P| <= 1, by orthogonal projection of the tangent plane.
            lower += m * R('.97')
            upper0 += m * R('1.001')**2
        assert r*R('1.001') < R('1e-5')
        removed = lower.union(upper0)*alpha*r**2/2
        finite = green - removed
        assert finite > 0 and (fan-removed).contains(finite)
        result[face] = dict(by_zone=record['by_zone'], half_cells=record['primary_boxes'],
                            full_cells=record['full_boxes'], terminal_restrictions=3,
                            removed=endpoints(removed), planar_finite=endpoints(finite),
                            independent_planar_finite=endpoints(fan-removed),
                            green_inclusion=True, reflected_sector_multiplicity=[1,2,2])
    return result


def scalar(z, f, v, tail, edge, transfer, bulk, direct=None):
    gain = (1-R('3.211e-14')).rsqrt()
    z_disjoint = gain*norm([z, R(tail['joint']['material_norm_upper'])])
    Z0 = z_disjoint if direct is None else direct.min(z_disjoint)
    F = gain*norm([f, R(tail['strong_upper'])])
    V = gain*(v+R(tail['volume_upper']))
    G = norm([gain*R(edge['norm_upper']), V])
    F1 = F+R(transfer['ctr'])*Z0
    Z1 = R(transfer['scale'])*Z0
    assert 1+R(transfer['cp'])**2 < R('1.07645')**2
    zstar, hstar = Z1+26*F1, G+R('42.2')*F1
    beta, bh = (R(bulk['P7A']['after'][k][1]) for k in ('beta','b_har'))
    assert beta < R('.170473') and bh < R('85.6852')
    q = norm([beta, hstar])
    assert q < 1
    t = norm([bh,zstar])/(1-q)
    ml = norm([26+R('42.2')*t, t])
    eta = R(bulk['combined']['eta_JK'][1])
    criterion, radius = 2*ml**2*1629*eta, 2*ml*eta
    assert criterion < 1 and radius < R('1e-7')
    margin = R(bulk['combined']['Kelvin_margin'][0])-R('30.30')*radius
    assert margin > R('.017906')
    bounds = dict(Z_fin=z, F_fin=f, v_fin=v, gain=gain, Z_disjoint=z_disjoint, Z=Z0,
                  F=F, V=V, G=G, F_prime=F1, Z_prime=Z1, z_star=zstar, h_star=hstar,
                  beta=beta, b_har=bh, q=q, t=t, M_L=ml, eta=eta,
                  twice_M2_L_eta=criterion, twice_M_eta=radius)
    return dict(upper={k:upper(val) for k,val in bounds.items()},
                L=1629, margin_lower=base.lower(margin))


def spectral(gram, bits, price, error=0, defect=0):
    """Validate strict positivity against the scalar lower enclosure of Gin.

    The Cholesky proposal is rounded to a dyadic change of basis. Positivity
    of the Arb congruence proves its rank and positivity of the input at once.
    """
    assert gram.nrows() == gram.ncols() == N and gram == gram.transpose()
    assert error >= 0 and 0 <= defect < 1
    threshold = price**2*(1-defect)-error
    assert threshold > 0
    g = scale(gram, bits)
    target = eye(N)*threshold - g
    if threshold>R(10)**100:
        target=target*(1/threshold)
    # Only used as a proposal. No assertion about the floating point library.
    a = np.array([[float(y.mid()) for y in x] for x in target.tolist()])
    L = np.linalg.cholesky(a)
    proposal = M(np.linalg.inv(L).tolist())
    verified = proposal*target*proposal.transpose()
    assert base.sym_upper(verified-eye(N)) < R('1e-8')
    # Store the acceptance threshold so replay is independent of proposals.
    return dict(norm_upper=upper(price), generalized=bool(defect),
                congruence_distance_from_identity_upper='1e-8',
                gershgorin_lower='.99999999')


def affine_rows(z, prior):
    _, jets, slopes, _ = trial.tips(z)
    q = base.dyadic(z['trace'][:4])
    X = q.tolist()
    A = M([[0]*N, X[0], X[1]])
    U = M([X[2]]*3) * R(3).rsqrt()
    cyc = M([[0,0,1], [1,0,0], [0,1,0]])
    movements = [[cyc*A, U, A], [M(3,N), A, U]]
    rows = [X[3]]
    for f in range(2):
        for i in range(3):
            F, _, rays, velocity = jets[f,i]
            if (f,i)==(1,1):
                rays = rays[::-1]
            tangent = M([(F*M([v]).transpose()).entries()[:2] for v in rays])
            B = tangent.inv()*M([(v*slopes).entries() for v in velocity])
            assert norm(B.entries()) < R(prior['coefficients']['affine'][3*f+i])
            # Duplicating an orthogonally reflected row leaves its Gram unchanged.
            rows += ((F*movements[f][i]).tolist()+[row[k*N:(k+1)*N]
                      for row in B.tolist() for k in range(3)])*(1+int(i>0))
    assert len(rows) == 91
    X = M(rows)
    Q = base.fixed_mat(X.mid(), 188)
    rho = norm([(x-y).abs_upper() for x,y in zip(X.entries(), scale(Q,188).entries())])
    assert rho < R('1e-50')
    err = (2*norm(X.entries())+rho)*rho
    assert err < R('1e-48')
    gram = Q.transpose()*Q
    assert gram[355,79] == sum(Q[i,355]*Q[i,79] for i in range(91))
    packed = b''.join(int(q).to_bytes(24,'little',signed=True) for q in Q.entries())
    return gram, dict(status='[PROVED]', signed_bits=192, scale_exponent=-188,
                      rows=91, pressure_count=1, factor_sha256=hashlib.sha256(packed).hexdigest(),
                      gram_spectral_error_upper='1e-48', frobenius_upper=upper(norm(X.entries())))


def cone_volume(charts):
    """Operator error for dropping just the signed F1 cone volume integral."""
    d, e = R(2).rsqrt(), R(6).rsqrt()
    b, a = M([[d,e]]), M([[0,-2*e]])
    links = [M([[0,0,d,e],[0,0,-d,e],[d,-d,0,0],[e,e,0,R(2)/3]]),
             -b.transpose()*a-a.transpose()*b]
    rows = [(M([[0,0,0,2*e]]),)*2, (b,-a), (M([[1,0,0,0]]),M([[0,0,d,e]]))]
    for i, (r,s) in enumerate(rows):
        l = links[int(i==1)]
        I = eye(l.nrows())
        Q = (l-I)*(l+I*(R(1)/3))*(R(3)/4)
        # P4-A exact spectral projection. A single incidence entails both
        # sides. In the resonant channel the two output rows sum to zero.
        assert base.sym_upper((l+I)*Q) < R('1e-62')
        assert base.sym_upper((r+s)*Q) < R('1e-62')
        assert norm((r*Q).entries() + [R('1e-20')]) < R('.500001')
    ksq = R(0)
    step = R(1)/64
    for j in range(14*64):
        k = (j*step).union((j+1)*step)
        z = C(R('1.5'), k)
        c = (alpha*z).cos()
        # abs(sin(x+iy)) <= cosh(y). Use the common nonresonant
        # denominator AFTER summing orthogonal input projections.
        resonance = R('.500001')*(alpha*k/2).cosh()/abs((alpha*z/2).cos())
        others = 2*(alpha*k).cosh()/(abs(c-1).min(abs(c+R(1)/3)))
        h = (resonance**2+others**2).sqrt()
        ell = 2*R('1e-12')*(alpha*k).cosh()/abs(c+1).min(abs(c-1)).min(abs(c+R(1)/3))
        ksq += step*((h+ell)/abs(z))**2/(1+k*k)**R('1.5')
    amplitude = (ksq.abs_upper()/pi).sqrt()*R('1.000000000001')
    assert amplitude < R('1.16')
    assert all(R(c['first_order']['P_inverse_perturbation']) < R('.287')
               for c in charts['caps'].values())
    # Positive spatial moment, on a superset of the actual integration range.
    def moment(lo,hi):
        a = R(7)/2
        # q(s)=s^4(35-84s+70s^2-20s^3) increasing on [0,1].
        step = (hi-lo)/4096
        result = (a*lo).exp()/a
        prev = (a*hi).exp()
        for n in range(1,4097):
            s = R(n)/4096
            y = (a*(hi-n*step)).exp()
            result += (prev-y)*s**4*(35+s*(-84+s*(70-20*s)))/a
            prev = y
        return result
    mid, deep = moment(R(-14), R('-3.6')), moment(R('.01').log(), R('.03').log())
    cost = 12*5*alpha*R('1.006')*R('1.287')**2*amplitude*norm([mid,deep])
    assert cost < R('5.4e-5')
    return dict(status='[PROVED]', pointwise_amplitude=upper(amplitude),
                mid_moment=upper(mid), deep_moment=upper(deep), upper=upper(cost))


def indices(n):
    return [(k-j, j) for k in range(n+1) for j in range(k+1)]


def pentagon():
    r = 1/(2*(pi/5).sin())
    return [(r*(2*pi*j/5).cos(), r*(2*pi*j/5).sin()) for j in range(5)]


def reference(x,y):
    vertices = pentagon()
    local = []
    for j,(u,v) in enumerate(vertices):
        a,b = vertices[(j+1)%5]
        local.append(((a-u)*(x-u)+(b-v)*(y-v),(a-u)*(y-v)-(b-v)*(x-u)))
    d = [v/(2*pi/5).sin() for _,v in local]
    b = [d[(i+1)%5]*d[(i+2)%5]*d[(i+3)%5] for i in range(5)]
    W = [z/sum(b) for z in b]
    H = [w*d[j-1] for j,w in enumerate(W)]
    return local,d,W,H


def edges(f):
    g = curve_math
    result = {}
    # The signed half-edge variable is zero on the mirror. Shift the
    # expansion center a little into its positive branch.
    for k in (['48','24'] if f else ['48','12']):
        c,h = R('.001') if k=='12' else R('.5'), R(1)/16
        m, = list(g.candidates(k,c,h,54))
        assert all(j == 8 for _,j in m[-2])
        for name in (['a','b','2'] if k=='48' else [k]):
            q = g.proj(name,m[0])[:2]
            result[name] = (c,h,[(P(y.p.coeffs()), y.e) for y in q])
    return result


def plane_geometry(f,x,y,bank,complex_box):
    S = flint.acb_series if complex_box else flint.arb_series
    g = curve_math
    V = base.points()[f]
    X = S([x,0,0,0,1])
    Y = S([y,0,0,0,0,1])
    p = pentagon()
    local,d,W,H = reference(X,Y)
    assert all(z[0].real > 0 for z in d)
    r = []
    for a,b in p:
        w = (X-a)**2+(Y-b)**2
        assert w[0].real > R('.5')
        r.append(w.sqrt())
    pos = [sum(t*v[l] for t,v in zip(W,V)) for l in (0,1)]
    for j,name in enumerate([['a','b','12','b','a'],['24','2','8','2','24']][f]):
        if name=='8':
            continue
        k = (j+1)%5
        a0,b0 = p[j]
        a1,b1 = p[k]
        t = R('.5')+((a1-a0)*X+(b1-b0)*Y)/(r[j]+r[k])**2
        a = 1-2*t if name=='12' else 1-t if (name=='b')^(j>2) else t
        c,h,models = bank[name]
        z = (a-c)/h
        assert abs(z[0]) < R('.70'), (f,j,z[0])
        for l,(poly,err) in enumerate(models):
            # Evaluate the 3-jet by local Taylor shift. The germ is bounded
            # on the unit disk, so degree j costs err/(1-.70)^j.
            terms = []
            pol = poly
            for i in range(4):
                e = g.sym(err/R('.30')**i)
                v = flint.acb_poly(pol)(z[0]) if complex_box else pol(z[0])
                terms.append(v+(C(e,e) if complex_box else e))
                pol = pol.derivative()*(R(1)/(i+1))
            h0 = z-z[0]
            u = terms[0]+h0*(terms[1]+h0*(terms[2]+h0*terms[3]))
            if j>2 and l==1:
                u = -u
            pos[l] += H[j]*(u-((1-t)*V[j][l]+t*V[k][l]))/(t*(1-t))
    return pos


def physical_pullback(pos):
    # ordinary derivatives in both bases
    x,y = (a-a[0] for a in pos)
    x[0] = y[0] = R(0)
    pairs = indices(3)
    c = [math.factorial(i)*math.factorial(j) for i,j in pairs]
    columns = [x**i*y**j for i,j in pairs]
    P0 = M([[q[4*i+5*j]*a/b for q,b in zip(columns,c)] for (i,j),a in zip(pairs,c)])
    return P0.inv()


def model_surface(f,mid,radius):
    g,b = curve_math,bulk_math
    g.deg(30)
    A, err = b.basejet(f,-1,8,*mid,radius,28)
    terms = {}
    for i,j in indices(3)[1:]:
        D = b.scale(b.derivative(A,i,j),1/radius**(i+j))
        # Cauchy on the disk of the two complex tangent coordinates.
        e = err*math.factorial(i+j)*(4/radius)**(i+j)
        terms[i,j] = (D,e)
    return mid,radius,terms


def height_at(model,pos,complex_box):
    mid,radius,terms = model
    x,y = [(p[0]-m)/radius for p,m in zip(pos,mid)]
    a = abs(x)+abs(y)
    assert a < R('.5'),a
    vals = {}
    for key,(D,err) in terms.items():
        if complex_box:
            z = sum(sum(abs(u) for u in row)*a**i for i,row in enumerate(D) if i)
            h = curve_math.sym(z+err)
            vals[key] = C(D[0][0]+h,h)
        else:
            # Homogeneous Horner evaluation.
            v = R(0)
            for k,row in enumerate(D):
                v += sum(q*x**(k-j)*y**j for j,q in enumerate(row))
            vals[key] = v+curve_math.sym(err)
    return vals


def strong_matrix(T):
    """Three rows acting on the 30 ordinary Cartesian jet components."""
    # First order dual numbers with slots 1,2. Discard the spurious x*x
    # term in slot two by using degrees 2 and 3 instead.
    S = flint.arb_series
    def dual(i,j):
        return S([T[i,j],0,T[i+1,j],T[i,j+1]])
    p = [dual(1,0),dual(0,1)]
    H = [[dual(2-i-j,i+j) for j in range(2)] for i in range(2)]
    w = (1+p[0]**2+p[1]**2).rsqrt()
    a = [[int(i==j)*w-p[i]*p[j]*w**3 for j in range(2)] for i in range(2)]
    hp = [base.dot(row,p) for row in H]
    b = [3*w**5*base.dot(hp,p)*p[j]-w**3*(2*hp[j]+(H[0][0]+H[1][1])*p[j]) for j in range(2)]
    C0 = [S([0]) for _ in range(30)]
    for c,pc in enumerate([*p,-1]):
        for j in range(2):
            C0[10*c+1+j] += pc*b[j]
            for i in range(2):
                C0[10*c+3+i+j] += pc*a[i][j]
                if c<2:
                    C0[10*c+1+j] += 2*H[c][i]*a[i][j]
    rows = [[z[0] for z in C0]]
    for j in range(2):
        row = [z[2+j] for z in C0]
        for c in range(3):
            for k,(a,b) in enumerate(indices(2)):
                row[10*c+k+1+a+b+j] += C0[10*c+k][0]
        rows.append(row)
    return M(rows)


def core_setup(f):
    b = edges(f)
    curve_math.deg(16)
    pos = plane_geometry(f,R(0),R(0),b,False)
    center = [v[0].mid() for v in pos]
    model = model_surface(f,center,R('.025'))
    log('center',f,list(map(float,center)))
    curve_math.deg(16)
    for i in range(7,17):
        r = R((1,-i))
        try:
            x = R(0,r)
            p = plane_geometry(f,C(x,x),C(x,x),b,True)
            # Tighten the hull around the exact value and first two
            # differentials by integrating along the straight radial path.
            for v,w in zip(p,pos):
                for j,m,n,l in [(8,12,13,3),(9,13,14,2),(10,14,15,3),
                               (4,8,9,2),(5,9,10,2),(0,4,5,1)]:
                    a = curve_math.sym(l*r*(abs(v[m])+abs(v[n])))
                    v[j] = C(w[j]+a,a)
            jac = ((p[0][4]*p[1][5]-p[1][4]*p[0][5])*(2*f-1))
            assert jac.real > R('.05') and abs(jac) < 1,jac
            assert all(abs(v[j])<2 for v in p for j in [4,5])
            assert all(abs(v[0]-m)<R('.01') for v,m in zip(p,center))
            assert all(norm([y-a for y,a in zip(center,z)]) > R('.20') for z in base.points()[f])
            height = height_at(model,p,True)
            assert max(abs(height[t]) for t in [(1,0),(0,1)]) < R('.25')
            assert max(map(abs,height.values())) < R('100')
            log('core',f,i,float(r),jac)
            return b,model,r
        except AssertionError as e:
            log('retry',f,i,str(e)[:95])
    raise ArithmeticError('core disk')


ORDER = 20
POW = indices(ORDER)
K = len(POW)
UNIT = R(1)/128
TILE = R(1)/2048
BAND = R(1)/20


def axes():
    g = curve_math
    chord = g.sub(g.U,g.A)
    u = base.unit(base.add(base.unit(chord),[1,0,0]))
    return {'12':[[0,0,1]],
            '48':(eye(3)-2*M([u]).transpose()*M([u])).tolist()[1:],
            '24':[base.unit(base.cross([1,0,0],g.sub(g.A,g.D)))]}


def recurrence(z):
    # Monomials in x/UNIT and y/UNIT. Absolute column sums on the
    # larger complex disk majorize the full, untruncated recurrence.
    position = {t:j for j,t in enumerate(POW)}
    empty = [[] for _ in POW]
    q = [[[R(int(i+j==0))] for i,j in POW], empty]
    prev = [empty,empty]
    record = [[[v] for v, in q[0]], [[] for _ in POW]]
    vals, old = [[R(1)],[]], [[],[]]
    peak = R(1)
    for j in range(1,47):
        new, bounds = [], []
        for l in (0,1):
            A = base.dyadic(z[f'poly_{j}_{l}'])
            a,b = q[l],q[1-l]
            rows = []
            for t,(u,v) in enumerate(POW):
                x = base.mul(UNIT,a[position[u-1,v]]) if u else [R(0)]*len(a[0])
                y = base.mul(UNIT,b[position[u,v-1]]) if v else [R(0)]*len(b[0])
                rows.append(x+y+a[t]+prev[l][t])
            new.append((M(rows)*A).tolist())
            for r, additions in zip(record[l],new[-1]):
                r.extend(additions)
            h = base.mul(BAND,vals[l]+vals[1-l])+vals[l]+old[l]
            absolute = M([[abs(v) for v in r] for r in A.tolist()])
            bounds.append((M([h])*absolute).entries())
            peak = max(peak,max(v.upper() for v in bounds[-1]))
        prev,q = q,new
        old,vals = vals,bounds
    assert peak < 10**7
    return record, peak


def regular_coefficients(z,f,record,peak):
    """Taylor factor of all material components in the common monomial chart."""
    S = flint.arb_series
    n = ORDER+1
    curve_math.deg(n*n)
    x = S([0]*n+[UNIT])
    y = S([0]*(n+1)+[UNIT])
    local,d,W,H = reference(x,y)
    a = R(0,BAND)
    _,dd,ww,hh = reference(C(a,a),C(a,a))
    assert all(abs(t)<3 for t in [*ww,*hh])
    assert all(abs(t)<1 for t in dd)
    off = [n*i+(n+1)*j for i,j in POW]
    def extract(v):
        return [v[k] for k in off]
    parity = [[0,1,f][c] for c in range(3)]
    ans = []
    prod = math.prod(d)
    pressure = base.dyadic(z['trace'][:4])
    tr = pressure.tolist()
    A = M([[0]*N,tr[0],tr[1]])
    U = M([tr[2]]*3)*R(3).rsqrt()
    F = M(curve_math.faces[f])
    cyc = M([[0,0,1],[1,0,0],[0,1,0]])
    par = M([[1,0,0],[0,-1,0],[0,0,(-1)**f]])
    motion = [F*e for e in ([cyc*A,U,A] if not f else [M(3,N),A,U])]
    motion += [par*motion[2],par*motion[1]]
    patterns = [extract(t) for t in W]
    coeffs = [t.tolist() for t in motion]
    vecs = axes()
    for j,name in enumerate([['a','b','12','b','a'],['24','2','8','2','24']][f]):
        if name == '8':
            continue
        key = '48' if name in ('a','b','2') else name
        direction = M(curve_math.frames[name])
        if j>2:
            direction = par*direction
        stride = 2 if name=='12' else 1
        t,s = local[j]
        sign = (-1)**int((name=='b')^(j>2))
        for k in range(0,25,stride):
            step = ((t-R('.5'))*(pi*k*sign))
            u = H[j]*(-pi*k*s).exp()*(step.sin() if k%2 else step.cos())
            patterns.append(extract(u))
            ids = [a[k//stride] for a in z['ids_'+key]]
            coeffs.append((direction*M(vecs[key]).transpose()*base.dyadic(z['trace'][ids])).tolist())
    # Trig absolute majorant on the disk: distance to a side line
    # exceeds the imaginary perturbation in its longitudinal variable.
    assert base.norm([R(2)*BAND,R(2)*BAND]) < R('.6')
    assert max(norm(r) for t in coeffs for r in t) < 6
    assert len(patterns) < 200 and norm(tr[3]) < 3
    for c,l in enumerate(parity):
        count = [36,30,576-24*f][c]
        poly = M([r[:count] for r in record[l]])*base.dyadic(z[f'field_{f}_{c}'][:count])
        D = M([[prod[a-b] if a>=b else R(0) for b in off] for a in off])
        # Product of two admissible exponents cannot carry through ORDER.
        Q = D*poly + M(patterns).transpose()*M([t[c] for t in coeffs])
        ans.extend(Q.tolist())
    coeff = M(ans+[tr[3]])
    # Prior certified total Hilbert row sums of each polynomial coefficient file < 1.
    assert peak + 3*200*6 < 10**7
    assert norm([e.abs_upper() for e in coeff.entries()]) < 100
    fixed = base.fixed_mat(coeff.mid(),184)
    error = norm([x.abs_upper() for x in (coeff-scale(fixed,184)).entries()])
    assert error < R('1e-44'),error
    curve_math.deg(16)
    return fixed


def profile_model():
    g = curve_math
    m, = list(g.candidates('48',R('.6957'),R(1)/32,44))
    assert all(j==8 for _,j in m[-2])
    x,y,z = g.proj('b',m[0])
    delta = z-g.base('b',x,y,(-1,8),None,False)[0]
    assert delta.ub() < R('1e-16')
    assert abs(x.p[1]) > R('.014') and abs(x.p[0]-R('-.03887')) < R('.0001')
    assert sum(i*abs(v) for i,v in enumerate(x.p.coeffs()) if i>1)+4*x.e < R('.0001')
    return [(P(v.p.coeffs()),v.e) for v in (x,delta)]


def profile_jet(model,u):
    x,e = model[0]
    t = ((u-x[0])/x[1]).mid()
    dx = x.derivative()
    for _ in range(4):
        t = (t+(u-x(t))/dx(t)).mid()
    assert abs(t) < R('.49')
    r = (abs(x(t)-u)+e)/R('.013')
    assert r < R('1e-20')
    t += curve_math.sym(r)
    def jet(p,err):
        row = []
        for i in range(4):
            row.append(p(t)+curve_math.sym(err*2**i))
            p = p.derivative()*(R(1)/(i+1))
        return flint.arb_series(row)
    curve_math.deg(4)
    a,b = [jet(*v) for v in model]
    a[0] = R(0)
    y = b(a.reversion())
    curve_math.deg(16)
    return [y[i]*math.factorial(i) for i in range(1,4)]


def sup_map(pos):
    """Bound inverse jet transport using divided-power triangular substitution."""
    # Split off the nonzero 2x2 linear inverse first, avoiding a
    # dependency blowup on cubic symmetric power matrices.
    a,b = pos
    det = a[4]*b[5]-a[5]*b[4]
    assert det.abs_lower()>R('.05')
    i0 = [b[5]/det,-b[4]/det]
    i1 = [-a[5]/det,a[4]/det]
    # Each physical partial is a combination of the two reference derivatives.
    J = max(sum(abs(t) for t in row).abs_upper() for row in [i0,i1])
    H = max((2*(abs(a[j])+abs(b[j]))).abs_upper() for j in (8,9,10))
    T = max((6*(abs(a[j])+abs(b[j]))).abs_upper() for j in (12,13,14,15))
    def transport(v):
        p = J*v[1]
        h = J**2*(v[2]+p*H)
        t = J**3*(v[3]+3*h*H+p*T)
        return [v[0],p,h,t]
    return transport


def tail_bounds(half):
    # For derivative j each homogeneous shell k consists of k+1 terms.
    # k^j bounds the falling factorial. All later ratios are <= 2*half/BAND.
    k = ORDER+1
    return [10**7*(k+1)*k**j*(half/BAND)**k/half**j/(1-2*half/BAND)
            for j in range(4)]


def core_bounds(f,bank,surface,r,order):
    curve_math.deg(16)
    u = R(0,r)
    a = plane_geometry(f,C(u,u),C(u,u),bank,True)
    v = plane_geometry(f,R(0),R(0),bank,False)
    for p,q in zip(a,v):
        for j,m,n,l in [(8,12,13,3),(9,13,14,2),(10,14,15,3),
                        (4,8,9,2),(5,9,10,2),(0,4,5,1)]:
            z = curve_math.sym(l*r*(abs(p[m])+abs(p[n])))
            p[j] = C(q[j]+z,z)
    if not f:
        assert abs(a[0][0]-R('-.03887')) < R('.005')
        # F1 b-profile disk of radius .006 around -.03887.
        assert R('1e-16')*6/R('.001')**3 < R('1e-6')
    else:
        assert a[0][0].real > R('.08') and abs(a[1][0]) < R('.05')
    assert r < BAND and R(2)*r < R('.025')
    # Operator on a unit Euclidean input. Uniform Cauchy bounds
    # for full analytic trial on BAND, incl. pressure and all mixed jets.
    transport = sup_map(a)
    V = transport([10**7*math.factorial(j)/(BAND-r)**j for j in range(4)])
    # Material rows, strong rows and integrated volume, on the bidisk.
    Zmax = 300*max(V)
    Fmax = 10**10*max(V)
    volmax = 24*V[0]
    area = 4*TILE**2
    ratio = TILE/r
    assert ratio <= R('.125')
    error = 4*area*ratio**(2*order)/(1-ratio)**2
    # The product bound is for the operator of a bilinear form itself.
    quadrature = [error*30*Zmax**2,error*3*Fmax**2,error*volmax,error]
    assert max(quadrature) < R('1e-20'),quadrature
    # On the real polygon use the measured interval upper on the point
    # pullback at each node for the Taylor truncation instead.
    return quadrature


def monomial_rows(x,y):
    def axis(t):
        return [[math.prod(range(n-j+1,n+1))*(t/UNIT)**(n-j)/UNIT**j if n>=j else R(0)
                 for n in range(ORDER+1)] for j in range(4)]
    a,b = axis(x),axis(y)
    return M([[a[i][h]*b[j][k] for h,k in POW] for i,j in indices(3)])


def node(f,bank,surface,profile,x,y,w):
    p = plane_geometry(f,x,y,bank,False)
    J = (p[0][4]*p[1][5]-p[0][5]*p[1][4])*(2*f-1)
    assert J > R('.1') and J < R('.4')
    T = height_at(surface,p,False)
    if not f:
        for i,e in enumerate(profile_jet(profile,p[0][0]),1):
            T[i,0] += e
    H = physical_pullback(p)
    F = strong_matrix(T)
    V = H*monomial_rows(x,y)
    d = R('.14')
    area = w*J
    W = [(area*math.comb(i+j,j)*d**(2*(i+j)-5)).sqrt() for i,j in indices(3)]
    Z0 = [[a*t for t in r] for a,r in zip(W,V.tolist())]
    raw = F.tolist()
    F0 = []
    for c in range(3):
        A = M([q[c*10:c*10+10] for q in raw])
        F0.append((A*V).tolist())
    F0 = [[a*t for t in r+s+u+[R(-int(not f and not j))]]
          for j,(a,r,s,u) in enumerate(zip([(area/d).sqrt()]+[(area*d).sqrt()]*2,*F0))]
    vol = [[R(12)*area*t*z for t in (-T[1,0],-T[0,1],1)
            for z in V.tolist()[0]]+[R(0)]] if f==0 else []
    # A bound for the discarded tail through 3 on this single node.
    E = tail_bounds(TILE)
    eta = max(E)
    assert base.sym_upper(H)<1000 and base.sym_upper(F)<10
    assert max(W) < 200*area.sqrt()
    return Z0,F0,vol,area,eta


def dyadic_factor(rows):
    raw = bytearray()
    errors = R(0)
    for row in rows:
        for v in row:
            y = base.fixed(v.mid(),160)
            raw.extend(y.to_bytes(24,'little',signed=True))
            errors += v.rad()**2
    return bytes(raw),errors


def gram_from_bytes(block, ncol):
    raw = memoryview(block)
    assert len(raw)%(24*ncol) == 0
    return Z(len(raw)//(24*ncol),ncol,
             [int.from_bytes(raw[i:i+24],'little',signed=True) for i in range(0,len(raw),24)])


def core_task(job):
    flint.ctx.threads = 1
    curve_math.deg(16)
    f,row = job
    bank,surface,profile,n = core_data[f]
    rule = bulk_math.gauss(n)
    a,wa = rule[row]
    area = R(0)
    zs,fs,vs = [],[],[]
    for b,wb in rule:
        z,h,v,s,e = node(f,bank,surface,profile,TILE*a,TILE*(b+1)/2,TILE**2*wa*wb)
        zs.extend(z)
        fs.extend(h)
        vs.extend(v)
        area += s
        assert e < R('1.1e-20')
    zm,ze = dyadic_factor(zs)
    fm,fe = dyadic_factor(fs)
    vm,ve = dyadic_factor(vs)
    return zm,fm,vm,curve_math.compress([ze,fe,ve,area])


def contract(records,coeff):
    zz = Z(K,K)
    ff = Z(3*K+1,3*K+1)
    vv = Z(1,3*K+1)
    err = [R(0)]*4
    nodes = 0
    for z,f,v,data in records:
        for i,h in enumerate(curve_math.decompress(data)):
            err[i] += h
        X = gram_from_bytes(z,K)
        Y = gram_from_bytes(f,3*K+1)
        assert X.nrows()*3 == Y.nrows()*10
        nodes += X.nrows()//10
        zz += X.transpose()*X
        ff += Y.transpose()*Y
        if v:
            V = gram_from_bytes(v,3*K+1)
            vv += Z([[1]*V.nrows()])*V
    cz = coeff.tolist()
    mats = [Z(cz[i*K:(i+1)*K]) for i in range(3)]
    Zfin = sum((c.transpose()*zz*c for c in mats), Z(N,N))
    Ffin = coeff.transpose()*ff*coeff
    Vfin = vv*coeff
    assert Zfin == Zfin.transpose() and Ffin == Ffin.transpose()
    # Frobenius residual on weighted operators, BEFORE taking products.
    # Taylor remainder acts on the full unit input, not on individual entries.
    ez,ef,ev,area = err
    eta = R('1.1e-20')
    def packing(e,rows,cols,s):
        mid = (e.abs_upper().sqrt()+R(rows*cols).sqrt()*R((1,-160)))*100
        return mid+s*R('1e-44')
    sz = (R(sum(int(zz[i,i]) for i in range(K)))*R((1,-320))).sqrt()
    sf = (R(sum(int(ff[i,i]) for i in range(3*K+1)))*R((1,-320))).sqrt()
    dz = packing(ez,10*nodes,K,sz) + 200*1000*eta*(30*area).sqrt()
    df = packing(ef,3*nodes,3*K+1,sf) + 3*10*1000*eta*(3*area).sqrt()
    dv = R(nodes).sqrt()*packing(ev,nodes,3*K+1,R(1))+24*area*eta
    assert norm(scale(vv,160).entries())<1
    def cost(G,d):
        trace = R(sum(int(G[i,i]) for i in range(N)))*R((1,-688))
        return (2*trace.sqrt()+d)*d
    return (Zfin,Ffin,Vfin),[cost(Zfin,dz),cost(Ffin,df),dv,area],nodes


def core_grams(inputs,workers):
    global core_data
    bulk_math.setup(*inputs)
    core_data = []
    quadrature = []
    n = 36
    with np.load(trial.DESIGN,allow_pickle=False) as z:
        rec,peak = recurrence(z)
        coeffs = [regular_coefficients(z,f,rec,peak) for f in (0,1)]
    for f in (0,1):
        bank,surface,r = core_setup(f)
        profile = profile_model() if f==0 else None
        quadrature.append(core_bounds(f,bank,surface,r,n))
        core_data.append((bank,surface,profile,n))
    jobs = [(f,j) for f in range(2) for j in range(n)]
    log('integrating',2*n*n,'sites')
    results = []
    # No threaded kernel is active while the GL workers are running.
    flint.ctx.threads = 1
    with get_context('fork').Pool(workers) as pool:
        parts = pool.map(core_task,jobs,chunksize=1)
    flint.ctx.threads = workers
    for f in (0,1):
        grams,err,count = contract(parts[f*n:(f+1)*n],coeffs[f])
        assert count==n*n
        inflation = [e+t for e,t in zip(err[:3],quadrature[f][:3])]
        log('contract',f,[float(e) for e in inflation])
        results.append((grams,inflation,dict(
            face=f+1, order=n, sites=count, analytic_integral_error=[upper(v) for v in quadrature[f]],
            reflected_planar=endpoints(err[3]+curve_math.sym(quadrature[f][3])),
            spectral_error=[upper(v) for v in inflation])))
    z,f,v = [a+b for a,b in zip(results[0][0],results[1][0])]
    ez,ef,ev = [a+b for a,b in zip(results[0][1],results[1][1])]
    trZ,trF = [(R(sum(int(g[i,i]) for i in range(N)))*R((1,-688))).sqrt() for g in [z,f]]
    v0 = norm(scale(v,344).entries())+ev
    log('core traces and signed-row norm',trZ,trF,v0)
    assert trZ < 1 and trF < R('1e-4') and v0 < R('1e-4')
    report = dict(status='[PROVED] central reference squares only', cells=[r[2] for r in results],
                  area_scale='reflection included', half_width='1/2048', polynomial_degree=ORDER,
                  material=spectral(z,688,R('.020'),ez,R('3.211e-14')),
                  strong=spectral(f,688,R('2.1e-8'),ef,R('3.211e-14')),
                  volume_integral_norm_upper=upper(v0),
                  scalar_target_subtracted=False)
    return report,z,ez,f,ef,v,ev


def edge_sample(job):
    """Taylor enclosure at one interior sample, including the welded shift."""
    flint.ctx.threads = 1
    k, j = job
    t = R(j)/64
    h = R((1,-30))
    g = curve_math
    shift = R(1)/4 if not j else R(0)
    m, = list(g.candidates(k,t+h*shift,h,16))
    answers = []
    for name in (['12'] if k=='12' else ['a','b']):
        v = g.proj(name,m[0])[:2]
        answers.append([[P(y.p.coeffs())(-shift)+g.sym(y.e), (P(y.p.coeffs()).derivative()(-shift)+g.sym(2*y.e))/h] for y in v])
    return g.compress(answers)


def quotient_bounds(prior,workers):
    """Separate a constant correction and bound both errors by Taylor on short arcs."""
    # Fractions j/64, full edge, except that 12 uses the positive half only.
    geom = prior['foundations']['geometry']
    assert R(geom['curve_guard']['scaled_curve_derivatives'][0]) < R('.072')
    jobs = [('48',j) for j in range(1,64)] + [('12',j) for j in range(0,64,2)]
    with get_context('fork').Pool(workers) as pool:
        data = {p:curve_math.decompress(y) for p,y in zip(jobs,pool.map(edge_sample,jobs))}
    pts = base.points()[0]
    offset,err = [],[]
    def length(row):
        return norm([v.abs_upper() for v in row])
    for i in range(3):
        a,b = pts[i:i+2]
        start,end = (1,63) if i<2 else (1,32)
        def sample(j):
            k,ix = ('48',j if i==0 else 64-j) if i<2 else ('12',64-2*j)
            rec = data[k,ix][int(i==1)]
            t = R(j)/64
            q = [(u-((1-t)*x+t*y))/(t*(1-t)) for (u,_),x,y in zip(rec,a,b)]
            dp = [r*[1,-1,-2][i]-(y-x) for (_,r),x,y in zip(rec,a,b)]
            return q,dp
        qmid = [r.mid() for r in sample(32)[0]]
        offset.append(qmid)
        peak = [R(0),R(0)]
        for j in range(start,end+1):
            q,dp = sample(j)
            t = R(j)/64
            step = R(1)/128
            # L = dQ/d(logit t). On a regular panel, solve the two
            # linear bounds for the oscillation of Q and L simultaneously.
            L = [x-(1-2*t)*y for x,y in zip(dp,q)]
            dv = R('.072')*step*(t.min(1-t)-step)**R('-.36')
            D = (t.min(1-t)-step)*(1-t.min(1-t)+step)
            cap = length(L)+dv+2*step*length(q)
            if j not in [1,63]:
                assert D>step
                cap /= 1-step/D
                eps = length([x-y for x,y in zip(q,qmid)])+step/D*cap
            else:
                # Endpoint track in distance l. Integrate the curvature
                # envelope from l=1/64 as far as zero or 1.5/64.
                if j==63:
                    dp=base.mul(-1,dp)
                dt = R(1)/64
                dmax = dt+step
                oscillation = R('.072')*dt**R('.64')/R('.64') + R('1e-7')
                # Y' - chord, divided by 1-l after averaging on [0,l].
                eps = (length([x-y for x,y in zip(dp,qmid)])+oscillation+
                       dmax*length(qmid))/(1-dmax)
                cap = (R('.072')*dmax**R('.64')/R('1.64')+R('1e-7')
                       +dmax/(1-dmax)*(length(dp)+oscillation))
            peak = [max(p,v.abs_upper()) for p,v in zip(peak,[eps,cap])]
        err.append(peak)
        log('quotient',i,list(map(float,peak)))
    return offset+[[a,-b] for a,b in offset[1:][::-1]],err+err[1:][::-1]


def mulpoly(A,B):
    D = {}
    for (i,j),x in A.items():
        for (k,l),y in B.items():
            D[i+k,j+l] = D.get((i+k,j+l),R(0))+x*y
    return D


def p_add(*terms):
    D = {}
    for p in terms:
        for k,v in p.items():
            D[k] = D.get(k,R(0))+v
    return D


def p_scale(a,p):
    return {k:a*v for k,v in p.items()}


def p_der(p,k):
    return {(a-1+k,b-k):[a,b][k]*v for (a,b),v in p.items() if [a,b][k]}


def weights():
    sin = (2*pi/5).sin()
    verts = pentagon()
    d = []
    for (x,y),(a,b) in zip(verts,verts[1:]+verts[:1]):
        d.append({(0,0):(x*b-y*a)/sin,(1,0):(y-b)/sin,(0,1):(a-x)/sin})
    B = [mulpoly(mulpoly(d[(i+1)%5],d[(i+2)%5]),d[(i+3)%5]) for i in range(5)]
    D = p_add(*B)
    H = [mulpoly(b,d[j-1]) for j,b in enumerate(B)]
    return d,B,H,D


def jacobian_moments(data,mean,n=96):
    offset,err = data
    d,B,H,D = weights()
    D2 = mulpoly(D,D)
    def derivative(u,k):
        return p_add(mulpoly(D,p_der(u,k)),p_scale(-1,mulpoly(u,p_der(D,k))))
    pts=base.points()[0]
    V = [p_add(*[p_scale(v[l],b) for v,b in zip(pts,B)],
               *[p_scale(v[l],b) for v,b in zip(offset,H)]) for l in range(2)]
    a,b,c,e = [derivative(u,k) for u in V for k in range(2)]
    det = p_add(mulpoly(b,c),p_scale(-1,mulpoly(a,e)),p_scale(-mean,mulpoly(D2,D2)))
    hs = [[derivative(h,k) for k in range(2)] for h in H]
    verts=pentagon()
    peaks=[R(0),R(0)]
    moment=R(0)
    count=0
    h=R(1)/(2*n)
    for j in range(n):
        y=(2*j+1)*h+R(0,h)
        yp=[y**i for i in range(13)]
        for l in range(-n,n):
            x=(2*l+1)*h+R(0,h)
            xp=[x**i for i in range(13)]
            def at(p):
                return sum(v*xp[u]*yp[w] for (u,w),v in p.items())
            ds=[at(r) for r in d]
            if any(t < 0 for t in ds):
                continue
            ds=[v.nonnegative_part().abs_upper() for v in ds]
            D0=at(D).lower()
            assert D0>1
            den=D0**2
            def l2(row):
                return norm([at(v).abs_upper() for v in row])/den
            rad=[norm([(x-u).abs_lower(),(y-v).abs_lower()]) for u,v in verts]
            delta=R(0)
            for i,(E,L) in enumerate(err):
                G=ds[(i+2)%5]*ds[(i+3)%5]/D0
                for term,r in [(ds[i-1],rad[i]),(ds[(i+1)%5],rad[(i+1)%5])]:
                    lim=1/(2*pi/5).sin()
                    G *= (term/r).min(lim) if r>0 else lim
                delta += E*l2(hs[i])+L*G
            dev = at(det).abs_upper()/den**2+delta*(l2([a,b,c,e])+delta/2)
            peak=dev.abs_upper()
            count+=1
            moment+=peak**2
            peaks=[max(u,t.upper()) for u,t in zip(peaks,[delta,peak])]
    sigma=(2*moment).sqrt()/n
    Jmax=mean+peaks[1]
    log('J statistics',count,*map(float,[*peaks,sigma,Jmax]))
    return Jmax,sigma,dict(boxes=count,grid=n,derivative_error=upper(peaks[0]),
                           J_upper=upper(Jmax),J_L2_deviation=upper(sigma),
                           quotient_error=[[upper(s) for s in row] for row in err])


def polynomial_moments(z):
    """Integrate unfitted monomials exactly by Green before the congruences."""
    d,_,_,_ = weights()
    D={(0,0):R(1)}
    for f in d:
        D=mulpoly(D,f)
    # Degree 102 on each affine side, including the ten distance factors.
    pts=pentagon()
    mon={k:R(0) for k in indices(102) if k[1]%2==0}
    gauss=bulk_math.gauss(52)
    for (x,y),(u,v) in zip(pts,pts[1:]+pts[:1]):
        W=(x*v-y*u)/2
        def powers(a):
            t=[R(1)]
            for _ in range(102):
                t.append(t[-1]*a)
            return t
        A = M([[w*W*r for r in powers(((1-t)*x+(1+t)*u)/2)] for t,w in gauss])
        B = M([powers(((1-t)*y+(1+t)*v)/2)[::2] for t,w in gauss])
        G = A.transpose()*B
        for i,j in mon:
            mon[i,j]+=G[i,j//2]/(i+j+2)
    def moment(p,d):
        return {k:sum(v*mon.get((k[0]+a,k[1]+b),R(0)) for (a,b),v in p.items())
                for k in indices(d)}
    single=moment(D,46)
    pair=moment(mulpoly(D,D),92)
    # Change of basis in the two reflection parities.
    pairs=indices(46)
    pos={k:i for i,k in enumerate(pairs)}
    q=[[[R(int(i+j==0))] for i,j in pairs],[[] for _ in pairs]]
    prev=[[[] for _ in pairs] for _ in range(2)]
    record=[[r.copy() for r in block] for block in q]
    for k in range(1,47):
        new=[]
        for l in range(2):
            a,b=q[l],q[1-l]
            rows=[]
            for i,j in pairs:
                u=pos[i,j]
                x=a[pos[i-1,j]] if i else [R(0)]*len(a[0])
                y=b[pos[i,j-1]] if j else [R(0)]*len(b[0])
                rows.append(x+y+a[u]+prev[l][u])
            val=(M(rows)*base.dyadic(z[f'poly_{k}_{l}'])).tolist()
            new.append(val)
            for v,r in zip(val,record[l]):
                r.extend(v)
        prev,q=q,new
    result=[]
    for c,degree in enumerate([10,10,46]):
        idx=[u for u in indices(degree) if u[1]%2==c%2]
        m=len(idx)
        A=M([record[c%2][pos[u]][:m] for u in idx])
        B=M([[pair[i+a,j+b] for i,j in idx] for a,b in idx])
        C=base.dyadic(z[f'field_0_{c}'][:m])
        Q=A.transpose()*B*A
        S=C*C.transpose()
        tr=sum(u*v for u,v in zip(Q.entries(),S.entries()))
        row=M([[single[k] for k in idx]])*A*C
        assert tr>0
        result.append((row,tr))
        log('polynomial',c,float(tr.sqrt()))
    return result


def fan_row(job):
    flint.ctx.threads=1
    n,j=job
    gauss=bulk_math.gauss(n)
    (a,b),(u,v)=pentagon()[:2]
    t,w=gauss[j]
    r=(1+t)/2
    step=(a*v-b*u)*w*r/4
    rows=[]
    for s,h in gauss:
        x=r*((1-s)*a+(1+s)*u)/2
        y=r*((1-s)*b+(1+s)*v)/2
        local,d,W,H=reference(x,y)
        root=(step*h).sqrt()
        row=[root]
        for i,(t,q) in enumerate(local):
            row.append(root*W[i])
            A=C(-pi*q,pi*(t-R('.5'))).exp()
            power=C(root*H[i])
            for k in range(25):
                row.append(power.imag if k%2 else power.real)
                power*=A
        rows.append(row)
    return dyadic_factor(rows)[0],curve_math.compress([sum(v.rad()**2 for row in rows for v in row)])


def smooth_moments(z,workers):
    """Trig/vertex row integrals and trace bounds using rotational symmetry."""
    n=96
    lam=R('.9')
    amp=(lam.exp()-1)/2
    radius=1+amp
    assert R('1.894')-R('.383')*radius**2>R('.7')
    assert (1+radius)/(2*pi/5).sin()<3
    # Positive GL in one variable at a time. Bound either angle parity
    # by exp(pi*k*(imaginary extent + outward overshoot)).
    one=R(200)*(24*pi*amp).exp()
    quad=40*one**2/((2*n*lam).exp()*(1-(-lam).exp()))
    assert quad<R('1e-19'),quad
    with get_context('fork').Pool(workers) as pool:
        parts=pool.map(fan_row,[(n,j) for j in range(n)])
    flint.ctx.threads=workers
    X=gram_from_bytes(b''.join(x for x,y in parts),131)
    trace=R(sum(int(t)**2 for t in X.entries()))*R((1,-320))
    err=sum(curve_math.decompress(y)[0] for x,y in parts).abs_upper().sqrt()+n*R(131).sqrt()*R((1,-160))
    cost=quad+5*err*(2*trace.sqrt()+err)
    assert cost < R('1e-18')
    raw=(X.transpose()*X).tolist()
    perms=[[0]+[1+(j+26*i)%130 for j in range(130)] for i in range(5)]
    G=scale(Z([[sum(raw[p[a]][p[b]] for p in perms) for b in range(131)] for a in range(131)]),320)
    I=G.tolist()[0]
    tr=base.dyadic(z['trace'][:4]).tolist()
    F=M(curve_math.faces[0])
    A=M([[0]*N,tr[0],tr[1]])
    V=[F*M([tr[1],[0]*N,tr[0]]),F*M([tr[2]]*3)*R(3).rsqrt(),F*A]
    par=M([[1,0,0],[0,-1,0],[0,0,1]])
    V += [par*V[2],par*V[1]]
    vectors=[M(3,N)]
    for i,name in enumerate(['a','b','12','b','a']):
        vectors.append(V[i])
        key='12' if i==2 else '48'
        direct=M(curve_math.frames[name])*M(axes()[key]).transpose()
        if i>2:
            direct=par*direct
        for j in range(25):
            if i==2 and j%2:
                vectors.append(M(3,N))
            else:
                idx=z['ids_'+key][:,j//2 if i==2 else j]
                vec=direct*base.dyadic(z['trace'][idx])
                vectors.append(-vec if j%2 and ((name=='b')^(i>2)) else vec)
    result=[]
    rows=[h.tolist() for h in vectors]
    for c in range(3):
        B=M([q[c] for q in rows])
        S=B*B.transpose()
        trace=sum(x*y for x,y in zip(S.entries(),G.entries()))
        row=M([I])*B
        assert sum(norm(v) for v in B.tolist()) < 1000
        result.append((row,trace+10**6*cost,1000*cost))
    log('smooth',[(float(norm([v.abs_upper() for v in b.entries()])),float(t.sqrt())) for b,t,u in result])
    return result,dict(fan_order=n,sites=n**2,rotations=5,entry_error=upper(cost))


def radial_metric(z):
    # R(v)^t R(v) e^(2v) / 4, where t=exp(v)/2.
    order=74
    rule=bulk_math.gauss(order)
    lam=R('.95')
    assert (lam.cosh()-1)/8 < R('.061') and lam.sinh()/8 < R('.14')
    err=R(10)**(-58)+128*R(10)**10/((2*order*lam).exp()*(1-(-lam).exp()))
    assert err < R('1e-46')
    parts=[]
    radii=R(0)
    for j in range(128):
        factors=[]
        for a,w in rule:
            x=(a-1-2*j)/8
            factors.append(base.mul(x.exp()*(w/32).sqrt(),trial.radial_point(x).tolist()[0]))
        raw,h=dyadic_factor(factors)
        parts.append(raw)
        radii+=h
    W=gram_from_bytes(b''.join(parts),76)
    S=scale(W.transpose()*W,320)
    assert max(S[i,i].upper() for i in range(76)) < 1
    ep=radii.abs_upper().sqrt()+R(W.nrows()*76).sqrt()*R((1,-160))
    err+=(20+ep)*ep
    C=base.dyadic(z['radial'])
    assert max(map(abs,C.entries())) < 3*10**7
    delta=err*76*75*(3*10**7)**2
    log('polar covariance error',delta)
    return C.transpose()*S*C+eye(75)*delta,dict(order=order,panels=128,error=upper(delta))


def polar_volume(z,area,Jmax):
    K,details=radial_metric(z)
    def tr(C):
        return sum(x*y for x,y in zip(K.entries(),(C*C.transpose()).entries()))
    def columns(i,l):
        edge=(i-l)%5
        key='12' if edge==2 else '48'
        side=l^int((edge in [1,3])^(edge>2))
        n=13 if key=='12' else 25
        for j in z['ids_'+key]:
            yield base.dyadic(z['trace'][j[n+75*side:n+75*side+75]])
    # Each frame vector is a unit vector. Use the triangle inequality
    # between the polarized traces and the zero-boundary Legendre terms.
    U=z['field_0_2'][576:]
    cost=R(0)
    phi=3*pi/10
    for i in range(3):
        m=20 if i else 10
        step=1 if i else 2
        A=U[:75*m].reshape(75,m,N)
        U=U[75*m:]
        zero=Z(75,N)
        prev=[M(zero),M(zero)]
        s=R(0)
        for l in range(0,22,step):
            B=base.dyadic(A[:,l//step,:]) if l<20 else M(zero)
            s += 2*phi/(2*l+1)*tr(B-prev[l%2])
            prev[l%2]=B
        assert s>0
        trace=sum((tr(b)*2*phi/3).sqrt() for k in range(2) for b in columns(i,k))
        cost+=(s.sqrt()+R('1.006')*trace)**2*(1+int(i>0))
    assert len(U)==0
    out=12*(area*Jmax*cost).sqrt()
    log('polar volume upper',out)
    return out,details


def packet_volume(z,Jmax):
    # Positive harmonic extension on the infinite sector. Integrate
    # against exp(mv) before the angular integral (m < pi / alpha).
    m=R('1.4')
    sig=R('.23')
    t=base.speed_bounds()
    assert t['12'] < R('.60') and t['48'] < R('.60')
    assert t['12'] > R('.48') and t['48'] > R('.48')
    assert m*alpha<pi
    k=R('1.25')*((2*pi/5).sin()/alpha.sin())
    # A maps unit rays to lengths in [.48,.60] with angle alpha.
    # Use the triangle inequality on the two coordinates as a safe bound.
    expv=R('.5')*R('1.25')/(3*pi/10).cos()
    sig0=(2*pi).sqrt()*sig*((m+R('1.5'))**2*sig**2/2).exp()
    weights=[sig0*(-(m+R('1.5'))*(R('3.2')+j*R('.155'))).exp() for j in range(119)]
    cost=R(0)
    for key,mult in [('12',1),('48',4)]:
        for row in z['ids_'+key]:
            for v in row[-238:].reshape(2,119):
                cost+=mult*base.dot(weights,trial.row_norms(z['trace'][v]))
    out=12*R('1.006')*Jmax*k*expv**(2-m)*(m*alpha/2).tan()/m*cost
    assert out < R('1e-3')
    return out


def bubble_volume(z,Jmax):
    total=R(0)
    for i,mult in enumerate([1,2,2]):
        coeff=trial.row_norms(z[f'bubble_0_{i}'])
        n=len(coeff)//51
        assert 51*n==len(coeff)
        for j in range(51):
            weight=(R('-1.5')*(R('.2')+j*R('.195'))).exp()
            total+=2*mult*weight*sum(coeff[n*j:n*j+n])
    return 12*Jmax*total*(3*pi/5)*R('.015')**2/30


def volume(prior,bulk,charts,curves,workers):
    area=interval(curves['areas']['F1_planar'])
    ref=5/(4*(pi/5).tan())
    J0=area/ref
    data=quotient_bounds(prior,workers)
    Jmax,sigma,det=jacobian_moments(data,J0)
    assert Jmax<R('.5')
    with np.load(trial.DESIGN,allow_pickle=False) as z:
        trig,fan=smooth_moments(z,workers)
        poly=polynomial_moments(z)
        bubbles=bubble_volume(z,Jmax)
        packets=packet_volume(z,Jmax)
        polar,radial=polar_volume(z,area,Jmax)
    cone=cone_volume(charts)
    F1=bulk['faces']['F1']
    p2=(1+R(F1['upper']['W']))*(interval(F1['A'])-area)
    def l2(X,j):
        x,t,*err=X[j]
        if j==2:
            a=norm(x.entries())-sum(err)
            assert a>0
            t-=a**2/ref
        assert t>0
        return t.sqrt()
    x,y,t=[l2(poly,i)+l2(trig,i) for i in range(3)]
    planar=12*(Jmax*p2).sqrt()*norm([x,y])
    vertical=12*sigma*t
    row=(poly[2][0]+trig[2][0])*(12*J0)
    row[0,355]-=1
    Q=base.fixed_mat(row.mid(),188)
    packing=norm([u.abs_upper() for u in (row-scale(Q,188)).entries()])+12*J0*trig[2][2]
    residual=norm(scale(Q,188).entries())
    # Here the smooth part used the entire reference polygon. Restrict
    # it back to the complement by the verified terminal displacement.
    omitted=R('1e-24')
    v=residual+packing+vertical+planar+polar+bubbles+packets+R(cone['upper'])+omitted
    log('volume',*[float(u) for u in (residual,vertical,planar,polar,bubbles,packets,v)])
    flint.ctx.threads=1
    assert v<R('.145')
    return dict(status='[PROVED] upper bound on the finite signed F1 row',
                jacobian=det,fan=fan,radial=radial,cone=cone,polar=upper(polar),
                bubbles=upper(bubbles),packets=upper(packets),smooth_row_exponent=-188,
                smooth_row=[int(q) for q in Q.entries()],target_index=355,
                smooth_row_norm=upper(residual),rounding_and_model_error=upper(packing),
                smooth_planar=upper(planar),smooth_jacobian_variation=upper(vertical),
                smooth_subcap_excision=upper(omitted),norm_upper=upper(v))


def remainder(bulk,charts,curves,prior):
    """Global majorant on the part without a resolved matrix calculation.

    None of these large estimates uses the measured fine-grid quantities.
    The inequalities are documented separately in the calculation report.
    """
    d=R('1e-14')
    t=R('1e-20')
    assert R('.97')*R('.999')/R('1.001')**2*R(-32).exp() > d
    assert all(R(r['first_order']['P_inverse_perturbation']) < R('.287')
               for r in charts['caps'].values())
    assert all(R(x)<2 for key in ('B','ell') for x in curves['trace_limits'][key])
    assert max(R(x) for row in prior['foundations']['geometry']['velocity_error'] for x in row)<R('.03')
    assert sum(interval(f['planar']) for f in bulk['faces'].values())<1
    assert all(R(f['upper']['p'])<R('.18') and R(f['upper']['d^.36_Hess'])<R('.23')
               and R(f['upper']['d^1.36_D3'])<R('.11') for f in bulk['faces'].values())
    # Global reference and inverse derivative bounds, prior Cartesian jet
    # estimates with room for the new bubbles and 797 coordinate synthesis.
    assert 5*(100+R('.06')*(202+5))<10**5 and d/10**5>t
    geom=prior['foundations']['geometry']
    assert geom['sigma_min_lower']=='.01'
    c=R(100)
    D2=R('1e27')*t**R('-.36')
    D3=D2/t
    m=[R('1e73')*max(1,(t**(R('1.64')-j)).upper()) for j in range(4)]
    X=m[0]
    P1=c*m[1]
    P2=c**2*(m[2]+D2*P1)
    P3=c**3*(m[3]+3*D2*P2+D3*P1)
    z=norm([(X+100)/d**R('2.5'),(P1+100)/d**R('1.5'),P2/d.sqrt(),P3])
    # P4-A C1,C2 product estimates, pressure once on F1.
    H=R('.23')/d**R('.36')
    T=R('.11')/d**R('1.36')
    f=((5*H*P1+2*P2+3)/d.sqrt()
       +(5*T+22*H**2)*P1+8*H*P2+2*P3)
    # Full cone extension, including both masks and both recovery terms.
    assert R(3).log()>1
    q=max(sum(abs(a)*math.prod(range(k-j+1,k+1)) for k,a in
              enumerate([0,0,0,0,35,-84,70,-20]) if k>=j) for j in range(4))
    lift=R('4.657')*R('9.614')
    sector=2*25*q*(R('21.113274')+2*25*2*lift)
    cone=10**4*R('3.242')*sector
    # Weighted C2 and C1 bounds also apply to the zero-affine cone.
    assert 10*(2+8*R('.23')+5*R('.11')+22*R('.23')**2)<100
    z+=cone
    f+=100*cone
    log('complement upper estimates',float(z),float(f))
    return z,f,dict(status='[PROVED] coarse majorant on remaining finite region',
                    d_lower='1e-14',reference_tip_distance_lower='1e-20',
                    physical_global_derivative_upper=[upper(x) for x in (X,P1,P2,P3)],
                    cone_upper=upper(cone),Z_upper=upper(z),F_upper=upper(f))


def gram_id(gram):
    digest=hashlib.sha256()
    for i in range(N):
        digest.update(b''.join(int(gram[i,j]).to_bytes(96,'little',signed=True)
                               for j in range(i+1)))
    return digest.hexdigest()


def combined(bulk,prior,volume,ze,fe):
    transfer=prior['transfer']
    tail=prior['tail']
    edge=prior['edge']
    v=R(volume['norm_upper'])
    gain=(1-R('3.211e-14')).rsqrt()
    Zfin=norm([ze,R('6.625')])
    Ffin=norm([fe,R('2.1e-8')])
    direct=norm([gain*ze,R('50.5')])
    separate=gain*norm([Zfin,R(tail['joint']['material_norm_upper'])])
    Z0=direct.min(separate)
    F=gain*norm([Ffin,R(tail['strong_upper'])])
    V=gain*(v+R(tail['volume_upper']))
    G=norm([gain*R(edge['norm_upper']),V])
    fp=F+R(transfer['ctr'])*Z0
    zp=R(transfer['scale'])*Z0
    zs=zp+26*fp
    hs=G+R('42.2')*fp
    q=norm([R(bulk['P7A']['after']['beta'][1]),hs])
    bounds=dict(Z_fin=Zfin,F_fin=Ffin,v_fin=v,Z_direct=direct,Z_disjoint=separate,Z=Z0,
                F=F,V=V,G=G,F_prime=fp,Z_prime=zp,z_star=zs,h_star=hs,q=q)
    result=dict(upper={k:upper(x) for k,x in bounds.items()},transfer=transfer,
                beta_upper=bulk['P7A']['after']['beta'][1],b_har_upper=bulk['P7A']['after']['b_har'][1],
                L_upper=1629,edge_upper=edge['norm_upper'],strong_tail_upper=tail['strong_upper'],
                volume_tail_upper=tail['volume_upper'],criterion='q < 1',
                q_test=bool(q<1),t=None,M_L=None,twice_M2_L_eta=None,twice_M_eta=None)
    if q<1:
        result.update(scalar(Zfin,Ffin,v,tail,edge,transfer,bulk,direct))
    return result


def build(workers):
    pins,bulk,charts,curves,prior=pinned()
    defect=conditions(bulk,charts,curves,prior)
    assert defect<R('3.211e-14')
    space=partition(bulk,charts,curves)
    with np.load(trial.DESIGN,allow_pickle=False) as z:
        assert trial.validated_design(z)==prior['design']
        fixed,affine=affine_rows(z,prior)
    inputs=base.driver_data()
    bulk_math.setup(*inputs)
    log('checked pins and affine rows')
    vol=volume(prior,bulk,charts,curves,workers)
    partial,mat,ez,force,ef,_,_=core_grams(inputs,workers)
    assert flint.ctx.prec==224
    flint.ctx.threads=workers
    tail=unpack(prior['tail']['joint']['matrix'])
    def test(matrix,bits,price,error=0):
        return spectral(matrix,bits,R(price),error,R('3.211e-14'))
    partial['tail_only']=test(tail,155,'50.354')
    partial['material_integer_sha256']=gram_id(mat)
    partial['strong_integer_sha256']=gram_id(force)
    subtotal=mat+fixed*2**312
    joint=subtotal+tail*2**533
    ez+=R('1e-48')
    partial['including_affine']=test(subtotal,688,'6.625',ez)
    partial['including_affine_and_tail']=test(joint,688,'50.5',ez)
    partial['disjoint_crosscheck_upper']=upper(norm([R('6.625'),R('50.354')]))
    log('certified central congruences')
    ze,fe,rest=remainder(bulk,charts,curves,prior)
    result=combined(bulk,prior,vol,ze,fe)
    # Include the full remainder as a scalar Loewner debit, in the
    # generalized tests as well as in the separate Pythagorean bound.
    for key,A,u,err in [('Z_fin',subtotal,ze,ez),('Z_direct',joint,ze,ez),('F_fin',force,fe,ef)]:
        result[key+'_matrix_check']=test(A,688,result['upper'][key]*(1+2**-40),err+u**2)
    result['matrix_check_price_extra_binary_factor']='1+2^-40'
    budgets={}
    for h in ['.00065','.0015','.003']:
        budgets[h]=scalar(R(38),R(h),R(vol['norm_upper']),prior['tail'],prior['edge'],
                          prior['transfer'],bulk)
        budgets[h]['premises']={'Z_fin':'38','F_fin':h}
        budgets[h]['status']='[CONDITIONAL]'
    budgets['brief']=scalar(R(38),R('.00065'),R('.00061'),prior['tail'],prior['edge'],
                           prior['transfer'],bulk)
    budgets['brief']['premises']=dict(Z_fin='38',F_fin='.00065',v_fin='.00061')
    budgets['brief']['status']='[CONDITIONAL]'
    margin=R(bulk['combined']['Kelvin_margin'][0])-R('30.30')*R('1e-6')
    assert margin>R('.017906')
    status='[PROVED]' if result['q_test'] else '[OPEN]'
    return dict(status=status,reason='The upper bound for q exceeds one' if not result['q_test'] else '',
                source_sha256=sha(Path(__file__)),pins=pins,bits=224,signed_bits=192,
                flint=flint.__version__,partition=space,Gin_defect=upper(defect),
                affine=affine,central_squares=partial,complement=rest,volume=vol,
                combined=result,conditional_budgets=budgets,eta_JK=bulk['combined']['eta_JK'],
                embeddedness=dict(status='[PROVED] on the indicated ball',degree=1,
                                   radius='1e-6',curved_margin_lower=base.lower(margin)),
                Goal_A=status,Newton_Kantorovich=status)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=12,choices=range(1,19))
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    cert=build(args.workers)
    data=(json.dumps(cert,sort_keys=True,ensure_ascii=True,indent=2,allow_nan=False)+'\n').encode()
    if args.verify:
        if data!=OUT.read_bytes():
            raise ArithmeticError('certificate mismatch')
        log('byte-identical replay',sha(OUT))
    else:
        OUT.write_bytes(data)
        log('wrote',OUT.name,sha(OUT))
    scale_rss=2**20 if sys.platform=='darwin' else 1024
    peaks=[resource.getrusage(w).ru_maxrss/scale_rss for w in (resource.RUSAGE_SELF,resource.RUSAGE_CHILDREN)]
    log('peak RSS in MiB, parent and child high-water statistics',*peaks)
    log('Goal A',cert['Goal_A'])
    if not cert['combined']['q_test']:
        print('Upper bound does not prove q < 1. No unconditional inverse or Newton conclusion.',file=sys.stderr)
        return 2
    return 0


if __name__=='__main__':
    sys.exit(main())
