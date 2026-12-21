"""P4-C. Implicit geometric center, with a QD numerical realization.

The exact definition uses real arithmetic, the common-knot locked series,
and the continuous branch of each implicit root. See the companion report.
All heights use one discrepancy, never fits to its derivatives. Array inputs
for bulk diagnostics are binary64. Use height_mp for incidence checks.
"""
import math
import numpy as np
import mpmath as mp
import proto_conforming_center as pc

S = pc.S
ORD = [(k-j, j) for k in range(4) for j in range(k+1)]
FAC = np.array([math.factorial(i)*math.factorial(j) for i, j in ORD])
EYE = np.eye(10)


def mul(x, y):
    """Bivariate divided-power jets, stored in ordinary monomial order."""
    return np.array([sum(x[ORD.index((a,b))]*y[ORD.index((i-a,j-b))]
                         for a in range(i+1) for b in range(j+1)) for i,j in ORD])


def step(t):
    # P'=2772 t^5(1-t)^5. Reflect before Horner to avoid loss near 1.
    a = t[0]
    z = np.clip(np.minimum(a, 1-a), 0, .5)
    r = 1-z
    p = z**6*(462+z*(-1980+z*(3465+z*(-3080+z*(1386-252*z)))))
    h = t.copy()
    h[0] = 0
    q = mul(h,h)
    d = np.where(a < .5, 1, -1)
    f = (2772*(z*r)**5*h + 6930*d*(z*r)**4*(1-2*z)*q
         + 2310*(z*r)**3*(4*(1-2*z)**2-2*z*r)*mul(h,q))
    f[0] = np.where(a < .5, p, 1-p)
    return f


def cone(u, v, a, b):
    # Only needed where |u-a| < 2e-5. The two reflected supports are
    # disjoint there unless b=0, in which case use one even cone.
    x = u-a
    y = v-np.copysign(b,v)
    e = EYE[:,0,None]
    d = np.sign(x)
    ramp = step((e*(abs(x)-1e-5)+EYE[:,1,None]*d)/1e-5)
    # Compute the ratio only on its transition. This avoids inf*0 in jets
    # when an interior point lies extremely close to an end line.
    outer = abs(y)>=8*abs(x)
    mid = (abs(y)>4*abs(x)) & ~outer
    out = np.broadcast_to(e,ramp.shape).copy()
    out[:,outer] = ramp[:,outer]
    if not mid.any():
        return out
    x,y = x[mid],y[mid]
    rat = np.zeros_like(ramp[:,mid])
    for i in range(4):
        rat[ORD.index((i,0))] = (-1)**i*y/x**(i+1)
        if i<3:
            rat[ORD.index((i,1))] = (-1)**i/x**(i+1)
    out[:,mid] = e-mul(e-ramp[:,mid],step((mul(rat,rat)-16*e)/48))
    return out


def axial_jet(u,width):
    """First four derivatives including order zero, inside the axial mask."""
    t = u/width
    q = 1-t**4
    return np.array([q**6,-24*t**3*q**5/width,
                     (-72*t**2*q+480*t**6)*q**4/width**2,
                     (-144*t*q**5+4320*t**5*q**4-7680*t**9*q**3)/width**3])


class SmoothCenter(pc.ConformingCenter):
    def _build_knot_aligned_phi_panels(self, **kwargs):
        # Parent initialization still supplies seeds for Newton, not values.
        pass

    def branches(self, f):
        if f:
            return [('2',0.,self.u21_f,self.v22_f,self.v21_f)]
        return [('1a',self.u10_f,self.u11_f,0.,self.v11_f),
                ('1b',self.u11_f,self.u12_f,self.v11_f,self.v12_f)]

    def profiles(self, f, u):
        u = np.asarray(u,float)
        out = np.zeros((len(u),4))
        for mode,a,b,_,_ in self.branches(f):
            ix = (a<u)&(u<b)
            if ix.any():
                q,indices = np.unique(u[ix],return_inverse=True)
                out[ix] = self._solve_e48_by_u_jet(mode,q)[indices]
        return out

    def eval_phi1_jet(self, u_arr, exact_solve=True):
        return self.profiles(0,u_arr)

    def eval_phi2_48_jet(self, u_arr, exact_solve=True):
        return self.profiles(1,u_arr)

    def delta(self,f,u,v):
        u,v = np.asarray(u,float),np.asarray(v,float)
        phi = self.profiles(f,u)
        h = np.zeros((10,len(u)))
        h[[0,1,3,6]] = phi.T/np.array([1,1,2,6])[:,None]
        for _,a,b,c,d in self.branches(f):
            for s,t in [(a,c),(b,d)]:
                ix = (a<u)&(u<b)&(abs(u-s)<2e-5)
                if ix.any():
                    h[:,ix] = mul(h[:,ix],cone(u[ix],v[ix],s,t))
        if f:
            e = EYE[:,0,None]
            h = mul(h, np.sign(v)*step((e*(abs(v)-.05)+EYE[:,2,None]*np.sign(v))/.09))
            ix = (abs(u)<self.w8)&(abs(v)<self.v22_f)
            if ix.any():
                ax = self.eval_base_jet_k3_f64(1,np.zeros(ix.sum()),v[ix])[:,[0,2,5,9]]
                mask = axial_jet(u[ix],self.w8)
                term = np.array([mask[i]*ax[:,j] for i,j in ORD])/FAC[:,None]
                near = self.v22_f-abs(v[ix])<2e-5
                if near.any():
                    vv = v[ix][near]
                    flip = [ORD.index((j,i)) for i,j in ORD]
                    m = cone(vv,u[ix][near],np.copysign(self.v22_f,vv),0.)[flip]
                    term[:,near] = mul(term[:,near],m)
                h[:,ix] -= term
        return h.T

    def eval_conf_jet_k3_f64(self,face_id,u_arr,v_arr,welded=True):
        j = self.eval_base_jet_k3_f64(face_id,u_arr,v_arr)
        return j+self.delta(face_id,u_arr,v_arr)*FAC if welded else j

    def eval_delta_jet_t2d4_qd(self,face_id,u_arr,v_arr):
        # ABI padding. Only orders 0..3 are populated, sufficient for D H.
        h = np.zeros((len(u_arr),15,4))
        h[:,:10,0] = self.delta(face_id,u_arr,v_arr)
        return h


def center():
    a0,j0,f1,f2,_ = pc.P.load(40)
    a0.prepare_jet(j0,recompute_mask=7)
    c1,c2 = a0.reconstruct_poly_coeffs(S._state_of(a0),f1,f2)
    spec = [pc.B3.RectBulkFaceRingSpec(i,3,2e-4,.065,48,[13,14,15],[17,21,25],[11,13,16]) for i in range(2)]
    a = pc.R.A15RingQDSurrogate(a0.lib,pc.R.load_ring_lib(),a0.hom_bases,*spec,
                                 nu_max=7.65,k_herm=7,n_threads=8)
    return SmoothCenter(a,a0,c1,c2,j0,*pc.A1G.load_surrogate_qd4())


def smoothstep(t):
    t = min(mp.mpf(1),max(mp.mpf(0),t))
    return t**6*(462+t*(-1980+t*(3465+t*(-3080+t*(1386-252*t)))))


def cap_mask(x,y):
    if not x:
        return mp.mpf(0)
    return 1-(1-smoothstep(abs(x)*100000-1))*smoothstep(((y/x)**2-16)/48)


def _profile_mp(c, mode, us):
    """Independent MP Newton inversion from the endpoint chord. Batch K=1."""
    if not us:
        return []
    a = [mp.mpf(0),c.bk,c.ak]
    z = [c.si]*3

    def project(x):
        if mode == '2':
            return S.proj_F2_mp(x)
        return S.proj_F1_mp(S.apply_c3_mp(x) if mode=='1a' else x)

    u0,u1 = project(a)[0],project(z)[0]
    xs = [[p+(u-u0)/(u1-u0)*(q-p) for p,q in zip(a,z)] for u in us]
    unit = S.E2_U if mode=='2' else (S.apply_c3T_mp(S.E1_U) if mode=='1a' else S.E1_U)
    alpha = S.mp_vec_dot(unit,S.N2_0)/3
    for _ in range(10):
        rows = []
        for k in ['1b','1a','2']:
            f = int(k=='2')
            U,V,N = (S.E2_U,S.E2_V,S.N2_0) if f else (S.E1_U,S.E1_V,S.N1_0)
            u,v,h = zip(*[(S.proj_F2_mp(x) if f else
                           S.proj_F1_mp(S.apply_c3_mp(x) if k=='1a' else x)) for x in xs])
            H,p,q = c.ans.eval_h_vals_mp(c.ans.ctx,f,c.c_packs[f],u,v,K=1,n_threads=8)
            gs = [[r*l+s*m-n for l,m,n in zip(U,V,N)] for r,s in zip(p,q)]
            rows.append([(b-a,S.apply_c3T_mp(g) if k=='1a' else g) for a,b,g in zip(h,H,gs)])
        err = 0
        gam = []
        for i,((a,A),(b,B),(g,G)) in enumerate(zip(*rows)):
            y = [x+g*n/3 for x,n in zip(xs[i],S.N2_0)]
            gam.append(project(y))
            rhs = mp.matrix([a,b,gam[-1][0]-us[i]])
            err = max(err,mp.norm(rhs))
            J = mp.matrix([A,B,[r+alpha*t for r,t in zip(unit,G)]])
            dx = mp.lu_solve(J,rhs)
            xs[i] = [x-d for x,d in zip(xs[i],dx)]
        if err < mp.mpf('1e-52'):
            break
    else:
        raise ArithmeticError(f'e48 {mode} inverse did not converge, residual {err}')
    f = int(mode=='2')
    _,vs,hs = zip(*gam)
    h, = c.ans.eval_h_vals_mp(c.ans.ctx,f,c.c_packs[f],us,vs,K=0,n_threads=8)
    return [a-b for a,b in zip(hs,h)]


def height_mp(c,f,points):
    """Batch height from arbitrary MP points, including reflected open sides."""
    u,v = zip(*points)
    av = list(map(abs,v))
    h, = c.ans.eval_h_vals_mp(c.ans.ctx,f,c.c_packs[f],u,av,K=0,n_threads=8)
    if f:
        ix = [i for i,t in enumerate(av) if t<c.v22 and abs(u[i])<mp.mpf('.08')]
        if ix:
            ax, = c.ans.eval_h_vals_mp(c.ans.ctx,1,c.c_packs[1],[mp.mpf(0)]*len(ix),
                                       [av[i] for i in ix],K=0,n_threads=8)
            for i,y in zip(ix,ax):
                h[i] -= y*(1-(u[i]/mp.mpf('.08'))**4)**6*cap_mask(av[i]-c.v22,u[i])
    branches = [('2',0,c.u21,c.v22,c.v21)] if f else [
        ('1a',c.u10,c.u11,0,c.v11),('1b',c.u11,c.u12,c.v11,c.v12_c)]
    for mode,a,b,v0,v1 in branches:
        ix = [i for i,t in enumerate(u) if a<t<b]
        for i,y in zip(ix,_profile_mp(c,mode,[u[i] for i in ix])):
            mask = cap_mask(u[i]-a,av[i]-v0)*cap_mask(u[i]-b,av[i]-v1)
            if f:
                mask *= smoothstep((av[i]-mp.mpf('.05'))/mp.mpf('.09'))
            h[i] += mask*y
    return [a*mp.sign(t) if f else a for a,t in zip(h,v)]
