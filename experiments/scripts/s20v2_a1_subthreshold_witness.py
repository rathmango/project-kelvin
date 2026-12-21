#!/usr/bin/env python3
"""
Spec S20v2 Amendment A1 -- Gate G1: exact pre-fix witness for the sub-threshold corner basis.

This standalone script evaluates, in EXACT arithmetic on the UNMODIFIED pinned inputs

    structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json   (jet scalars)
    structures/certificates/s20v2_a15_rect48_y3reg_ltps.json        (corner-cap LTPS coefficients)

the three-sector boundary residual (incidence + two 120-degree angle rows per ray) of the literal
dyadic corner-cap series at every sub-threshold order nu <= gamma = 2.75, i.e. at

    nu2 = pi / arccos(-1/3),   nu = 2,   nu3 = 2 nu2 - 1,   nu2 + 1,

for all three vertex orbits (24k, 16i, 6d) and all four rays of the K4 cone.

Exact arithmetic model
----------------------
* Every ltps.json coefficient is a finite sum of four IEEE-754 doubles, hence an exact rational
  (`fractions.Fraction`).
* The K4 cone geometry (rays, sector frames, conormals) and the trigonometric values of the
  sub-threshold modes on the rays live in the number field K = Q(sqrt2, sqrt3):
      nu2 * theta0/2 = pi/2            -> (cos, sin) = (0, 1)
      nu3 * theta0/2 = pi - theta0/2   -> (cos, sin) = (-1/sqrt3, sqrt(2/3))
      (nu2+1) * theta0/2 = pi/2 + theta0/2 -> (cos, sin) = (-sqrt(2/3), 1/sqrt3)
  with cos(theta0/2) = 1/sqrt3, sin(theta0/2) = sqrt(2/3), theta0 = arccos(-1/3).
* The exponent nu2 enters the angle rows and the nonlinear right-hand sides only polynomially
  (through derivatives), so every residual row is an exact element of K[t] with t = nu2.
  Elements of K are stored as 4-tuples of Fractions over the Q-basis (1, sqrt2, sqrt3, sqrt6);
  a K-element is nonzero iff one of its four rational coordinates is nonzero (EXACT statement).

Residual rows (convention identical to `build_k4_harmonic_bnd_matrix_iv` in
`s20v2_gate20a2a_certify_surrogate.py`): for ray k with incident sectors (f0, f1, f2),
    row 0:  sum_f sigma_f * w_f                                (incidence)
    row 1:  (V . n_{f2}) / (tau_{f0} . n_{f2})                 (angle, projection 1)
    row 2:  (V . n_{f0}) / (tau_{f1} . n_{f0})                 (angle, projection 2)
where V = sum_f sigma_f N_f is the order-(nu-1) coefficient of the sum of the three oriented unit
normals evaluated on the displaced triple line (ray shift D = (2/3) sum_f w_f n_f).
At order nu3 the quadratic contribution of the nu2 mode, and at order nu2+1 the bilinear
contribution of the nu2 and nu = 2 modes, are included in closed form (see `quad_rhs_V`,
`bilin_rhs_V`).

Usage:
    python3 experiments/scripts/s20v2_a1_subthreshold_witness.py [--out PATH] [--no-write]

Exit code 0 iff the pre-registered G1 statement is reproduced: the nu3 incidence residual on the
16i ray 0 (edge orbit e8) is EXACTLY nonzero.
"""
from __future__ import annotations

import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[1]
SURROGATE_JSON = ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_surrogate.json"
LTPS_JSON = ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_ltps.json"
OUT_JSON = ROOT / "experiments" / "results" / "S20v2_A1_subthreshold_witness.json"

EXPECTED_SURR_SHA256 = "939d10af763d04fef49ff9c1b53ee2f033e8602c091069dff6e02dd1dc6375b4"
EXPECTED_LTPS_SHA256 = "125e3d00f9d538130d64cc82c8c6e0a91c853b086877540d34088dddf31aa2ee"

GAMMA = F(11, 4)  # Kondratiev weight exponent 2.75


# =============================================================================
# 1. Exact number field K = Q(sqrt2, sqrt3) and polynomial ring K[t]
# =============================================================================

class QS:
    """Exact element a + b*sqrt2 + c*sqrt3 + d*sqrt6 of Q(sqrt2, sqrt3) with Fraction coordinates."""
    __slots__ = ("c",)

    def __init__(self, a=0, b=0, c=0, d=0):
        self.c = (F(a), F(b), F(c), F(d))

    @staticmethod
    def coerce(x) -> "QS":
        return x if isinstance(x, QS) else QS(x)

    def __add__(self, o):
        o = QS.coerce(o)
        return QS(*(x + y for x, y in zip(self.c, o.c)))

    __radd__ = __add__

    def __neg__(self):
        return QS(*(-x for x in self.c))

    def __sub__(self, o):
        return self + (-QS.coerce(o))

    def __rsub__(self, o):
        return QS.coerce(o) - self

    def __mul__(self, o):
        if isinstance(o, PT):
            return o * self
        o = QS.coerce(o)
        a1, b1, c1, d1 = self.c
        a2, b2, c2, d2 = o.c
        return QS(
            a1 * a2 + 2 * b1 * b2 + 3 * c1 * c2 + 6 * d1 * d2,
            a1 * b2 + b1 * a2 + 3 * (c1 * d2 + d1 * c2),
            a1 * c2 + c1 * a2 + 2 * (b1 * d2 + d1 * b2),
            a1 * d2 + d1 * a2 + b1 * c2 + c1 * b2,
        )

    __rmul__ = __mul__

    def is_zero(self) -> bool:
        return all(x == 0 for x in self.c)

    def __eq__(self, o):
        return (self - QS.coerce(o)).is_zero()

    def __hash__(self):
        return hash(self.c)

    def inv(self) -> "QS":
        assert not self.is_zero(), "division by zero in Q(sqrt2, sqrt3)"
        a, b, c, d = self.c
        conj3 = QS(a, b, -c, -d)        # sqrt3 -> -sqrt3
        n2 = self * conj3               # lies in Q(sqrt2)
        assert n2.c[2] == 0 and n2.c[3] == 0
        p, q = n2.c[0], n2.c[1]
        den = p * p - 2 * q * q         # nonzero rational (norm to Q)
        assert den != 0
        return conj3 * QS(p / den, -q / den, 0, 0)

    def __truediv__(self, o):
        return self * QS.coerce(o).inv()

    def __rtruediv__(self, o):
        return QS.coerce(o) * self.inv()

    def is_rational(self) -> bool:
        return self.c[1] == 0 and self.c[2] == 0 and self.c[3] == 0

    def to_mp(self, mp):
        a, b, c, d = self.c
        fr = lambda x: mp.mpf(x.numerator) / mp.mpf(x.denominator)
        return fr(a) + fr(b) * mp.sqrt(2) + fr(c) * mp.sqrt(3) + fr(d) * mp.sqrt(6)

    def to_iv(self, mp):
        """Outward-rounded mpmath.iv enclosure at the current mp.iv precision."""
        tot = mp.iv.mpf(0)
        for x, rt in zip(self.c, (None, 2, 3, 6)):
            if x == 0:
                continue
            v = mp.iv.mpf(x.numerator) / mp.iv.mpf(x.denominator)
            if rt is not None:
                v = v * mp.iv.sqrt(mp.iv.mpf(rt))
            tot += v
        return tot

    def as_json(self) -> list[str]:
        return [f"{x.numerator}/{x.denominator}" for x in self.c]

    def __repr__(self):
        return "QS(%s, %s, %s, %s)" % self.c


QS_ZERO = QS(0)
QS_ONE = QS(1)
SQRT2 = QS(0, 1, 0, 0)
SQRT3 = QS(0, 0, 1, 0)
SQRT6 = QS(0, 0, 0, 1)
INV_SQRT3 = QS(0, 0, F(1, 3), 0)       # 1/sqrt3 = sqrt3/3
SQRT_2_3 = QS(0, 0, 0, F(1, 3))        # sqrt(2/3) = sqrt6/3


class PT:
    """Exact polynomial in t (= nu2) with coefficients in K = Q(sqrt2, sqrt3)."""
    __slots__ = ("c",)

    def __init__(self, coeffs=()):
        cs = [QS.coerce(x) for x in coeffs]
        while cs and cs[-1].is_zero():
            cs.pop()
        self.c = tuple(cs)

    @staticmethod
    def coerce(x) -> "PT":
        return x if isinstance(x, PT) else PT([x])

    def __add__(self, o):
        o = PT.coerce(o)
        n = max(len(self.c), len(o.c))
        return PT([(self.c[i] if i < len(self.c) else QS_ZERO) + (o.c[i] if i < len(o.c) else QS_ZERO)
                   for i in range(n)])

    __radd__ = __add__

    def __neg__(self):
        return PT([-x for x in self.c])

    def __sub__(self, o):
        return self + (-PT.coerce(o))

    def __rsub__(self, o):
        return PT.coerce(o) - self

    def __mul__(self, o):
        o = PT.coerce(o)
        if not self.c or not o.c:
            return PT()
        out = [QS_ZERO] * (len(self.c) + len(o.c) - 1)
        for i, x in enumerate(self.c):
            for j, y in enumerate(o.c):
                out[i + j] = out[i + j] + x * y
        return PT(out)

    __rmul__ = __mul__

    def is_zero(self) -> bool:
        return not self.c

    def degree(self) -> int:
        return len(self.c) - 1

    def coeff(self, k: int) -> QS:
        return self.c[k] if k < len(self.c) else QS_ZERO

    def to_iv(self, mp, t_iv):
        acc = mp.iv.mpf(0)
        for x in reversed(self.c):
            acc = acc * t_iv + x.to_iv(mp)
        return acc

    def to_mp(self, mp, t_mp):
        acc = mp.mpf(0)
        for x in reversed(self.c):
            acc = acc * t_mp + x.to_mp(mp)
        return acc

    def as_json(self) -> list[list[str]]:
        return [x.as_json() for x in self.c]


T = PT([0, 1])                     # the symbol t = nu2
NU_EXACT = {                       # exponent as exact polynomial in t
    (0, 1): T,
    (2, 0): PT([2]),
    (-1, 2): 2 * T - 1,
    (1, 1): T + 1,
}
# (cos(nu*theta0/2), sin(nu*theta0/2)) in K for the harmonic sub-threshold modes
CS_HALF_EXACT = {
    (0, 1): (QS_ZERO, QS_ONE),
    (-1, 2): (-INV_SQRT3, SQRT_2_3),
    (1, 1): (-SQRT_2_3, INV_SQRT3),
}
SUB_ORDERS = [(0, 1), (2, 0), (-1, 2), (1, 1)]
ORDER_LABEL = {(0, 1): "nu2", (2, 0): "2", (-1, 2): "nu3", (1, 1): "nu2+1"}


# =============================================================================
# 2. Exact K4 cone geometry in K (mirrors build_k4_geom_iv bit-for-bit in structure)
# =============================================================================

def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def _sqrt_rational_in_K(q: F) -> QS:
    """Exact sqrt of a positive rational q with q = s^2 * k, k in {1, 2, 3, 6}."""
    assert q > 0
    for k, unit in ((1, QS_ONE), (2, SQRT2), (3, SQRT3), (6, SQRT6)):
        r = q / k
        num, den = r.numerator, r.denominator
        rn, rd = _isqrt(num), _isqrt(den)
        if rn * rn == num and rd * rd == den:
            return unit * QS(F(rn, rd))
    raise ValueError(f"sqrt({q}) not in Q(sqrt2, sqrt3) by rational scaling")


def _isqrt(n: int) -> int:
    import math
    return math.isqrt(n)


def _unit(v):
    n2 = _dot(v, v)
    assert n2.is_rational(), "squared norm must be rational"
    inv = _sqrt_rational_in_K(n2.c[0]).inv()
    return [x * inv for x in v]


def _sign_K(x: QS) -> int:
    """Exact sign of a nonzero element of K (certified with 80-digit interval arithmetic)."""
    import mpmath as mp
    assert not x.is_zero()
    old = mp.iv.dps
    mp.iv.dps = 80
    try:
        v = x.to_iv(mp)
    finally:
        mp.iv.dps = old
    assert v.a > 0 or v.b < 0, "sign of K element not resolved"
    return 1 if v.a > 0 else -1


def build_k4_geom_exact() -> dict:
    r_sgn = [(1, 1, 1), (1, -1, -1), (-1, -1, 1), (-1, 1, -1)]
    rays = [[INV_SQRT3 * s for s in row] for row in r_sgn]
    secs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    b_v, w_v, n_v = [], [], []
    tau = [[None] * 4 for _ in range(6)]
    sigma = [[0] * 4 for _ in range(6)]
    ray_inc = [[] for _ in range(4)]
    for f, (i, j) in enumerate(secs):
        bf = _unit([rays[i][m] + rays[j][m] for m in range(3)])
        wf = _unit([rays[j][m] - rays[i][m] for m in range(3)])
        nf = _unit(_cross(bf, wf))
        b_v.append(bf); w_v.append(wf); n_v.append(nf)
        for k, ws in ((i, 1), (j, -1)):
            tk = [SQRT_2_3 * bf[m] + (INV_SQRT3 * ws) * wf[m] for m in range(3)]
            dt = _dot(_cross(rays[k], tk), nf)
            tau[f][k] = tk
            sigma[f][k] = _sign_K(dt)
            ray_inc[k].append(f)
    # Structural identities used in the closed-form right-hand sides (exact):
    for k in range(4):
        for f in ray_inc[k]:
            assert _dot(n_v[f], rays[k]).is_zero()
            assert _dot(tau[f][k], rays[k]).is_zero()
            assert _dot(tau[f][k], n_v[f]).is_zero()
            assert _dot(tau[f][k], tau[f][k]) == QS_ONE
        # Plateau balance of the unperturbed cone: sum_f sigma_f n_f = 0
        for m in range(3):
            tot = QS_ZERO
            for f in ray_inc[k]:
                tot = tot + n_v[f][m] * sigma[f][k]
            assert tot.is_zero()
    return {"rays": rays, "secs": secs, "b_v": b_v, "w_v": w_v, "n_v": n_v,
            "tau": tau, "sigma": sigma, "ray_inc": ray_inc}


def s_theta(g: dict, f: int, k: int) -> int:
    """theta sign of ray k in sector f: -1 on the first ray (theta = -theta0/2), +1 on the second."""
    return -1 if k == g["secs"][f][0] else 1


# =============================================================================
# 3. Exact linear boundary rows and closed-form nonlinear right-hand sides
# =============================================================================

def lin_rows_K(g: dict, key: tuple[int, int], k: int) -> list[list]:
    """Rows (3 x 12) of the nu-reduced matrix Mhat(nu) for ray k with entries in K:
    row 0 is the incidence row of M(nu); rows 1, 2 are the angle rows of M(nu) DIVIDED by nu
    (M(nu) = diag(1, nu, nu) Mhat(nu) per ray). Columns [a_0, b_0, ..., a_5, b_5]
    (cos / sin coefficient of sector f at columns 2f / 2f+1)."""
    c_h, s_h = CS_HALF_EXACT[key]
    f0, f1, f2 = g["ray_inc"][k]
    d1 = _dot(g["tau"][f0][k], g["n_v"][f2])
    d2 = _dot(g["tau"][f1][k], g["n_v"][f0])
    rows = [[QS_ZERO for _ in range(12)] for _ in range(3)]
    for f in (f0, f1, f2):
        sig = g["sigma"][f][k]
        s_th = s_theta(g, f, k)
        val_a = c_h
        val_b = s_h * s_th
        dth_a = s_h * (-s_th)          # (1/nu) * d/dtheta of cos(nu theta) on the ray
        dth_b = c_h                    # (1/nu) * d/dtheta of sin(nu theta) on the ray
        rows[0][2 * f] = rows[0][2 * f] + val_a * sig
        rows[0][2 * f + 1] = rows[0][2 * f + 1] + val_b * sig
        c1 = _dot(g["tau"][f][k], g["n_v"][f2]) / d1 * (sig * s_th)
        c2 = _dot(g["tau"][f][k], g["n_v"][f0]) / d2 * (sig * s_th)
        rows[1][2 * f] = rows[1][2 * f] + dth_a * c1
        rows[1][2 * f + 1] = rows[1][2 * f + 1] + dth_b * c1
        rows[2][2 * f] = rows[2][2 * f] + dth_a * c2
        rows[2][2 * f + 1] = rows[2][2 * f + 1] + dth_b * c2
    return rows


def build_Mhat_K(g: dict, key: tuple[int, int]) -> list[list]:
    """Exact 12 x 12 nu-reduced boundary matrix Mhat(nu) over K (see `lin_rows_K`)."""
    M = []
    for k in range(4):
        M.extend(lin_rows_K(g, key, k))
    return M


def lin_rows_exact(g: dict, key: tuple[int, int], k: int) -> list[list]:
    """Rows (3 x 12) of M(nu) for ray k with entries in K[t] (angle rows carry the factor nu)."""
    nu = NU_EXACT[key]
    rk = lin_rows_K(g, key, k)
    return [[PT([x]) for x in rk[0]],
            [nu * x for x in rk[1]],
            [nu * x for x in rk[2]]]


def build_M_exact(g: dict, key: tuple[int, int]) -> list[list]:
    M = []
    for k in range(4):
        M.extend(lin_rows_exact(g, key, k))
    return M


def project_V(g: dict, k: int, V: list) -> list:
    """Rows 1, 2 of the boundary system from the 3-vector V (entries in K[t])."""
    f0, f1, f2 = g["ray_inc"][k]
    d1 = _dot(g["tau"][f0][k], g["n_v"][f2])
    d2 = _dot(g["tau"][f1][k], g["n_v"][f0])
    r1 = PT()
    r2 = PT()
    for m in range(3):
        r1 = r1 + V[m] * (g["n_v"][f2][m] / d1)
        r2 = r2 + V[m] * (g["n_v"][f0][m] / d2)
    return [r1, r2]


def quad_rhs_V(g: dict, k: int, U: dict) -> list:
    """Order-(nu3 - 1) quadratic contribution of the nu2 mode to V = sum_f sigma_f N_f on ray k.

    U[f] (in K, or Fraction) is the nu2-mode value coefficient of sheet f on the ray,
    U_f = s_theta * b_f (the mode is b_f r^nu2 sin(nu2 theta); its angular derivative vanishes on
    both rays because cos(nu2 theta0/2) = 0). With D = (2/3) sum_g U_g n_g (leading ray shift),
        V_quad = sum_f sigma_f [ -(1/2) nu2^2 U_f^2 n_f + nu2 (nu2 - 1) U_f (D . tau_f) tau_f ].
    The incidence row and the radial component of V receive no quadratic contribution at this
    order (the shift is orthogonal to the ray and d_theta u = 0 on the ray)."""
    fl = g["ray_inc"][k]
    D = [QS_ZERO] * 3
    for gi in fl:
        for m in range(3):
            D[m] = D[m] + g["n_v"][gi][m] * (QS.coerce(U[gi]) * F(2, 3))
    V = [PT() for _ in range(3)]
    t2 = T * T
    tt1 = T * (T - 1)
    for f in fl:
        sig = g["sigma"][f][k]
        Uf = QS.coerce(U[f])
        Dtau = _dot(D, g["tau"][f][k])
        for m in range(3):
            V[m] = V[m] + t2 * (g["n_v"][f][m] * (Uf * Uf * F(-1, 2) * sig))
            V[m] = V[m] + tt1 * (g["tau"][f][k][m] * (Uf * Dtau * sig))
    return V


def bilin_rhs_V(g: dict, k: int, U: dict, C: dict) -> list:
    """Order-nu2 bilinear contribution of the nu2 mode (ray values U_f) and of the nu = 2 mode
    (C_f r^2) to V on ray k. With D_u = (2/3) sum_g U_g n_g and D_c = (2/3) sum_g C_g n_g,
        V_bilin = sum_f sigma_f [ -2 nu2 U_f C_f n_f + nu2 (nu2 - 1) U_f (D_c . tau_f) tau_f
                                  - 2 C_f (D_u . tau_f) tau_f ]."""
    fl = g["ray_inc"][k]
    Du = [QS_ZERO] * 3
    Dc = [QS_ZERO] * 3
    for gi in fl:
        for m in range(3):
            Du[m] = Du[m] + g["n_v"][gi][m] * (QS.coerce(U[gi]) * F(2, 3))
            Dc[m] = Dc[m] + g["n_v"][gi][m] * (QS.coerce(C[gi]) * F(2, 3))
    V = [PT() for _ in range(3)]
    tt1 = T * (T - 1)
    for f in fl:
        sig = g["sigma"][f][k]
        Uf = QS.coerce(U[f])
        Cf = QS.coerce(C[f])
        Dc_tau = _dot(Dc, g["tau"][f][k])
        Du_tau = _dot(Du, g["tau"][f][k])
        for m in range(3):
            V[m] = V[m] + T * (g["n_v"][f][m] * (Uf * Cf * (-2) * sig))
            V[m] = V[m] + tt1 * (g["tau"][f][k][m] * (Uf * Dc_tau * sig))
            V[m] = V[m] + PT([g["tau"][f][k][m] * (Cf * Du_tau * (-2) * sig)])
    return V


# =============================================================================
# 4. Loading the pinned inputs as exact rationals
# =============================================================================

def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def qd4_hex_to_fraction(h4) -> F:
    s = F(0)
    for hx in h4:
        s += F(float.fromhex(hx))
    return s


def load_subthreshold_raw(ltps_data: dict) -> dict:
    """orbit -> {(na, nb): {"a": [6 Fractions], "b": [6 Fractions]}} for nu <= 2.75 (raw dyadics)."""
    out = {}
    nu2_f = 1.6442703113079985  # only used to classify exponents (gap to 2.75 is > 0.1)
    for orb in ("w24", "w16", "w6d"):
        tab = {key: {"a": [F(0)] * 6, "b": [F(0)] * 6} for key in SUB_ORDERS}
        for f in range(6):
            for na, nb, p, q, ma, mb, kind, *hx in ltps_data[orb][f]:
                if na + nb * nu2_f > 2.75 + 1e-9:
                    continue
                key = (na, nb)
                assert key in tab, f"unexpected sub-threshold exponent {key} in {orb}[{f}]"
                assert p == 0 and q == 0, f"log/theta power in sub-threshold term {orb}[{f}] {key}"
                v = qd4_hex_to_fraction(hx)
                if key == (2, 0):
                    assert (ma, mb, kind) == (0, 0, 0), "nu = 2 term must be theta-independent"
                    tab[key]["a"][f] += v
                else:
                    assert (ma, mb) == key, "sub-threshold term must be harmonic"
                    tab[key]["a" if kind == 0 else "b"][f] += v
        out[orb] = tab
    return out


# =============================================================================
# 5. Exact residual evaluation
# =============================================================================

def residual_rows(g: dict, tab: dict, key: tuple[int, int], k: int) -> list:
    """Exact residual rows [inc, ang1, ang2] in K[t] at order `key` on ray k for the
    sub-threshold coefficient table `tab` of one orbit."""
    fl = g["ray_inc"][k]
    if key == (2, 0):
        # w_f = C_f r^2 (theta-independent): incidence sum only; the angular derivative is zero
        # and the radial part of V equals -d/dr of the incidence sum.
        inc = PT()
        for f in fl:
            inc = inc + PT([QS(tab[key]["a"][f] * g["sigma"][f][k])])
        return [inc, PT(), PT()]
    rows = lin_rows_exact(g, key, k)
    out = []
    for r in rows:
        acc = PT()
        for f in fl:
            acc = acc + r[2 * f] * QS(tab[key]["a"][f]) + r[2 * f + 1] * QS(tab[key]["b"][f])
        out.append(acc)
    # nonlinear right-hand sides from lower modes
    assert all(x == 0 for x in tab[(0, 1)]["a"]), "nu2 mode must be a pure sine mode"
    U = {f: tab[(0, 1)]["b"][f] * s_theta(g, f, k) for f in fl}
    if key == (-1, 2):
        pr = project_V(g, k, quad_rhs_V(g, k, U))
        out[1] = out[1] + pr[0]
        out[2] = out[2] + pr[1]
    elif key == (1, 1):
        C = {f: tab[(2, 0)]["a"][f] for f in fl}
        pr = project_V(g, k, bilin_rhs_V(g, k, U, C))
        out[1] = out[1] + pr[0]
        out[2] = out[2] + pr[1]
    return out


def run_witness() -> dict:
    import mpmath as mp
    old_dps, old_iv_dps = mp.mp.dps, mp.iv.dps
    mp.mp.dps = 90
    mp.iv.dps = 90
    try:
        return _run_witness_impl(mp)
    finally:
        mp.mp.dps = old_dps
        mp.iv.dps = old_iv_dps


def _run_witness_impl(mp) -> dict:
    surr_sha = sha256_file(SURROGATE_JSON)
    ltps_sha = sha256_file(LTPS_JSON)
    assert surr_sha == EXPECTED_SURR_SHA256, "surrogate.json SHA-256 mismatch"
    assert ltps_sha == EXPECTED_LTPS_SHA256, "ltps.json SHA-256 mismatch"
    surr_data = json.loads(SURROGATE_JSON.read_text())
    ltps_data = json.loads(LTPS_JSON.read_text())

    g = build_k4_geom_exact()
    raw = load_subthreshold_raw(ltps_data)
    dp = qd4_hex_to_fraction(surr_data["jet_qd4_hex"][5])

    th0_iv = mp.iv.atan2(mp.iv.sqrt(mp.iv.mpf(8)) / 3, mp.iv.mpf(-1) / 3)
    nu2_iv = mp.iv.pi / th0_iv
    nu2_mp = mp.pi / mp.acos(mp.mpf(-1) / 3)

    row_names = ("inc", "ang1", "ang2")
    edge_of_ray = {("w24", 0): "e12", ("w24", 1): "e24", ("w24", 2): "e48",
                   ("w16", 0): "e8", ("w16", 1): "e48", ("w6d", 0): "e24"}
    records = []
    n_exact_zero = n_nonzero = 0
    max_abs = mp.mpf(0)
    for orb in ("w24", "w16", "w6d"):
        for key in SUB_ORDERS:
            nu_val = NU_EXACT[key].to_mp(mp, nu2_mp)
            for k in range(4):
                rows = residual_rows(g, raw[orb], key, k)
                for name, r in zip(row_names, rows):
                    if r.is_zero():
                        n_exact_zero += 1
                        continue
                    enc = r.to_iv(mp, nu2_iv)
                    val = r.to_mp(mp, nu2_mp)
                    # Exact nonvanishing: a t-independent K element is nonzero iff a rational
                    # coordinate is nonzero; a genuine polynomial in t is certified nonzero by
                    # its 90-digit interval enclosure at t = nu2.
                    exact_nonzero = (r.degree() == 0) or (enc.a > 0 or enc.b < 0)
                    n_nonzero += 1 if exact_nonzero else 0
                    max_abs = max(max_abs, abs(val))
                    records.append({
                        "orbit": orb, "ray": k, "edge_orbit": edge_of_ray.get((orb, k)),
                        "order": ORDER_LABEL[key], "na_nb": list(key),
                        "nu_approx": mp.nstr(nu_val, 12),
                        "row": name,
                        "boundary_power": mp.nstr(nu_val - (0 if name == "inc" else 1), 12),
                        "exact_K_poly_in_nu2": r.as_json(),
                        "value_decimal": mp.nstr(val, 30),
                        "value_short": mp.nstr(val, 10),
                        "certified_nonzero": bool(exact_nonzero),
                        "nonzero_proof": ("exact: nonzero rational coordinate in Q(sqrt2,sqrt3)"
                                          if r.degree() == 0 else
                                          "90-digit interval enclosure at t = nu2 excludes 0"),
                    })

    # Interior PDE at sub-threshold order: Delta(C_f r^2) + dp_f = 4 C_f + dp_f (exact rational).
    dp_sign = {"w24": [0, 1, -1, 0, 0, 1], "w16": [0, 0, 0, -1, 1, -1], "w6d": [0] * 6}
    pde_records = []
    for orb in ("w24", "w16", "w6d"):
        for f in range(6):
            res = 4 * raw[orb][(2, 0)]["a"][f] + dp_sign[orb][f] * dp
            pde_records.append({"orbit": orb, "sector": f,
                                "four_C_plus_dp_exact": f"{res.numerator}/{res.denominator}"})

    # Headline G1 statement: nu3 incidence residual on 16i ray 0 (edge orbit e8).
    head = residual_rows(g, raw["w16"], (-1, 2), 0)[0]
    assert head.degree() <= 0, "16i nu3 incidence row must be t-independent"
    head_K = head.coeff(0)
    head_val = head_K.to_mp(mp)
    A = raw["w16"][(-1, 2)]["a"][0]
    B = raw["w16"][(-1, 2)]["b"][0]
    rational_witness = A * A - 2 * B * B   # zero iff A = -sqrt2 * B (impossible for rationals != 0)
    a_plus_sqrt2_b = (QS(A) + SQRT2 * QS(B)).to_mp(mp)
    headline = {
        "statement": "exact nu3 incidence residual sum_f sigma_f (A_f cos(nu3 theta) + B_f sin(nu3 theta)) "
                     "on 16i ray 0 (edge orbit e8), raw ltps.json dyadic coefficients",
        "exact_K_coordinates_1_sqrt2_sqrt3_sqrt6": head_K.as_json(),
        "value_decimal": mp.nstr(head_val, 40),
        "is_exactly_nonzero": (not head_K.is_zero()),
        "A_cos_coeff_exact": f"{A.numerator}/{A.denominator}",
        "B_sin_coeff_exact": f"{B.numerator}/{B.denominator}",
        "A_plus_sqrt2_B_decimal": mp.nstr(a_plus_sqrt2_b, 40),
        "A2_minus_2B2_exact_rational": f"{rational_witness.numerator}/{rational_witness.denominator}",
        "A2_minus_2B2_decimal": mp.nstr(mp.mpf(rational_witness.numerator) / rational_witness.denominator, 40),
        "nu3_decimal": mp.nstr(2 * nu2_mp - 1, 30),
        "gamma": "2.75",
        "weighted_integral_exponent_2(nu3-gamma)-1": mp.nstr(2 * (2 * nu2_mp - 1 - mp.mpf("2.75")) - 1, 20),
        "diverges": bool(2 * (2 * nu2_mp - 1 - mp.mpf("2.75")) - 1 <= -1),
    }

    return {
        "schema": "project-kelvin.s20v2.a1_subthreshold_witness.v1",
        "spec": "docs/specs/S20v2_A1_exact_subthreshold_corner_basis_amendment.md (Gate G1)",
        "evidence_tag": "[L-PROBE]",
        "inputs": {"surrogate_json_sha256": surr_sha, "ltps_json_sha256": ltps_sha},
        "arithmetic": "exact fractions.Fraction coordinates in Q(sqrt2, sqrt3)[nu2]; decimals are 30-40 digit renderings",
        "headline_16i_e8_nu3": headline,
        "summary": {
            "n_rows_evaluated": 3 * 4 * 4 * 3,
            "n_rows_exactly_zero": n_exact_zero,
            "n_rows_certified_nonzero": n_nonzero,
            "n_rows_nonzero_listed": len(records),
            "max_abs_residual_decimal": mp.nstr(max_abs, 12),
        },
        "interior_pde_nu2_order": pde_records,
        "nonzero_residual_rows": records,
        "G1_PASS": bool(not head_K.is_zero()),
    }


def main() -> int:
    out_path = OUT_JSON
    write = True
    args = sys.argv[1:]
    i = 0
    while i < len(args):
        if args[i] == "--out":
            out_path = Path(args[i + 1]); i += 2
        elif args[i] == "--no-write":
            write = False; i += 1
        else:
            raise SystemExit(f"unknown argument {args[i]}")
    res = run_witness()
    h = res["headline_16i_e8_nu3"]
    print("[G1] 16i ray 0 (e8), order nu3, incidence residual (exact, raw ltps.json):")
    print(f"     value = {h['value_decimal']}")
    print(f"     exactly nonzero = {h['is_exactly_nonzero']}")
    print(f"     A + sqrt2*B = {h['A_plus_sqrt2_B_decimal']}")
    print(f"     A^2 - 2 B^2 (exact rational) = {h['A2_minus_2B2_decimal']}")
    s = res["summary"]
    print(f"[G1] rows evaluated = {s['n_rows_evaluated']}, exactly zero = {s['n_rows_exactly_zero']}, "
          f"certified nonzero = {s['n_rows_certified_nonzero']}, max |residual| = {s['max_abs_residual_decimal']}")
    for r in res["nonzero_residual_rows"]:
        print(f"     {r['orbit']} ray {r['ray']} ({r['edge_orbit']}) order {r['order']:6s} {r['row']:4s} "
              f"= {r['value_short']:>20s}  nonzero={r['certified_nonzero']}")
    if write:
        out_path.write_text(json.dumps(res, indent=2) + "\n")
        print(f"[G1] wrote {out_path.relative_to(ROOT) if out_path.is_relative_to(ROOT) else out_path}")
    print("G1_WITNESS: " + ("PASS (nonzero sub-threshold residual reproduced)" if res["G1_PASS"]
                            else "CONTRADICTION (residual is exactly zero)"))
    return 0 if res["G1_PASS"] else 1


if __name__ == "__main__":
    sys.exit(main())
