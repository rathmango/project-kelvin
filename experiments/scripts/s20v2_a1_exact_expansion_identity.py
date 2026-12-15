#!/usr/bin/env python3
"""
Spec S20v2 Amendment A1 -- exact identity link between the certifier's nonlinear corner residual
model and the closed-form forcings q / q_bil (Lead follow-up T6).

What is proven here (EXACT arithmetic only, no rounding anywhere)
-----------------------------------------------------------------
Let K = Q(sqrt2, sqrt3), t a FORMAL symbol for nu2 = pi / arccos(-1/3), and let c2, c3, dp be
FORMAL symbols for the jet scalars (nu2 amplitude, nu3 amplitude, pressure jump) of one vertex
orbit. Coefficients live in

    R = K(t)_S [c2, c3, dp],     K(t)_S = { P(t) / ((2t - 1)^a (t + 1)^b) : P in K[t] },

(the only denominators of the exact basis are nu3 = 2t - 1 and nu2 + 1 = t + 1), and series are
finite sums  c * r^(na + nb t) * trig((ma + mb t) theta)  with c in R.

This script re-implements, term by term, the boundary / interior residual model of
`certify_corner_caps_mpiv` in `s20v2_gate20a2a_certify_surrogate.py`

    * Cartesian derivatives of polar series            (`ltps_dx_dy`, `ltps_mul_trunc`)
    * Taylor tables on a ray and their re-expansion    (`ray_taylor_table`, `ray_taylor_eval`;
                                                        `build_rt`, `eval_rt` before round R3)
    * ray-shift fixed point  D = (2/3) sum_f w_f(r r_k + D) n_f      (7 iterations)
    * incidence sum          sum_f sigma_f w_f(r r_k + D)
    * angle sum              sum_f sigma_f (n_f - w_x b_f - w_y w_f) (1 - g2/2 + 3 g2^2/8)
    * interior numerator     (1 + w_y^2) w_xx - 2 w_x w_y w_xy + (1 + w_x^2) w_yy
                             + dp_f (1 + 3 g2/2 + 3 g2^2/8)

in the ring R instead of 169-bit intervals, and applies it to the sub-threshold part
w_{f,sub}^exact of the exact surrogate, whose coefficients are taken from the certifier's own
exact layer `a1_exact_algebra()` (closed-form phi_hom, exact bordered solution phi_quad, exact
solution of the nu2+1 system). It does NOT use the closed-form forcings `quad_rhs_V` /
`bilin_rhs_V` to produce the residuals. Two statements are asserted:

  (A) IDENTICAL VANISHING. For every orbit (24k, 16i, 6d), every ray (4) and every sector (6):
      every incidence coefficient with exponent <= 2.75, every coefficient of each of the three
      Cartesian components of the angle sum with exponent <= 1.75, and every interior
      coefficient with exponent <= 0.75 is the ZERO element of R (every monomial in c2, c3, dp
      has a numerator that is the zero polynomial of K[t]).

  (B) FORCING IDENTITY. Applying the same model to the nu2 mode and the pressure paraboloid alone
      (c2 B_f r^t sin(t theta) - (dp eps_f / 4) r^2), the coefficient of c2^2 at incidence order
      nu3 / angle order nu3 - 1 and the coefficient of c2 dp at incidence order nu2 + 1 / angle
      order nu2 coincide IDENTICALLY in K[t] with the closed forms `quad_rhs_V` and `bilin_rhs_V`
      of `s20v2_a1_subthreshold_witness.py` (all three vector components; the incidence
      coefficients are identically zero), on all four rays; and the resulting 12 rows
      (incidence, angle 1, angle 2 per ray) coincide identically with the vectors `q_rows` and
      `qb_rows` (q and q_bil) used by the certifier's exact layer `a1_exact_algebra`.

Because nu2 is transcendental over K, a polynomial identity in t is the appropriate (and a
sufficient) form of "vanishes identically"; it holds in particular at t = nu2.

The only place where the numerical value of nu2 is used is the ORDERING of exponents
na + nb nu2 against the thresholds and against each other (truncation bookkeeping), through the
certified rational enclosure 1.644267 < nu2 < 1.644268. The ray values trig((ma + mb nu2) theta0/2)
use the defining relation nu2 * theta0/2 = pi/2 and are exact elements of K.

Truncation (same structure as the certifier): a product term is dropped iff its exponent exceeds
the cap of the quantity being assembled. The computation is done twice: once with the caps equal
to the thresholds (2.75 / 1.75 / 0.75) and once with the certifier's own caps NU_CUT = 4.55,
ANG_CUT = 3.55, PDE_CUT = 2.55; the sub-threshold coefficients must be identically zero in both
runs, with the same key sets. The script also checks at run time that every intermediate factor
that could lower an exponent (Taylor-table coefficients) is bounded below so that no dropped term
can re-enter at or below a threshold.

Port fidelity (two consistency checks of the port; statements (A) and (B) do not depend on them):
  * `port_consistency_check`: the module-level helpers of the certifier (`ltps_dx_dy`,
    `ltps_mul_trunc`, `ltps_eval_ray`, `rs_mul_trunc`) are run in 169-bit `mpmath.iv` on the same
    series (rational test values for c2, c3, dp) and compared key by key with the exact results of
    this port evaluated at t = nu2.
  * `certifier_source_check`: the SOURCE TEXT of the two model blocks of
    `certify_corner_caps_mpiv` itself (ray block: Taylor tables, `ray_taylor_eval`, ray-shift iteration,
    incidence and angle sums; interior block: PDE numerator) is extracted with `inspect`, executed
    unmodified in 169-bit `mpmath.iv` with the certifier's caps 4.55 / 3.55 / 2.55 on the same
    series, and every resulting coefficient (all orders up to the caps, i.e. including the nonzero
    coefficients above the thresholds) is compared with the exact port evaluated at t = nu2.
In both checks interval overlap and |difference| < 1e-40 are asserted on the union of keys.

Round R1 of the amendment log (Gates G8 / G9). The certifier's ray block now returns, next to each
kept series, a coefficient-wise majorant of EVERY term it discards (shift-power parts above
cap + 3 (cap + 4 from round R3), above-cap parts of all products), and it asserts the exponent inequality under which the
truncated ray-shift iteration is exactly stationary after 7 sweeps. The kept series are unchanged
by this (same keys, same coefficients), and they are what this script compares; the tails contain
only exponents above the caps and therefore cannot touch a sub-threshold coefficient. The exact
port below asserts the same stationarity independently (`ray-shift iteration not stationary`).

Round R2 of the amendment log (checks 1-3). The interior block now lives in the shared routine
`cap_pde_numerator_enclosure`, called by BOTH tail paths: the real sector of Gate 20A-2A
(`certify_corner_caps_mpiv`) and the complex polydisk of Gate 20A-2B
(`certify_cap_pde_d3_polydisk_iv`). `certifier_source_check` extracts the interior block from that
routine, and `interior_tail_path_check` extends the source check into both tail paths:
  * source: each path calls the shared routine exactly once and multiplies no interior product of
    its own; the routine contains each charge line exactly once (locations are recorded);
  * arithmetic: on synthetic series and on the exact sub-threshold series, on a real-sector domain
    and on a complex domain, the signed pieces of the exact identity
        N(w) = A + T_1 - 2 T_2 + T_3 + (3/8) d T_G + D + E + F + G
    are evaluated at sample points (50 digits) from the certifier's own source block; their sum is
    compared with N(w) evaluated directly, and every piece is compared with the constant the
    routine charges for it (mixed tail: 2 |T_2|; pressure part of the first-product tails:
    |d ((3/2 + (3/4) G) E + (3/8) E^2)|, separately from the Hessian part D and the cubic
    remainder F);
  * negative controls: the identity with the mixed coefficient -1 or without the pressure piece
    must fail; the routine with the mixed tail charged once, or with the pressure charge removed
    (source mutations), must be caught by the piece-wise comparison on both domains; the routine
    with CAP_W_T2 = 1 or CAP_W_PRESS = 1.49 must be stopped by its own executable guards.

Round R3 (Spec S20v2 A1 R3, checks 1-3). The certifier's ray block keeps the Taylor polynomial of
order 4 in the ray shift for w AND for both components of its gradient (rounds R1 / R2: order 3 for
the gradient; the degree-4 gradient term has radial exponent 5 nu2 - 5 < 3.50 and was charged with
the power 5 nu2 - 4), multiplies shift powers and cross products up to cap + 4, and bounds the
order-5 remainders by fifth / sixth derivatives with the radial powers 6 nu2 - 5 and 6 nu2 - 6. The
exact port below follows it (`RAY_TAYLOR_ORDER`, `POW_MARGIN`), and `ray_fourth_order_check` adds:
  * exact identities in R on all orbits, rays, incident sheets and components (w, d_x w, d_y w): kept
    series independent of the intermediate cut (margin 4 against 7); isolated degree-4 part equal to
    a direct contraction of the fourth derivatives with four shift factors / 4!; leading degree-4
    coefficient equal to the contraction of the leading derivatives with four leading shift
    coefficients / 4! in tensor and closed form; zero cases compared in the same way;
  * the certifier's own ray block and helpers on the same series (interval overlap, |diff| < 1e-40);
  * 55-digit sample tests of the order-5 remainders against the certifier's bound, of the
    neighbourhood geometry, of the Lipschitz constant of the normal map and of the cubic constant;
  * source checks (remainder charge lines, every power of the outer radius, tip table against the
    edge runs of `main`);
  * negative controls: an omitted fourth gradient order, an insufficient intermediate cut and an
    invalid radial remainder power are each detected by a guard of the certifier and by arithmetic.
    At both e48 tips test the F2 graph normal against each live offset charge and delete that charge.

Non-vacuity: three negative controls (the forcing modes alone; phi_quad scaled by 2; x_bil
removed) must each produce nonzero sub-threshold coefficients; the closed form q must be nonzero
on every ray and q_bil nonzero on every ray that meets a sector with a nonzero pressure
coefficient (three of the four 24k rays).

Terms of the exact surrogate with exponent > 2.75 (w_{f,>2.75}) are not included: such a term
contributes only at incidence order > 2.75, angle order > 1.75 and interior order > 0.75,
because every multiplier that can accompany it has a strictly positive exponent (the certified
inequalities of `truncation_lemma` make this explicit).

Usage:
    python3 experiments/scripts/s20v2_a1_exact_expansion_identity.py [--out PATH] [--no-write]

Exit code 0 iff (A) and (B) hold. On any nonzero sub-threshold coefficient the exact value and
its location are printed and stored, and the exit code is 1.
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction as F
from pathlib import Path

sys.dont_write_bytecode = True

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[1]
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import s20v2_a1_subthreshold_witness as A1X  # noqa: E402

OUT_JSON = ROOT / "experiments" / "results" / "S20v2_A1_exact_expansion_identity.json"

QS, PT, T = A1X.QS, A1X.PT, A1X.T
QS_ZERO, QS_ONE = A1X.QS_ZERO, A1X.QS_ONE

INC_CAP = F(11, 4)      # incidence threshold 2.75
ANG_CAP = F(7, 4)       # angle threshold 1.75 (= INC_CAP - 1, as ANG_CUT = NU_CUT - 1)
PDE_CAP = F(3, 4)       # interior threshold 0.75 (= INC_CAP - 2, as PDE_CUT = NU_CUT - 2)

# Certified rational enclosure of nu2 (asserted in `certify_nu2_enclosure`), used ONLY to order
# exponents na + nb nu2.
NU2_LO = F(1644267, 1000000)
NU2_HI = F(1644268, 1000000)
CERTIFIER_CAP_SHIFT = F(9, 5)     # NU_CUT - 2.75 = 4.55 - 2.75 (certify_corner_caps_mpiv)


# =============================================================================
# 1. Coefficient ring R = K(t)_S [c2, c3, dp]
# =============================================================================

D_NU3 = 2 * T - 1       # nu3
D_NUB = T + 1           # nu2 + 1
PT_ONE = PT([1])


def _pt_pow(p: PT, n: int) -> PT:
    out = PT_ONE
    for _ in range(n):
        out = out * p
    return out


class RF:
    """Exact element n(t) / ((2t - 1)^ea (t + 1)^eb) of K(t)_S, n in K[t] (no reduction needed:
    the element is zero iff n is the zero polynomial)."""
    __slots__ = ("n", "ea", "eb")

    def __init__(self, n=0, ea: int = 0, eb: int = 0):
        self.n = PT.coerce(n)
        if self.n.is_zero():
            ea = eb = 0
        self.ea, self.eb = ea, eb

    @staticmethod
    def coerce(x) -> "RF":
        return x if isinstance(x, RF) else RF(x)

    def _num_at(self, ea: int, eb: int) -> PT:
        return self.n * _pt_pow(D_NU3, ea - self.ea) * _pt_pow(D_NUB, eb - self.eb)

    def __add__(self, o):
        o = RF.coerce(o)
        if self.n.is_zero():
            return o
        if o.n.is_zero():
            return self
        ea, eb = max(self.ea, o.ea), max(self.eb, o.eb)
        return RF(self._num_at(ea, eb) + o._num_at(ea, eb), ea, eb)

    __radd__ = __add__

    def __neg__(self):
        return RF(-self.n, self.ea, self.eb)

    def __sub__(self, o):
        return self + (-RF.coerce(o))

    def __mul__(self, o):
        o = RF.coerce(o)
        return RF(self.n * o.n, self.ea + o.ea, self.eb + o.eb)

    __rmul__ = __mul__

    def is_zero(self) -> bool:
        return self.n.is_zero()

    def as_json(self) -> dict:
        return {"num_K_poly_in_t": self.n.as_json(), "den_pow_2t_minus_1": self.ea, "den_pow_t_plus_1": self.eb}


SYMS = ("c2", "c3", "dp")
MONO_ONE = (0, 0, 0)


def mono_str(m: tuple) -> str:
    parts = [f"{s}^{e}" if e > 1 else s for s, e in zip(SYMS, m) if e > 0]
    return "*".join(parts) if parts else "1"


class SP:
    """Exact polynomial in the formal jet symbols (c2, c3, dp) with RF coefficients."""
    __slots__ = ("d",)

    def __init__(self, d=None):
        self.d = {m: c for m, c in (d or {}).items() if not c.is_zero()}

    @staticmethod
    def const(x) -> "SP":
        return SP({MONO_ONE: RF.coerce(x)})

    @staticmethod
    def sym(name: str) -> "SP":
        m = tuple(1 if s == name else 0 for s in SYMS)
        return SP({m: RF(1)})

    @staticmethod
    def coerce(x) -> "SP":
        return x if isinstance(x, SP) else SP.const(x)

    def __add__(self, o):
        o = SP.coerce(o)
        out = dict(self.d)
        for m, c in o.d.items():
            out[m] = (out[m] + c) if m in out else c
        return SP(out)

    __radd__ = __add__

    def __neg__(self):
        return SP({m: -c for m, c in self.d.items()})

    def __sub__(self, o):
        return self + (-SP.coerce(o))

    def __mul__(self, o):
        if not isinstance(o, SP):
            o = RF.coerce(o)
            return SP({m: c * o for m, c in self.d.items()})
        out: dict = {}
        for m1, c1 in self.d.items():
            for m2, c2 in o.d.items():
                m = (m1[0] + m2[0], m1[1] + m2[1], m1[2] + m2[2])
                v = c1 * c2
                out[m] = (out[m] + v) if m in out else v
        return SP(out)

    __rmul__ = __mul__

    def is_zero(self) -> bool:
        return not self.d

    def coeff(self, m: tuple) -> RF:
        return self.d.get(m, RF(0))

    def as_json(self) -> dict:
        return {mono_str(m): c.as_json() for m, c in sorted(self.d.items())}


SP_ZERO = SP()
SP_ONE = SP.const(1)


# =============================================================================
# 2. Certified ordering of exponents na + nb * nu2
# =============================================================================

def certify_nu2_enclosure() -> dict:
    """Assert NU2_LO < nu2 < NU2_HI with 60-digit interval arithmetic (the only use of the
    numerical value of nu2 in this script)."""
    import mpmath as mp
    old = mp.iv.dps
    mp.iv.dps = 60
    try:
        th0 = mp.iv.atan2(mp.iv.sqrt(mp.iv.mpf(8)) / 3, mp.iv.mpf(-1) / 3)
        nu2 = mp.iv.pi / th0
        assert NU2_LO == F(1644267, 10**6) and NU2_HI == F(1644268, 10**6)
        lo = mp.iv.mpf(NU2_LO.numerator) / mp.iv.mpf(NU2_LO.denominator)
        hi = mp.iv.mpf(NU2_HI.numerator) / mp.iv.mpf(NU2_HI.denominator)
        assert lo.b < nu2.a and nu2.b < hi.a, "nu2 enclosure not certified"
        return {"lo": "1.644267", "hi": "1.644268", "certified_with": "mpmath.iv at 60 decimal digits",
                "lo_exact_rational": str(NU2_LO), "hi_exact_rational": str(NU2_HI)}
    finally:
        mp.iv.dps = old


def exp_sign_minus(na: int, nb: int, cap: F) -> int:
    """Certified sign of (na + nb nu2) - cap; raises if not decided by the enclosure."""
    lo = na + (nb * NU2_LO if nb >= 0 else nb * NU2_HI) - cap
    hi = na + (nb * NU2_HI if nb >= 0 else nb * NU2_LO) - cap
    if lo > 0:
        return 1
    if hi < 0:
        return -1
    if nb == 0 and lo == 0:
        return 0
    raise AssertionError(f"exponent {na} + {nb} nu2 not separated from {cap}")


def exp_gt(na: int, nb: int, cap: F) -> bool:
    return exp_sign_minus(na, nb, cap) > 0


def exp_lb(na: int, nb: int) -> F:
    """Certified rational lower bound of na + nb nu2."""
    return na + (nb * NU2_LO if nb >= 0 else nb * NU2_HI)


def exp_label(na: int, nb: int) -> str:
    if nb == 0:
        return str(na)
    s = f"{nb}*nu2" if nb != 1 else "nu2"
    if na > 0:
        return f"{s}+{na}"
    if na < 0:
        return f"{s}{na}"
    return s


# =============================================================================
# 3. Exact polar-series (LTPS) and ray-series algebra  -- port of the certifier's helpers
#    LTPS key: (na, nb, ma, mb, kind)  <->  r^(na + nb t) * [cos | sin]((ma + mb t) theta)
#    ray key : (na, nb)                <->  r^(na + nb t)
#    (no ln r and no theta^q factors occur in the sub-threshold part)
# =============================================================================

def ser_add(a: dict, b: dict, scale=None, keep_zero: bool = False) -> dict:
    out = dict(a)
    for k, v in b.items():
        vv = v if scale is None else v * scale
        out[k] = (out[k] + vv) if k in out else vv
    if keep_zero:
        return out
    return {k: v for k, v in out.items() if not v.is_zero()}


def _canon_freq(ma: int, mb: int, kind: int, val):
    """Canonical frequency sign (as in `ltps_mul_trunc`): cos(-x) = cos x, sin(-x) = -sin x,
    sin(0) = 0. Returns (ma, mb, kind, val) or None for an identically zero term."""
    if ma == 0 and mb == 0:
        return None if kind == 1 else (0, 0, 0, val)
    s = exp_sign_minus(ma, mb, F(0))
    assert s != 0
    if s < 0:
        return (-ma, -mb, kind, (-val if kind == 1 else val))
    return (ma, mb, kind, val)


def ltps_mul(a: dict, b: dict, cap: F) -> dict:
    """Exact product of two LTPS series, dropping terms with exponent > cap (`ltps_mul_trunc`)."""
    out: dict = {}
    half = F(1, 2)
    for (na1, nb1, ma1, mb1, k1), v1 in a.items():
        for (na2, nb2, ma2, mb2, k2), v2 in b.items():
            na, nb = na1 + na2, nb1 + nb2
            if exp_gt(na, nb, cap):
                continue
            hp = (v1 * v2) * half
            if k1 == 0 and k2 == 0:
                pairs = [(ma1 - ma2, mb1 - mb2, 0, hp), (ma1 + ma2, mb1 + mb2, 0, hp)]
            elif k1 == 1 and k2 == 1:
                pairs = [(ma1 - ma2, mb1 - mb2, 0, hp), (ma1 + ma2, mb1 + mb2, 0, -hp)]
            elif k1 == 1 and k2 == 0:
                pairs = [(ma1 + ma2, mb1 + mb2, 1, hp), (ma1 - ma2, mb1 - mb2, 1, hp)]
            else:
                pairs = [(ma1 + ma2, mb1 + mb2, 1, hp), (ma2 - ma1, mb2 - mb1, 1, hp)]
            for ma, mb, kk, val in pairs:
                cf = _canon_freq(ma, mb, kk, val)
                if cf is None:
                    continue
                key = (na, nb, cf[0], cf[1], cf[2])
                out[key] = (out[key] + cf[3]) if key in out else cf[3]
    return {k: v for k, v in out.items() if not v.is_zero()}


BIG_CAP = F(99)
COS1 = {(0, 0, 1, 0, 0): SP_ONE}
SIN1 = {(0, 0, 1, 0, 1): SP_ONE}


def ltps_dx_dy(s: dict) -> tuple[dict, dict]:
    """Exact Cartesian derivatives (`ltps_dx_dy`):
    d/dx = cos(th) d/dr - (sin(th)/r) d/dth,  d/dy = sin(th) d/dr + (cos(th)/r) d/dth."""
    wr: dict = {}
    wt: dict = {}
    for (na, nb, ma, mb, k), v in s.items():
        nu_pt = PT([na, nb])            # exponent na + nb t
        m_pt = PT([ma, mb])             # frequency ma + mb t
        k1 = (na - 1, nb, ma, mb, k)
        wr[k1] = wr.get(k1, SP_ZERO) + v * nu_pt
        if ma != 0 or mb != 0:
            kt = (na - 1, nb, ma, mb, 1 - k)
            wt[kt] = wt.get(kt, SP_ZERO) + v * (m_pt * (-1 if k == 0 else 1))
    wx = ser_add(ltps_mul(wr, COS1, BIG_CAP), ltps_mul(wt, SIN1, BIG_CAP), -1)
    wy = ser_add(ltps_mul(wr, SIN1, BIG_CAP), ltps_mul(wt, COS1, BIG_CAP), 1)
    return wx, wy


_C_H, _S_H = A1X.INV_SQRT3, A1X.SQRT_2_3        # cos(theta0/2), sin(theta0/2)
assert (_C_H * _C_H + _S_H * _S_H) == QS_ONE
assert (_C_H * _C_H - _S_H * _S_H) == QS(F(-1, 3))   # cos(theta0) = -1/3


def ray_trig(ma: int, mb: int, kind: int, s_th: int) -> QS:
    """Exact value in K of cos / sin((ma + mb nu2) * s_th * theta0/2), using nu2 * theta0/2 = pi/2:
    the angle is s_th * (ma * theta0/2 + mb * pi/2)."""
    re, im = QS_ONE, QS_ZERO
    c, s = _C_H, (_S_H if ma >= 0 else -_S_H)
    for _ in range(abs(ma)):
        re, im = re * c - im * s, re * s + im * c
    for _ in range(mb % 4):                 # multiply by i = exp(i pi/2)
        re, im = -im, re
    return re if kind == 0 else im * s_th


def ltps_eval_ray(s: dict, s_th: int) -> dict:
    """Evaluate an LTPS series on the ray theta = s_th * theta0/2 (`ltps_eval_ray`)."""
    out: dict = {}
    for (na, nb, ma, mb, k), v in s.items():
        val = v * ray_trig(ma, mb, k, s_th)
        key = (na, nb)
        out[key] = (out[key] + val) if key in out else val
    return {k: v for k, v in out.items() if not v.is_zero()}


def rs_mul(a: dict, b: dict, cap: F) -> dict:
    """Exact product of two ray series, dropping terms with exponent > cap (`rs_mul_trunc`)."""
    out: dict = {}
    for (na1, nb1), v1 in a.items():
        for (na2, nb2), v2 in b.items():
            na, nb = na1 + na2, nb1 + nb2
            if exp_gt(na, nb, cap):
                continue
            key = (na, nb)
            prod = v1 * v2
            out[key] = (out[key] + prod) if key in out else prod
    return {k: v for k, v in out.items() if not v.is_zero()}


def ser_equal(a: dict, b: dict) -> bool:
    return not ser_add(a, b, -1)


def min_exp_lb(s: dict) -> F | None:
    return min((exp_lb(k[0], k[1]) for k in s), default=None)


# =============================================================================
# 4. Port of the certifier's residual model
# =============================================================================

ONE_LTPS = {(0, 0, 0, 0, 0): SP_ONE}
ONE_RS = {(0, 0): SP_ONE}
RAY_TAYLOR_ORDER = 4       # Taylor order in the shift of w AND of both gradient components (certifier: RAY_TAYLOR_ORDER)
POW_MARGIN = F(4)          # shift powers and cross products are kept up to cap + 4.0 (certifier: RAY_CUT_MARGIN)
XCHECK_MARGIN = F(7)       # higher intermediate cut of the cross-checks (certifier: RAY_XCHECK_CUT_MARGIN)


def build_rt(ser: dict, s_th: int, max_ord: int) -> dict:
    """Taylor table (1/(a! b!)) d_x^a d_y^b of an LTPS series on the ray, a + b <= max_ord
    (`ray_taylor_table` of the certifier)."""
    tab = {(0, 0): ltps_eval_ray(ser, s_th)}
    cur = {0: ser}
    for kk in range(1, max_ord + 1):
        nxt = {}
        for a in range(kk + 1):
            b = kk - a
            if a > 0:
                dx, _ = ltps_dx_dy(cur[b])
                nxt[b] = {ky: vl * F(1, a) for ky, vl in dx.items()}
            else:
                _, dy = ltps_dx_dy(cur[b - 1])
                nxt[b] = {ky: vl * F(1, b) for ky, vl in dy.items()}
            ev = ltps_eval_ray(nxt[b], s_th)
            if ev:
                tab[(a, b)] = ev
        cur = nxt
    return tab


def eval_rt(tab: dict, dx_rs: dict, dy_rs: dict, cap: F, guard: dict, margin: F = None,
            degrees=None, check: bool = True, pows: dict | None = None) -> dict:
    """Re-expansion of a Taylor table at the shifted point (`ray_taylor_eval`). `guard` records the
    certified lower bound of the table exponents so that the intermediate cut `cap + margin`
    (default POW_MARGIN = 4) loses nothing. `degrees`: restrict to the table entries with a + b in
    `degrees` (cross-checks). `check=False` disables the guards (negative controls only).
    `pows` (optional): a cache dict owned by the caller FOR ONE FIXED PAIR (dx_rs, dy_rs); the shift
    powers and cross products are stored under the intermediate cut `cap + margin` and reused by later
    calls with the same pair and the same intermediate cut (identical arithmetic, computed once)."""
    margin = POW_MARGIN if margin is None else margin
    keep0 = degrees is None or 0 in degrees
    res = dict(tab.get((0, 0), {})) if keep0 else {}
    if not dx_rs and not dy_rs:
        return res
    if check:
        for sh_rs in (dx_rs, dy_rs):
            for (na_s, nb_s) in sh_rs:
                assert exp_lb(na_s, nb_s) > 0, f"ray-shift exponent not positive: {(na_s, nb_s)}"
    cut = cap + margin
    store = {"dxp": [dict(ONE_RS)], "dyp": [dict(ONE_RS)], "cross": {}} if pows is None \
        else pows.setdefault(cut, {"dxp": [dict(ONE_RS)], "dyp": [dict(ONE_RS)], "cross": {}})
    dxp, dyp, cross = store["dxp"], store["dyp"], store["cross"]
    max_k = max(a + b for a, b in tab.keys())
    while len(dxp) <= max_k:
        dxp.append(rs_mul(dxp[-1], dx_rs, cut))
        dyp.append(rs_mul(dyp[-1], dy_rs, cut))
    for (a, b), coeff_rs in tab.items():
        if a == 0 and b == 0:
            continue
        lb = min_exp_lb(coeff_rs)
        if check:
            # A dropped power / cross-product term has exponent > cap + margin; multiplied by a table
            # coefficient of exponent >= lb it stays > cap iff lb >= -margin.
            assert lb is not None and lb >= -margin, f"Taylor-table exponent {lb} < -{margin} at {(a, b)}"
            guard["min_table_exponent_lb"] = min(guard.get("min_table_exponent_lb", lb), lb)
        if degrees is not None and (a + b) not in degrees:
            continue
        if (a, b) not in cross:
            cross[(a, b)] = rs_mul(dxp[a], dyp[b], cut)
        res = ser_add(res, rs_mul(coeff_rs, cross[(a, b)], cap))
    return res


def boundary_residuals(g: dict, w6: list, k: int, inc_cap: F, guard: dict,
                       grad_order: int = RAY_TAYLOR_ORDER, detail: dict | None = None) -> tuple[dict, list]:
    """Incidence series and the three Cartesian components of the angle sum on ray k for the six
    sector series w6 (port of the ray block of `certify_corner_caps_mpiv`, exact in R).
    Caps: incidence and shift `inc_cap`, angle `inc_cap - 1`. Taylor order RAY_TAYLOR_ORDER = 4 for w
    and for both gradient components (round R3); `grad_order` != 4 is used ONLY by a negative control.
    `detail` (optional dict) receives the tables, the shift components and the kept series per sheet."""
    ang_cap = inc_cap - 1
    f_list = g["ray_inc"][k]
    wt_tab, wxt_tab, wyt_tab, s_ths = [], [], [], []
    for f in f_list:
        s_th = A1X.s_theta(g, f, k)
        s_ths.append(s_th)
        wx, wy = ltps_dx_dy(w6[f])
        wt_tab.append(build_rt(w6[f], s_th, RAY_TAYLOR_ORDER))
        wxt_tab.append(build_rt(wx, s_th, grad_order))
        wyt_tab.append(build_rt(wy, s_th, grad_order))

    def shifts(Dk, f):
        dx_r, dy_r = {}, {}
        for m in range(3):
            dx_r = ser_add(dx_r, Dk[m], g["b_v"][f][m])
            dy_r = ser_add(dy_r, Dk[m], g["w_v"][f][m])
        return dx_r, dy_r

    two3 = F(2, 3)
    Dk = [{}, {}, {}]
    prev = None
    for _ in range(7):
        Dn = [{}, {}, {}]
        for idx, f in enumerate(f_list):
            dx_r, dy_r = shifts(Dk, f)
            wf = eval_rt(wt_tab[idx], dx_r, dy_r, inc_cap, guard)
            for m in range(3):
                Dn[m] = ser_add(Dn[m], wf, g["n_v"][f][m] * two3)
        prev, Dk = Dk, Dn
    # In exact arithmetic the truncated fixed-point iteration is stationary after 7 sweeps.
    assert all(ser_equal(prev[m], Dk[m]) for m in range(3)), "ray-shift iteration not stationary"
    d_lb = min((lb for lb in (min_exp_lb(Dk[m]) for m in range(3)) if lb is not None), default=None)
    if d_lb is not None:
        guard["min_shift_exponent_lb"] = min(guard.get("min_shift_exponent_lb", d_lb), d_lb)

    inc_rs: dict = {}
    V_tot = [{}, {}, {}]
    kept_l, shift_l = [], []
    for idx, f in enumerate(f_list):
        sig = g["sigma"][f][k]
        dx_r, dy_r = shifts(Dk, f)
        pows: dict = {}                  # shift powers of this sheet (shared by d_x w and d_y w)
        wf = eval_rt(wt_tab[idx], dx_r, dy_r, inc_cap, guard, pows=pows)
        inc_rs = ser_add(inc_rs, wf, sig, keep_zero=True)
        wxr = eval_rt(wxt_tab[idx], dx_r, dy_r, ang_cap, guard, pows=pows)
        wyr = eval_rt(wyt_tab[idx], dx_r, dy_r, ang_cap, guard, pows=pows)
        kept_l.append((wf, wxr, wyr)); shift_l.append((dx_r, dy_r))
        g2r = ser_add(rs_mul(wxr, wxr, ang_cap), rs_mul(wyr, wyr, ang_cap))
        g2r_sq = rs_mul(g2r, g2r, ang_cap)
        # (1 + g2)^(-1/2) = 1 - g2/2 + 3 g2^2/8 + O(g2^3)
        isq = ser_add(ser_add(ONE_RS, g2r, F(-1, 2)), g2r_sq, F(3, 8))
        for m in range(3):
            num_m = ser_add(ser_add({(0, 0): SP.const(g["n_v"][f][m])}, wxr, -g["b_v"][f][m]),
                            wyr, -g["w_v"][f][m])
            V_tot[m] = ser_add(V_tot[m], rs_mul(num_m, isq, ang_cap), sig, keep_zero=True)
    if detail is not None:
        detail.update({"f_list": list(f_list), "s_th": s_ths, "wt": wt_tab, "wxt": wxt_tab, "wyt": wyt_tab,
                       "shifts": shift_l, "kept": kept_l})
    return inc_rs, V_tot


def interior_residual(w_f: dict, dp_f, pde_cap: F) -> dict:
    """Interior numerator P(w) of sector f (port of the PDE block of `certify_corner_caps_mpiv`)."""
    wx, wy = ltps_dx_dy(w_f)
    wxx, wxy = ltps_dx_dy(wx)
    _, wyy = ltps_dx_dy(wy)
    wx2 = ltps_mul(wx, wx, pde_cap + 1)
    wy2 = ltps_mul(wy, wy, pde_cap + 1)
    wxwy = ltps_mul(wx, wy, pde_cap + 1)
    g2 = ser_add(wx2, wy2)
    g2_sq = ltps_mul(g2, g2, pde_cap)
    p1 = ltps_mul(ser_add(ONE_LTPS, wy2), wxx, pde_cap)
    p2 = ltps_mul(wxwy, wxy, pde_cap)
    p3 = ltps_mul(ser_add(ONE_LTPS, wx2), wyy, pde_cap)
    num = ser_add(ser_add(p1, p2, -2), p3, keep_zero=True)
    dp_ser = ser_add(ser_add(ONE_LTPS, g2, F(3, 2)), g2_sq, F(3, 8))
    return ser_add(num, dp_ser, dp_f, keep_zero=True)


# =============================================================================
# 5. The sub-threshold part of the exact surrogate (coefficients from the certifier's exact layer)
# =============================================================================

C2, C3, DP = SP.sym("c2"), SP.sym("c3"), SP.sym("dp")
ORBIT_SYMBOLS = {"w24": ("c2", "c3", "dp"), "w16": ("c3", "dp"), "w6d": ("c2",)}


def _vec_K_poly_over(vecs_by_power: list, i: int, ea: int, eb: int) -> RF:
    """(sum_j vecs_by_power[j][i] t^j) / ((2t - 1)^ea (t + 1)^eb)."""
    return RF(PT([v[i] for v in vecs_by_power]), ea, eb)


def exact_subthreshold_series(ex: dict, b_unit: tuple, dp_sign: dict, orb: str,
                              forcing_modes_only: bool = False,
                              quad_scale: int = 1, bilin_scale: int = 1) -> list:
    """Six sector series of w_{f,sub}^exact for one orbit with formal symbols c2, c3, dp:
        nu2  : c2 B_f r^t sin(t th)                                  (24k, 6d)
        2    : -(dp eps_f / 4) r^2                                   (24k, 16i)
        nu3  : (c3 phi_hom + c2^2 phi_quad) r^(2t-1) trig((2t-1) th) (phi_hom: 24k, 16i)
        nu2+1: c2 dp x_bil r^(t+1) trig((t+1) th)                    (24k)
    with phi_quad = kappa e_Q, kappa = (sum_j kappa_num[j] t^j) / (2t - 1), and
    x_bil = (sum_j bilin_ys[j] t^j) / (t + 1), exactly the objects enclosed by
    `build_exact_ltps_iv` (orbit / symbol incidence as there: c2 on 24k and 6d, c3 on 24k and 16i,
    dp on 24k and 16i, the bilinear term on 24k only).
    With forcing_modes_only=True only the nu2 mode and the pressure paraboloid are kept.
    quad_scale / bilin_scale != 1 are used ONLY by the negative controls."""
    syms = ORBIT_SYMBOLS[orb]
    kappa = RF(PT(list(ex["kappa_num"])), 1, 0)
    w6 = []
    for f in range(6):
        s: dict = {}

        def put(key, val):
            if not val.is_zero():
                s[key] = (s[key] + val) if key in s else val

        if "c2" in syms and b_unit[f] != 0:
            put((0, 1, 0, 1, 1), C2 * b_unit[f])
        if "dp" in syms and dp_sign[orb][f] != 0:
            put((2, 0, 0, 0, 0), DP * F(-dp_sign[orb][f], 4))
        if not forcing_modes_only:
            for kind in (0, 1):
                i = 2 * f + kind
                val = SP_ZERO
                if "c3" in syms:
                    val = val + C3 * ex["phi_hom"][orb][i]
                if "c2" in syms:
                    val = val + (C2 * C2) * (kappa * ex["e_Q"][i]) * quad_scale
                put((-1, 2, -1, 2, kind), val)
                if orb == "w24":
                    put((1, 1, 1, 1, kind),
                        (C2 * DP) * _vec_K_poly_over(ex["bilin_ys"], i, 0, 1) * bilin_scale)
        w6.append(s)
    return w6


# =============================================================================
# 6. Statements (A) and (B)
# =============================================================================

def _collect(series: dict, cap: F, loc: dict, zero_keys: list, nonzero: list) -> None:
    for key, v in series.items():
        na, nb = key[0], key[1]
        if exp_gt(na, nb, cap):
            continue
        rec = dict(loc)
        rec["exponent"] = exp_label(na, nb)
        if len(key) > 2:
            rec["angular_factor"] = ("cos" if key[4] == 0 else "sin") + f"(({exp_label(key[2], key[3])}) theta)"
        if v.is_zero():
            zero_keys.append(rec)
        else:
            rec["exact_value_in_R"] = v.as_json()
            nonzero.append(rec)


def statement_A(g: dict, ex: dict, b_unit: tuple, dp_sign: dict, cap_shift: F,
                orbits: tuple = ("w24", "w16", "w6d"), **series_kw) -> dict:
    out = {}
    guard: dict = {}
    for orb in orbits:
        w6 = exact_subthreshold_series(ex, b_unit, dp_sign, orb, **series_kw)
        zero = {"inc": [], "ang": [], "pde": []}
        nonzero: list = []
        for k in range(4):
            inc_rs, V_tot = boundary_residuals(g, w6, k, INC_CAP + cap_shift, guard)
            _collect(inc_rs, INC_CAP, {"orbit": orb, "ray": k, "row": "incidence"}, zero["inc"], nonzero)
            for m in range(3):
                _collect(V_tot[m], ANG_CAP, {"orbit": orb, "ray": k, "row": f"angle_component_{'xyz'[m]}"},
                         zero["ang"], nonzero)
        for f in range(6):
            dp_f = DP * dp_sign[orb][f] if "dp" in ORBIT_SYMBOLS[orb] else SP_ZERO
            res = interior_residual(w6[f], dp_f, PDE_CAP + cap_shift)
            _collect(res, PDE_CAP, {"orbit": orb, "sector": f, "row": "interior"}, zero["pde"], nonzero)
        out[orb] = {
            "symbols": list(ORBIT_SYMBOLS[orb]),
            "n_subthreshold_coefficients_identically_zero": {kk: len(v) for kk, v in zero.items()},
            "n_nonzero_subthreshold_coefficients": len(nonzero),
            "nonzero_subthreshold_coefficients": nonzero,
            "zero_coefficient_keys": zero,
        }
    out["_guard"] = {kk: str(v) for kk, v in guard.items()}
    return out


def _pt_vec_from_coeff(series3: list, key: tuple, mono: tuple) -> list:
    """Coefficient of `mono` at ray exponent `key` in each of the three components, as K[t]
    polynomials (asserts that no denominator occurs)."""
    out = []
    for m in range(3):
        c = series3[m].get(key, SP_ZERO).coeff(mono)
        assert c.is_zero() or (c.ea == 0 and c.eb == 0), "forcing coefficient is not a polynomial in t"
        out.append(c.n)
    return out


def statement_B(g: dict, ex: dict, b_unit: tuple, dp_sign: dict) -> dict:
    """Coefficient of c2^2 (order nu3 / nu3 - 1) and of c2 dp (order nu2 + 1 / nu2) produced by the
    model on the forcing modes alone, compared identically in K[t] with the closed forms."""
    w6 = exact_subthreshold_series(ex, b_unit, dp_sign, "w24", forcing_modes_only=True)
    guard: dict = {}
    m_quad, m_bil = (2, 0, 0), (1, 0, 1)
    rays = []
    all_ok = True
    for k in range(4):
        inc_rs, V_tot = boundary_residuals(g, w6, k, INC_CAP, guard)
        f_list_k = g["ray_inc"][k]
        U = {f: b_unit[f] * A1X.s_theta(g, f, k) for f in f_list_k}
        C = {f: F(-dp_sign["w24"][f], 4) for f in f_list_k}
        cf_quad = A1X.quad_rhs_V(g, k, U)
        cf_bil = A1X.bilin_rhs_V(g, k, U, C)
        md_quad = _pt_vec_from_coeff(V_tot, (-2, 2), m_quad)      # angle order nu3 - 1 = 2t - 2
        md_bil = _pt_vec_from_coeff(V_tot, (0, 1), m_bil)         # angle order nu2 = t
        inc_quad = inc_rs.get((-1, 2), SP_ZERO).coeff(m_quad)     # incidence order nu3
        inc_bil = inc_rs.get((1, 1), SP_ZERO).coeff(m_bil)        # incidence order nu2 + 1
        quad_equal = all((md_quad[m] - cf_quad[m]).is_zero() for m in range(3))
        bil_equal = all((md_bil[m] - cf_bil[m]).is_zero() for m in range(3))
        # The projected rows used in the 12 x 12 systems (rows 1, 2 of each ray block)
        pr_md_q, pr_cf_q = A1X.project_V(g, k, md_quad), A1X.project_V(g, k, cf_quad)
        pr_md_b, pr_cf_b = A1X.project_V(g, k, md_bil), A1X.project_V(g, k, cf_bil)
        rows_equal = all((x - y).is_zero() for x, y in zip(pr_md_q + pr_md_b, pr_cf_q + pr_cf_b))
        # The literal right-hand-side vectors q and q_bil of the certifier's exact layer
        # (`a1_exact_algebra`: rows 3k, 3k+1, 3k+2 = incidence, angle 1, angle 2 of ray k) against
        # [incidence coefficient, projected angle coefficients] produced by the model.
        assert inc_quad.is_zero() or (inc_quad.ea == 0 and inc_quad.eb == 0)
        assert inc_bil.is_zero() or (inc_bil.ea == 0 and inc_bil.eb == 0)
        q_model = [inc_quad.n, pr_md_q[0], pr_md_q[1]]
        qb_model = [inc_bil.n, pr_md_b[0], pr_md_b[1]]
        q_rows_equal = all((q_model[i] - ex["q_rows"][3 * k + i]).is_zero() for i in range(3))
        qb_rows_equal = all((qb_model[i] - ex["qb_rows"][3 * k + i]).is_zero() for i in range(3))
        # No other sub-threshold forcing exists: every remaining coefficient of the forcing-mode
        # run with exponent <= threshold is linear (c2 at nu2 / nu2 - 1, dp at 2 / 1) or one of the
        # two monomials above.
        allowed_inc = {((0, 1), (1, 0, 0)), ((2, 0), (0, 0, 1)), ((-1, 2), m_quad), ((1, 1), m_bil)}
        allowed_ang = {((-1, 1), (1, 0, 0)), ((1, 0), (0, 0, 1)), ((-2, 2), m_quad), ((0, 1), m_bil)}
        only_expected = True
        for key, v in inc_rs.items():
            if not exp_gt(key[0], key[1], INC_CAP):
                only_expected = only_expected and all((key, mono) in allowed_inc for mono in v.d)
        for m in range(3):
            for key, v in V_tot[m].items():
                if key == (0, 0):
                    # order-0 coefficient: sum_f sigma_f n_f = 0 (Plateau balance of the cone)
                    only_expected = only_expected and v.is_zero()
                    continue
                if not exp_gt(key[0], key[1], ANG_CAP):
                    only_expected = only_expected and all((key, mono) in allowed_ang for mono in v.d)
        ok = (quad_equal and bil_equal and rows_equal and inc_quad.is_zero() and inc_bil.is_zero()
              and only_expected and q_rows_equal and qb_rows_equal)
        all_ok = all_ok and ok
        rays.append({
            "ray": k,
            "quadratic_c2^2_angle_coefficient_equals_closed_form_quad_rhs_V": bool(quad_equal),
            "bilinear_c2*dp_angle_coefficient_equals_closed_form_bilin_rhs_V": bool(bil_equal),
            "projected_rows_equal": bool(rows_equal),
            "model_rows_equal_certifier_exact_layer_q_rows": bool(q_rows_equal),
            "model_rows_equal_certifier_exact_layer_qb_rows": bool(qb_rows_equal),
            "quadratic_incidence_coefficient_identically_zero": bool(inc_quad.is_zero()),
            "bilinear_incidence_coefficient_identically_zero": bool(inc_bil.is_zero()),
            "no_other_subthreshold_forcing_monomial": bool(only_expected),
            "closed_form_quad_rhs_V_xyz_K_poly_in_t": [p.as_json() for p in cf_quad],
            "closed_form_bilin_rhs_V_xyz_K_poly_in_t": [p.as_json() for p in cf_bil],
            "quad_is_nonzero": bool(any(not p.is_zero() for p in cf_quad)),
            "bilin_is_nonzero": bool(any(not p.is_zero() for p in cf_bil)),
            "pressure_pattern_nonzero_on_ray": bool(any(C[f] != 0 for f in f_list_k)),
        })
    return {"all_identities_hold": bool(all_ok), "rays": rays}


def _rf_to_iv(c: RF, mp, nu2_iv):
    v = c.n.to_iv(mp, nu2_iv)
    if c.ea:
        v = v / (2 * nu2_iv - 1) ** c.ea
    if c.eb:
        v = v / (nu2_iv + 1) ** c.eb
    return v


def port_consistency_check(G20A, ex: dict, b_unit: tuple, dp_sign: dict) -> tuple[dict, float]:
    """Compare this exact port with the certifier's own module-level interval helpers on the same
    input: the 24k sub-threshold series with the rational test values c2 = 3/7, c3 = -5/11,
    dp = 2/13. Every certifier output interval must overlap the enclosure of the exact port value
    (evaluated at t = nu2) and differ from it by < 1e-40; keys are compared on the union."""
    mp = G20A.mp
    g_iv = G20A.build_k4_geom_iv()
    nu2_iv = g_iv["nu2"]
    h_th = g_iv["th0"] / 2
    test = {"c2": F(3, 7), "c3": F(-5, 11), "dp": F(2, 13)}
    tol = 1e-40
    stats = {"n_series_compared": 0, "n_keys_compared": 0, "max_abs_diff_ub": 0.0}

    def subst(sp: SP) -> RF:
        acc = RF(0)
        for m, c in sp.d.items():
            w = F(1)
            for name, e in zip(SYMS, m):
                w *= test[name] ** e
            acc = acc + c * w
        return acc

    def to_num(ser: dict) -> dict:
        """exact series (SP coefficients) -> {key: RF} with the test values substituted."""
        out = {k: subst(v) for k, v in ser.items()}
        return {k: v for k, v in out.items() if not v.is_zero()}

    def lift(key):                       # exact key -> certifier key
        return (key[0], key[1], 0, 0, key[2], key[3], key[4]) if len(key) == 5 else (key[0], key[1], 0)

    def to_iv_ser(num: dict) -> dict:
        return {lift(k): _rf_to_iv(v, mp, nu2_iv) for k, v in num.items()}

    def compare(num_exact: dict, cert_iv: dict, what: str) -> None:
        mine = to_iv_ser(num_exact)
        zero = mp.iv.mpf(0)
        for key in set(mine) | set(cert_iv):
            a = mine.get(key, zero)
            b = cert_iv.get(key, zero)
            assert a.a <= b.b and b.a <= a.b, f"port mismatch ({what}) at {key}: exact {a} vs certifier {b}"
            d = G20A.iv_abs_ub(a - b)
            assert d < tol, f"port mismatch ({what}) at {key}: |diff| <= {d}"
            stats["max_abs_diff_ub"] = max(stats["max_abs_diff_ub"], d)
            stats["n_keys_compared"] += 1
        stats["n_series_compared"] += 1

    w6 = exact_subthreshold_series(ex, b_unit, dp_sign, "w24")
    for f in range(6):
        w_num = to_num(w6[f])
        if not w_num:
            continue
        w_sp = {k: SP.const(v) for k, v in w_num.items()}
        w_iv = to_iv_ser(w_num)
        wx, wy = ltps_dx_dy(w_sp)
        wx_iv, wy_iv = G20A.ltps_dx_dy(g_iv, w_iv)
        compare(to_num(wx), wx_iv, f"dx sector {f}")
        compare(to_num(wy), wy_iv, f"dy sector {f}")
        wxx, wxy = ltps_dx_dy(wx)
        wxx_iv, wxy_iv = G20A.ltps_dx_dy(g_iv, wx_iv)
        compare(to_num(wxx), wxx_iv, f"dxx sector {f}")
        compare(to_num(wxy), wxy_iv, f"dxy sector {f}")
        for cap_q, cap_f in ((F(7, 4), 1.75), (F(71, 20), 3.55)):
            pr = ltps_mul(wx, wy, cap_q)
            pr_iv, _ = G20A.ltps_mul_trunc(g_iv, wx_iv, wy_iv, cap_f)
            compare(to_num(pr), pr_iv, f"wx*wy cap {cap_f} sector {f}")
        for s_th in (-1, 1):
            th_r = -h_th if s_th < 0 else h_th
            rays_exact = {}
            for name, ser_sp, ser_iv in (("w", w_sp, w_iv), ("wx", wx, wx_iv), ("wy", wy, wy_iv), ("wxy", wxy, wxy_iv)):
                ev = ltps_eval_ray(ser_sp, s_th)
                ev_iv = G20A.ltps_eval_ray(g_iv, ser_iv, th_r)
                compare(to_num(ev), ev_iv, f"ray eval {name} sector {f} s_th {s_th}")
                rays_exact[name] = (ev, ev_iv)
            for cap_q, cap_f in ((F(11, 4), 2.75), (F(91, 20), 4.55)):
                pr = rs_mul(rays_exact["w"][0], rays_exact["wx"][0], cap_q)
                pr_iv, _ = G20A.rs_mul_trunc(g_iv, rays_exact["w"][1], rays_exact["wx"][1], cap_f)
                compare(to_num(pr), pr_iv, f"ray product cap {cap_f} sector {f} s_th {s_th}")
    assert stats["n_keys_compared"] > 0
    return {
        "certifier_helpers_compared": ["ltps_dx_dy", "ltps_mul_trunc", "ltps_eval_ray", "rs_mul_trunc"],
        "test_values": {k: str(v) for k, v in test.items()},
        "n_series_compared": stats["n_series_compared"],
        "n_keys_compared": stats["n_keys_compared"],
        "all_intervals_overlap_and_abs_diff_below": tol,
        "consistent": True,
    }, stats["max_abs_diff_ub"]


def _certifier_block(lines: list, first_marker: str, start_marker: str, end_marker: str) -> str:
    """Dedented source text of `certify_corner_caps_mpiv` from the first line containing
    `start_marker` at or after the first line containing `first_marker`, up to (excluding) the next
    line containing `end_marker`."""
    import textwrap
    i = next(idx for idx, ln in enumerate(lines) if first_marker in ln)
    i0 = next(idx for idx in range(i, len(lines)) if start_marker in lines[idx])
    i1 = next(idx for idx in range(i0 + 1, len(lines)) if end_marker in lines[idx])
    return textwrap.dedent("\n".join(lines[i0:i1])) + "\n"


def certifier_source_check(G20A, ex: dict, b_unit: tuple, dp_sign: dict) -> tuple[dict, float]:
    """End-to-end fidelity check of the port: execute the certifier's own source text of the ray
    block (extracted from `certify_corner_caps_mpiv`, unmodified) and of the interior block
    (extracted from the shared routine `cap_pde_numerator_enclosure`, unmodified; round R2) in
    169-bit mpmath.iv on the sub-threshold series of all three orbits (rational test values
    c2 = 3/7, c3 = -5/11, dp = 2/13; certifier caps 4.55 / 3.55 / 2.55) and compare EVERY
    coefficient of its incidence series, angle-sum components and interior numerator with the
    exact port evaluated at t = nu2 (union of keys, interval overlap, |difference| < 1e-40)."""
    import hashlib
    import inspect
    mp = G20A.mp
    g_iv = G20A.build_k4_geom_iv()
    gx = ex["gx"]
    nu2_iv = g_iv["nu2"]
    lines = inspect.getsource(G20A.certify_corner_caps_mpiv).splitlines()
    ray_src = _certifier_block(lines, "Symbolic 3-sector boundary cancellation on every active ray",
                               'f_list = g["ray_inc"][k]',
                               "Sub-threshold boundary residual coefficients are exactly zero")
    pde_src = _interior_block_source(G20A)
    ray_code = compile(ray_src, "<certify_corner_caps_mpiv: ray block>", "exec")
    pde_code = compile(pde_src, "<cap_pde_numerator_enclosure: interior block>", "exec")
    nu_cut = 4.55
    assert F(91, 20) == INC_CAP + CERTIFIER_CAP_SHIFT
    test = {"c2": F(3, 7), "c3": F(-5, 11), "dp": F(2, 13)}
    tol = 1e-40
    stats = {"n_keys": 0, "n_nonzero_above_threshold": 0, "n_series": 0, "max_abs_diff_ub": 0.0}

    def subst(sp: SP) -> RF:
        acc = RF(0)
        for m, c in sp.d.items():
            w = F(1)
            for name, e in zip(SYMS, m):
                w *= test[name] ** e
            acc = acc + c * w
        return acc

    def to_num(ser: dict) -> dict:
        out = {k: subst(v) for k, v in ser.items()}
        return {k: v for k, v in out.items() if not v.is_zero()}

    def lift(key):
        return (key[0], key[1], 0, 0, key[2], key[3], key[4]) if len(key) == 5 else (key[0], key[1], 0)

    def compare(exact_ser: dict, cert_iv: dict, thr: F, what: str) -> None:
        mine = {lift(k): (_rf_to_iv(v, mp, nu2_iv), k) for k, v in to_num(exact_ser).items()}
        zero = mp.iv.mpf(0)
        for key in set(mine) | set(cert_iv):
            a = mine[key][0] if key in mine else zero
            b = cert_iv.get(key, zero)
            assert a.a <= b.b and b.a <= a.b, f"certifier-source mismatch ({what}) at {key}: exact {a} vs certifier {b}"
            d = G20A.iv_abs_ub(a - b)
            assert d < tol, f"certifier-source mismatch ({what}) at {key}: |diff| <= {d}"
            stats["max_abs_diff_ub"] = max(stats["max_abs_diff_ub"], d)
            stats["n_keys"] += 1
            if key in mine and exp_gt(key[0], key[1], thr):
                stats["n_nonzero_above_threshold"] += 1
        stats["n_series"] += 1

    for orb in ("w24", "w16", "w6d"):
        w6 = exact_subthreshold_series(ex, b_unit, dp_sign, orb)
        w_sp = [{k: SP.const(v) for k, v in to_num(sec).items()} for sec in w6]
        w_lo = [{lift(k): _rf_to_iv(subst(v), mp, nu2_iv) for k, v in sec.items()} for sec in w_sp]
        wx_lo, wy_lo, d2 = [], [], []
        for f in range(6):
            wx, wy = G20A.ltps_dx_dy(g_iv, w_lo[f])
            wxx, wxy = G20A.ltps_dx_dy(g_iv, wx)
            _, wyy = G20A.ltps_dx_dy(g_iv, wy)
            wx_lo.append(wx); wy_lo.append(wy); d2.append((wxx, wxy, wyy))
        # --- ray block of the certifier, executed from its own source text ---
        for k in range(4):
            ns = dict(vars(G20A))
            ns.update({"g": g_iv, "k": k, "h_th": g_iv["th0"] / 2, "w_lo": w_lo, "wx_lo": wx_lo,
                       "wy_lo": wy_lo, "NU_CUT": nu_cut, "ANG_CUT": nu_cut - 1.0})
            exec(ray_code, ns)
            guard: dict = {}
            inc_x, V_x = boundary_residuals(gx, w_sp, k, INC_CAP + CERTIFIER_CAP_SHIFT, guard)
            compare(inc_x, ns["inc_rs"], INC_CAP, f"incidence {orb} ray {k}")
            for m in range(3):
                compare(V_x[m], ns["V_tot"][m], ANG_CAP, f"angle {orb} ray {k} component {m}")
        # --- interior block of the certifier, executed from its own source text ---
        for f in range(6):
            dp_q = test["dp"] * dp_sign[orb][f] if "dp" in ORBIT_SYMBOLS[orb] else F(0)
            ns = dict(vars(G20A))
            ns.update({"g": g_iv, "wx": wx_lo[f], "wy": wy_lo[f], "wxx": d2[f][0], "wxy": d2[f][1],
                       "wyy": d2[f][2], "PDE_CUT": nu_cut - 2.0,
                       "dp_f": mp.iv.mpf(dp_q.numerator) / mp.iv.mpf(dp_q.denominator)})
            exec(pde_code, ns)
            res_x = interior_residual(w_sp[f], SP.const(dp_q), PDE_CAP + CERTIFIER_CAP_SHIFT)
            compare(res_x, ns["pde_res"], PDE_CAP, f"interior {orb} sector {f}")
    assert stats["n_nonzero_above_threshold"] > 0
    return {
        "certifier_function": "s20v2_gate20a2a_certify_surrogate.py::certify_corner_caps_mpiv",
        "interior_block_function": "s20v2_gate20a2a_certify_surrogate.py::cap_pde_numerator_enclosure "
                                   "(shared by the real-sector and the complex-polydisk tail paths)",
        "ray_block_source_sha256": hashlib.sha256(ray_src.encode("utf-8")).hexdigest(),
        "ray_block_source_lines": len(ray_src.splitlines()),
        "interior_block_source_sha256": hashlib.sha256(pde_src.encode("utf-8")).hexdigest(),
        "interior_block_source_lines": len(pde_src.splitlines()),
        "caps": {"NU_CUT": "4.55", "ANG_CUT": "3.55", "PDE_CUT": "2.55"},
        "test_values": {k: str(v) for k, v in test.items()},
        "orbits": ["w24", "w16", "w6d"], "rays_per_orbit": 4, "sectors_per_orbit": 6,
        "n_series_compared": stats["n_series"],
        "n_coefficients_compared": stats["n_keys"],
        "n_nonzero_coefficients_above_thresholds_compared": stats["n_nonzero_above_threshold"],
        "all_intervals_overlap_and_abs_diff_below": tol,
        "consistent": True,
    }, stats["max_abs_diff_ub"]


def _interior_block_source(G20A) -> str:
    """Source text of the interior numerator block of the shared routine
    `cap_pde_numerator_enclosure` (products, tails, retained series `pde_res`)."""
    import inspect
    lines = inspect.getsource(G20A.cap_pde_numerator_enclosure).splitlines()
    return _certifier_block(lines, "Exact PDE numerator P(w) =",
                            "wx2, t_wx2 = ltps_mul_trunc(g, wx, wx, PDE_CUT + 1.0, with_modes=True)",
                            "1) Verify ALL terms with nu <= 0.75 vanish identically")


# Charge lines of the shared routine (each must occur exactly once in its source).
_CHARGE_LINES = {
    "B1_tail_T1": "C_B1 = W_T1 * S_T1",
    "B2_mixed_tail_2_T2": "C_B2 = W_T2 * S_T2",
    "B3_tail_T3": "C_B3 = W_T3 * S_T3",
    "C_squared_energy_tail": "C_C = W_TG * S_TG",
    "D_hessian_of_first_tails": "C_D = W_HESS * d2_lo * S_HESS",
    "E_pressure_of_first_tails": "C_E = W_PRESS * d_abs * S_PRESS",
    "F_cubic_remainder": "C_F = d_abs * (g_sc ** 6) / rem_den * (R_dom ** ex_rem)",
    "G_high_order_part": "C_G = mp.iv.mpf(CAP_W_HI_D2) * d2_hi_scaled \\",
    "total": "C_pde = C_ret + C_B + C_C + C_D + C_E + C_F + C_G",
}
_PIECES = ("A_retained_series", "B1_tail_T1", "B2_mixed_tail_2_T2", "B3_tail_T3", "C_squared_energy_tail",
           "D_hessian_of_first_tails", "E_pressure_of_first_tails", "F_cubic_remainder", "G_high_order_part")


def interior_tail_path_check(G20A, ex: dict, b_unit: tuple, dp_sign: dict) -> dict:
    """Amendment log, round R2 (checks 1-3): source and arithmetic checks of the interior tail
    accounting on BOTH tail paths (see the module docstring). Everything is evaluated through the
    certifier's own code: the shared routine `cap_pde_numerator_enclosure` (called as the two paths
    call it) and its own interior source block (for the signed kept series)."""
    import ast
    import hashlib
    import inspect
    mp = G20A.mp
    g_iv = G20A.build_k4_geom_iv()
    nu2_iv = g_iv["nu2"]
    iv = mp.iv.mpf

    def mid(x):
        """Midpoint of an interval as a 50-digit mpf."""
        return (mp.mpf(x.a) + mp.mpf(x.b)) / 2

    nu2_m = mid(nu2_iv)
    PDE_CUT = G20A.CAP_PDE_CUT

    # ------------------------------------------------------------------ source checks
    routine_lines, routine_line0 = inspect.getsourcelines(G20A.cap_pde_numerator_enclosure)
    routine_src = "".join(routine_lines)
    real_lines, real_line0 = inspect.getsourcelines(G20A.certify_corner_caps_mpiv)
    real_src = "".join(real_lines)
    s21_path = SCRIPT_DIR / "s21_gate20a2b_certify_inverse.py"
    s21_text = s21_path.read_text()
    s21_fn = next(n for n in ast.walk(ast.parse(s21_text))
                  if isinstance(n, ast.FunctionDef) and n.name == "certify_cap_pde_d3_polydisk_iv")
    cx_src = ast.get_source_segment(s21_text, s21_fn)

    def call_line(src: str, line0: int, needle: str) -> int:
        hits = [i for i, ln in enumerate(src.splitlines()) if needle in ln and not ln.lstrip().startswith("#")]
        assert len(hits) == 1, f"expected exactly one call `{needle}`, found {len(hits)}"
        return line0 + hits[0]

    real_call = call_line(real_src, real_line0, "cap_pde_numerator_enclosure(")
    cx_call = call_line(cx_src, s21_fn.lineno, "G20A.cap_pde_numerator_enclosure(")
    # neither path multiplies interior products itself (all products and tails are in the routine):
    for name, src in (("real sector", real_src), ("complex polydisk", cx_src)):
        code_lines = [ln for ln in src.splitlines() if not ln.lstrip().startswith("#")]
        assert not any("PDE_CUT + 1.0" in ln for ln in code_lines), f"{name}: own first-product truncation"
        assert not any("ltps_mul_trunc(" in ln and "PDE_CUT" in ln for ln in code_lines), f"{name}: own interior product"
    assert "ltps_mul_trunc(" not in cx_src, "complex polydisk path multiplies series itself"
    cx_call_txt = cx_src[cx_src.index("G20A.cap_pde_numerator_enclosure("):]
    cx_call_txt = cx_call_txt[:cx_call_txt.index(")\n") + 1]
    assert all(kw in cx_call_txt for kw in ("c_log=", "im_th=", "ang_fac=")), "complex call without complex-domain arguments"
    charge_locs = {}
    for name, needle in _CHARGE_LINES.items():
        hits = [i for i, ln in enumerate(routine_lines) if ln.strip() == needle]
        assert len(hits) == 1, f"charge line for {name} not unique in the routine: {len(hits)}"
        charge_locs[name] = routine_line0 + hits[0]
    weights = {"CAP_W_T1": G20A.CAP_W_T1, "CAP_W_T2": G20A.CAP_W_T2, "CAP_W_T3": G20A.CAP_W_T3,
               "CAP_W_TG": G20A.CAP_W_TG, "CAP_W_HESS": G20A.CAP_W_HESS, "CAP_W_PRESS": G20A.CAP_W_PRESS}
    assert G20A.CAP_W_T1 >= 1 and G20A.CAP_W_T2 >= 2 and G20A.CAP_W_T3 >= 1 and G20A.CAP_W_HESS >= 1
    assert F(G20A.CAP_W_PRESS) > F(3, 2)
    block_src = _interior_block_source(G20A)
    block_code = compile(block_src, "<cap_pde_numerator_enclosure: interior block>", "exec")

    # ------------------------------------------------------------------ test series and domains
    def q_iv(x) -> "mp.iv.mpf":
        x = F(x)
        return iv(x.numerator) / iv(x.denominator)

    h_th = g_iv["th0"] / 2
    domains = {
        # real sector of the size used by Gate 20A-2A (R_sec = 1.55 * 1.8e-7, half-angle h_th + 1e-4)
        "real sector": {"R": iv("2.79e-7"), "h": h_th + iv(G20A.CAP_TH_EXT), "kw": {}},
        # complex domain of the size used by Gate 20A-2B, with the uniform angular factor cosh(16 im_th)
        "complex polydisk": {"R": iv("2.4e-7"), "h": h_th + iv(G20A.CAP_TH_EXT) + iv("0.21"),
                             "kw": {"c_log": iv("0.19"), "im_th": iv("0.205"),
                                    "ang_fac": (mp.iv.exp(iv(G20A.CAP_MODE_UNIFORM) * iv("0.205"))
                                                + mp.iv.exp(-iv(G20A.CAP_MODE_UNIFORM) * iv("0.205"))) / iv(2)}},
        # the same complex domain with per-term angular factors only (floor 1): the envelope is then
        # sharp enough for the negative controls (the floor cosh(16 im_th) only enlarges every charge)
        "complex polydisk (per-term angular factors)": {
            "R": iv("2.4e-7"), "h": h_th + iv(G20A.CAP_TH_EXT) + iv("0.21"),
            "kw": {"c_log": iv("0.19"), "im_th": iv("0.205"), "ang_fac": iv(1)}},
    }
    hi_term = {(5, 0, 0, 0, 5, 0, 0): q_iv(F(1, 4))}                       # r^5 cos(5 theta), exponent > 4.55
    series = {
        # mixed-tail series: 2 beta x y + alpha Im z^{nu2+1}; the leading discarded pairs are in T_2
        "mixed_tail": {"w_lo": {(2, 0, 0, 0, 2, 0, 1): q_iv(F(1, 8)), (1, 1, 0, 0, 1, 1, 1): q_iv(F(1, 64))},
                       "w_hi": dict(hi_term), "d": q_iv(0)},
        # pressure series: -(d/4) r^2 + harmonic modes nu2 and 2 nu2 (first-product tails nonzero, d != 0)
        "pressure_tail": {"w_lo": {(2, 0, 0, 0, 0, 0, 0): q_iv(F(-3, 80)), (0, 1, 0, 0, 0, 1, 1): q_iv(F(1, 5)),
                                   (0, 2, 0, 0, 0, 2, 0): q_iv(F(1, 3))},
                          "w_hi": dict(hi_term), "d": q_iv(F(3, 20))},
        # the same with a negative pressure coefficient (endpoint handling of |d|)
        "pressure_tail_negative_d": {"w_lo": {(2, 0, 0, 0, 0, 0, 0): q_iv(F(3, 80)), (0, 1, 0, 0, 0, 1, 1): q_iv(F(1, 5)),
                                              (0, 2, 0, 0, 0, 2, 0): q_iv(F(1, 3))},
                                     "w_hi": dict(hi_term), "d": q_iv(F(-3, 20))},
    }
    # exact sub-threshold series of the 24k orbit at rational test values (one sector with d != 0, one with d = 0)
    test = {"c2": F(3, 7), "c3": F(-5, 11), "dp": F(2, 13)}

    def subst(sp: SP) -> RF:
        acc = RF(0)
        for m, c in sp.d.items():
            w = F(1)
            for name, e in zip(SYMS, m):
                w *= test[name] ** e
            acc = acc + c * w
        return acc

    w6 = exact_subthreshold_series(ex, b_unit, dp_sign, "w24")
    for f in (1, 3):
        ser = {}
        for k, v in w6[f].items():
            c = subst(v)
            if not c.is_zero():
                ser[(k[0], k[1], 0, 0, k[2], k[3], k[4])] = _rf_to_iv(c, mp, nu2_iv)
        series[f"exact_subthreshold_w24_sector{f}"] = {
            "w_lo": ser, "w_hi": dict(hi_term), "d": q_iv(test["dp"] * dp_sign["w24"][f])}
    assert series["exact_subthreshold_w24_sector1"]["d"].a != 0 and series["exact_subthreshold_w24_sector3"]["d"].b == 0

    # ------------------------------------------------------------------ pointwise evaluation (50 digits)
    def ev(s: dict, r, th):
        lr = mp.log(r)
        tot = mp.mpf(0)
        for (na, nb, p, q, ma, mb, k), v in s.items():
            m = ma + mb * nu2_m
            tot += mid(v) * mp.exp((na + nb * nu2_m) * lr) * (lr ** p) * (th ** q) * (mp.cos(m * th) if k == 0 else mp.sin(m * th))
        return tot

    def numerator(d1, d2, dm, r, th):
        wx, wy = ev(d1[0], r, th), ev(d1[1], r, th)
        wxx, wxy, wyy = ev(d2[0], r, th), ev(d2[1], r, th), ev(d2[2], r, th)
        return (1 + wy * wy) * wxx - 2 * wx * wy * wxy + (1 + wx * wx) * wyy + dm * mp.power(1 + wx * wx + wy * wy, mp.mpf(3) / 2)

    def derivs(w: dict):
        wx, wy = G20A.ltps_dx_dy(g_iv, w)
        wxx, wxy = G20A.ltps_dx_dy(g_iv, wx)
        _, wyy = G20A.ltps_dx_dy(g_iv, wy)
        return (wx, wy), (wxx, wxy, wyy)

    def sample_points(dom: dict) -> list:
        R, h = mp.mpf(dom["R"].a), mp.mpf(dom["h"].a)
        pts = []
        if not dom["kw"]:
            for rf in ("1", "0.5", "0.1", "0.001"):
                for tf in ("-1", "-0.73", "-0.5", "-0.25", "0", "0.25", "0.5", "0.73", "1"):
                    pts.append((R * mp.mpf(rf), h * mp.mpf(tf)))
        else:
            c_log, im_th = mp.mpf(dom["kw"]["c_log"].a), mp.mpf(dom["kw"]["im_th"].a)
            for rf in ("1", "0.3", "0.001"):
                for af in (-1, 0, 1):
                    for imf in (-1, 0, 1):
                        th_im = im_th * imf
                        re_max = mp.sqrt(h * h - th_im * th_im)
                        for tf in ("-1", "-0.6", "0", "0.6", "1"):
                            pts.append((R * mp.mpf(rf) * mp.exp(1j * c_log * af), mp.mpc(re_max * mp.mpf(tf), th_im)))
        return pts

    def pieces_at(sr: dict, blk: dict, d1, d2, d1f, d2f, r, th) -> dict:
        """Signed pieces of the exact identity at one point (kept series from the certifier block)."""
        dm = mid(sr["d"])
        wx, wy = ev(d1[0], r, th), ev(d1[1], r, th)
        wxx, wxy, wyy = ev(d2[0], r, th), ev(d2[1], r, th), ev(d2[2], r, th)
        wx2, wy2, wxwy = ev(blk["wx2"], r, th), ev(blk["wy2"], r, th), ev(blk["wxwy"], r, th)
        txx, tyy, txy = wx * wx - wx2, wy * wy - wy2, wx * wy - wxwy
        G, E = wx2 + wy2, txx + tyy
        s = G + E
        return {
            "A_retained_series": ev(blk["pde_res"], r, th),
            "B1_tail_T1": (1 + wy2) * wxx - ev(blk["p1"], r, th),
            "B2_mixed_tail_2_T2": -2 * (wxwy * wxy - ev(blk["p2"], r, th)),
            "B3_tail_T3": (1 + wx2) * wyy - ev(blk["p3"], r, th),
            "C_squared_energy_tail": mp.mpf(3) / 8 * dm * (G * G - ev(blk["g2_sq"], r, th)),
            "D_hessian_of_first_tails": tyy * wxx - 2 * txy * wxy + txx * wyy,
            "E_pressure_of_first_tails": dm * ((mp.mpf(3) / 2 + mp.mpf(3) / 4 * G) * E + mp.mpf(3) / 8 * E * E),
            "F_cubic_remainder": dm * (mp.power(1 + s, mp.mpf(3) / 2) - 1 - mp.mpf(3) / 2 * s - mp.mpf(3) / 8 * s * s),
            "G_high_order_part": numerator(d1f, d2f, dm, r, th) - numerator(d1, d2, dm, r, th),
            "_N_direct": numerator(d1f, d2f, dm, r, th),
            # size of the quantities the pieces are formed from (for the rounding floor below)
            "_H": abs(wxx) + 2 * abs(wxy) + abs(wyy) + abs(dm)
                  + abs(ev(d2f[0], r, th)) + 2 * abs(ev(d2f[1], r, th)) + abs(ev(d2f[2], r, th)),
        }

    prepared = {}
    for sname, sr in series.items():
        d1, d2 = derivs(sr["w_lo"])
        w_full = dict(sr["w_lo"]); w_full.update(sr["w_hi"])
        d1f, d2f = derivs(w_full)
        ns = dict(vars(G20A))
        ns.update({"g": g_iv, "wx": d1[0], "wy": d1[1], "wxx": d2[0], "wxy": d2[1], "wyy": d2[2],
                   "PDE_CUT": PDE_CUT, "dp_f": sr["d"]})
        exec(block_code, ns)
        blk = {k: ns[k] for k in ("wx2", "wy2", "wxwy", "g2_sq", "p1", "p2", "p3", "pde_res")}
        n_tail = {k: len(ns[k]) for k in ("t_wx2", "t_wy2", "t_wxwy", "t_g2sq", "tp1", "tp2", "tp3")}
        prepared[sname] = (d1, d2, d1f, d2f, blk, n_tail)

    # Comparisons |piece| <= charge are made up to the relative factor 1 + 1e-30 and the absolute rounding
    # floor 1e-40 * H of the 50-digit evaluation (a piece that vanishes identically, e.g. a tail with no
    # discarded pair, evaluates to rounding noise of relative size ~ 1e-50 against a zero charge).
    one_eps = mp.mpf(1) + mp.mpf(10) ** (-30)
    noise = mp.mpf(10) ** (-40)
    id_tol = mp.mpf(10) ** (-32)

    def evaluate(routine, sname: str, dname: str) -> dict:
        """Run `routine` (the shared routine or a mutated copy) on one series / domain and compare
        every signed piece with the constant charged for it; returns the worst ratios."""
        sr, dom = series[sname], domains[dname]
        d1, d2, d1f, d2f, blk, n_tail = prepared[sname]
        enc = routine(g_iv, sr["w_lo"], sr["w_hi"], sr["d"], dom["R"], dom["h"], **dom["kw"])
        acc = enc["accounting"]
        con = acc["contributions_to_C_pde_ub"]
        c_sub, c_pde = mp.mpf(acc["C_sub_ub"]), mp.mpf(acc["C_pde_ub"])
        worst = {k: mp.mpf(0) for k in _PIECES + ("total",)}
        violated: set = set()
        id_err = {"signed_identity": mp.mpf(0), "mixed_coefficient_minus_1": mp.mpf(0), "pressure_piece_dropped": mp.mpf(0)}
        for r, th in sample_points(dom):
            pc = pieces_at(sr, blk, d1, d2, d1f, d2f, r, th)
            n_dir = pc.pop("_N_direct")
            floor = noise * pc.pop("_H")
            scale = sum(abs(v) for v in pc.values()) + floor + mp.mpf(10) ** (-300)
            tot = sum(pc.values())
            id_err["signed_identity"] = max(id_err["signed_identity"], abs(tot - n_dir) / scale)
            # the same sum with the mixed coefficient -1 (pc holds -2 T_2) / without the pressure piece:
            id_err["mixed_coefficient_minus_1"] = max(id_err["mixed_coefficient_minus_1"],
                                                      abs(tot - pc["B2_mixed_tail_2_T2"] / 2 - n_dir) / scale)
            id_err["pressure_piece_dropped"] = max(id_err["pressure_piece_dropped"],
                                                   abs(tot - pc["E_pressure_of_first_tails"] - n_dir) / scale)
            r25, r09 = abs(r) ** mp.mpf("2.5"), abs(r) ** mp.mpf("0.9")
            for k in _PIECES:
                rhs = mp.mpf(con[k]) * r25 + (c_sub * r09 if k == "A_retained_series" else 0)
                lhs = abs(pc[k])
                if lhs > rhs * one_eps + floor:
                    violated.add(k)
                if lhs > floor:
                    worst[k] = max(worst[k], lhs / rhs) if rhs > 0 else mp.inf
            rhs = c_pde * r25 + c_sub * r09
            if abs(n_dir) > rhs * one_eps + floor:
                violated.add("total")
            if abs(n_dir) > floor:
                worst["total"] = max(worst["total"], abs(n_dir) / rhs) if rhs > 0 else mp.inf
        return {"worst": worst, "violated": violated, "id_err": id_err, "acc": acc, "n_tail": n_tail,
                "premises": enc["premises"]}

    # ------------------------------------------------------------------ positive tests (the actual routine)
    results = {}
    n_points = {dn: len(sample_points(dom)) for dn, dom in domains.items()}
    for sname in series:
        for dname in domains:
            res = evaluate(G20A.cap_pde_numerator_enclosure, sname, dname)
            assert not res["violated"], f"interior envelope violated ({sname}, {dname}): {sorted(res['violated'])}"
            assert res["id_err"]["signed_identity"] < id_tol, \
                f"exact identity fails at a sample point ({sname}, {dname}): {res['id_err']['signed_identity']}"
            d_zero = bool(series[sname]["d"].a == 0 and series[sname]["d"].b == 0)
            con = res["acc"]["contributions_to_C_pde_ub"]
            assert res["acc"]["pressure_part_is_zero"] == d_zero
            assert (con["E_pressure_of_first_tails"] == 0.0 and con["F_cubic_remainder"] == 0.0) == d_zero
            results[f"{sname} | {dname}"] = {
                "n_sample_points": n_points[dname],
                "n_tail_entries": res["n_tail"],
                "pressure_coefficient_is_zero": d_zero,
                "signed_identity_max_relative_defect": float(res["id_err"]["signed_identity"]),
                "max_ratio_piece_over_charge": {k: float(v) for k, v in res["worst"].items()},
                "all_pieces_within_their_charges": True,
                "premises_hold": all(v["holds"] for v in res["premises"].values()),
            }
    # sharpness that the controls rely on (mixed tail more than half charged; pressure piece nonzero)
    sharp = {
        "real sector": results["mixed_tail | real sector"]["max_ratio_piece_over_charge"]["B2_mixed_tail_2_T2"],
        "complex polydisk (per-term angular factors)":
            results["mixed_tail | complex polydisk (per-term angular factors)"]["max_ratio_piece_over_charge"]["B2_mixed_tail_2_T2"],
    }
    assert all(v > 0.5 for v in sharp.values()), f"mixed-tail test series not sharp: {sharp}"

    # ------------------------------------------------------------------ negative controls
    controls = {}
    # (i) the signed identity with a wrong mixed coefficient / without the pressure piece must fail the
    #     acceptance test of the positive runs (relative defect < 1e-32) by at least ten orders of magnitude
    ctl_tol = id_tol * mp.mpf(10) ** 10
    for dname in domains:
        res_m = evaluate(G20A.cap_pde_numerator_enclosure, "mixed_tail", dname)
        res_p = evaluate(G20A.cap_pde_numerator_enclosure, "pressure_tail", dname)
        controls[f"identity_with_mixed_coefficient_minus_1 | {dname}"] = {
            "max_relative_defect": float(res_m["id_err"]["mixed_coefficient_minus_1"]),
            "acceptance_tolerance": float(id_tol),
            "detected": bool(res_m["id_err"]["mixed_coefficient_minus_1"] > ctl_tol)}
        controls[f"identity_without_pressure_piece | {dname}"] = {
            "max_relative_defect": float(res_p["id_err"]["pressure_piece_dropped"]),
            "acceptance_tolerance": float(id_tol),
            "detected": bool(res_p["id_err"]["pressure_piece_dropped"] > ctl_tol)}

    # (ii) source mutations of the shared routine, executed on both domains
    def mutated(old: str, new: str, consts: dict | None = None):
        assert routine_src.count(old) == 1, f"mutation target not unique: {old}"
        ns = dict(vars(G20A))
        ns.update(consts or {})
        exec(compile(routine_src.replace(old, new), "<mutated cap_pde_numerator_enclosure>", "exec"), ns)
        return ns["cap_pde_numerator_enclosure"]

    mut_mixed = mutated("    C_B2 = W_T2 * S_T2\n", "    C_B2 = S_T2\n")
    mut_press = mutated("    C_E = W_PRESS * d_abs * S_PRESS\n", "    C_E = iv0\n")
    for dname in ("real sector", "complex polydisk (per-term angular factors)"):
        res = evaluate(mut_mixed, "mixed_tail", dname)
        controls[f"mixed_tail_charged_once | {dname}"] = {
            "mutation": "C_B2 = W_T2 * S_T2  ->  C_B2 = S_T2",
            "max_ratio_2T2_over_charge": float(res["worst"]["B2_mixed_tail_2_T2"]),
            "violated_pieces": sorted(res["violated"]),
            "detected": bool("B2_mixed_tail_2_T2" in res["violated"])}
    for dname in domains:
        for sname in ("pressure_tail", "pressure_tail_negative_d"):
            res = evaluate(mut_press, sname, dname)
            controls[f"pressure_charge_removed | {sname} | {dname}"] = {
                "mutation": "C_E = W_PRESS * d_abs * S_PRESS  ->  C_E = 0",
                "violated_pieces": sorted(res["violated"]),
                "detected": bool("E_pressure_of_first_tails" in res["violated"])}
    # (iii) the routine's own executable guards (both domains)
    for cname, consts, sname in (("guard_CAP_W_T2_equal_1", {"CAP_W_T2": 1}, "mixed_tail"),
                                 ("guard_CAP_W_PRESS_equal_1.49", {"CAP_W_PRESS": "1.49"}, "pressure_tail")):
        fn = mutated("    C_B2 = W_T2 * S_T2\n", "    C_B2 = W_T2 * S_T2\n", consts)
        for dname in ("real sector", "complex polydisk"):
            sr, dom = series[sname], domains[dname]
            try:
                fn(g_iv, sr["w_lo"], sr["w_hi"], sr["d"], dom["R"], dom["h"], **dom["kw"])
                stopped, msg = False, ""
            except AssertionError as exc:
                stopped, msg = True, str(exc).split(":")[0][:120]
            controls[f"{cname} | {dname}"] = {"constants": {k: str(v) for k, v in consts.items()},
                                              "assertion": msg, "detected": stopped}
    all_detected = all(v["detected"] for v in controls.values())
    assert all_detected, f"undetected negative control: {[k for k, v in controls.items() if not v['detected']]}"

    return {
        "amendment_log": "docs/specs/S20v2_A1_amendment_log.md (round R2, checks 1-3)",
        "shared_routine": "s20v2_gate20a2a_certify_surrogate.py::cap_pde_numerator_enclosure",
        "shared_routine_source_sha256": hashlib.sha256(routine_src.encode("utf-8")).hexdigest(),
        "shared_routine_first_line": routine_line0,
        "interior_block_source_sha256": hashlib.sha256(block_src.encode("utf-8")).hexdigest(),
        "tail_paths": {
            "real sector": {"caller": "s20v2_gate20a2a_certify_surrogate.py::certify_corner_caps_mpiv",
                            "call_line": real_call, "calls_shared_routine_exactly_once": True,
                            "own_interior_products": 0},
            "complex polydisk": {"caller": "s21_gate20a2b_certify_inverse.py::certify_cap_pde_d3_polydisk_iv",
                                 "call_line": cx_call, "calls_shared_routine_exactly_once": True,
                                 "own_interior_products": 0, "complex_domain_arguments": ["c_log", "im_th", "ang_fac"]},
        },
        "charge_lines": {k: {"source_line": charge_locs[k], "text": _CHARGE_LINES[k]} for k in _CHARGE_LINES},
        "charged_weights": {k: str(v) for k, v in weights.items()},
        "exact_identity": "N(w) = A + T_1 - 2 T_2 + T_3 + (3/8) d T_G + D + E + F + G  (pieces as in the header of "
                          "section 3b of the certifier)",
        "evaluation": "50-digit evaluation of the signed pieces at sample points of each domain; kept series from "
                      "the routine's own interior source block; every |piece| compared with its charge times "
                      "|r|^2.50 (retained series: plus C_sub |r|^0.90), and |N(w)| with the total envelope",
        "domains": {k: {"R_dom": str(v["R"].a), "half_angle": float(v["h"].a),
                        "complex": {kk: float(vv.a) for kk, vv in v["kw"].items()} if v["kw"] else None,
                        "n_sample_points": n_points[k]} for k, v in domains.items()},
        "test_series": {k: {"n_terms_w_lo": len(v["w_lo"]), "n_terms_w_hi": len(v["w_hi"]),
                            "pressure_coefficient": mp.nstr(mid(v["d"]), 20)} for k, v in series.items()},
        "positive_tests": results,
        "mixed_tail_sharpness_max_ratio_2T2_over_charge": sharp,
        "negative_controls": {"all_detected": bool(all_detected), "controls": controls},
        "consistent": True,
    }


# =============================================================================
# 6b. Round R3 (Spec S20v2 A1 R3, checks 1-3): shifted-ray enclosures
# =============================================================================

def _sp_pow(x: SP, n: int) -> SP:
    out = SP_ONE
    for _ in range(n):
        out = out * x
    return out


def _uniq_min_pair(keys) -> tuple:
    """The exponent pair with the smallest value na + nb nu2; asserts that it is strictly smaller than
    every other pair (certified with the rational enclosure of nu2)."""
    ks = sorted(set(keys), key=lambda ab: exp_lb(ab[0], ab[1]))
    for other in ks[1:]:
        assert exp_sign_minus(other[0] - ks[0][0], other[1] - ks[0][1], F(0)) > 0, \
            f"leading exponent not unique: {ks[0]} vs {other}"
    return ks[0]


def exact_direct_contraction(ser: dict, s_th: int, dx_rs: dict, dy_rs: dict, n: int, cap: F) -> dict:
    """Degree-n Taylor term of an LTPS series at the shifted ray point by direct contraction, exact in R:
        (1 / n!) sum_{a + b = n} binom(n, a) [d_y^b d_x^a ser](ray) dx^a dy^b,   exponents <= cap,
    x-derivatives first, binomial multiplicities, the shift factors multiplied one at a time onto the
    derivative (no powers of the shift, no cross product, no Taylor table).
    Intermediate cut: every partial product is cut at `cap` itself. This loses nothing: the derivative
    factor comes first and every remaining factor is a shift series whose exponents are all > 0 (asserted
    with the rational enclosure of nu2), so a partial product of exponent > cap can only produce terms of
    exponent > cap. The truncation structure is therefore independent of the Taylor-table path, whose
    shift powers and cross products need the margin POW_MARGIN."""
    import math
    for sh_rs in (dx_rs, dy_rs):
        for (na_s, nb_s) in sh_rs:
            assert exp_lb(na_s, nb_s) > 0, f"ray-shift exponent not positive: {(na_s, nb_s)}"
    dxs = [ser]
    for _ in range(n):
        dxs.append(ltps_dx_dy(dxs[-1])[0])
    out: dict = {}
    for a in range(n + 1):
        b = n - a
        s = dxs[a]
        for _ in range(b):
            s = ltps_dx_dy(s)[1]
        cur = ltps_eval_ray(s, s_th)
        for _ in range(a):
            cur = rs_mul(cur, dx_rs, cap)
        for _ in range(b):
            cur = rs_mul(cur, dy_rs, cap)
        mult = F(math.comb(n, a), math.factorial(n))
        out = ser_add(out, {ky: vl * mult for ky, vl in cur.items() if not exp_gt(ky[0], ky[1], cap)})
    return out


def exact_leading_contraction(w_ser: dict, comp, s_th: int, dx_rs: dict, dy_rs: dict, n: int) -> dict:
    """Leading degree-n Taylor coefficient of F = w (comp None), d_x w ('x') or d_y w ('y'), exact in R: the
    (n + j)-th derivatives of the leading mode of w contracted with n copies of the leading shift coefficient,
    divided by n!  (`tensor`); for a harmonic leading mode r^nu (A cos(nu th) + B sin(nu th)) also the closed form
        Re((A - i B) i^{[comp = y]} (nu)_{n+j} e^{i (nu - n - j) th_ray} (delta_x + i delta_y)^n) / n!   (`closed`)."""
    import math
    out = {"key": None, "tensor": None, "closed": None, "harmonic": False}
    if not w_ser or (not dx_rs and not dy_rs):
        return out
    lw = _uniq_min_pair((ky[0], ky[1]) for ky in w_ser)
    ls = _uniq_min_pair(list(dx_rs) + list(dy_rs))
    lead = {ky: vl for ky, vl in w_ser.items() if (ky[0], ky[1]) == lw}
    ddx, ddy = dx_rs.get(ls, SP_ZERO), dy_rs.get(ls, SP_ZERO)
    j = 0 if comp is None else 1
    key = (lw[0] - n - j + n * ls[0], lw[1] + n * ls[1])
    out["key"] = key
    f_lead = lead if comp is None else ltps_dx_dy(lead)[0 if comp == "x" else 1]
    dxs = [f_lead]
    for _ in range(n):
        dxs.append(ltps_dx_dy(dxs[-1])[0])
    tot = SP_ZERO
    for a in range(n + 1):
        b = n - a
        s = dxs[a]
        for _ in range(b):
            s = ltps_dx_dy(s)[1]
        ev = ltps_eval_ray(s, s_th)
        assert all(ky == (lw[0] - n - j, lw[1]) for ky in ev), f"unexpected key in a leading derivative: {list(ev)}"
        cval = ev.get((lw[0] - n - j, lw[1]), SP_ZERO)
        tot = tot + cval * _sp_pow(ddx, a) * _sp_pow(ddy, b) * F(math.comb(n, a))
    out["tensor"] = tot * F(1, math.factorial(n))
    if all((ky[2], ky[3]) == lw for ky in lead):
        out["harmonic"] = True
        A = sum((vl for ky, vl in lead.items() if ky[4] == 0), SP_ZERO)
        B = sum((vl for ky, vl in lead.items() if ky[4] == 1), SP_ZERO)
        fall = PT_ONE
        for m in range(n + j):
            fall = fall * PT([lw[0] - m, lw[1]])

        def cmul(u, v):
            return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])

        z = (A * fall, -(B * fall))
        if comp == "y":
            z = (-z[1], z[0])
        ph = (SP.const(ray_trig(lw[0] - n - j, lw[1], 0, s_th)), SP.const(ray_trig(lw[0] - n - j, lw[1], 1, s_th)))
        z = cmul(z, ph)
        dpow = (SP_ONE, SP_ZERO)
        for _ in range(n):
            dpow = cmul(dpow, (ddx, ddy))
        out["closed"] = cmul(z, dpow)[0] * F(1, math.factorial(n))
    return out


class _TestBridge:
    """Bridge between the exact port (rational test values for c2, c3, dp) and the certifier's 169-bit
    interval objects: substitution, key lifting, enclosure at t = nu2 and coefficient-wise comparison."""
    TEST = {"c2": F(3, 7), "c3": F(-5, 11), "dp": F(2, 13)}
    TOL = 1e-40

    def __init__(self, G20A, g_iv):
        self.G, self.mp, self.nu2 = G20A, G20A.mp, g_iv["nu2"]

    def subst(self, sp: SP) -> RF:
        acc = RF(0)
        for m, c in sp.d.items():
            w = F(1)
            for name, e in zip(SYMS, m):
                w *= self.TEST[name] ** e
            acc = acc + c * w
        return acc

    def to_num(self, ser: dict) -> dict:
        out = {k: self.subst(v) for k, v in ser.items()}
        return {k: v for k, v in out.items() if not v.is_zero()}

    @staticmethod
    def lift(key):
        return (key[0], key[1], 0, 0, key[2], key[3], key[4]) if len(key) == 5 else (key[0], key[1], 0)

    def to_iv(self, ser: dict) -> dict:
        return {self.lift(k): _rf_to_iv(v, self.mp, self.nu2) for k, v in self.to_num(ser).items()}

    def mismatches(self, exact_ser: dict, cert_iv: dict) -> list:
        """Keys (union) at which the certifier interval does not overlap the enclosure of the exact value or
        differs from it by >= TOL."""
        mine = self.to_iv(exact_ser)
        zero = self.mp.iv.mpf(0)
        bad = []
        for key in set(mine) | set(cert_iv):
            a, b = mine.get(key, zero), cert_iv.get(key, zero)
            if not (a.a <= b.b and b.a <= a.b) or not (self.G.iv_abs_ub(a - b) < self.TOL):
                bad.append(key)
        return bad

    def compare(self, exact_ser: dict, cert_iv: dict, what: str, stats: dict) -> None:
        mine = self.to_iv(exact_ser)
        zero = self.mp.iv.mpf(0)
        for key in set(mine) | set(cert_iv):
            a, b = mine.get(key, zero), cert_iv.get(key, zero)
            assert a.a <= b.b and b.a <= a.b, f"R3 mismatch ({what}) at {key}: exact {a} vs certifier {b}"
            d = self.G.iv_abs_ub(a - b)
            assert d < self.TOL, f"R3 mismatch ({what}) at {key}: |diff| <= {d}"
            stats["max_abs_diff_ub"] = max(stats.get("max_abs_diff_ub", 0.0), d)
            stats["n_coefficients_compared"] = stats.get("n_coefficients_compared", 0) + 1
        stats["n_series_compared"] = stats.get("n_series_compared", 0) + 1


# Edge tips of the C99 edge runs in the certifier's `main` (source text) -> (face, corner) disks.
_RAY_EDGE_END = {("w24", 0): "e12", ("w24", 1): "e24", ("w24", 2): "e48_lo",
                 ("w16", 0): "e8", ("w16", 1): "e48_hi", ("w6d", 0): "e24"}
# Every power of the outer radius R_disk in the ray section of the certifier, with the reason why its exponent
# is positive (no negative power of the outer radius conceals a divergence at zero).
_R_DISK_POWERS = {
    "R_disk ** (nu2 - mp.iv.mpf(1))": "nu2 - 1 > 0",
    "R_disk ** (pw_inc - ALPHA_INC)": "asserted > 0 in ray_remainder_power (6 nu2 - 5 > 4.50)",
    "R_disk ** (pw_ang - ALPHA_ANG)": "asserted > 0 in ray_remainder_power (6 nu2 - 6 > 3.50)",
    "R_disk ** (ALPHA_INC - mp.iv.mpf(1))": "3.50 > 0",
    "R_disk ** (ALPHA_INC_SUB - mp.iv.mpf(1))": "1.90 > 0",
    "R_disk ** ex_disp_main": "asserted > 0 (ex_disp_main.a > 0)",
    "R_disk ** ex_disp_sub": "asserted > 0 (ex_disp_sub.a > 0)",
}
_REMAINDER_LINES = (
    "pw_inc_pair, pw_inc = ray_remainder_power(g, 0, n_t, ALPHA_INC)",
    "pw_ang_pair, pw_ang = ray_remainder_power(g, 1, n_t, ALPHA_ANG)",
    "assert pw_inc_pair == (-5, 6) and pw_ang_pair == (-6, 6)",
    "rem_inc_cx = rem_inc_charged * (R_disk ** (pw_inc - ALPHA_INC))",
    "rem_cub_cx = cub_charged * (R_disk ** (pw_ang - ALPHA_ANG))",
    "rem_grad_cx = LIP_N * rem_g_req * (R_disk ** (pw_ang - ALPHA_ANG))",
    "rem_ang_cx = rem_cub_cx + rem_grad_cx",
)
_CHART_AND_ROUNDING_LINES = (
    "inc_chart_fac = mp.iv.mpf(1) / den_inc",
    "foot_fac = LIP_N * mp.iv.sqrt(mp.iv.mpf(2)) * H_pt * sin_n * inc_chart_fac",
    "foot_main = foot_fac * Mh_inc_k4_z * (R_disk ** ex_disp_main)",
    "foot_sub = foot_fac * Mh_inc_sub_k4_z * (R_disk ** ex_disp_sub)",
    "ang_disp_main += foot_main",
    "ang_disp_sub += foot_sub",
    "ek = r2f * r_hi_fac ** (nu3_iv - 2) + shift_f2 + lead_r3d_err",
    "ekp = r3f * r_lo_fac ** (nu3_iv - 3) + shift_p_f2",
    "eta_i = eta_f2 if fi == f2_sec else C_eta",
    "e8_req_fac = mp.iv.mpf(1) / (mp.iv.mpf(3) * den_inc)",
    "mirror_ang_req_fac = s3_ray / mp.iv.mpf(2)",
    'off_slack = iv_sup(so3_tip["a_norm"] * inc_k4_tip_ub, sin_n * g_inc_tip_ub)',
    "Mh_inc = inc_chart_fac * Mh_inc_k4_z * (zr_over_zs ** ALPHA_INC)",
    "Mh_inc_sub = inc_chart_fac * Mh_inc_sub_k4_z * (zr_over_zs ** ALPHA_INC_SUB)",
    "C_inc_real = inc_chart_fac * C_inc_k4_real",
    "C_inc_sub_real = inc_chart_fac * C_inc_sub_k4_real",
    'cap_bnd_linf["ang48"] = iv_sup(cap_bnd_linf["ang48"], ang_linf_fac * (C_ang_real * (R_sec ** ALPHA_ANG) + C_ang_sub_real * (R_sec ** ALPHA_ANG_SUB)))',
    "Cq_pos_lead_cap = s036_fac * mp.iv.mpf(max(mp.mpf(0), mp.mpf(cl_q.b))) * (R_PURE ** p_ex)",
    "q_off_cap = mp.iv.mpf(max(mp.mpf(0), mp.mpf(c0_q.b))) + eq_i * (R_PURE ** (nu3_iv - mp.iv.mpf(2)))",
)


def f2_normal_control(G20A, grad, x, y, g_inc, v, inc, z, R, H, sin_n, chart_fac):
    """Isolate just the variation caused by moving the F2 foot. Execute the live
    charge and delete each addition in turn. Other displacement slack is irrelevant.
    """
    import inspect
    import textwrap
    mp = G20A.mp
    iv = mp.iv.mpf
    source = inspect.getsource(G20A.certify_corner_caps_mpiv)
    block = textwrap.dedent(source[source.index("                foot_fac = "):source.index("                ang_linf_fac = s3_ray")])

    def normal(a, b):
        u, w = grad(a, b)
        # Holomorphic graph normal in the orthonormal sector frame (no conjugation).
        scale = mp.sqrt(1 + u * u + w * w)
        return (-u / scale, -w / scale, 1 / scale)

    n0 = normal(x, y)
    n1 = normal(x + g_inc * v[0], y + g_inc * v[1])
    # The Euclidean difference dominates every component in any rotated frame.
    delta = mp.sqrt(sum(abs(a - b) ** 2 for a, b in zip(n1, n0)))
    assert delta > mp.mpf("1e-90")
    worst = mp.mpf(0)
    for channel, ai, aa, key in (("main", "4.50", "3.50", "Mh_inc_k4_z"),
                                 ("sub", "2.90", "1.90", "Mh_inc_sub_k4_z")):
        # Inject the entire observed incidence in this channel at the sample.
        ns = dict(mp=mp, LIP_N=iv(G20A.RAY_LIP_N), H_pt=H, sin_n=sin_n, inc_chart_fac=chart_fac,
                  R_disk=R, ex_disp_main=G20A.build_k4_geom_iv()["nu2"] - 1,
                  Mh_inc_k4_z=iv(0), Mh_inc_sub_k4_z=iv(0), ang_disp_main=iv(0), ang_disp_sub=iv(0))
        ns["ex_disp_sub"] = ns["ex_disp_main"]
        ns[key] = iv(abs(inc)) / iv(abs(z)) ** iv(ai)
        field = "ang_disp_" + channel
        add = field + " += foot_" + channel
        assert block.count(add) == 1
        mutant = dict(ns)
        exec(block, ns)
        exec(block.replace(add, "pass"), mutant)
        bound = mp.mpf((ns[field] * iv(abs(z)) ** iv(aa)).b)
        assert delta <= bound
        if delta <= mp.mpf((mutant[field] * iv(abs(z)) ** iv(aa)).b):
            raise AssertionError("F2 foot deletion escaped component check")
        worst = max(worst, delta / bound)
    return delta, worst


def ray_fourth_order_check(G20A, ex: dict, b_unit: tuple, dp_sign: dict) -> dict:
    """Spec S20v2 A1 R3 (checks 1-3): exact and interval verification of the shifted-ray enclosures.

      E. EXACT (ring R, formal c2, c3, dp; all three orbits, all four rays, every incident sheet, F in
         {w, d_x w, d_y w}; certifier caps 4.55 / 3.55): the Taylor tables hold every order <= 4; the kept
         series does not depend on the intermediate cut (margin 4 against the common higher intermediate cut
         4.55 + 7 = 11.55, i.e. margin 7 for w and margin 8 for the gradient components); the isolated
         degree-4 part equals the direct contraction; its leading coefficient equals the contraction of the
         leading derivatives with four leading shifts / 4!, in tensor and (harmonic leading mode) closed form.
         All comparisons are identities in R. Zero cases (planar sheets, vanishing shift, a leading mode whose
         higher derivatives vanish) are compared in the same way.
      I. INTERVAL / SOURCE: the certifier's own ray block (source text) and helpers (`ray_taylor_table`,
         `ray_taylor_eval`, `ray_direct_contraction`, `ray_fourth_order_crosscheck`) on the same series at
         rational test values, compared coefficient by coefficient with the exact port at t = nu2.
      R. REMAINDERS: 55-digit evaluation at complex sample points of F at the shifted point minus its order-4
         Taylor polynomial, against the certifier's bound `ray_taylor_remainder_coeffs` with the radial powers
         6 nu2 - 5 (w) and 6 nu2 - 6 (both gradient components); neighbourhood geometry, Lipschitz constant of
         the normal map and cubic constant of (1 + s)^{-1/2} at random complex points.
      S. SOURCE: remainder charge lines and their radial powers, every power of the outer radius, tip
         (face, corner) table against the edge runs of `main`, Taylor order and cut constants.
      N. NEGATIVE CONTROLS: an omitted fourth gradient order, an insufficient intermediate cut and an invalid
         radial remainder power must each be detected, by the certifier's guards and by arithmetic."""
    import hashlib
    import inspect
    import random
    import re
    mp = G20A.mp
    iv = mp.iv.mpf
    g_iv = G20A.build_k4_geom_iv()
    gx = ex["gx"]
    nu2_iv = g_iv["nu2"]
    h_th = g_iv["th0"] / 2
    br = _TestBridge(G20A, g_iv)
    n = RAY_TAYLOR_ORDER
    assert G20A.RAY_TAYLOR_ORDER == n and F(G20A.RAY_CUT_MARGIN) == POW_MARGIN \
        and F(G20A.RAY_XCHECK_CUT_MARGIN) == XCHECK_MARGIN and POW_MARGIN >= 4
    inc_cap = INC_CAP + CERTIFIER_CAP_SHIFT
    ang_cap = inc_cap - 1
    comp_name = {None: "w", "x": "d_x w", "y": "d_y w"}

    # ------------------------------------------------------------------ E. exact
    ex_stats = {"n_items": 0, "n_items_without_series_or_shift": 0, "n_table_checks": 0,
                "n_kept_series_identical_at_higher_intermediate_cut": 0, "n_degree4_direct_contraction_identical": 0,
                "n_degree4_coefficients_nonzero_in_R": 0, "n_leading_compared": 0,
                "n_leading_nonzero_retained": 0, "n_leading_zero_in_R": 0, "n_leading_above_cap": 0,
                "n_closed_form_compared": 0}
    ex_rays = {}
    hi_cut = inc_cap + XCHECK_MARGIN
    assert hi_cut - ang_cap >= XCHECK_MARGIN and hi_cut - inc_cap >= XCHECK_MARGIN
    for orb in ("w24", "w16", "w6d"):
        w6 = exact_subthreshold_series(ex, b_unit, dp_sign, orb)
        for k in range(4):
            det: dict = {}
            _inc, V_tot = boundary_residuals(gx, w6, k, inc_cap, {}, detail=det)
            rec = {"sheets": {}, "three_sheet_angle_sum_at_leading_degree4_gradient_key": None}
            g_key = None
            for idx, f in enumerate(det["f_list"]):
                s_th = det["s_th"][idx]
                dx, dy = det["shifts"][idx]
                wx, wy = ltps_dx_dy(w6[f])
                pows: dict = {}          # shift powers / cross products of this sheet, per intermediate cut
                for comp, ser, tab, kept, cap in ((None, w6[f], det["wt"][idx], det["kept"][idx][0], inc_cap),
                                                  ("x", wx, det["wxt"][idx], det["kept"][idx][1], ang_cap),
                                                  ("y", wy, det["wyt"][idx], det["kept"][idx][2], ang_cap)):
                    ex_stats["n_items"] += 1
                    orders = {a + b for a, b in tab}
                    assert max(orders) <= n and set(build_rt(ser, s_th, n)) == set(tab), "Taylor table incomplete"
                    ex_stats["n_table_checks"] += 1
                    # higher intermediate cut inc_cap + 7 for all three components (margin 7 / 8)
                    kept_hi = eval_rt(tab, dx, dy, cap, {}, margin=hi_cut - cap, pows=pows)
                    assert ser_equal(kept, kept_hi), f"kept series depends on the intermediate cut: {orb} ray {k} sheet {f}"
                    ex_stats["n_kept_series_identical_at_higher_intermediate_cut"] += 1
                    iso = eval_rt(tab, dx, dy, cap, {}, degrees={n}, pows=pows)
                    direct = exact_direct_contraction(ser, s_th, dx, dy, n, cap)
                    assert ser_equal(iso, direct), f"degree-{n} term differs from the direct contraction: {orb} ray {k} sheet {f}"
                    ex_stats["n_degree4_direct_contraction_identical"] += 1
                    ex_stats["n_degree4_coefficients_nonzero_in_R"] += len(iso)
                    ld = exact_leading_contraction(w6[f], comp, s_th, dx, dy, n)
                    item = {"status": "no series or no shift"}
                    if ld["key"] is None:
                        ex_stats["n_items_without_series_or_shift"] += 1
                        assert not iso, "degree-4 term without a series or a shift"
                    else:
                        key = ld["key"]
                        below = not exp_gt(key[0], key[1], cap)
                        zero = ld["tensor"].is_zero()
                        if below:
                            assert (iso.get(key, SP_ZERO) - ld["tensor"]).is_zero(), \
                                f"leading degree-{n} coefficient differs: {orb} ray {k} sheet {f} {comp_name[comp]}"
                            ex_stats["n_leading_nonzero_retained"] += 0 if zero else 1
                        else:
                            assert key not in iso and key not in kept
                            ex_stats["n_leading_above_cap"] += 1
                        ex_stats["n_leading_zero_in_R"] += 1 if zero else 0
                        ex_stats["n_leading_compared"] += 1
                        if ld["closed"] is not None:
                            assert (ld["tensor"] - ld["closed"]).is_zero(), "closed form of the leading coefficient differs"
                            ex_stats["n_closed_form_compared"] += 1
                        item = {"status": "compared", "key": exp_label(key[0], key[1]), "retained_below_cap": bool(below),
                                "leading_coefficient_is_zero_in_R": bool(zero), "harmonic_leading_mode": bool(ld["harmonic"])}
                        if comp == "x" and below:
                            g_key = key
                    rec["sheets"][f"sheet{f}:{comp_name[comp]}"] = item
            if g_key is not None:
                rec["three_sheet_angle_sum_at_leading_degree4_gradient_key"] = {
                    "key": exp_label(g_key[0], g_key[1]),
                    "component_xyz_is_zero_in_R": [bool(V_tot[m].get(g_key, SP_ZERO).is_zero()) for m in range(3)]}
            ex_rays[f"{orb}:ray{k}"] = rec
    assert ex_stats["n_items"] == 3 * 4 * 3 * 3 and ex_stats["n_leading_nonzero_retained"] > 0

    # ------------------------------------------------------------------ I. interval path / certifier source
    lines = inspect.getsource(G20A.certify_corner_caps_mpiv).splitlines()
    ray_src = _certifier_block(lines, "Symbolic 3-sector boundary cancellation on every active ray",
                               'f_list = g["ray_inc"][k]',
                               "Sub-threshold boundary residual coefficients are exactly zero")
    ray_code = compile(ray_src, "<certify_corner_caps_mpiv: ray block>", "exec")
    nu_cut = 4.55
    iv_stats = {"shift": {}, "kept": {}, "degree4_isolated": {}, "degree4_direct_contraction": {},
                "n_certifier_crosschecks": 0, "n_certifier_degree4_nonzero": 0, "n_certifier_leading_nonzero_retained": 0}
    prepared = {}
    for orb in ("w24", "w16", "w6d"):
        w6 = exact_subthreshold_series(ex, b_unit, dp_sign, orb)
        w_sp = [{k: SP.const(v) for k, v in br.to_num(sec).items()} for sec in w6]
        w_lo = [br.to_iv(sec) for sec in w_sp]
        wx_lo, wy_lo = [], []
        for f in range(6):
            wx_i, wy_i = G20A.ltps_dx_dy(g_iv, w_lo[f])
            wx_lo.append(wx_i); wy_lo.append(wy_i)
        for k in range(4):
            ns = dict(vars(G20A))
            ns.update({"g": g_iv, "k": k, "h_th": h_th, "w_lo": w_lo, "wx_lo": wx_lo, "wy_lo": wy_lo,
                       "NU_CUT": nu_cut, "ANG_CUT": nu_cut - 1.0})
            exec(ray_code, ns)
            det = {}
            boundary_residuals(gx, w_sp, k, inc_cap, {}, detail=det)
            items = []
            for idx, f in enumerate(det["f_list"]):
                sh = ns["sheet_rs"][idx]
                assert sh["f"] == f
                dx, dy = det["shifts"][idx]
                br.compare(dx, sh["dx"], f"shift dx {orb} ray {k} sheet {f}", iv_stats["shift"])
                br.compare(dy, sh["dy"], f"shift dy {orb} ray {k} sheet {f}", iv_stats["shift"])
                wx_e, wy_e = ltps_dx_dy(w_sp[f])
                for comp, ser_e, ser_i, tab_e, tab_i, kept_e, kept_i, cap_q, cap_f in (
                        (None, w_sp[f], w_lo[f], det["wt"][idx], ns["wt_tab"][idx], det["kept"][idx][0], sh["w"], inc_cap, nu_cut),
                        ("x", wx_e, wx_lo[f], det["wxt"][idx], ns["wxt_tab"][idx], det["kept"][idx][1], sh["wx"], ang_cap, nu_cut - 1.0),
                        ("y", wy_e, wy_lo[f], det["wyt"][idx], ns["wyt_tab"][idx], det["kept"][idx][2], sh["wy"], ang_cap, nu_cut - 1.0)):
                    what = f"{orb} ray {k} sheet {f} {comp_name[comp]}"
                    br.compare(kept_e, kept_i, f"kept {what}", iv_stats["kept"])
                    iso_e = eval_rt(tab_e, dx, dy, cap_q, {}, degrees={n})
                    iso_i, _ = G20A.ray_taylor_eval(g_iv, tab_i, sh["dx"], sh["dy"], cap_f, want_tail=False, degrees={n})
                    br.compare(iso_e, iso_i, f"isolated degree-{n} {what}", iv_stats["degree4_isolated"])
                    dir_i = G20A.ray_direct_contraction(g_iv, ser_i, ns["th_ray"][idx], sh["dx"], sh["dy"], n, cap_f)
                    br.compare(iso_e, dir_i, f"direct contraction {what}", iv_stats["degree4_direct_contraction"])
                    items.append({"label": what, "ser": ser_i, "w_ser": w_lo[f], "comp": comp, "th": ns["th_ray"][idx],
                                  "tab": tab_i, "dx": sh["dx"], "dy": sh["dy"], "kept": kept_i, "cap": cap_f})
            xs = G20A.ray_fourth_order_crosscheck(g_iv, items)
            assert xs["all_agree"] and xs["n_items"] == 9
            iv_stats["n_certifier_crosschecks"] += 1
            iv_stats["n_certifier_degree4_nonzero"] += xs["n_degree4_coefficients_nonzero"]
            iv_stats["n_certifier_leading_nonzero_retained"] += xs["n_leading_nonzero_retained"]
            prepared[(orb, k)] = {"ns": ns, "det": det, "items": items, "w_sp": w_sp, "w_lo": w_lo,
                                  "wx_lo": wx_lo, "wy_lo": wy_lo}
    assert iv_stats["n_certifier_degree4_nonzero"] > 0 and iv_stats["n_certifier_leading_nonzero_retained"] > 0

    # ------------------------------------------------------------------ R. remainders at sample points (55 digits)
    def mid(x):
        return (mp.mpf(x.a) + mp.mpf(x.b)) / 2

    nu2_m = mid(nu2_iv)

    def ev_ltps(s: dict, r, th):
        """(value, magnitude): the magnitude is the sum of the absolute values of the terms with the
        trigonometric factor replaced by its bound exp(|Im(m th)|) -- the scale of the rounding noise. (On a
        ray the leading mode vanishes, cos(nu2 theta0 / 2) = 0, so |value| itself is not such a scale.)"""
        lr = mp.log(r)
        tot = mp.mpf(0)
        mag = mp.mpf(0)
        for (na, nb, p, q, ma, mb, kk), v in s.items():
            m = ma + mb * nu2_m
            rad = mid(v) * mp.exp((na + nb * nu2_m) * lr) * (lr ** p) * (th ** q)
            tot += rad * (mp.cos(m * th) if kk == 0 else mp.sin(m * th))
            mag += abs(rad) * mp.exp(abs(mp.im(m * th)))
        return tot, mag

    def ev_rs(rs: dict, z, want_mag: bool = False):
        lz = mp.log(z)
        terms = [mid(v) * mp.exp((na + nb * nu2_m) * lz) * (lz ** p) for (na, nb, p), v in rs.items()]
        tot = sum(terms, mp.mpf(0))
        return (tot, sum((abs(t) for t in terms), mp.mpf(0))) if want_mag else tot

    def shifted_polar(z, th_r, dxv, dyv):
        """Polar coordinates (holomorphic continuation) of z (cos th, sin th) + (dx, dy)."""
        c, s = mp.cos(th_r), mp.sin(th_r)
        u = 2 * (c * dxv + s * dyv) / z + (dxv * dxv + dyv * dyv) / (z * z)
        t = (-s * dxv + c * dyv) / (z + c * dxv + s * dyv)
        return z * mp.sqrt(1 + u), th_r + mp.atan(t), u, t

    c_arg_iv = mp.iv.pi / iv(2) - G20A.iv_acos(iv(G20A.RAY_RHO_R))
    c_arg_m = mid(c_arg_iv)
    domains = {"certifier size": (iv(1) + iv(G20A.RAY_RHO_R)) * iv("1.55e-7"), "large": iv("1e-3")}
    one_eps = mp.mpf(1) + mp.mpf(10) ** (-25)
    rem_tests = {}
    rem_worst = {"w": mp.mpf(0), "d_x w": mp.mpf(0), "d_y w": mp.mpf(0)}
    noise_stats = {"n_evaluations_above_noise_floor": 0, "n_evaluations_at_noise_floor": 0}

    def sample_z(R_iv):
        R = mp.mpf(R_iv.a)
        return [R * mp.mpf(rf) * mp.exp(1j * c_arg_m * mp.mpf(af))
                for rf in ("1", "0.5", "0.01", "0.0001") for af in ("-1", "-0.5", "0", "0.5", "1")]

    def remainder_ratios(orb: str, k: int, idx: int, R_iv, order: int, bound_fn) -> dict:
        """max over the sample points of |F(shifted point) - Taylor polynomial of order `order`| / bound, for
        F = w, d_x w, d_y w of sheet idx on ray k; bound_fn(name, |z|) is the bound to test."""
        pr = prepared[(orb, k)]
        ns, f = pr["ns"], pr["det"]["f_list"][idx]
        sh, th_r = ns["sheet_rs"][idx], mid(ns["th_ray"][idx])
        out = {}
        for name, ser_i in (("w", pr["w_lo"][f]), ("d_x w", pr["wx_lo"][f]), ("d_y w", pr["wy_lo"][f])):
            tab = G20A.ray_taylor_table(g_iv, ser_i, ns["th_ray"][idx], order)
            worst = mp.mpf(0)
            for z in sample_z(R_iv):
                dxv, dyv = ev_rs(sh["dx"], z), ev_rs(sh["dy"], z)
                r, th, _u, _t = shifted_polar(z, th_r, dxv, dyv)
                val, scale = ev_ltps(ser_i, r, th)
                poly = mp.mpf(0)
                for (a, b), crs in tab.items():
                    c_val, c_mag = ev_rs(crs, z, want_mag=True)
                    sh_pow = (dxv ** a) * (dyv ** b)
                    poly += c_val * sh_pow; scale += c_mag * abs(sh_pow)
                rem = abs(val - poly)
                bnd = bound_fn(name, abs(z))
                # rounding-noise floor of the 55-digit evaluation: 1e-42 times the magnitude of the terms
                floor = mp.mpf(10) ** (-42) * scale
                if rem > floor:
                    worst = max(worst, (rem - floor) / bnd)
                    noise_stats["n_evaluations_above_noise_floor"] += 1
                else:
                    noise_stats["n_evaluations_at_noise_floor"] += 1
            out[name] = worst
        return out

    def r3_bounds(orb: str, k: int, idx: int, R_iv, order: int):
        pr = prepared[(orb, k)]
        ns, f = pr["ns"], pr["det"]["f_list"][idx]
        sh = ns["sheet_rs"][idx]
        dxm = G20A.rs_sup_scaled(g_iv, sh["dx"], R_iv, 0, -1, c_arg_iv)
        dym = G20A.rs_sup_scaled(g_iv, sh["dy"], R_iv, 0, -1, c_arg_iv)
        delta = (dxm + dym) * (R_iv ** (nu2_iv - iv(1)))
        nb = G20A.ray_neighbourhood(iv(G20A.RAY_NBHD_FACTOR) * delta + iv(G20A.RAY_NBHD_PAD))
        der = G20A.ray_derivative_table(g_iv, pr["w_lo"][f], order + 2)
        rc = G20A.ray_taylor_remainder_coeffs(g_iv, der, dxm, dym, R_iv, h_th, c_arg_iv, nb, order)
        pw = {"w": mid(G20A._ab_iv(g_iv, *rc["pair_w"])), "d_x w": mid(G20A._ab_iv(g_iv, *rc["pair_g"])),
              "d_y w": mid(G20A._ab_iv(g_iv, *rc["pair_g"]))}
        cf = {"w": mp.mpf(rc["w"].b), "d_x w": mp.mpf(rc["gx"].b), "d_y w": mp.mpf(rc["gy"].b)}
        return (lambda name, az: cf[name] * az ** pw[name]), rc, float(mp.mpf(delta.b))

    n_rem_points = 0
    for (orb, k), pr in prepared.items():
        for idx, f in enumerate(pr["det"]["f_list"]):
            if not pr["w_lo"][f] or not (pr["ns"]["sheet_rs"][idx]["dx"] or pr["ns"]["sheet_rs"][idx]["dy"]):
                continue
            for dname, R_iv in domains.items():
                bfn, rc, delta = r3_bounds(orb, k, idx, R_iv, n)
                assert rc["pair_w"] == (-(n + 1), n + 2) and rc["pair_g"] == (-(n + 2), n + 2)
                rat = remainder_ratios(orb, k, idx, R_iv, n, bfn)
                assert all(v <= one_eps for v in rat.values()), \
                    f"Taylor remainder exceeds its bound: {orb} ray {k} sheet {f} ({dname}): {rat}"
                for name, v in rat.items():
                    rem_worst[name] = max(rem_worst[name], v)
                rem_tests[f"{orb}:ray{k}:sheet{f} | {dname}"] = {
                    "shift_ratio_ub": delta, "max_ratio_remainder_over_bound": {kk: float(v) for kk, v in rat.items()}}
                n_rem_points += len(sample_z(R_iv)) * 3
    assert rem_tests and all(v > 0 for v in rem_worst.values()), "remainder sample test is vacuous"
    rem_noise = dict(noise_stats)            # counts of the positive tests (the controls below evaluate more)
    assert rem_noise["n_evaluations_above_noise_floor"] > 0

    # neighbourhood geometry, normal map and cubic constant at random complex points
    rng = random.Random(20261213)

    def rnd_phase():
        return mp.exp(2j * mp.pi * mp.mpf(rng.random()))

    geo = {"n_points": 0, "max_ratio_r": mp.mpf(0), "max_ratio_arg": mp.mpf(0), "max_ratio_theta": mp.mpf(0)}
    for dstr in ("1e-5", "1e-3", "0.05", "0.3"):
        nbh = G20A.ray_neighbourhood(iv(dstr))
        eta, kappa = mp.mpf(nbh["eta"].b), mp.mpf(nbh["kappa"].b)
        for _ in range(60):
            z = mp.mpf("2.7e-7") * mp.mpf(0.01 + rng.random()) * mp.exp(1j * c_arg_m * mp.mpf(2 * rng.random() - 1))
            th_r = mid(h_th) * (1 if rng.random() < 0.5 else -1)
            split = mp.mpf(rng.random())
            xi = mp.mpf(dstr) * abs(z) * split * rnd_phase()
            ups = mp.mpf(dstr) * abs(z) * (1 - split) * rnd_phase()
            r, th, _u, _t = shifted_polar(z, th_r, xi, ups)
            assert abs(r * mp.cos(th) - (z * mp.cos(th_r) + xi)) < mp.mpf(10) ** (-40) * abs(z)
            assert abs(r * mp.sin(th) - (z * mp.sin(th_r) + ups)) < mp.mpf(10) ** (-40) * abs(z)
            geo["max_ratio_r"] = max(geo["max_ratio_r"], abs(r / z - 1) / eta)
            geo["max_ratio_arg"] = max(geo["max_ratio_arg"], abs(mp.arg(r) - mp.arg(z)) / eta)
            geo["max_ratio_theta"] = max(geo["max_ratio_theta"], abs(th - th_r) / kappa)
            geo["n_points"] += 1
    assert geo["max_ratio_r"] <= 1 and geo["max_ratio_arg"] <= 1 and geo["max_ratio_theta"] <= 1, f"neighbourhood bounds violated: {geo}"

    nm = {"n_points": 0, "max_ratio_lipschitz": mp.mpf(0), "max_ratio_numerator": mp.mpf(0), "max_ratio_cubic": mp.mpf(0)}
    for pstr in ("5e-5", "5e-4", "0.05", "0.3"):
        P = mp.mpf(pstr)
        cst = G20A.ray_normal_map_constants(iv(pstr))
        lip, num, s_max = mp.mpf(cst["lip"].b), mp.mpf(cst["num"].b), mp.mpf(cst["s_max"].b)
        cub = mp.mpf(G20A.ray_inv_sqrt_cubic_constant(cst["s_max"]).b)
        for f in range(6):
            nv, bv, wv = ([mid(x) for x in g_iv[nm_][f]] for nm_ in ("n_v", "b_v", "w_v"))
            for _ in range(20):
                p = [P * mp.mpf(rng.random()) * rnd_phase() for _ in range(2)]
                q = [P * mp.mpf(rng.random()) * rnd_phase() for _ in range(2)]

                def N(pp, m):
                    return (nv[m] - pp[0] * bv[m] - pp[1] * wv[m]) / mp.sqrt(1 + pp[0] ** 2 + pp[1] ** 2)

                for m in range(3):
                    den = lip * (abs(p[0] - q[0]) + abs(p[1] - q[1]))
                    nm["max_ratio_lipschitz"] = max(nm["max_ratio_lipschitz"], abs(N(p, m) - N(q, m)) / den)
                    nm["max_ratio_numerator"] = max(nm["max_ratio_numerator"], abs(nv[m] - p[0] * bv[m] - p[1] * wv[m]) / num)
                s = p[0] ** 2 + p[1] ** 2
                assert abs(s) <= s_max
                r3 = (1 + s) ** mp.mpf("-0.5") - 1 + s / 2 - 3 * s * s / 8
                if abs(s) > 0:
                    nm["max_ratio_cubic"] = max(nm["max_ratio_cubic"], abs(r3) / (cub * abs(s) ** 3))
                nm["n_points"] += 1
    assert nm["max_ratio_lipschitz"] <= 1 and nm["max_ratio_numerator"] <= 1 and nm["max_ratio_cubic"] <= one_eps, \
        f"normal-map constants violated: {nm}"

    # chart and SO(3) frame factors on e48 (24k, 16i), e8 (16i), and mirror edges (55-digit complex samples)
    surr_data = json.loads(A1X.SURROGATE_JSON.read_text())
    jet_iv = [G20A.qd4_hex_to_iv(row) for row in surr_data["jet_qd4_hex"][:6]]
    _ak, _bk, _si, om24, om16, _dp = jet_iv
    is2 = iv(1) / mp.iv.sqrt(iv(2))
    is3 = iv(1) / mp.iv.sqrt(iv(3))
    is6 = iv(1) / mp.iv.sqrt(iv(6))
    s23 = mp.iv.sqrt(iv(2) / iv(3))
    N2_0 = [-is6, iv(2) * is6, -is6]

    def _build_sec(r_a, r_b):
        b_v = G20A._iv_vec_unit([r_a[m] + r_b[m] for m in range(3)])
        w_v = G20A._iv_vec_unit([r_b[m] - r_a[m] for m in range(3)])
        n_v = G20A._iv_vec_unit(G20A._iv_vec_cross(b_v, w_v))
        return b_v, w_v, n_v

    r24_1 = [iv(0), mp.iv.cos(om24 - g_iv["th0"]), mp.iv.sin(om24 - g_iv["th0"])]
    r24_2 = [s23, -is3 * mp.iv.cos(om24 - h_th), -is3 * mp.iv.sin(om24 - h_th)]
    b_24, w_24, n_24 = _build_sec(r24_1, r24_2)
    r16_0 = [is3, is3, is3]
    ea_16, eb_16 = [-is2, iv(0), is2], [-is6, iv(2) * is6, -is6]
    k28 = mp.iv.sqrt(iv(8)) / iv(3)
    r16_1 = [(-iv(1) / iv(3)) * r16_0[m] + k28 * (mp.iv.cos(om16) * ea_16[m] + mp.iv.sin(om16) * eb_16[m]) for m in range(3)]
    b_16, w_16, n_16 = _build_sec(r16_0, r16_1)

    # Cover the original chart samples and the larger K=5 tip disks.
    R_chart = (iv(1) + iv(G20A.RAY_RHO_R)) * iv(1.55) * iv(1.8e-7)
    nb_chart = G20A.ray_neighbourhood(iv("1e-3"))

    def ev_ltps_xy(s: dict, x_c, y_c):
        r_c = mp.sqrt(x_c * x_c + y_c * y_c)
        th_c = mp.atan(y_c / x_c)
        return ev_ltps(s, r_c, th_c)[0]

    chart_samples = {"rays": {}, "frame_rotation_points": 0, "max_ratio_ang48_linf_over_sqrt3": 0.0,
                     "max_ratio_mirror_over_unit_linf": 0.0}
    foot_controls = {}
    e48_24k_unscaled_ratio = mp.mpf(0)
    e48_24k_scaled_ratio = mp.mpf(0)
    for c_lbl, c_orb, c_k, f_f2, b_f2, w_f2, n_f2, is_e8 in (
            ("w24:ray2:e48", "w24", 2, 3, b_24, w_24, n_24, False),
            ("w16:ray1:e48", "w16", 1, 0, b_16, w_16, n_16, False),
            ("w16:ray0:e8", "w16", 0, 0, b_16, w_16, n_16, True)):
        c0_iv = G20A._iv_vec_dot(n_f2, N2_0)
        c0_abs = abs(c0_iv)
        sin_n = mp.iv.sqrt(iv(1) - c0_abs ** 2)
        pi_b = G20A._iv_vec_dot(b_f2, N2_0)
        pi_w = G20A._iv_vec_dot(w_f2, N2_0)
        assert G20A.iv_abs_ub((pi_b ** 2 + pi_w ** 2) - (iv(1) - c0_abs ** 2)) < 1e-45
        pr_c = prepared[(c_orb, c_k)]
        idx_f2 = pr_c["det"]["f_list"].index(f_f2)
        sh_f2 = pr_c["ns"]["sheet_rs"][idx_f2]
        th_f2 = mid(pr_c["ns"]["th_ray"][idx_f2])
        w_base = dict(pr_c["w_lo"][f_f2])
        w_pert = dict(w_base)
        w_pert[(5, 0, 0, 0, 0, 0, 0)] = w_pert.get((5, 0, 0, 0, 0, 0, 0), iv(0)) + iv("0.15")
        wx_p, wy_p = G20A.ltps_dx_dy(g_iv, w_pert)
        G_pt_p = (mp.iv.sqrt(G20A.ray_nbhd_sup(g_iv, wx_p, 1, -1, R_chart, h_th, c_arg_iv, nb_chart) ** 2
                             + G20A.ray_nbhd_sup(g_iv, wy_p, 1, -1, R_chart, h_th, c_arg_iv, nb_chart) ** 2)
                  * (R_chart ** (nu2_iv - iv(1))))
        den_p = c0_abs - sin_n * G_pt_p
        assert den_p.a > 0
        req_fac = (iv(1) / (iv(3) * den_p)) if is_e8 else (iv(1) / den_p)
        app_fac = iv(1) if is_e8 else req_fac
        if is_e8:
            assert req_fac.b <= 1.0
        c0_m, pib_m, piw_m = mid(c0_iv), mid(pi_b), mid(pi_w)
        max_over_applied = mp.mpf(0)
        max_over_unscaled = mp.mpf(0)
        if not is_e8:
            wxx, wxy = G20A.ltps_dx_dy(g_iv, wx_p)
            _, wyy = G20A.ltps_dx_dy(g_iv, wy_p)
            H_test = mp.iv.sqrt(sum(m * G20A.ray_nbhd_sup(g_iv, h, 2, -1, R_chart, h_th, c_arg_iv, nb_chart) ** 2
                                    for h, m in ((wxx, 1), (wxy, 2), (wyy, 1))))
            foot_tests = []
        # Resolve even the r^5 perturbation on the innermost sample.
        with mp.workdps(110):
            for z in sample_z(domains["certifier size"]) + sample_z(R_chart):
                dxv = mp.mpf(0) if is_e8 else ev_rs(sh_f2["dx"], z)
                dyv = mp.mpf(0) if is_e8 else ev_rs(sh_f2["dy"], z)
                x0 = z * mp.cos(th_f2) + dxv
                y0 = z * mp.sin(th_f2) + dyv
                z_n = mp.mpf(0) if is_e8 else ev_ltps_xy(w_base, x0, y0)
                w0_val = ev_ltps_xy(w_pert, x0, y0)
                inc_val = (3 * w0_val) if is_e8 else (w0_val - z_n)
                assert abs(inc_val) > 0
                g_sol = (w0_val - z_n) / c0_m
                for _ in range(14):
                    g_sol = (ev_ltps_xy(w_pert, x0 + g_sol * pib_m, y0 + g_sol * piw_m) - z_n) / c0_m
                res_imp = abs(g_sol * c0_m - (ev_ltps_xy(w_pert, x0 + g_sol * pib_m, y0 + g_sol * piw_m) - z_n))
                assert res_imp < mp.mpf(10) ** (-46) * abs(inc_val)
                r_unscaled = abs(g_sol) / abs(inc_val)
                r_applied = r_unscaled / mp.mpf(app_fac.b)
                assert r_applied <= one_eps, f"implicit chart bound violated at {c_lbl}: {r_applied}"
                max_over_applied = max(max_over_applied, r_applied)
                max_over_unscaled = max(max_over_unscaled, r_unscaled)
                if not is_e8:
                    assert abs(dxv) + abs(dyv) + abs(g_sol) * (abs(pib_m) + abs(piw_m)) < mp.mpf("1e-3") * abs(z)
                    foot_tests.append(f2_normal_control(
                        G20A, lambda x, y: (ev_ltps_xy(wx_p, x, y), ev_ltps_xy(wy_p, x, y)),
                        x0, y0, g_sol, (pib_m, piw_m), inc_val, z, R_chart, H_test, sin_n, app_fac))
        if not is_e8:
            foot_controls["omitted_f2_foot_offset | " + c_lbl + " main and sub"] = {
                "samples": len(foot_tests), "min_normal_variation": float(min(d for d, _ in foot_tests)),
                "max_ratio_with_charge": float(max(q for _, q in foot_tests)),
                "detected": bool(foot_tests and all(d > 0 and q <= 1 for d, q in foot_tests))}
        if c_lbl == "w24:ray2:e48":
            e48_24k_unscaled_ratio = max_over_unscaled
            e48_24k_scaled_ratio = max_over_applied
        chart_samples["rays"][c_lbl] = {
            "c0_abs_lb": G20A.f64_dn(c0_abs), "sin_n_ub": G20A.f64_up(sin_n),
            "required_factor_ub": G20A.f64_up(req_fac), "applied_factor_ub": G20A.f64_up(app_fac),
            "max_ratio_g_inc_over_applied_bound": float(max_over_applied),
            "max_ratio_g_inc_over_unscaled_inc": float(max_over_unscaled),
        }

    Q_24 = [[mid(b_24[m]), mid(w_24[m]), mid(n_24[m])] for m in range(3)]
    e_mirror = [mp.mpf(1) / mp.sqrt(2), -mp.mpf(1) / mp.sqrt(6), mp.mpf(1) / mp.sqrt(3)]
    s3_m = mp.sqrt(3)
    max_ang_rot = mp.mpf(0)
    max_mir_proj = mp.mpf(0)
    for _ in range(120):
        v_k4 = [(mp.mpf(2 * rng.random() - 1)) * rnd_phase() for _ in range(3)]
        v_linf = max(abs(x) for x in v_k4)
        if v_linf == 0:
            continue
        v_gl = [sum(Q_24[m][j] * v_k4[j] for j in range(3)) for m in range(3)]
        assert abs(sum(abs(x) ** 2 for x in v_gl) - sum(abs(x) ** 2 for x in v_k4)) < mp.mpf(10) ** (-44) * (v_linf ** 2)
        max_ang_rot = max(max_ang_rot, max(abs(x) for x in v_gl) / (s3_m * v_linf))
        g_mir = mp.mpf("0.5") * sum(v_k4[m] * e_mirror[m] for m in range(3))
        max_mir_proj = max(max_mir_proj, abs(g_mir) / v_linf)
        chart_samples["frame_rotation_points"] += 1
    assert max_ang_rot <= one_eps and max_mir_proj <= (s3_m / 2) * one_eps
    chart_samples["max_ratio_ang48_linf_over_sqrt3"] = float(max_ang_rot)
    chart_samples["max_ratio_mirror_over_unit_linf"] = float(max_mir_proj)

    # ------------------------------------------------------------------ S. source checks
    fn_lines, fn_line0 = inspect.getsourcelines(G20A.certify_corner_caps_mpiv)
    code_lines = [(fn_line0 + i, ln.strip()) for i, ln in enumerate(fn_lines) if not ln.lstrip().startswith("#")]
    rem_locs = {}
    for needle in _REMAINDER_LINES:
        hits = [no for no, ln in code_lines if re.sub(r"\s+#.*$", "", ln) == needle]     # trailing comments ignored
        assert len(hits) == 1, f"remainder line not unique in the certifier: {needle} ({len(hits)})"
        rem_locs[needle] = hits[0]
    chart_locs = {}
    for needle in _CHART_AND_ROUNDING_LINES:
        hits = [no for no, ln in code_lines if re.sub(r"\s+#.*$", "", ln) == needle]
        assert len(hits) == 1, f"chart/rounding line not unique in the certifier: {needle} ({len(hits)})"
        chart_locs[needle] = hits[0]
    fn_raw = "".join(fn_lines)
    assert "float(cl_q.b)" not in fn_raw and "float(c0_q.b)" not in fn_raw, \
        "float64 intermediate rounding still present in positive-part edge asymptotics"
    import ast as _ast
    s21_text_r3 = (SCRIPT_DIR / "s21_gate20a2b_certify_inverse.py").read_text()
    s21_k5_fn = next(nd for nd in _ast.walk(_ast.parse(s21_text_r3))
                     if isinstance(nd, _ast.FunctionDef) and nd.name == "certify_stage2_c43_k5_inputs_iv")
    s21_k5_src = _ast.get_source_segment(s21_text_r3, s21_k5_fn)
    k5_hits = [s21_k5_fn.lineno + idx for idx, ln in enumerate(s21_k5_src.splitlines())
               if not ln.lstrip().startswith("#")
               and ln.strip() == "cap_info_k5 = G20A.certify_corner_caps_mpiv(surr_data, ltps_data, r_tiny=R_TINY)"]
    assert len(k5_hits) == 1, f"expected unique R_TINY=1.8e-7 cap call in certify_stage2_c43_k5_inputs_iv: {k5_hits}"
    assert 'assert cap_info_k5["r_tiny"] >= R_TINY' in s21_k5_src, "missing r_tiny assertion in certify_stage2_c43_k5_inputs_iv"
    assert 'state["cap_info"]' not in s21_k5_src, "certify_stage2_c43_k5_inputs_iv still reads 1e-7 state['cap_info']"
    stage4_k5_cap_line = k5_hits[0]
    i_ray = next(i for i, ln in enumerate(fn_lines) if "Symbolic 3-sector boundary cancellation on every active ray" in ln)
    i_end = next(i for i, ln in enumerate(fn_lines) if "cap_sym_diagnostics[orb] = {" in ln)
    r_pows = {}
    for i in range(i_ray, i_end):
        ln = fn_lines[i]
        if ln.lstrip().startswith("#"):
            continue
        for mt in re.finditer(r"R_disk \*\* (\((?:[^()]|\([^()]*\))*\)|[A-Za-z_][A-Za-z_0-9]*)", ln):
            expr = "R_disk ** " + mt.group(1)
            assert expr in _R_DISK_POWERS, f"unlisted power of the outer radius at line {fn_line0 + i}: {expr}"
            r_pows.setdefault(expr, []).append(fn_line0 + i)
        assert "/ (R_disk" not in ln and "/ R_disk" not in ln and "R_disk ** -" not in ln and "R_disk ** (-" not in ln, \
            f"division by a power of the outer radius at line {fn_line0 + i}"
    assert set(r_pows) == set(_R_DISK_POWERS), f"listed power of the outer radius not found: {set(_R_DISK_POWERS) - set(r_pows)}"
    n_tables = sum(1 for _no, ln in code_lines if "ray_taylor_table(g," in ln)
    assert n_tables == 3 and all("RAY_TAYLOR_ORDER))" in ln for _no, ln in code_lines if "ray_taylor_table(g," in ln), \
        "a Taylor table of the ray block is not built to RAY_TAYLOR_ORDER"
    # tip (face, corner) table against the C99 edge runs of `main`
    main_src = inspect.getsource(G20A.main)
    ends = {}
    for mt in re.finditer(r'\(\d, "(e12|e24|e8)",\s*([^,]+),\s*([^)]+)\),', main_src):
        for part in (mt.group(2), mt.group(3)):
            for fc in re.finditer(r"tiny_t\[(\d)\]\[(\d)\]\[\d\]", part):
                ends.setdefault(mt.group(1), set()).add((int(fc.group(1)), int(fc.group(2))))
    for nm_, key in (("t_e48_lo_cands", "e48_lo"), ("t_e48_hi_cands", "e48_hi")):
        cand = [ln for ln in main_src.splitlines() if ln.strip().startswith(nm_ + " = [")]
        assert len(cand) == 1, f"{nm_} not found exactly once in main"
        ends[key] = {(int(a), int(b)) for a, b in re.findall(r"tiny_t\[(\d)\]\[(\d)\]\[\d\]", cand[0])}
    tips_ok = {}
    by_end: dict = {}
    for ray, end in _RAY_EDGE_END.items():
        by_end.setdefault(end, set()).update(G20A.RAY_TIP_FACE_CORNERS[ray])
    assert set(G20A.RAY_TIP_FACE_CORNERS) == set(_RAY_EDGE_END)
    for end, fcs in by_end.items():
        assert ends.get(end) == fcs, f"tip table differs from the edge runs of main at {end}: {ends.get(end)} vs {fcs}"
        tips_ok[end] = sorted(list(fc) for fc in fcs)
    act = re.search(r"active_rays = \{(.*?)\n    \}", inspect.getsource(G20A.certify_corner_caps_mpiv), re.S)
    act_map = {(a, int(b)): c for a, b, c in re.findall(r'\("(w\d+d?)", (\d)\): \("(e\d+)",', act.group(1))}
    assert {ray: end.split("_")[0] for ray, end in _RAY_EDGE_END.items()} == act_map, "active rays differ from the tip table"

    # ------------------------------------------------------------------ N. negative controls
    controls = {}
    ctl_ray = ("w24", 2)                      # e48 at 24k: three curved sheets
    pr = prepared[ctl_ray]
    ns, det = pr["ns"], pr["det"]

    def raises(fn) -> tuple:
        try:
            fn()
            return False, ""
        except AssertionError as exc:
            return True, str(exc).split(":")[0][:110]

    # N1. omitted fourth gradient order
    ns3 = dict(vars(G20A))
    ns3.update({"g": g_iv, "k": ctl_ray[1], "h_th": h_th, "w_lo": pr["w_lo"], "wx_lo": pr["wx_lo"], "wy_lo": pr["wy_lo"],
                "NU_CUT": nu_cut, "ANG_CUT": nu_cut - 1.0, "RAY_TAYLOR_ORDER": n - 1})
    exec(ray_code, ns3)
    bad = sum(len(br.mismatches(det["kept"][idx][c], ns3["sheet_rs"][idx][nm_]))
              for idx in range(3) for c, nm_ in ((1, "wx"), (2, "wy")))
    controls["omitted_fourth_gradient_order | certifier ray block with order-3 tables against the exact port"] = {
        "mutation": "RAY_TAYLOR_ORDER = 3 in the namespace of the certifier's ray block (source text unchanged)",
        "n_mismatching_gradient_coefficients": bad, "detected": bool(bad > 0)}
    det3: dict = {}
    boundary_residuals(gx, pr["w_sp"], ctl_ray[1], inc_cap, {}, grad_order=n - 1, detail=det3)
    lost = sum(len(ser_add(det["kept"][idx][c], det3["kept"][idx][c], -1)) for idx in range(3) for c in (1, 2))
    controls["omitted_fourth_gradient_order | exact port with order-3 gradient tables"] = {
        "n_lost_coefficients_nonzero_in_R": lost, "detected": bool(lost > 0)}
    it3 = []
    for idx in range(3):
        f = det["f_list"][idx]
        tab3 = G20A.ray_taylor_table(g_iv, pr["wx_lo"][f], ns["th_ray"][idx], n - 1)
        it3.append({"label": f"order-3 table sheet {f}", "ser": pr["wx_lo"][f], "w_ser": pr["w_lo"][f], "comp": "x",
                    "th": ns["th_ray"][idx], "tab": tab3, "dx": ns["sheet_rs"][idx]["dx"], "dy": ns["sheet_rs"][idx]["dy"],
                    "kept": ns3["sheet_rs"][idx]["wx"], "cap": nu_cut - 1.0})
    stopped, msg = raises(lambda: G20A.ray_fourth_order_crosscheck(g_iv, it3))
    controls["omitted_fourth_gradient_order | certifier cross-check on order-3 tables"] = {"assertion": msg, "detected": stopped}
    stopped, msg = raises(lambda: G20A.ray_remainder_power(g_iv, 1, n - 1, iv(G20A.RAY_ALPHA_ANG)))
    controls["omitted_fourth_gradient_order | remainder-power guard for an order-3 gradient table"] = {
        "call": "ray_remainder_power(g, 1, 3, 3.50)  (remainder exponent 5 nu2 - 5 < 3.50)", "assertion": msg, "detected": stopped}

    # N2. insufficient intermediate cut
    sh0 = ns["sheet_rs"][0]
    stopped, msg = raises(lambda: G20A.ray_taylor_eval(g_iv, ns["wxt_tab"][0], sh0["dx"], sh0["dy"], nu_cut - 1.0, margin=3.0))
    controls["insufficient_intermediate_cut | certifier guard (margin 3 with order-4 gradient tables)"] = {
        "assertion": msg, "detected": stopped}
    cut_lost = 0
    for idx in range(3):
        dx, dy = det["shifts"][idx]
        for tab, c in ((det["wxt"][idx], 1), (det["wyt"][idx], 2)):
            low = eval_rt(tab, dx, dy, ang_cap, {}, margin=F(3), check=False)
            cut_lost += len(ser_add(det["kept"][idx][c], low, -1))
    controls["insufficient_intermediate_cut | exact port with margin 3 (guard disabled)"] = {
        "n_lost_coefficients_nonzero_in_R": cut_lost, "detected": bool(cut_lost > 0)}
    ev_src = inspect.getsource(G20A.ray_taylor_eval)
    guard_txt = ev_src[ev_src.index("            assert _ab_iv(g, na_c, nb_c).a > -margin"):]
    guard_txt = guard_txt[:guard_txt.index("\n", guard_txt.index("\n") + 1) + 1]
    assert ev_src.count(guard_txt) == 1 and guard_txt.count("\n") == 2
    ns_m = dict(vars(G20A))
    exec(compile(ev_src.replace(guard_txt, "            pass\n"), "<ray_taylor_eval without the table-exponent guard>", "exec"), ns_m)
    it_cut = []
    for idx in range(3):
        f = det["f_list"][idx]
        shx = ns["sheet_rs"][idx]
        kept_bad, _ = ns_m["ray_taylor_eval"](g_iv, ns["wxt_tab"][idx], shx["dx"], shx["dy"], nu_cut - 1.0, want_tail=False, margin=3.0)
        it_cut.append({"label": f"margin-3 kept series sheet {f}", "ser": pr["wx_lo"][f], "w_ser": pr["w_lo"][f], "comp": "x",
                       "th": ns["th_ray"][idx], "tab": ns["wxt_tab"][idx], "dx": shx["dx"], "dy": shx["dy"],
                       "kept": kept_bad, "cap": nu_cut - 1.0})
    stopped, msg = raises(lambda: G20A.ray_fourth_order_crosscheck(g_iv, it_cut))
    controls["insufficient_intermediate_cut | certifier cross-check on a margin-3 kept series (guard removed by source mutation)"] = {
        "mutation": "table-exponent assertion of ray_taylor_eval replaced by pass; margin = 3.0",
        "assertion": msg, "detected": stopped}

    # N3. invalid radial remainder power
    stopped, msg = raises(lambda: G20A.ray_remainder_power(g_iv, 0, n - 2, iv(G20A.RAY_ALPHA_INC)))
    controls["invalid_radial_remainder_power | guard for a remainder exponent below its channel (w, order 2)"] = {
        "call": "ray_remainder_power(g, 0, 2, 4.50)  (remainder exponent 4 nu2 - 3 < 4.50)", "assertion": msg, "detected": stopped}
    R_c = domains["certifier size"]
    r2_ratio = mp.mpf(0)
    ok_ratio = mp.mpf(0)
    for idx in range(3):
        f = det["f_list"][idx]
        w_sup = G20A.ltps_sup_bound_on_disk(g_iv, pr["w_lo"][f], R_c, h_th, -nu2_iv, c_arg_iv)
        g_sup = mp.iv.sqrt(G20A.ltps_sup_bound_on_disk(g_iv, pr["wx_lo"][f], R_c, h_th, iv(1) - nu2_iv, c_arg_iv) ** 2
                           + G20A.ltps_sup_bound_on_disk(g_iv, pr["wy_lo"][f], R_c, h_th, iv(1) - nu2_iv, c_arg_iv) ** 2)
        # the charge of rounds R1 / R2 for the gradient remainder after an order-3 table, per sheet:
        #   1.01 (2 w_ray)^4 (10 g_ray) |z|^{5 nu2 - 4}       (the radial power is one too high)
        c_r2 = mp.mpf((iv(G20A.RAY_NUM_FAC) * ((iv(2) * w_sup) ** 4) * (iv(10) * g_sup)).b)
        pw_r2 = 5 * nu2_m - 4
        rat = remainder_ratios(ctl_ray[0], ctl_ray[1], idx, R_c, n - 1, lambda name, az: c_r2 * az ** pw_r2)
        r2_ratio = max(r2_ratio, rat["d_x w"], rat["d_y w"])
        bfn3, rc3, _d = r3_bounds(ctl_ray[0], ctl_ray[1], idx, R_c, n - 1)
        assert rc3["pair_g"] == (-(n + 1), n + 1)
        rat3 = remainder_ratios(ctl_ray[0], ctl_ray[1], idx, R_c, n - 1, bfn3)
        ok_ratio = max(ok_ratio, rat3["d_x w"], rat3["d_y w"])
    assert ok_ratio <= one_eps, "order-3 remainder exceeds the bound with the derived power 5 nu2 - 5"
    controls["invalid_radial_remainder_power | order-3 gradient remainder against the R1/R2 charge with power 5 nu2 - 4"] = {
        "max_ratio_actual_remainder_over_charge": float(r2_ratio),
        "max_ratio_with_the_derived_power_5nu2_minus_5": float(ok_ratio),
        "detected": bool(r2_ratio > 1)}

    controls.update(foot_controls)
    # N4. omitted incidence chart factor or SO(3) frame rotation factor
    assert e48_24k_scaled_ratio <= one_eps
    controls["omitted_inc_chart_or_frame_factor | e48@24k implicit F2 height g_inc against unscaled |inc| (chart factor 1)"] = {
        "max_ratio_g_inc_over_unscaled_inc": float(e48_24k_unscaled_ratio),
        "max_ratio_with_certified_inc_chart_fac": float(e48_24k_scaled_ratio),
        "detected": bool(e48_24k_unscaled_ratio > mp.mpf("1.005"))}
    q24_inf_norm = max(sum(abs(Q_24[m][j]) for j in range(3)) for m in range(3))
    assert q24_inf_norm <= s3_m * one_eps
    controls["omitted_inc_chart_or_frame_factor | ang48 global component sup-norm against unrotated sector sup-norm (sqrt(3) omitted)"] = {
        "max_ratio_global_linf_over_unscaled_k4_linf": float(q24_inf_norm),
        "max_ratio_with_sqrt3_frame_factor": float(q24_inf_norm / s3_m),
        "detected": bool(q24_inf_norm > mp.mpf("1.4"))}
    all_detected = all(v["detected"] for v in controls.values())
    assert all_detected, f"undetected R3 negative control: {[k for k, v in controls.items() if not v['detected']]}"

    return {
        "spec": "docs/specs/S20v2_A1_R3_shifted_ray_enclosures.md (checks 1-3)",
        "taylor_order_w_and_both_gradient_components": n,
        "intermediate_cut_margin": str(POW_MARGIN), "crosscheck_cut_margin": str(XCHECK_MARGIN),
        "caps": {"incidence_and_shift": "4.55", "gradient": "3.55"},
        "exact": {"arithmetic": "identities in R = K(t)_S[c2, c3, dp]", "orbits": ["w24", "w16", "w6d"], "rays_per_orbit": 4,
                  "sheets_per_ray": 3, "components": ["w", "d_x w", "d_y w"], "statistics": ex_stats, "rays": ex_rays},
        "interval_and_source": {
            "ray_block_source_sha256": hashlib.sha256(ray_src.encode("utf-8")).hexdigest(),
            "test_values": {k: str(v) for k, v in _TestBridge.TEST.items()},
            "all_intervals_overlap_and_abs_diff_below": _TestBridge.TOL,
            "comparisons": {k: v for k, v in iv_stats.items()}},
        "remainder_sample_tests": {
            "evaluation": "55-digit evaluation at 20 complex points per domain (|z| / R in {1, 0.5, 0.01, 0.0001}, "
                          "arg z in {0, +-c_arg/2, +-c_arg}) of F(shifted point) - order-4 Taylor polynomial against the "
                          "certifier's bound ray_taylor_remainder_coeffs; a difference below 1e-42 times the magnitude "
                          "of the evaluated terms is rounding noise and is not compared (sheets whose shift vanishes)",
            "noise_floor_counts": rem_noise,
            "radial_powers": {"w": "6*nu2-5", "d_x w": "6*nu2-6", "d_y w": "6*nu2-6"},
            "domains": {k: mp.nstr(mp.mpf(v.a), 12) for k, v in domains.items()},
            "n_point_evaluations": n_rem_points,
            "max_ratio_remainder_over_bound": {k: float(v) for k, v in rem_worst.items()},
            "tests": rem_tests},
        "neighbourhood_geometry_samples": {k: (float(v) if not isinstance(v, int) else v) for k, v in geo.items()},
        "normal_map_samples": {k: (float(v) if not isinstance(v, int) else v) for k, v in nm.items()},
        "chart_factor_samples": chart_samples,
        "source": {
            "remainder_charge_lines": {k: v for k, v in rem_locs.items()},
            "chart_and_rounding_lines": {k: v for k, v in chart_locs.items()},
            "stage4_k5_cap_call_line": stage4_k5_cap_line,
            "powers_of_the_outer_radius": {k: {"lines": v, "positive_because": _R_DISK_POWERS[k]} for k, v in sorted(r_pows.items())},
            "taylor_tables_built_to_RAY_TAYLOR_ORDER": n_tables,
            "tip_face_corner_table_matches_edge_runs_of_main": tips_ok,
            "active_rays_match": True},
        "negative_controls": {"all_detected": bool(all_detected), "controls": controls},
        "consistent": True,
    }


def truncation_lemma() -> dict:
    """Certified exponent inequalities that make the sub-threshold truncation exact (all reduce to
    lower bounds on nu2 and are checked with the rational enclosure)."""
    checks = {
        # third-order (cubic) and second-Taylor-order contributions lie above the thresholds
        "3*nu2-2 > 2.75 (cubic incidence terms, Taylor order >= 2)": exp_gt(-2, 3, INC_CAP),
        "3*nu2-3 > 1.75 (cubic angle terms, Taylor order >= 2)": exp_gt(-3, 3, ANG_CAP),
        "3*nu2-4 > 0.75 (cubic interior terms)": exp_gt(-4, 3, PDE_CAP),
        "2*nu2-2 > 0.75 (dp * |grad w|^2 interior terms)": exp_gt(-2, 2, PDE_CAP),
        # cross terms of sub-threshold modes beyond (nu2, nu2) and (nu2, 2)
        "nu2+nu3-1 > 2.75 (c2*c3 incidence)": exp_gt(-2, 3, INC_CAP),
        "2+2-1 > 2.75 (dp^2 incidence)": exp_gt(3, 0, INC_CAP),
        "nu2+nu3-2 > 1.75 (c2*c3 angle)": exp_gt(-3, 3, ANG_CAP),
        "2+2-2 > 1.75 (dp^2 angle)": exp_gt(2, 0, ANG_CAP),
        # a surrogate term with exponent > 2.75 cannot re-enter at or below a threshold:
        # every accompanying multiplier has a positive exponent
        "nu2-1 > 0 (first-derivative multipliers)": exp_gt(-1, 1, F(0)),
        "2.75+nu2-2 > 1.75 (shift term above 2.75 times second-derivative table)": exp_gt(0, 1, ANG_CAP - INC_CAP + 2),
        "2*nu2-2 > 0 (two shifts times second-derivative table)": exp_gt(-2, 2, F(0)),
    }
    assert all(checks.values()), f"truncation lemma failed: {checks}"
    return {k: bool(v) for k, v in checks.items()}


def run() -> dict:
    # The certifier module is used for its exact layer (`a1_exact_algebra`, sign patterns) and, in
    # `port_consistency_check` / `certifier_source_check` only, for its interval helpers and for the
    # source text of `certify_corner_caps_mpiv`.
    import s20v2_gate20a2a_certify_surrogate as G20A
    import mpmath as mp
    mp.iv.dps = 50  # 169-bit outward-rounded interval arithmetic for interval checks
    nu2_cert = certify_nu2_enclosure()
    lemma = truncation_lemma()
    ex = G20A.a1_exact_algebra()
    g = ex["gx"]
    b_unit, dp_sign = G20A.A1_B_UNIT, G20A.A1_DP_SIGN
    # Preconditions taken from the certifier's exact layer (all exact statements over K)
    assert ex["nu2_mode_in_kernel"] and ex["phi_hom_24k_in_kernel"] and ex["phi_hom_16i_in_kernel"]
    assert ex["range_ok"] and ex["bordered_y_zero"] and ex["rankb"] == 12
    assert ex["quad_is_pure_E"] and ex["quad_perp_kernel"]
    # phi_quad = kappa e_Q is the exact bordered solution (sum_j quad_xs[j] t^j) / (2t - 1)
    assert all((ex["quad_xs"][j][i] - ex["e_Q"][i] * ex["kappa_num"][j]).is_zero()
               for j in range(len(ex["quad_xs"])) for i in range(12))

    port_check, port_max_diff = port_consistency_check(G20A, ex, b_unit, dp_sign)
    print(f"[T6-PORT] exact port vs certifier interval helpers: {port_check['n_keys_compared']} coefficients in "
          f"{port_check['n_series_compared']} series, max |difference| <= {port_max_diff:.3e}")

    src_check, src_max_diff = certifier_source_check(G20A, ex, b_unit, dp_sign)
    print(f"[T6-PORT] exact port vs the certifier's own ray/interior source blocks (caps 4.55/3.55/2.55): "
          f"{src_check['n_coefficients_compared']} coefficients in {src_check['n_series_compared']} series "
          f"({src_check['n_nonzero_coefficients_above_thresholds_compared']} nonzero above the thresholds), "
          f"max |difference| <= {src_max_diff:.3e}")

    tail_check = interior_tail_path_check(G20A, ex, b_unit, dp_sign)
    print(f"[R2-TAIL] interior tail accounting on both tail paths: {len(tail_check['positive_tests'])} series/domain "
          f"tests within their charges, mixed-tail sharpness {tail_check['mixed_tail_sharpness_max_ratio_2T2_over_charge']}, "
          f"negative controls detected: {sum(v['detected'] for v in tail_check['negative_controls']['controls'].values())}"
          f"/{len(tail_check['negative_controls']['controls'])}")

    ray_check = ray_fourth_order_check(G20A, ex, b_unit, dp_sign)
    es, ivs = ray_check["exact"]["statistics"], ray_check["interval_and_source"]["comparisons"]
    print(f"[R3-RAY] order-4 Taylor tables of w, d_x w, d_y w on every incident sheet: {es['n_items']} exact items "
          f"({es['n_degree4_direct_contraction_identical']} direct contractions identical in R, "
          f"{es['n_leading_nonzero_retained']} nonzero leading degree-4 coefficients retained, "
          f"{es['n_leading_zero_in_R']} zero cases, {es['n_items_without_series_or_shift']} without series or shift); "
          f"certifier source: {ivs['kept']['n_coefficients_compared']} kept, {ivs['degree4_isolated']['n_coefficients_compared']} "
          f"isolated degree-4 and {ivs['degree4_direct_contraction']['n_coefficients_compared']} direct-contraction coefficients compared")
    print(f"[R3-RAY] remainder sample tests: {ray_check['remainder_sample_tests']['n_point_evaluations']} evaluations, "
          f"max ratio remainder / bound {ray_check['remainder_sample_tests']['max_ratio_remainder_over_bound']}; "
          f"negative controls detected: {sum(v['detected'] for v in ray_check['negative_controls']['controls'].values())}"
          f"/{len(ray_check['negative_controls']['controls'])}")

    res_b = statement_B(g, ex, b_unit, dp_sign)
    res_a = statement_A(g, ex, b_unit, dp_sign, F(0))
    guard = res_a.pop("_guard")
    # Same statement with the certifier's own truncation caps (4.55 / 3.55 / 2.55).
    res_a_wide = statement_A(g, ex, b_unit, dp_sign, CERTIFIER_CAP_SHIFT)
    guard_wide = res_a_wide.pop("_guard")
    # Negative controls (non-vacuity): each must produce nonzero sub-threshold coefficients.
    neg = {}
    for name, kw in (("forcing_modes_only_no_phi_quad_no_x_bil", {"forcing_modes_only": True}),
                     ("phi_quad_scaled_by_2", {"quad_scale": 2}),
                     ("x_bil_removed", {"bilin_scale": 0})):
        r = statement_A(g, ex, b_unit, dp_sign, F(0), orbits=("w24",), **kw)["w24"]
        first = r["nonzero_subthreshold_coefficients"][0] if r["nonzero_subthreshold_coefficients"] else None
        neg[name] = {
            "orbit": "w24",
            "n_nonzero_subthreshold_coefficients": r["n_nonzero_subthreshold_coefficients"],
            "first_nonzero_location": None if first is None else
            {kk: first[kk] for kk in ("orbit", "ray", "row", "exponent") if kk in first},
            "detected": bool(r["n_nonzero_subthreshold_coefficients"] > 0),
        }
    neg_ok = all(v["detected"] for v in neg.values())
    # Non-vacuity of (B): q is nonzero on every ray; q_bil is nonzero exactly on the rays that meet
    # a sector with a nonzero pressure coefficient (on the remaining 24k ray all three C_f vanish,
    # so q_bil = 0 there by its definition) and on at least one ray.
    forcings_nonzero = (all(r["quad_is_nonzero"] for r in res_b["rays"])
                        and all(r["bilin_is_nonzero"] == r["pressure_pattern_nonzero_on_ray"]
                                for r in res_b["rays"])
                        and any(r["bilin_is_nonzero"] for r in res_b["rays"]))
    same_wide = all(
        res_a[orb]["n_subthreshold_coefficients_identically_zero"]
        == res_a_wide[orb]["n_subthreshold_coefficients_identically_zero"]
        and res_a[orb]["zero_coefficient_keys"] == res_a_wide[orb]["zero_coefficient_keys"]
        and res_a_wide[orb]["n_nonzero_subthreshold_coefficients"] == 0
        for orb in ("w24", "w16", "w6d"))

    totals = {"inc": 0, "ang": 0, "pde": 0}
    n_nonzero = 0
    for orb in ("w24", "w16", "w6d"):
        for kk in totals:
            totals[kk] += res_a[orb]["n_subthreshold_coefficients_identically_zero"][kk]
        n_nonzero += res_a[orb]["n_nonzero_subthreshold_coefficients"]
    a_ok = (n_nonzero == 0) and all(v > 0 for v in totals.values())
    passed = bool(a_ok and res_b["all_identities_hold"] and same_wide and neg_ok and forcings_nonzero
                  and port_check["consistent"] and src_check["consistent"]
                  and tail_check["consistent"] and tail_check["negative_controls"]["all_detected"]
                  and ray_check["consistent"] and ray_check["negative_controls"]["all_detected"])
    return {
        "schema": "project-kelvin.s20v2.a1_exact_expansion_identity.v1",
        "spec": "docs/specs/S20v2_A1_exact_subthreshold_corner_basis_amendment.md (follow-up T6)",
        "evidence_tag": "[L-PROBE]",
        "arithmetic": "exact: fractions.Fraction coordinates in K = Q(sqrt2, sqrt3); coefficients in "
                      "K(t)[c2, c3, dp] with denominators (2t-1)^a (t+1)^b, t formal (= nu2)",
        "model_ported_from": "s20v2_gate20a2a_certify_surrogate.py::certify_corner_caps_mpiv "
                             "(ltps_dx_dy, ltps_mul_trunc, ltps_eval_ray, ray_taylor_table, ray_taylor_eval, ray-shift fixed "
                             "point, incidence sum, angle sum, interior numerator)",
        "exact_surrogate_coefficients_from": "s20v2_gate20a2a_certify_surrogate.py::a1_exact_algebra "
                                             "(phi_hom, kappa_num * e_Q = quad_xs, bilin_ys), A1_B_UNIT, "
                                             "A1_DP_SIGN",
        "thresholds": {"incidence": "11/4", "angle": "7/4", "interior": "3/4"},
        "nu2_enclosure_used_only_for_exponent_ordering": nu2_cert,
        "truncation_lemma_inequalities": lemma,
        "port_consistency_check": port_check,
        "certifier_source_check": src_check,
        "interior_tail_path_check": tail_check,
        "ray_fourth_order_check": ray_check,
        "truncation_guards": {"caps_equal_thresholds": guard, "certifier_caps_4.55_3.55_2.55": guard_wide},
        "statement_A_identical_vanishing": {
            "all_subthreshold_coefficients_identically_zero": bool(a_ok),
            "total_coefficients_identically_zero": dict(totals),
            "total_coefficients_identically_zero_all": sum(totals.values()),
            "n_nonzero_subthreshold_coefficients": n_nonzero,
            "identical_with_certifier_caps_4.55_3.55_2.55": bool(same_wide),
            "by_orbit": res_a,
        },
        "statement_B_forcing_identity": res_b,
        "closed_form_forcings_non_vacuous": {
            "criterion": "q nonzero on every ray; q_bil nonzero exactly on the rays with a nonzero "
                         "pressure coefficient C_f and on at least one ray",
            "holds": bool(forcings_nonzero),
            "rays_with_nonzero_q": [r["ray"] for r in res_b["rays"] if r["quad_is_nonzero"]],
            "rays_with_nonzero_q_bil": [r["ray"] for r in res_b["rays"] if r["bilin_is_nonzero"]],
        },
        "negative_controls": {"all_detected": bool(neg_ok), "controls": neg},
        "PASS": passed,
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
    res = run()
    a = res["statement_A_identical_vanishing"]
    b = res["statement_B_forcing_identity"]
    print("[T6-A] sub-threshold residual coefficients of the certifier model on w_sub^exact, exact in K(t)[c2, c3, dp]:")
    for orb in ("w24", "w16", "w6d"):
        r = a["by_orbit"][orb]
        print(f"       {orb}: identically zero {r['n_subthreshold_coefficients_identically_zero']}, "
              f"nonzero {r['n_nonzero_subthreshold_coefficients']}")
        for nz in r["nonzero_subthreshold_coefficients"]:
            print(f"       NONZERO: {json.dumps(nz)}")
    print(f"[T6-A] total identically zero = {a['total_coefficients_identically_zero']} "
          f"(sum {a['total_coefficients_identically_zero_all']}), nonzero = {a['n_nonzero_subthreshold_coefficients']}, "
          f"identical with certifier caps 4.55/3.55/2.55 = {a['identical_with_certifier_caps_4.55_3.55_2.55']}")
    for r in b["rays"]:
        print(f"[T6-B] ray {r['ray']}: quad == closed form: {r['quadratic_c2^2_angle_coefficient_equals_closed_form_quad_rhs_V']}, "
              f"bilin == closed form: {r['bilinear_c2*dp_angle_coefficient_equals_closed_form_bilin_rhs_V']}, "
              f"projected rows: {r['projected_rows_equal']}, == certifier q / q_bil rows: "
              f"{r['model_rows_equal_certifier_exact_layer_q_rows'] and r['model_rows_equal_certifier_exact_layer_qb_rows']}, "
              f"incidence forcings zero: "
              f"{r['quadratic_incidence_coefficient_identically_zero'] and r['bilinear_incidence_coefficient_identically_zero']}, "
              f"no other forcing: {r['no_other_subthreshold_forcing_monomial']}")
    for name, v in res["negative_controls"]["controls"].items():
        print(f"[T6-NEG] {name}: nonzero sub-threshold coefficients = {v['n_nonzero_subthreshold_coefficients']} "
              f"(detected: {v['detected']})")
    nv = res["closed_form_forcings_non_vacuous"]
    print(f"[T6-B] closed forms non-vacuous: {nv['holds']} (q nonzero on rays {nv['rays_with_nonzero_q']}, "
          f"q_bil nonzero on rays {nv['rays_with_nonzero_q_bil']})")
    if write:
        out_path.write_text(json.dumps(res, indent=2) + "\n")
        print(f"[T6] wrote {out_path.relative_to(ROOT) if out_path.is_relative_to(ROOT) else out_path}")
    print("A1_EXACT_EXPANSION_IDENTITY: " + ("PASS" if res["PASS"] else "FAIL"))
    return 0 if res["PASS"] else 1


if __name__ == "__main__":
    sys.exit(main())
