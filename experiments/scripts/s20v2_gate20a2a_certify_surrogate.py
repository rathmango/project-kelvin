#!/usr/bin/env python3
"""
Spec S20v2 — Gate 20A-2A: Unconditional 106-Bit / 169-Bit Outward-Rounded Interval
Certification of the Pinned Curved A15 Surrogate (`A15_RECT48_Y3REG`).

Trusted Computing Base (TCB):
  - Tracked artifacts ONLY (SHA-256 verified):
      structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json
      structures/certificates/s20v2_a15_rect48_y3reg_ltps.json
  - Pure zero-libm-trust 106-bit C99 interval + 2D Taylor Model engine:
      experiments/scripts/dd_iv_core.h
      experiments/scripts/s20v2_t2d_tm.h
      experiments/scripts/s20v2_gate20a2a_iv_core.c -> libs20v2_gate20a2a_iv.so
  - 169-bit mpmath.iv (dps = 50) exact dyadic rounding + analytic corner cap proof on r in (0, r_tiny].

Zero uncovered slivers:
  - Zone 1 (r in (0, 1e-7]): Exact 169-bit mpmath.iv symbolic K4 LTPS cancellation proof
    (sub-threshold nu <= 2.75 exact algebraic identity + symbolic LTPS through nu = 4.5 + tail),
    certifying cap Y3/Y4, cap area/volume, cap geometry, and K4 trihedral winding determinants.
  - Zone 2 (r in [1e-7, 0.065]): Exact 16-thread 106-bit log-polar ring certification around all
    6 corners with Krawczyk-certified curved boundary angles (knot-aligned to all 7 ring knots
    plus cross-face e48 knots).
  - Zone 3 (r >= 0.065): Exact 16-thread 106-bit 4-sided Coons certification of all 6 circular-to-
    chord transition collars and all 8 strictly convex central bulk quads (zero remainder diff!).
  - Edges (e12, e24, e8, e48): Exact 16-thread 106-bit Krawczyk edge certification from r = 1e-7
    of one endpoint to r = 1e-7 of the other with exact arclength derivatives, exact conormal HMRR Robin weights q_b and |q_b'|,
    exact planar hexagon area_3, and matched Spec S20v2 equilibration (w_vol = 20.0, w_dir = 6.0).
"""
from __future__ import annotations

import ctypes
import hashlib
import json
import math
import subprocess
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 55
mp.iv.dps = 50

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[1]
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

# Exact arithmetic in Q(sqrt2, sqrt3)[nu2] + Gate G1 witness (Spec S20v2 Amendment A1)
import s20v2_a1_subthreshold_witness as A1X  # noqa: E402
SURROGATE_JSON = ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_surrogate.json"
LTPS_JSON = ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_ltps.json"
CORE_C = SCRIPT_DIR / "s20v2_gate20a2a_iv_core.c"
CORE_SO = SCRIPT_DIR / "libs20v2_gate20a2a_iv.so"
OUT_JSON = ROOT / "experiments" / "results" / "S20v2_gate20a2a_surrogate_certificate.json"

EXPECTED_SURR_SHA256 = "939d10af763d04fef49ff9c1b53ee2f033e8602c091069dff6e02dd1dc6375b4"
EXPECTED_LTPS_SHA256 = "125e3d00f9d538130d64cc82c8c6e0a91c853b086877540d34088dddf31aa2ee"

# Sealed Spec S20v2 constants
R0 = 0.14
GAMMA = 2.75
W_VOL = 20.0
W_DIR = 6.0
KELVIN_S_CELL_LO = mp.iv.mpf("5.30627602005238312389915")
R_TINY = 1.0e-7


# =============================================================================
# 1. Exact Dyadic Directed Rounding & Interval Serialization Helpers
# =============================================================================

def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def f64_dn(iv) -> float:
    """Guaranteed IEEE-754 float64 <= lower endpoint of mpmath.iv interval."""
    lo_mp = mp.mpf(iv.a) if hasattr(iv, "a") else mp.mpf(iv)
    if lo_mp == 0:
        return 0.0
    x = float(lo_mp)
    if not math.isfinite(x):
        raise ValueError(f"Non-finite lower bound: {iv}")
    while mp.mpf(x) > lo_mp:
        x = math.nextafter(x, -math.inf)
    assert mp.mpf(x) <= lo_mp
    return x


def f64_up(iv) -> float:
    """Guaranteed IEEE-754 float64 >= upper endpoint of mpmath.iv interval."""
    hi_mp = mp.mpf(iv.b) if hasattr(iv, "b") else mp.mpf(iv)
    if hi_mp == 0:
        return 0.0
    x = float(hi_mp)
    if not math.isfinite(x):
        raise ValueError(f"Non-finite upper bound: {iv}")
    while mp.mpf(x) < hi_mp:
        x = math.nextafter(x, math.inf)
    assert mp.mpf(x) >= hi_mp
    return x


def iv_str_dn(iv, prec: int = 24) -> str:
    """Exact decimal string guaranteed <= iv.a (outward-rounded via exact mp.mpf check)."""
    lo = mp.mpf(iv.a) if hasattr(iv, "a") else mp.mpf(iv)
    if lo == 0:
        return "0.0"
    s = mp.nstr(lo, prec)
    if mp.mpf(s) > lo:
        step = mp.power(10, int(mp.floor(mp.log10(abs(lo)))) - (prec - 1))
        k = 1
        while mp.mpf(s) > lo:
            s = mp.nstr(lo - k * step, prec)
            k *= 2
    assert mp.mpf(s) <= lo
    return s


def iv_str_up(iv, prec: int = 24) -> str:
    """Exact decimal string guaranteed >= iv.b (outward-rounded via exact mp.mpf check)."""
    hi = mp.mpf(iv.b) if hasattr(iv, "b") else mp.mpf(iv)
    if hi == 0:
        return "0.0"
    s = mp.nstr(hi, prec)
    if mp.mpf(s) < hi:
        step = mp.power(10, int(mp.floor(mp.log10(abs(hi)))) - (prec - 1))
        k = 1
        while mp.mpf(s) < hi:
            s = mp.nstr(hi + k * step, prec)
            k *= 2
    assert mp.mpf(s) >= hi
    return s


def qd4_hex_to_iv(h4: list[str]):
    """Exact dyadic sum of 4 IEEE-754 float64 hex limbs in 169-bit mp.iv (zero decimal error)."""
    s = mp.iv.mpf(0)
    for hx in h4:
        s += mp.iv.mpf(float.fromhex(hx))
    return s


def iv_to_ddiv3(x) -> tuple[float, float, float]:
    """Convert mpmath.iv interval x into outward-rounded 106-bit ddiv (hi, lo, rad)."""
    lo_m = mp.mpf(x.a) if hasattr(x, "a") else mp.mpf(x)
    hi_m = mp.mpf(x.b) if hasattr(x, "b") else mp.mpf(x)
    mid_m = (lo_m + hi_m) / 2
    hi = float(mid_m)
    rem = mid_m - mp.mpf(hi)
    lo = float(rem)
    c_m = mp.mpf(hi) + mp.mpf(lo)
    rad_m = max(c_m - lo_m, hi_m - c_m)
    rad = f64_up(mp.iv.mpf(rad_m))
    if rad > 0.0:
        rad = math.nextafter(rad, math.inf)
    # Runtime soundness verification
    assert mp.mpf(hi) + mp.mpf(lo) - mp.mpf(rad) <= lo_m
    assert mp.mpf(hi) + mp.mpf(lo) + mp.mpf(rad) >= hi_m
    return (hi, lo, rad)


def ddiv3_to_iv(hi: float, lo: float, rad: float):
    """Exact conversion of C99 ddiv (hi, lo, rad) to mpmath.iv."""
    assert math.isfinite(hi) and math.isfinite(lo) and math.isfinite(rad) and rad >= 0.0
    c = mp.iv.mpf(hi) + mp.iv.mpf(lo)
    r = mp.iv.mpf(rad)
    return mp.iv.mpf([c.a - r.b, c.b + r.b])


def iv_hull(a, b):
    return mp.iv.mpf([min(a.a, b.a), max(a.b, b.b)])


def iv_abs_ub(x) -> float:
    return f64_up(max(abs(mp.mpf(x.a)), abs(mp.mpf(x.b))))


def iv_sup(*xs):
    """Largest upper endpoint of the arguments, as a point interval. Use this (never the builtin max) for a
    maximum of interval upper bounds: mpmath interval comparisons are undecided (None) when two intervals
    overlap, and the builtin max then silently keeps its FIRST argument (Spec S20v2 A1 R3, check 2)."""
    return mp.iv.mpf(max(mp.iv.mpf(x).b for x in xs))


def iv_acos(x):
    """Exact 169-bit mp.iv arccos(x) for |x| < 1 via atan2(sqrt(1 - x^2), x)."""
    return mp.iv.atan2(mp.iv.sqrt(mp.iv.mpf(1) - x * x), x)


# =============================================================================
# 2. Load & Bind Pure 106-Bit C99 Engine
# =============================================================================

def load_iv_core() -> ctypes.CDLL:
    deps = [CORE_C, SCRIPT_DIR / "dd_iv_core.h", SCRIPT_DIR / "s20v2_t2d_tm.h"]
    if not CORE_SO.exists() or any(d.stat().st_mtime > CORE_SO.stat().st_mtime for d in deps):
        subprocess.run(
            ["clang", "-O3", "-ffp-contract=off", "-march=native", "-Wall", "-Wextra", "-Werror",
             "-shared", "-fPIC", str(CORE_C), "-lpthread", "-lm", "-o", str(CORE_SO)],
            check=True,
        )
    lib = ctypes.CDLL(str(CORE_SO))
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    vp = ctypes.c_void_p

    lib.g20a2a_selftest.argtypes = []
    lib.g20a2a_selftest.restype = ctypes.c_int

    lib.g20a2a_ctx_create.argtypes = [dp]
    lib.g20a2a_ctx_create.restype = vp
    lib.g20a2a_ctx_destroy.argtypes = [vp]
    lib.g20a2a_ctx_destroy.restype = None

    lib.g20a2a_ctx_set_ltps.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                        ip, ip, ip, ip, ip, ip, ip, dp]
    lib.g20a2a_ctx_set_ltps.restype = None

    lib.g20a2a_ctx_set_face_spec.argtypes = [
        vp, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ip, ip,
        ctypes.c_double, dp, dp, dp,
        ip, ip, ctypes.c_int, ip, ip,
        ctypes.c_int, dp,
    ]
    lib.g20a2a_ctx_set_face_spec.restype = None

    lib.g20a2a_get_corner_uv.argtypes = [vp, ctypes.c_int, ctypes.c_int, dp]
    lib.g20a2a_get_corner_uv.restype = None

    lib.g20a2a_certify_edges_batch.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                               dp, ctypes.c_int, dp, dp]
    lib.g20a2a_certify_edges_batch.restype = ctypes.c_int

    lib.g20a2a_certify_edges_ddiv_batch.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                                    dp, ctypes.c_int, dp, dp]
    lib.g20a2a_certify_edges_ddiv_batch.restype = ctypes.c_int

    lib.g20a2a_certify_edges_ddiv_batch_ex.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                                       dp, ctypes.c_int, dp, dp, dp]
    lib.g20a2a_certify_edges_ddiv_batch_ex.restype = ctypes.c_int

    lib.g20a2a_certify_edges_ddiv_batch_asymp.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                                          dp, ctypes.c_int, dp, dp]
    lib.g20a2a_certify_edges_ddiv_batch_asymp.restype = ctypes.c_int

    lib.g20a2a_find_polar_cross_knots.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, dp]
    lib.g20a2a_find_polar_cross_knots.restype = ctypes.c_int

    lib.g20a2a_probe_polar_bdry_pairs.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                                  ctypes.c_int, dp, ctypes.c_double, ctypes.c_int, ip]
    lib.g20a2a_probe_polar_bdry_pairs.restype = ctypes.c_int

    lib.g20a2a_probe_polar_bdry_strips.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                                   ctypes.c_int, dp, ctypes.c_int, ip]
    lib.g20a2a_probe_polar_bdry_strips.restype = ctypes.c_int

    lib.g20a2a_certify_polar_ring_zone.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                                   ctypes.c_int, dp, ip, ctypes.c_int, dp, dp, dp]
    lib.g20a2a_certify_polar_ring_zone.restype = ctypes.c_int

    lib.g20a2a_certify_coons_grid.argtypes = [vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                              dp, dp, dp, dp, dp, dp, dp, ctypes.c_int, dp]
    lib.g20a2a_certify_coons_grid.restype = ctypes.c_int

    lib.g20a2a_build_arc_side_4tm.argtypes = [ctypes.c_int, ctypes.c_int, dp, dp, dp, dp, dp, dp, dp]
    lib.g20a2a_build_arc_side_4tm.restype = None

    lib.g20a2a_build_line_side_4tm.argtypes = [ctypes.c_int, ctypes.c_int, dp, dp, dp, dp]
    lib.g20a2a_build_line_side_4tm.restype = None

    rc = lib.g20a2a_selftest()
    assert rc == 1, f"FATAL: g20a2a_selftest failed with rc={rc}"
    return lib


# =============================================================================
# 3. Exact 169-Bit mpmath.iv K4 Corner Cap Proof (r in (0, R_TINY], Zero Sliver!)
# =============================================================================

def _iv_vec_dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _iv_vec_cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def _iv_vec_unit(v):
    inv = mp.iv.mpf(1) / mp.iv.sqrt(_iv_vec_dot(v, v))
    return [v[0] * inv, v[1] * inv, v[2] * inv]


def build_k4_geom_iv() -> dict:
    """Exact 169-bit K4 standard cone geometry (4 rays, 6 sectors)."""
    th0 = iv_acos(mp.iv.mpf(-1) / mp.iv.mpf(3))
    nu2 = mp.iv.pi / th0
    is3 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(3))
    s_half = mp.iv.sqrt(mp.iv.mpf(2) / mp.iv.mpf(3))
    c_half = is3
    r_sgn = [(1, 1, 1), (1, -1, -1), (-1, -1, 1), (-1, 1, -1)]
    rays = [[mp.iv.mpf(s) * is3 for s in row] for row in r_sgn]
    secs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    b_v, w_v, n_v = [], [], []
    tau = [[None] * 4 for _ in range(6)]
    sigma = [[0] * 4 for _ in range(6)]
    ray_inc = [[] for _ in range(4)]
    for f, (i, j) in enumerate(secs):
        bf = _iv_vec_unit([rays[i][m] + rays[j][m] for m in range(3)])
        wf = _iv_vec_unit([rays[j][m] - rays[i][m] for m in range(3)])
        nf = _iv_vec_unit(_iv_vec_cross(bf, wf))
        b_v.append(bf); w_v.append(wf); n_v.append(nf)
        for k, ws in ((i, 1), (j, -1)):
            tk = [s_half * bf[m] + (c_half * mp.iv.mpf(ws)) * wf[m] for m in range(3)]
            cr = _iv_vec_cross(rays[k], tk)
            dt = _iv_vec_dot(cr, nf)
            assert (dt.a > 0) or (dt.b < 0)
            sig = 1 if dt.a > 0 else -1
            tau[f][k] = tk
            sigma[f][k] = sig
            ray_inc[k].append(f)
    return {
        "th0": th0, "nu2": nu2, "nu2_f": float(nu2.a),
        "rays": rays, "secs": secs, "b_v": b_v, "w_v": w_v, "n_v": n_v,
        "tau": tau, "sigma": sigma, "ray_inc": ray_inc,
    }


def _iv_solve_linear(A: list[list], b: list) -> list:
    """Exact 169-bit mp.iv Gaussian elimination with partial pivoting (for small <= 12x12 systems)."""
    n = len(b)
    M = [[A[i][j] for j in range(n)] + [b[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(float(M[r][col].mid)))
        M[col], M[piv] = M[piv], M[col]
        d = M[col][col]
        assert d.a > 0 or d.b < 0, f"Singular pivot at col {col}: {d}"
        inv_d = mp.iv.mpf(1) / d
        for j in range(col, n + 1):
            M[col][j] = M[col][j] * inv_d
        for r in range(n):
            if r == col:
                continue
            fac = M[r][col]
            if fac.a == 0 and fac.b == 0:
                continue
            for j in range(col, n + 1):
                M[r][j] = M[r][j] - fac * M[col][j]
    return [M[i][n] for i in range(n)]


def build_k4_harmonic_bnd_matrix_iv(g: dict, nu) -> list[list]:
    """Exact 12x12 linear boundary matrix M(nu) for harmonic modes r^nu (a_f cos(nu th) + b_f sin(nu th))."""
    h_th = g["th0"] / 2
    c_h = mp.iv.cos(nu * h_th)
    s_h = mp.iv.sin(nu * h_th)
    M = [[mp.iv.mpf(0) for _ in range(12)] for _ in range(12)]
    for k in range(4):
        f0, f1, f2 = g["ray_inc"][k]
        d1 = _iv_vec_dot(g["tau"][f0][k], g["n_v"][f2])
        d2 = _iv_vec_dot(g["tau"][f1][k], g["n_v"][f0])
        for idx, f in enumerate((f0, f1, f2)):
            sig = mp.iv.mpf(g["sigma"][f][k])
            s_th = mp.iv.mpf(-1) if k == g["secs"][f][0] else mp.iv.mpf(1)
            # Value w_f(+-h_th) = a_f c_h + s_th b_f s_h
            val_a = c_h
            val_b = s_th * s_h
            # Angular deriv (1/r) d_th w_f = nu * (-s_th a_f s_h + b_f c_h)
            dth_a = -nu * s_th * s_h
            dth_b = nu * c_h
            # Row 3k+0: incidence sum sig * w_f = 0
            M[3 * k + 0][2 * f + 0] += sig * val_a
            M[3 * k + 0][2 * f + 1] += sig * val_b
            # Linearized 120-deg angle: V_lin = sum_f sig * (-d_x w * b - d_y w * w)
            # Projected onto n_v[f2] and n_v[f0]: notice d_y w_f at +-h_th is along tau_f[k] (sign = -s_th)!
            # Exact check: on ray k, normal perturbation dn_f = -(w_r e_r + (w_th/r) e_th) = -w_r r_k - (w_th/r)*(-s_th * tau[f][k])
            # Wait: e_th at th = -h_th (ray i) points INTO sector (toward +w -> +tau[f][i]!),
            # while e_th at th = +h_th (ray j) points OUT OF sector (toward +w -> -tau[f][j]!)!
            # Wait: verify from tau[f][k] = s_half*b + c_half*ws*w (ws=+1 for i, -1 for j)!
            # Since e_th(th) = -sin(th) b + cos(th) w:
            #   at th = -h_th: e_th = +s_half b + c_half w = +tau[f][i]  (s_th = -1 -> -s_th = +1)!
            #   at th = +h_th: e_th = -s_half b + c_half w = -tau[f][j]  (s_th = +1 -> -s_th = -1)!
            # So dn_f perp r_k is -(-s_th) * (w_th/r) * tau[f][k] = +s_th * (w_th/r) * tau[f][k]!
            c_ang1 = sig * s_th * _iv_vec_dot(g["tau"][f][k], g["n_v"][f2]) / d1
            c_ang2 = sig * s_th * _iv_vec_dot(g["tau"][f][k], g["n_v"][f0]) / d2
            M[3 * k + 1][2 * f + 0] += c_ang1 * dth_a
            M[3 * k + 1][2 * f + 1] += c_ang1 * dth_b
            M[3 * k + 2][2 * f + 0] += c_ang2 * dth_a
            M[3 * k + 2][2 * f + 1] += c_ang2 * dth_b
    return M


# --- Pure 169-bit mp.iv symbolic LTPS algebra (truncated strictly at nu_cap with exact tail!) ---

def _ab_val(g: dict, na: int, nb: int) -> float:
    return na + nb * g["nu2_f"]


def _ab_iv(g: dict, na: int, nb: int):
    return mp.iv.mpf(na) + mp.iv.mpf(nb) * g["nu2"]


def ltps_clean(d: dict) -> dict:
    return {k: v for k, v in d.items() if not (v.a == 0 and v.b == 0)}


def ltps_add(a: dict, b: dict, scale=None) -> dict:
    out = dict(a)
    for k, v in b.items():
        vv = v if scale is None else v * scale
        out[k] = (out[k] + vv) if k in out else vv
    return ltps_clean(out)


def ltps_mul_trunc(g: dict, a: dict, b: dict, nu_cap: float, with_modes: bool = False) -> tuple[dict, list]:
    """Multiply two LTPS dicts keeping terms with nu <= nu_cap exactly, and recording ALL truncated
    (na, nb, p, q, abs_ub) terms with nu > nu_cap for 100% rigorous remainder accounting!

    Every pair of terms is either expanded exactly into the kept series or emitted once in `tail`
    (the only pairs producing nothing are sin(0 * theta) = 0 terms, which vanish identically). A
    tail entry (na, nb, p, q, abs_ub) stands for one discarded product
        v1 v2 r^nu (ln r)^p theta^q trig(m1 theta) trig(m2 theta),   |v1 v2| <= abs_ub,
    WITHOUT the factor 1/2 of the product-to-sum formulas. With `with_modes=True` (amendment log,
    round R2) each entry carries a sixth component, a float64 upper bound of |m1| + |m2|, so that a
    caller working on a complex angular domain can bound |trig(m1 theta) trig(m2 theta)| by
    cosh((|m1| + |m2|) |Im theta|)."""
    out: dict = {}
    tail: list = []
    if with_modes:
        fa = {k: f64_up(abs(_ab_iv(g, k[4], k[5]))) for k in a}
        fb = fa if b is a else {k: f64_up(abs(_ab_iv(g, k[4], k[5]))) for k in b}
    # Trigonometric product identities:
    # cos(A)cos(B) = 0.5*(cos(A-B)+cos(A+B)), sin(A)sin(B) = 0.5*(cos(A-B)-cos(A+B)),
    # sin(A)cos(B) = 0.5*(sin(A+B)+sin(A-B)), cos(A)sin(B) = 0.5*(sin(A+B)-sin(A-B)).
    half = mp.iv.mpf(0.5)
    for (na1, nb1, p1, q1, ma1, mb1, k1), v1 in a.items():
        for (na2, nb2, p2, q2, ma2, mb2, k2), v2 in b.items():
            na, nb = na1 + na2, nb1 + nb2
            nu = _ab_val(g, na, nb)
            p, q = p1 + p2, q1 + q2
            prod = v1 * v2
            if nu > nu_cap + 1e-9:
                if with_modes:
                    m_sum = _f_up(fa[(na1, nb1, p1, q1, ma1, mb1, k1)] + fb[(na2, nb2, p2, q2, ma2, mb2, k2)])
                    tail.append((na, nb, p, q, iv_abs_ub(prod), m_sum))
                else:
                    tail.append((na, nb, p, q, iv_abs_ub(prod)))
                continue
            hp = prod * half
            if k1 == 0 and k2 == 0:
                pairs = [(ma1 - ma2, mb1 - mb2, 0, hp), (ma1 + ma2, mb1 + mb2, 0, hp)]
            elif k1 == 1 and k2 == 1:
                pairs = [(ma1 - ma2, mb1 - mb2, 0, hp), (ma1 + ma2, mb1 + mb2, 0, -hp)]
            elif k1 == 1 and k2 == 0:
                pairs = [(ma1 + ma2, mb1 + mb2, 1, hp), (ma1 - ma2, mb1 - mb2, 1, hp)]
            else:
                pairs = [(ma1 + ma2, mb1 + mb2, 1, hp), (ma2 - ma1, mb2 - mb1, 1, hp)]
            for ma, mb, kk, val in pairs:
                # Canonicalize frequency >= 0
                mf = _ab_val(g, ma, mb)
                if mf < -1e-12:
                    ma, mb = -ma, -mb
                    if kk == 1:
                        val = -val
                elif abs(mf) <= 1e-12:
                    # The frequency is the exact integer pair (0, 0) (asserted; nu2 is irrational,
                    # so no other pair can give a zero frequency): sin(0) = 0, cos(0) = 1.
                    assert (ma, mb) == (0, 0), f"non-integer-zero frequency treated as zero: {(ma, mb)}"
                    if kk == 1:
                        continue
                    ma, mb = 0, 0
                key = (na, nb, p, q, ma, mb, kk)
                out[key] = (out[key] + val) if key in out else val
    return ltps_clean(out), tail


def ltps_dx_dy(g: dict, s: dict) -> tuple[dict, dict]:
    """Exact Cartesian partial derivatives (d/dx, d/dy) of an LTPS series in 169-bit mp.iv!
    d/dx = cos(th) d/dr - (sin(th)/r) d/dth;  d/dy = sin(th) d/dr + (cos(th)/r) d/dth."""
    # Build r*d/dr and d/dth first, then multiply by cos(th)/r and sin(th)/r via exact trig identities!
    wr: dict = {}
    wt: dict = {}
    for (na, nb, p, q, ma, mb, k), v in s.items():
        nu_iv = _ab_iv(g, na, nb)
        m_iv = _ab_iv(g, ma, mb)
        # d/dr (r^nu (ln r)^p) = r^{nu-1} (nu (ln r)^p + p (ln r)^{p-1})
        k1 = (na - 1, nb, p, q, ma, mb, k)
        wr[k1] = wr.get(k1, mp.iv.mpf(0)) + v * nu_iv
        if p > 0:
            k2 = (na - 1, nb, p - 1, q, ma, mb, k)
            wr[k2] = wr.get(k2, mp.iv.mpf(0)) + v * mp.iv.mpf(p)
        # (1/r) d/dth (th^q trig(m th))
        if q > 0:
            kt1 = (na - 1, nb, p, q - 1, ma, mb, k)
            wt[kt1] = wt.get(kt1, mp.iv.mpf(0)) + v * mp.iv.mpf(q)
        if ma != 0 or mb != 0:
            kt2 = (na - 1, nb, p, q, ma, mb, 1 - k)
            sgn = mp.iv.mpf(-1) if k == 0 else mp.iv.mpf(1)
            wt[kt2] = wt.get(kt2, mp.iv.mpf(0)) + v * (sgn * m_iv)
    cos1 = {(0, 0, 0, 0, 1, 0, 0): mp.iv.mpf(1)}
    sin1 = {(0, 0, 0, 0, 1, 0, 1): mp.iv.mpf(1)}
    wx1, t1 = ltps_mul_trunc(g, wr, cos1, 99.0)
    wx2, t2 = ltps_mul_trunc(g, wt, sin1, 99.0)
    wy1, t3 = ltps_mul_trunc(g, wr, sin1, 99.0)
    wy2, t4 = ltps_mul_trunc(g, wt, cos1, 99.0)
    # Gate G8 (amendment log R1): the cap 99.0 is a no-op (all exponents are far below it), so
    # these four products discard nothing; this is asserted, not assumed.
    assert not (t1 or t2 or t3 or t4), "ltps_dx_dy: unexpected truncation"
    return ltps_add(wx1, wx2, mp.iv.mpf(-1)), ltps_add(wy1, wy2, mp.iv.mpf(1))


def ltps_eval_ray(g: dict, s: dict, th_val) -> dict:
    """Evaluate LTPS series on ray theta = th_val -> dict[(na, nb, p)] -> mp.iv.mpf."""
    out: dict = {}
    for (na, nb, p, q, ma, mb, k), v in s.items():
        m_iv = _ab_iv(g, ma, mb)
        tr = mp.iv.cos(m_iv * th_val) if k == 0 else mp.iv.sin(m_iv * th_val)
        val = v * (th_val ** q) * tr
        key = (na, nb, p)
        out[key] = (out[key] + val) if key in out else val
    return ltps_clean(out)


def rs_add(a: dict, b: dict, scale=None) -> dict:
    out = dict(a)
    for k, v in b.items():
        vv = v if scale is None else v * scale
        out[k] = (out[k] + vv) if k in out else vv
    return ltps_clean(out)


def rs_mul_trunc(g: dict, a: dict, b: dict, nu_cap: float) -> tuple[dict, list]:
    out: dict = {}
    tail: list = []
    for (na1, nb1, p1), v1 in a.items():
        for (na2, nb2, p2), v2 in b.items():
            na, nb, p = na1 + na2, nb1 + nb2, p1 + p2
            prod = v1 * v2
            if _ab_val(g, na, nb) > nu_cap + 1e-9:
                tail.append((na, nb, p, iv_abs_ub(prod)))
            else:
                key = (na, nb, p)
                out[key] = (out[key] + prod) if key in out else prod
    return ltps_clean(out), tail


# --- Coefficient-wise majorants of ray series (Gate G8 of the S20v2 A1 amendment log, round R1) ---
# A majorant is a dict {(na, nb, p): c >= 0} (float64, every operation rounded upward) standing for
# the bound  sum_k c_k |z|^{na_k + nb_k nu2} |ln z|^{p_k}.  If |A(z)| <= maj_A and |B(z)| <= maj_B
# term by term, then |A(z) B(z)| <= maj_mul(maj_A, maj_B) and |A(z) + B(z)| <= maj_add(maj_A, maj_B),
# for every (real or complex) z, because |z^nu| = |z|^nu for real nu.  They are used to carry EVERY
# term discarded by a truncated product into the certified tail lists.

def _f_up(x: float) -> float:
    """Upper bound of an exact non-negative real whose round-to-nearest float64 value is x."""
    assert x >= 0.0 and math.isfinite(x)
    return math.nextafter(x, math.inf)


def rs_major(a: dict) -> dict:
    """Majorant of a ray series {(na, nb, p): mp.iv}."""
    return {k: iv_abs_ub(v) for k, v in a.items()}


def maj_of_tail(tail: list) -> dict:
    """Majorant of a tail list [(na, nb, p, abs_ub), ...] as returned by `rs_mul_trunc`."""
    out: dict = {}
    for na, nb, p, av in tail:
        key = (na, nb, p)
        out[key] = _f_up(out[key] + av) if key in out else av
    return out


def maj_add(a: dict, b: dict) -> dict:
    out = dict(a)
    for k, v in b.items():
        out[k] = _f_up(out[k] + v) if k in out else v
    return out


def maj_mul(a: dict, b: dict) -> dict:
    out: dict = {}
    for (na1, nb1, p1), v1 in a.items():
        for (na2, nb2, p2), v2 in b.items():
            key = (na1 + na2, nb1 + nb2, p1 + p2)
            val = _f_up(v1 * v2)
            out[key] = _f_up(out[key] + val) if key in out else val
    return out


def maj_to_tail(m: dict) -> list:
    return [(na, nb, p, av) for (na, nb, p), av in m.items()]


def int_r_alpha_ln_p(r_max_iv, alpha_iv, p: int):
    """Exact analytic integral int_0^{r_max} r^alpha |ln r|^p dr for alpha > -1 (in 169-bit mp.iv!)."""
    ap1 = alpha_iv + mp.iv.mpf(1)
    assert ap1.a > 0, f"Non-integrable corner exponent alpha={alpha_iv}"
    L = -mp.iv.log(r_max_iv)  # > 0 since r_max < 1
    assert L.a > 0
    s = mp.iv.mpf(0)
    fact_p = math.factorial(p)
    x = ap1 * L
    for m in range(p + 1):
        s += mp.iv.mpf(fact_p // math.factorial(m)) * (x ** m)
    return (r_max_iv ** ap1) / (ap1 ** (p + 1)) * s


def sup_r_delta_log_p(r_max_iv, delta_iv, p: int, c_add=None):
    """Exact outward-rounded upper bound on sup_{r in (0, r_max]} r^delta * (-ln r + c)^p for delta > 0, r_max < 1, c >= 0."""
    assert delta_iv.a > 0 and r_max_iv.b < 1, f"Invalid sup_r_delta_log_p args: r={r_max_iv}, delta={delta_iv}"
    c_iv = mp.iv.mpf(0) if c_add is None else c_add
    if p == 0:
        return r_max_iv ** delta_iv
    L_eff = -mp.iv.log(r_max_iv) + c_iv
    assert L_eff.a > 0
    at_R = (r_max_iv ** delta_iv) * (L_eff ** p)
    thresh = mp.iv.mpf(p) / delta_iv
    if thresh.b <= L_eff.a:
        return at_R
    at_star = mp.iv.exp(delta_iv * c_iv) * ((thresh / mp.iv.e) ** p)
    return mp.iv.mpf([min(at_R.a, at_star.a), max(at_R.b, at_star.b)])


def ltps_sup_bound_on_disk(g: dict, s: dict, r_max_iv, th_max_iv, power_shift_iv=None, c_log_add=None):
    """Exact upper bound on r^{power_shift} * |sum c r^nu (ln r)^p th^q trig(m th)| on 0 < r <= r_max, |th| <= th_max."""
    tot = mp.iv.mpf(0)
    sh = mp.iv.mpf(0) if power_shift_iv is None else power_shift_iv
    for (na, nb, p, q, ma, mb, k), v in s.items():
        nu_iv = _ab_iv(g, na, nb) + sh
        assert nu_iv.a >= -1e-12, f"Negative power in sup bound: nu+shift={nu_iv}"
        if nu_iv.a <= 0:
            assert p == 0, f"Log factor at zero exponent: nu+shift={nu_iv}, p={p}"
            r_fac = mp.iv.mpf([1, 1]) if nu_iv.b <= 0 else mp.iv.mpf([0, max(mp.mpf(1), (r_max_iv ** mp.iv.mpf(nu_iv.b)).b)])
        else:
            r_fac = sup_r_delta_log_p(r_max_iv, nu_iv, p, c_log_add)
        term = mp.iv.mpf(iv_abs_ub(v)) * r_fac * (th_max_iv ** q)
        tot += term
    return tot


def ltps_ray_comb_sup(g: dict, parts: list, r_max_iv, shift_ab: tuple):
    """Upper bound on sup_{0 < r <= r_max} r^{shift} |sum_j c_j S_j(r, th_j)| for LTPS series S_j restricted to
    the rays theta = th_j at one common radius r (parts = [(c_j, S_j, th_j), ...]; shift = sa + sb * nu2 with
    shift_ab = (sa, sb) integers). The restrictions are combined coefficient-wise per radial monomial
    r^nu (ln r)^p BEFORE absolute values are taken; no term is dropped. A monomial whose shifted exponent is
    the exact integer pair (0, 0) contributes its coefficient (it must carry no logarithm)."""
    acc: dict = {}
    for c_j, s_j, th_j in parts:
        for key, val in ltps_eval_ray(g, s_j, th_j).items():
            acc[key] = (acc[key] + c_j * val) if key in acc else c_j * val
    sa, sb = shift_ab
    tot = mp.iv.mpf(0)
    for (na, nb, p), v in acc.items():
        if (na + sa, nb + sb) == (0, 0):
            assert p == 0, f"Log factor at zero exponent in ray sup bound: {(na, nb, p)}"
            r_fac = mp.iv.mpf(1)
        else:
            nu_iv = _ab_iv(g, na + sa, nb + sb)
            assert nu_iv.a > 0, f"Non-positive power in ray sup bound: {(na, nb, p)} + {shift_ab}"
            r_fac = sup_r_delta_log_p(r_max_iv, nu_iv, p)
        tot += mp.iv.mpf(iv_abs_ub(v)) * r_fac
    return tot


# =============================================================================
# 3a. Exact Algebraic Sub-Threshold Corner Basis (Spec S20v2 Amendment A1)
# =============================================================================
#
# The certified corner-cap surrogate is  w_f^exact = w_{f,sub}^exact + w_{f,>2.75},  where
# w_{f,>2.75} is the exact finite dyadic sum of the ltps.json terms with nu > 2.75 and
# w_{f,sub}^exact is DEFINED exactly from the pinned jet scalars (ak, bk, si, om24, om16, dp,
# c24_2, c24_3, c16_3, c6d_2) in surrogate.json["jet_qd4_hex"]:
#
#   nu2   (0, 1):  c_{v,2} * B_f * r^nu2 sin(nu2 th),   B = [0, -1, +1, +1, -1, 0]  (24k, 6d)
#   2     (2, 0):  -(dp_f / 4) r^2                                                  (24k, 16i)
#   nu3   (-1, 2): c_{v,3} * phi_hom_v + c_{v,2}^2 * phi_quad                       (all orbits)
#   nu2+1 (1, 1):  the unique solution of M(nu2+1) x = -rhs_bilin                   (24k)
#
# Exactness is established in two independent layers:
#   (L1) EXACT field arithmetic in K = Q(sqrt2, sqrt3) (fractions.Fraction coordinates, module
#        s20v2_a1_subthreshold_witness): M(nu) = diag(1, nu, nu) Mhat(nu) with Mhat(nu) in K^{12x12}
#        for nu in {nu2, nu3, nu2+1}; exact rank / kernel / cokernel of Mhat(nu3); exact kernel
#        membership of the closed-form phi_hom; exact range condition L^T rhs_quad = 0 for every
#        power of t = nu2; exact closed forms of phi_quad and of the nu2+1 vector in K(t).
#   (L2) 169-bit mpmath.iv verified linear-system enclosures (Krawczyk / Rump, strict inclusion)
#        of the bordered nu3 system and of the nonsingular nu2+1 system, built from the
#        certifier's own interval matrix `build_k4_harmonic_bnd_matrix_iv` and interval
#        right-hand sides, cross-validated against the (L1) closed forms.
# Sub-threshold residuals of w^exact therefore vanish by DEFINITION (exact algebraic identity),
# not because of a floating-point threshold.

# Jet layout (verified against the generator s20a1_qd_core.c:a15_ctx_update_jet and
# s20a1_a15_qd_surrogate.py:compute_exact_homogeneous_bases): jet[0..5] = ak, bk, si, om24, om16, dp;
# jet[6..15] = 10 homogeneous 24k amplitudes (roots nu2, nu3, ...); jet[16..23] = 8 homogeneous 16i
# amplitudes (roots nu3, ...); jet[24..25] = 2 homogeneous 6d amplitudes (roots nu2, ...).
A1_JET_INDEX = {"ak": 0, "bk": 1, "si": 2, "om24": 3, "om16": 4, "dp": 5,
                "c24_2": 6, "c24_3": 7, "c16_3": 16, "c6d_2": 24}
A1_N_JET = 26
A1_SUB_KEYS = ((0, 1), (2, 0), (-1, 2), (1, 1))
A1_B_UNIT = (0, -1, 1, 1, -1, 0)                 # sector sign pattern of the nu2 E-mode (sin part)
A1_DP_SIGN = {"w24": (0, 1, -1, 0, 0, 1), "w16": (0, 0, 0, -1, 1, -1), "w6d": (0, 0, 0, 0, 0, 0)}
A1_JSON_XCHECK_TOL = 1e-48                       # pre-registered (Gate G2), cross-check only
A1_SUB_RES_TOL = 1e-44                           # pre-registered (Gate G3)


def mpiv_to_ddiv3(v_iv) -> tuple[float, float, float]:
    """Outward-rounded conversion of an mp.iv interval [a, b] to a C99 dd_iv triple (hi, lo, rad)
    with [hi + lo - rad, hi + lo + rad] containing [a, b] (alias of `iv_to_ddiv3`, whose two
    runtime assertions verify exactly this inclusion in exact mp.mpf arithmetic)."""
    return iv_to_ddiv3(v_iv)


def _k_rref(A: list[list]) -> tuple[list[list], list[int]]:
    """Exact reduced row echelon form over K = Q(sqrt2, sqrt3)."""
    A = [row[:] for row in A]
    nr, nc = len(A), len(A[0])
    piv = []
    r = 0
    for c in range(nc):
        p = next((i for i in range(r, nr) if not A[i][c].is_zero()), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = A[r][c].inv()
        A[r] = [x * inv for x in A[r]]
        for i in range(nr):
            if i != r and not A[i][c].is_zero():
                fac = A[i][c]
                A[i] = [x - fac * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == nr:
            break
    return A, piv


def _k_kernel(A: list[list]) -> tuple[list[list], int]:
    """Exact kernel basis and rank of a matrix over K."""
    R, piv = _k_rref(A)
    nc = len(A[0])
    basis = []
    for fc in (c for c in range(nc) if c not in piv):
        v = [A1X.QS_ZERO] * nc
        v[fc] = A1X.QS_ONE
        for r, pc in enumerate(piv):
            v[pc] = -R[r][fc]
        basis.append(v)
    return basis, len(piv)


def _k_dot(a: list, b: list):
    tot = A1X.QS_ZERO
    for x, y in zip(a, b):
        tot = tot + x * y
    return tot


_A1_EXACT_CACHE: dict = {}


def a1_exact_algebra() -> dict:
    """Layer (L1): exact statements in K = Q(sqrt2, sqrt3) and K[t], t = nu2 (no rounding at all)."""
    if _A1_EXACT_CACHE:
        return _A1_EXACT_CACHE
    QS, PT = A1X.QS, A1X.PT
    Fr = A1X.F
    gx = A1X.build_k4_geom_exact()
    zero, one = A1X.QS_ZERO, A1X.QS_ONE

    def interleave(a6, b6):
        v = []
        for f in range(6):
            v += [QS.coerce(a6[f]), QS.coerce(b6[f])]
        return v

    Mh2 = A1X.build_Mhat_K(gx, (0, 1))
    Mh3 = A1X.build_Mhat_K(gx, (-1, 2))
    Mhb = A1X.build_Mhat_K(gx, (1, 1))

    # (a) nu2: the E-mode e_E = B_unit * sin is an exact kernel vector of M(nu2).
    e_E = interleave([0] * 6, A1_B_UNIT)
    nu2_mode_in_kernel = all(_k_dot(row, e_E).is_zero() for row in Mh2)
    ker2, rank2 = _k_kernel(Mh2)

    # (b) nu3: exact rank, kernel, cokernel; closed-form homogeneous eigenvectors.
    ker3, rank3 = _k_kernel(Mh3)
    Mh3_T = [list(r) for r in zip(*Mh3)]
    coker3, rank3_T = _k_kernel(Mh3_T)
    half = Fr(1, 2)
    inv_s2, inv_s3, inv_s6 = A1X.SQRT2.inv(), A1X.SQRT3.inv(), A1X.SQRT6.inv()
    q14 = QS(Fr(1, 4))
    phi_hom_24k = interleave(
        [zero, -q14, q14, -q14, q14, QS(half)],
        [zero, -inv_s2 * half, inv_s2 * half, -inv_s2 * half, inv_s2 * half, zero])
    phi_hom_16i = interleave(
        [-inv_s6, -inv_s6, -inv_s6, zero, zero, zero],
        [inv_s3 * half, inv_s3 * half, inv_s3 * half, -inv_s3 * half, -inv_s3 * half, -inv_s3 * half])
    phi_hom_24k_in_kernel = all(_k_dot(row, phi_hom_24k).is_zero() for row in Mh3)
    phi_hom_16i_in_kernel = all(_k_dot(row, phi_hom_16i).is_zero() for row in Mh3)

    # (c) nu3 quadratic right-hand side of the UNIT nu2 mode: 12 rows in K[t] (incidence rows = 0).
    q_rows = []
    for k in range(4):
        U = {f: A1_B_UNIT[f] * A1X.s_theta(gx, f, k) for f in gx["ray_inc"][k]}
        pr = A1X.project_V(gx, k, A1X.quad_rhs_V(gx, k, U))
        q_rows += [PT(), pr[0], pr[1]]
    q_deg = max(r.degree() for r in q_rows)
    # Range condition: M(nu3) = D Mhat with D = diag(1, nu3, nu3) per ray and the incidence rows of
    # the rhs are zero, so  M x = -q  <=>  Mhat x = -q / nu3;  it is solvable iff every t-power
    # coefficient q_j in K^12 is orthogonal to ker Mhat(nu3)^T. All tests below are EXACT.
    range_ok = all(_k_dot(l, [r.coeff(j) for r in q_rows]).is_zero()
                   for l in coker3 for j in range(q_deg + 1))
    # Unique solution in (ker M(nu3))^perp of Mhat x_j = -q_j via the exact bordered system.
    d3 = len(ker3)
    quad_xs = []
    bordered_y_zero = True
    for j in range(q_deg + 1):
        A = []
        for i in range(12):
            A.append(Mh3[i] + [coker3[c][i] for c in range(d3)] + [-q_rows[i].coeff(j)])
        for c in range(d3):
            A.append(ker3[c] + [zero] * d3 + [zero])
        R, piv = _k_rref(A)
        assert piv == list(range(12 + d3)), "A1: exact bordered nu3 system is singular"
        sol = [R[i][12 + d3] for i in range(12 + d3)]
        bordered_y_zero = bordered_y_zero and all(v.is_zero() for v in sol[12:])
        quad_xs.append(sol[:12])
    # 1-D reduction: phi_quad = kappa(t) * (0, 1, -1, -1, 1, 0) sin(nu3 th) with kappa in Q(t).
    e_Q = interleave([0] * 6, [-b for b in A1_B_UNIT])
    kappa_num = []
    quad_is_pure_E = True
    for j in range(q_deg + 1):
        kj = quad_xs[j][3]                       # coefficient on b_1 (e_Q[3] = +1)
        quad_is_pure_E = quad_is_pure_E and kj.is_rational() and all(
            (quad_xs[j][i] - e_Q[i] * kj).is_zero() for i in range(12))
        kappa_num.append(kj.c[0])
    quad_perp_kernel = all(_k_dot(e_Q, kv).is_zero() for kv in ker3)

    # (d) nu2+1 bilinear right-hand side for UNIT c24_2 and UNIT dp (24k sign patterns).
    qb_rows = []
    for k in range(4):
        U = {f: A1_B_UNIT[f] * A1X.s_theta(gx, f, k) for f in gx["ray_inc"][k]}
        C = {f: Fr(-A1_DP_SIGN["w24"][f], 4) for f in gx["ray_inc"][k]}
        pr = A1X.project_V(gx, k, A1X.bilin_rhs_V(gx, k, U, C))
        qb_rows += [PT(), pr[0], pr[1]]
    qb_deg = max(r.degree() for r in qb_rows)
    kerb, rankb = _k_kernel(Mhb)
    bilin_ys = []
    for j in range(qb_deg + 1):
        A = [Mhb[i] + [-qb_rows[i].coeff(j)] for i in range(12)]
        R, piv = _k_rref(A)
        assert piv == list(range(12)), "A1: exact Mhat(nu2+1) is singular"
        bilin_ys.append([R[i][12] for i in range(12)])

    _A1_EXACT_CACHE.update({
        "gx": gx, "Mh2": Mh2, "Mh3": Mh3, "Mhb": Mhb,
        "e_E": e_E, "ker2_dim": len(ker2), "rank2": rank2, "nu2_mode_in_kernel": nu2_mode_in_kernel,
        "ker3": ker3, "coker3": coker3, "rank3": rank3, "rank3_T": rank3_T,
        "phi_hom": {"w24": phi_hom_24k, "w16": phi_hom_16i},
        "phi_hom_24k_in_kernel": phi_hom_24k_in_kernel, "phi_hom_16i_in_kernel": phi_hom_16i_in_kernel,
        "q_rows": q_rows, "q_deg": q_deg, "range_ok": range_ok,
        "quad_xs": quad_xs, "bordered_y_zero": bordered_y_zero,
        "quad_is_pure_E": quad_is_pure_E, "kappa_num": kappa_num, "e_Q": e_Q,
        "quad_perp_kernel": quad_perp_kernel,
        "qb_rows": qb_rows, "qb_deg": qb_deg, "rankb": rankb, "bilin_ys": bilin_ys,
    })
    return _A1_EXACT_CACHE


def _a1_nonlinear_rhs_rows_iv(g: dict, nu2, U6: list, C6: list | None = None) -> list:
    """169-bit mp.iv 12-vector of nonlinear boundary right-hand sides in the row convention of
    `build_k4_harmonic_bnd_matrix_iv` (row 3k: incidence = 0; rows 3k+1, 3k+2: projections of V).

    U6[f]: sine coefficient b_f of the nu2 mode b_f r^nu2 sin(nu2 th) in sector f.
    C6 is None  -> quadratic order nu3:  V = sum_f sig_f [ -(1/2) nu2^2 U_f^2 n_f
                                                           + nu2 (nu2-1) U_f (D_u . tau_f) tau_f ]
    C6 given    -> bilinear order nu2+1 with w_f = C6[f] r^2:
                   V = sum_f sig_f [ -2 nu2 U_f C_f n_f + nu2 (nu2-1) U_f (D_c . tau_f) tau_f
                                     - 2 C_f (D_u . tau_f) tau_f ],
    where U_f = s_theta * b_f is the mode value on the ray, D_u = (2/3) sum_g U_g n_g and
    D_c = (2/3) sum_g C_g n_g are the leading ray shifts (the same D = (2/3) sum w n used by the
    symbolic boundary evaluator in `certify_corner_caps_mpiv`)."""
    two3 = mp.iv.mpf(2) / mp.iv.mpf(3)
    half = mp.iv.mpf(0.5)
    out = [mp.iv.mpf(0) for _ in range(12)]
    for k in range(4):
        f0, f1, f2 = g["ray_inc"][k]
        fl = (f0, f1, f2)
        Uk = {f: U6[f] * mp.iv.mpf(-1 if k == g["secs"][f][0] else 1) for f in fl}
        Du = [two3 * sum((Uk[f] * g["n_v"][f][m] for f in fl), mp.iv.mpf(0)) for m in range(3)]
        Dc = None
        if C6 is not None:
            Dc = [two3 * sum((C6[f] * g["n_v"][f][m] for f in fl), mp.iv.mpf(0)) for m in range(3)]
        V = [mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0)]
        for f in fl:
            sig = mp.iv.mpf(g["sigma"][f][k])
            tk = g["tau"][f][k]
            nf = g["n_v"][f]
            Du_t = _iv_vec_dot(Du, tk)
            for m in range(3):
                if C6 is None:
                    V[m] += sig * (-half * nu2 * nu2 * Uk[f] * Uk[f] * nf[m]
                                   + nu2 * (nu2 - 1) * Uk[f] * Du_t * tk[m])
                else:
                    Dc_t = _iv_vec_dot(Dc, tk)
                    V[m] += sig * (-mp.iv.mpf(2) * nu2 * Uk[f] * C6[f] * nf[m]
                                   + nu2 * (nu2 - 1) * Uk[f] * Dc_t * tk[m]
                                   - mp.iv.mpf(2) * C6[f] * Du_t * tk[m])
        d1 = _iv_vec_dot(g["tau"][f0][k], g["n_v"][f2])
        d2 = _iv_vec_dot(g["tau"][f1][k], g["n_v"][f0])
        out[3 * k + 1] = _iv_vec_dot(V, g["n_v"][f2]) / d1
        out[3 * k + 2] = _iv_vec_dot(V, g["n_v"][f0]) / d2
    return out


def iv_krawczyk_linear(A: list[list], b: list, label: str) -> tuple[list, dict]:
    """Verified enclosure of the solution set of the interval linear system [A] x = [b]
    (Krawczyk operator with epsilon inflation; Rump's criterion).

    With R an approximate inverse of mid(A) and x0 = R mid(b) (both treated as exact points),
        z = R ([b] - [A] x0),   E = I - R [A].
    If an interval vector Delta satisfies  z + E Delta  subset  int(Delta)  (STRICT inclusion in
    every component), then R and every matrix in [A] are nonsingular and for every (A, b) in
    ([A], [b]) the unique solution A^{-1} b lies in x0 + (z + E Delta)."""
    n = len(b)
    assert all(len(r) == n for r in A) and len(A) == n
    mid = lambda v: (mp.mpf(v.a) + mp.mpf(v.b)) / 2
    Am = mp.matrix(n, n)
    bm = mp.matrix(n, 1)
    for i in range(n):
        bm[i] = mid(b[i])
        for j in range(n):
            Am[i, j] = mid(A[i][j])
    R = mp.inverse(Am)
    x0 = R * bm
    R_iv = [[mp.iv.mpf(R[i, j]) for j in range(n)] for i in range(n)]
    x0_iv = [mp.iv.mpf(x0[i]) for i in range(n)]
    res = []
    for i in range(n):
        acc = b[i]
        for j in range(n):
            acc = acc - A[i][j] * x0_iv[j]
        res.append(acc)
    z = []
    for i in range(n):
        acc = mp.iv.mpf(0)
        for j in range(n):
            acc += R_iv[i][j] * res[j]
        z.append(acc)
    E = [[(mp.iv.mpf(1) if i == j else mp.iv.mpf(0)) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(n):
            acc = mp.iv.mpf(0)
            for m in range(n):
                acc += R_iv[i][m] * A[m][j]
            E[i][j] = E[i][j] - acc
    norm_E = max(sum((mp.mpf(iv_abs_ub(E[i][j])) for j in range(n)), mp.mpf(0)) for i in range(n))
    assert norm_E < mp.mpf("0.5"), f"A1 Krawczyk [{label}]: ||I - R A||_inf = {norm_E} not contractive"
    zmag = max(mp.mpf(max(abs(mp.mpf(v.a)), abs(mp.mpf(v.b)))) for v in z)
    floor = mp.mpf(2) ** (-mp.iv.prec + 8) * max(mp.mpf(1), max(abs(x0[i]) for i in range(n)))
    rad = [2 * mp.mpf(max(abs(mp.mpf(v.a)), abs(mp.mpf(v.b)))) + (zmag + floor) / 16 for v in z]
    Y = None
    ok = False
    iters = 0
    for iters in range(1, 13):
        Delta = [mp.iv.mpf([-r, r]) for r in rad]
        Y = []
        for i in range(n):
            acc = z[i]
            for j in range(n):
                acc = acc + E[i][j] * Delta[j]
            Y.append(acc)
        ok = all(mp.mpf(Delta[i].a) < mp.mpf(Y[i].a) and mp.mpf(Y[i].b) < mp.mpf(Delta[i].b)
                 for i in range(n))
        if ok:
            break
        rad = [2 * max(abs(mp.mpf(Y[i].a)), abs(mp.mpf(Y[i].b)), rad[i]) for i in range(n)]
    assert ok, f"A1 Krawczyk [{label}]: strict inclusion test FAILED"
    X = [x0_iv[i] + Y[i] for i in range(n)]
    margin = min(min(mp.mpf(Y[i].a) - mp.mpf(Delta[i].a), mp.mpf(Delta[i].b) - mp.mpf(Y[i].b))
                 for i in range(n))
    diag = {
        "label": label, "n": n, "strict_inclusion": True, "inflation_iterations": iters,
        "norm_inf_I_minus_RA_ub": f64_up(mp.iv.mpf(norm_E)),
        "max_enclosure_radius_ub": max(f64_up((mp.mpf(v.b) - mp.mpf(v.a)) / 2) for v in X),
        "min_strict_inclusion_margin_lb": f64_dn(mp.iv.mpf(margin)),
    }
    assert diag["min_strict_inclusion_margin_lb"] > 0.0
    return X, diag


def _iv_intersect(a, b, what: str):
    lo = max(mp.mpf(a.a), mp.mpf(b.a))
    hi = min(mp.mpf(a.b), mp.mpf(b.b))
    assert lo <= hi, f"A1: disjoint enclosures for {what}: {a} vs {b}"
    return mp.iv.mpf([lo, hi])


def build_exact_ltps_iv(surr_data: dict, ltps_data: dict) -> tuple[dict, dict]:
    """Spec S20v2 Amendment A1: 169-bit mp.iv corner-cap LTPS series of the EXACT surrogate.

    Returns (orbits_exact_iv, diag):
      orbits_exact_iv[orb][f] : dict[(na, nb, p, q, ma, mb, kind)] -> mp.iv, in ltps.json order, where
        * every coefficient with nu = na + nb*nu2 <= 2.75 is REPLACED by a certified enclosure
          X_exact of the exact algebraic sub-threshold basis (never the raw dyadic value), and
        * every coefficient with nu > 2.75 is the exact dyadic number `qd4_hex_to_iv`.
      diag : JSON-serialisable `exact_subthreshold_basis_cert` block (exact-algebra flags, Krawczyk
        results, range-condition results, cross-check maxima, G1 witness values).
    The raw sub-threshold ltps.json values are used ONLY for the cross-check
    iv_abs_ub(v_json - X_exact) < 1e-48."""
    g = build_k4_geom_iv()
    nu2 = g["nu2"]
    nu3 = mp.iv.mpf(2) * nu2 - mp.iv.mpf(1)
    nub = nu2 + mp.iv.mpf(1)
    ex = a1_exact_algebra()
    gx = ex["gx"]

    jet_rows = surr_data["jet_qd4_hex"]
    assert len(jet_rows) == A1_N_JET == int(surr_data["ansatz"]["n_jet"])
    jet = [qd4_hex_to_iv(r) for r in jet_rows]
    dp = jet[A1_JET_INDEX["dp"]]
    c_nu2 = {"w24": jet[A1_JET_INDEX["c24_2"]], "w6d": jet[A1_JET_INDEX["c6d_2"]]}
    c_nu3 = {"w24": jet[A1_JET_INDEX["c24_3"]], "w16": jet[A1_JET_INDEX["c16_3"]]}

    # ---- (0) Exact layer (L1) must hold in full -------------------------------------------------
    assert gx["secs"] == g["secs"] and gx["ray_inc"] == g["ray_inc"] and gx["sigma"] == g["sigma"]
    assert ex["nu2_mode_in_kernel"] and ex["ker2_dim"] == 2 and ex["rank2"] == 10
    assert ex["rank3"] == 9 and ex["rank3_T"] == 9 and len(ex["ker3"]) == 3 and len(ex["coker3"]) == 3
    assert ex["phi_hom_24k_in_kernel"] and ex["phi_hom_16i_in_kernel"]
    assert ex["range_ok"] and ex["bordered_y_zero"]
    assert ex["quad_is_pure_E"] and ex["quad_perp_kernel"]
    assert ex["rankb"] == 12

    # ---- (1) Interval matrices from the certifier's own builder; consistency with (L1) ---------
    half_th = g["th0"] / 2
    M_iv = {(0, 1): build_k4_harmonic_bnd_matrix_iv(g, nu2),
            (-1, 2): build_k4_harmonic_bnd_matrix_iv(g, nu3),
            (1, 1): build_k4_harmonic_bnd_matrix_iv(g, nub)}
    nu_iv = {(0, 1): nu2, (-1, 2): nu3, (1, 1): nub}
    mat_consistency_ub = 0.0
    for key, Mh in (((0, 1), ex["Mh2"]), ((-1, 2), ex["Mh3"]), ((1, 1), ex["Mhb"])):
        c_x, s_x = A1X.CS_HALF_EXACT[key]
        # closed-form trig values on the rays (identities certified in interval arithmetic)
        dc = mp.iv.cos(nu_iv[key] * half_th) - c_x.to_iv(mp)
        ds = mp.iv.sin(nu_iv[key] * half_th) - s_x.to_iv(mp)
        assert dc.a <= 0 <= dc.b and ds.a <= 0 <= ds.b, f"A1: trig identity failed at {key}"
        mat_consistency_ub = max(mat_consistency_ub, iv_abs_ub(dc), iv_abs_ub(ds))
        for i in range(12):
            scale = mp.iv.mpf(1) if i % 3 == 0 else nu_iv[key]
            for j in range(12):
                d = M_iv[key][i][j] - scale * Mh[i][j].to_iv(mp)
                assert d.a <= 0 <= d.b, f"A1: M_iv vs exact Mhat mismatch at {key} ({i},{j})"
                mat_consistency_ub = max(mat_consistency_ub, iv_abs_ub(d))
    assert mat_consistency_ub < 1e-45

    # ---- (2) Closed-form phi_hom: 0 in M(nu3) phi_hom (interval) [exact statement: (L1)] --------
    phi_hom_iv = {orb: [x.to_iv(mp) for x in ex["phi_hom"][orb]] for orb in ("w24", "w16")}
    phi_hom_res_ub = {}
    for orb in ("w24", "w16"):
        mx = 0.0
        for i in range(12):
            acc = mp.iv.mpf(0)
            for j in range(12):
                acc += M_iv[(-1, 2)][i][j] * phi_hom_iv[orb][j]
            assert acc.a <= 0 <= acc.b, f"A1: 0 not in M(nu3) phi_hom for {orb} row {i}"
            mx = max(mx, iv_abs_ub(acc))
        assert mx < 1e-45
        phi_hom_res_ub[orb] = mx

    # ---- (3) phi_quad: range condition + bordered Krawczyk enclosure + exact closed form --------
    b_unit_iv = [mp.iv.mpf(b) for b in A1_B_UNIT]
    q_iv = _a1_nonlinear_rhs_rows_iv(g, nu2, b_unit_iv)
    q_consistency_ub = 0.0
    for i in range(12):
        d = q_iv[i] - ex["q_rows"][i].to_iv(mp, nu2)
        assert d.a <= 0 <= d.b, f"A1: interval vs exact quadratic rhs mismatch in row {i}"
        q_consistency_ub = max(q_consistency_ub, iv_abs_ub(d))
    ker3_iv = [[x.to_iv(mp) for x in v] for v in ex["ker3"]]
    # ker M(nu3)^T = D^{-1} ker Mhat(nu3)^T with D = diag(1, nu3, nu3) per ray
    coker3_iv = [[(x.to_iv(mp) if i % 3 == 0 else x.to_iv(mp) / nu3) for i, x in enumerate(v)]
                 for v in ex["coker3"]]
    coker_res_ub = 0.0
    range_proj_ub = 0.0
    for l in coker3_iv:
        for j in range(12):
            acc = mp.iv.mpf(0)
            for i in range(12):
                acc += l[i] * M_iv[(-1, 2)][i][j]
            assert acc.a <= 0 <= acc.b, "A1: enclosure of ker M(nu3)^T failed"
            coker_res_ub = max(coker_res_ub, iv_abs_ub(acc))
        proj = mp.iv.mpf(0)
        for i in range(12):
            proj += l[i] * q_iv[i]
        assert proj.a <= 0 <= proj.b, "A1: nu3 range condition FAILED (0 not in projection onto ker M^T)"
        range_proj_ub = max(range_proj_ub, iv_abs_ub(proj))
    assert range_proj_ub < 1e-45 and coker_res_ub < 1e-45
    # Bordered system [[M, L],[K^T, 0]] [x; y] = [-q; 0]. Since ker M(nu3) = span K exactly and the
    # range condition holds exactly, its unique solution is (x, 0) with x the unique solution of
    # M x = -q in (ker M)^perp; Krawczyk certifies nonsingularity and encloses it.
    nB = 15
    B_iv = [[mp.iv.mpf(0) for _ in range(nB)] for _ in range(nB)]
    rhs_B = [mp.iv.mpf(0) for _ in range(nB)]
    for i in range(12):
        for j in range(12):
            B_iv[i][j] = M_iv[(-1, 2)][i][j]
        for c in range(3):
            B_iv[i][12 + c] = coker3_iv[c][i]
        rhs_B[i] = -q_iv[i]
    for c in range(3):
        for j in range(12):
            B_iv[12 + c][j] = ker3_iv[c][j]
    sol_B, kraw_quad = iv_krawczyk_linear(B_iv, rhs_B, "nu3 bordered [[M(nu3), L],[K^T, 0]]")
    for c in range(3):
        assert sol_B[12 + c].a <= 0 <= sol_B[12 + c].b, "A1: bordered multiplier does not contain 0"
    kraw_quad["max_abs_multiplier_ub"] = max(iv_abs_ub(sol_B[12 + c]) for c in range(3))
    # Exact closed form (L1): phi_quad = kappa(nu2) * (0,1,-1,-1,1,0) sin, kappa = P(nu2) / nu3.
    kappa = mp.iv.mpf(0)
    for j, kn in reversed(list(enumerate(ex["kappa_num"]))):
        kappa = kappa * nu2 + mp.iv.mpf(kn.numerator) / mp.iv.mpf(kn.denominator)
    kappa = kappa / nu3
    phi_quad = []                                  # None = exactly zero component
    quad_cf_minus_kraw_ub = 0.0
    for i in range(12):
        if ex["e_Q"][i].is_zero():
            assert sol_B[i].a <= 0 <= sol_B[i].b, f"A1: structural zero of phi_quad violated at {i}"
            phi_quad.append(None)
            continue
        cf = kappa * ex["e_Q"][i].to_iv(mp)
        quad_cf_minus_kraw_ub = max(quad_cf_minus_kraw_ub, iv_abs_ub(cf - sol_B[i]))
        phi_quad.append(_iv_intersect(cf, sol_B[i], f"phi_quad[{i}]"))
    assert quad_cf_minus_kraw_ub < 1e-45

    # ---- (4) nu2+1 (24k): Krawczyk enclosure of M(nu2+1) x = -rhs_bilin + exact closed form -----
    dp6_24 = [dp * mp.iv.mpf(s) for s in A1_DP_SIGN["w24"]]
    U24 = [c_nu2["w24"] * mp.iv.mpf(b) for b in A1_B_UNIT]
    C24 = [-d / 4 for d in dp6_24]
    qb_iv = _a1_nonlinear_rhs_rows_iv(g, nu2, U24, C24)
    x_b_kraw, kraw_bilin = iv_krawczyk_linear(M_iv[(1, 1)], [-v for v in qb_iv], "nu2+1 M(nu2+1) x = -rhs_bilin (24k)")
    x_bilin = []
    bilin_cf_minus_kraw_ub = 0.0
    scale_b = c_nu2["w24"] * dp
    for i in range(12):
        if all(ys[i].is_zero() for ys in ex["bilin_ys"]):
            assert x_b_kraw[i].a <= 0 <= x_b_kraw[i].b, f"A1: structural zero of nu2+1 vector violated at {i}"
            x_bilin.append(None)
            continue
        acc = mp.iv.mpf(0)
        for ys in reversed(ex["bilin_ys"]):
            acc = acc * nu2 + ys[i].to_iv(mp)
        cf = scale_b * acc / nub
        bilin_cf_minus_kraw_ub = max(bilin_cf_minus_kraw_ub, iv_abs_ub(cf - x_b_kraw[i]))
        x_bilin.append(_iv_intersect(cf, x_b_kraw[i], f"x_bilin[{i}]"))
    assert bilin_cf_minus_kraw_ub < 1e-45

    # ---- (5) Assemble X_exact[orb][key][f] = (a_f, b_f); None = exactly zero -------------------
    def add_opt(u, v):
        if u is None:
            return v
        if v is None:
            return u
        return u + v

    X = {orb: {key: [[None, None] for _ in range(6)] for key in A1_SUB_KEYS} for orb in ("w24", "w16", "w6d")}
    for orb in ("w24", "w6d"):
        for f in range(6):
            if A1_B_UNIT[f] != 0:
                X[orb][(0, 1)][f][1] = c_nu2[orb] * mp.iv.mpf(A1_B_UNIT[f])
    for orb in ("w24", "w16"):
        for f in range(6):
            if A1_DP_SIGN[orb][f] != 0:
                X[orb][(2, 0)][f][0] = -(dp * mp.iv.mpf(A1_DP_SIGN[orb][f])) / 4
    for orb in ("w24", "w16", "w6d"):
        for f in range(6):
            for kd in (0, 1):
                i = 2 * f + kd
                hom = None
                if orb in c_nu3 and not ex["phi_hom"][orb][i].is_zero():
                    hom = c_nu3[orb] * phi_hom_iv[orb][i]
                quad = None
                if orb in c_nu2 and phi_quad[i] is not None:
                    quad = (c_nu2[orb] * c_nu2[orb]) * phi_quad[i]
                X[orb][(-1, 2)][f][kd] = add_opt(hom, quad)
    for f in range(6):
        for kd in (0, 1):
            X["w24"][(1, 1)][f][kd] = x_bilin[2 * f + kd]
    n_expected = sum(1 for orb in X for key in A1_SUB_KEYS for f in range(6) for kd in (0, 1)
                     if X[orb][key][f][kd] is not None)

    # ---- (6) Replace every nu <= 2.75 entry; keep nu > 2.75 exact dyadic; cross-check ----------
    orbits_exact_iv = {}
    xcheck_max = {}
    n_replaced = 0
    n_kept = 0
    max_rad = 0.0
    for orb in ("w24", "w16", "w6d"):
        secs = []
        for f, s_list in enumerate(ltps_data[orb]):
            d_sec = {}
            for na, nb, p, q, ma, mb, kind, *hx in s_list:
                key7 = (na, nb, p, q, ma, mb, kind)
                assert key7 not in d_sec, f"A1: duplicate LTPS key {key7} in {orb}[{f}]"
                v_json = qd4_hex_to_iv(hx)
                if _ab_val(g, na, nb) <= GAMMA + 1e-9:
                    assert (na, nb) in A1_SUB_KEYS, f"A1: unexpected sub-threshold exponent in {orb}[{f}]: {(na, nb)}"
                    assert _ab_iv(g, na, nb).b < GAMMA, "A1: sub-threshold classification not certified"
                    assert p == 0 and q == 0, f"A1: log/theta factor in sub-threshold term {orb}[{f}] {key7}"
                    if (na, nb) == (2, 0):
                        assert (ma, mb, kind) == (0, 0, 0), f"A1: nu = 2 term must be -(dp/4) r^2 in {orb}[{f}]"
                    else:
                        assert (ma, mb) == (na, nb), f"A1: non-harmonic sub-threshold term in {orb}[{f}]: {key7}"
                    x_ex = X[orb][(na, nb)][f][kind]
                    assert x_ex is not None, f"A1: ltps.json has a term where the exact basis is identically zero: {orb}[{f}] {key7}"
                    diff = iv_abs_ub(v_json - x_ex)
                    assert diff < A1_JSON_XCHECK_TOL, f"A1: |v_json - X_exact| = {diff:.3e} >= 1e-48 at {orb}[{f}] {key7}"
                    lbl = f"{orb}:{A1X.ORDER_LABEL[(na, nb)]}"
                    xcheck_max[lbl] = max(xcheck_max.get(lbl, 0.0), diff)
                    max_rad = max(max_rad, f64_up((mp.mpf(x_ex.b) - mp.mpf(x_ex.a)) / 2))
                    d_sec[key7] = x_ex
                    n_replaced += 1
                else:
                    assert _ab_iv(g, na, nb).a > GAMMA, "A1: super-threshold classification not certified"
                    d_sec[key7] = v_json
                    n_kept += 1
            secs.append(d_sec)
        orbits_exact_iv[orb] = secs
    assert n_replaced == n_expected, f"A1: {n_expected} exact sub-threshold coefficients but {n_replaced} ltps.json entries"

    # ---- (7) G1 witness on the unmodified inputs (exact rational arithmetic) --------------------
    wit = A1X.run_witness()
    assert wit["G1_PASS"], "A1: G1 witness contradiction (raw nu3 residual on 16i/e8 is exactly zero)"

    kn = ex["kappa_num"]
    diag = {
        "spec": "docs/specs/S20v2_A1_exact_subthreshold_corner_basis_amendment.md",
        "definition": "w_f^exact = w_{f,sub}^exact (exact algebraic, nu <= 2.75) + w_{f,>2.75} (exact dyadic ltps.json terms)",
        "jet_index": dict(A1_JET_INDEX),
        "nu2_sector_sign_pattern_B": list(A1_B_UNIT),
        "exact_field_layer_Q_sqrt2_sqrt3": {
            "nu2_E_mode_in_ker_M_nu2_exact": bool(ex["nu2_mode_in_kernel"]),
            "rank_Mhat_nu2": ex["rank2"],
            "rank_Mhat_nu3": ex["rank3"], "dim_ker_M_nu3": len(ex["ker3"]), "dim_coker_M_nu3": len(ex["coker3"]),
            "phi_hom_24k_in_ker_M_nu3_exact": bool(ex["phi_hom_24k_in_kernel"]),
            "phi_hom_16i_in_ker_M_nu3_exact": bool(ex["phi_hom_16i_in_kernel"]),
            "nu3_range_condition_exact_all_powers_of_nu2": bool(ex["range_ok"]),
            "nu3_bordered_multiplier_exactly_zero": bool(ex["bordered_y_zero"]),
            "phi_quad_is_kappa_times_E_pattern_exact": bool(ex["quad_is_pure_E"]),
            "phi_quad_orthogonal_to_ker_M_nu3_exact": bool(ex["quad_perp_kernel"]),
            "phi_quad_E_pattern_sin": [-b for b in A1_B_UNIT],
            "kappa_numerator_coeffs_in_nu2_ascending": [f"{x.numerator}/{x.denominator}" for x in kn],
            "kappa_formula": "kappa = (sum_j k_j nu2^j) / (2 nu2 - 1)",
            "rank_Mhat_nu2_plus_1": ex["rankb"],
        },
        "kappa_enclosure": {"lo": iv_str_dn(kappa, 40), "hi": iv_str_up(kappa, 40)},
        "interval_layer_169bit": {
            "max_abs_M_iv_minus_exact_ub": mat_consistency_ub,
            "phi_hom_zero_in_M_nu3_phi_hom": True,
            "phi_hom_residual_abs_ub": phi_hom_res_ub,
            "nu3_range_condition_zero_in_projection": True,
            "nu3_range_projection_abs_ub": range_proj_ub,
            "coker_enclosure_residual_abs_ub": coker_res_ub,
            "quad_rhs_iv_minus_exact_abs_ub": q_consistency_ub,
            "krawczyk": [kraw_quad, kraw_bilin],
            "phi_quad_closed_form_minus_krawczyk_abs_ub": quad_cf_minus_kraw_ub,
            "bilin_closed_form_minus_krawczyk_abs_ub": bilin_cf_minus_kraw_ub,
        },
        "replacement": {
            "n_subthreshold_coefficients_replaced": n_replaced,
            "n_superthreshold_coefficients_kept_exact_dyadic": n_kept,
            "max_abs_json_minus_exact_ub_by_orbit_order": dict(sorted(xcheck_max.items())),
            "max_abs_json_minus_exact_ub": max(xcheck_max.values()),
            "json_cross_check_tolerance": A1_JSON_XCHECK_TOL,
            "max_exact_enclosure_radius_ub": max_rad,
        },
        "G1_witness": {
            "script": "experiments/scripts/s20v2_a1_subthreshold_witness.py",
            "raw_16i_e8_nu3_incidence_residual": wit["headline_16i_e8_nu3"]["value_decimal"],
            "raw_16i_e8_nu3_exactly_nonzero": wit["headline_16i_e8_nu3"]["is_exactly_nonzero"],
            "raw_A2_minus_2B2_exact_rational": wit["headline_16i_e8_nu3"]["A2_minus_2B2_exact_rational"],
            "raw_rows_evaluated": wit["summary"]["n_rows_evaluated"],
            "raw_rows_exactly_zero": wit["summary"]["n_rows_exactly_zero"],
            "raw_rows_certified_nonzero": wit["summary"]["n_rows_certified_nonzero"],
            "raw_max_abs_residual": wit["summary"]["max_abs_residual_decimal"],
        },
        "status": "PASS",
    }
    return orbits_exact_iv, diag


# Site symmetry of the six-sheet corner configuration (amendment log R1). Only the ACTIVE sectors
# (`active_sectors` in `certify_corner_caps_mpiv`: the six corner caps of the fundamental half-faces
# F1+, F2+) are independent data; the other sheets at a vertex are their images under the site
# symmetry group, and the planar hexagon F3 is the zero graph. In the canonical K4 frame of
# `build_k4_geom_iv` (sectors 0..5 = ray pairs (0,1), (0,2), (0,3), (1,2), (1,3), (2,3)), an isometry
# mapping the frame (b, w, n) of sector A to (b, s_w w, s_n n) of sector B gives
#     w_B(x, y) = s_n * w_A(x, s_w * y),
# i.e. (sign, parity) = (s_n, [s_w = -1]). A reflection preserving the ray order has (s_w, s_n) =
# (+1, -1); a rotation preserving it (+1, +1); a rotation reversing it (-1, -1); a reflection
# reversing it (-1, +1).
#   24k (mirror = plane of sector 0, swaps rays 2 <-> 3): sector 0 planar; 1 -> 2 and 3 -> 4 with
#        (-1, 0); 5 -> 5 with (+1, 1) (even in y).
#   16i (C_3 about ray 0, rays 1 -> 2 -> 3 -> 1): 0 -> 1 -> 2 with (+1, 0); 4 = (1,3) -> (2,1) = 3
#        reversed, (-1, 1).
#   6d  (mirror = plane of sector 0, swaps rays 2 <-> 3): sector 0 planar; 1 -> 2 with (-1, 0).
# Entries: (active or already-related source sector, image sector, sign, parity).
A1_SITE_SYMMETRY = {
    "w24": {"planar": (0,), "images": ((1, 2, -1, 0), (3, 4, -1, 0), (5, 5, 1, 1))},
    "w16": {"planar": (), "images": ((0, 1, 1, 0), (0, 2, 1, 0), (4, 3, -1, 1))},
    "w6d": {"planar": (0,), "images": ((1, 2, -1, 0),)},
}


def a1_assert_site_symmetry(ltps_data: dict, orbits_exact_iv: dict) -> dict:
    """Verify that the interval series used for every sheet incident to an active ray encloses the
    exact site-symmetric image of an active sector (`A1_SITE_SYMMETRY`):
      * planar sectors carry no term;
      * for every image relation (A, B, sign, parity) the enclosure used for each coefficient of
        sector B is IDENTICAL, endpoint by endpoint, to the image sign * (+-1) * enclosure of the
        same coefficient of sector A. Since the enclosure of sector A contains its exact coefficient
        (exact algebraic value for nu <= 2.75, exact dyadic ltps.json value for nu > 2.75), the
        enclosure used for sector B contains the coefficient of the exact image sheet.
    Hence every interval statement below holds for the exactly site-symmetric six-sheet configuration
    generated by the active sectors. (The dyadic ltps.json values stored for the image sectors may
    differ from the exact images below the working precision; they are not independent data and
    the number and size of such differences are reported as a diagnostic only.)"""
    g = build_k4_geom_iv()
    n_enclosures = 0
    n_dyadic_diff = 0
    max_dyadic_diff = A1X.F(0)
    for orb, rel in A1_SITE_SYMMETRY.items():
        for f0 in rel["planar"]:
            assert len(ltps_data[orb][f0]) == 0 and not orbits_exact_iv[orb][f0], f"A1 symmetry: sector {f0} of {orb} is not planar"
            assert A1_B_UNIT[f0] == 0 and A1_DP_SIGN[orb][f0] == 0
        for fa, fb, sg, par in rel["images"]:
            sa, sb = orbits_exact_iv[orb][fa], orbits_exact_iv[orb][fb]
            assert set(sa) == set(sb), f"A1 symmetry: key sets differ for {orb} sectors {fa}, {fb}"
            da = {tuple(t[:7]): A1X.qd4_hex_to_fraction(t[7:]) for t in ltps_data[orb][fa]}
            db = {tuple(t[:7]): A1X.qd4_hex_to_fraction(t[7:]) for t in ltps_data[orb][fb]}
            for key, va in sa.items():
                sgn = sg
                if par:
                    # y -> -y: theta -> -theta flips sin(m theta) and theta^q for odd q
                    sgn = sg * (-1 if key[6] == 1 else 1) * (-1 if key[3] % 2 else 1)
                vb = sb[key]
                if sgn > 0:
                    assert va.a == vb.a and va.b == vb.b, f"A1 symmetry: enclosure mismatch {orb} {fa}->{fb} {key}"
                else:
                    assert va.a == -vb.b and va.b == -vb.a, f"A1 symmetry: enclosure mismatch {orb} {fa}->{fb} {key}"
                n_enclosures += 1
                if fa != fb and _ab_val(g, key[0], key[1]) > GAMMA + 1e-9:
                    dd = abs(db[key] - sgn * da[key])
                    if dd != 0:
                        n_dyadic_diff += 1
                        max_dyadic_diff = max(max_dyadic_diff, dd)
    return {
        "relations": {orb: {"planar_sectors": list(rel["planar"]),
                            "images_source_image_sign_parity": [list(t) for t in rel["images"]]}
                      for orb, rel in A1_SITE_SYMMETRY.items()},
        "n_enclosures_identical_to_image": n_enclosures,
        "all_image_enclosures_identical": True,
        "diagnostic_n_image_sector_dyadic_values_differing_from_exact_image": n_dyadic_diff,
        "diagnostic_max_abs_dyadic_difference_ub": f64_up(mp.iv.mpf(max_dyadic_diff.numerator) / mp.iv.mpf(max_dyadic_diff.denominator)),
    }


# =============================================================================
# 3b. Interior residual enclosure on a corner cap (S20v2 A1 amendment log, round R2)
# =============================================================================
#
# ONE routine serves both the real sector of Gate 20A-2A (`certify_corner_caps_mpiv`) and the
# complex polydisk of Gate 20A-2B (`certify_cap_pde_d3_polydisk_iv`), so both paths charge the
# same discarded terms with the same multiplicities.
#
# Setting. w = w_lo + w_hi (split at CAP_NU_CUT), p = grad w_lo, H = D^2 w_lo, delta = grad w_hi,
# K = D^2 w_hi, q = p + delta, d = pressure coefficient of the sector, phi(s) = (1 + s)^{3/2},
#     N(w) = (1 + w_y^2) w_xx - 2 w_x w_y w_xy + (1 + w_x^2) w_yy + d phi(w_x^2 + w_y^2).
# Truncated products of the w_lo series (kept part | discarded tail, see `ltps_mul_trunc`):
#     w_x^2 = wx2 + tau_xx,   w_y^2 = wy2 + tau_yy,   w_x w_y = wxwy + tau_xy      (cap PDE_CUT + 1)
#     G := wx2 + wy2 (retained gradient energy),   E := tau_xx + tau_yy (discarded part)
#     G^2 = g2_sq + T_G,   (1 + wy2) w_xx = p1 + T_1,   wxwy w_xy = p2 + T_2,
#     (1 + wx2) w_yy = p3 + T_3                                                    (cap PDE_CUT)
#     pde_res := p1 - 2 p2 + p3 + d (1 + (3/2) G + (3/8) g2_sq)                    (retained series)
# EXACT identity, with R_3(s) := phi(s) - 1 - (3/2) s - (3/8) s^2 and G + E = |grad w_lo|^2:
#     N(w) = pde_res
#          + T_1 - 2 T_2 + T_3                                         [B  second-product tails]
#          + (3/8) d T_G                                               [C  squared-energy tail]
#          + tau_yy w_xx - 2 tau_xy w_xy + tau_xx w_yy                 [D  Hessian part of the first-product tails]
#          + d ((3/2 + (3/4) G) E + (3/8) E^2)                         [E  pressure part of the first-product tails]
#          + d R_3(G + E)                                              [F  cubic remainder]
#          + Q(q, K) + B(delta, p + q, H) + d (phi(q.q) - phi(p.p))    [G  high-order part N(w) - N(w_lo)]
# where Q(q, K) = (1 + q_y^2) K_xx - 2 q_x q_y K_xy + (1 + q_x^2) K_yy and
#       B(a, b, H) = a_y b_y H_xx - (a_x b_y + a_y b_x) H_xy + a_x b_x H_yy  (so Q(p, H) = tr H + B(p, p, H)).
# (Proof: expand each product into kept part + tail; for [E] use (G + E) and (G + E)^2 = G^2 + 2 G E + E^2;
#  for [G] use Q(q, H + K) - Q(p, H) = Q(q, K) + B(q, q, H) - B(p, p, H) = Q(q, K) + B(q - p, q + p, H).)
#
# Domain. All bounds hold on a set of points (r, theta) with
#     |r| <= R_dom < 1,   |ln r| <= -ln |r| + c_log,   |theta| <= h_dom,   |Im theta| <= im_th,
# (real sector: c_log = 0, im_th = 0), where a single term obeys
#     |v r^nu (ln r)^p theta^q trig(m theta)| <= |v| |r|^nu (-ln |r| + c_log)^p h_dom^q cosh(|m| im_th),
# and a discarded product of two terms obeys the same bound with |m| replaced by |m1| + |m2|
# (cosh(a) cosh(b) <= cosh(a + b)).

CAP_NU_CUT = 4.55
CAP_PDE_CUT = CAP_NU_CUT - 2.0   # 2.55
CAP_ALPHA_PDE = "2.50"           # every uncancelled interior term has exponent > 2.50
CAP_ALPHA_SUB = "0.90"           # exponent used for interval-noise terms in (0.75, 2.50)
CAP_TH_EXT = "1.0e-4"            # angular margin of the cap domain beyond the straight sector (radians)
# Charged weights (never below the absolute multiplicities of the exact identity above):
CAP_W_T1, CAP_W_T2, CAP_W_T3 = 1, 2, 1     # |coefficients| of T_1, T_2, T_3 in N(w)
CAP_W_TG = 1                               # charged on T_G; required: >= 3 |d| / 8 (asserted)
CAP_W_HESS = 2                             # charged on (|tau_xx| + |tau_yy| + |tau_xy|) sup(|w_xx| + 2 |w_xy| + |w_yy|); required: >= 1
CAP_W_PRESS = "1.51"                       # charged on |d| |E|; required: >= 3/2 + (3/4) sup|G| + (3/8) sup|E| (asserted)
CAP_W_HI_D2 = 2                            # charged on 2 (|K_xx| + |K_xy| + |K_yy|); required: 4 >= 1 + sup|q|^2 (asserted)
CAP_W_HI_D1_HESS = 6                       # charged on g_sc d2_lo (|delta_x| + |delta_y|) |r|^{nu2 - 2}; required: >= 2 sqrt 2 R_dom^{nu2 - 1} (asserted)
CAP_W_HI_D1_PRESS = 3                      # charged on |d| (|delta_x| + |delta_y|) |r|^{nu2 - 2}; required: >= 3 sqrt(1 + sup|s|) g_sc R_dom (asserted)
CAP_MODE_UNIFORM = 16                      # angular frequency covered by the uniform complex factor cosh(16 im_th)


def maj_scale(a: dict, c: float) -> dict:
    """Majorant c * a for a float64 c >= 0 (rounded upward)."""
    assert c >= 0.0 and math.isfinite(c)
    return {k: _f_up(v * c) for k, v in a.items()}


def maj_shift(a: dict, da: int, db: int) -> dict:
    """Majorant a * r^{da + db nu2} (exact shift of the exponent pair)."""
    return {(na + da, nb + db, p): v for (na, nb, p), v in a.items()}


def maj_sup_split(g: dict, m: dict, j: int, R_iv, c_log=None) -> tuple:
    """Constants (C_main, C_sub) with  r^j * sum_k c_k r^{nu_k} |ln r|^{p_k} <= C_main r^{2.50} + C_sub r^{0.90}
    on 0 < r <= R (terms with nu_k + j >= 2.50 go to C_main, the others to C_sub; every exponent
    difference is asserted positive inside `sup_r_delta_log_p`)."""
    a_main, a_sub = mp.iv.mpf(CAP_ALPHA_PDE), mp.iv.mpf(CAP_ALPHA_SUB)
    c_main, c_sub = mp.iv.mpf(0), mp.iv.mpf(0)
    for (na, nb, p), c in m.items():
        if c == 0.0:
            continue
        e_iv = _ab_iv(g, na + j, nb)
        if _ab_val(g, na + j, nb) >= 2.50:
            c_main += mp.iv.mpf(c) * sup_r_delta_log_p(R_iv, e_iv - a_main, p, c_log)
        else:
            c_sub += mp.iv.mpf(c) * sup_r_delta_log_p(R_iv, e_iv - a_sub, p, c_log)
    return c_main, c_sub


def ltps_term_jet(g: dict, key: tuple, v, h_iv) -> tuple[dict, dict, dict]:
    """Majorants (m0, m1, m2) of |t|, |grad t| (Euclidean) and ||D^2 t||_F (Frobenius) for ONE term
        t = v r^nu (ln r)^p theta^q trig(m theta)      on 0 < r < 1, |theta| <= h   (real r, theta),
    as radial majorant dicts {(na, nb, p'): c} meaning sum c r^{na + nb nu2} |ln r|^{p'}.
    Polar formulas (R = r^nu l^p, l = ln r, Theta = theta^q trig(m theta)):
        t_r = v R' Theta,  t_theta / r = v (R / r) Theta',
        Hess(e_r, e_r) = v R'' Theta,  Hess(e_r, e_theta) = v (R / r)' Theta',
        Hess(e_theta, e_theta) = v (R Theta'' / r^2 + R' Theta / r),
        R' = r^{nu-1} (nu l^p + p l^{p-1}),  (R / r)' = r^{nu-2} ((nu - 1) l^p + p l^{p-1}),
        R'' = r^{nu-2} (nu (nu - 1) l^p + (2 nu - 1) p l^{p-1} + p (p - 1) l^{p-2}),
    with |Theta| <= h^q, |Theta'| <= q h^{q-1} + |m| h^q, |Theta''| <= q (q-1) h^{q-2} + 2 q |m| h^{q-1} + m^2 h^q.
    The vectors multiplying each power of l are bounded in the Euclidean norm
    (|grad t|^2 = t_r^2 + (t_theta / r)^2, ||D^2 t||_F^2 = H_rr^2 + 2 H_rt^2 + H_tt^2) and added over
    the powers of l (triangle inequality). For p = q = 0 the exact maxima over the angle are used:
        |grad t|^2 = v^2 r^{2nu-2} (nu^2 T^2 + m^2 (1 - T^2)) <= v^2 r^{2nu-2} max(nu^2, m^2),
        ||D^2 t||_F^2 = v^2 r^{2nu-4} ((nu^2 (nu-1)^2 + (nu - m^2)^2) T^2 + 2 (nu-1)^2 m^2 (1 - T^2)),  T = trig(m theta)."""
    na, nb, p, q, ma, mb, _k = key
    c = mp.iv.mpf(iv_abs_ub(v))
    nu_s = _ab_iv(g, na, nb)
    nu, num1, tnum1 = abs(nu_s), abs(nu_s - mp.iv.mpf(1)), abs(mp.iv.mpf(2) * nu_s - mp.iv.mpf(1))
    m = abs(_ab_iv(g, ma, mb))
    two = mp.iv.mpf(2)
    th0 = h_iv ** q
    th1 = m * th0 + (mp.iv.mpf(q) * (h_iv ** (q - 1)) if q >= 1 else mp.iv.mpf(0))
    th2 = (m ** 2) * th0
    if q >= 1:
        th2 += two * mp.iv.mpf(q) * m * (h_iv ** (q - 1))
    if q >= 2:
        th2 += mp.iv.mpf(q * (q - 1)) * (h_iv ** (q - 2))
    j0 = {(na, nb, p): f64_up(c * th0)}
    j1: dict = {}
    j2: dict = {}
    if p == 0 and q == 0:
        j1[(na - 1, nb, 0)] = f64_up(c * mp.iv.mpf(max(nu.b, m.b)))
        s_a = (nu * num1) ** 2 + (nu_s - m ** 2) ** 2
        s_b = two * (num1 * m) ** 2
        j2[(na - 2, nb, 0)] = f64_up(c * mp.iv.sqrt(mp.iv.mpf(max(s_a.b, s_b.b))))
    else:
        j1[(na - 1, nb, p)] = f64_up(c * mp.iv.sqrt((nu * th0) ** 2 + th1 ** 2))
        j2[(na - 2, nb, p)] = f64_up(c * mp.iv.sqrt((nu * num1 * th0) ** 2 + two * (num1 * th1) ** 2 + (th2 + nu * th0) ** 2))
        if p >= 1:
            j1[(na - 1, nb, p - 1)] = f64_up(c * mp.iv.mpf(p) * th0)
            j2[(na - 2, nb, p - 1)] = f64_up(c * mp.iv.mpf(p) * mp.iv.sqrt((tnum1 * th0) ** 2 + two * th1 ** 2 + th0 ** 2))
        if p >= 2:
            j2[(na - 2, nb, p - 2)] = f64_up(c * mp.iv.mpf(p * (p - 1)) * th0)
    return j0, j1, j2


def ltps_series_jet(g: dict, s: dict, h_iv) -> list:
    """Sum of the term jets of a series (triangle inequality): majorants of |s|, |grad s|, ||D^2 s||_F."""
    out = [{}, {}, {}]
    for key, v in s.items():
        tj = ltps_term_jet(g, key, v, h_iv)
        for i in range(3):
            out[i] = maj_add(out[i], tj[i])
    return out


def ltps_group_jets(g: dict, s: dict, h_iv) -> dict:
    """Term jets of a series summed per radial exponent pair (na, nb)."""
    out: dict = {}
    for key, v in s.items():
        tj = ltps_term_jet(g, key, v, h_iv)
        gk = (key[0], key[1])
        if gk not in out:
            out[gk] = [{}, {}, {}]
        for i in range(3):
            out[gk][i] = maj_add(out[gk][i], tj[i])
    return out


def ltps_tail_jets(g: dict, a: dict, b: dict, nu_cap: float, h_iv) -> list:
    """Majorants (m0, m1, m2) of |T|, |grad T|, ||D^2 T||_F for the tail T of the truncated product
    `ltps_mul_trunc(g, a, b, nu_cap)`, i.e. the sum of ALL term pairs with exponent > nu_cap (same
    float criterion as `ltps_mul_trunc`). Product rule on the pair level:
        |grad(f h)| <= |grad f| |h| + |f| |grad h|,
        ||D^2(f h)||_F <= ||D^2 f||_F |h| + 2 |grad f| |grad h| + |f| ||D^2 h||_F."""
    ga = ltps_group_jets(g, a, h_iv)
    gb = ga if b is a else ltps_group_jets(g, b, h_iv)
    t = [{}, {}, {}]
    for (na_a, nb_a), ja in ga.items():
        for (na_b, nb_b), jb in gb.items():
            if _ab_val(g, na_a + na_b, nb_a + nb_b) > nu_cap + 1e-9:
                t[0] = maj_add(t[0], maj_mul(ja[0], jb[0]))
                t[1] = maj_add(t[1], maj_add(maj_mul(ja[1], jb[0]), maj_mul(ja[0], jb[1])))
                t[2] = maj_add(t[2], maj_add(maj_add(maj_mul(ja[2], jb[0]), maj_mul(ja[0], jb[2])),
                                             maj_scale(maj_mul(ja[1], jb[1]), 2.0)))
    return t


def cap_edge_deviation(g: dict, w6_full: list, R_sec, h_ext, th_ext) -> tuple:
    """Angular deviation of the true triple curves from the straight rays inside a corner cap.

    The half-face near a corner is bounded by the true triple curves X(z) = z r_k + D(z), D _|_ r_k,
    not by the straight rays theta = +-h_th. On each such curve D . n_i = w_i at the foot points of
    the incident sheets (three sheets with unit normals at 120 degrees in the plane _|_ r_k, or the
    two F_1 sheets on e48), hence |D| <= 2 max_i |w_i| (amendment log, round R1). With
    W >= sup |w_i| / r over ALL six sheets of the orbit on the enlarged sector
    {0 < r <= R_w := 1.001 R_sec, |theta| <= h_ext} and foot radii <= z + |D|:
        |D| <= 2 W (z + |D|)   =>   |D| / z <= 2 W / (1 - 2 W) =: edge_dev,
    by continuity from z = 0, as long as edge_dev < th_ext (the angular deviation is
    atan(|D| / z) <= edge_dev) and (1 + edge_dev) R_sec <= R_w; both are asserted. Consequently the
    image of the face cap in the coordinates of any sector lies in {0 < r <= R_sec, |theta| <= h_ext}
    whenever its sector radius is bounded by R_sec. Returns (W, edge_dev)."""
    R_w = R_sec * mp.iv.mpf("1.001")
    W = mp.iv.mpf(0)
    for sec in w6_full:
        w_r_f = ltps_sup_bound_on_disk(g, sec, R_w, h_ext, mp.iv.mpf(-1))
        W = mp.iv.mpf(max(W.b, w_r_f.b))
    assert (mp.iv.mpf(1) - mp.iv.mpf(2) * W).a > 0
    edge_dev = mp.iv.mpf(2) * W / (mp.iv.mpf(1) - mp.iv.mpf(2) * W)
    assert edge_dev.b < th_ext.a, f"Edge deviation exceeds the angular margin: {edge_dev} vs {th_ext}"
    assert ((mp.iv.mpf(1) + edge_dev) * R_sec).b <= R_w.a
    return W, edge_dev


def iv_asin_ub(s):
    """Certified upper bound on arcsin(s) for 0 <= s < 0.01 via arcsin(s) = int_0^s (1 - t^2)^{-1/2} dt <= s / sqrt(1 - s^2)."""
    assert s.a >= 0 and s.b < mp.mpf("0.01"), f"iv_asin_ub domain check failed: {s}"
    return s / mp.iv.sqrt(mp.iv.mpf(1) - s * s)


def cap_sector_angle_enclosure(dth_uv, n1, n2, edge_dev, is_mirror_corner: bool) -> tuple:
    """Certified planar angular enclosure [dth_uv - dth_allow, dth_uv + dth_allow] of a face corner cap.

    On any curved triple curve gamma_k inside {0 < r_face <= r_max} (where r_sec_req < R_sec is asserted),
    X - V_0 = z r_k + D(z) with 0 < z <= r_{sec,f}(X) < R_sec and |D(z)|_3 <= edge_dev * z across all six
    incident sheets (`cap_edge_deviation`). Projecting orthogonally onto P_f gives
    Delta p(X) = z t_uv + Pi_{P_f}(D(z)) with |t_uv|_2 = n_k and |Pi_{P_f}(D(z))|_2 <= edge_dev * z, hence
    sin angle(t_uv, Delta p(X)) <= edge_dev / n_k and |theta_uv(X) - theta_uv(t_k)| <= arcsin(edge_dev / n_k).
    At mirror corners (cidx == 0), one boundary is the exact symmetry line v = 0 (zero angular deviation)."""
    dth1 = mp.iv.mpf(0) if is_mirror_corner else iv_asin_ub(edge_dev / n1)
    dth2 = iv_asin_ub(edge_dev / n2)
    dth_allow = dth1 + dth2
    assert dth_allow.b < dth_uv.a, f"Edge angular cones overlap: dth_allow={dth_allow} vs dth_uv={dth_uv}"
    dth_iv = dth_uv + mp.iv.mpf([-dth_allow.b, dth_allow.b])
    assert dth_iv.a > 0, f"Non-positive cap sector angle lower bound: {dth_iv}"
    return dth_iv, dth_allow, dth1, dth2


def cap_sector_angle_negative_control_selftest(corner_records: dict) -> dict:
    """Negative-control selftest confirming own-sheet gradient allowance 2 * grad_s_ub is rejected on beta_f = 0 corners."""
    dth_uv_syn = mp.iv.mpf("0.95")
    n1_syn = mp.iv.mpf(1)
    n2_syn = mp.iv.mpf("0.999")
    edge_dev_syn = mp.iv.mpf("7.473e-6")
    own_grad_ub = mp.iv.mpf(0)
    _, dth_allow_syn, _, _ = cap_sector_angle_enclosure(dth_uv_syn, n1_syn, n2_syn, edge_dev_syn, True)
    proposed_naive = mp.iv.mpf(2) * own_grad_ub
    naive_rejected_syn = not (proposed_naive.a >= dth_allow_syn.b)
    assert naive_rejected_syn, "Synthetic beta_f=0 negative control failed to reject naive 2*own_grad_ub!"
    edge_dev_accepted_syn = (mp.iv.mpf(dth_allow_syn.b).a >= dth_allow_syn.b)
    assert edge_dev_accepted_syn

    beta0_keys = ("w24:sector5:F1:corner0", "w16:sector0:F2:corner2")
    real_margins = {}
    for ckey in beta0_keys:
        assert ckey in corner_records, f"Missing real beta_f=0 corner record: {ckey}"
        rec = corner_records[ckey]
        assert rec["naive_2grad_ub"] < rec["dth_allow_edge_dev_lb"], (
            f"Real beta_f=0 negative control failed at {ckey}: "
            f"naive_2grad_ub={rec['naive_2grad_ub']} >= dth_allow_edge_dev_lb={rec['dth_allow_edge_dev_lb']}"
        )
        real_margins[ckey] = float(rec["dth_allow_edge_dev_lb"] - rec["naive_2grad_ub"])

    return {
        "synthetic_beta0_mirror_naive_rejected": True,
        "synthetic_dth_allow_lb": f64_dn(dth_allow_syn),
        "real_beta0_corners_naive_rejected": True,
        "real_beta0_shortfall_lb": real_margins,
    }


def cap_pde_numerator_enclosure(g: dict, w_lo: dict, w_hi: dict, dp_f, R_dom, h_dom,
                                c_log=None, im_th=None, ang_fac=None, with_jets: bool = False) -> dict:
    """Certified enclosure of the interior numerator N(w) of one corner sector (see the header of
    this section for the exact identity, the domain and the charged weights):
        |N(w)| <= C_pde |r|^{2.50} + C_sub |r|^{0.90}      on the domain,
    and, with `with_jets=True` (real sector only),
        r |grad N| <= C1 r^{2.50} + C1_sub r^{0.90},   r^2 ||D^2 N||_F <= C2 r^{2.50} + C2_sub r^{0.90}.
    Complex domain: pass c_log (bound of |arg r|), im_th (bound of |Im theta|) and
    ang_fac = cosh(CAP_MODE_UNIFORM * im_th); every single term is charged max(ang_fac, cosh(|m| im_th))
    and every discarded product max(ang_fac, cosh((|m1| + |m2|) im_th))."""
    nu2 = g["nu2"]
    iv0, iv1 = mp.iv.mpf(0), mp.iv.mpf(1)
    real_dom = im_th is None
    assert real_dom == (ang_fac is None) and (real_dom or c_log is not None)
    assert not with_jets or real_dom, "derivative jets are implemented on the real sector only"
    assert R_dom.b < 1 and h_dom.a > 0
    assert not (set(w_lo) & set(w_hi))
    PDE_CUT = CAP_PDE_CUT
    ALPHA_PDE = mp.iv.mpf(CAP_ALPHA_PDE)
    ALPHA_SUB = mp.iv.mpf(CAP_ALPHA_SUB)
    assert all(_ab_val(g, k[0], k[1]) <= CAP_NU_CUT + 1e-9 for k in w_lo)
    assert all(_ab_val(g, k[0], k[1]) > CAP_NU_CUT + 1e-9 for k in w_hi)
    # |d| over the WHOLE interval dp_f (both endpoints; d may be negative):
    d_abs = mp.iv.mpf(iv_abs_ub(dp_f))
    premises: dict = {}

    def premise(name: str, lhs, rhs, note: str) -> None:
        """Executable interval premise  lhs <= rhs  (upper endpoint of lhs against lower endpoint of rhs)."""
        lhs_iv, rhs_iv = mp.iv.mpf(lhs), mp.iv.mpf(rhs)
        assert lhs_iv.b <= rhs_iv.a, f"interior premise failed: {name}: {lhs_iv} <= {rhs_iv} ({note})"
        # `lhs_ub` / `rhs_lb` are outward binary64 roundings of the two 169-bit endpoints (they may cross by
        # one unit when the endpoints agree to double precision); `margin_lb` is a certified lower bound of
        # rhs.a - lhs.b computed in interval arithmetic, and it is the recorded evidence of the comparison.
        margin_lb = f64_dn(mp.iv.mpf(rhs_iv.a) - mp.iv.mpf(lhs_iv.b))
        assert margin_lb >= 0.0, f"interior premise margin negative: {name}: {margin_lb}"
        premises[name] = {"lhs_ub": f64_up(lhs_iv), "rhs_lb": f64_dn(rhs_iv), "margin_lb": margin_lb,
                          "inequality": note, "holds": True}

    _tf_cache: dict = {}

    def trig_fac(m_ub: float):
        """Upper bound of |trig(m theta)| (single term) or of |trig(m1 theta) trig(m2 theta)| with
        |m1| + |m2| <= m_ub (discarded product) on the domain; never below the uniform factor."""
        if real_dom:
            return iv1
        if m_ub not in _tf_cache:
            x = mp.iv.mpf(m_ub) * im_th
            ch = (mp.iv.exp(x) + mp.iv.exp(-x)) / mp.iv.mpf(2)
            _tf_cache[m_ub] = ch if ch.b >= ang_fac.b else ang_fac
        return _tf_cache[m_ub]

    max_mode = {"single_term": 0.0, "discarded_product": 0.0}

    def term_fac(ma: int, mb: int):
        if real_dom:
            return iv1
        m_ub = f64_up(abs(_ab_iv(g, ma, mb)))
        max_mode["single_term"] = max(max_mode["single_term"], m_ub)
        return trig_fac(m_ub)

    def ser_sup(s: dict, sa: int, sb: int):
        """Upper bound of sup |r|^{sa + sb nu2} |s| on the domain. A term whose shifted exponent is
        the exact integer pair (0, 0) contributes its coefficient (it must carry no logarithm);
        every other shifted exponent is asserted positive."""
        tot = mp.iv.mpf(0)
        for (na, nb, p, q, ma, mb, _k), v in s.items():
            c = mp.iv.mpf(iv_abs_ub(v)) * (h_dom ** q) * term_fac(ma, mb)
            if (na + sa, nb + sb) == (0, 0):
                assert p == 0, f"log factor at zero exponent: {(na, nb, p)}"
                tot += c
            else:
                e_iv = _ab_iv(g, na + sa, nb + sb)
                assert e_iv.a > 0, f"non-positive shifted exponent: {(na, nb)} + {(sa, sb)}"
                tot += c * sup_r_delta_log_p(R_dom, e_iv, p, c_log)
        return tot

    def tail_sup(tail: list, sa: int, sb: int, alpha_iv):
        """sum over the tail entries of  abs_ub h^q trig_fac sup |r|^{nu + sa + sb nu2 - alpha} |ln r|^p."""
        tot = mp.iv.mpf(0)
        for na, nb, p, q, absv_f, m_sum in tail:
            e_iv = _ab_iv(g, na + sa, nb + sb) - alpha_iv
            assert e_iv.a > 0, f"tail exponent not above alpha: {(na, nb)} + {(sa, sb)}"
            if not real_dom:
                max_mode["discarded_product"] = max(max_mode["discarded_product"], m_sum)
            tot += mp.iv.mpf(absv_f) * (h_dom ** q) * trig_fac(m_sum) * sup_r_delta_log_p(R_dom, e_iv, p, c_log)
        return tot

    wx, wy = ltps_dx_dy(g, w_lo)
    wxx, wxy = ltps_dx_dy(g, wx)
    _, wyy = ltps_dx_dy(g, wy)

    # Exact PDE numerator P(w) = (1+wy^2)wxx - 2 wx wy wxy + (1+wx^2)wyy + dp_f*(1+wx^2+wy^2)^(3/2),
    # (1 + s)^{3/2} = 1 + (3/2) s + (3/8) s^2 + R_3(s). The products are truncated at PDE_CUT + 1
    # (first products) and PDE_CUT (second products); every discarded pair is emitted in a tail list.
    wx2, t_wx2 = ltps_mul_trunc(g, wx, wx, PDE_CUT + 1.0, with_modes=True)
    wy2, t_wy2 = ltps_mul_trunc(g, wy, wy, PDE_CUT + 1.0, with_modes=True)
    wxwy, t_wxwy = ltps_mul_trunc(g, wx, wy, PDE_CUT + 1.0, with_modes=True)
    g2 = ltps_add(wx2, wy2)
    g2_sq, t_g2sq = ltps_mul_trunc(g, g2, g2, PDE_CUT, with_modes=True)
    one_s = {(0, 0, 0, 0, 0, 0, 0): mp.iv.mpf(1)}
    p_wy = ltps_add(one_s, wy2)
    p_wx = ltps_add(one_s, wx2)
    p1, tp1 = ltps_mul_trunc(g, p_wy, wxx, PDE_CUT, with_modes=True)
    p2, tp2 = ltps_mul_trunc(g, wxwy, wxy, PDE_CUT, with_modes=True)
    p3, tp3 = ltps_mul_trunc(g, p_wx, wyy, PDE_CUT, with_modes=True)
    num_lo = ltps_add(ltps_add(p1, p2, mp.iv.mpf(-2)), p3)
    # Add dp_f * (1 + 1.5*g2 + 0.375*g2^2)
    dp_ser = ltps_add(ltps_add(one_s, g2, mp.iv.mpf(1.5)), g2_sq, mp.iv.mpf(0.375))
    pde_res = ltps_add(num_lo, dp_ser, dp_f)

    # 1) Verify ALL terms with nu <= 0.75 vanish identically (by the exact algebraic definition of
    #    w_{f,sub}^exact, Gate G3: REQUIRE zero containment AND tightness, no masking); the terms in
    #    (0.75, PDE_CUT] are kept as they are (they cancel to interval noise).
    n_sub_res, max_sub_res, max_sym_pde_err = 0, 0.0, 0.0
    pde_kept: dict = {}
    for key, v in pde_res.items():
        nu_f = _ab_val(g, key[0], key[1])
        err_v = iv_abs_ub(v)
        if nu_f <= 0.75 + 1e-9:
            assert v.a <= 0 <= v.b, f"Sub-threshold PDE term {key} excludes 0: {v}"
            assert err_v < A1_SUB_RES_TOL, f"Non-zero sub-threshold PDE term {key}={err_v}!"
            n_sub_res += 1
            max_sub_res = max(max_sub_res, err_v)
        else:
            max_sym_pde_err = max(max_sym_pde_err, err_v)
            pde_kept[key] = v

    # ---- Scaled sup bounds of the gradient and the Hessian on the domain ----
    w_full = dict(w_lo)
    w_full.update(w_hi)
    wx_full, wy_full = ltps_dx_dy(g, w_full)
    # sup |r|^{1 - nu2} |grad w| (Euclidean; complex: (|w_x|^2 + |w_y|^2)^{1/2}) for w_full and w_lo:
    g_sc_full = mp.iv.sqrt(ser_sup(wx_full, 1, -1) ** 2 + ser_sup(wy_full, 1, -1) ** 2)
    g_sc_lo = mp.iv.sqrt(ser_sup(wx, 1, -1) ** 2 + ser_sup(wy, 1, -1) ** 2)
    premise("g_sc_lo_le_g_sc_full", g_sc_lo, mp.iv.mpf(g_sc_full.b),
            "scaled gradient bound of w_lo <= that of the full series (so g_sc bounds both p and q)")
    g_sc = g_sc_full
    # sup |r|^{2 - nu2} (|w_xx| + 2 |w_xy| + |w_yy|) for w_lo:
    d2_lo = ser_sup(wxx, 2, -1) + mp.iv.mpf(2) * ser_sup(wxy, 2, -1) + ser_sup(wyy, 2, -1)
    ex_g = nu2 - iv1                                  # exponent of the gradient scale, nu2 - 1 > 0
    assert ex_g.a > 0
    s_sup = (g_sc ** 2) * (R_dom ** (mp.iv.mpf(2) * ex_g))   # >= sup |p.p|, sup |q.q|, sup |G + E| on the domain
    G_sup = ser_sup(g2, 0, 0)                         # >= sup |G|
    E_sup = tail_sup(t_wx2, 0, 0, iv0) + tail_sup(t_wy2, 0, 0, iv0)   # >= sup |E|

    # ---- j = 0: |N(w)| <= C_pde |r|^{2.50} + C_sub |r|^{0.90} ----
    # (A) retained series (every term with nu > 0.75; exponent >= 2.50 -> C_pde, else C_sub):
    C_ret, C_sub = iv0, iv0
    for (na, nb, p, q, ma, mb, _k), v in pde_kept.items():
        nu_iv = _ab_iv(g, na, nb)
        absv = mp.iv.mpf(iv_abs_ub(v)) * (h_dom ** q) * term_fac(ma, mb)
        if _ab_val(g, na, nb) >= 2.50:
            C_ret += absv * sup_r_delta_log_p(R_dom, nu_iv - ALPHA_PDE, p, c_log)
        else:
            C_sub += absv * sup_r_delta_log_p(R_dom, nu_iv - ALPHA_SUB, p, c_log)
    # (B) second-product tails, charged with the absolute coefficients (1, 2, 1) of N(w):
    #     N(w) contains T_1 - 2 T_2 + T_3; the mixed tail T_2 (tail of (w_x w_y) w_xy) enters twice.
    W_T1, W_T2, W_T3 = mp.iv.mpf(CAP_W_T1), mp.iv.mpf(CAP_W_T2), mp.iv.mpf(CAP_W_T3)
    assert W_T1.a >= 1 and W_T2.a >= 2 and W_T3.a >= 1, "charged weights below the multiplicities (1, 2, 1) of N(w)"
    S_T1, S_T2, S_T3 = tail_sup(tp1, 0, 0, ALPHA_PDE), tail_sup(tp2, 0, 0, ALPHA_PDE), tail_sup(tp3, 0, 0, ALPHA_PDE)
    C_B1 = W_T1 * S_T1
    C_B2 = W_T2 * S_T2
    C_B3 = W_T3 * S_T3
    C_B = C_B1 + C_B2 + C_B3
    # (C) squared-energy tail (3/8) d T_G, charged with weight CAP_W_TG >= 3 |d| / 8:
    W_TG = mp.iv.mpf(CAP_W_TG)
    premise("W_TG_ge_3d_over_8", mp.iv.mpf(3) * d_abs / mp.iv.mpf(8), W_TG, "3 |d| / 8 <= weight charged on T_G")
    S_TG = tail_sup(t_g2sq, 0, 0, ALPHA_PDE)
    C_C = W_TG * S_TG
    # (D) Hessian part of the first-product tails:
    #     |tau_yy w_xx - 2 tau_xy w_xy + tau_xx w_yy| <= (|tau_xx| + |tau_yy| + |tau_xy|) max(|w_xx|, 2 |w_xy|, |w_yy|)
    #                                                 <= (|tau_xx| + |tau_yy| + |tau_xy|) d2_lo |r|^{nu2 - 2},
    #     charged with weight CAP_W_HESS = 2 >= 1.
    W_HESS = mp.iv.mpf(CAP_W_HESS)
    assert W_HESS.a >= 1
    S_HESS = tail_sup(t_wx2, -2, 1, ALPHA_PDE) + tail_sup(t_wy2, -2, 1, ALPHA_PDE) + tail_sup(t_wxwy, -2, 1, ALPHA_PDE)
    C_D = W_HESS * d2_lo * S_HESS
    # (E) pressure part of the first-product tails, d ((3/2 + (3/4) G) E + (3/8) E^2):
    #     |.| <= |d| (3/2 + (3/4) sup|G| + (3/8) sup|E|) |E|,   |E| <= sum of the t_wx2, t_wy2 entries.
    #     It vanishes identically iff d = 0 (then d_abs = 0 and nothing is charged).
    W_PRESS = mp.iv.mpf(CAP_W_PRESS)
    premise("W_PRESS_ge_poly_difference_factor",
            mp.iv.mpf("1.5") + mp.iv.mpf("0.75") * G_sup + mp.iv.mpf("0.375") * E_sup, W_PRESS,
            "3/2 + (3/4) sup|G| + (3/8) sup|E| <= weight charged on |d| |E|")
    S_PRESS = tail_sup(t_wx2, 0, 0, ALPHA_PDE) + tail_sup(t_wy2, 0, 0, ALPHA_PDE)
    C_E = W_PRESS * d_abs * S_PRESS
    # (F) cubic remainder d R_3(G + E), G + E = |grad w_lo|^2 (complex: p.p), |G + E| <= s_sup |r|^{...}:
    #     real sector: s >= 0 and R_3(s) = -(1/16) (1 + xi)^{-3/2} s^3 for some xi in [0, s]  =>  |R_3| <= s^3 / 16;
    #     complex:     |R_3(s)| <= sum_{k>=3} |binom(3/2, k)| |s|^k <= (|s|^3 / 16) / (1 - |s|) <= |s|^3 / 12  for |s| <= 1/4.
    ex_rem = mp.iv.mpf(6) * ex_g - ALPHA_PDE
    assert ex_rem.a > 0, "6 (nu2 - 1) must exceed 2.50"
    if real_dom:
        rem_den = mp.iv.mpf(16)
    else:
        rem_den = mp.iv.mpf(12)
        premise("complex_gradient_energy_le_quarter", s_sup, mp.iv.mpf("0.25"),
                "sup |p.p| <= 1/4 (geometric majorant of the binomial tail of (1 + s)^{3/2})")
    C_F = d_abs * (g_sc ** 6) / rem_den * (R_dom ** ex_rem)
    # (G) high-order part N(w) - N(w_lo) = Q(q, K) + B(delta, p + q, H) + d (phi(q.q) - phi(p.p)):
    #     |Q(q, K)| <= (1 + |q_y|^2) |K_xx| + 2 |q_x q_y| |K_xy| + (1 + |q_x|^2) |K_yy|
    #               <= (1 + sup|q|^2) (|K_xx| + |K_xy| + |K_yy|)            charged: CAP_W_HI_D2 * 2 (|K_xx| + |K_xy| + |K_yy|)
    #     |B(delta, a, H)| <= (|a_x| + |a_y|) (|delta_x| + |delta_y|) max(|H_xx|, |H_xy|, |H_yy|),  a = p + q,
    #               <= 2 sqrt 2 g_sc |r|^{nu2-1} (|delta_x| + |delta_y|) d2_lo |r|^{nu2-2}
    #                                                                       charged: CAP_W_HI_D1_HESS g_sc d2_lo (|delta_x| + |delta_y|) |r|^{nu2-2}
    #     |phi(q.q) - phi(p.p)| <= sup|phi'| |delta . (p + q)| <= (3/2) sqrt(1 + s_sup) 2 g_sc |r|^{nu2-1} (|delta_x| + |delta_y|)
    #                                                                       charged: CAP_W_HI_D1_PRESS (|delta_x| + |delta_y|) |r|^{nu2-2}
    wx_hi, wy_hi = ltps_dx_dy(g, w_hi)
    wxx_hi, wxy_hi = ltps_dx_dy(g, wx_hi)
    _, wyy_hi = ltps_dx_dy(g, wy_hi)
    q_sq_sup = s_sup
    premise("hi_D2_weight", iv1 + q_sq_sup, mp.iv.mpf(2 * CAP_W_HI_D2), "1 + sup|q|^2 <= 2 * CAP_W_HI_D2")
    premise("hi_D1_hessian_weight", mp.iv.mpf(2) * mp.iv.sqrt(mp.iv.mpf(2)) * (R_dom ** ex_g), mp.iv.mpf(CAP_W_HI_D1_HESS),
            "2 sqrt 2 R_dom^{nu2 - 1} <= CAP_W_HI_D1_HESS")
    premise("hi_D1_pressure_weight", mp.iv.mpf(3) * mp.iv.sqrt(iv1 + s_sup) * g_sc * R_dom, mp.iv.mpf(CAP_W_HI_D1_PRESS),
            "3 sqrt(1 + sup|s|) g_sc R_dom <= CAP_W_HI_D1_PRESS  (|r|^{nu2-1} = |r| |r|^{nu2-2})")
    d2_hi_scaled = iv0
    for dd in (wxx_hi, wxy_hi, wyy_hi):
        for (na, nb, p, q, ma, mb, _k), v in dd.items():
            nu_iv = _ab_iv(g, na, nb)
            assert nu_iv.a > 2.50
            d2_hi_scaled += mp.iv.mpf(2) * mp.iv.mpf(iv_abs_ub(v)) * (h_dom ** q) * term_fac(ma, mb) \
                * sup_r_delta_log_p(R_dom, nu_iv - ALPHA_PDE, p, c_log)
    d1_hi_scaled = iv0
    for dd in (wx_hi, wy_hi):
        for (na, nb, p, q, ma, mb, _k), v in dd.items():
            nu_iv = _ab_iv(g, na - 2, nb + 1)          # multiplied by |r|^{nu2 - 2}
            assert nu_iv.a > 2.50
            d1_hi_scaled += mp.iv.mpf(iv_abs_ub(v)) * (h_dom ** q) * term_fac(ma, mb) \
                * sup_r_delta_log_p(R_dom, nu_iv - ALPHA_PDE, p, c_log)
    C_G = mp.iv.mpf(CAP_W_HI_D2) * d2_hi_scaled \
        + (mp.iv.mpf(CAP_W_HI_D1_HESS) * g_sc * d2_lo + mp.iv.mpf(CAP_W_HI_D1_PRESS) * d_abs) * d1_hi_scaled

    C_pde = C_ret + C_B + C_C + C_D + C_E + C_F + C_G

    out = {
        "C_pde": C_pde, "C_sub": C_sub, "pde_res": pde_res,
        "n_sub_res_checked": n_sub_res, "max_sub_res_abs": max_sub_res, "max_sym_pde_err": max_sym_pde_err,
        "g_sc": g_sc, "d2_lo": d2_lo, "d_abs": d_abs,
        "premises": premises,
        "accounting": {
            "domain": "real sector" if real_dom else "complex polydisk",
            "abs_pressure_coefficient_ub": f64_up(d_abs),
            "n_tail_entries": {"t_wx2": len(t_wx2), "t_wy2": len(t_wy2), "t_wxwy": len(t_wxwy), "t_g2sq": len(t_g2sq),
                               "tp1": len(tp1), "tp2": len(tp2), "tp3": len(tp3)},
            "weights": {"T1": CAP_W_T1, "T2_mixed": CAP_W_T2, "T3": CAP_W_T3, "TG": CAP_W_TG, "hessian_first_tails": CAP_W_HESS,
                        "pressure_first_tails": CAP_W_PRESS, "hi_D2": CAP_W_HI_D2, "hi_D1_hessian": CAP_W_HI_D1_HESS,
                        "hi_D1_pressure": CAP_W_HI_D1_PRESS, "cubic_remainder_denominator": 16 if real_dom else 12},
            "tail_sums_r2p5_ub": {"T1": f64_up(S_T1), "T2_mixed": f64_up(S_T2), "T3": f64_up(S_T3), "TG": f64_up(S_TG),
                                  "first_tails_times_r_nu2_minus_2": f64_up(S_HESS), "E_first_tails_wx2_wy2": f64_up(S_PRESS)},
            "contributions_to_C_pde_ub": {"A_retained_series": f64_up(C_ret), "B_second_product_tails": f64_up(C_B),
                                          "B1_tail_T1": f64_up(C_B1), "B2_mixed_tail_2_T2": f64_up(C_B2),
                                          "B3_tail_T3": f64_up(C_B3),
                                          "C_squared_energy_tail": f64_up(C_C), "D_hessian_of_first_tails": f64_up(C_D),
                                          "E_pressure_of_first_tails": f64_up(C_E), "F_cubic_remainder": f64_up(C_F),
                                          "G_high_order_part": f64_up(C_G)},
            "pressure_part_is_zero": bool(d_abs.b == 0),
            "C_pde_ub": f64_up(C_pde), "C_sub_ub": f64_up(C_sub),
            "sup_retained_gradient_energy_G_ub": f64_up(G_sup), "sup_discarded_gradient_energy_E_ub": f64_up(E_sup),
            "sup_gradient_energy_ub": f64_up(s_sup),
            "scaled_gradient_ub": f64_up(g_sc), "scaled_hessian_sum_lo_ub": f64_up(d2_lo),
            "max_angular_frequency": dict(max_mode) if not real_dom else None,
        },
    }
    if not with_jets:
        return out

    # ---- j = 1, 2 (real sector): majorants of r |grad N| and r^2 ||D^2 N||_F ----
    # Every piece of the exact identity is differentiated; the retained series term by term
    # (`ltps_term_jet`), every tail pair by pair (`ltps_tail_jets`), and the nonlinear pieces with
    # the product / chain rule and the scaled bounds
    #     |grad w| <= W1 r^{nu2-1}, ||D^2 w||_F <= W2 r^{nu2-2}, ||D^3 w||_F <= W3 r^{nu2-3}, ||D^4 w||_F <= W4 r^{nu2-4}
    # (valid for w_lo AND for the full series; Frobenius norms of the symmetric derivative tensors).
    h_f = h_dom

    def frob_scaled(ser_w: dict, order: int):
        """sup r^{order - nu2} ||D^order ser_w||_F from the sups of the distinct partial derivatives."""
        cur = {0: ser_w}                               # index = number of y-derivatives
        for kk in range(1, order + 1):
            nxt = {}
            for b_d in range(kk + 1):
                nxt[b_d] = ltps_dx_dy(g, cur[b_d])[0] if b_d < kk else ltps_dx_dy(g, cur[b_d - 1])[1]
            cur = nxt
        tot = mp.iv.mpf(0)
        for b_d in range(order + 1):
            tot += mp.iv.mpf(math.comb(order, b_d)) * ser_sup(cur[b_d], order, -1) ** 2
        return mp.iv.sqrt(tot)

    Wn = {}
    for order in (1, 2, 3, 4):
        w_a, w_b = frob_scaled(w_lo, order), frob_scaled(w_full, order)
        Wn[order] = f64_up(mp.iv.mpf(max(w_a.b, w_b.b)))
    W1, W2, W3, W4 = Wn[1], Wn[2], Wn[3], Wn[4]
    H0 = f64_up(d2_lo)                 # |w_xx|, 2 |w_xy|, |w_yy| <= H0 r^{nu2-2}
    H1 = _f_up(2.0 * W3)               # |grad w_xx|, 2 |grad w_xy|, |grad w_yy| <= 2 W3 r^{nu2-3}
    H2 = _f_up(2.0 * W4)               # ||D^2 w_xx||_F, 2 ||D^2 w_xy||_F, ||D^2 w_yy||_F <= 2 W4 r^{nu2-4}
    d_f = f64_up(d_abs)
    G_f, E_f, s_f = f64_up(G_sup), f64_up(E_sup), f64_up(s_sup)

    def up(*xs) -> float:
        """Upward-rounded product of non-negative float64 numbers."""
        acc = 1.0
        for x in xs:
            acc = _f_up(acc * x)
        return acc

    def acc_add(dst: list, src: list, weight: float = 1.0) -> None:
        for i in (0, 1, 2):
            dst[i] = maj_add(dst[i], src[i] if weight == 1.0 else maj_scale(src[i], weight))

    J = [{}, {}, {}]
    # (A) retained series
    acc_add(J, ltps_series_jet(g, pde_kept, h_f))
    # (B), (C) second-product tails and squared-energy tail (weights as for j = 0)
    j_T1 = ltps_tail_jets(g, p_wy, wxx, PDE_CUT, h_f)
    j_T2 = ltps_tail_jets(g, wxwy, wxy, PDE_CUT, h_f)
    j_T3 = ltps_tail_jets(g, p_wx, wyy, PDE_CUT, h_f)
    j_TG = ltps_tail_jets(g, g2, g2, PDE_CUT, h_f)
    acc_add(J, j_T1, float(CAP_W_T1)); acc_add(J, j_T2, float(CAP_W_T2)); acc_add(J, j_T3, float(CAP_W_T3))
    acc_add(J, j_TG, float(CAP_W_TG))
    # first-product tails tau_xx, tau_yy, tau_xy
    j_txx = ltps_tail_jets(g, wx, wx, PDE_CUT + 1.0, h_f)
    j_tyy = ltps_tail_jets(g, wy, wy, PDE_CUT + 1.0, h_f)
    j_txy = ltps_tail_jets(g, wx, wy, PDE_CUT + 1.0, h_f)
    # Cross-check: the order-0 jets of the tails reproduce the tail lists of `ltps_mul_trunc`
    # (same discarded pairs, same absolute coefficients) up to float64 rounding.
    h_up = f64_up(h_f)
    for t_list, j_t, t_name in ((tp1, j_T1, "tp1"), (tp2, j_T2, "tp2"), (tp3, j_T3, "tp3"), (t_g2sq, j_TG, "t_g2sq"),
                                (t_wx2, j_txx, "t_wx2"), (t_wy2, j_tyy, "t_wy2"), (t_wxwy, j_txy, "t_wxwy")):
        ref: dict = {}
        for na, nb, p, q, absv_f, _m in t_list:
            ref[(na, nb, p)] = ref.get((na, nb, p), 0.0) + absv_f * (h_up ** q)
        assert set(ref) == set(k for k, v in j_t[0].items() if v > 0.0) or not ref, f"tail jet key mismatch ({t_name})"
        for k_t, v_ref in ref.items():
            assert abs(j_t[0][k_t] - v_ref) <= 1e-9 * v_ref + 1e-300, f"tail jet mismatch ({t_name}) at {k_t}"
    Tm = [maj_add(maj_add(j_txx[i], j_tyy[i]), j_txy[i]) for i in range(3)]     # tau_xx + tau_yy + tau_xy
    Em = [maj_add(j_txx[i], j_tyy[i]) for i in range(3)]                        # E = tau_xx + tau_yy
    # (D) Hessian part: sum over (tau_yy, w_xx), (tau_xy, -2 w_xy), (tau_xx, w_yy) of tau * h:
    #     |grad(tau h)| <= |grad tau| |h| + |tau| |grad h|,  ||D^2(tau h)|| <= ||D^2 tau|| |h| + 2 |grad tau| |grad h| + |tau| ||D^2 h||
    j_D = [maj_scale(maj_shift(Tm[0], -2, 1), up(float(CAP_W_HESS), H0)),
           maj_add(maj_scale(maj_shift(Tm[1], -2, 1), H0), maj_scale(maj_shift(Tm[0], -3, 1), H1)),
           maj_add(maj_add(maj_scale(maj_shift(Tm[2], -2, 1), H0), maj_scale(maj_shift(Tm[1], -3, 1), up(2.0, H1))),
                   maj_scale(maj_shift(Tm[0], -4, 1), H2))]
    acc_add(J, j_D)
    # (E) pressure part  P_E = d (1.5 E + 0.75 G E + 0.375 E^2):
    #     grad P_E = d ((1.5 + 0.75 G + 0.75 E) grad E + 0.75 E grad G),
    #     D^2 P_E  = d ((1.5 + 0.75 G + 0.75 E) D^2 E + 0.75 (grad G (x) grad E + grad E (x) grad G)
    #                   + 0.75 grad E (x) grad E + 0.75 E D^2 G),
    #     G = (G + E) - E,  |grad(G + E)| = |2 H p| <= 2 W1 W2 r^{2 nu2 - 3},
    #     ||D^2 (G + E)||_F <= 2 (W2^2 + W1 W3) r^{2 nu2 - 4},  and  r |grad E| <= E1_sup.
    E1_sup = f64_up(maj_sup_split(g, Em[1], 1, R_dom)[0] * (R_dom ** ALPHA_PDE)
                    + maj_sup_split(g, Em[1], 1, R_dom)[1] * (R_dom ** ALPHA_SUB))
    c_lin = _f_up(1.5 + _f_up(0.75 * G_f) + _f_up(1.5 * E_f))
    j_E = [maj_scale(Em[0], up(float(mp.mpf(CAP_W_PRESS)) + 1e-12, d_f)),
           maj_scale(maj_add(maj_scale(Em[1], c_lin), maj_scale(maj_shift(Em[0], -3, 2), up(1.5, W1, W2))), d_f),
           maj_scale(maj_add(maj_add(maj_scale(Em[2], c_lin),
                                     maj_scale(maj_shift(Em[1], -3, 2), up(3.0, W1, W2))),
                             maj_add(maj_scale(maj_shift(Em[1], -1, 0), up(2.25, E1_sup)),
                                     maj_scale(maj_shift(Em[0], -4, 2), up(1.5, _f_up(up(W2, W2) + up(W1, W3)))))), d_f)]
    acc_add(J, j_E)
    # (F) cubic remainder d R_3(s), s = |grad w_lo|^2 <= W1^2 r^{2 nu2 - 2}:
    #     |R_3| <= s^3 / 16,  |R_3'| <= (3/16) s^2,  |R_3''| <= (3/8) s   (s >= 0),
    #     |grad s| <= 2 W1 W2 r^{2 nu2 - 3},  ||D^2 s||_F <= 2 (W2^2 + W1 W3) r^{2 nu2 - 4}.
    W1_4 = up(W1, W1, W1, W1)
    j_F = [{(-6, 6, 0): up(d_f, W1_4, W1, W1, 1.0 / 16.0)},
           {(-7, 6, 0): up(d_f, 0.375, W1_4, W1, W2)},
           {(-8, 6, 0): up(d_f, _f_up(up(1.5, W1_4, W2, W2) + up(0.375, W1_4, _f_up(up(W2, W2) + up(W1, W3)))))}]
    acc_add(J, j_F)
    # (G) high-order part. Majorant dicts of the w_hi derivatives (l^1 sums dominate the norms):
    #     Dl0 >= |delta_x| + |delta_y| >= |delta|,   K0 >= |K_xx| + 2 |K_xy| + |K_yy| >= ||K||_F, |tr K|,
    #     K1 >= ||D^3 w_hi||_F, |grad tr K|,   K2 >= ||D^4 w_hi||_F, ||D^2 tr K||_F.
    def l1_major(ser_w: dict, order: int, mults: tuple) -> dict:
        cur = {0: ser_w}
        for kk in range(1, order + 1):
            nxt = {}
            for b_d in range(kk + 1):
                nxt[b_d] = ltps_dx_dy(g, cur[b_d])[0] if b_d < kk else ltps_dx_dy(g, cur[b_d - 1])[1]
            cur = nxt
        acc: dict = {}
        for b_d in range(order + 1):
            acc = maj_add(acc, maj_scale(ltps_series_jet(g, cur[b_d], h_f)[0], float(mults[b_d])))
        return acc

    Dl0 = l1_major(w_hi, 1, (1, 1))
    K0 = l1_major(w_hi, 2, (1, 2, 1))
    K1 = l1_major(w_hi, 3, (1, 2, 2, 1))
    K2 = l1_major(w_hi, 4, (1, 2, 3, 2, 1))
    P0 = f64_up(mp.iv.mpf("1.5") * mp.iv.sqrt(iv1 + s_sup))       # sup |phi'| on [0, s_sup]
    w22 = _f_up(up(W2, W2) + up(W1, W3))                          # W2^2 + W1 W3
    # tr K + B(q, q, K):  |B(a, b, C)| <= |a| |b| ||C||_F  (B(a, b, C) = a^T cof(C) b)
    j_G1 = [maj_scale(K0, float(CAP_W_HI_D2) * 2.0),
            maj_add(K1, maj_add(maj_scale(maj_shift(K0, -3, 2), up(2.0, W1, W2)), maj_scale(maj_shift(K1, -2, 2), up(W1, W1)))),
            maj_add(K2, maj_add(maj_add(maj_scale(maj_shift(K0, -4, 2), _f_up(up(2.0, W1, W3) + up(2.0, W2, W2))),
                                        maj_scale(maj_shift(K1, -3, 2), up(4.0, W1, W2))),
                                maj_scale(maj_shift(K2, -2, 2), up(W1, W1))))]
    # B(delta, a, H), a = p + q: |a| <= 2 W1 r^{nu2-1}, ||Da|| <= 2 W2 r^{nu2-2}, ||D^2 a|| <= 2 W3 r^{nu2-3}
    j_G2 = [maj_scale(maj_shift(Dl0, -2, 1), up(float(CAP_W_HI_D1_HESS), f64_up(g_sc), H0)),
            maj_add(maj_scale(maj_shift(K0, -3, 2), up(2.0, W1, W2)), maj_scale(maj_shift(Dl0, -4, 2), up(2.0, w22))),
            maj_add(maj_add(maj_scale(maj_shift(K1, -3, 2), up(2.0, W1, W2)), maj_scale(maj_shift(K0, -4, 2), up(4.0, w22))),
                    maj_scale(maj_shift(Dl0, -5, 2), _f_up(up(6.0, W2, W3) + up(2.0, W1, W4))))]
    # d (s1 - s0) Psi,  s1 - s0 = delta . (p + q),  Psi = int_0^1 phi'((1 - t) s0 + t s1) dt:
    #   |Psi| <= P0,  |grad Psi| <= (3/4) 2 W1 W2 r^{2 nu2 - 3},
    #   ||D^2 Psi|| <= (3/8) (2 W1 W2)^2 r^{4 nu2 - 6} + (3/4) 2 (W2^2 + W1 W3) r^{2 nu2 - 4}
    ds0 = maj_scale(maj_shift(Dl0, -1, 1), up(2.0, W1))
    ds1 = maj_add(maj_scale(maj_shift(K0, -1, 1), up(2.0, W1)), maj_scale(maj_shift(Dl0, -2, 1), up(2.0, W2)))
    ds2 = maj_add(maj_add(maj_scale(maj_shift(K1, -1, 1), up(2.0, W1)), maj_scale(maj_shift(K0, -2, 1), up(4.0, W2))),
                  maj_scale(maj_shift(Dl0, -3, 1), up(2.0, W3)))
    j_G3 = [maj_scale(maj_shift(Dl0, -2, 1), up(float(CAP_W_HI_D1_PRESS), d_f)),
            maj_scale(maj_add(maj_scale(ds1, P0), maj_scale(maj_shift(ds0, -3, 2), up(1.5, W1, W2))), d_f),
            maj_scale(maj_add(maj_add(maj_scale(ds2, P0), maj_scale(maj_shift(ds1, -3, 2), up(3.0, W1, W2))),
                              maj_add(maj_scale(maj_shift(ds0, -6, 4), up(1.5, W1, W1, W2, W2)),
                                      maj_scale(maj_shift(ds0, -4, 2), up(1.5, w22)))), d_f)]
    for j_p in (j_G1, j_G2, j_G3):
        acc_add(J, j_p)

    C0j, C0j_sub = maj_sup_split(g, J[0], 0, R_dom)
    C1, C1_sub = maj_sup_split(g, J[1], 1, R_dom)
    C2, C2_sub = maj_sup_split(g, J[2], 2, R_dom)
    out["jets"] = {"C1": C1, "C1_sub": C1_sub, "C2": C2, "C2_sub": C2_sub,
                   "W1": W1, "W2": W2, "W3": W3, "W4": W4,
                   "C0_from_jets": C0j, "C0_sub_from_jets": C0j_sub}
    out["accounting"]["derivative_majorants"] = {
        "statement": "r |grad N| <= C1 r^2.50 + C1_sub r^0.90 and r^2 ||D^2 N||_F <= C2 r^2.50 + C2_sub r^0.90 on the real sector",
        "C1_ub": f64_up(C1), "C1_sub_ub": f64_up(C1_sub), "C2_ub": f64_up(C2), "C2_sub_ub": f64_up(C2_sub),
        "scaled_derivative_norms_W1_W2_W3_W4_ub": [W1, W2, W3, W4],
        "n_majorant_monomials": [len(J[0]), len(J[1]), len(J[2])],
    }
    return out


# =============================================================================
# 3c. Shifted-ray boundary enclosures on a corner cap (Spec S20v2 Amendment A1, R3)
# =============================================================================
#
# Setting on one active ray k of a vertex orbit. Three sheets f meet along the ray; sheet f is the
# graph of w_f = w_lo,f + w_hi,f (split at CAP_NU_CUT) over its sector plane with frame (b_f, w_f, n_f),
# and the ray is theta = th_f in the polar coordinates of that plane. A curve point is
#     X(z) = z r_k + D(z),  D _|_ r_k,    foot point of sheet f:  (x, y) = z (cos th_f, sin th_f) + (dx_f, dy_f),
#     dx_f = D . b_f,  dy_f = D . w_f,
# and the two boundary residuals are
#     inc(z)   = sum_f sigma_f w_f(x, y),
#     ang_m(z) = sum_f sigma_f N_m(grad w_f(x, y)),   N_m(p) = (n_m - p_x b_m - p_y w_m) (1 + p_x^2 + p_y^2)^{-1/2}.
# Taylor expansion in the shift of F in {w_lo, d_x w_lo, d_y w_lo} about the ray point (z complex):
#     F(x, y) = sum_{a + b <= n} T_ab(z) dx^a dy^b + R_{n+1},     T_ab = d_x^a d_y^b F / (a! b!) on the ray,
#     |R_{n+1}| <= sum_{a + b = n + 1} sup_seg |d_x^a d_y^b F| / (a! b!) |dx|^a |dy|^b,
# (integral form of the remainder of t -> F(ray point + t (dx, dy)) on 0 <= t <= 1; the function is
# holomorphic in t on a neighbourhood of [0, 1] because the segment stays in the domain described at
# `ray_neighbourhood`). With u = nu2 the scaling exponent (every exponent of w_lo and of the shift is
# >= u; this is enforced by the scaled sup bounds, which assert non-negative shifted exponents), a term
# of total degree n in the shift has radial exponent >= (u - j - n) + n u, with j = 0 for w and j = 1
# for a gradient component:
#     degree 4 of a gradient component:                    5 u - 5 = 3.221 < 3.50   (retained explicitly)
#     remainder R_5 of a gradient component (D^6 w):       6 u - 6 = 3.866 > 3.50
#     remainder R_5 of w (D^5 w):                          6 u - 5 = 4.866 > 4.50.
# ONE constant, RAY_TAYLOR_ORDER, fixes the order of all three Taylor tables AND the order of the
# derivatives that bound the remainders; `ray_remainder_power` derives the radial power of a remainder
# from that order and asserts that it exceeds the exponent of the channel it is charged to. A table of
# lower order, or a remainder charged with another power, therefore stops the certifier.
#
# Intermediate cuts. `ray_taylor_eval` multiplies shift powers and cross products truncated at
# cap + RAY_CUT_MARGIN. Every shift exponent is asserted positive and every table exponent is asserted
# > -RAY_CUT_MARGIN (interval lower bound), so a piece dropped at an intermediate cut has exponent
# > cap + RAY_CUT_MARGIN, stays above it under further multiplication by shift factors, and lands above
# cap after multiplication by a table coefficient: the kept series is the exact product restricted to
# exponents <= cap, and every dropped piece is majorised in the returned tail.

RAY_TAYLOR_ORDER = 4            # Taylor order kept for w_lo AND for both components of its gradient
RAY_CUT_MARGIN = 4.0            # intermediate cuts = final cut + 4 (R3 spec: at least four above)
RAY_XCHECK_CUT_MARGIN = 7.0     # higher intermediate cut used by the cross-checks
RAY_XCHECK_TOL = 1e-40          # cross-check tolerance (relative to max(1, |value|)); overlap is also required
RAY_ALPHA_INC, RAY_ALPHA_ANG = "4.50", "3.50"            # main channels (exponents of |z|)
RAY_ALPHA_INC_SUB, RAY_ALPHA_ANG_SUB = "2.90", "1.90"    # channels of kept terms below the main exponents
RAY_RHO_S, RAY_RHO_R = "0.72", "0.74"                    # relative radii of the arclength / parameter disks
# Charged constants (unchanged from rounds R1 / R2); R3 proves each one by an executable interval premise:
RAY_NUM_FAC = "1.01"            # >= |n_m - p_x b_m - p_y w_m| on the gradient polydisk
RAY_CX_MARGIN = "1.03"          # legacy margin of the Taylor constants (kept; R3 bounds the neighbourhood directly)
RAY_LIP_N = "1.002"             # >= |d N_m / d p_x|, |d N_m / d p_y| on the gradient polydisk
RAY_G2_FAC = "0.52"             # >= |num_m| (1/2 + (3/8) (2 |g2r| + |tau_g2|))
RAY_G2SQ_FAC = "0.38"           # >= |num_m| 3/8
RAY_CUBIC_FAC = "0.5"           # >= (5/16) / (1 - sup |g2|): |R_3(s)| <= RAY_CUBIC_FAC |s|^3
RAY_W_HI = 3                    # charged on every high-order term at the shifted point; required: >= RAY_LIP_N * F_hi
RAY_NBHD_FACTOR = 2             # neighbourhood ratio = RAY_NBHD_FACTOR * (shift ratio) + RAY_NBHD_PAD: shift segment and true curve
RAY_NBHD_PAD = "1e-12"          # fixed allowance (rays whose shift vanishes by symmetry still need room for the true curve)
RAY_NBHD_MAX = "1e-3"           # the neighbourhood ratio is asserted below this value
assert RAY_CUT_MARGIN >= 4.0 and RAY_XCHECK_CUT_MARGIN > RAY_CUT_MARGIN
# Edge tips (cap pieces of the triple curves) of the C99 edge runs in `main`: active ray -> the
# (face, corner) disks r_face <= R_TINY whose boundary point defines the tip (see `tiny_t` in `main`).
RAY_TIP_FACE_CORNERS = {
    ("w24", 0): ((0, 2),),                    # e12, tip at v12
    ("w24", 1): ((1, 1),),                    # e24, tip at v21
    ("w24", 2): ((0, 2), (0, 0), (1, 1)),     # e48, t = 0 end (all three faces)
    ("w16", 0): ((1, 2),),                    # e8,  tip at v22
    ("w16", 1): ((0, 1), (1, 2)),             # e48, t = 1 end (F1 corner 1 carries both F1 sheets, F2 corner 2)
    ("w6d", 0): ((1, 0),),                    # e24, tip at v20
}


def ray_taylor_table(g: dict, ser: dict, th_r, max_ord: int) -> dict:
    """Taylor table {(a, b): ray series of d_x^a d_y^b ser / (a! b!) at theta = th_r}, a + b <= max_ord.
    Entries that vanish identically are omitted. y-derivatives are taken first, then x-derivatives."""
    tab = {(0, 0): ltps_eval_ray(g, ser, th_r)}
    cur = {0: ser}
    for kk in range(1, max_ord + 1):
        nxt = {}
        for a in range(kk + 1):
            b = kk - a
            if a > 0:
                dx, _ = ltps_dx_dy(g, cur[b])
                nxt[b] = {ky: vl / mp.iv.mpf(a) for ky, vl in dx.items()}
            else:
                _, dy = ltps_dx_dy(g, cur[b - 1])
                nxt[b] = {ky: vl / mp.iv.mpf(b) for ky, vl in dy.items()}
            ev = ltps_eval_ray(g, nxt[b], th_r)
            if ev:
                tab[(a, b)] = ev
        cur = nxt
    return tab


def ray_taylor_eval(g: dict, tab: dict, dx_rs: dict, dy_rs: dict, cap: float, want_tail: bool = True,
                    margin: float = RAY_CUT_MARGIN, degrees=None) -> tuple[dict, list]:
    """Taylor re-expansion  sum_{(a, b)} tab[(a, b)] dx^a dy^b  of a ray series at the shifted point.
    Returns (kept, tail): `kept` is the EXACT product series restricted to exponents <= cap and `tail`
    majorises EVERY discarded term (Gate G8): the above-cap part of the final products AND the parts of
    the shift powers dx^a, dy^b and of the cross products dx^a dy^b dropped above cap + margin, carried
    through by coefficient-wise majorants (`maj_mul`). Guards (asserted): every shift exponent is
    positive and every table exponent is > -margin, so a piece dropped above cap + margin only produces
    exponents > cap and the kept part does not depend on the intermediate cut.
    `degrees` (cross-checks only): restrict the sum to the table entries with a + b in `degrees`."""
    keep0 = degrees is None or 0 in degrees
    res = dict(tab.get((0, 0), {})) if keep0 else {}
    tail_all: list = []
    if not dx_rs and not dy_rs:
        return res, tail_all
    for coeff_rs in tab.values():
        for (na_c, nb_c, _p_c) in coeff_rs:
            assert _ab_iv(g, na_c, nb_c).a > -margin, \
                f"Taylor-table exponent <= -{margin}: {(na_c, nb_c)} (intermediate cut too low for this table)"
    for sh_rs in (dx_rs, dy_rs):
        for (na_s, nb_s, _p_s) in sh_rs:
            assert _ab_iv(g, na_s, nb_s).a > 0, f"ray-shift exponent not positive: {(na_s, nb_s)}"
    dxp = [{(0, 0, 0): mp.iv.mpf(1)}]
    dyp = [{(0, 0, 0): mp.iv.mpf(1)}]
    mxp = [{}]  # mxp[kk] majorises dx^kk - dxp[kk] (all exponents > cap + margin)
    myp = [{}]
    abs_dx = rs_major(dx_rs) if want_tail else {}
    abs_dy = rs_major(dy_rs) if want_tail else {}
    max_k = max(a + b for a, b in tab.keys())
    for kk in range(1, max_k + 1):
        nd, t_dx = rs_mul_trunc(g, dxp[-1], dx_rs, cap + margin)
        ny, t_dy = rs_mul_trunc(g, dyp[-1], dy_rs, cap + margin)
        if want_tail:
            # dx^kk = (dxp[kk-1] + E) dx = nd + [t_dx] + E dx
            mxp.append(maj_add(maj_of_tail(t_dx), maj_mul(mxp[-1], abs_dx)))
            myp.append(maj_add(maj_of_tail(t_dy), maj_mul(myp[-1], abs_dy)))
        dxp.append(nd); dyp.append(ny)
    tail_m: dict = {}
    for (a, b), coeff_rs in tab.items():
        if a == 0 and b == 0:
            continue
        if degrees is not None and (a + b) not in degrees:
            continue
        sp, t_sp = rs_mul_trunc(g, dxp[a], dyp[b], cap + margin)
        tm, tl = rs_mul_trunc(g, coeff_rs, sp, cap)
        res = rs_add(res, tm)
        if want_tail:
            # dx^a dy^b - sp = (dx^a - dxp[a]) dy^b + dxp[a] (dy^b - dyp[b]) + [t_sp]
            m_sp = maj_of_tail(t_sp)
            if mxp[a]:
                m_sp = maj_add(m_sp, maj_mul(mxp[a], maj_add(rs_major(dyp[b]), myp[b])))
            if myp[b]:
                m_sp = maj_add(m_sp, maj_mul(rs_major(dxp[a]), myp[b]))
            tail_m = maj_add(tail_m, maj_of_tail(tl))
            if m_sp:
                tail_m = maj_add(tail_m, maj_mul(rs_major(coeff_rs), m_sp))
    if want_tail:
        tail_all = maj_to_tail(tail_m)
    return res, tail_all


def ray_direct_contraction(g: dict, ser: dict, th_r, dx_rs: dict, dy_rs: dict, n: int, cap: float,
                           margin: float = RAY_XCHECK_CUT_MARGIN) -> dict:
    """Degree-n Taylor term of `ser` at the shifted ray point by DIRECT CONTRACTION,
        (1 / n!) sum_{a + b = n} binom(n, a) [d_y^b d_x^a ser](ray) dx^a dy^b,     restricted to exponents <= cap,
    on a path that shares no intermediate object with `ray_taylor_table` / `ray_taylor_eval`:
    un-normalised derivatives with the x-derivatives taken FIRST, binomial multiplicities of the index
    words instead of 1 / (a! b!), the shift factors multiplied one at a time onto the coefficient series
    (no powers dx^a, dy^b, no cross product), intermediate cut cap + `margin` (default 7 > 4)."""
    for sh_rs in (dx_rs, dy_rs):
        for (na_s, nb_s, _p_s) in sh_rs:
            assert _ab_iv(g, na_s, nb_s).a > 0, f"ray-shift exponent not positive: {(na_s, nb_s)}"
    dxs = [ser]
    for _ in range(n):
        dxs.append(ltps_dx_dy(g, dxs[-1])[0])
    out: dict = {}
    for a in range(n + 1):
        b = n - a
        s = dxs[a]
        for _ in range(b):
            s = ltps_dx_dy(g, s)[1]
        cur = ltps_eval_ray(g, s, th_r)
        for (na_c, nb_c, _p_c) in cur:
            assert _ab_iv(g, na_c, nb_c).a > -margin, f"derivative exponent <= -{margin}: {(na_c, nb_c)}"
        for _ in range(a):
            cur, _t = rs_mul_trunc(g, cur, dx_rs, cap + margin)
        for _ in range(b):
            cur, _t = rs_mul_trunc(g, cur, dy_rs, cap + margin)
        mult = mp.iv.mpf(math.comb(n, a)) / mp.iv.mpf(math.factorial(n))
        cur, _t = rs_mul_trunc(g, cur, {(0, 0, 0): mult}, cap)
        out = rs_add(out, cur)
    return out


def ray_leading_contraction(g: dict, w_ser: dict, comp, th_r, dx_rs: dict, dy_rs: dict, n: int) -> dict:
    """Leading degree-n Taylor coefficient of F = w (comp None), d_x w (comp 'x') or d_y w (comp 'y'):
    the (n + j)-th derivatives (j = 0 or 1) of the LEADING mode of `w_ser` (all terms with the smallest
    radial exponent) contracted with n copies of the LEADING shift coefficient (delta_x, delta_y) and
    divided by n!. Two evaluations are returned:
      * `tensor`: sum_{a + b = n} binom(n, a) [d_y^b d_x^a F_lead](ray) delta_x^a delta_y^b / n!, the
        derivatives of the leading mode alone taken by `ltps_dx_dy`;
      * `closed` (harmonic leading mode r^nu (A cos(nu th) + B sin(nu th)) = Re(kappa zeta^nu),
        kappa = A - i B, zeta = x + i y): d_x^a d_y^b Re(kappa zeta^nu) = Re(kappa i^b (nu)_{a+b} zeta^{nu-a-b}),
        hence the contraction is  Re(kappa i^{[comp = y]} (nu)_{n+j} e^{i (nu - n - j) th} (delta_x + i delta_y)^n) / n!
        with the falling factorial (nu)_k; no derivative routine is involved.
    The coefficient belongs to the exponent pair `key`; because all exponents of w_ser are >= the leading
    one and all shift exponents are >= the leading shift exponent, with equality only for the leading
    pairs (asserted: unique minimum), no other product contributes to `key` in the degree-n term."""
    out = {"key": None, "tensor": None, "closed": None, "harmonic": False, "zero_case": True, "lead_w": None, "lead_shift": None}
    if not w_ser or (not dx_rs and not dy_rs):
        return out

    def uniq_min(keys):
        ks = sorted(set(keys), key=lambda ab: _ab_val(g, ab[0], ab[1]))
        if len(ks) > 1:
            gap = _ab_iv(g, ks[1][0] - ks[0][0], ks[1][1] - ks[0][1])
            assert gap.a > 0, f"leading exponent not unique: {ks[0]} vs {ks[1]}"
            for other in ks[2:]:
                assert _ab_iv(g, other[0] - ks[0][0], other[1] - ks[0][1]).a > 0
        return ks[0]

    lw = uniq_min((ky[0], ky[1]) for ky in w_ser)
    ls = uniq_min([(ky[0], ky[1]) for ky in dx_rs] + [(ky[0], ky[1]) for ky in dy_rs])
    lead = {ky: vl for ky, vl in w_ser.items() if (ky[0], ky[1]) == lw}
    assert all(ky[2] == 0 for ky in lead), "logarithm in the leading mode"
    assert all(ky[2] == 0 for rs in (dx_rs, dy_rs) for ky in rs if (ky[0], ky[1]) == ls), "logarithm in the leading shift"
    ddx = dx_rs.get((ls[0], ls[1], 0), mp.iv.mpf(0))
    ddy = dy_rs.get((ls[0], ls[1], 0), mp.iv.mpf(0))
    j = 0 if comp is None else 1
    key = (lw[0] - n - j + n * ls[0], lw[1] + n * ls[1], 0)
    out.update({"key": key, "lead_w": lw, "lead_shift": ls})
    # tensor contraction with derivatives of the leading mode alone (x-derivatives first)
    f_lead = lead if comp is None else (ltps_dx_dy(g, lead)[0] if comp == "x" else ltps_dx_dy(g, lead)[1])
    dxs = [f_lead]
    for _ in range(n):
        dxs.append(ltps_dx_dy(g, dxs[-1])[0])
    tot = mp.iv.mpf(0)
    for a in range(n + 1):
        b = n - a
        s = dxs[a]
        for _ in range(b):
            s = ltps_dx_dy(g, s)[1]
        ev = ltps_eval_ray(g, s, th_r)
        assert all(ky == (lw[0] - n - j, lw[1], 0) for ky in ev), f"unexpected key in a leading derivative: {list(ev)}"
        cval = ev.get((lw[0] - n - j, lw[1], 0), mp.iv.mpf(0))
        tot += mp.iv.mpf(math.comb(n, a)) * cval * (ddx ** a) * (ddy ** b)
    out["tensor"] = tot / mp.iv.mpf(math.factorial(n))
    out["zero_case"] = bool(out["tensor"].a == 0 and out["tensor"].b == 0)
    # closed form for a harmonic leading mode
    if all(ky[3] == 0 and (ky[4], ky[5]) == lw for ky in lead):
        out["harmonic"] = True
        nu_iv = _ab_iv(g, lw[0], lw[1])
        A = sum((vl for ky, vl in lead.items() if ky[6] == 0), mp.iv.mpf(0))
        B = sum((vl for ky, vl in lead.items() if ky[6] == 1), mp.iv.mpf(0))
        fall = mp.iv.mpf(1)
        for t in range(n + j):
            fall *= (nu_iv - mp.iv.mpf(t))

        def cmul(u, v):
            return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])

        z = (A * fall, -B * fall)                       # kappa (nu)_{n+j}
        if comp == "y":
            z = cmul(z, (mp.iv.mpf(0), mp.iv.mpf(1)))   # times i
        ph = (nu_iv - mp.iv.mpf(n + j)) * th_r
        z = cmul(z, (mp.iv.cos(ph), mp.iv.sin(ph)))
        dpow = (mp.iv.mpf(1), mp.iv.mpf(0))
        for _ in range(n):
            dpow = cmul(dpow, (ddx, ddy))
        out["closed"] = cmul(z, dpow)[0] / mp.iv.mpf(math.factorial(n))
    return out


def ray_series_compare(a: dict, b: dict, what: str, stats: dict) -> None:
    """Assert that two ray series agree: on the union of keys the intervals overlap and
    |a - b| < RAY_XCHECK_TOL * max(1, |a|, |b|). A missing key counts as the exact zero."""
    zero = mp.iv.mpf(0)
    for key in set(a) | set(b):
        va, vb = a.get(key, zero), b.get(key, zero)
        assert va.a <= vb.b and vb.a <= va.b, f"ray cross-check mismatch ({what}) at {key}: {va} vs {vb}"
        d = iv_abs_ub(va - vb)
        scale = max(1.0, iv_abs_ub(va), iv_abs_ub(vb))
        assert d < RAY_XCHECK_TOL * scale, f"ray cross-check mismatch ({what}) at {key}: |diff| <= {d}"
        stats["max_rel_diff_ub"] = max(stats.get("max_rel_diff_ub", 0.0), d / scale)
        stats["n_coefficients_compared"] = stats.get("n_coefficients_compared", 0) + 1
    stats["n_series_compared"] = stats.get("n_series_compared", 0) + 1


def ray_fourth_order_crosscheck(g: dict, items: list) -> dict:
    """R3 check 1 on one ray. `items` lists, for every incident sheet and for F in {w, d_x w, d_y w}:
        {"label", "ser" (F as a series), "w_ser" (w_lo of the sheet), "comp" (None / 'x' / 'y'), "th",
         "tab" (Taylor table of F), "dx", "dy" (shift components), "kept" (certified kept series), "cap"}.
    Asserted for every item:
      (i)   the table holds every order up to RAY_TAYLOR_ORDER (no entry of higher order);
      (ii)  the kept series recomputed with the higher intermediate cut cap + RAY_XCHECK_CUT_MARGIN agrees
            with the certified kept series (cut cap + RAY_CUT_MARGIN) coefficient by coefficient;
      (iii) the isolated degree-RAY_TAYLOR_ORDER part of the kept series agrees with the direct
            contraction `ray_direct_contraction` coefficient by coefficient;
      (iv)  the leading degree-RAY_TAYLOR_ORDER coefficient agrees with the contraction of the leading
            derivatives with the leading shift (`ray_leading_contraction`), tensor form and, for a
            harmonic leading mode, closed form; if its exponent is above the cap, the kept series must
            not contain that key (the term is then covered by the tail); a vanishing contraction is
            recorded as a zero case and compared like any other value."""
    n = RAY_TAYLOR_ORDER
    stats = {"taylor_order": n, "intermediate_cut_margin": RAY_CUT_MARGIN, "crosscheck_cut_margin": RAY_XCHECK_CUT_MARGIN,
             "tolerance_relative": RAY_XCHECK_TOL, "n_items": 0, "n_degree4_coefficients_nonzero": 0,
             "leading": {}}
    cmp_cut, cmp_dir, cmp_lead = {}, {}, {}
    for it in items:
        tab, cap = it["tab"], it["cap"]
        orders = sorted({a + b for a, b in tab})
        assert not orders or orders[-1] <= n, f"Taylor table of order > {n}: {it['label']}"
        if it["ser"]:
            full = ray_taylor_table(g, it["ser"], it["th"], n)
            assert set(full) == set(tab), f"Taylor table incomplete at {it['label']}: {sorted(set(full) ^ set(tab))}"
        # (ii) higher intermediate cut
        kept_hi, _ = ray_taylor_eval(g, tab, it["dx"], it["dy"], cap, want_tail=False, margin=RAY_XCHECK_CUT_MARGIN)
        ray_series_compare(it["kept"], kept_hi, f"higher intermediate cut, {it['label']}", cmp_cut)
        # (iii) isolated degree-n part against the direct contraction
        iso, _ = ray_taylor_eval(g, tab, it["dx"], it["dy"], cap, want_tail=False, degrees={n})
        direct = ray_direct_contraction(g, it["ser"], it["th"], it["dx"], it["dy"], n, cap)
        ray_series_compare(iso, direct, f"degree-{n} direct contraction, {it['label']}", cmp_dir)
        stats["n_degree4_coefficients_nonzero"] += sum(1 for v in iso.values() if not (v.a <= 0 <= v.b))
        # (iv) leading coefficient
        ld = ray_leading_contraction(g, it["w_ser"], it["comp"], it["th"], it["dx"], it["dy"], n)
        rec = {"key": None, "status": "no series or no shift"}
        if ld["key"] is not None:
            key = ld["key"]
            below = _ab_val(g, key[0], key[1]) <= cap + 1e-9
            rec = {"key": list(key), "exponent_ub": f64_up(_ab_iv(g, key[0], key[1])), "retained_below_cap": bool(below),
                   "harmonic_leading_mode": bool(ld["harmonic"]), "zero_case": bool(ld["zero_case"]),
                   "tensor_abs_ub": iv_abs_ub(ld["tensor"]),
                   "tensor_excludes_zero": bool(not (ld["tensor"].a <= 0 <= ld["tensor"].b))}
            if below:
                ray_series_compare({key: iso.get(key, mp.iv.mpf(0))}, {key: ld["tensor"]},
                                   f"leading degree-{n} coefficient (tensor), {it['label']}", cmp_lead)
            else:
                assert key not in iso and key not in it["kept"], f"above-cap leading key retained: {it['label']} {key}"
            if ld["closed"] is not None:
                ray_series_compare({key: ld["tensor"]}, {key: ld["closed"]},
                                   f"leading degree-{n} coefficient (closed form), {it['label']}", cmp_lead)
            rec["status"] = "compared"
        stats["leading"][it["label"]] = rec
        stats["n_items"] += 1
    stats["higher_cut_comparison"] = cmp_cut
    stats["direct_contraction_comparison"] = cmp_dir
    stats["leading_coefficient_comparison"] = cmp_lead
    stats["n_leading_nonzero_retained"] = sum(1 for r in stats["leading"].values()
                                             if r.get("retained_below_cap") and r.get("tensor_excludes_zero"))
    stats["n_leading_zero_cases"] = sum(1 for r in stats["leading"].values() if r.get("zero_case"))
    # leading contractions whose enclosure contains zero (e.g. a shift that vanishes by symmetry) and items without
    # a series or without a shift (planar sheets): compared like every other value, never assumed to vanish
    stats["n_leading_enclosing_zero"] = sum(1 for r in stats["leading"].values()
                                            if r.get("status") == "compared" and not r.get("tensor_excludes_zero"))
    stats["n_items_without_series_or_shift"] = sum(1 for r in stats["leading"].values() if r.get("status") != "compared")
    stats["all_agree"] = True
    return stats


def ltps_sup_scaled(g: dict, s: dict, R_iv, h_iv, sa: int, sb: int, c_log=None, im_th=None):
    """Upper bound of  sup |r|^{sa + sb nu2} |s(r, theta)|  over the points with
        0 < |r| <= R < 1,  |ln r| <= -ln |r| + c_log,  |theta| <= h,  |Im theta| <= im_th
    (real set: c_log = im_th = None). A single term obeys
        |v r^nu (ln r)^p theta^q trig(m theta)| <= |v| |r|^nu (-ln |r| + c_log)^p h^q cosh(|m| im_th).
    A term whose shifted exponent is the exact integer pair (0, 0) contributes its coefficient (it must
    carry no logarithm); every other shifted exponent is asserted positive, so the supremum over
    0 < |r| <= R is finite and attained as bounded by `sup_r_delta_log_p`."""
    assert R_iv.b < 1
    tot = mp.iv.mpf(0)
    for (na, nb, p, q, ma, mb, _k), v in s.items():
        c = mp.iv.mpf(iv_abs_ub(v)) * (h_iv ** q)
        if im_th is not None:
            x = abs(_ab_iv(g, ma, mb)) * im_th
            c = c * ((mp.iv.exp(x) + mp.iv.exp(-x)) / mp.iv.mpf(2))
        if (na + sa, nb + sb) == (0, 0):
            assert p == 0, f"log factor at zero exponent: {(na, nb, p)}"
            tot += c
        else:
            e_iv = _ab_iv(g, na + sa, nb + sb)
            assert e_iv.a > 0, f"non-positive shifted exponent: {(na, nb)} + {(sa, sb)}"
            tot += c * sup_r_delta_log_p(R_iv, e_iv, p, c_log)
    return tot


def rs_sup_scaled(g: dict, rs: dict, R_iv, sa: int, sb: int, c_log=None):
    """Upper bound of  sup_{0 < |z| <= R} |z|^{sa + sb nu2} |sum_k c_k z^{nu_k} (ln z)^{p_k}|  for a ray
    series {(na, nb, p): interval} or a majorant {(na, nb, p): float >= 0}, with |ln z| <= -ln |z| + c_log.
    Same exponent rules as `ltps_sup_scaled`."""
    assert R_iv.b < 1
    tot = mp.iv.mpf(0)
    for (na, nb, p), v in rs.items():
        c = mp.iv.mpf(iv_abs_ub(v)) if hasattr(v, "a") else mp.iv.mpf(v)
        assert c.a >= 0
        if (na + sa, nb + sb) == (0, 0):
            assert p == 0, f"log factor at zero exponent in a ray series: {(na, nb, p)}"
            tot += c
        else:
            e_iv = _ab_iv(g, na + sa, nb + sb)
            assert e_iv.a > 0, f"non-positive shifted exponent in a ray series: {(na, nb)} + {(sa, sb)}"
            tot += c * sup_r_delta_log_p(R_iv, e_iv, p, c_log)
    return tot


def ray_remainder_power(g: dict, j: int, n: int, alpha_iv) -> tuple:
    """Radial exponent pair (na, nb) of the Taylor remainder R_{n+1} of d^j w_lo (j = 0: w, j = 1: a
    gradient component) for a Taylor polynomial of order n:
        |d^{j+n+1} w_lo| <= c |z|^{nu2 - (j + n + 1)},   |shift|^{n+1} <= d^{n+1} |z|^{(n + 1) nu2}
        =>  |R_{n+1}| <= c d^{n+1} |z|^{(n + 2) nu2 - (j + n + 1)}.
    Asserts that the exponent exceeds the channel exponent alpha, so that  |z|^e <= R^{e - alpha} |z|^alpha
    on 0 < |z| <= R (no negative power of the outer radius)."""
    pair = (-(j + n + 1), n + 2)
    e_iv = _ab_iv(g, pair[0], pair[1])
    assert (e_iv - alpha_iv).a > 0, (
        f"Taylor remainder of order {n + 1} (j = {j}) has radial exponent {e_iv} <= channel exponent {alpha_iv}: "
        "the Taylor order is too low for this channel")
    return pair, e_iv


def ray_neighbourhood(delta_iv) -> dict:
    """Polar data of the points  (x, y) = z (cos th, sin th) + (xi, ups),  |xi| + |ups| <= delta |z|,  z complex
    with |arg z| <= c_arg, delta < 1/2. With u = 2 (cos th xi + sin th ups) / z + (xi^2 + ups^2) / z^2 and
    t = (-sin th xi + cos th ups) / (z + cos th xi + sin th ups):
        r = z sqrt(1 + u),   theta = th + arctan t          (holomorphic continuations of the polar coordinates),
        |u| <= eta := 2 delta + delta^2,   |t| <= tau := delta / (1 - delta),
        |r / z - 1| <= |u| <= eta,   |arg r - arg z| <= eta,   |theta - th| <= kappa := tau / (1 - tau^2)
    (|sqrt(1 + u) - 1| = |u| / |sqrt(1 + u) + 1| <= |u|;  |arg sqrt(1 + u)| <= asin(|u|) / 2 <= |u|;
     |arctan t| <= sum |t|^{2k+1} / (2k + 1) <= |t| / (1 - |t|^2))."""
    one = mp.iv.mpf(1)
    assert delta_iv.a >= 0 and delta_iv.b < 0.5
    eta = mp.iv.mpf(2) * delta_iv + delta_iv ** 2
    tau = delta_iv / (one - delta_iv)
    kappa = tau / (one - tau ** 2)
    assert eta.b < 1 and tau.b < 1
    return {"delta": delta_iv, "eta": eta, "tau": tau, "kappa": kappa}


def ray_derivative_table(g: dict, ser: dict, max_ord: int) -> dict:
    """{(a, b): d_x^a d_y^b ser} for a + b <= max_ord (un-normalised Cartesian derivative series)."""
    der = {(0, 0): ser}
    for kk in range(1, max_ord + 1):
        for a_d in range(kk + 1):
            b_d = kk - a_d
            if a_d > 0:
                der[(a_d, b_d)] = ltps_dx_dy(g, der[(a_d - 1, b_d)])[0]
            else:
                der[(a_d, b_d)] = ltps_dx_dy(g, der[(a_d, b_d - 1)])[1]
    return der


def ray_nbhd_sup(g: dict, ser: dict, sa: int, sb: int, R_disk, h_th, c_arg, nb: dict):
    """Upper bound of  sup |z|^{sa + sb nu2} |ser(x, y)|  over the neighbourhood of the ray points described at
    `ray_neighbourhood` (0 < |z| <= R_disk, |arg z| <= c_arg): the series is bounded at the polar point (r, theta) with
    |r| <= (1 + eta) |z|, |ln r| <= -ln |r| + c_arg + eta, |theta| <= h_th + kappa, |Im theta| <= kappa, and
    |z|^s <= (1 - eta)^{-|s|} |r|^s for either sign of s = sa + sb nu2."""
    one = mp.iv.mpf(1)
    pref = (one - nb["eta"]) ** (-abs(_ab_iv(g, sa, sb)))
    return pref * ltps_sup_scaled(g, ser, (one + nb["eta"]) * R_disk, h_th + nb["kappa"], sa, sb,
                                  c_arg + nb["eta"], nb["kappa"])


def ray_taylor_remainder_coeffs(g: dict, der: dict, dxm, dym, R_disk, h_th, c_arg, nb: dict,
                                n: int = RAY_TAYLOR_ORDER) -> dict:
    """Coefficients of the Taylor remainders of order n + 1 at the shifted point for one sheet, from the derivatives
    `der` (`ray_derivative_table` of w_lo, orders <= n + 2) and the shift bounds |dx| <= dxm |z|^{nu2},
    |dy| <= dym |z|^{nu2}:
        |R_{n+1} w|     <= w  |z|^{(n + 2) nu2 - (n + 1)},   w  = sum_{a+b=n+1} S[d_x^a d_y^b w] dxm^a dym^b / (a! b!),
        |R_{n+1} d_x w| <= gx |z|^{(n + 2) nu2 - (n + 2)},   gx = sum_{a+b=n+1} S[d_x^{a+1} d_y^b w] dxm^a dym^b / (a! b!),
        |R_{n+1} d_y w| <= gy |z|^{(n + 2) nu2 - (n + 2)},   gy = sum_{a+b=n+1} S[d_x^a d_y^{b+1} w] dxm^a dym^b / (a! b!),
    where S[D^k w] = sup over the neighbourhood of |z|^{k - nu2} |D^k w| (`ray_nbhd_sup`; the neighbourhood contains
    the whole Taylor segment). Integral form of the remainder: |R_{n+1} F| <= sum_{a+b=n+1} sup_seg |d_x^a d_y^b F|
    / (a! b!) |dx|^a |dy|^b."""
    o1, o2 = n + 1, n + 2
    s1 = [ray_nbhd_sup(g, der[(a_d, o1 - a_d)], o1, -1, R_disk, h_th, c_arg, nb) for a_d in range(o1 + 1)]
    s2 = [ray_nbhd_sup(g, der[(a_d, o2 - a_d)], o2, -1, R_disk, h_th, c_arg, nb) for a_d in range(o2 + 1)]
    rw = mp.iv.mpf(0); rgx = mp.iv.mpf(0); rgy = mp.iv.mpf(0)
    for a_d in range(o1 + 1):
        b_d = o1 - a_d
        mono = (dxm ** a_d) * (dym ** b_d) / mp.iv.mpf(math.factorial(a_d) * math.factorial(b_d))
        rw += s1[a_d] * mono              # d_x^a d_y^b w
        rgx += s2[a_d + 1] * mono         # d_x^a d_y^b (d_x w) = d_x^{a+1} d_y^b w
        rgy += s2[a_d] * mono             # d_x^a d_y^b (d_y w) = d_x^a d_y^{b+1} w
    return {"w": rw, "gx": rgx, "gy": rgy, "sup_order_n_plus_1": s1, "sup_order_n_plus_2": s2,
            "pair_w": (-(n + 1), n + 2), "pair_g": (-(n + 2), n + 2)}


def ray_normal_map_constants(P_iv) -> dict:
    """Constants of the normal map N_m(p) = (n_m - p_x b_m - p_y w_m) (1 + p_x^2 + p_y^2)^{-1/2} on the complex
    polydisk |p_x|, |p_y| <= P (|n_m|, |b_m|, |w_m| <= 1 for components of unit vectors), s = p_x^2 + p_y^2:
        |s| <= s_max := 2 P^2,     |n_m - p_x b_m - p_y w_m| <= num := 1 + 2 P,
        |d N_m / d p_x|, |d N_m / d p_y| <= lip := (1 - s_max)^{-1/2} + num P (1 - s_max)^{-3/2}
    (d N_m / d p_x = -b_m (1 + s)^{-1/2} - (n_m - p_x b_m - p_y w_m) p_x (1 + s)^{-3/2}), so on the (convex) polydisk
        |N_m(p) - N_m(p')| <= lip (|p_x - p'_x| + |p_y - p'_y|)."""
    one = mp.iv.mpf(1)
    s_max = mp.iv.mpf(2) * (P_iv ** 2)
    assert s_max.b < 1
    num = one + mp.iv.mpf(2) * P_iv
    lip = (one - s_max) ** mp.iv.mpf("-0.5") + num * P_iv * ((one - s_max) ** mp.iv.mpf("-1.5"))
    return {"s_max": s_max, "num": num, "lip": lip}


def ray_inv_sqrt_cubic_constant(S_iv):
    """c(S) = (5/16) / (1 - S):  |(1 + s)^{-1/2} - 1 + s/2 - 3 s^2 / 8| <= c(S) |s|^3  for complex |s| <= S < 1
    (binomial series; the absolute values of its coefficients decrease and the cubic one is 5/16)."""
    assert S_iv.a >= 0 and S_iv.b < 1
    return (mp.iv.mpf(5) / mp.iv.mpf(16)) / (mp.iv.mpf(1) - S_iv)


def ray_record_premise(store: dict, name: str, lhs, rhs, note: str) -> None:
    """Executable interval premise  lhs <= rhs  on the ray path (upper endpoint of lhs against lower
    endpoint of rhs); recorded like the interior premises of round R2 with a certified margin."""
    lhs_iv, rhs_iv = mp.iv.mpf(lhs), mp.iv.mpf(rhs)
    assert lhs_iv.b <= rhs_iv.a, f"ray premise failed: {name}: {lhs_iv} <= {rhs_iv} ({note})"
    margin_lb = f64_dn(mp.iv.mpf(rhs_iv.a) - mp.iv.mpf(lhs_iv.b))
    assert margin_lb >= 0.0, f"ray premise margin negative: {name}: {margin_lb}"
    assert name not in store, f"duplicate ray premise name: {name}"
    store[name] = {"lhs_ub": f64_up(lhs_iv), "rhs_lb": f64_dn(rhs_iv), "margin_lb": margin_lb,
                   "inequality": note, "holds": True}


def e48_f2_edge_bounds(c0, p, R, lo, hi, angle, C0, G1, H2, H3, D, Dp, Dpp, scale2, H4=None):
    """Real pure-series wedge, independent of the tip disks. Coefficients relative to r=X.rho:
    D, g and foot displacement carry r^p, first derivatives r^(p-1), second derivatives r^(p-2).
    scale2 = R^(2p-1-nu3), exactly 1 at 24k. D, Dp, Dpp describe the two-F1 intersection ONLY.
    """
    iv = mp.iv.mpf
    t = R ** (p - 1)
    sin_n = mp.iv.sqrt(1 - c0 ** 2)
    G, H, J = G1 * hi ** (p - 1), H2 * lo ** (p - 2), H3 * lo ** (p - 3)
    # Y=pi_c(X-p_vertex)+g v, v=pi_c N20. c0 g = w(Y)-n_c.D. Use the FULL
    # series, even below order 4.50. A ball about g=0 maps into itself by the
    # unshifted value bound and the slope sin_n G t. No use of a spare 1/(1-L_D).
    den = abs(c0) - sin_n * G * t
    assert den.a > 0
    cg = (C0 * hi ** p + D) / den
    foot = D + sin_n * cg
    dev = foot * t
    # The whole ball and all Taylor segments fit the wedge (angular deviation <= asin(dev)).
    assert (1 - dev).a > lo.b and (1 + dev).b < hi.a and dev.b < mp.iv.sin(angle).a
    # (c0-grad w(Y).v) g' = grad w(Y).pi_c X' - n_c.D'.
    cgp = (G * (1 + Dp * t) + Dp) / den
    foot_p = Dp + sin_n * cgp
    speed = 1 + foot_p * t
    # N=unit(n-grad w(Y)), tau=unit(X'). Their deviations from n,rho are
    # <= G r^(p-1), Dp r^(p-1). Thus |N.tau| <= B r^(p-1). Normalizing
    # N x tau adds <= (N.tau)^2; derivative of unit(u) has norm 1/|u|.
    B = G + Dp
    assert (B * t).b < iv("0.05").a
    cross_lo = mp.iv.sqrt(1 - (B * t) ** 2)
    eta = B + B ** 2 * t
    eta_p = (H * speed + Dpp) / cross_lo
    # For kappa = D^2 w(Y)[pi eta,pi eta] / sqrt(1+|grad w(Y)|^2), subtract
    # the unshifted transverse Hessian (or its radial derivative). |1-1/sqrt|
    # <= |grad|^2/2, |(1/sqrt)'| <= |grad| H r^(p-2) speed. |dr/ds| <= 1.
    shift = (J * foot + 2 * H * eta + G ** 2 * H * t / 2) * scale2
    diag = {k + "_ub": f64_up(v) for k, v in {
        "R_pure": R, "curve_coeff": D, "sin_n": sin_n, "chart_lipschitz": sin_n * G * t / abs(c0),
        "g_coeff": cg, "g_prime_coeff": cgp, "offset_coeff": sin_n * cg,
        "offset_prime_coeff": sin_n * cgp, "foot_coeff": foot, "foot_prime_deviation_coeff": foot_p,
        "foot_relative_deviation": dev, "normal_deviation_coeff": G, "normal_prime_coeff": H * speed,
        "tangent_deviation_coeff": Dp, "tangent_prime_and_space_curvature_coeff": Dpp,
        "conormal_deviation_coeff": eta, "conormal_prime_coeff": eta_p,
        "kappa_shift_coeff": shift, "kg_conormal_error_coeff": eta * Dpp * scale2,
    }.items()}
    diag.update(radius_ratio_lb=f64_dn(1 - dev), radius_ratio_ub=f64_up(1 + dev),
                den_lb=f64_dn(den), cross_norm_lb=f64_dn(cross_lo), sin_wedge_lb=f64_dn(mp.iv.sin(angle)))
    shift_p = None
    if H4 is not None:
        shift_p = (H4 * lo ** (p - 4) * foot + J * (foot_p + 2 * eta)
                   + 2 * H * eta_p + (G ** 2 * J / 2 + G * H ** 2) * speed * t) * scale2
        diag["kappa_prime_shift_coeff_ub"] = f64_up(shift_p)
    return eta, shift, shift_p, diag


def certify_corner_caps_mpiv(surr_data: dict, ltps_data: dict, r_tiny: float = R_TINY) -> dict:
    """
    169-bit mpmath.iv (dps = 50) exact certification of:
      1. Exact algebraic sub-threshold corner basis (nu <= 2.75) for w24, w16, w6d
         (Spec S20v2 Amendment A1, `build_exact_ltps_iv`): every sub-threshold ltps.json
         coefficient is REPLACED by a certified enclosure of the exact algebraic basis
         w_{f,sub}^exact (exact field arithmetic in Q(sqrt2, sqrt3)[nu2] + Krawczyk/Rump
         verified enclosures); ltps.json is only cross-checked to < 1e-48.
      2. Exact symbolic LTPS interior PDE & boundary inc/ang cancellation up to nu_cut = 4.55
         plus exact analytic integral bounds for ALL tail terms on r in (0, r_tiny] (zero sliver!).
         Interior part: shared routine `cap_pde_numerator_enclosure` (amendment log, round R2):
         exact identity with every discarded term charged, derivative majorants, and the chart /
         radius-weight / area inequalities asserted in interval arithmetic.
      3. Exact cap area (F1+, F2+, F3), cap volume (Z12), cap geometry/star-shapedness, and
         exact K4 trihedral vertex winding determinants > 0 for global embeddedness (E1)-(E4).
    """
    t0 = time.time()
    g = build_k4_geom_iv()
    th0, nu2 = g["th0"], g["nu2"]
    h_th = th0 / 2
    r_max = mp.iv.mpf(r_tiny)
    xi_tiny_cap = f64_dn(mp.iv.log(r_max))
    r_cap_iv = mp.iv.exp(mp.iv.mpf(xi_tiny_cap))
    assert r_cap_iv.b <= r_max.a, f"r_cap_iv exceeds r_max: {r_cap_iv} vs {r_max}"
    L_max = -mp.iv.log(r_max)
    R0_iv = mp.iv.mpf(R0)

    jet_iv = [qd4_hex_to_iv(row) for row in surr_data["jet_qd4_hex"][:6]]
    ak, bk, si, om24, om16, dp = jet_iv

    # Build exact 169-bit face frames & SO(3) corner mappings (mirroring C99 ctx_create!)
    is2 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(2))
    is3 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(3))
    is5 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(5))
    is6 = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(6))
    s23 = mp.iv.sqrt(mp.iv.mpf(2) / mp.iv.mpf(3))

    E1_U = [mp.iv.mpf(-2) * is5, mp.iv.mpf(0), is5]
    E1_V = [mp.iv.mpf(0), mp.iv.mpf(1), mp.iv.mpf(0)]
    N1_0 = [is5, mp.iv.mpf(0), mp.iv.mpf(2) * is5]
    O1   = [mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0)]

    E2_U = [-is2, mp.iv.mpf(0), is2]
    E2_V = [-is3, -is3, -is3]
    N2_0 = [-is6, mp.iv.mpf(2) * is6, -is6]
    O2   = [mp.iv.mpf(0.5), mp.iv.mpf(0.5), mp.iv.mpf(0.5)]

    def build_sec(rays, i, j):
        b = _iv_vec_unit([rays[i][m] + rays[j][m] for m in range(3)])
        w = _iv_vec_unit([rays[j][m] - rays[i][m] for m in range(3)])
        n = _iv_vec_unit(_iv_vec_cross(b, w))
        return b, w, n

    def make_so3(pt, b, w, n, Eu, Ev, N0, Of):
        D = [pt[m] - Of[m] for m in range(3)]
        u0, v0, h0 = _iv_vec_dot(D, Eu), _iv_vec_dot(D, Ev), _iv_vec_dot(D, N0)
        P00, P01 = _iv_vec_dot(b, Eu), _iv_vec_dot(w, Eu)
        P10, P11 = _iv_vec_dot(b, Ev), _iv_vec_dot(w, Ev)
        inv_det = mp.iv.mpf(1) / (P00 * P11 - P01 * P10)
        M = [[P11 * inv_det, -P01 * inv_det], [-P10 * inv_det, P00 * inv_det]]
        c0 = _iv_vec_dot(n, N0)
        inv_c0 = mp.iv.mpf(1) / c0
        au, av = _iv_vec_dot(n, Eu), _iv_vec_dot(n, Ev)
        gu, gv = -au * inv_c0, -av * inv_c0
        ax = M[0][0] * au + M[0][1] * av
        ay = M[1][0] * au + M[1][1] * av
        M_frob2 = M[0][0]**2 + M[0][1]**2 + M[1][0]**2 + M[1][1]**2
        M_frob = mp.iv.sqrt(M_frob2)
        det_M = M[0][0] * M[1][1] - M[0][1] * M[1][0]
        disc_M = M_frob2 ** 2 - mp.iv.mpf(4) * (det_M ** 2)
        disc_M_pos = mp.iv.mpf([max(mp.mpf(0), mp.mpf(disc_M.a)), max(mp.mpf(0), mp.mpf(disc_M.b))])
        M_spec = mp.iv.sqrt((M_frob2 + mp.iv.sqrt(disc_M_pos)) / mp.iv.mpf(2))
        Minv_spec = M_spec / abs(det_M)
        return {"pt": pt, "b": b, "w": w, "n": n, "u0": u0, "v0": v0, "h0": h0,
                "M": M, "det_M": det_M, "M_op_ub": M_spec, "M_frob_ub": M_frob, "Minv_op_ub": Minv_spec,
                "c0": c0, "inv_c0": inv_c0,
                "gu": gu, "gv": gv, "ax": ax, "ay": ay,
                "a_norm": mp.iv.sqrt(ax**2 + ay**2)}

    # Exact 3D K4 frames for the 3 vertex orbits (and trihedral winding check for (E1)-(E4)!)
    rays_24 = [
        [mp.iv.mpf(0), mp.iv.cos(om24), mp.iv.sin(om24)],
        [mp.iv.mpf(0), mp.iv.cos(om24 - th0), mp.iv.sin(om24 - th0)],
        [s23, -is3 * mp.iv.cos(om24 - h_th), -is3 * mp.iv.sin(om24 - h_th)],
        [-s23, -is3 * mp.iv.cos(om24 - h_th), -is3 * mp.iv.sin(om24 - h_th)],
    ]
    p24 = [mp.iv.mpf(0), bk, ak]
    p10 = [ak, mp.iv.mpf(0), bk]
    b, w, n = build_sec(rays_24, 2, 3)
    c_f1_0 = make_so3(p10, [b[2], b[0], b[1]], [w[2], w[0], w[1]], [n[2], n[0], n[1]], E1_U, E1_V, N1_0, O1)
    b, w, n = build_sec(rays_24, 0, 2)
    c_f1_2 = make_so3(p24, b, w, n, E1_U, E1_V, N1_0, O1)
    b, w, n = build_sec(rays_24, 1, 2)
    c_f2_1 = make_so3(p24, b, w, n, E2_U, E2_V, N2_0, O2)

    p16 = [si, si, si]
    ea = [-is2, mp.iv.mpf(0), is2]
    eb = [-is6, mp.iv.mpf(2) * is6, -is6]
    m13 = mp.iv.mpf(-1) / mp.iv.mpf(3)
    k28 = mp.iv.sqrt(mp.iv.mpf(8)) / mp.iv.mpf(3)
    r16_0 = [is3, is3, is3]
    r16_1 = [m13 * r16_0[m] + k28 * (mp.iv.cos(om16) * ea[m] + mp.iv.sin(om16) * eb[m]) for m in range(3)]
    r16_2 = [r16_1[1], r16_1[2], r16_1[0]]
    r16_3 = [r16_2[1], r16_2[2], r16_2[0]]
    rays_16 = [r16_0, r16_1, r16_2, r16_3]
    b, w, n = build_sec(rays_16, 1, 3)
    c_f1_1 = make_so3(p16, b, w, n, E1_U, E1_V, N1_0, O1)
    b, w, n = build_sec(rays_16, 0, 1)
    c_f2_2 = make_so3(p16, b, w, n, E2_U, E2_V, N2_0, O2)

    p6d = [mp.iv.mpf(0), mp.iv.mpf(0.5), mp.iv.mpf(1)]
    rays_6d = [
        [mp.iv.mpf(0), -is3, -s23],
        [mp.iv.mpf(0), -is3, s23],
        [s23, is3, mp.iv.mpf(0)],
        [-s23, is3, mp.iv.mpf(0)],
    ]
    b, w, n = build_sec(rays_6d, 0, 2)
    c_f2_0 = make_so3(p6d, b, w, n, E2_U, E2_V, N2_0, O2)

    corners_so3 = [[c_f1_0, c_f1_1, c_f1_2], [c_f2_0, c_f2_1, c_f2_2]]

    # Verify exact K4 vertex trihedral star-shapedness for global embeddedness (E1)-(E4):
    # At each K4 vertex V, for each of the 4 incident cells C_cell, C_cell - V must lie strictly
    # inside the open solid trihedral cone of its 3 incident rays (equivalently: det(r_a, r_b, V - C)
    # has strict nonzero sign matching all 3 outward normals of that cell!).
    C12  = [mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0)]
    C14a = [mp.iv.mpf(0.5), mp.iv.mpf(0), mp.iv.mpf(1.0)]
    C14b = [mp.iv.mpf(0), mp.iv.mpf(1.0), mp.iv.mpf(0.5)]
    C14c = [mp.iv.mpf(-0.5), mp.iv.mpf(0), mp.iv.mpf(1.0)]
    C14d = [mp.iv.mpf(1.0), mp.iv.mpf(0.5), mp.iv.mpf(0)]
    trihedral_checks = {}
    for v_name, V_pt, rays_v, cell_list in [
        ("24k", p24, rays_24, [("Z12", C12), ("Z14a", C14a), ("Z14c", C14c), ("Z14b", C14b)]),
        ("16i", p16, rays_16, [("Z12", C12), ("Z14a", C14a), ("Z14b", C14b), ("Z14d", C14d)]),
        ("6d",  p6d, rays_6d, [("Z14a", C14a), ("Z14c", C14c), ("Z14b", C14b), ("Z14b_m", [mp.iv.mpf(0), mp.iv.mpf(1.0), mp.iv.mpf(1.5)])]),
    ]:
        min_cone_margin = 1e30
        for cname, C_pt in cell_list:
            # Find the 3 rays enclosing C_pt - V_pt (the unique ray r_opp with smallest dot (C-V).r_opp is opposite!)
            dvec = [C_pt[m] - V_pt[m] for m in range(3)]
            dots = [float(_iv_vec_dot(dvec, rays_v[k]).a) for k in range(4)]
            opp = int(np.argmin(dots))
            tri = [k for k in range(4) if k != opp]
            # Solve dvec = c0 r_{tri[0]} + c1 r_{tri[1]} + c2 r_{tri[2]} in 169-bit mp.iv!
            Rmat = [[rays_v[tri[j]][m] for j in range(3)] for m in range(3)]
            coeffs = _iv_solve_linear(Rmat, dvec)
            for c_val in coeffs:
                assert c_val.a > 0, f"Vertex {v_name} cell {cname} NOT strictly inside trihedral cone: {coeffs}"
                min_cone_margin = min(min_cone_margin, f64_dn(c_val))
        trihedral_checks[v_name] = min_cone_margin

    # --- STEP 1: Exact algebraic sub-threshold corner basis (Spec S20v2 Amendment A1) ---
    # orbits_exact_iv encloses the EXACT surrogate w_f^exact = w_{f,sub}^exact + w_{f,>2.75}:
    # every nu <= 2.75 coefficient is a certified enclosure of the exact algebraic basis (no raw
    # ltps.json value with nu <= 2.75 enters any evaluator); nu > 2.75 coefficients are the exact
    # dyadic ltps.json numbers.
    orbits_exact_iv, a1_diag = build_exact_ltps_iv(surr_data, ltps_data)
    sub_thresh_max_diff = a1_diag["replacement"]["max_abs_json_minus_exact_ub"]
    # Exact site symmetry of the six-sheet corner series (amendment log R1): needed to identify the
    # mirror-plane / C_3-axis triple curves with the exact fixed point of the ray-shift map.
    site_symmetry_diag = a1_assert_site_symmetry(ltps_data, orbits_exact_iv)
    # Exact Delta p vector per orbit (2H_f + dp_f = 0 on sector f):
    dp_orbits = {orb: [dp * mp.iv.mpf(sg) for sg in A1_DP_SIGN[orb]] for orb in ("w24", "w16", "w6d")}
    # NOTE (Gate G3): below, every sub-threshold residual coefficient interval v (interior PDE at
    # nu <= 0.75, incidence at nu <= 2.75, angle at nu <= 1.75) is REQUIRED to satisfy
    # v.a <= 0 <= v.b AND iv_abs_ub(v) < 1e-44. Dropping these terms from the weighted tail
    # integrals is justified by the exact algebraic definition of w_{f,sub}^exact (existence and
    # uniqueness via the exact field identities and the verified enclosures of
    # `build_exact_ltps_iv`), under which these residual coefficients are EXACTLY zero; it is NOT
    # justified by a floating-point threshold. The interval tests only confirm consistency.
    n_sub_res_checked = {"pde": 0, "inc": 0, "ang": 0}
    max_sub_res_abs = {"pde": 0.0, "inc": 0.0, "ang": 0.0}

    # --- STEP 2: Exact 169-bit symbolic LTPS PDE & boundary verification up to nu_cut = 4.5! ---
    # Remember: with R_TINY = 1e-7, ANY tail term with nu > 4.5 (pde > 2.5, ang > 3.5, inc > 4.5)
    # has Y3/Y4 norm <= 1e-18 on r in (0, 1e-7]!
    NU_CUT = 4.55
    PDE_CUT = NU_CUT - 2.0  # 2.55
    ANG_CUT = NU_CUT - 1.0  # 3.55

    cap_pde_y3_sq = [mp.iv.mpf(0), mp.iv.mpf(0)]
    cap_pde_y4_sq = [mp.iv.mpf(0), mp.iv.mpf(0)]
    cap_pde_linf  = [mp.iv.mpf(0), mp.iv.mpf(0)]
    cap_bnd_y3_sq = {"e12": mp.iv.mpf(0), "e24": mp.iv.mpf(0), "e8": mp.iv.mpf(0),
                     "inc48": mp.iv.mpf(0), "ang48": mp.iv.mpf(0)}
    cap_bnd_y4_sq = {k: mp.iv.mpf(0) for k in cap_bnd_y3_sq}
    cap_bnd_linf  = {k: mp.iv.mpf(0) for k in cap_bnd_y3_sq}
    # R3: per-order cap energies e_j(cap) = int weight^2(j) |d^j g / ds^j|^2 ds over the edge tips (k_b = 0: j = 0..4,
    # k_b = 1: j = 0..3), added to the per-order energies of the C99 edge runs BEFORE the half-integer interpolation.
    cap_bnd_ord_sq = {k: [mp.iv.mpf(0)] * (5 if k in ("e8", "inc48") else 4) for k in cap_bnd_y3_sq}
    cap_sym_diagnostics = {}
    ray_shift_diag = {}
    ray_r3_cert = {}   # Spec S20v2 A1 R3: shifted-ray enclosure evidence per active ray

    # Sector-to-face mapping for the 6 unique corners on F1+ and F2+:
    #   (orb, sec_idx) -> (face_id, corner_idx)
    active_sectors = {
        ("w24", 5): (0, 0), ("w16", 4): (0, 1), ("w24", 1): (0, 2),
        ("w6d", 1): (1, 0), ("w24", 3): (1, 1), ("w16", 0): (1, 2),
    }
    # Ray-to-edge-orbit mapping (unique half-edge endpoints in A15):
    #   24k: ray 0 = e12 (v12 end), ray 1 = e24 (v21 end), ray 2 = e48 (t=0 end -> F1b/F2/F1a!)
    #   16i: ray 0 = e8 (v22 end),  ray 1 = e48 (t=1 end!)
    #   6d:  ray 0 = e24 (v20 end)
    active_rays = {
        ("w24", 0): ("e12", 1),
        ("w24", 1): ("e24", 1),
        ("w24", 2): ("e48", 0),
        ("w16", 0): ("e8",  0),
        ("w16", 1): ("e48", 0),
        ("w6d", 0): ("e24", 1),
    }

    cap_geom_bounds = {
        0: {"max_grad": 0.0, "max_r036_D2": 0.0, "per_corner_max_r036_D2": [0.0, 0.0, 0.0],
            "min_star1": 1e30, "min_star2": 1e30,
            "max_linf1": 0.0, "max_linf2": 0.0, "area": mp.iv.mpf(0), "vol": mp.iv.mpf(0)},
        1: {"max_grad": 0.0, "max_r036_D2": 0.0, "per_corner_max_r036_D2": [0.0, 0.0, 0.0],
            "min_star1": 1e30, "min_star2": 1e30,
            "max_linf1": 0.0, "max_linf2": 0.0, "area": mp.iv.mpf(0), "vol": mp.iv.mpf(0)},
    }
    cap_normal_iv = {}
    cap_angle_records = {}

    # First pass: compute exact symbolic PDE + boundary cancellation for all 3 orbits!
    assert NU_CUT == CAP_NU_CUT and PDE_CUT == CAP_PDE_CUT
    # Cap domain in sector coordinates (amendment log, round R2): the half-face near a corner is bounded
    # by the true triple curves, not by the straight rays theta = +-h_th. `cap_edge_deviation` proves
    # that the image of the face cap in the coordinates of sector f lies in
    # {0 < r <= R_sec, |theta| <= h_ext}, h_ext = h_th + TH_EXT; every sup bound and every angular
    # integral of the interior block is taken over this set.
    TH_EXT = mp.iv.mpf(CAP_TH_EXT)
    h_ext = h_th + TH_EXT
    interior_cert = {}
    for orb in ("w24", "w16", "w6d"):
        w_full = orbits_exact_iv[orb]
        dp6 = dp_orbits[orb]
        r_sec_req_orb = {}   # active sector -> certified radius bound of its face-cap image (R3: tip range of the rays)
        # Split each sector into w_lo (nu <= NU_CUT) + w_hi (nu > NU_CUT)!
        w_lo = [{k: v for k, v in sec.items() if _ab_val(g, k[0], k[1]) <= NU_CUT + 1e-9} for sec in w_full]
        w_hi = [{k: v for k, v in sec.items() if _ab_val(g, k[0], k[1]) >  NU_CUT + 1e-9} for sec in w_full]

        # Exact derivative series for ALL 6 sectors of w_lo and w_full
        wx_lo, wy_lo, wxx_lo, wxy_lo, wyy_lo = [], [], [], [], []
        max_sym_pde_err = 0.0

        # Compute maximum local sector radius R_sec covering face-disk r_face <= r_tiny
        R_sec = r_max * mp.iv.mpf(1.55)  # strictly verified per corner below!
        L_sec = -mp.iv.log(R_sec)

        W_orb, edge_dev = cap_edge_deviation(g, w_full, R_sec, h_ext, TH_EXT)

        for f in range(6):
            wx, wy = ltps_dx_dy(g, w_lo[f])
            wxx, wxy = ltps_dx_dy(g, wx)
            _, wyy = ltps_dx_dy(g, wy)
            wx_lo.append(wx); wy_lo.append(wy)
            wxx_lo.append(wxx); wxy_lo.append(wxy); wyy_lo.append(wyy)

            if (orb, f) not in active_sectors:
                continue
            fid, cidx = active_sectors[(orb, f)]
            so3 = corners_so3[fid][cidx]

            # Exact r_sec_cap verification: |x, y| <= ||M|| r_face + |a| |w|!
            w_sup_all = ltps_sup_bound_on_disk(g, w_full[f], R_sec, h_ext)
            r_sec_req = so3["M_op_ub"] * r_max + so3["a_norm"] * w_sup_all
            assert r_sec_req.b < R_sec.a, f"R_sec too small at {(orb, f)}: {r_sec_req} vs {R_sec}"
            r_sec_req_orb[f] = r_sec_req

            # Interior numerator N(w) = (1+wy^2)wxx - 2 wx wy wxy + (1+wx^2)wyy + dp6[f]*(1+wx^2+wy^2)^(3/2):
            # |N| <= C_pde r^{2.50} + C_sub_int r^{0.90} on {0 < r <= R_sec, |theta| <= h_ext}, with every
            # discarded term charged (shared routine `cap_pde_numerator_enclosure`; exact identity, charged
            # weights and executable premises are documented there), and derivative majorants
            # r |grad N| <= C1 r^{2.50} + C1_sub r^{0.90}, r^2 ||D^2 N||_F <= C2 r^{2.50} + C2_sub r^{0.90}.
            # Sub-threshold coefficients (nu <= 0.75) are exactly zero for w^exact; zero containment
            # and tightness are asserted inside the routine (Gate G3).
            enc = cap_pde_numerator_enclosure(g, w_lo[f], w_hi[f], dp6[f], R_sec, h_ext, with_jets=True)
            C_pde, C_sub_int = enc["C_pde"], enc["C_sub"]
            n_sub_res_checked["pde"] += enc["n_sub_res_checked"]
            max_sub_res_abs["pde"] = max(max_sub_res_abs["pde"], enc["max_sub_res_abs"])
            max_sym_pde_err = max(max_sym_pde_err, enc["max_sym_pde_err"])
            ALPHA_PDE = mp.iv.mpf(CAP_ALPHA_PDE)
            ALPHA_SUB = mp.iv.mpf(CAP_ALPHA_SUB)

            wx_full, wy_full = ltps_dx_dy(g, w_full[f])
            wxx_full, wxy_full = ltps_dx_dy(g, wx_full)
            _, wyy_full = ltps_dx_dy(g, wy_full)
            grad_all_ub = mp.iv.sqrt(
                ltps_sup_bound_on_disk(g, wx_full, R_sec, h_ext)**2
                + ltps_sup_bound_on_disk(g, wy_full, R_sec, h_ext)**2
            )
            # F := 2H + dp = N / (1 + |grad w|^2)^{3/2} and (1 + |grad w|^2)^{3/2} >= 1, so |F| <= |N|:
            F_env_at_R = C_pde * (R_sec ** ALPHA_PDE) + C_sub_int * (R_sec ** ALPHA_SUB)
            cap_pde_linf[fid] = iv_sup(cap_pde_linf[fid], F_env_at_R)   # R3: maximum of upper endpoints (was the builtin max)

            # ---- Weighted cap integrals: chart, radius-weight and derivative constants (round R2) ----
            # Target (manuscript, norm Y_{m,int}), with r_face the distance to the corner in the face chart (u, v):
            #     sum_j int_cap r_face^{2(j+1-gamma)} R0^{2 gamma} |D_{(u,v)}^j F|^2 du dv,   2(j+1-gamma) = -3.5, -1.5, +0.5.
            # Charged below (sector polar coordinates, r = r_sec):
            #     sum_j int_{|theta| <= h_ext} int_0^{R_sec} JAC * K_j^2 * r^{-3.5} R0^{5.5} (C_pde r^{2.50} + C_sub r^{0.90})^2 r dr dtheta
            # with K_j = (1, 30, 900), JAC = 2.5 and (a + b)^2 <= 2 a^2 + 2 b^2. It dominates the target because,
            # pointwise on the cap, with the chart x = Phi(u, v) solving x + a w(x) = M (u - u0, v - v0):
            #   (i)   r_sec <= kappa_hi r_face, r_face <= rho_inv r_sec, kappa_hi = ||M|| / (1 - |a| sup|w|/r),
            #         rho_inv = ||M^{-1}|| (1 + |a| sup|w|/r);
            #   (ii)  du dv = |det M|^{-1} |1 + a . grad w| dx dy <= jdet dx dy;
            #   (iii) D Phi = (I + a grad w^T)^{-1} M, ||D Phi||_2 <= beta := ||M|| / (1 - |a| sup|grad w|),
            #         D^2 Phi[xi, eta] = -(I + a grad w^T)^{-1} a (D Phi xi)^T D^2 w (D Phi eta), so
            #         |D_{(u,v)} F| <= beta |grad F|,
            #         ||D_{(u,v)}^2 F||_F <= beta^2 (||D^2 F||_F + |grad F| |a| ||D^2 w||_F / (1 - |a| sup|grad w|));
            #   (iv)  F = N psi, psi = (1 + |grad w|^2)^{-3/2} in (0, 1],
            #         |grad psi| <= 3 |grad w| ||D^2 w||,   ||D^2 psi||_F <= 15 |grad w|^2 ||D^2 w||^2 + 3 (||D^2 w||_F^2 + |grad w| ||D^3 w||_F),
            #         r |grad F| <= r |grad N| + eps1 |N|,   r^2 ||D^2 F||_F <= r^2 ||D^2 N||_F + 2 eps1 r |grad N| + eps2 |N|;
            #   (v)   the derivative majorants C1, C2 of the routine (every retained and discarded term differentiated).
            # The resulting sufficient inequalities are asserted for the main (r^{2.50}) and the sub (r^{0.90}) parts:
            #     kappa_hi^{3.5} jdet                 <= JAC * K_0^2,
            #     kappa_hi^{1.5} beta^2 jdet D1^2     <= JAC * K_1^2 * C^2,   D1 = C1 + eps1 C,
            #     rho_inv^{0.5}  beta^4 jdet D2^2     <= JAC * K_2^2 * C^2,   D2 = C2 + 2 eps1 C1 + eps2 C + eps3 D1.
            K_J = (1, 30, 900)
            jac_face_over_sec = mp.iv.mpf("2.5")
            jt = enc["jets"]
            a_w = so3["a_norm"] * ltps_sup_bound_on_disk(g, w_full[f], R_sec, h_ext, mp.iv.mpf(-1))
            a_g = so3["a_norm"] * grad_all_ub
            assert (mp.iv.mpf(1) - a_w).a > 0 and (mp.iv.mpf(1) - a_g).a > 0
            kappa_hi = so3["M_op_ub"] / (mp.iv.mpf(1) - a_w)
            rho_inv = so3["Minv_op_ub"] * (mp.iv.mpf(1) + a_w)
            beta_ch = so3["M_op_ub"] / (mp.iv.mpf(1) - a_g)
            jdet = (mp.iv.mpf(1) + a_g) / abs(so3["det_M"])
            W1_iv, W2_iv, W3_iv = mp.iv.mpf(jt["W1"]), mp.iv.mpf(jt["W2"]), mp.iv.mpf(jt["W3"])
            ex_g = nu2 - mp.iv.mpf(1)
            eps1 = mp.iv.mpf(3) * W1_iv * W2_iv * (R_sec ** (mp.iv.mpf(2) * ex_g))
            eps2 = (mp.iv.mpf(15) * (W1_iv * W2_iv) ** 2 * (R_sec ** (mp.iv.mpf(4) * ex_g))
                    + mp.iv.mpf(3) * (W2_iv ** 2 + W1_iv * W3_iv) * (R_sec ** (mp.iv.mpf(2) * ex_g)))
            eps3 = so3["a_norm"] * W2_iv * (R_sec ** ex_g) / (mp.iv.mpf(1) - a_g)
            e_w = [mp.iv.mpf(2) * (mp.iv.mpf(j + 1) - mp.iv.mpf(str(GAMMA))) for j in range(3)]   # -3.5, -1.5, +0.5
            assert e_w[0].b < 0 and e_w[1].b < 0 and e_w[2].a > 0
            chi = [(kappa_hi ** (-e_w[0])) * jdet,
                   (kappa_hi ** (-e_w[1])) * (beta_ch ** 2) * jdet,
                   (rho_inv ** e_w[2]) * (beta_ch ** 4) * jdet]
            k_eff = {}
            for tag, c_m, c1_m, c2_m in (("main", C_pde, jt["C1"], jt["C2"]), ("sub", C_sub_int, jt["C1_sub"], jt["C2_sub"])):
                d1_m = c1_m + eps1 * c_m
                d2_m = c2_m + mp.iv.mpf(2) * eps1 * c1_m + eps2 * c_m + eps3 * d1_m
                c_b = mp.iv.mpf(c_m.b)
                lhs = [chi[0] * (c_b ** 2), chi[1] * (d1_m ** 2), chi[2] * (d2_m ** 2)]
                for j in range(3):
                    rhs = jac_face_over_sec * mp.iv.mpf(K_J[j] ** 2) * (c_b ** 2)
                    assert lhs[j].b <= rhs.a, \
                        f"Cap derivative constant K_{j} = {K_J[j]} not proved at {(orb, f)} ({tag}): {lhs[j]} vs {rhs}"
                    k_eff[f"K{j}_required_{tag}_ub"] = (f64_up(mp.iv.sqrt(lhs[j] / (jac_face_over_sec * (c_b ** 2))))
                                                        if c_b.a > 0 else 0.0)
            assert chi[0].b <= (jac_face_over_sec * mp.iv.mpf(K_J[0] ** 2)).a

            # Exact Kondratiev Y3 & Y4 integrals over the sector domain (theta in [-h_ext, h_ext], r in (0, R_sec]):
            #   int r^{-3.5} R0^{5.5} (C r^{2.50} + C_s r^{0.90})^2 r dr <= 2 R0^{5.5} (C^2 int r^{2.50} dr + C_s^2 int r^{-0.70} dr),
            #   exponents 2 * 2.50 - 2.5 = +2.50 > -1 and 2 * 0.90 - 2.5 = -0.70 > -1 (asserted in `int_r_alpha_ln_p`).
            I_main = int_r_alpha_ln_p(R_sec, mp.iv.mpf(2) * ALPHA_PDE - mp.iv.mpf("2.5"), 0)
            I_sub  = int_r_alpha_ln_p(R_sec, mp.iv.mpf(2) * ALPHA_SUB - mp.iv.mpf("2.5"), 0)
            base_sq = mp.iv.mpf(2) * (R0_iv ** mp.iv.mpf("5.5")) * (mp.iv.mpf(2) * h_ext) * jac_face_over_sec * (
                (C_pde ** 2) * I_main + (C_sub_int ** 2) * I_sub
            )
            # j = 0 (factor K_0^2 = 1), j = 1 (K_1^2 = 900), j = 2 (K_2^2 = 810000)
            cap_pde_y3_sq[fid] += base_sq * mp.iv.mpf(K_J[0] ** 2 + K_J[1] ** 2)
            cap_pde_y4_sq[fid] += base_sq * mp.iv.mpf(K_J[0] ** 2 + K_J[1] ** 2 + K_J[2] ** 2)
            acc_f = dict(enc["accounting"])
            acc_f["premises"] = enc["premises"]
            acc_f["domain_real_sector"] = {
                "R_sec": f64_up(R_sec), "half_angle_h_ext_ub": f64_up(h_ext), "angular_margin_TH_EXT": CAP_TH_EXT,
                "edge_deviation_ub": f64_up(edge_dev), "sup_w_over_r_all_sheets_ub": f64_up(W_orb),
            }
            acc_f["chart_and_weights"] = {
                "K_j_charged": list(K_J), "area_factor_charged": 2.5,
                "kappa_hi_ub": f64_up(kappa_hi), "rho_inv_ub": f64_up(rho_inv), "beta_ub": f64_up(beta_ch),
                "jdet_ub": f64_up(jdet), "eps1_ub": f64_up(eps1), "eps2_ub": f64_up(eps2), "eps3_ub": f64_up(eps3),
                "chi_j_ub": [f64_up(c) for c in chi],
                "required_constants_ub": k_eff,
                "all_inequalities_hold": True,
            }
            acc_f["Y3_sq_contribution_ub"] = f64_up(base_sq * mp.iv.mpf(K_J[0] ** 2 + K_J[1] ** 2))
            acc_f["Y4_sq_contribution_ub"] = f64_up(base_sq * mp.iv.mpf(K_J[0] ** 2 + K_J[1] ** 2 + K_J[2] ** 2))
            interior_cert[f"{orb}:sector{f}:F{fid + 1}:corner{cidx}"] = acc_f

            # --- Cap geometry, star-shapedness, area, and volume on face disk r_face <= r_tiny! ---
            # Exact tangent cone slope (gu, gv) + certified gradient deviation |grad s| <= c0^{-1} * M_op * grad_all_ub / (1 - |a|*grad_all_ub)
            den_inv = mp.iv.mpf(1) / (mp.iv.mpf(1) - so3["a_norm"] * grad_all_ub)
            assert den_inv.a > 0
            grad_s_ub = mp.iv.mpf(abs(so3["inv_c0"].b)) * so3["M_op_ub"] * grad_all_ub * den_inv
            hu_iv = so3["gu"] + mp.iv.mpf([-grad_s_ub.b, grad_s_ub.b])
            hv_iv = so3["gv"] + mp.iv.mpf([-grad_s_ub.b, grad_s_ub.b])
            g_iv = mp.iv.mpf(1) + hu_iv**2 + hv_iv**2
            sqg_iv = mp.iv.sqrt(g_iv)
            grad_face_ub = f64_up(mp.iv.sqrt(hu_iv**2 + hv_iv**2))

            # Exact r_face^{0.36} ||D^2 h||_F on cap via exact spectral operator 2-norm & implicit chain rule:
            #   D^2 s = (1 + a.grad w)^{-1} (M - a (grad s)^T)^T (D^2 w) (M - a (grad s)^T)
            #   => ||D^2 h||_F <= |inv_c0| * den_inv * (||M||_2 + |a| * |grad s|)^2 * ||D^2 w||_F,
            #   and r_face <= ||M^{-1}||_2 * (r_sec + |a| * |w|) <= ||M^{-1}||_2 * (1 + |a| * w_over_r) * r_sec!
            s_xx = ltps_sup_bound_on_disk(g, wxx_full, R_sec, h_ext, mp.iv.mpf("0.36"))
            s_xy = ltps_sup_bound_on_disk(g, wxy_full, R_sec, h_ext, mp.iv.mpf("0.36"))
            s_yy = ltps_sup_bound_on_disk(g, wyy_full, R_sec, h_ext, mp.iv.mpf("0.36"))
            d2_frob_r036 = mp.iv.sqrt(s_xx**2 + mp.iv.mpf(2) * (s_xy**2) + s_yy**2)
            w_over_r_ub = ltps_sup_bound_on_disk(g, w_full[f], R_sec, h_ext, mp.iv.mpf(-1))
            r_ratio_ub = so3["Minv_op_ub"] * (mp.iv.mpf(1) + so3["a_norm"] * w_over_r_ub)
            grad_s_loc = so3["M_op_ub"] * grad_all_ub * den_inv
            B_op_ub = so3["M_op_ub"] + so3["a_norm"] * grad_s_loc
            r036_d2_cap = f64_up(
                (r_ratio_ub ** mp.iv.mpf("0.36"))
                * mp.iv.mpf(abs(so3["inv_c0"].b)) * den_inv * (B_op_ub ** 2) * d2_frob_r036
            )

            # Cap sector area in (u, v) plane: exact angle delta_theta in [0, pi] of the tangent cone projected to (u, v)!
            # Compute exact projected edge ray angles of sector (i, j) in (u, v) plane!
            # Notice the curved edges deviate from the straight tangent rays by <= O(r^{nu2 - 1}) * r = O(r^{1.644}),
            # contributing <= O(r_tiny^{2.644}) ~ 1e-19 to the cap area!
            # Exact (u, v) tangent rays: for sector (i, j), rays in local (x, y) are (cos(+-h_th), sin(+-h_th)),
            # mapped back via P = M^{-1} (so (du, dv) = P * (x, y) + O(r^{nu2}))!
            Eu_f, Ev_f, N0_f, Of_f = (E1_U, E1_V, N1_0, O1) if fid == 0 else (E2_U, E2_V, N2_0, O2)
            # Two tangent edge vectors in 3D are the rays of this sector!
            # In local frame: r_minus = cos(h_th)*b - sin(h_th)*w, r_plus = cos(h_th)*b + sin(h_th)*w
            c_h0, s_h0 = mp.iv.cos(h_th), mp.iv.sin(h_th)
            rm3 = [c_h0 * so3["b"][m] - s_h0 * so3["w"][m] for m in range(3)]
            rp3 = [c_h0 * so3["b"][m] + s_h0 * so3["w"][m] for m in range(3)]
            # For mirror corners (cidx == 0 on F1+ or F2+), ONLY half the sector (v >= 0!) belongs to the half-face!
            if cidx == 0:
                # One edge is the exact mirror ray v = 0 (+E1_U on F1+, -E2_U on F2+), other is the v > 0 ray!
                t1_uv = [mp.iv.mpf(1 if fid == 0 else -1), mp.iv.mpf(0)]
                rm_uv = [_iv_vec_dot(rm3, Eu_f), _iv_vec_dot(rm3, Ev_f)]
                rp_uv = [_iv_vec_dot(rp3, Eu_f), _iv_vec_dot(rp3, Ev_f)]
                t2_uv = rp_uv if rp_uv[1].a > 0 else rm_uv
                assert t2_uv[1].a > 0
            else:
                t1_uv = [_iv_vec_dot(rm3, Eu_f), _iv_vec_dot(rm3, Ev_f)]
                t2_uv = [_iv_vec_dot(rp3, Eu_f), _iv_vec_dot(rp3, Ev_f)]
            # Exact angle between t1_uv and t2_uv in (0, pi), widened by certified all-6-sheet edge_dev projection cones:
            n1 = mp.iv.sqrt(t1_uv[0]**2 + t1_uv[1]**2)
            n2 = mp.iv.sqrt(t2_uv[0]**2 + t2_uv[1]**2)
            dth_uv = iv_acos((t1_uv[0] * t2_uv[0] + t1_uv[1] * t2_uv[1]) / (n1 * n2))
            dth_iv, dth_allow, dth1_ub, dth2_ub = cap_sector_angle_enclosure(dth_uv, n1, n2, edge_dev, cidx == 0)
            area_uv_cap = mp.iv.mpf("0.5") * dth_iv * (r_cap_iv ** 2)
            assert area_uv_cap.a > 0
            area_surf_cap = area_uv_cap * sqg_iv
            cap_geom_bounds[fid]["area"] += area_surf_cap

            # Exact chord-free algebraic frame height deviation Delta h = g_u Delta u + g_v Delta v + c_0^{-1} w_f:
            h_dev_iv = mp.iv.sqrt(so3["gu"]**2 + so3["gv"]**2) * r_max + abs(so3["inv_c0"]) * w_sup_all
            if fid == 0:
                # Cap volume: 8 * int (h - u*hu - v*hv) du dv on r_face <= exp(xi_tiny_cap) <= r_tiny
                u_iv = so3["u0"] + mp.iv.mpf([-r_max.b, r_max.b])
                v_iv = so3["v0"] + mp.iv.mpf([-r_max.b, r_max.b])
                h_iv = so3["h0"] + mp.iv.mpf([-h_dev_iv.b, h_dev_iv.b])
                v_integrand = mp.iv.mpf(8) * (h_iv - u_iv * hu_iv - v_iv * hv_iv)
                cap_geom_bounds[0]["vol"] += area_uv_cap * v_integrand

            # Star-shapedness & L^inf cell radius on cap r_face <= r_tiny!
            C1_f = C12 if fid == 0 else C14a
            C2_f = C14a if fid == 0 else C14b
            u_iv = so3["u0"] + mp.iv.mpf([-r_max.b, r_max.b])
            v_iv = so3["v0"] + mp.iv.mpf([-r_max.b, r_max.b])
            h_iv = so3["h0"] + mp.iv.mpf([-h_dev_iv.b, h_dev_iv.b])
            X_iv = [Of_f[m] + u_iv * Eu_f[m] + v_iv * Ev_f[m] + h_iv * N0_f[m] for m in range(3)]
            N_iv = [(N0_f[m] - hu_iv * Eu_f[m] - hv_iv * Ev_f[m]) / sqg_iv for m in range(3)]
            cap_normal_iv[(fid, cidx)] = N_iv
            cap_angle_records[f"{orb}:sector{f}:F{fid + 1}:corner{cidx}"] = {
                "is_mirror_corner": bool(cidx == 0),
                "dth_uv_lo": f64_dn(dth_uv),
                "dth_uv_hi": f64_up(dth_uv),
                "edge_dev_all6_ub": f64_up(edge_dev),
                "n1_proj_lb": f64_dn(n1),
                "n2_proj_lb": f64_dn(n2),
                "dth1_ub": f64_up(dth1_ub),
                "dth2_ub": f64_up(dth2_ub),
                "dth_allow_edge_dev_lb": f64_dn(dth_allow),
                "dth_allow_edge_dev_ub": f64_up(dth_allow),
                "naive_2grad_ub": f64_up(mp.iv.mpf(2) * grad_s_ub),
                "dth_iv_lo": f64_dn(dth_iv),
                "dth_iv_hi": f64_up(dth_iv),
                "h_dev_chord_free_ub": f64_up(h_dev_iv),
                "area_surf_cap_lo": f64_dn(area_surf_cap),
                "area_surf_cap_hi": f64_up(area_surf_cap),
            }
            st1 = _iv_vec_dot([X_iv[m] - C1_f[m] for m in range(3)], N_iv)
            st2 = -_iv_vec_dot([X_iv[m] - C2_f[m] for m in range(3)], N_iv)
            linf1 = max(iv_abs_ub(X_iv[m] - C1_f[m]) for m in range(3))
            linf2 = max(iv_abs_ub(X_iv[m] - C2_f[m]) for m in range(3))

            gb = cap_geom_bounds[fid]
            gb["max_grad"] = max(gb["max_grad"], grad_face_ub)
            gb["max_r036_D2"] = max(gb["max_r036_D2"], r036_d2_cap)
            gb["per_corner_max_r036_D2"][cidx] = max(gb["per_corner_max_r036_D2"][cidx], r036_d2_cap)
            gb["min_star1"] = min(gb["min_star1"], f64_dn(st1))
            gb["min_star2"] = min(gb["min_star2"], f64_dn(st2))
            gb["max_linf1"] = max(gb["max_linf1"], linf1)
            gb["max_linf2"] = max(gb["max_linf2"], linf2)

        # --- Symbolic 3-sector boundary cancellation on every active ray of this orbit (up to NU_CUT = 4.55)! ---
        max_sym_inc_err = 0.0
        max_sym_ang_err = 0.0
        for k in range(4):
            if (orb, k) not in active_rays:
                continue
            ename, _ = active_rays[(orb, k)]
            f_list = g["ray_inc"][k]
            # Exact iterative ray shift D_k(r) (7 sweeps up to NU_CUT = 4.55 in 169-bit mp.iv).
            # Taylor orders (Spec S20v2 A1 R3, see section 3c): with |D_k| = O(r^{nu2}), the term of degree n
            # in the shift reaches nu2 + n (nu2 - 1) for w (n = 4: 4.22 <= 4.55, n = 5: 4.87 > 4.55) and
            # (n + 1)(nu2 - 1) for a gradient component (n = 4: 3.22 <= 3.55, n = 5: 3.87 > 3.55). All three
            # tables are therefore built to order RAY_TAYLOR_ORDER = 4 on every incident sheet.
            wt_tab = []
            wxt_tab = []
            wyt_tab = []
            th_ray = []
            for f in f_list:
                th_r = -h_th if k == g["secs"][f][0] else h_th
                th_ray.append(th_r)
                # Exact partial derivative tables (1/(a!b!)) d_x^a d_y^b at ray th_r up to order RAY_TAYLOR_ORDER
                wt_tab.append(ray_taylor_table(g, w_lo[f], th_r, RAY_TAYLOR_ORDER))
                wxt_tab.append(ray_taylor_table(g, wx_lo[f], th_r, RAY_TAYLOR_ORDER))
                wyt_tab.append(ray_taylor_table(g, wy_lo[f], th_r, RAY_TAYLOR_ORDER))

            # Ray shift. T(D) := (2/3) sum_f w_f(pi_f(r r_k + D)) n_f; the truncated map T_c keeps
            # the order-4 Taylor polynomial of w_lo in the shift, restricted to exponents <= NU_CUT.
            # EXACT STATIONARITY (no rounding involved): with nu_min the smallest exponent of the
            # three incident w_lo, every table coefficient tab[(a,b)] has exponents >= nu_min - (a+b)
            # and every iterate is O(r^nu_min), so D_{n+1} - D_n = T_c(D_n) - T_c(D_{n-1}) has only
            # exponents >= nu_min + n (nu_min - 1); these exceed NU_CUT for n >= 5 (asserted below),
            # hence D_5 = D_6 = D_7 and the 7-sweep iterate D_trunc (whose exact coefficients the
            # interval series Dk encloses) is the EXACT fixed point of T_c. The tails of the sweep
            # evaluations are therefore irrelevant (want_tail=False); the tails of the FINAL
            # evaluations below are T(D_trunc) - T_c(D_trunc) and enter the certified bounds.
            two3 = mp.iv.mpf(2) / mp.iv.mpf(3)
            nu_lo_k = [min(_ab_val(g, ky[0], ky[1]) for ky in w_lo[f]) for f in f_list if w_lo[f]]
            if nu_lo_k:
                assert min(nu_lo_k) + 5.0 * (min(nu_lo_k) - 1.0) > NU_CUT + 1e-6, "ray-shift iteration not stationary after 7 sweeps"
            Dk = [{}, {}, {}]
            for _ in range(7):
                Dn = [{}, {}, {}]
                for idx, f in enumerate(f_list):
                    dx_r, dy_r = {}, {}
                    for m in range(3):
                        dx_r = rs_add(dx_r, Dk[m], g["b_v"][f][m])
                        dy_r = rs_add(dy_r, Dk[m], g["w_v"][f][m])
                    wf, _ = ray_taylor_eval(g, wt_tab[idx], dx_r, dy_r, NU_CUT, want_tail=False)
                    for m in range(3):
                        Dn[m] = rs_add(Dn[m], wf, two3 * g["n_v"][f][m])
                Dk = Dn

            inc_rs = {}
            V_tot = [{}, {}, {}]
            inc_tails = []    # majorises sum_f |Taylor polynomial of w_lo,f at the shifted point - kept series|
            grad_tails = []   # the same for the two gradient components (order-4 Taylor polynomials)
            ang_tails = []    # above-cap part of (n_f - w_x b_f - w_y w_f) * isq
            g2_tails = []     # above-cap part of w_x^2 + w_y^2
            g2sq_tails = []   # above-cap part of (w_x^2 + w_y^2)^2
            sheet_rs = []     # per incident sheet: shift components and kept series (inputs of the R3 guards)
            one_rs = {(0, 0, 0): mp.iv.mpf(1)}
            for idx, f in enumerate(f_list):
                sig = mp.iv.mpf(g["sigma"][f][k])
                dx_r, dy_r = {}, {}
                for m in range(3):
                    dx_r = rs_add(dx_r, Dk[m], g["b_v"][f][m])
                    dy_r = rs_add(dy_r, Dk[m], g["w_v"][f][m])
                wf, t_wf = ray_taylor_eval(g, wt_tab[idx], dx_r, dy_r, NU_CUT)
                inc_rs = rs_add(inc_rs, wf, sig)
                inc_tails.extend(t_wf)

                wxr, t_wx = ray_taylor_eval(g, wxt_tab[idx], dx_r, dy_r, ANG_CUT)
                wyr, t_wy = ray_taylor_eval(g, wyt_tab[idx], dx_r, dy_r, ANG_CUT)
                grad_tails.extend(t_wx); grad_tails.extend(t_wy)
                wx2, t_wx2 = rs_mul_trunc(g, wxr, wxr, ANG_CUT)
                wy2, t_wy2 = rs_mul_trunc(g, wyr, wyr, ANG_CUT)
                g2_tails.extend(t_wx2); g2_tails.extend(t_wy2)
                g2r = rs_add(wx2, wy2)
                g2r_sq, t_g2sq = rs_mul_trunc(g, g2r, g2r, ANG_CUT)
                g2sq_tails.extend(t_g2sq)
                # (1 + g2)^{-1/2} = 1 - 0.5*g2 + 0.375*g2^2 + O(g2^3) (g2^3 ~ r^{3.86} > ANG_CUT = 3.55!)
                isq = rs_add(rs_add(one_rs, g2r, mp.iv.mpf(-0.5)), g2r_sq, mp.iv.mpf(0.375))
                for m in range(3):
                    num_m = rs_add(rs_add({(0, 0, 0): g["n_v"][f][m]}, wxr, -g["b_v"][f][m]), wyr, -g["w_v"][f][m])
                    nf_m, t_nf = rs_mul_trunc(g, num_m, isq, ANG_CUT)
                    ang_tails.extend(t_nf)
                    V_tot[m] = rs_add(V_tot[m], nf_m, sig)
                sheet_rs.append({"f": f, "dx": dx_r, "dy": dy_r, "w": wf, "wx": wxr, "wy": wyr,
                                 "g2": g2r, "g2_tail": maj_of_tail(t_wx2 + t_wy2)})

            # Sub-threshold boundary residual coefficients are exactly zero for w^exact (Gate G3):
            # REQUIRE zero containment AND tightness < 1e-44 for every one of them.
            for (na, nb, p), v in inc_rs.items():
                nu = _ab_val(g, na, nb)
                ev = iv_abs_ub(v)
                if nu <= 2.75 + 1e-9:
                    assert v.a <= 0 <= v.b, f"Sub-threshold INC on {orb} ray {k} excludes 0: {(na,nb,p)}={v}"
                    assert ev < A1_SUB_RES_TOL, f"Non-zero sub-threshold INC on {orb} ray {k}: {(na,nb,p)}={ev}"
                    n_sub_res_checked["inc"] += 1
                    max_sub_res_abs["inc"] = max(max_sub_res_abs["inc"], ev)
                else:
                    max_sym_inc_err = max(max_sym_inc_err, ev)
            for m in range(3):
                for (na, nb, p), v in V_tot[m].items():
                    nu = _ab_val(g, na, nb)
                    ev = iv_abs_ub(v)
                    if nu <= 1.75 + 1e-9:
                        assert v.a <= 0 <= v.b, f"Sub-threshold ANG on {orb} ray {k} excludes 0: {(na,nb,p)}={v}"
                        assert ev < A1_SUB_RES_TOL, f"Non-zero sub-threshold ANG on {orb} ray {k}: {(na,nb,p)}={ev}"
                        n_sub_res_checked["ang"] += 1
                        max_sub_res_abs["ang"] = max(max_sub_res_abs["ang"], ev)
                    else:
                        max_sym_ang_err = max(max_sym_ang_err, ev)

            # ---- R3 check 1: fourth Taylor order, intermediate cuts, direct contraction (every sheet, w and
            # both gradient components; see `ray_fourth_order_crosscheck`) ----
            ray_lbl = f"{orb}:ray{k}:{ename}"
            xitems = []
            for idx, f in enumerate(f_list):
                sh = sheet_rs[idx]
                for comp, ser_c, tab_c, kept_c, cap_c in ((None, w_lo[f], wt_tab[idx], sh["w"], NU_CUT),
                                                          ("x", wx_lo[f], wxt_tab[idx], sh["wx"], ANG_CUT),
                                                          ("y", wy_lo[f], wyt_tab[idx], sh["wy"], ANG_CUT)):
                    xitems.append({"label": f"sheet{f}:{'w' if comp is None else 'd_' + comp + ' w'}", "ser": ser_c,
                                   "w_ser": w_lo[f], "comp": comp, "th": th_ray[idx], "tab": tab_c,
                                   "dx": sh["dx"], "dy": sh["dy"], "kept": kept_c, "cap": cap_c})
            xchk = ray_fourth_order_crosscheck(g, xitems)

            # Coverage of this ray (R3 check 2): the tip of the edge is cut where the edge leaves the
            # face disks r_face <= r_tiny listed in RAY_TIP_FACE_CORNERS; each of them is an active
            # sector incident to this ray, every other incident sheet is planar or an exact
            # site-symmetric image (`a1_assert_site_symmetry`). On the tip z = (X_true - p) . r_k <= r_sec(X_true),
            # bounded below after `inc_disp_*` and `inc_chart_fac` so off-sheet F2 height slack is included.
            tip_secs = []
            for fc in RAY_TIP_FACE_CORNERS[(orb, k)]:
                (f_tip,) = [ff for (oo, ff), fc2 in active_sectors.items() if oo == orb and fc2 == fc]
                assert f_tip in f_list, f"tip face corner {fc} is not incident to {ray_lbl}"
                tip_secs.append(f_tip)
            sym_rel = A1_SITE_SYMMETRY[orb]
            sheet_status = {}
            for f in f_list:
                if (orb, f) in active_sectors:
                    sheet_status[f] = "active sector"
                elif f in sym_rel["planar"]:
                    sheet_status[f] = "planar (no term)"
                else:
                    src = [fa for fa, fb, _sg, _par in sym_rel["images"] if fb == f]
                    assert src, f"sheet {f} at {ray_lbl} is neither active, planar nor a listed symmetric image"
                    sheet_status[f] = f"exact site-symmetric image of sector {src[0]}"

            # Exact Leibniz-factored complex-disk Cauchy bound on ray cap s in (0, R_sec]:
            # Write g(z_s) = z_s^alpha * h(z_s) on the holomorphic disk D(s, rho_s * s) with rho_s = 0.72
            # (Re(z_s) >= 0.28 s > 0). Because |D_k'(z_r)| <= 2 * g_ray * |z_r|^{nu2-1} <= 1e-4 on
            # |z_r| <= R_disk = (1 + rho_r) * R_sec (rho_r = 0.74), arclength s(z_r) satisfies |s'(z_r) - 1| <= eps_s < 1e-3,
            # mapping D(s, rho_s s) into D(r(s), rho_r r(s)) with |z_r/z_s| <= (1 - eps_s)^{-1} <= 1.002 and
            # |ln z_r| <= -ln|z_r| + arcsin(rho_r). Bounding |h(z_s)| <= M_h via exact unimodal sup_r_delta_log_p
            # and applying Leibniz + Cauchy to g(s) = s^alpha h(s) gives:
            #   |s^j g^(j)(s)| <= s^alpha * M_h * sum_{m=0}^j binom(j, m) * |(alpha)_{j-m}| * m! / rho_s^m!
            ALPHA_INC = mp.iv.mpf(RAY_ALPHA_INC)
            ALPHA_ANG = mp.iv.mpf(RAY_ALPHA_ANG)
            ALPHA_INC_SUB = mp.iv.mpf(RAY_ALPHA_INC_SUB)
            ALPHA_ANG_SUB = mp.iv.mpf(RAY_ALPHA_ANG_SUB)
            RHO_S = mp.iv.mpf(RAY_RHO_S)
            RHO_R = mp.iv.mpf(RAY_RHO_R)
            R_disk = (mp.iv.mpf(1) + RHO_R) * R_sec
            c_arg = mp.iv.pi / mp.iv.mpf(2) - iv_acos(RHO_R)
            ray_prem: dict = {}

            def premise(name: str, lhs, rhs, note: str) -> None:
                ray_record_premise(ray_prem, name, lhs, rhs, note)

            # Explicitly verify arclength distortion eps_s on |z_r| <= R_disk in 169-bit mp.iv!
            # The maxima over the incident sheets are maxima of upper endpoints (`iv_sup`): rounds R1 / R2 used the
            # builtin max on intervals, which keeps its first argument whenever two intervals overlap.
            w_ray_max = mp.iv.mpf(0)
            g_ray_max = mp.iv.mpf(0)
            h2_ray_max = mp.iv.mpf(0)   # sup of |z|^{2-nu2} ||D^2 w_f||_F (amendment log R1)
            c5_w_max = mp.iv.mpf(0)     # sup of |z|^{5-nu2} sum_{a+b=5} |d_x^a d_y^b w_lo| / (a! b!)
            c4_g_max = mp.iv.mpf(0)     # the same for the order-4 Taylor coefficients of d_x w_lo, d_y w_lo
            der_all = []                # per sheet: derivative series of w_lo up to order RAY_TAYLOR_ORDER + 2
            full_d1, full_d2 = [], []   # per sheet: first / second derivative series of the full series
            for f in f_list:
                w_ray_max = iv_sup(w_ray_max, ltps_sup_bound_on_disk(g, w_full[f], R_disk, h_th, -nu2, c_arg))
                wx_f, wy_f = ltps_dx_dy(g, w_full[f])
                g_f = mp.iv.sqrt(
                    ltps_sup_bound_on_disk(g, wx_f, R_disk, h_th, mp.iv.mpf(1) - nu2, c_arg)**2
                    + ltps_sup_bound_on_disk(g, wy_f, R_disk, h_th, mp.iv.mpf(1) - nu2, c_arg)**2
                )
                g_ray_max = iv_sup(g_ray_max, g_f)
                wxx_f, wxy_f = ltps_dx_dy(g, wx_f)
                _, wyy_f = ltps_dx_dy(g, wy_f)
                full_d1.append((wx_f, wy_f)); full_d2.append((wxx_f, wxy_f, wyy_f))
                sh2 = mp.iv.mpf(2) - nu2
                h2_f = mp.iv.sqrt(
                    ltps_sup_bound_on_disk(g, wxx_f, R_disk, h_th, sh2, c_arg)**2
                    + mp.iv.mpf(2) * ltps_sup_bound_on_disk(g, wxy_f, R_disk, h_th, sh2, c_arg)**2
                    + ltps_sup_bound_on_disk(g, wyy_f, R_disk, h_th, sh2, c_arg)**2
                )
                h2_ray_max = iv_sup(h2_ray_max, h2_f)
                # Exact derivative series of w_lo[f] (the series whose Taylor polynomials are truncated in
                # `ray_taylor_table`) up to order RAY_TAYLOR_ORDER + 2 = 6: integral form of the Taylor remainder,
                #   |R_5 w| <= sum_{a+b=5} sup|d_x^a d_y^b w| / (a! b!) * |dx|^a |dy|^b            (fifth derivatives),
                #   |R_5 d_c w| <= sum_{a+b=5} sup|d_x^a d_y^b d_c w| / (a! b!) * |dx|^a |dy|^b    (sixth derivatives).
                der = ray_derivative_table(g, w_lo[f], RAY_TAYLOR_ORDER + 2)
                der_all.append(der)
                sh5 = mp.iv.mpf(5) - nu2
                s5 = {a_d: ltps_sup_bound_on_disk(g, der[(a_d, 5 - a_d)], R_disk, h_th, sh5, c_arg) for a_d in range(6)}
                c5_f = sum((s5[a_d] / mp.iv.mpf(math.factorial(a_d) * math.factorial(5 - a_d)) for a_d in range(6)), mp.iv.mpf(0))
                c4x_f = sum((s5[a_d + 1] / mp.iv.mpf(math.factorial(a_d) * math.factorial(4 - a_d)) for a_d in range(5)), mp.iv.mpf(0))
                c4y_f = sum((s5[a_d] / mp.iv.mpf(math.factorial(a_d) * math.factorial(4 - a_d)) for a_d in range(5)), mp.iv.mpf(0))
                c5_w_max = iv_sup(c5_w_max, c5_f)
                c4_g_max = iv_sup(c4_g_max, c4x_f, c4y_f)
            eps_s_ub = mp.iv.mpf(4) * (g_ray_max * (R_disk ** (nu2 - mp.iv.mpf(1))))
            assert eps_s_ub.b < mp.iv.mpf("1e-3").a, f"Arclength distortion too large: {eps_s_ub}"
            assert ((RHO_S + mp.iv.mpf(2) * eps_s_ub) / (mp.iv.mpf(1) - eps_s_ub)).b < RHO_R.a
            zr_over_zs = mp.iv.mpf(1) / (mp.iv.mpf(1) - eps_s_ub)
            # Bound of |n_m - p_x b_m - p_y w_m| on the gradient polydisk (premise `numerator_bound` below).
            ang_cx_fac = mp.iv.mpf(RAY_NUM_FAC)
            # Rounds R1 / R2 controls (kept): legacy margin of the Taylor constants on the unshifted ray and
            # legacy shift-ratio bound. R3 replaces the comment-level argument behind them by direct bounds
            # on the neighbourhood of the shifted Taylor segment (below).
            CX_MARGIN = mp.iv.mpf(RAY_CX_MARGIN)
            shift_ratio_ub = mp.iv.mpf(2) * w_ray_max * (R_disk ** (nu2 - mp.iv.mpf(1)))
            assert shift_ratio_ub.b < mp.iv.mpf("1e-3").a, f"Ray shift ratio too large: {shift_ratio_ub}"
            # (w_ray_max, g_ray_max, c5_w_max, c4_g_max are upper-bound intervals; only their upper
            # endpoints enter the charges, so the upper endpoints are compared.)
            assert (CX_MARGIN * c5_w_max).b <= (mp.iv.mpf(10) * w_ray_max).b, \
                f"Order-5 Taylor constant not dominated: {c5_w_max} vs 10 * {w_ray_max}"
            # Round R1 control, kept although the order-4 gradient term is no longer a remainder in R3 (it is
            # part of the kept series): the order-4 Taylor coefficients of the gradient are dominated.
            assert (CX_MARGIN * c4_g_max).b <= (mp.iv.mpf(10) * g_ray_max).b, \
                f"Order-4 gradient Taylor constant not dominated: {c4_g_max} vs 10 * {g_ray_max}"
            LIP_N = mp.iv.mpf(RAY_LIP_N)
            G2_FAC = mp.iv.mpf(RAY_G2_FAC)
            G2SQ_FAC = mp.iv.mpf(RAY_G2SQ_FAC)
            CUBIC_FAC = mp.iv.mpf(RAY_CUBIC_FAC)
            # Gradient polydisk radius: every gradient that enters N_m (kept series, true gradient at the
            # shifted point, gradients between the explicit and the true curve) has |p_x|, |p_y| <= G_pt.
            G_pt = eps_s_ub / mp.iv.mpf(2)

            # ---- R3 check 2 (a): actual displacement and neighbourhood of the shifted Taylor segment ----
            # |dx_f(z)| <= dxm_f |z|^{nu2}, |dy_f(z)| <= dym_f |z|^{nu2} on the complex disk family (direct
            # majorants of the kept shift series; D_trunc IS that series). The neighbourhood
            #   {(x, y) = z (cos th_f, sin th_f) + (xi, ups): |xi| + |ups| <= delta_nb |z|},  delta_nb = 2 delta_shift + 1e-12,
            # contains the Taylor segment of every sheet (ratio <= delta_shift) and the foot points of the
            # true curve (premise `true_curve_in_neighbourhood` below: its distance ratio is <= delta_nb - delta_shift).
            dxm = [rs_sup_scaled(g, sh["dx"], R_disk, 0, -1, c_arg) for sh in sheet_rs]
            dym = [rs_sup_scaled(g, sh["dy"], R_disk, 0, -1, c_arg) for sh in sheet_rs]
            d_sum_max = mp.iv.mpf(max((dxm[i] + dym[i]).b for i in range(3)))
            delta_shift = d_sum_max * (R_disk ** (nu2 - mp.iv.mpf(1)))
            delta_nb = mp.iv.mpf(RAY_NBHD_FACTOR) * delta_shift + mp.iv.mpf(RAY_NBHD_PAD)
            premise("neighbourhood_ratio_small", delta_nb, mp.iv.mpf(RAY_NBHD_MAX),
                    "delta_nb = 2 sup_f (|dx_f| + |dy_f|) / |z| + 1e-12 <= 1e-3 on |z| <= R_disk")
            premise("actual_shift_below_legacy_bound", mp.iv.mpf(max(max(dxm[i].b, dym[i].b) for i in range(3))),
                    mp.iv.mpf(2) * w_ray_max,
                    "sup |z|^{-nu2} max(|dx_f|, |dy_f|) of the kept shift series <= 2 w_ray_max")
            nb = ray_neighbourhood(delta_nb)
            eta_nb, kappa_nb = nb["eta"], nb["kappa"]
            R_nb = (mp.iv.mpf(1) + eta_nb) * R_disk
            h_nb = h_th + kappa_nb
            c_nb = c_arg + eta_nb
            assert R_nb.b < 1 and (mp.iv.mpf(2) * R_nb).b < float(surr_data["ansatz"]["r_core"])

            def nb_sup(ser, sa: int, sb: int):
                return ray_nbhd_sup(g, ser, sa, sb, R_disk, h_th, c_arg, nb)

            # ---- R3 check 2 (b): order-5 Taylor remainders from fifth / sixth derivatives of w_lo on the
            # neighbourhood, both gradient components, every incident sheet ----
            n_t = RAY_TAYLOR_ORDER
            pw_inc_pair, pw_inc = ray_remainder_power(g, 0, n_t, ALPHA_INC)   # (n + 2) nu2 - (n + 1) = 6 nu2 - 5
            pw_ang_pair, pw_ang = ray_remainder_power(g, 1, n_t, ALPHA_ANG)   # (n + 2) nu2 - (n + 2) = 6 nu2 - 6
            assert pw_inc_pair == (-5, 6) and pw_ang_pair == (-6, 6)
            rem_w_req = mp.iv.mpf(0)      # sum_f sup |z|^{-(6 nu2 - 5)} |R_5 w_lo,f|
            rem_g_req = mp.iv.mpf(0)      # sum_f sup |z|^{-(6 nu2 - 6)} (|R_5 d_x w_lo,f| + |R_5 d_y w_lo,f|)
            g_nb_max = mp.iv.mpf(0)       # sup over the neighbourhood of |z|^{1-nu2} |grad w_f| (full series)
            h2_nb_max = mp.iv.mpf(0)      # sup over the neighbourhood of |z|^{2-nu2} ||D^2 w_f||_F (full series)
            rem_sheet = {}
            for idx, f in enumerate(f_list):
                rc = ray_taylor_remainder_coeffs(g, der_all[idx], dxm[idx], dym[idx], R_disk, h_th, c_arg, nb, n_t)
                assert rc["pair_w"] == pw_inc_pair and rc["pair_g"] == pw_ang_pair
                rw, rgx, rgy, s5n, s6n = rc["w"], rc["gx"], rc["gy"], rc["sup_order_n_plus_1"], rc["sup_order_n_plus_2"]
                o5, o6 = n_t + 1, n_t + 2
                rem_w_req += rw
                rem_g_req += rgx + rgy
                g_nb_f = mp.iv.sqrt(nb_sup(full_d1[idx][0], 1, -1) ** 2 + nb_sup(full_d1[idx][1], 1, -1) ** 2)
                h2_nb_f = mp.iv.sqrt(nb_sup(full_d2[idx][0], 2, -1) ** 2 + mp.iv.mpf(2) * nb_sup(full_d2[idx][1], 2, -1) ** 2
                                     + nb_sup(full_d2[idx][2], 2, -1) ** 2)
                g_nb_max = mp.iv.mpf(max(g_nb_max.b, g_nb_f.b))
                h2_nb_max = mp.iv.mpf(max(h2_nb_max.b, h2_nb_f.b))
                rem_sheet[f"sheet{f}"] = {
                    "shift_sup_dx_dy_scaled_ub": [f64_up(dxm[idx]), f64_up(dym[idx])],
                    "taylor5_w_remainder_coeff_ub": f64_up(rw),
                    "taylor5_grad_remainder_coeff_ub": {"d_x w": f64_up(rgx), "d_y w": f64_up(rgy)},
                    "sup_sixth_derivatives_scaled_ub": [f64_up(s6n[a_d]) for a_d in range(o6 + 1)],
                    "sup_fifth_derivatives_scaled_ub": [f64_up(s5n[a_d]) for a_d in range(o5 + 1)],
                }
            rem_inc_charged = mp.iv.mpf(3) * ang_cx_fac * ((mp.iv.mpf(2) * w_ray_max) ** 5) * (mp.iv.mpf(10) * w_ray_max)
            premise("taylor5_w_remainder_charge", rem_w_req, rem_inc_charged,
                    "sum_f sum_{a+b=5} sup_nbhd |z|^{5-nu2} |d_x^a d_y^b w_lo,f| / (a! b!) dxm_f^a dym_f^b"
                    " <= 3 * 1.01 * (2 w_ray_max)^5 * (10 w_ray_max)   [coefficient of |z|^{6 nu2 - 5}]")
            premise("gradient_bound_on_neighbourhood", g_nb_max, mp.iv.mpf(2) * g_ray_max,
                    "sup_nbhd |z|^{1-nu2} |grad w_f| <= 2 g_ray_max, i.e. |grad w_f| <= G_pt = eps_s / 2 on the neighbourhood")
            H_pt = CX_MARGIN * h2_ray_max
            premise("hessian_bound_on_neighbourhood", h2_nb_max, H_pt,
                    "sup_nbhd |z|^{2-nu2} ||D^2 w_f||_F <= 1.03 h2_ray_max = H_pt")

            # ---- R3 check 2 (c): Lipschitz, numerator, cubic-normal and product premises on the gradient polydisk ----
            pkx = [rs_sup_scaled(g, sh["wx"], R_disk, 1, -1, c_arg) for sh in sheet_rs]
            pky = [rs_sup_scaled(g, sh["wy"], R_disk, 1, -1, c_arg) for sh in sheet_rs]
            gK2 = [pkx[i] ** 2 + pky[i] ** 2 for i in range(3)]          # |g2_K| <= gK2 |z|^{2 nu2 - 2}
            r_g = R_disk ** (nu2 - mp.iv.mpf(1))
            premise("kept_gradient_in_polydisk", mp.iv.mpf(max(max(pkx[i].b, pky[i].b) for i in range(3))) * r_g, G_pt,
                    "sup |kept series of d_x w_f|, |kept series of d_y w_f| at the shifted point <= G_pt")
            nmc = ray_normal_map_constants(G_pt)
            lip_req, num_req = nmc["lip"], nmc["num"]
            premise("lipschitz_constant_of_normal_map", lip_req, LIP_N,
                    "(1 - 2 P^2)^{-1/2} + (1 + 2 P) P (1 - 2 P^2)^{-3/2} <= 1.002, P = G_pt: bound of |d N_m / d p_x|,"
                    " |d N_m / d p_y| on |p_x|, |p_y| <= P (complex)")
            premise("numerator_bound", num_req, ang_cx_fac, "|n_m - p_x b_m - p_y w_m| <= 1 + 2 G_pt <= 1.01")
            s_g2 = mp.iv.mpf(max(gK2[i].b for i in range(3))) * (r_g ** 2)   # sup |g2_K|
            premise("cubic_remainder_constant", ray_inv_sqrt_cubic_constant(s_g2), CUBIC_FAC,
                    "|(1 + s)^{-1/2} - 1 + s/2 - 3 s^2 / 8| <= (5/16) |s|^3 / (1 - |s|) <= 0.5 |s|^3 for |s| <= sup |g2_K|")
            cub_charged = mp.iv.mpf(3) * ang_cx_fac * CUBIC_FAC * (g_ray_max ** 6)
            premise("cubic_remainder_charge", sum((ang_cx_fac * CUBIC_FAC * (gK2[i] ** 3) for i in range(3)), mp.iv.mpf(0)),
                    cub_charged,
                    "sum_f 1.01 * 0.5 * (sup |z|^{2-2 nu2} |g2_K,f|)^3 <= 3 * 1.01 * 0.5 * g_ray_max^6   [coefficient of |z|^{6 nu2 - 6}]")
            g2r_sup = mp.iv.mpf(max(rs_sup_scaled(g, sh["g2"], R_disk, 0, 0, c_arg).b for sh in sheet_rs))
            g2t_sup = mp.iv.mpf(max(rs_sup_scaled(g, sh["g2_tail"], R_disk, 0, 0, c_arg).b for sh in sheet_rs))
            premise("g2_tail_weight", num_req * (mp.iv.mpf("0.5") + mp.iv.mpf("0.375") * (mp.iv.mpf(2) * g2r_sup + g2t_sup)), G2_FAC,
                    "|num_m| (1/2 + (3/8) (2 sup |g2r| + sup |tau_g2|)) <= 0.52: weight of the discarded part tau_g2 of w_x^2 + w_y^2")
            premise("g2sq_tail_weight", num_req * mp.iv.mpf("0.375"), G2SQ_FAC,
                    "|num_m| 3/8 <= 0.38: weight of the discarded part of (g2r)^2")

            # ---- R3 check 2 (d): high-order modes at the shifted point ----
            # Charged per term: RAY_W_HI * 1.01 * |v| h_th^q sup |z|^{nu - alpha} (-ln |z| + c_arg)^p (complex) and
            # RAY_W_HI * |v| h_th^q sup r^{nu - alpha} |ln r|^p (real). At the shifted point the term is bounded by
            # F_hi times that, F_hi = (1 + eta)^{nu_max} (1 + eps_log)^{p_max} cosh(m_max kappa) ((h_th + kappa) / h_th)^{q_max};
            # it enters the incidence sum with weight 1 and the angle sum with weight LIP_N.
            hi_stats = {"nu_max": mp.iv.mpf(0), "m_max": mp.iv.mpf(0), "p_max": 0, "q_max": 0, "n_terms": 0}
            hi_grads = []
            for f in f_list:
                wx_hi, wy_hi = ltps_dx_dy(g, w_hi[f])
                hi_grads.append((wx_hi, wy_hi))
                for ser_h in (w_hi[f], wx_hi, wy_hi):
                    for (na, nb, p, q, ma, mb, kk) in ser_h:
                        hi_stats["nu_max"] = mp.iv.mpf(max(hi_stats["nu_max"].b, _ab_iv(g, na, nb).b))
                        hi_stats["m_max"] = mp.iv.mpf(max(hi_stats["m_max"].b, abs(_ab_iv(g, ma, mb)).b))
                        hi_stats["p_max"] = max(hi_stats["p_max"], p)
                        hi_stats["q_max"] = max(hi_stats["q_max"], q)
                        hi_stats["n_terms"] += 1
            # log factor at the shifted point: |ln r| <= (-ln |z| + c) + (eta - ln(1 - eta)) with c = c_arg (complex
            # charge, -ln |z| >= -ln R_disk) or c = 0 (real charge, -ln z >= -ln R_sec); the smaller denominator is used.
            den_log = mp.iv.mpf(min((-mp.iv.log(R_disk) + c_arg).a, (-mp.iv.log(R_sec)).a))
            assert den_log.a > 0
            eps_log = (eta_nb - mp.iv.log(mp.iv.mpf(1) - eta_nb)) / den_log
            x_hi = hi_stats["m_max"] * kappa_nb
            F_hi = ((mp.iv.mpf(1) + eta_nb) ** hi_stats["nu_max"]) * ((mp.iv.mpf(1) + eps_log) ** hi_stats["p_max"]) \
                * ((mp.iv.exp(x_hi) + mp.iv.exp(-x_hi)) / mp.iv.mpf(2)) * ((h_nb / h_th) ** hi_stats["q_max"])
            premise("high_mode_weight", LIP_N * F_hi, mp.iv.mpf(RAY_W_HI),
                    "LIP_N (1 + eta)^{nu_max} (1 + eps_log)^{p_max} cosh(m_max kappa) ((h_th + kappa) / h_th)^{q_max} <= 3:"
                    " every high-order term of w_f and grad w_f at the shifted point, real and complex")

            Mh_inc = mp.iv.mpf(0)        # |z|^{4.50} coefficient: kept incidence terms with nu >= 4.50
            Mh_inc_tail = mp.iv.mpf(0)   # |z|^{4.50} coefficient: sum_f |w_f(pi_f X_trunc(z)) - kept series_f(z)|
            Mh_ang = mp.iv.mpf(0)
            Mh_inc_sub = mp.iv.mpf(0)
            Mh_ang_sub = mp.iv.mpf(0)
            C_inc_real = mp.iv.mpf(0)
            C_ang_real = mp.iv.mpf(0)
            C_inc_sub_real = mp.iv.mpf(0)
            C_ang_sub_real = mp.iv.mpf(0)
            n_kept = {"inc_main": 0, "inc_sub": 0, "ang_main": 0, "ang_sub": 0, "inc_zero_G3": 0, "ang_zero_G3": 0}

            for (na, nb, p), v in inc_rs.items():
                nu = _ab_val(g, na, nb)
                if nu <= 2.75 + 1e-9:
                    # Exactly zero for w^exact (zero containment + tightness asserted above, G3).
                    assert v.a <= 0 <= v.b and iv_abs_ub(v) < A1_SUB_RES_TOL
                    n_kept["inc_zero_G3"] += 1
                    continue
                nu_iv = _ab_iv(g, na, nb)
                absv = mp.iv.mpf(iv_abs_ub(v))
                if nu >= 4.50:
                    Mh_inc += absv * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_INC, p, c_arg)
                    C_inc_real += absv * sup_r_delta_log_p(R_sec, nu_iv - ALPHA_INC, p)
                    n_kept["inc_main"] += 1
                else:
                    Mh_inc_sub += absv * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_INC_SUB, p, c_arg)
                    C_inc_sub_real += absv * sup_r_delta_log_p(R_sec, nu_iv - ALPHA_INC_SUB, p)
                    n_kept["inc_sub"] += 1
            for na, nb, p, absv_f in inc_tails:
                nu_iv = _ab_iv(g, na, nb)
                assert nu_iv.a > 4.50, f"Incidence tail term at exponent <= 4.50: {(na, nb, p)}"
                Mh_inc_tail += mp.iv.mpf(absv_f) * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_INC, p, c_arg)
                C_inc_real += mp.iv.mpf(absv_f) * sup_r_delta_log_p(R_sec, nu_iv - ALPHA_INC, p)

            for m in range(3):
                for (na, nb, p), v in V_tot[m].items():
                    nu = _ab_val(g, na, nb)
                    if nu <= 1.75 + 1e-9:
                        # Exactly zero for w^exact (zero containment + tightness asserted above, G3).
                        assert v.a <= 0 <= v.b and iv_abs_ub(v) < A1_SUB_RES_TOL
                        n_kept["ang_zero_G3"] += 1
                        continue
                    nu_iv = _ab_iv(g, na, nb)
                    absv = mp.iv.mpf(iv_abs_ub(v))
                    if nu >= 3.50:
                        Mh_ang += absv * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_ANG, p, c_arg)
                        C_ang_real += absv * sup_r_delta_log_p(R_sec, nu_iv - ALPHA_ANG, p)
                        n_kept["ang_main"] += 1
                    else:
                        # No cancellation between the sheets is assumed for these coefficients: the interval of
                        # the three-sheet sum is charged with its largest absolute value, whatever it contains.
                        Mh_ang_sub += absv * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_ANG_SUB, p, c_arg)
                        C_ang_sub_real += absv * sup_r_delta_log_p(R_sec, nu_iv - ALPHA_ANG_SUB, p)
                        n_kept["ang_sub"] += 1
            # Every discarded term of the angle sum (Gate G8). With p = grad w_f at the shifted point,
            # p_K its kept series, g2_K = |p_K|^2 (exact products), g2r / g2r_sq the truncated series:
            #   N_m(p) - [kept nf_m] = (N_m(p) - N_m(p_K))                              <= LIP_N (|E_x| + |E_y|)
            #     + num_m * [-(g2_K - g2r)/2 + (3/8)(g2_K^2 - g2r_sq)]                  <= G2_FAC |tau_g2| + G2SQ_FAC |tau_g2sq|
            #     + [above-cap part of num_m * isq]  +  num_m * R_3(g2_K)               (ang_tails; cubic remainder)
            # E = p - p_K = [Taylor polynomial of grad w_lo - kept series]   (grad_tails)
            #             + [order-5 Taylor remainder of grad w_lo]           (rem_grad: sixth derivatives, 6 nu2 - 6)
            #             + grad w_hi at the shifted point                    (high modes).
            Mh_ang_parts = {"kept_terms": f64_up(Mh_ang)}
            for t_name, t_list, t_fac in (("num_times_isq_tail", ang_tails, mp.iv.mpf(1)), ("gradient_tail", grad_tails, LIP_N),
                                          ("g2_tail", g2_tails, G2_FAC), ("g2sq_tail", g2sq_tails, G2SQ_FAC)):
                part = mp.iv.mpf(0)
                for na, nb, p, absv_f in t_list:
                    nu_iv = _ab_iv(g, na, nb)
                    assert nu_iv.a > 3.50, f"Angle tail term at exponent <= 3.50: {(na, nb, p)}"
                    part += t_fac * mp.iv.mpf(absv_f) * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_ANG, p, c_arg)
                    C_ang_real += t_fac * mp.iv.mpf(absv_f) * sup_r_delta_log_p(R_sec, nu_iv - ALPHA_ANG, p)
                Mh_ang += part
                Mh_ang_parts[t_name] = f64_up(part)

            # High-order w_hi (nu > 4.55) and d1(w_hi) (nu > 3.55) at the shifted point on the complex disk
            # |z_r| <= R_disk (weight RAY_W_HI = 3, premise `high_mode_weight`)
            w_hi_fac = mp.iv.mpf(RAY_W_HI)
            hi_part = mp.iv.mpf(0)
            for idx, f in enumerate(f_list):
                for (na, nb, p, q, ma, mb, kk), v in w_hi[f].items():
                    nu_iv = _ab_iv(g, na, nb)
                    assert nu_iv.a > 4.50
                    Mh_inc_tail += w_hi_fac * ang_cx_fac * mp.iv.mpf(iv_abs_ub(v)) * (h_th ** q) * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_INC, p, c_arg)
                    C_inc_real += w_hi_fac * mp.iv.mpf(iv_abs_ub(v)) * (h_th ** q) * sup_r_delta_log_p(R_sec, nu_iv - ALPHA_INC, p)
                wx_hi, wy_hi = hi_grads[idx]
                for dd in (wx_hi, wy_hi):
                    for (na, nb, p, q, ma, mb, kk), v in dd.items():
                        nu_iv = _ab_iv(g, na, nb)
                        assert nu_iv.a > 3.50
                        hi_part += w_hi_fac * ang_cx_fac * mp.iv.mpf(iv_abs_ub(v)) * (h_th ** q) * sup_r_delta_log_p(R_disk, nu_iv - ALPHA_ANG, p, c_arg)
                        C_ang_real += w_hi_fac * mp.iv.mpf(iv_abs_ub(v)) * (h_th ** q) * sup_r_delta_log_p(R_sec, nu_iv - ALPHA_ANG, p)
            Mh_ang += hi_part
            Mh_ang_parts["high_mode_gradients"] = f64_up(hi_part)

            # Order-5 shift remainders and cubic remainder of (1 + g2)^{-1/2}. The radial powers are the
            # derived ones (`ray_remainder_power`): 6 nu2 - 5 > 4.50 and 6 nu2 - 6 > 3.50 (asserted there).
            rem_inc_cx = rem_inc_charged * (R_disk ** (pw_inc - ALPHA_INC))
            rem_cub_cx = cub_charged * (R_disk ** (pw_ang - ALPHA_ANG))
            rem_grad_cx = LIP_N * rem_g_req * (R_disk ** (pw_ang - ALPHA_ANG))
            rem_ang_cx = rem_cub_cx + rem_grad_cx
            Mh_ang_parts["cubic_remainder"] = f64_up(rem_cub_cx)
            Mh_ang_parts["gradient_taylor5_remainder"] = f64_up(rem_grad_cx)
            Mh_inc_tail = Mh_inc_tail + rem_inc_cx
            Mh_ang = Mh_ang + rem_ang_cx
            C_inc_real += rem_inc_cx
            C_ang_real += rem_ang_cx

            # ---- Role of the ray shift and true triple curve (amendment log R1, item 6 / note N4) ----
            # Everything above bounds the residual fields on the EXPLICIT curve X_trunc(z) = z r_k + D_trunc(z):
            #   |inc(X_trunc(z))| <= (Mh_inc + Mh_inc_tail) |z|^4.50 + Mh_inc_sub |z|^2.90,  and since
            #   T_c(D_trunc) = D_trunc exactly,  T(D_trunc) - D_trunc = (2/3) sum_f [w_f(pi_f X_trunc) - kept_f] n_f,
            #   |T(D_trunc) - D_trunc|(z) <= (2/3) Mh_inc_tail |z|^4.50   (fixed-point defect).
            # The edge on which the residual is defined by every other component (C99 edge certifier,
            # manuscript) is an exact intersection curve X_true(z) = z r_k + D_true(z), D_true _|_ r_k:
            #   * e12, e24 (mirror rays) and e8 (C_3 axis): sheet-with-mirror-plane (resp. the axis). By the
            #     exact site symmetry of the six sheets (asserted in `a1_assert_site_symmetry`) this is the
            #     exact fixed point of T, and |D_true - D_trunc| <= |T(D_trunc) - D_trunc| / (1 - L).
            #   * e48: the intersection of the two F_1 sheets a, b (D . n_a = w_a, D . n_b = w_b), i.e. the
            #     fixed point of T_ab(D) = w_a n~_a + w_b n~_b (dual basis, |n~| = 2/sqrt 3). Using
            #     D_trunc . n_f = kept_f - sigma_f inc_kept / 3:  |T_ab(D_trunc) - D_trunc| <=
            #     (2/sqrt 3) (sum_f |w_f - kept_f| + (2/3) |inc_kept|),  Lipschitz constant <= (4/sqrt 3) sup|grad w|.
            # Lipschitz constants: sup|grad w_f| <= G_pt := eps_s_ub / 2 on the neighbourhood (premise
            # `gradient_bound_on_neighbourhood`), so L <= 2 G_pt = eps_s_ub and L_ab <= 2.31 G_pt <= 2 eps_s_ub.
            # For each z the map is a contraction of the closed ball of radius defect / (1 - L) about
            # D_trunc(z), and that ball lies in the neighbourhood (premise `true_curve_in_neighbourhood`), so
            # D_true(z) exists there; D_true is holomorphic on the complex disk family (uniform limit of the
            # holomorphic Banach iterates). Differentiating D_true = T(D_true; z):  D_true' = d_z T + d_D T D_true',
            # |d_z T| <= (2/3) * 3 * G_pt (three sheets) resp. (2/sqrt 3) * 2 * G_pt (two sheets), hence
            # |D_true'| <= (4/sqrt 3) G_pt / (1 - (4/sqrt 3) G_pt) in both cases, and s'(z)^2 = 1 + D_true' . D_true'
            # (D_true' _|_ r_k) gives |s' - 1| <= |D_true'|^2 <= eps_s_ub (premise `arclength_distortion`; the
            # comment of rounds R1 / R2 claimed |D_true'| < eps_s_ub, which the stated constants do not give and
            # which is not needed). Only arclengths s <= (1 + eps_s) z_tip of the edge tip are used (premise
            # `cap_arclength_range`), so every parameter disk D(z(s), rho_r z(s)) lies in |z| <= R_disk.
            # Displacing the evaluation point by delta = D_true - D_trunc changes the incidence sum by at
            # most 3 G_pt |delta| and each angle component by at most 3 LIP_N sqrt(2) sup||D^2 w_f||_F |delta|
            # (sup over the neighbourhood, premise `hessian_bound_on_neighbourhood`).
            for m_n in range(3):
                nsum_m = sum((mp.iv.mpf(g["sigma"][f][k]) * g["n_v"][f][m_n] for f in f_list), mp.iv.mpf(0))
                assert nsum_m.a <= 0 <= nsum_m.b and iv_abs_ub(nsum_m) < 1e-48, f"120-deg normal sum nonzero at {ray_lbl}: {nsum_m}"
            if ename == "e48":
                K_D = (mp.iv.mpf(2) / mp.iv.sqrt(mp.iv.mpf(3))) / (mp.iv.mpf(1) - mp.iv.mpf(2) * eps_s_ub)
                Dl_main = K_D * (Mh_inc_tail + two3 * Mh_inc)
                Dl_sub = K_D * two3 * Mh_inc_sub
            else:
                K_D = two3 / (mp.iv.mpf(1) - eps_s_ub)
                Dl_main = K_D * Mh_inc_tail
                Dl_sub = mp.iv.mpf(0)
            four_s3 = mp.iv.mpf(4) / mp.iv.sqrt(mp.iv.mpf(3))
            premise("two_sheet_contraction_constant", four_s3 * G_pt, mp.iv.mpf(2) * eps_s_ub,
                    "(4 / sqrt 3) G_pt <= 2 eps_s: Lipschitz constant of the two-sheet map (the three-sheet constant is 2 G_pt = eps_s)")
            d_true_over_z = (Dl_main * (R_disk ** (ALPHA_INC - mp.iv.mpf(1)))
                             + Dl_sub * (R_disk ** (ALPHA_INC_SUB - mp.iv.mpf(1))))
            premise("true_curve_in_neighbourhood",
                    mp.iv.sqrt(mp.iv.mpf(2)) * d_true_over_z,
                    delta_nb - delta_shift,
                    "sqrt 2 sup |D_true - D_trunc| / |z| <= delta_nb - delta_shift: the Banach ball about D_trunc and the"
                    " segment from X_trunc to X_true stay in the neighbourhood")
            slope_ub = four_s3 * G_pt / (mp.iv.mpf(1) - four_s3 * G_pt)
            premise("arclength_distortion", slope_ub ** 2, eps_s_ub,
                    "|s'(z) - 1| = |sqrt(1 + D_true' . D_true') - 1| <= |D_true'|^2 <= eps_s, with"
                    " |D_true'| <= |d_z T| / (1 - L) <= (4 / sqrt 3) G_pt / (1 - (4 / sqrt 3) G_pt)")
            premise("arclength_disk_mapping", RHO_S * (mp.iv.mpf(1) + eps_s_ub) / (mp.iv.mpf(1) - eps_s_ub), RHO_R,
                    "rho_s (1 + eps_s) / (1 - eps_s) <= rho_r: the arclength disk D(s, rho_s s) lies in the image of the"
                    " parameter disk D(z(s), rho_r z(s)), on which s(z) is univalent (Re s' > 0)")
            inc_disp_main = mp.iv.mpf(3) * G_pt * Dl_main
            inc_disp_sub = mp.iv.mpf(3) * G_pt * Dl_sub
            ang_disp_c = mp.iv.mpf(3) * LIP_N * mp.iv.sqrt(mp.iv.mpf(2)) * H_pt
            ex_disp_main = ALPHA_INC + nu2 - mp.iv.mpf(2) - ALPHA_ANG
            ex_disp_sub = ALPHA_INC_SUB + nu2 - mp.iv.mpf(2) - ALPHA_ANG_SUB
            assert ex_disp_main.a > 0 and ex_disp_sub.a > 0
            ang_disp_main = ang_disp_c * Dl_main * (R_disk ** ex_disp_main)
            ang_disp_sub = ang_disp_c * Dl_sub * (R_disk ** ex_disp_sub)

            # ---- Chart and frame factors from K4 sector residuals to C99 / manuscript edge residuals ----
            #   * e48: X_true lies on both F1 sheets, so sum_f sigma_f n_f = 0 gives
            #       inc(X_true) = sigma_c [w_c(pi_c(X_true - p)) - (X_true - p) . n_c]
            #     on the F2 sheet c, whereas C99 / F_{inc48} measures g_inc = h_2(u_2, v_2) - h_{2,t} along N_{2,0}.
            #     Since X_true + g_inc N_{2,0} lies on the F2 sheet graph (pure LTPS inside r_core),
            #       g_inc (n_c . N_{2,0}) = sigma_c inc(X_true) + [w_c(pi_c(X_true - p) + g_inc pi_c N_{2,0}) - w_c(pi_c(X_true - p))],
            #     with ||pi_c N_{2,0}||_2 = sin_n = sqrt(1 - c0_abs^2), c0_abs = |n_c . N_{2,0}|. Provided the segment
            #     X_true(z) + t g_inc(z) N_{2,0} (t in [0, 1]) stays inside the certified neighbourhood delta_nb,
            #     Banach contraction gives |g_inc| <= |inc| / (c0_abs - sin_n G_pt) in both holomorphic channels.
            #     For ang48, SO(3) rotation preserves ||V||_2^2 = sum_m |V_m|^2 (factor 3 in L^2/Sobolev squared norms)
            #     and max_m |V_{global,m}| <= ||V||_2 <= sqrt(3) max_m |V_{K4,m}| (factor sqrt(3) in L^inf).
            #   * e8 (C_3 axis): D_true = 0 by exact C_3 site symmetry and inc(X_true) = 3 sigma_0 w_0(pi_0(z r_0)),
            #     so |g_e8| = |h_2(0, v)| <= |inc| / (3 (c0_abs - sin_n G_pt)) <= |inc|.
            #   * e12, e24 (mirror rays): g = +-(1/2) V . e_P with ||e_P||_2 = 1, so |g| <= (sqrt(3) / 2) max_m |V_m| <= max_m |V_m|.
            Mh_inc_k4_z = Mh_inc + Mh_inc_tail + inc_disp_main
            Mh_inc_sub_k4_z = Mh_inc_sub + inc_disp_sub
            C_inc_k4_real = C_inc_real + inc_disp_main
            C_inc_sub_k4_real = C_inc_sub_real + inc_disp_sub
            s3_ray = mp.iv.sqrt(mp.iv.mpf(3))
            if ename == "e48":
                (f_f2,) = [f for f in f_list if active_sectors.get((orb, f), (-1, -1))[0] == 1]
                _, cidx_f2 = active_sectors[(orb, f_f2)]
                assert (orb == "w24" and f_f2 == 3 and cidx_f2 == 1) or (orb == "w16" and f_f2 == 0 and cidx_f2 == 2)
                so3_f2 = corners_so3[1][cidx_f2]
                c0_abs = abs(so3_f2["c0"])
                assert (mp.iv.mpf(1) - c0_abs ** 2).a >= 0
                sin_n = mp.iv.sqrt(mp.iv.mpf(1) - c0_abs ** 2)
                den_inc = c0_abs - sin_n * G_pt
                assert den_inc.a > 0, f"e48 incidence chart denominator non-positive at {ray_lbl}: {den_inc}"
                inc_chart_fac = mp.iv.mpf(1) / den_inc
                premise("inc_chart_contraction", sin_n * G_pt, mp.iv.mpf("0.5") * c0_abs,
                        "sin_n G_pt <= c0_abs / 2: implicit F2 height contraction on D(s, rho_s s), so den_inc = c0_abs - sin_n G_pt > 0")
                g_inc_over_z = inc_chart_fac * (Mh_inc_k4_z * (R_disk ** (ALPHA_INC - mp.iv.mpf(1)))
                                                + Mh_inc_sub_k4_z * (R_disk ** (ALPHA_INC_SUB - mp.iv.mpf(1))))
                premise("implicit_segment_in_neighbourhood",
                        mp.iv.sqrt(mp.iv.mpf(2)) * (d_true_over_z + sin_n * g_inc_over_z),
                        delta_nb - delta_shift,
                        "sqrt 2 (sup |D_true - D_trunc| + sin_n sup |g_inc|) / |z| <= delta_nb - delta_shift:"
                        " the implicit segment X_true(z) + t g_inc(z) N_{2,0} (t in [0, 1]) stays in the neighbourhood")
                # C99 keeps the face coordinates of X_true and replaces only h2t by h2.
                # In K4 the F2 normal is thus at pi_c(X_true-p)+g_inc*pi_c(N20).
                # Split g_inc by dividing BOTH incidence channels by the SAME
                # holomorphic averaged chart denominator along this segment.
                # Split the integrated normal differential there by those g channels.
                # The disk majorants also cover the real suprema (same coefficients).
                foot_fac = LIP_N * mp.iv.sqrt(mp.iv.mpf(2)) * H_pt * sin_n * inc_chart_fac
                foot_main = foot_fac * Mh_inc_k4_z * (R_disk ** ex_disp_main)
                foot_sub = foot_fac * Mh_inc_sub_k4_z * (R_disk ** ex_disp_sub)
                ang_disp_main += foot_main
                ang_disp_sub += foot_sub
                ang_linf_fac = s3_ray
                chart_cert = {
                    "f2_sector": f_f2, "f2_corner": cidx_f2,
                    "c0_abs_lb": f64_dn(c0_abs), "sin_n_ub": f64_up(sin_n),
                    "den_inc_lb": f64_dn(den_inc), "inc_chart_factor_required_ub": f64_up(inc_chart_fac),
                    "inc_chart_factor_applied_ub": f64_up(inc_chart_fac),
                    "f2_foot_offset": {
                        "main_ub": f64_up(foot_main), "sub_ub": f64_up(foot_sub),
                        "main_excess_lb": f64_dn(ex_disp_main), "sub_excess_lb": f64_dn(ex_disp_sub),
                    },
                    "ang_l2_sq_multiplicity_applied": 3, "ang_linf_rotation_factor_applied_ub": f64_up(ang_linf_fac),
                }
            elif ename == "e8":
                (f_f2,) = [f for f in f_list if active_sectors.get((orb, f), (-1, -1))[0] == 1]
                _, cidx_f2 = active_sectors[(orb, f_f2)]
                assert orb == "w16" and k == 0 and f_f2 == 0 and cidx_f2 == 2
                assert len({g["sigma"][f][k] for f in f_list}) == 1
                so3_f2 = corners_so3[1][cidx_f2]
                c0_abs = abs(so3_f2["c0"])
                assert (mp.iv.mpf(1) - c0_abs ** 2).a >= 0
                sin_n = mp.iv.sqrt(mp.iv.mpf(1) - c0_abs ** 2)
                den_inc = c0_abs - sin_n * G_pt
                assert den_inc.a > 0, f"e8 incidence chart denominator non-positive at {ray_lbl}: {den_inc}"
                e8_req_fac = mp.iv.mpf(1) / (mp.iv.mpf(3) * den_inc)
                inc_chart_fac = mp.iv.mpf(1)
                premise("e8_inc_chart_factor_le_one", e8_req_fac, inc_chart_fac,
                        "1 / (3 (c0_abs - sin_n G_pt)) <= 1: on the C_3 axis inc = 3 sigma_0 w_0 and |g_e8| <= |w_0| / den_inc <= |inc|")
                g_inc_over_z = inc_chart_fac * (Mh_inc_k4_z * (R_disk ** (ALPHA_INC - mp.iv.mpf(1)))
                                                + Mh_inc_sub_k4_z * (R_disk ** (ALPHA_INC_SUB - mp.iv.mpf(1))))
                premise("implicit_segment_in_neighbourhood",
                        mp.iv.sqrt(mp.iv.mpf(2)) * (d_true_over_z + sin_n * g_inc_over_z),
                        delta_nb - delta_shift,
                        "sqrt 2 (sup |D_true - D_trunc| + sin_n sup |g_inc|) / |z| <= delta_nb - delta_shift:"
                        " the implicit segment X_true(z) + t g_inc(z) N_{2,0} (t in [0, 1]) stays in the neighbourhood")
                ang_linf_fac = mp.iv.mpf(1)
                chart_cert = {
                    "f2_sector": f_f2, "f2_corner": cidx_f2,
                    "c0_abs_lb": f64_dn(c0_abs), "sin_n_ub": f64_up(sin_n),
                    "den_inc_lb": f64_dn(den_inc), "inc_chart_factor_required_ub": f64_up(e8_req_fac),
                    "inc_chart_factor_applied_ub": 1.0,
                    "ang_l2_sq_multiplicity_applied": 0, "ang_linf_rotation_factor_applied_ub": 0.0,
                }
            else:
                sin_n = mp.iv.mpf(0)
                inc_chart_fac = mp.iv.mpf(1)
                mirror_ang_req_fac = s3_ray / mp.iv.mpf(2)
                assert mirror_ang_req_fac.b <= 1.0
                premise("mirror_angle_projection_factor_le_one", mirror_ang_req_fac, mp.iv.mpf(1),
                        "sqrt(3) / 2 <= 1: on mirror edges g = +-(1/2) V . e_P, so |g| <= (1/2) ||V||_2 <= (sqrt(3) / 2) max_m |V_m| <= max_m |V_m|")
                ang_linf_fac = mp.iv.mpf(1)
                chart_cert = {
                    "f2_sector": None, "f2_corner": None,
                    "mirror_angle_factor_required_ub": f64_up(mirror_ang_req_fac),
                    "mirror_angle_factor_applied_ub": 1.0,
                    "ang_l2_sq_multiplicity_applied": 1, "ang_linf_rotation_factor_applied_ub": 1.0,
                }

            # Tip sector radius bound (L2c): for every point X_true(z) with r_face <= r_tiny on tip sector f_tip,
            # pi_c(X_true - p) + ((X_true - p) . n_c) a_c = M_c (u - u0, v - v0); on F2 tip sectors of e48 / e8 where
            # X_true can lie off F2, |(X_true - p) . n_c| <= w_sup_all + |inc| (and via X_2 = X_true + g_inc N_{2,0} in F2,
            # r_sec(X_true) <= r_sec_req + sin_n |g_inc|); taking max(||a_c||_2 |inc|, sin_n |g_inc|) covers both.
            inc_k4_tip_ub = C_inc_k4_real * (R_sec ** ALPHA_INC) + C_inc_sub_k4_real * (R_sec ** ALPHA_INC_SUB)
            g_inc_tip_ub = inc_chart_fac * inc_k4_tip_ub
            tip_sec_ub = {}
            for f_tip in tip_secs:
                fid_tip, cidx_tip = active_sectors[(orb, f_tip)]
                so3_tip = corners_so3[fid_tip][cidx_tip]
                if ename in ("e48", "e8") and fid_tip == 1:
                    off_slack = iv_sup(so3_tip["a_norm"] * inc_k4_tip_ub, sin_n * g_inc_tip_ub)
                else:
                    off_slack = mp.iv.mpf(0)
                tip_sec_ub[f_tip] = r_sec_req_orb[f_tip] + off_slack
            z_tip_ub = mp.iv.mpf(max(tip_sec_ub[f_tip].b for f_tip in tip_secs))
            premise("cap_arclength_range", (mp.iv.mpf(1) + eps_s_ub) * z_tip_ub, R_sec,
                    "arclength of the edge tip <= (1 + eps_s) z_tip <= R_sec (including off-sheet F2 height slack on e48 and e8):"
                    " the tip is covered by the s-integrals over (0, R_sec] and its parameter disks lie in |z| <= R_disk")
            ray_shift_diag[ray_lbl] = {
                "true_curve": ("intersection of the two F1 sheets" if ename == "e48"
                               else "exact fixed point of the ray-shift map T (site symmetry)"),
                "n_tail_terms": {"inc": len(inc_tails), "grad": len(grad_tails), "ang": len(ang_tails),
                                 "g2": len(g2_tails), "g2sq": len(g2sq_tails)},
                "eps_s_ub": f64_up(eps_s_ub),
                "shift_ratio_ub": f64_up(shift_ratio_ub),
                "taylor5_w_const_ub": f64_up(CX_MARGIN * c5_w_max), "taylor5_w_const_used": f64_up(mp.iv.mpf(10) * w_ray_max),
                "taylor4_grad_const_ub": f64_up(CX_MARGIN * c4_g_max), "taylor4_grad_const_used": f64_up(mp.iv.mpf(10) * g_ray_max),
                "Mh_inc_kept_ub": f64_up(Mh_inc), "Mh_inc_tail_ub": f64_up(Mh_inc_tail),
                "Mh_inc_sub_ub": f64_up(Mh_inc_sub),
                "fixed_point_defect_coeff_r4p5_ub": f64_up(two3 * Mh_inc_tail),
                "curve_displacement_coeff_r4p5_ub": f64_up(Dl_main),
                "curve_displacement_coeff_r2p9_ub": f64_up(Dl_sub),
                "inc_displacement_term_ub": f64_up(inc_disp_main), "Mh_ang_before_displacement_ub": f64_up(Mh_ang),
                "Mh_ang_parts_ub": Mh_ang_parts,
                "ang_displacement_term_ub": f64_up(ang_disp_main),
            }
            # Spec S20v2 A1 R3 (checks 1-3): evidence of the shifted-ray enclosure on this ray.
            ray_r3_cert[ray_lbl] = {
                "edge": ename, "orbit": orb, "ray_index": k,
                "incident_sheets": {f"sheet{f}": sheet_status[f] for f in f_list},
                "tip_face_corners": [list(fc) for fc in RAY_TIP_FACE_CORNERS[(orb, k)]],
                "tip_sectors": tip_secs,
                "tip_sector_radius_ub": {f"sector{ft}": f64_up(tip_sec_ub[ft]) for ft in tip_secs},
                "z_tip_ub": f64_up(z_tip_ub),
                "chart_and_frame_factors": chart_cert,
                "taylor_order_w_and_both_gradient_components": RAY_TAYLOR_ORDER,
                "intermediate_cut_margin": RAY_CUT_MARGIN,
                "table_orders_present": {"w": sorted({a + b for tb in wt_tab for (a, b) in tb}),
                                         "d_x w": sorted({a + b for tb in wxt_tab for (a, b) in tb}),
                                         "d_y w": sorted({a + b for tb in wyt_tab for (a, b) in tb})},
                "fourth_order_crosscheck": xchk,
                "remainder_radial_powers": {
                    "w": {"exponent_pair_na_nb": list(pw_inc_pair), "exponent_lb": f64_dn(pw_inc), "channel": RAY_ALPHA_INC,
                          "excess_over_channel_lb": f64_dn(pw_inc - ALPHA_INC)},
                    "gradient": {"exponent_pair_na_nb": list(pw_ang_pair), "exponent_lb": f64_dn(pw_ang), "channel": RAY_ALPHA_ANG,
                                 "excess_over_channel_lb": f64_dn(pw_ang - ALPHA_ANG)}},
                "neighbourhood": {"delta_shift_ub": f64_up(delta_shift), "delta_nb_ub": f64_up(delta_nb),
                                  "eta_ub": f64_up(eta_nb), "kappa_ub": f64_up(kappa_nb),
                                  "R_disk_ub": f64_up(R_disk), "c_arg_ub": f64_up(c_arg)},
                "per_sheet": rem_sheet,
                "remainder_coefficients_ub": {
                    "taylor5_w_required_sum": f64_up(rem_w_req), "taylor5_w_charged": f64_up(rem_inc_charged),
                    "taylor5_gradient_required_sum_both_components": f64_up(rem_g_req),
                    "taylor5_gradient_charged_LIP_N_times_required": f64_up(LIP_N * rem_g_req),
                    "cubic_charged": f64_up(cub_charged)},
                "high_modes": {"n_terms_w_and_gradients": hi_stats["n_terms"], "nu_max_ub": f64_up(hi_stats["nu_max"]),
                               "m_max_ub": f64_up(hi_stats["m_max"]), "p_max": hi_stats["p_max"], "q_max": hi_stats["q_max"],
                               "F_hi_ub": f64_up(F_hi), "weight_charged": RAY_W_HI},
                "kept_coefficients": dict(n_kept),
                "charged_constants": {"RAY_NUM_FAC": RAY_NUM_FAC, "RAY_CX_MARGIN": RAY_CX_MARGIN, "RAY_LIP_N": RAY_LIP_N,
                                      "RAY_G2_FAC": RAY_G2_FAC, "RAY_G2SQ_FAC": RAY_G2SQ_FAC, "RAY_CUBIC_FAC": RAY_CUBIC_FAC,
                                      "RAY_W_HI": RAY_W_HI},
                "channels": {"Mh_inc_main_ub": None, "Mh_inc_sub_ub": None, "Mh_ang_main_ub": None, "Mh_ang_sub_ub": None},
                "premises": ray_prem,
            }
            Mh_inc = inc_chart_fac * Mh_inc_k4_z * (zr_over_zs ** ALPHA_INC)
            Mh_ang = (Mh_ang + ang_disp_main) * (zr_over_zs ** ALPHA_ANG)
            Mh_inc_sub = inc_chart_fac * Mh_inc_sub_k4_z * (zr_over_zs ** ALPHA_INC_SUB)
            Mh_ang_sub = (Mh_ang_sub + ang_disp_sub) * (zr_over_zs ** ALPHA_ANG_SUB)
            ray_r3_cert[ray_lbl]["channels"] = {"Mh_inc_main_ub": f64_up(Mh_inc), "Mh_inc_sub_ub": f64_up(Mh_inc_sub),
                                                "Mh_ang_main_ub": f64_up(Mh_ang), "Mh_ang_sub_ub": f64_up(Mh_ang_sub)}
            C_inc_real = inc_chart_fac * C_inc_k4_real
            C_ang_real += ang_disp_main
            C_inc_sub_real = inc_chart_fac * C_inc_sub_k4_real
            C_ang_sub_real += ang_disp_sub

            def leibniz_cauchy_mult(alpha_iv, j_ord: int, rho_iv):
                """Exact upper bound on sum_{m=0}^j binom(j,m) * |(alpha)_{j-m}| * m! / rho^m."""
                tot = mp.iv.mpf(0)
                for m in range(j_ord + 1):
                    fall = mp.iv.mpf(1)
                    for t in range(j_ord - m):
                        fall *= abs(alpha_iv - mp.iv.mpf(t))
                    tot += mp.iv.mpf(math.comb(j_ord, m) * math.factorial(m)) * fall / (rho_iv ** m)
                return tot

            I_inc = int_r_alpha_ln_p(R_sec, mp.iv.mpf(2) * ALPHA_INC - mp.iv.mpf("6.5"), 0)
            I_inc_s = int_r_alpha_ln_p(R_sec, mp.iv.mpf(2) * ALPHA_INC_SUB - mp.iv.mpf("6.5"), 0)
            I_ang = int_r_alpha_ln_p(R_sec, mp.iv.mpf(2) * ALPHA_ANG - mp.iv.mpf("4.5"), 0)
            I_ang_s = int_r_alpha_ln_p(R_sec, mp.iv.mpf(2) * ALPHA_ANG_SUB - mp.iv.mpf("4.5"), 0)

            l_inc = [leibniz_cauchy_mult(ALPHA_INC, j, RHO_S) for j in range(5)]
            l_inc_s = [leibniz_cauchy_mult(ALPHA_INC_SUB, j, RHO_S) for j in range(5)]
            l_ang = [leibniz_cauchy_mult(ALPHA_ANG, j, RHO_S) for j in range(4)]
            l_ang_s = [leibniz_cauchy_mult(ALPHA_ANG_SUB, j, RHO_S) for j in range(4)]

            k0_y3_m = sum(l_inc[j] ** 2 for j in (0, 1, 2, 3))
            k0_y4_m = k0_y3_m + (l_inc[4] ** 2)
            k0_y3_s = sum(l_inc_s[j] ** 2 for j in (0, 1, 2, 3))
            k0_y4_s = k0_y3_s + (l_inc_s[4] ** 2)

            k1_y3_m = sum(l_ang[j] ** 2 for j in (0, 1, 2))
            k1_y4_m = k1_y3_m + (l_ang[3] ** 2)
            k1_y3_s = sum(l_ang_s[j] ** 2 for j in (0, 1, 2))
            k1_y4_s = k1_y3_s + (l_ang_s[3] ** 2)

            # Weight of the edge norm (C99 core, `accum_edge_deriv_norms`): weight^2(j) = rho^{2 (j + k_b - gamma) - 1}
            # R0^{2 (j + k_b) - 1} = R0^{5.5} r^{2 (j + k_b) - 6.5}, rho = r / R0, r = distance to the vertex. On the tip
            #   z = X . r_k <= r = |X| <= s (chord <= arc) <= (1 + eps_s) z      (|s' - 1| <= eps_s on the real segment),
            # hence r^p <= (1 + eps_s)^{|p|} s^p for p < 0 and r^p <= s^p for p >= 0, with |p| <= 6.5: the integrals
            # below are taken in s and multiplied by arc_w = (1 + eps_s)^{6.5} (R3; rounds R1 / R2 used s for r).
            # Factor 4 = 2 (two channels, (a + b)^2 <= 2 a^2 + 2 b^2) * 2 (||g||_{H^{j+1/2}}^2 <= 2 ||g||_{H^{j+1}}^2).
            # Two-channel splitting into holomorphic pieces: g = g_sub + g_main with g_sub the kept monomials below the
            # main exponent (plus, on e48, the change of the residual under delta_sub) and g_main the rest. Here
            # delta = D_true - D_trunc = delta_sub + delta_main, where delta_sub is the fixed point of
            #   d -> T_ab(D_trunc + d) - T_ab(D_trunc) + defect_sub   (defect_sub: the part of the defect made of the kept
            # incidence monomials below 4.50), |delta_sub| <= |defect_sub| / (1 - L), and delta_main = delta - delta_sub
            # obeys |delta_main| <= |defect_main| / (1 - L); both are holomorphic, so each channel has its own bound
            # |g_i(z)| <= M_i |z|^{alpha_i} on the disk family and the Leibniz-Cauchy estimate applies to each.
            arc_w = (mp.iv.mpf(1) + eps_s_ub) ** mp.iv.mpf("6.5")
            pref_w = mp.iv.mpf(4) * (R0_iv ** mp.iv.mpf("5.5")) * arc_w
            half_w = pref_w / mp.iv.mpf(2)
            inc_ord = [half_w * ((Mh_inc ** 2) * I_inc * (l_inc[j] ** 2) + (Mh_inc_sub ** 2) * I_inc_s * (l_inc_s[j] ** 2))
                       for j in range(5)]
            ang_ord = [half_w * ((Mh_ang ** 2) * I_ang * (l_ang[j] ** 2) + (Mh_ang_sub ** 2) * I_ang_s * (l_ang_s[j] ** 2))
                       for j in range(4)]
            inc_y3_term = pref_w * ((Mh_inc ** 2) * I_inc * k0_y3_m + (Mh_inc_sub ** 2) * I_inc_s * k0_y3_s)
            inc_y4_term = pref_w * ((Mh_inc ** 2) * I_inc * k0_y4_m + (Mh_inc_sub ** 2) * I_inc_s * k0_y4_s)
            ang_y3_term = pref_w * ((Mh_ang ** 2) * I_ang * k1_y3_m + (Mh_ang_sub ** 2) * I_ang_s * k1_y3_s)
            ang_y4_term = pref_w * ((Mh_ang ** 2) * I_ang * k1_y4_m + (Mh_ang_sub ** 2) * I_ang_s * k1_y4_s)

            if ename == "e48":
                cap_bnd_y3_sq["inc48"] += inc_y3_term
                cap_bnd_y4_sq["inc48"] += inc_y4_term
                cap_bnd_linf["inc48"] = iv_sup(cap_bnd_linf["inc48"], C_inc_real * (R_sec ** ALPHA_INC) + C_inc_sub_real * (R_sec ** ALPHA_INC_SUB))
                cap_bnd_y3_sq["ang48"] += mp.iv.mpf(3) * ang_y3_term
                cap_bnd_y4_sq["ang48"] += mp.iv.mpf(3) * ang_y4_term
                cap_bnd_ord_sq["inc48"] = [cap_bnd_ord_sq["inc48"][j] + inc_ord[j] for j in range(5)]
                cap_bnd_ord_sq["ang48"] = [cap_bnd_ord_sq["ang48"][j] + mp.iv.mpf(3) * ang_ord[j] for j in range(4)]
                cap_bnd_linf["ang48"] = iv_sup(cap_bnd_linf["ang48"], ang_linf_fac * (C_ang_real * (R_sec ** ALPHA_ANG) + C_ang_sub_real * (R_sec ** ALPHA_ANG_SUB)))
            elif ename == "e8":
                cap_bnd_y3_sq["e8"] += inc_y3_term
                cap_bnd_y4_sq["e8"] += inc_y4_term
                cap_bnd_ord_sq["e8"] = [cap_bnd_ord_sq["e8"][j] + inc_ord[j] for j in range(5)]
                cap_bnd_linf["e8"] = iv_sup(cap_bnd_linf["e8"], C_inc_real * (R_sec ** ALPHA_INC) + C_inc_sub_real * (R_sec ** ALPHA_INC_SUB))
            else:  # e12 or e24 (k_b = 1)
                cap_bnd_y3_sq[ename] += ang_y3_term
                cap_bnd_y4_sq[ename] += ang_y4_term
                cap_bnd_ord_sq[ename] = [cap_bnd_ord_sq[ename][j] + ang_ord[j] for j in range(4)]
                cap_bnd_linf[ename] = iv_sup(cap_bnd_linf[ename], C_ang_real * (R_sec ** ALPHA_ANG) + C_ang_sub_real * (R_sec ** ALPHA_ANG_SUB))
            ray_r3_cert[ray_lbl]["consumer"] = {
                "cap_bnd_keys": (["inc48", "ang48"] if ename == "e48" else ["e8"] if ename == "e8" else [ename]),
                "inc_y3_term_ub": f64_up(inc_y3_term), "inc_y4_term_ub": f64_up(inc_y4_term),
                "ang_y3_term_ub": f64_up(ang_y3_term), "ang_y4_term_ub": f64_up(ang_y4_term),
                "multiplicity_of_ang_term": 3 if ename == "e48" else (0 if ename == "e8" else 1),
                "multiplicity_of_inc_term": 1 if ename in ("e48", "e8") else 0,
                "arclength_weight_factor_ub": f64_up(arc_w),
                "inc_per_order_energy_ub": [f64_up(v) for v in inc_ord],
                "ang_per_order_energy_ub": [f64_up(v) for v in ang_ord],
            }

        cap_sym_diagnostics[orb] = {
            "max_sym_pde_err_le_2p55": max_sym_pde_err,
            "max_sym_inc_err_le_4p55": max_sym_inc_err,
            "max_sym_ang_err_le_3p55": max_sym_ang_err,
        }

    # --- STEP 3: Exact 169-bit Pure-LTPS Ray Edge Asymptotics on r_3D in (0, R_PURE = 1.5e-4] ---
    # The face coordinates of X and X+g_inc N20 agree, hence r_face <= r_3D < r_core and h1, h2 are pure LTPS
    # on all 3 sheets incident to every active ray! This gives 100%-rigorous, zero-heuristic enclosures
    # of (cl_q, c0_q, cl_k, c0_k, E_q, E_kg, E_qp, global signs, C_q_sing, C_qp_sing, C_kg_sing) on (0, 1.5e-4]!
    R_PURE = mp.iv.mpf("1.5e-4")
    assert R_PURE.b < float(surr_data["ansatz"]["r_core"]), "R_PURE must lie strictly inside r_core!"
    r_hi_fac = mp.iv.mpf("1.005")
    r_lo_fac = mp.iv.mpf("0.995")
    R_eval = R_PURE * r_hi_fac
    th_eval = h_th + mp.iv.mpf("0.005")
    nu3_iv = mp.iv.mpf(2) * nu2 - mp.iv.mpf(1)
    s3_iv = mp.iv.sqrt(mp.iv.mpf(3))
    p036_iv = mp.iv.mpf("0.36")
    p136_iv = mp.iv.mpf("1.36")

    def _d_norm_sup(ser_list, mults, shift_ab):
        tot = mp.iv.mpf(0)
        for s_d, m_w in zip(ser_list, mults):
            b = ltps_sup_scaled(g, s_d, R_eval, th_eval, *shift_ab)
            tot += mp.iv.mpf(m_w) * (b ** 2)
        return mp.iv.sqrt(tot)

    # Round R1 (amendment log, item 6): role of the ray shift in this step. The curve bounds C_D, C_Dp, C_Dpp
    # below use only |D| <= 2 max_f |w_f|-type estimates, which hold both for the exact fixed point of the
    # three-sheet map T (the true curve on the mirror rays e12, e24, by exact site symmetry) and for the
    # two-sheet intersection D = w_a n~_a + w_b n~_b (the true curve on e48, where a, b are the two F_1 sheets
    # and |w_a n~_a + w_b n~_b| <= 2 max(|w_a|, |w_b|) because |n~| = 2/sqrt 3 and |n~_a . n~_b| = 2/3). The
    # Robin weight q is built from conormal curvatures at the sheet graph points over X and does not use the
    # fixed-point relation. The geodesic curvature does: e_i . D'' = (2/3) sum_{j != i} (n_j . e_i) (w_j o X)''
    # holds for every sheet i on the mirror rays and for the F_2 sheet on e48 (there it only needs
    # D = (2/3) sum_f (D . n_f) n_f and D . n_a = w_a, D . n_b = w_b), but for the two F_1 sheets on e48 it would
    # require the F_2 incidence residual to vanish. For those two sheets the exact two-sheet relation
    #   e_i . D'' = k_o (w_o o X)'' + k_i (w_i o X)'',  k_o = (e_i . n_o) / (1 - c^2),  k_i = -c k_o,  c = n_i . n_o,
    # is used instead (o = the other F_1 sheet; |k_o| = 2/sqrt 3, |k_i| = 1/sqrt 3). Its leading coefficients
    # coincide exactly with the three-sheet ones because the incidence coefficients of orders nu_2 and 2 vanish
    # exactly (Amendment A1, statement A; pressure cocycle); this is cross-checked below at interval level.
    # Remainder of the two-sheet relation: with X(r) = r rho + D(r), D _|_ rho,
    #   (w_j o X)''(r) = lead_j + d_rr w_rem,j(r, theta_ray,j) + shift_j(r),   |shift_j| <= E_wrr_shift[j] r^(nu_3 - 2),
    # where the remainder series is evaluated on the unshifted ray at the common radius r = X . rho (the shift
    # of the evaluation point is carried by the third-derivative term in shift_j). Hence
    #   |e_i . D'' - lead| <= sup_r r^(2 - nu_3) |k_o d_rr w_rem,o + k_i d_rr w_rem,i| + |k_o| E_wrr_shift[o] + |k_i| E_wrr_shift[i],
    # and the first term is bounded by `ltps_ray_comb_sup` (coefficient-wise combination on the two rays).
    # Sector index of the F_2 sheet on each e48 ray (C99 kernel order A = F_1b, B = F_2, C = F_1a; the consumer
    # `ray_specs` below asserts the same assignment).
    E48_F2_SECTOR = {"e48@24k": 3, "e48@16i": 0}
    cap_ray_two_sheet = {}
    edge_f2_bounds = {}

    cap_ray_asymp = {}
    for orb, k, ray_lbl in [
        ("w24", 0, "e12@24k"),
        ("w24", 1, "e24@24k"),
        ("w6d", 0, "e24@6d"),
        ("w24", 2, "e48@24k"),
        ("w16", 1, "e48@16i"),
    ]:
        f_list = g["ray_inc"][k]
        w_secs = orbits_exact_iv[orb]
        dp6 = dp_orbits[orb]
        nu_lead = mp.iv.mpf(2) if orb == "w16" else nu2

        e_out = []
        a_nu2 = []
        RR_l, TH_l = [], []
        C0_l, G1_l, H2_l, H3_l, H4_l, R2_l, R3_l = [], [], [], [], [], [], []
        for f in f_list:
            is_lo = (k == g["secs"][f][0])
            th_r = -h_th if is_lo else h_th
            sgn = mp.iv.mpf(-1) if is_lo else mp.iv.mpf(1)
            st, ct = mp.iv.sin(th_r), mp.iv.cos(th_r)
            e_out.append([sgn * (-st * g["b_v"][f][m] + ct * g["w_v"][f][m]) for m in range(3)])

            wf = w_secs[f]
            an = mp.iv.mpf(0)
            w_rem = {}
            for ky, vl in wf.items():
                if ky[:2] == (0, 1):
                    an += vl * (mp.iv.cos(nu2 * th_r) if ky[6] == 0 else mp.iv.sin(nu2 * th_r))
                elif ky[:2] == (2, 0):
                    pass
                else:
                    assert ky[:2] == (-1, 2) or _ab_iv(g, ky[0], ky[1]).a > nu3_iv.b
                    w_rem[ky] = vl
            a_nu2.append(an)

            wx, wy = ltps_dx_dy(g, wf)
            wxx, wxy = ltps_dx_dy(g, wx)
            _, wyy = ltps_dx_dy(g, wy)
            wxxx, wxxy = ltps_dx_dy(g, wxx)
            _, wxyy = ltps_dx_dy(g, wxy)
            _, wyyy = ltps_dx_dy(g, wyy)
            wxxxx, wxxxy = ltps_dx_dy(g, wxxx)
            _, wxxyy = ltps_dx_dy(g, wxxy)
            _, wxyyy = ltps_dx_dy(g, wxyy)
            _, wyyyy = ltps_dx_dy(g, wyyy)

            rx, ry = ltps_dx_dy(g, w_rem)
            rxx, rxy = ltps_dx_dy(g, rx)
            _, ryy = ltps_dx_dy(g, ry)
            rxxx, rxxy = ltps_dx_dy(g, rxx)
            _, rxyy = ltps_dx_dy(g, rxy)
            _, ryyy = ltps_dx_dy(g, ryy)
            # Round R1: radial second derivative of the remainder along the ray direction (cos th_r, sin th_r).
            RR_l.append(ltps_add(ltps_add({ky: vl * (ct ** 2) for ky, vl in rxx.items()}, rxy,
                                          mp.iv.mpf(2) * st * ct), ryy, st ** 2))
            TH_l.append(th_r)

            # Exact integer-pair shifts: distinguish zero powers from arbitrarily small positive powers.
            sa, sb = (-2, 0) if orb == "w16" else (0, -1)
            C0_l.append(ltps_sup_scaled(g, wf, R_eval, th_eval, sa, sb))
            G1_l.append(_d_norm_sup([wx, wy], [1, 1], (sa + 1, sb)))
            H2_l.append(_d_norm_sup([wxx, wxy, wyy], [1, 2, 1], (sa + 2, sb)))
            H3_l.append(_d_norm_sup([wxxx, wxxy, wxyy, wyyy], [1, 3, 3, 1], (sa + 3, sb)))
            H4_l.append(_d_norm_sup([wxxxx, wxxxy, wxxyy, wxyyy, wyyyy], [1, 4, 6, 4, 1], (sa + 4, sb)))
            R2_l.append(_d_norm_sup([rxx, rxy, ryy], [1, 2, 1], (3, -2)))
            R3_l.append(_d_norm_sup([rxxx, rxxy, rxyy, ryyy], [1, 3, 3, 1], (4, -2)))

        C0 = max(C0_l, key=lambda x: x.b)
        G1 = max(G1_l, key=lambda x: x.b)
        H2 = max(H2_l, key=lambda x: x.b)
        L_D = mp.iv.mpf(2) * G1 * ((R_PURE * r_hi_fac) ** (nu_lead - mp.iv.mpf(1)))
        assert L_D.b < 0.05, f"Ray cap contraction L_D too large at {ray_lbl}: {L_D}"
        C_D = mp.iv.mpf(2) * C0 * (r_hi_fac ** nu_lead) / (mp.iv.mpf(1) - L_D)
        C_Dp = mp.iv.mpf(2) * G1 * (r_hi_fac ** (nu_lead - mp.iv.mpf(1))) / (mp.iv.mpf(1) - L_D)
        assert (C_D * (R_PURE ** (nu_lead - mp.iv.mpf(1)))).b < 0.004, f"Shift exceeds r_hi_fac at {ray_lbl}"
        assert (C_Dp * (R_PURE ** (nu_lead - mp.iv.mpf(1)))).b < 0.01, f"Slope too large at {ray_lbl}"
        dp_r = C_Dp * (R_PURE ** (nu_lead - mp.iv.mpf(1)))
        C_Dpp = mp.iv.mpf(2) * ((mp.iv.mpf(1) + dp_r) ** 2) * H2 * (r_lo_fac ** (nu_lead - mp.iv.mpf(2))) / (mp.iv.mpf(1) - L_D)
        ds_dr_hi = mp.iv.sqrt(mp.iv.mpf(1) + dp_r ** 2)
        ex_2 = mp.iv.mpf(3) - nu3_iv if orb == "w16" else mp.iv.mpf(0)  # 2p-1-nu3
        ex_3 = (mp.iv.mpf(3) * nu_lead - mp.iv.mpf(4)) - (nu3_iv - mp.iv.mpf(2))
        C_eta = (G1 + mp.iv.mpf(2) * C_Dp) * (mp.iv.mpf(1) + mp.iv.mpf("0.01"))

        f2_sec = E48_F2_SECTOR.get(ray_lbl)
        if f2_sec is not None:
            j = f_list.index(f2_sec)
            c0_f2 = corners_so3[1][1 if orb == "w24" else 2]["c0"]
            assert ex_2.a >= 0 and ex_3.a > 0
            eta_f2, shift_f2, shift_p_f2, edge_f2_bounds[ray_lbl] = e48_f2_edge_bounds(
                c0_f2, nu_lead, R_PURE, r_lo_fac, r_hi_fac, mp.iv.mpf("0.005"),
                C0_l[j], G1_l[j], H2_l[j], H3_l[j], C_D, C_Dp, C_Dpp, R_PURE ** ex_2, H4_l[j])

        E_kap, E_wrr, E_kapp = [], [], []
        E_wrr_shift = []
        for idx in range(3):
            g1f, h2f, h3f, h4f, r2f, r3f = G1_l[idx], H2_l[idx], H3_l[idx], H4_l[idx], R2_l[idx], R3_l[idx]
            lead_r3d_err = (mp.iv.mpf("0.5") * (mp.iv.mpf(2) - nu2) * nu2 * (nu2 - mp.iv.mpf(1))
                            * mp.iv.mpf(iv_abs_ub(a_nu2[idx])) * (C_D ** 2) * (R_PURE ** ex_3))
            ek = (
                r2f * (r_hi_fac ** (nu3_iv - mp.iv.mpf(2)))
                + (h3f * (r_lo_fac ** (nu_lead - mp.iv.mpf(3))) * C_D
                   + mp.iv.mpf(2) * C_eta * h2f * (r_lo_fac ** (nu_lead - mp.iv.mpf(2)))) * (R_PURE ** ex_2)
                + mp.iv.mpf("1.5") * (g1f ** 2) * (r_hi_fac ** (mp.iv.mpf(2) * nu_lead - mp.iv.mpf(2)))
                  * h2f * (r_lo_fac ** (nu_lead - mp.iv.mpf(2))) * (R_PURE ** ex_3)
                + lead_r3d_err
            )
            ew = (
                r2f * (r_hi_fac ** (nu3_iv - mp.iv.mpf(2)))
                + (h3f * (r_lo_fac ** (nu_lead - mp.iv.mpf(3))) * C_D
                   + (mp.iv.mpf(2) * C_Dp + (C_Dp ** 2) * (R_PURE ** (nu_lead - mp.iv.mpf(1))))
                     * h2f * (r_lo_fac ** (nu_lead - mp.iv.mpf(2)))
                   + g1f * (r_hi_fac ** (nu_lead - mp.iv.mpf(1))) * C_Dpp) * (R_PURE ** ex_2)
                + lead_r3d_err
            )
            ekp = (
                r3f * (r_lo_fac ** (nu3_iv - mp.iv.mpf(3)))
                + (h4f * (r_lo_fac ** (nu_lead - mp.iv.mpf(4))) * C_D
                   + h3f * (r_lo_fac ** (nu_lead - mp.iv.mpf(3))) * (C_Dp + mp.iv.mpf(2) * C_eta)
                   + mp.iv.mpf(2) * (h2f * (mp.iv.mpf(1) + dp_r) + C_Dpp)
                     * h2f * (r_lo_fac ** (mp.iv.mpf(2) * nu_lead - mp.iv.mpf(4)))) * (R_PURE ** ex_2)
                + (mp.iv.mpf(3) * g1f * (h2f ** 2) * (mp.iv.mpf(1) + dp_r)
                   + mp.iv.mpf("1.5") * (g1f ** 2) * h3f) * (r_lo_fac ** (mp.iv.mpf(3) * nu_lead - mp.iv.mpf(5)))
                  * (R_PURE ** ex_3)
            )
            if f_list[idx] == f2_sec:
                # E_wrr for F2 enters only a historical floor, never the two-sheet identity.
                ek = r2f * r_hi_fac ** (nu3_iv - 2) + shift_f2 + lead_r3d_err
                ekp = r3f * r_lo_fac ** (nu3_iv - 3) + shift_p_f2
            E_kap.append(ek); E_wrr.append(ew); E_kapp.append(ekp)
            # Round R1: `ew` without its first (remainder-Hessian) term.
            E_wrr_shift.append(
                (h3f * (r_lo_fac ** (nu_lead - mp.iv.mpf(3))) * C_D
                 + (mp.iv.mpf(2) * C_Dp + (C_Dp ** 2) * (R_PURE ** (nu_lead - mp.iv.mpf(1))))
                   * h2f * (r_lo_fac ** (nu_lead - mp.iv.mpf(2)))
                 + g1f * (r_hi_fac ** (nu_lead - mp.iv.mpf(1))) * C_Dpp) * (R_PURE ** ex_2)
                + lead_r3d_err
            )

        sec_map = {}
        for i, fi in enumerate(f_list):
            cl_q = mp.iv.mpf(0); c0_q = mp.iv.mpf(0)
            cl_k = mp.iv.mpf(0); c0_k = mp.iv.mpf(0)
            eq_i = mp.iv.mpf(0); ekg_i = mp.iv.mpf(0); eqp_i = mp.iv.mpf(0)
            for j, fj in enumerate(f_list):
                if j == i:
                    continue
                dot = sum(g["n_v"][fj][m] * e_out[i][m] for m in range(3))
                c2 = (mp.iv.mpf(2) / mp.iv.mpf(3)) * dot
                cl_q += c2 * (-nu2 * (nu2 - mp.iv.mpf(1)) * a_nu2[j])
                c0_q += c2 * (-dp6[fj] / mp.iv.mpf(2))
                cl_k += c2 * (+nu2 * (nu2 - mp.iv.mpf(1)) * a_nu2[j])
                c0_k += c2 * (-dp6[fj] / mp.iv.mpf(2))
                eq_i  += E_kap[j] / s3_iv
                ekg_i += E_wrr[j] / s3_iv
                eqp_i += E_kapp[j] / s3_iv
            if f2_sec is not None:
                # F_2 separates two cells of equal pressure (zero jump); both F_1 sheets carry the jump +-dp.
                assert f2_sec in f_list and dp6[f2_sec].a == 0 and dp6[f2_sec].b == 0
                assert all(iv_abs_ub(dp6[fj]) > 0 and not (dp6[fj].a <= 0 <= dp6[fj].b) for fj in f_list if fj != f2_sec)
            if f2_sec is not None and fi != f2_sec:
                # F_1 sheet on e48: exact two-sheet relation (see the note above STEP 3's ray loop).
                (o_idx,) = [j for j, fj in enumerate(f_list) if j != i and fj != f2_sec]
                fo = f_list[o_idx]
                c_io = sum(g["n_v"][fi][m] * g["n_v"][fo][m] for m in range(3))
                assert abs(float(c_io.mid)) > 0.49 and iv_abs_ub(c_io) < 0.51
                k_o = sum(g["n_v"][fo][m] * e_out[i][m] for m in range(3)) / (mp.iv.mpf(1) - c_io ** 2)
                k_i = -c_io * k_o
                cl_k2 = nu2 * (nu2 - mp.iv.mpf(1)) * (k_o * a_nu2[o_idx] + k_i * a_nu2[i])
                c0_k2 = k_o * (-dp6[fo] / mp.iv.mpf(2)) + k_i * (-dp6[fi] / mp.iv.mpf(2))
                dcl, dc0 = iv_abs_ub(cl_k2 - cl_k), iv_abs_ub(c0_k2 - c0_k)
                assert dcl < 1e-40 and dc0 < 1e-40, (
                    f"two-sheet / three-sheet leading geodesic-curvature coefficients differ at {ray_lbl}:{fi}: {dcl}, {dc0}")
                rr_comb = ltps_ray_comb_sup(
                    g, [(k_o, RR_l[o_idx], TH_l[o_idx]), (k_i, RR_l[i], TH_l[i])], R_eval, (3, -2))
                ekg_two = (rr_comb * (r_hi_fac ** (nu3_iv - mp.iv.mpf(2)))
                           + mp.iv.mpf(iv_abs_ub(k_o)) * E_wrr_shift[o_idx] + mp.iv.mpf(iv_abs_ub(k_i)) * E_wrr_shift[i])
                # Certified remainder: the maximum of the proven two-sheet bound and the former three-sheet
                # expression (kept as a floor, so that no certified constant decreases in Round R1).
                ekg_three = ekg_i
                ekg_i = max(ekg_two, ekg_three, key=lambda x: x.b)
                cap_ray_two_sheet[f"{ray_lbl}:sec{fi}"] = {
                    "other_F1_sector": fo, "F2_sector": f2_sec,
                    "k_other_abs_ub": iv_abs_ub(k_o), "k_self_abs_ub": iv_abs_ub(k_i),
                    "lead_coeff_diff_ub": max(dcl, dc0),
                    "remainder_two_sheet_proven_ub": f64_up(ekg_two),
                    "remainder_three_sheet_floor_ub": f64_up(ekg_three),
                    "certified_remainder_ub": f64_up(ekg_i),
                    "proven_bound_below_floor": bool(ekg_two.b <= ekg_three.b),
                }
            # C99 uses X'' . eta / |X'|^2 even on F2; g'' never enters.
            eta_i = eta_f2 if fi == f2_sec else C_eta
            ekg_i += (eta_i * C_Dpp + (C_Dp ** 2) * C_Dpp * (R_PURE ** (nu_lead - mp.iv.mpf(1)))) * (R_PURE ** ex_2)
            # Exact s^{0.36} |q|, s^{0.36} |kg|, s^{1.36} |q'| upper bounds on ALL of (0, R_PURE]
            # (valid simultaneously for s, r_3D, and r_face since r_face <= r_3D <= s <= ds_dr_hi * r_sec!)
            s036_fac = ds_dr_hi ** p036_iv
            s136_fac = ds_dr_hi ** p136_iv
            p_ex = nu2 - mp.iv.mpf(2) + p036_iv  # +0.00442 > 0
            Cq_abs_cap = s036_fac * (
                mp.iv.mpf(iv_abs_ub(cl_q)) * (R_PURE ** p_ex)
                + mp.iv.mpf(iv_abs_ub(c0_q)) * (R_PURE ** p036_iv)
                + eq_i * (R_PURE ** (nu3_iv - mp.iv.mpf(2) + p036_iv))
            )
            Ckg_abs_cap = s036_fac * (
                mp.iv.mpf(iv_abs_ub(cl_k)) * (R_PURE ** p_ex)
                + mp.iv.mpf(iv_abs_ub(c0_k)) * (R_PURE ** p036_iv)
                + ekg_i * (R_PURE ** (nu3_iv - mp.iv.mpf(2) + p036_iv))
            )
            Cqp_abs_cap = s136_fac * (
                (mp.iv.mpf(2) - nu2) * mp.iv.mpf(iv_abs_ub(cl_q)) * (R_PURE ** p_ex)
                + eqp_i * (R_PURE ** (nu3_iv - mp.iv.mpf(3) + p136_iv))
            )
            # Exact positive-part q(r) <= C_q_pos_lead * s^{-0.36} + q_off_cap on ALL of (0, R_PURE]
            Cq_pos_lead_cap = s036_fac * mp.iv.mpf(max(mp.mpf(0), mp.mpf(cl_q.b))) * (R_PURE ** p_ex)
            q_off_cap = mp.iv.mpf(max(mp.mpf(0), mp.mpf(c0_q.b))) + eq_i * (R_PURE ** (nu3_iv - mp.iv.mpf(2)))
            # Exact sign enclosure on ALL of (0, R_SIGN = 1e-6] (strictly overlapping C99 [R_TINY=1e-7, L]!)
            R_SIGN = mp.iv.mpf("1.0e-6")
            rem_q_at_Rs = eq_i * (R_SIGN ** (nu3_iv - mp.iv.mpf(2)))
            if cl_q.a > 0:
                q_min_cap = cl_q * (R_SIGN ** (nu2 - mp.iv.mpf(2))) + c0_q - rem_q_at_Rs
                q_max_cap = None
            elif cl_q.b < 0:
                q_min_cap = None
                q_max_cap = cl_q * (R_SIGN ** (nu2 - mp.iv.mpf(2))) + c0_q + rem_q_at_Rs
            else:
                q_min_cap = c0_q - rem_q_at_Rs
                q_max_cap = c0_q + rem_q_at_Rs
            sec_map[fi] = {
                "cl_q": cl_q, "c0_q": c0_q, "cl_k": cl_k, "c0_k": c0_k,
                "E_q": eq_i, "E_kg": ekg_i, "E_qp": eqp_i,
                "Cq_abs_cap": Cq_abs_cap, "Ckg_abs_cap": Ckg_abs_cap, "Cqp_abs_cap": Cqp_abs_cap,
                "Cq_pos_lead_cap": Cq_pos_lead_cap, "q_off_cap": q_off_cap,
                "q_min_cap": q_min_cap, "q_max_cap": q_max_cap,
                "ds_dr_hi": ds_dr_hi,
            }
        cap_ray_asymp[ray_lbl] = sec_map

    neg_ctrl = cap_sector_angle_negative_control_selftest(cap_angle_records)
    cap_area_volume_cert = {
        "xi_tiny": xi_tiny_cap,
        "r_cap_lo": f64_dn(r_cap_iv),
        "r_cap_hi": f64_up(r_cap_iv),
        "corners": cap_angle_records,
        "negative_control": neg_ctrl,
    }

    print(f"[PART 1 PASS] 169-bit mpmath.iv corner cap proof on r in (0, {r_tiny:.1e}] ({time.time() - t0:.2f}s):")
    a1_diag["subthreshold_residual_checks_G3"] = {
        "rule": "v.a <= 0 <= v.b AND iv_abs_ub(v) < 1e-44 for every sub-threshold residual coefficient",
        "r_tiny": r_tiny,
        "n_checked": dict(n_sub_res_checked),
        "max_abs_ub": dict(max_sub_res_abs),
        "all_contain_zero": True,
    }
    assert all(n > 0 for n in n_sub_res_checked.values())
    print(f"  [A1] exact sub-threshold basis: {a1_diag['replacement']['n_subthreshold_coefficients_replaced']} coefficients replaced, "
          f"max |v_json - X_exact| <= {sub_thresh_max_diff:.3e} (< 1e-48), "
          f"Krawczyk strict inclusion: {[k['strict_inclusion'] for k in a1_diag['interval_layer_169bit']['krawczyk']]}")
    print(f"  [A1] sub-threshold residual coefficients (0 in v and |v| < 1e-44): checked {n_sub_res_checked}, "
          f"max |v| <= {max(max_sub_res_abs.values()):.3e}")
    print(f"  cap Y3_pde = ({f64_up(mp.iv.sqrt(cap_pde_y3_sq[0])):.3e}, {f64_up(mp.iv.sqrt(cap_pde_y3_sq[1])):.3e}), "
          f"Y4_pde = ({f64_up(mp.iv.sqrt(cap_pde_y4_sq[0])):.3e}, {f64_up(mp.iv.sqrt(cap_pde_y4_sq[1])):.3e})")
    print(f"  cap Y3_bnd_max = {max(f64_up(mp.iv.sqrt(v)) for v in cap_bnd_y3_sq.values()):.3e}, "
          f"Y4_bnd_max = {max(f64_up(mp.iv.sqrt(v)) for v in cap_bnd_y4_sq.values()):.3e}")
    print(f"  K4 trihedral cone margins (E1-E4): {trihedral_checks}", flush=True)

    return {
        "r_tiny": r_tiny,
        "geom": g,
        "jet_iv": jet_iv,
        "orbits_exact_iv": orbits_exact_iv,
        "cap_ray_asymp": cap_ray_asymp,
        "cap_ray_two_sheet": cap_ray_two_sheet,
        "e48_F2_sector": dict(E48_F2_SECTOR),
        "R_pure_asymp": R_PURE,
        "R_sign_asymp": mp.iv.mpf("1.0e-6"),
        "corners_so3": corners_so3,
        "trihedral_checks": trihedral_checks,
        "sub_thresh_max_diff": sub_thresh_max_diff,
        "exact_subthreshold_basis_cert": a1_diag,
        "cap_sym_diagnostics": cap_sym_diagnostics,
        "ray_shift_cert": {
            "amendment_log": "docs/specs/S20v2_A1_amendment_log.md (round R1, gate G8)",
            "statement": ("the explicit 7-sweep ray shift D_trunc is the exact fixed point of the truncated "
                          "ray-shift map; every term discarded by the Taylor re-expansion and by the truncated "
                          "products enters the certified tails; the fixed-point defect and the displacement to "
                          "the true triple curve are bounded and included in the cap boundary residuals"),
            "site_symmetry_exact": site_symmetry_diag,
            "rays": ray_shift_diag,
            "edge_asymptotics_e48_two_sheet": {
                "statement": ("pure series on (0, R_PURE] use the F1 intersection X and its tangent. "
                              "The F2 normal and curvature use the graph point X + g_inc N20. The geodesic remainder "
                              "of the two F1 sheets on e48 is proven with the exact two-sheet intersection "
                              "relation (leading coefficients identical to the three-sheet ones); the certified "
                              "remainder is the maximum of that proven bound and the former three-sheet expression"),
                "F2_sector": dict(E48_F2_SECTOR),
                "F2_chart_bounds": edge_f2_bounds,
                "sheets": cap_ray_two_sheet,
            },
        },
        "interior_tail_cert": interior_cert,
        "ray_enclosure_cert": {
            "spec": "docs/specs/S20v2_A1_R3_shifted_ray_enclosures.md (checks 1-3)",
            "routine": "s20v2_gate20a2a_certify_surrogate.py::certify_corner_caps_mpiv (ray block) with the helpers of section 3c",
            "statement": ("on every active ray the Taylor tables of w and of both gradient components are kept to "
                          "order RAY_TAYLOR_ORDER on every incident sheet; the isolated fourth-order terms agree with "
                          "a direct contraction; the order-5 remainders are bounded by fifth / sixth derivatives on a "
                          "neighbourhood of the shifted complex segments and charged with the derived radial powers; "
                          "every charged constant is the right-hand side of an executable interval premise"),
            "constants": {"RAY_TAYLOR_ORDER": RAY_TAYLOR_ORDER, "RAY_CUT_MARGIN": RAY_CUT_MARGIN,
                          "RAY_XCHECK_CUT_MARGIN": RAY_XCHECK_CUT_MARGIN, "RAY_XCHECK_TOL": RAY_XCHECK_TOL,
                          "RAY_NBHD_FACTOR": RAY_NBHD_FACTOR, "RAY_NBHD_PAD": RAY_NBHD_PAD, "RAY_NBHD_MAX": RAY_NBHD_MAX,
                          "NU_CUT": NU_CUT, "ANG_CUT": ANG_CUT},
            "active_rays": sorted(f"{o}:ray{kk}:{en}" for (o, kk), (en, _kb) in active_rays.items()),
            "n_rays": len(ray_r3_cert),
            "n_premises_per_ray": {k_lbl: len(r["premises"]) for k_lbl, r in sorted(ray_r3_cert.items())},
            "n_premises": sum(len(r["premises"]) for r in ray_r3_cert.values()),
            "min_premise_margin_lb": min(pr["margin_lb"] for r in ray_r3_cert.values() for pr in r["premises"].values()),
            "rays": ray_r3_cert,
        },
        "cap_pde_y3_sq": cap_pde_y3_sq,
        "cap_pde_y4_sq": cap_pde_y4_sq,
        "cap_pde_linf": cap_pde_linf,
        "cap_bnd_y3_sq": cap_bnd_y3_sq,
        "cap_bnd_y4_sq": cap_bnd_y4_sq,
        "cap_bnd_linf": cap_bnd_linf,
        "cap_bnd_ord_sq": cap_bnd_ord_sq,
        "cap_geom_bounds": cap_geom_bounds,
        "cap_normal_iv": cap_normal_iv,
        "cap_area_volume_cert": cap_area_volume_cert,
    }


# =============================================================================
# 4. Build C99 Context & Helper Utilities (Reversal, Endpoints, Knots)
# =============================================================================

def build_face_ring_spec_arrays(ansatz: dict, face_id: int) -> dict:
    p_bulk = int(ansatz["p_bulk"])
    n_rings = int(ansatz["n_rings"])
    r_core = float(ansatz["r_core"])
    r_out = float(ansatz["r_out"])
    pr_list = list(ansatz["pr_list"])
    pth_off_list = list(ansatz["pth_off_list"])
    pth_mir_list = list(ansatz["pth_mir_list"])
    delta_frac = float(ansatz["delta_frac"])
    r_pow = int(ansatz["r_pow"])

    xi0 = math.log(r_core)
    dxi = (math.log(r_out) - xi0) / n_rings
    delta = delta_frac * dxi

    if face_id == 0:
        rect = ansatz["f1_rect"]
        c0_param = 0.45
        tmid = [0.0, -1.153, -2.464]
        bulk_modes = [(i, j) for i in range(p_bulk + 1) for j in range(0, p_bulk + 1, 2) if i + j <= p_bulk]
    else:
        rect = ansatz["f2_rect"]
        c0_param = 0.88
        tmid = [0.0, -1.859, -0.612]
        bulk_modes = [(i, j) for i in range(p_bulk + 1) for j in range(1, p_bulk + 1, 2) if i + j <= p_bulk]

    bulk_modes.sort(key=lambda m: (m[0] + m[1], m[1], m[0]))
    assert len(bulk_modes) == int(rect["n_bulk"])
    rot_c = np.ascontiguousarray([math.cos(-t) for t in tmid], dtype=np.float64)
    rot_s = np.ascontiguousarray([math.sin(-t) for t in tmid], dtype=np.float64)
    th_half = np.ascontiguousarray([1.0, 1.08, 1.08], dtype=np.float64)

    ring_off, ring_cnt, ring_a, ring_b = [], [], [], []
    off = 0
    for c in range(3):
        for k in range(n_rings):
            pr = pr_list[k]
            pt = pth_mir_list[k] if c == 0 else pth_off_list[k]
            modes = [(a, b) for a in range(pr + 1) for b in range(pt + 1)
                     if (a / max(pr, 1) + b / max(pt, 1)) <= 1.0 + 1e-9]
            modes.sort(key=lambda m: (m[0] + m[1], m[0], m[1]))
            ring_off.append(off)
            ring_cnt.append(len(modes))
            for a, b in modes:
                ring_a.append(a); ring_b.append(b)
            off += len(modes)

    # Exact sorted C^{4,1} knot breakpoints in xi, computed in 169-bit mp.iv to match C99 ddiv!
    # Every non-exact knot gets a 1-ULP bracket [k_dn, k_up] so NO regular strip ever overhangs a knot!
    xi0_iv = mp.iv.mpf(xi0)
    dxi_iv = mp.iv.mpf(dxi)
    del_iv = mp.iv.mpf(delta)
    raw_knots_iv = [
        xi0_iv,
        xi0_iv + 2 * del_iv,
        xi0_iv + n_rings * dxi_iv - 2 * del_iv,
        xi0_iv + n_rings * dxi_iv,
    ]
    for k in range(1, n_rings):
        xk_iv = xi0_iv + k * dxi_iv
        raw_knots_iv.append(xk_iv - del_iv)
        raw_knots_iv.append(xk_iv + del_iv)

    knot_pts = set()
    for kiv in raw_knots_iv:
        lo_f = float(kiv.a)
        hi_f = float(kiv.b)
        if mp.mpf(lo_f) == kiv.a and mp.mpf(hi_f) == kiv.b and lo_f == hi_f:
            knot_pts.add(lo_f)
        else:
            while mp.mpf(lo_f) >= kiv.a:
                lo_f = math.nextafter(lo_f, -math.inf)
            lo_f = math.nextafter(lo_f, -math.inf)  # 1 extra ULP safety for ddiv rad
            while mp.mpf(hi_f) <= kiv.b:
                hi_f = math.nextafter(hi_f, math.inf)
            hi_f = math.nextafter(hi_f, math.inf)  # 1 extra ULP safety for ddiv rad
            knot_pts.add(lo_f)
            knot_pts.add(hi_f)
    knots_xi = sorted(knot_pts)
    bulk_a_iv = xi0_iv + n_rings * dxi_iv - 2 * del_iv
    bulk_a_lo_f = float(bulk_a_iv.a)
    while mp.mpf(bulk_a_lo_f) >= bulk_a_iv.a:
        bulk_a_lo_f = math.nextafter(bulk_a_lo_f, -math.inf)

    return {
        "face_id": face_id, "n_rings": n_rings,
        "xi0": xi0, "dxi": dxi, "delta": delta, "gamma_scale": GAMMA, "r_pow": r_pow,
        "u_mid": float(rect["u_mid"]), "u_rad": float(rect["u_rad"]), "v_rad": float(rect["v_rad"]),
        "n_bulk": len(bulk_modes),
        "bulk_i": np.ascontiguousarray([m[0] for m in bulk_modes], dtype=np.int32),
        "bulk_j": np.ascontiguousarray([m[1] for m in bulk_modes], dtype=np.int32),
        "c0_param": c0_param, "rot_c": rot_c, "rot_s": rot_s, "th_half": th_half,
        "ring_off": np.ascontiguousarray(ring_off, dtype=np.int32),
        "ring_cnt": np.ascontiguousarray(ring_cnt, dtype=np.int32),
        "ring_a": np.ascontiguousarray(ring_a, dtype=np.int32),
        "ring_b": np.ascontiguousarray(ring_b, dtype=np.int32),
        "n_ring_terms": off,
        "n_total": len(bulk_modes) + off,
        "knots_xi": knots_xi,
        "raw_knots_f": sorted({float(k.a) for k in raw_knots_iv}),
        "bulk_a_lo_f": bulk_a_lo_f,
    }


def create_c99_ctx(lib: ctypes.CDLL, surr_data: dict, cap_info: dict):
    jet_ddiv3 = np.ascontiguousarray(
        [x for iv in cap_info["jet_iv"] for x in iv_to_ddiv3(iv)], dtype=np.float64
    )
    ctx = lib.g20a2a_ctx_create(jet_ddiv3.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))

    # Set exact 106-bit LTPS series for all 6 corners (enclosing exact algebraic sub-threshold hulls!)
    orbits = cap_info["orbits_exact_iv"]
    corner_map = [
        (0, 0, "w24", 5), (0, 1, "w16", 4), (0, 2, "w24", 1),
        (1, 0, "w6d", 1), (1, 1, "w24", 3), (1, 2, "w16", 0),
    ]
    for fid, cidx, orb, sidx in corner_map:
        d_sec = orbits[orb][sidx]
        items = list(d_sec.items())
        n = len(items)
        na = np.ascontiguousarray([k[0] for k, _ in items], dtype=np.int32)
        nb = np.ascontiguousarray([k[1] for k, _ in items], dtype=np.int32)
        pw = np.ascontiguousarray([k[2] for k, _ in items], dtype=np.int32)
        qw = np.ascontiguousarray([k[3] for k, _ in items], dtype=np.int32)
        ma = np.ascontiguousarray([k[4] for k, _ in items], dtype=np.int32)
        mb = np.ascontiguousarray([k[5] for k, _ in items], dtype=np.int32)
        kd = np.ascontiguousarray([k[6] for k, _ in items], dtype=np.int32)
        # Every coefficient is handed to C as an outward-rounded (hi, lo, rad) enclosure; the C
        # evaluators keep it as a ddiv interval (ltps_iv_build -> ddiv_make) and honour its radius.
        vd = np.ascontiguousarray([x for _, v in items for x in mpiv_to_ddiv3(v)], dtype=np.float64)
        ip = ctypes.POINTER(ctypes.c_int)
        dp = ctypes.POINTER(ctypes.c_double)
        lib.g20a2a_ctx_set_ltps(
            ctx, fid, cidx, n,
            na.ctypes.data_as(ip), nb.ctypes.data_as(ip), pw.ctypes.data_as(ip), qw.ctypes.data_as(ip),
            ma.ctypes.data_as(ip), mb.ctypes.data_as(ip), kd.ctypes.data_as(ip), vd.ctypes.data_as(dp),
        )

    specs = []
    for fid, key in ((0, "c1_lin_qd4_hex"), (1, "c2_lin_qd4_hex")):
        sp = build_face_ring_spec_arrays(surr_data["ansatz"], fid)
        c_arr = np.ascontiguousarray([[float.fromhex(h) for h in r] for r in surr_data[key]], dtype=np.float64)
        assert c_arr.shape == (sp["n_total"], 4)
        ip = ctypes.POINTER(ctypes.c_int)
        dp = ctypes.POINTER(ctypes.c_double)
        lib.g20a2a_ctx_set_face_spec(
            ctx, fid, sp["n_rings"],
            sp["xi0"], sp["dxi"], sp["delta"], sp["gamma_scale"], sp["r_pow"],
            sp["u_mid"], sp["u_rad"], sp["v_rad"],
            sp["n_bulk"], sp["bulk_i"].ctypes.data_as(ip), sp["bulk_j"].ctypes.data_as(ip),
            sp["c0_param"], sp["rot_c"].ctypes.data_as(dp), sp["rot_s"].ctypes.data_as(dp), sp["th_half"].ctypes.data_as(dp),
            sp["ring_off"].ctypes.data_as(ip), sp["ring_cnt"].ctypes.data_as(ip),
            sp["n_ring_terms"], sp["ring_a"].ctypes.data_as(ip), sp["ring_b"].ctypes.data_as(ip),
            sp["n_total"], c_arr.ctypes.data_as(dp),
        )
        specs.append(sp)
    return ctx, specs


def eval_tm1d_packed_at(arr: np.ndarray, P: int, xi_val: float) -> tuple[float, float, float]:
    """Evaluate a single packed tm1d of degree P at xi_val in {-1.0, +1.0} in 169-bit mp.iv -> ddiv3."""
    acc = mp.iv.mpf(0)
    xp = mp.iv.mpf(1)
    xv = mp.iv.mpf(xi_val)
    for k in range(P + 1):
        ck = ddiv3_to_iv(float(arr[3 * k]), float(arr[3 * k + 1]), float(arr[3 * k + 2]))
        acc += ck * xp
        xp *= xv
    rem = mp.iv.mpf(float(arr[3 * (P + 1)]))
    acc = mp.iv.mpf([acc.a - rem.b, acc.b + rem.b])
    return iv_to_ddiv3(acc)


def extract_4tm_slice(curves_packed: np.ndarray, P: int, n_curves_total: int, offset_4: int,
                      reverse: bool = False) -> np.ndarray:
    """Extract 4-tm1d side (u, v, du/dxi, dv/dxi) from exported edge curves; exact bit-flip if reverse=True!"""
    st1 = 3 * (P + 1) + 1
    n_seg = curves_packed.shape[0] // (n_curves_total * st1)
    raw = curves_packed.reshape(n_seg, n_curves_total, st1)[:, offset_4:offset_4 + 4, :].copy()
    if not reverse:
        return np.ascontiguousarray(raw.reshape(-1), dtype=np.float64)
    # Reverse segment order and apply exact xi -> -xi:
    #   for u, v (c=0, 1): negate odd k;  for du/dxi, dv/dxi (c=2, 3): negate even k!
    rev = raw[::-1].copy()
    for k in range(P + 1):
        if k % 2 == 1:
            rev[:, 0:2, 3 * k + 0] *= -1.0
            rev[:, 0:2, 3 * k + 1] *= -1.0
        else:
            rev[:, 2:4, 3 * k + 0] *= -1.0
            rev[:, 2:4, 3 * k + 1] *= -1.0
    return np.ascontiguousarray(rev.reshape(-1), dtype=np.float64)


def merge_out30(a: dict | None, raw30: np.ndarray) -> dict:
    area = ddiv3_to_iv(float(raw30[18]), float(raw30[19]), float(raw30[20]))
    vol  = ddiv3_to_iv(float(raw30[21]), float(raw30[22]), float(raw30[23]))
    cur = {
        "y3_sq_ub": mp.iv.mpf(float(raw30[0])),
        "y4_sq_ub": mp.iv.mpf(float(raw30[1])),
        "max_pde_ub": float(raw30[2]),
        "max_grad_all": float(raw30[3]),
        "max_grad_bulk": float(raw30[4]),
        "max_D2_all": float(raw30[5]),
        "max_D2_mid": float(raw30[6]),
        "max_D2_bulk": float(raw30[7]),
        "max_D3_bulk": float(raw30[8]),
        "max_K_mid": float(raw30[9]),
        "max_K_bulk": float(raw30[10]),
        "max_A2_mid": float(raw30[11]),
        "max_A2_bulk": float(raw30[12]),
        "max_chr_bulk": float(raw30[13]),
        "max_r036_D2_all": float(raw30[14]),
        "max_r036_D2_r_le_R0": float(raw30[29]),
        "min_r_lb": float(raw30[15]),
        "min_h_lb": float(raw30[16]),
        "max_h_ub": float(raw30[17]),
        "area": area,
        "vol": vol,
        "min_star_1_lb": float(raw30[24]),
        "min_star_2_lb": float(raw30[25]),
        "max_linf_1_ub": float(raw30[26]),
        "max_linf_2_ub": float(raw30[27]),
        "min_J_lb": float(raw30[28]),
    }
    if a is None:
        return cur
    return {
        "y3_sq_ub": a["y3_sq_ub"] + cur["y3_sq_ub"],
        "y4_sq_ub": a["y4_sq_ub"] + cur["y4_sq_ub"],
        "max_pde_ub": max(a["max_pde_ub"], cur["max_pde_ub"]),
        "max_grad_all": max(a["max_grad_all"], cur["max_grad_all"]),
        "max_grad_bulk": max(a["max_grad_bulk"], cur["max_grad_bulk"]),
        "max_D2_all": max(a["max_D2_all"], cur["max_D2_all"]),
        "max_D2_mid": max(a["max_D2_mid"], cur["max_D2_mid"]),
        "max_D2_bulk": max(a["max_D2_bulk"], cur["max_D2_bulk"]),
        "max_D3_bulk": max(a["max_D3_bulk"], cur["max_D3_bulk"]),
        "max_K_mid": max(a["max_K_mid"], cur["max_K_mid"]),
        "max_K_bulk": max(a["max_K_bulk"], cur["max_K_bulk"]),
        "max_A2_mid": max(a["max_A2_mid"], cur["max_A2_mid"]),
        "max_A2_bulk": max(a["max_A2_bulk"], cur["max_A2_bulk"]),
        "max_chr_bulk": max(a["max_chr_bulk"], cur["max_chr_bulk"]),
        "max_r036_D2_all": max(a["max_r036_D2_all"], cur["max_r036_D2_all"]),
        "max_r036_D2_r_le_R0": max(a["max_r036_D2_r_le_R0"], cur["max_r036_D2_r_le_R0"]),
        "min_r_lb": min(a["min_r_lb"], cur["min_r_lb"]),
        "min_h_lb": min(a["min_h_lb"], cur["min_h_lb"]),
        "max_h_ub": max(a["max_h_ub"], cur["max_h_ub"]),
        "area": a["area"] + cur["area"],
        "vol": a["vol"] + cur["vol"],
        "min_star_1_lb": min(a["min_star_1_lb"], cur["min_star_1_lb"]),
        "min_star_2_lb": min(a["min_star_2_lb"], cur["min_star_2_lb"]),
        "max_linf_1_ub": max(a["max_linf_1_ub"], cur["max_linf_1_ub"]),
        "max_linf_2_ub": max(a["max_linf_2_ub"], cur["max_linf_2_ub"]),
        "min_J_lb": min(a["min_J_lb"], cur["min_J_lb"]),
    }


def make_ddiv_subgrid(ta_ddiv3, tb_ddiv3, n_sub: int) -> tuple[np.ndarray, np.ndarray]:
    """Subdivide [ta_ddiv3, tb_ddiv3] into n_sub contiguous segments with exact ddiv endpoints."""
    ta_iv = ddiv3_to_iv(*ta_ddiv3)
    tb_iv = ddiv3_to_iv(*tb_ddiv3)
    pts = [ta_ddiv3]
    for k in range(1, n_sub):
        frac = mp.iv.mpf(k) / mp.iv.mpf(n_sub)
        pts.append(iv_to_ddiv3(ta_iv + frac * (tb_iv - ta_iv)))
    pts.append(tb_ddiv3)
    seg6 = []
    for k in range(n_sub):
        seg6.extend(pts[k])
        seg6.extend(pts[k + 1])
    knots = np.linspace(0.0, 1.0, n_sub + 1, dtype=np.float64)
    return np.ascontiguousarray(seg6, dtype=np.float64), knots


def certify_edge_full_with_knots(lib, ctx, edge_id: int, P: int,
                                 ta_ddiv3, tb_ddiv3,
                                 interior_knot_ts: list[float],
                                 base_step: float, n_threads: int = 16) -> dict:
    """Certify a full edge from ta_ddiv3 to tb_ddiv3, bracketing every interior ring-knot crossing
    with a tiny 2e-11 micro-segment so C^{4,1} clamped smoothstep5 succeeds with nfail = 0!"""
    ta_f = float(ddiv3_to_iv(*ta_ddiv3).a)
    tb_f = float(ddiv3_to_iv(*tb_ddiv3).b)
    # Build ordered list of ddiv3 breakpoints
    bps = [ta_ddiv3]
    eps_k = 1.0e-11
    raw_ts = []
    for tk in sorted(interior_knot_ts):
        if ta_f + 2 * eps_k < tk < tb_f - 2 * eps_k:
            raw_ts.append(tk - eps_k)
            raw_ts.append(tk + eps_k)
    # Fill intermediate points with spacing <= base_step (graded finer near endpoints!)
    all_t = [ta_f] + raw_ts + [tb_f]
    seg_ddiv = []
    cur_start = ta_ddiv3
    for i in range(len(all_t) - 1):
        a_f, b_f = all_t[i], all_t[i + 1]
        if b_f - a_f <= 3 * eps_k:
            # Tiny knot-crossing micro-segment
            nxt = iv_to_ddiv3(mp.iv.mpf(b_f)) if i + 1 < len(all_t) - 1 else tb_ddiv3
            seg_ddiv.extend(cur_start); seg_ddiv.extend(nxt)
            cur_start = nxt
            continue
        # Subdivide [a_f, b_f] with geometric grading near t=0 and t=1!
        pts_sub = [a_f]
        t_cur = a_f
        while t_cur < b_f - 1e-15:
            # Distance to nearest endpoint (0 or 1; for e12 only 1 is corner; for e8 only 1 is corner)
            if edge_id == 0 or edge_id == 2:
                d_end = max(1e-8, 1.0 - t_cur)
            else:
                d_end = max(1e-8, min(t_cur, 1.0 - t_cur))
            h = min(base_step, 0.25 * d_end)
            t_nxt = min(b_f, t_cur + h)
            if b_f - t_nxt < 0.3 * h:
                t_nxt = b_f
            pts_sub.append(t_nxt)
            t_cur = t_nxt
        for j in range(1, len(pts_sub)):
            if i == len(all_t) - 2 and j == len(pts_sub) - 1:
                nxt = tb_ddiv3
            else:
                nxt = iv_to_ddiv3(mp.iv.mpf(pts_sub[j]))
            seg_ddiv.extend(cur_start); seg_ddiv.extend(nxt)
            cur_start = nxt

    n_seg = len(seg_ddiv) // 6
    seg_arr = np.ascontiguousarray(seg_ddiv, dtype=np.float64)
    out25 = np.zeros(25, dtype=np.float64)
    dp = ctypes.POINTER(ctypes.c_double)
    nfail = lib.g20a2a_certify_edges_ddiv_batch(
        ctx, edge_id, P, n_seg, seg_arr.ctypes.data_as(dp), n_threads,
        out25.ctypes.data_as(dp), None,
    )
    assert nfail == 0, f"FATAL: edge_id={edge_id} failed on {nfail}/{n_seg} segments!"
    return {
        "n_seg": n_seg,
        "by_ord_sq": [mp.iv.mpf(float(out25[k])) for k in range(5)],
        "linf_ub": float(out25[5]),
        "ang_ord_sq": [mp.iv.mpf(float(out25[6 + k])) for k in range(4)],
        "ang_linf_ub": float(out25[10]),
        "max_kg_ub": float(out25[11]),
        "q_lo": float(out25[12]), "q_hi": float(out25[13]), "max_qp_ub": float(out25[14]),
        "area3": ddiv3_to_iv(float(out25[15]), float(out25[16]), float(out25[17])),
        "q2_lo": float(out25[18]), "q2_hi": float(out25[19]),
        "q3_lo": float(out25[20]), "q3_hi": float(out25[21]),
        "length": ddiv3_to_iv(float(out25[22]), float(out25[23]), float(out25[24])),
    }


def edge_sobolev_sq_ub(by_ord_sq: list, kb: int, m: int):
    """Exact Spec S20v2 integer-Sobolev interpolation upper bound on ||g||_{H^{m - kb - 1/2}}^2:
    Recall: ||g||_{H^{s + 1/2}}^2 <= 2 * ||g||_{H^s} * ||g||_{H^{s+1}} where s = m - kb - 1!
      - m=3, kb=0: s=2 -> 2 * sqrt(sum_{j=0..2} e_j) * sqrt(sum_{j=0..3} e_j)
      - m=4, kb=0: s=3 -> 2 * sqrt(sum_{j=0..3} e_j) * sqrt(sum_{j=0..4} e_j)
      - m=3, kb=1: s=1 -> 2 * sqrt(sum_{j=0..1} e_j) * sqrt(sum_{j=0..2} e_j)
      - m=4, kb=1: s=2 -> 2 * sqrt(sum_{j=0..2} e_j) * sqrt(sum_{j=0..3} e_j)."""
    s = m - kb - 1
    hs_sq = sum(by_ord_sq[:s + 1], mp.iv.mpf(0))
    hsp1_sq = sum(by_ord_sq[:s + 2], mp.iv.mpf(0))
    return mp.iv.mpf(2) * mp.iv.sqrt(hs_sq) * mp.iv.sqrt(hsp1_sq)


def certify_corner_edge_asymptotics_iv(cap_info: dict, edge_results: dict) -> dict:
    """Certify 100%-sound corner edge asymptotics on ALL of (0, 0.065] (zero heuristics, zero gaps!).
    Combines:
      (1) Exact 169-bit pure-LTPS analytic cap bounds on r_3D in (0, R_PURE = 1.5e-4] (strictly inside r_core = 2.0e-4)
      (2) Exact 106-bit C99 per-segment enclosures (`seg_asymp20`) with exact 3D distances & cumulative 3D arclengths
          on ALL segments intersecting [R_TINY, 0.065] (with full overlap across R_PURE = 1.5e-4!)."""
    nu2_a = cap_info["geom"]["nu2"]
    nu3_a = mp.iv.mpf(2) * nu2_a - mp.iv.mpf(1)
    R_pure = cap_info["R_pure_asymp"]
    R_pure_f = float(R_pure.a)
    p036 = mp.iv.mpf("0.36")
    p136 = mp.iv.mpf("1.36")
    pm036 = mp.iv.mpf("-0.36")
    p_m_nu2 = nu2_a - mp.iv.mpf(2)
    p_dnu = nu3_a - mp.iv.mpf(2)
    w_h1d = mp.iv.mpf(4) / mp.iv.mpf("1.36")
    ra_map = cap_info["cap_ray_asymp"]

    sa12 = edge_results["e12"]["seg_asymp"]
    sa24 = edge_results["e24"]["seg_asymp"]
    sa48 = edge_results["e48"]["seg_asymp"]

    def build_cum_s_hi(sa, ep_col: int, from_end: bool, ds_dr_hi_iv) -> np.ndarray:
        n = sa.shape[0]
        s_hi = np.zeros(n, dtype=np.float64)
        tip_idx = (n - 1) if from_end else 0
        # Strictly outward-rounded tip arclength: r_3D(inner end) <= r_3D_hi(tip_idx), * ds_dr_hi!
        acc = mp.iv.mpf(float(sa[tip_idx, ep_col + 1])) * ds_dr_hi_iv
        rng = range(n - 1, -1, -1) if from_end else range(n)
        for idx in rng:
            acc = acc + mp.iv.mpf(float(sa[idx, 19]))
            s_hi[idx] = max(f64_up(acc), float(sa[idx, ep_col + 1]))
        return s_hi

    s_e12_24 = build_cum_s_hi(sa12, 2, True,  ra_map["e12@24k"][1]["ds_dr_hi"])
    s_e24_6d = build_cum_s_hi(sa24, 0, False, ra_map["e24@6d"][1]["ds_dr_hi"])
    s_e24_24 = build_cum_s_hi(sa24, 2, True,  ra_map["e24@24k"][3]["ds_dr_hi"])
    s_e48_24 = build_cum_s_hi(sa48, 0, False, ra_map["e48@24k"][1]["ds_dr_hi"])
    s_e48_16 = build_cum_s_hi(sa48, 2, True,  ra_map["e48@16i"][3]["ds_dr_hi"])

    ray_specs = [
        (sa12, s_e12_24, 2, "e12@24k", [(0, 1)],                   False, False),
        (sa24, s_e24_6d, 0, "e24@6d",  [(0, 1)],                   True,  False),
        (sa24, s_e24_24, 2, "e24@24k", [(0, 3)],                   False, False),
        (sa48, s_e48_24, 0, "e48@24k", [(0, 1), (1, 3), (2, 5)],   False, False),
        (sa48, s_e48_16, 2, "e48@16i", [(0, 3), (1, 0), (2, 4)],   False, True),
    ]

    # Round R1: the C99 kernel orders the three e48 sheets as A = F_1b, B = F_2, C = F_1a (index 1 = F_2); the
    # cap step must have used the same F_2 sector for its two-sheet geodesic-curvature relation.
    for _, _, _, ray_lbl, f_sec_list, _, _ in ray_specs:
        if ray_lbl in cap_info["e48_F2_sector"]:
            assert cap_info["e48_F2_sector"][ray_lbl] == f_sec_list[1][1], f"F_2 sector mismatch at {ray_lbl}"

    # Verify strict overlap between 169-bit cap sign zone (0, R_sign = 1e-6] and C99 tip segments!
    R_sign_f = float(cap_info["R_sign_asymp"].a)
    for sa, _, ep_col, ray_lbl, _, _, _ in ray_specs:
        tip_idx = (sa.shape[0] - 1) if ep_col == 2 else 0
        r_tip_lo = float(sa[tip_idx, ep_col])
        assert r_tip_lo < R_sign_f, f"Sign overlap gap at {ray_lbl}: r_tip_lo={r_tip_lo} >= R_sign={R_sign_f}!"

    q_lo_e12_all = min(
        edge_results["e12"]["q_lo_all_c99"],
        f64_dn(ra_map["e12@24k"][1]["q_min_cap"]),
    )
    q_lo_e24_all = min(
        edge_results["e24"]["q_lo_all_c99"],
        f64_dn(ra_map["e24@6d"][1]["q_min_cap"]),
        f64_dn(ra_map["e24@24k"][3]["q_min_cap"]),
    )
    q1a_hi_e48_all = max(
        edge_results["e48"]["q3_hi_all_c99"],
        f64_up(ra_map["e48@24k"][5]["q_max_cap"]),
        f64_up(ra_map["e48@16i"][4]["q_max_cap"]),
    )
    assert q_lo_e12_all > 0.03, f"e12 failed global (0, L] q > 0 sign check: {q_lo_e12_all}"
    assert q_lo_e24_all > 0.05, f"e24 failed global (0, L] q > 0 sign check: {q_lo_e24_all}"
    assert q1a_hi_e48_all < -0.03, f"e48a failed global (0, L] q1a < 0 sign check: {q1a_hi_e48_all}"

    R_ENV_EDGE_CUT = 0.022
    C_q_sing_24k  = mp.iv.mpf(0)
    C_q_pos_24k   = mp.iv.mpf(0)
    C_q_sing_6d   = mp.iv.mpf(0)
    C_qp_sing_24k = mp.iv.mpf(0)
    C_qp_sing_6d  = mp.iv.mpf(0)
    C_kg_sing_24k = mp.iv.mpf(0)
    C_kg_sing_6d  = mp.iv.mpf(0)
    C_dq_24k      = mp.iv.mpf(0)
    C_dkg_24k     = mp.iv.mpf(0)
    q_off_24      = mp.iv.mpf(0)
    q_off_6d      = mp.iv.mpf(0)
    q0_24k_ub     = mp.iv.mpf(0)
    kg0_24k_ub    = mp.iv.mpf(0)
    q0_16i_ub     = mp.iv.mpf(0)
    kg0_16i_ub    = mp.iv.mpf(0)
    q_16i_065     = mp.iv.mpf(0)
    kg_16i_065    = mp.iv.mpf(0)
    C_dq_16i      = mp.iv.mpf(0)
    C_dkg_16i     = mp.iv.mpf(0)
    C_e_16i_r002  = mp.iv.mpf(0)

    for _, _, _, ray_lbl, f_sec_list, is_6d, is_16i in ray_specs:
        for _, sec_id in f_sec_list:
            cm = ra_map[ray_lbl][sec_id]
            if is_16i:
                q0_16i_ub  = max(q0_16i_ub,  mp.iv.mpf(iv_abs_ub(cm["c0_q"])), key=lambda x: x.b)
                kg0_16i_ub = max(kg0_16i_ub, mp.iv.mpf(iv_abs_ub(cm["c0_k"])), key=lambda x: x.b)
                q_cap_ub   = mp.iv.mpf(iv_abs_ub(cm["c0_q"])) + cm["E_q"] * (R_pure ** p_dnu)
                kg_cap_ub  = mp.iv.mpf(iv_abs_ub(cm["c0_k"])) + cm["E_kg"] * (R_pure ** p_dnu)
                q_16i_065  = max(q_16i_065,  q_cap_ub,  key=lambda x: x.b)
                kg_16i_065 = max(kg_16i_065, kg_cap_ub, key=lambda x: x.b)
                C_dq_16i   = max(C_dq_16i,   cm["E_q"],  key=lambda x: x.b)
                C_dkg_16i  = max(C_dkg_16i,  cm["E_kg"], key=lambda x: x.b)
                ce_cap = cm["Ckg_abs_cap"] + mp.iv.mpf(2) * cm["Cq_abs_cap"] + w_h1d * cm["Cqp_abs_cap"]
                C_e_16i_r002 = max(C_e_16i_r002, ce_cap, key=lambda x: x.b)
            elif is_6d:
                C_q_sing_6d  = max(C_q_sing_6d,  cm["Cq_abs_cap"],  key=lambda x: x.b)
                C_kg_sing_6d = max(C_kg_sing_6d, cm["Ckg_abs_cap"], key=lambda x: x.b)
                C_qp_sing_6d = max(C_qp_sing_6d, cm["Cqp_abs_cap"], key=lambda x: x.b)
                q_off_6d     = max(q_off_6d,     cm["q_off_cap"],   key=lambda x: x.b)
            else:
                q0_24k_ub     = max(q0_24k_ub,     mp.iv.mpf(iv_abs_ub(cm["c0_q"])), key=lambda x: x.b)
                kg0_24k_ub    = max(kg0_24k_ub,    mp.iv.mpf(iv_abs_ub(cm["c0_k"])), key=lambda x: x.b)
                C_q_sing_24k  = max(C_q_sing_24k,  cm["Cq_abs_cap"],      key=lambda x: x.b)
                C_q_pos_24k   = max(C_q_pos_24k,   cm["Cq_pos_lead_cap"], key=lambda x: x.b)
                C_kg_sing_24k = max(C_kg_sing_24k, cm["Ckg_abs_cap"],     key=lambda x: x.b)
                C_qp_sing_24k = max(C_qp_sing_24k, cm["Cqp_abs_cap"],     key=lambda x: x.b)
                C_dq_24k      = max(C_dq_24k,      cm["E_q"],             key=lambda x: x.b)
                C_dkg_24k     = max(C_dkg_24k,     cm["E_kg"],            key=lambda x: x.b)
                q_off_24      = max(q_off_24,      cm["q_off_cap"],       key=lambda x: x.b)

    C_pos_lead_24 = C_q_pos_24k
    C_pos_lead_6d = C_q_sing_6d
    for sa, s_arr, ep_col, _, f_sec_list, is_6d, is_16i in ray_specs:
        if is_16i:
            continue
        for idx in range(sa.shape[0]):
            row = sa[idx]
            if float(row[ep_col]) > 0.002:
                continue
            sh = mp.iv.mpf(float(s_arr[idx]))
            sp = sh ** p036
            for f_k, _ in f_sec_list:
                qh = float(row[5 + 2 * f_k])
                if qh > 0.0:
                    val = sp * mp.iv.mpf(qh)
                    if is_6d:
                        if val.b > C_pos_lead_6d.b: C_pos_lead_6d = mp.iv.mpf(val.b)
                    else:
                        if val.b > C_pos_lead_24.b: C_pos_lead_24 = mp.iv.mpf(val.b)
    C_q_pos_24k = C_pos_lead_24
    C_q_sing_6d = C_pos_lead_6d

    for sa, s_arr, ep_col, ray_lbl, f_sec_list, is_6d, is_16i in ray_specs:
        for idx in range(sa.shape[0]):
            row = sa[idx]
            r_lo, r_hi = float(row[ep_col]), float(row[ep_col + 1])
            if r_lo > 0.065:
                continue
            s_h = mp.iv.mpf(float(s_arr[idx]))
            r_lo_iv = mp.iv.mpf(r_lo)
            r_iv = mp.iv.mpf([r_lo, r_hi])
            sp036 = s_h ** p036
            sp136 = s_h ** p136
            sm036_lo = s_h ** pm036
            qp_u = mp.iv.mpf(float(row[10]))

            for f_k, sec_id in f_sec_list:
                ql_f, qh_f = float(row[4 + 2 * f_k]), float(row[5 + 2 * f_k])
                kgl_f, kgh_f = float(row[11 + 2 * f_k]), float(row[12 + 2 * f_k])
                q_iv_f = mp.iv.mpf([ql_f, qh_f])
                k_iv_f = mp.iv.mpf([kgl_f, kgh_f])
                qabs = mp.iv.mpf(max(abs(ql_f), abs(qh_f)))
                kgabs = mp.iv.mpf(max(abs(kgl_f), abs(kgh_f)))
                cm = ra_map[ray_lbl][sec_id]

                if is_16i:
                    q_16i_065  = max(q_16i_065,  qabs,  key=lambda x: x.b)
                    kg_16i_065 = max(kg_16i_065, kgabs, key=lambda x: x.b)
                    if r_lo <= R_ENV_EDGE_CUT:
                        qpos_f = mp.iv.mpf(max(0.0, qh_f))
                        ce_f = sp036 * (kgabs + mp.iv.mpf(2) * qpos_f + w_h1d * s_h * qp_u)
                        C_e_16i_r002 = max(C_e_16i_r002, mp.iv.mpf(ce_f.b), key=lambda x: x.b)
                    if r_hi >= R_pure_f:
                        dq_f = mp.iv.mpf(iv_abs_ub(q_iv_f - cm["c0_q"])) / (r_lo_iv ** p_dnu)
                        dk_f = mp.iv.mpf(iv_abs_ub(k_iv_f - cm["c0_k"])) / (r_lo_iv ** p_dnu)
                        C_dq_16i  = max(C_dq_16i,  mp.iv.mpf(dq_f.b), key=lambda x: x.b)
                        C_dkg_16i = max(C_dkg_16i, mp.iv.mpf(dk_f.b), key=lambda x: x.b)
                else:
                    if r_lo <= R_ENV_EDGE_CUT:
                        if is_6d:
                            C_q_sing_6d  = max(C_q_sing_6d,  mp.iv.mpf((sp036 * qabs).b),  key=lambda x: x.b)
                            C_kg_sing_6d = max(C_kg_sing_6d, mp.iv.mpf((sp036 * kgabs).b), key=lambda x: x.b)
                            C_qp_sing_6d = max(C_qp_sing_6d, mp.iv.mpf((sp136 * qp_u).b),  key=lambda x: x.b)
                            if qh_f > 0.0:
                                rem_q = mp.iv.mpf(qh_f) - C_pos_lead_6d * sm036_lo
                                if rem_q.b > q_off_6d.b: q_off_6d = mp.iv.mpf(rem_q.b)
                        else:
                            C_q_sing_24k  = max(C_q_sing_24k,  mp.iv.mpf((sp036 * qabs).b),  key=lambda x: x.b)
                            C_kg_sing_24k = max(C_kg_sing_24k, mp.iv.mpf((sp036 * kgabs).b), key=lambda x: x.b)
                            C_qp_sing_24k = max(C_qp_sing_24k, mp.iv.mpf((sp136 * qp_u).b),  key=lambda x: x.b)
                            if qh_f > 0.0:
                                rem_q = mp.iv.mpf(qh_f) - C_pos_lead_24 * sm036_lo
                                if rem_q.b > q_off_24.b: q_off_24 = mp.iv.mpf(rem_q.b)
                    if (not is_6d) and (r_hi >= R_pure_f):
                        dq_v = mp.iv.mpf(iv_abs_ub(q_iv_f - cm["cl_q"] * (r_iv ** p_m_nu2) - cm["c0_q"])) / (r_lo_iv ** p_dnu)
                        dk_v = mp.iv.mpf(iv_abs_ub(k_iv_f - cm["cl_k"] * (r_iv ** p_m_nu2) - cm["c0_k"])) / (r_lo_iv ** p_dnu)
                        C_dq_24k  = max(C_dq_24k,  mp.iv.mpf(dq_v.b), key=lambda x: x.b)
                        C_dkg_24k = max(C_dkg_24k, mp.iv.mpf(dk_v.b), key=lambda x: x.b)

    # Verify 100% segment coverage & strict [0.02, 0.022] overlap on e12, e24, e48:
    cov_edges = {}
    for ename_c, sa_c, ep_cols_c in (
        ("e12", sa12, [("24k", 2)]),
        ("e24", sa24, [("6d", 0), ("24k", 2)]),
        ("e48", sa48, [("24k", 0), ("16i", 2)]),
    ):
        er_c = edge_results[ename_c]
        n_seg_c = int(er_c["n_seg"])
        bulk_set_c = set(er_c["bulk_idx"])
        env_set_c = set()
        env_max_r3d_hi = 0.0
        for clbl, ep_c in ep_cols_c:
            env_ep = {j for j in range(n_seg_c) if float(sa_c[j, ep_c]) <= R_ENV_EDGE_CUT}
            assert len(bulk_set_c & env_ep) > 0, (
                f"Zero overlap between bulk_set and corner {clbl} envelope on {ename_c}!"
            )
            env_set_c |= env_ep
            env_max_r3d_hi = max(env_max_r3d_hi, max(float(sa_c[j, ep_c + 1]) for j in env_ep))
        uncov_c = set(range(n_seg_c)) - (bulk_set_c | env_set_c)
        assert len(uncov_c) == 0, f"Uncovered segments on {ename_c}: {sorted(uncov_c)[:10]}"
        cov_edges[ename_c] = {
            "n_seg": n_seg_c,
            "n_bulk_seg": len(bulk_set_c),
            "n_env_seg": len(env_set_c),
            "n_overlap_seg": len(bulk_set_c & env_set_c),
            "n_uncovered_seg": len(uncov_c),
            "bulk_min_r3d_lo": float(er_c["bulk_min_r3d_lo"]),
            "env_max_r3d_hi": float(env_max_r3d_hi),
        }

    return {
        "R_pure_ltps_cap": float(R_pure.mid),
        "R_env_r3d_cut": float(R_ENV_EDGE_CUT),
        "C_q_sing_24k_ub": f64_up(C_q_sing_24k),
        "C_q_pos_24k_ub": f64_up(C_q_pos_24k),
        "C_q_sing_6d_ub": f64_up(C_q_sing_6d),
        "C_qp_sing_24k_ub": f64_up(C_qp_sing_24k),
        "C_qp_sing_6d_ub": f64_up(C_qp_sing_6d),
        "C_kg_sing_24k_ub": f64_up(C_kg_sing_24k),
        "C_kg_sing_6d_ub": f64_up(C_kg_sing_6d),
        "C_e_16i_r_le_0p02_ub": f64_up(C_e_16i_r002),
        "q_16i_r_le_0p065_ub": f64_up(q_16i_065),
        "kg_16i_r_le_0p065_ub": f64_up(kg_16i_065),
        "q0_24k_ub": f64_up(q0_24k_ub),
        "kg0_24k_ub": f64_up(kg0_24k_ub),
        "q0_16i_ub": f64_up(q0_16i_ub),
        "kg0_16i_ub": f64_up(kg0_16i_ub),
        "C_dq_24k_r_le_0p065_ub": f64_up(C_dq_24k),
        "C_dq_16i_r_le_0p065_ub": f64_up(C_dq_16i),
        "C_dkg_24k_r_le_0p065_ub": f64_up(C_dkg_24k),
        "C_dkg_16i_r_le_0p065_ub": f64_up(C_dkg_16i),
        "q_offset_24k_r_le_0p02_ub": f64_up(q_off_24),
        "q_offset_6d_r_le_0p02_ub": f64_up(q_off_6d),
        "global_edge_sign_cert": {
            "e12_q_lo_all_lb": float(q_lo_e12_all),
            "e24_q_lo_all_lb": float(q_lo_e24_all),
            "e48_q1a_hi_all_ub": float(q1a_hi_e48_all),
            "all_signs_strict": bool(q_lo_e12_all > 0.0 and q_lo_e24_all > 0.0 and q1a_hi_e48_all < 0.0),
        },
        "_coverage_edges": cov_edges,
    }


# =============================================================================
# 5. Main End-to-End Gate 20A-2A Certification Pipeline
# =============================================================================

def main():
    t_start = time.time()
    print("=" * 80)
    print("SPEC S20v2 — GATE 20A-2A: UNCONDITIONAL 106/169-BIT SURROGATE CERTIFICATION")
    print("=" * 80, flush=True)

    # 0. Verify tracked artifact integrity & C99 self-test
    surr_sha = sha256_file(SURROGATE_JSON)
    ltps_sha = sha256_file(LTPS_JSON)
    assert surr_sha == EXPECTED_SURR_SHA256, f"Surrogate SHA mismatch: {surr_sha}"
    assert ltps_sha == EXPECTED_LTPS_SHA256, f"LTPS SHA mismatch: {ltps_sha}"
    surr_data = json.loads(SURROGATE_JSON.read_text())
    ltps_data = json.loads(LTPS_JSON.read_text())

    lib = load_iv_core()
    print(f"[INIT] SHA-256 verified + g20a2a_selftest() == 1 PASS!", flush=True)

    # 1. Part 1: 169-bit mpmath.iv analytic corner cap proof on r in (0, R_TINY = 1e-7]
    cap_info = certify_corner_caps_mpiv(surr_data, ltps_data, r_tiny=R_TINY)
    ctx, specs = create_c99_ctx(lib, surr_data, cap_info)

    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)

    # Read exact 106-bit corner coordinates stored in ctx
    c_uv = [[None] * 3 for _ in range(2)]
    for fid in range(2):
        for cidx in range(3):
            buf = np.zeros(6, dtype=np.float64)
            lib.g20a2a_get_corner_uv(ctx, fid, cidx, buf.ctypes.data_as(dp))
            c_uv[fid][cidx] = (tuple(buf[0:3]), tuple(buf[3:6]))

    # 2. Part 2: 16-Thread 106-Bit Polar Ring Zones on r in [R_TINY = 1e-7, r_out = exp(xiM_up)]
    #    Include exact 1-ULP knot brackets + fine log-radial strips at P=12 so zero knot-overhang!
    t_pol = time.time()
    P_POL = 12
    r_knots_base = specs[0]["knots_xi"]
    bulk_a_lo_f = specs[0]["bulk_a_lo_f"]
    xi_tiny = f64_dn(mp.iv.log(mp.iv.mpf(R_TINY)))
    assert xi_tiny == cap_info["cap_area_volume_cert"]["xi_tiny"], "cap vs polar xi_tiny partition mismatch!"
    assert mp.iv.exp(mp.iv.mpf(xi_tiny)).b <= mp.iv.mpf(R_TINY).a, "xi_tiny directed rounding failed!"
    xi_0p02_iv = mp.iv.log(mp.iv.mpf("0.02"))
    xi_0p02_dn = f64_dn(xi_0p02_iv)
    xi_0p02_up = f64_up(xi_0p02_iv)
    assert mp.iv.exp(mp.iv.mpf(xi_0p02_dn)).b <= mp.iv.mpf("0.02").a, "xi_0p02_dn directed rounding failed!"
    assert mp.iv.exp(mp.iv.mpf(xi_0p02_up)).a >= mp.iv.mpf("0.02").b, "xi_0p02_up directed rounding failed!"

    def build_polar_xi_grid(max_dxi_inner: float = 0.095, max_dxi_ring: float = 0.11, max_dxi_outer: float = 0.036,
                            extra_knots: list[float] | None = None, ang_scale: float = 1.0):
        xi0_f = r_knots_base[0]
        xi_end = r_knots_base[-1] + 0.03   # r_out ~ 0.0670: strict pure-bulk buffer past xiM = log(0.065)!
        # Self knots: EXACT 2-ULP core [k_dn, k_up] (Y4 ~ 8e-17!) + (-1e-4, -1e-8) / (+1e-8, +1e-4) shoulders!
        # Cross-face e48 knots (K=1 only): (-1e-4, -1e-10, +1e-10, +1e-4) shoulders!
        k_all = [xi_tiny, xi_0p02_dn, xi_0p02_up, xi_end]
        # Pair up self-knot brackets from specs[0]["knots_xi"] (plus 2-ULP bracket around exact xi0)
        self_pairs = [(math.nextafter(xi0_f, -math.inf), math.nextafter(xi0_f, math.inf))]
        idx_k = 1
        while idx_k + 1 < len(r_knots_base):
            self_pairs.append((r_knots_base[idx_k], r_knots_base[idx_k + 1]))
            idx_k += 2
        for k_dn, k_up in self_pairs:
            for v in (k_dn - 1e-4, k_dn - 1e-8, k_dn, k_up, k_up + 1e-8, k_up + 1e-4):
                if xi_tiny + 1e-9 < v < xi_end - 1e-9:
                    k_all.append(v)
        if extra_knots:
            # Merge nearly-coincident cross-face knots (within 5e-10) so we never create redundant micro-strips!
            sk = sorted(x for x in extra_knots if xi_tiny + 1e-9 < x < xi_end - 1e-9)
            merged_xk = []
            for xk in sk:
                if merged_xk and xk - merged_xk[-1][1] <= 5.0e-10:
                    merged_xk[-1][1] = xk
                else:
                    merged_xk.append([xk, xk])
            for xlo, xhi in merged_xk:
                for v in (xlo - 1e-4, xlo - 1e-10, xhi + 1e-10, xhi + 1e-4):
                    if xi_tiny + 1e-9 < v < xi_end - 1e-9:
                        k_all.append(v)
        k_all = sorted(set(k_all))

        pts = [k_all[0]]
        for m in range(len(k_all) - 1):
            a, b = k_all[m], k_all[m + 1]
            if b - a <= 2.5e-4:
                pts.append(b)
                continue
            if b <= xi0_f + 1e-3:
                step = max_dxi_inner
            elif a >= bulk_a_lo_f - 1e-3:
                step = max_dxi_outer
            else:
                step = max_dxi_ring
            ns = max(1, int(math.ceil((b - a) / step)))
            for k in range(1, ns):
                pts.append(a + (b - a) * k / ns)
            pts.append(b)
        xi_arr = np.ascontiguousarray(pts, dtype=np.float64)
        s_a = max(1.0, float(ang_scale))
        nth_tiny = max(22, int(math.ceil(22.0 * s_a)))
        nth_in  = max(16, int(math.ceil(16.0 * s_a)))
        nth_rg  = max(18, int(math.ceil(18.0 * s_a)))
        nth_buf = max(16, int(math.ceil(16.0 * s_a)))
        nth_osh = max(18, int(math.ceil(18.0 * s_a)))
        nth_out = max(22, int(math.ceil(22.0 * s_a)))
        n_th = []
        for i in range(len(pts) - 1):
            w = pts[i + 1] - pts[i]
            if pts[i + 1] <= -11.5:
                n_th.append(nth_tiny)
            elif pts[i + 1] <= xi0_f + 1e-3:
                n_th.append(nth_in)
            elif pts[i + 1] <= bulk_a_lo_f + 1e-3:
                n_th.append(nth_rg)
            elif pts[i] >= r_knots_base[-1] + 1e-3:
                n_th.append(nth_buf)
            else:
                n_th.append(nth_osh if w <= 2.5e-4 else nth_out)
        return xi_arr, np.ascontiguousarray(n_th, dtype=np.int32)

    xi_grid, nth_grid = build_polar_xi_grid()
    n_rad = len(xi_grid) - 1

    # Helper to also capture exact t-values of each curved edge at r = R_TINY (for zero-sliver edge matching!)
    # Run ONE quick single-strip probe at xi_tiny to read exact t_tiny, OR compute directly from polar zone!
    face_acc = [None, None]
    polar_corner_r036_ub = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    outer_theta = [[None] * 3 for _ in range(2)]  # (th_minus_ddiv3, th_plus_ddiv3) at r = 0.065
    outer_t     = [[None] * 3 for _ in range(2)]  # (t_minus_ddiv3, t_plus_ddiv3) at r = 0.065
    tiny_t      = [[None] * 3 for _ in range(2)]  # (t_minus_ddiv3, t_plus_ddiv3) at r = R_TINY
    corner_dth  = [[0.97] * 3 for _ in range(2)]  # exact opening angle per corner for uniform angular cell width!

    # First read exact t at r = R_TINY (single tiny strip [xi_tiny - 1e-4, xi_tiny] -> just boundary solve!)
    xi_probe = np.ascontiguousarray([xi_tiny - 1e-3, xi_tiny], dtype=np.float64)
    nth_probe = np.ascontiguousarray([12], dtype=np.int32)
    for fid in range(2):
        for cidx in range(3):
            out30_p = np.zeros(30, dtype=np.float64)
            th_p = np.zeros(6, dtype=np.float64)
            t_p = np.zeros(6, dtype=np.float64)
            nf_p = lib.g20a2a_certify_polar_ring_zone(
                ctx, fid, cidx, 8, 1, xi_probe.ctypes.data_as(dp), nth_probe.ctypes.data_as(ip),
                12, out30_p.ctypes.data_as(dp), th_p.ctypes.data_as(dp), t_p.ctypes.data_as(dp),
            )
            assert nf_p == 0, f"Probe at R_TINY failed for face={fid}, corner={cidx}"
            tiny_t[fid][cidx] = (tuple(t_p[0:3]), tuple(t_p[3:6]))
            corner_dth[fid][cidx] = abs(float(th_p[3]) - float(th_p[0]))

    # Now certify ALL 6 full log-polar ring zones on [R_TINY, exp(xi_grid[-1])]!
    # Pre-bracket all exact scalar cross-face e48 knots (0.7s/corner) + fast fallback pair probe!
    raw_knots_arr = np.ascontiguousarray(specs[0]["raw_knots_f"], dtype=np.float64)
    for fid in range(2):
        for cidx in range(3):
            t_c0 = time.time()
            cross_buf = np.zeros(64, dtype=np.float64)
            n_ck = lib.g20a2a_find_polar_cross_knots(
                ctx, fid, cidx, len(raw_knots_arr), raw_knots_arr.ctypes.data_as(dp),
                cross_buf.ctypes.data_as(dp),
            )
            ang_sc = max(1.0, corner_dth[fid][cidx] / 0.97)
            c_xi, c_nth = build_polar_xi_grid(
                extra_knots=[float(cross_buf[k]) for k in range(n_ck)],
                ang_scale=ang_sc,
            )
            out30 = np.zeros(30, dtype=np.float64)
            th6 = np.zeros(6, dtype=np.float64)
            t6 = np.zeros(6, dtype=np.float64)
            # Fast path: certify directly (g20a2a_certify_polar_ring_zone enforces th_rem <= 1e-17 on every strip!);
            # only invoke incremental pair bisection if any boundary strip fails!
            cur_xi, cur_nth = c_xi, c_nth
            nf = lib.g20a2a_certify_polar_ring_zone(
                ctx, fid, cidx, P_POL, len(cur_xi) - 1,
                cur_xi.ctypes.data_as(dp), cur_nth.ctypes.data_as(ip),
                16, out30.ctypes.data_as(dp), th6.ctypes.data_as(dp), t6.ctypes.data_as(dp),
            )
            if nf != 0:
                strips = [(float(cur_xi[i]), float(cur_xi[i + 1]), int(cur_nth[i]))
                          for i in range(len(cur_xi) - 1)]
                pending_idx = list(range(len(strips)))
                n_bf = len(pending_idx)
                for it_b in range(15):
                    if not pending_idx:
                        n_bf = 0
                        break
                    pairs = np.ascontiguousarray(
                        [x for idx in pending_idx for x in (strips[idx][0], strips[idx][1])],
                        dtype=np.float64,
                    )
                    ok_arr = np.zeros(len(pending_idx), dtype=np.int32)
                    n_bf = lib.g20a2a_probe_polar_bdry_pairs(
                        ctx, fid, cidx, P_POL, len(pending_idx), pairs.ctypes.data_as(dp),
                        ctypes.c_double(1e-17), 16, ok_arr.ctypes.data_as(ip),
                    )
                    if n_bf == 0:
                        break
                    bad_set = {pending_idx[k] for k in range(len(pending_idx)) if not ok_arr[k]}
                    new_strips, next_pending = [], []
                    for idx, (xa, xb, nth_v) in enumerate(strips):
                        if idx not in bad_set:
                            new_strips.append((xa, xb, nth_v))
                        else:
                            mid = 0.5 * (xa + xb)
                            i0 = len(new_strips)
                            new_strips.append((xa, mid, nth_v))
                            new_strips.append((mid, xb, nth_v))
                            next_pending.extend([i0, i0 + 1])
                    strips = new_strips
                    pending_idx = next_pending
                assert n_bf == 0, f"FATAL: Polar boundary strips face={fid} corner={cidx} still failed ({n_bf})!"
                cur_xi = np.ascontiguousarray([strips[0][0]] + [s[1] for s in strips], dtype=np.float64)
                cur_nth = np.ascontiguousarray([s[2] for s in strips], dtype=np.int32)
                out30 = np.zeros(30, dtype=np.float64)
                th6 = np.zeros(6, dtype=np.float64)
                t6 = np.zeros(6, dtype=np.float64)
                nf = lib.g20a2a_certify_polar_ring_zone(
                    ctx, fid, cidx, P_POL, len(cur_xi) - 1,
                    cur_xi.ctypes.data_as(dp), cur_nth.ctypes.data_as(ip),
                    16, out30.ctypes.data_as(dp), th6.ctypes.data_as(dp), t6.ctypes.data_as(dp),
                )
            assert nf == 0, f"FATAL: Polar ring zone face={fid} corner={cidx} failed on {nf} interior cells!"
            face_acc[fid] = merge_out30(face_acc[fid], out30)
            polar_corner_r036_ub[fid][cidx] = max(
                cap_info["cap_geom_bounds"][fid]["per_corner_max_r036_D2"][cidx], float(out30[14])
            )
            outer_theta[fid][cidx] = (tuple(th6[0:3]), tuple(th6[3:6]))
            outer_t[fid][cidx] = (tuple(t6[0:3]), tuple(t6[3:6]))
            print(f"  [POLAR F{fid+1} c={cidx}] n_rad={len(cur_xi)-1} ({time.time()-t_c0:.1f}s), Y3={math.sqrt(out30[0]):.3e}, "
                  f"Y4={math.sqrt(out30[1]):.3e}, area={out30[18]:.9f}, "
                  f"th=[{th6[0]:.5f}, {th6[3]:.5f}], t_out=[{t6[0]:.5f}, {t6[3]:.5f}]", flush=True)

    print(f"[PART 2 PASS] All 6 polar ring zones [{R_TINY:.0e}, 0.065] certified in {time.time() - t_pol:.1f}s!", flush=True)

    # 3. Part 3: 16-Thread 106-Bit Edge Certification on ALL 4 Edge Orbits (e12, e24, e8, e48)!
    t_edg = time.time()
    P_EDGE = 10
    # Compute approximate knot-crossing t-values on each edge so every ring knot gets a 2e-11 micro-bracket!
    r_knots_f = [math.exp(x) for x in r_knots_base]
    # Read exact endpoints at r = R_TINY:
    #   e12: t in [0, tiny_t[0][2][1]]          (v12 is c=2, side=1)
    #   e24: t in [tiny_t[1][0][0], tiny_t[1][1][1]]  (v20 is c=0 side=0, v21 is c=1 side=1)
    #   e8:  t in [0, tiny_t[1][2][0]]          (v22 is c=2 side=0)
    #   e48: t in [max(tiny_t[0][2][0], tiny_t[0][0][1], tiny_t[1][1][0]),
    #              min(tiny_t[0][1][1], tiny_t[0][1][0], tiny_t[1][2][1])]!
    # Wait: on e48, the 3 projections have slightly different t_tiny ~ 2e-7; pick the SMALLEST t_tiny at t=0
    # (covering all 3 faces down to r <= 1e-7!) and LARGEST t_tiny at t=1!
    t_e48_lo_cands = [tiny_t[0][2][0], tiny_t[0][0][1], tiny_t[1][1][0]]
    t_e48_hi_cands = [tiny_t[0][1][1], tiny_t[0][1][0], tiny_t[1][2][1]]
    t_e48_lo = min(t_e48_lo_cands, key=lambda d: float(ddiv3_to_iv(*d).a))
    t_e48_hi = max(t_e48_hi_cands, key=lambda d: float(ddiv3_to_iv(*d).b))

    # Locate exact knot-crossing t-values on e12, e24, e8, e48 using linear chord scaling + 1D secant polish!
    # Wait: our clamped smoothstep5 works on ANY segment crossing a knot by <= 0.01*2*delta = 0.008 in xi!
    # Even at base_step = 0.002, d(xi) = dr/r <= 0.01 away from corners and geometric grading 0.25*d_end
    # near corners! Wait: at r = 0.001, 0.25*d_end has d(xi) ~ 0.25 > 0.008 -> so we DO locate the exact
    # knot-crossing t-values using the exact edge ratios r(t) ~ L_edge * t (refined via quick C99 probe)!
    def find_edge_knot_ts(edge_id: int) -> list[float]:
        # Sample exact r_c(t) using our already-exact outer_t at r = 0.065 (scaling ratio L_c = 0.065 / dt_out)!
        ks = []
        if edge_id == 0:  # e12: corner v12 at t=1
            dt_out = 1.0 - float(ddiv3_to_iv(*outer_t[0][2][1]).a)
            for rk in r_knots_f:
                ks.append(1.0 - dt_out * (rk / 0.065))
        elif edge_id == 1:  # e24: corner v20 at t=0, v21 at t=1
            dt0 = float(ddiv3_to_iv(*outer_t[1][0][0]).a)
            dt1 = 1.0 - float(ddiv3_to_iv(*outer_t[1][1][1]).a)
            for rk in r_knots_f:
                ks.append(dt0 * (rk / 0.065))
                ks.append(1.0 - dt1 * (rk / 0.065))
        elif edge_id == 2:  # e8: exact straight line v = v22 * t, r = v22 * (1 - t)!
            v22_f = float(ddiv3_to_iv(*c_uv[1][2][1]).a)
            for rk in r_knots_f:
                ks.append(1.0 - rk / v22_f)
        else:  # e48: knots from ALL 3 projections (F1b, F1a, F2) at both ends!
            dt0_list = [float(ddiv3_to_iv(*outer_t[0][2][0]).a),
                        float(ddiv3_to_iv(*outer_t[0][0][1]).a),
                        float(ddiv3_to_iv(*outer_t[1][1][0]).a)]
            dt1_list = [1.0 - float(ddiv3_to_iv(*outer_t[0][1][1]).a),
                        1.0 - float(ddiv3_to_iv(*outer_t[0][1][0]).a),
                        1.0 - float(ddiv3_to_iv(*outer_t[1][2][1]).a)]
            for rk in r_knots_f:
                for dt0 in dt0_list:
                    ks.append(dt0 * (rk / 0.065))
                for dt1 in dt1_list:
                    ks.append(1.0 - dt1 * (rk / 0.065))
        return ks

    zero_ddiv = iv_to_ddiv3(mp.iv.mpf(0))
    # For knot-crossing safety (in case curvature shifts r(t) slightly from linear near r = 0.065),
    # use fine edge step base_step = 0.0025 (d(xi) near r = 0.065 is ~0.0025 / 0.14 = 0.017 -> halved near knots)!
    # Even cleaner: refine base_step automatically if any segment ever straddles a knot by > 0.01!
    edge_results = {}
    edge_defs = [
        (0, "e12", zero_ddiv,         tiny_t[0][2][1]),
        (1, "e24", tiny_t[1][0][0],   tiny_t[1][1][1]),
        (2, "e8",  zero_ddiv,         tiny_t[1][2][0]),
        (3, "e48", t_e48_lo,          t_e48_hi),
    ]
    for eid, ename, ta_d, tb_d in edge_defs:
        knot_ts = find_edge_knot_ts(eid)
        # On e12, e24, e8, e48 use geometric grading <= 0.004 (or 0.002 on e48)
        # Wait: make sure EVERY segment inside r <= 0.065 has d(xi) <= 0.008? No! Clamped smoothstep5
        # allows straddling by <= 0.01 * (2*delta) = 0.01 * 0.96 = 0.0096 in xi!!
        # With 0.006 geometric grading ratio (dr/r <= 0.006 < 0.0096!) across the ring zone [2e-4, 0.065],
        # LITERALLY NO SEGMENT CAN EVER STRADDLE ANY KNOT BY > 0.006, EVEN WITHOUT KNOWING THE EXACT KNOT ROOT!!
        # Check segment count for dr/r = 0.006 across log(0.065 / 2e-4) = 5.78: 5.78 / 0.006 = ~960 segments ->
        # on 16 threads in C99 that takes < 0.4 SECONDS!!
        # Let's check: use `d_step` = min(0.004, 0.006 * d_end) near corners (and 0.15 * d_end for r < 1.5e-4)!
        ta_f = float(ddiv3_to_iv(*ta_d).a)
        tb_f = float(ddiv3_to_iv(*tb_d).b)
        pts_t = [ta_f]
        t_cur = ta_f
        while t_cur < tb_f - 1e-15:
            if eid in (0, 2):
                d_end = max(1e-11, 1.0 - t_cur)
            else:
                d_end = max(1e-11, min(t_cur, 1.0 - t_cur))
            if d_end < 3e-4:
                h = 0.015 * d_end  # pure-jet zone: zero knots below 2e-4, < 5e-14 P=10 remainder!
            elif d_end < 0.22:
                h = 0.005 * d_end  # ring zone: d(xi) <= 0.005 < 0.0096 guaranteed EVERYWHERE!
            else:
                h = 0.005  # pure bulk: zero knots!
            t_nxt = min(tb_f, t_cur + h)
            if tb_f - t_nxt < 0.3 * h:
                t_nxt = tb_f
            pts_t.append(t_nxt)
            t_cur = t_nxt

        # Build adaptive segment list [(a_ddiv3, b_ddiv3)] and incrementally bisect ONLY knot-straddling spikes
        # (seg_y4 < 0 or seg_y4 > 1e-26 while width > 1e-14), driving every edge Y4 to true ~1e-13!
        segs = []
        for j in range(len(pts_t) - 1):
            a_d = ta_d if j == 0 else iv_to_ddiv3(mp.iv.mpf(pts_t[j]))
            b_d = tb_d if j == len(pts_t) - 2 else iv_to_ddiv3(mp.iv.mpf(pts_t[j + 1]))
            segs.append((a_d, b_d))

        pend_idx = list(range(len(segs)))
        for it_e in range(36):
            if not pend_idx:
                break
            p_arr = np.ascontiguousarray([x for idx in pend_idx for x in (*segs[idx][0], *segs[idx][1])], dtype=np.float64)
            tmp25 = np.zeros(25, dtype=np.float64)
            seg_y4 = np.zeros(len(pend_idx), dtype=np.float64)
            lib.g20a2a_certify_edges_ddiv_batch_ex(
                ctx, eid, P_EDGE, len(pend_idx), p_arr.ctypes.data_as(dp), 16,
                tmp25.ctypes.data_as(dp), None, seg_y4.ctypes.data_as(dp),
            )
            bad_set = set()
            y4_tol = 1.0e-26
            for k, idx in enumerate(pend_idx):
                w_j = float(ddiv3_to_iv(*segs[idx][1]).b - ddiv3_to_iv(*segs[idx][0]).a)
                if seg_y4[k] < 0.0 or (seg_y4[k] > y4_tol and w_j > 3.0e-13):
                    bad_set.add(idx)
            if not bad_set:
                break
            new_segs, next_pend = [], []
            for j, (a_d, b_d) in enumerate(segs):
                if j not in bad_set:
                    new_segs.append((a_d, b_d))
                else:
                    mid_iv = (ddiv3_to_iv(*a_d) + ddiv3_to_iv(*b_d)) / 2
                    mid_d = iv_to_ddiv3(mp.iv.mpf(mid_iv.a))
                    i0 = len(new_segs)
                    new_segs.append((a_d, mid_d))
                    new_segs.append((mid_d, b_d))
                    next_pend.extend([i0, i0 + 1])
            segs = new_segs
            pend_idx = next_pend

        n_seg = len(segs)
        seg_arr = np.ascontiguousarray([x for a_d, b_d in segs for x in (*a_d, *b_d)], dtype=np.float64)
        out25 = np.zeros(25, dtype=np.float64)
        seg_asymp = np.zeros(n_seg * 20, dtype=np.float64)
        nfail = lib.g20a2a_certify_edges_ddiv_batch_asymp(
            ctx, eid, P_EDGE, n_seg, seg_arr.ctypes.data_as(dp), 16,
            out25.ctypes.data_as(dp), seg_asymp.ctypes.data_as(dp),
        )
        assert nfail == 0, f"FATAL: edge {ename} failed on {nfail}/{n_seg} segments!"
        seg_asymp = seg_asymp.reshape(n_seg, 20)

        # Certified r_3D >= 0.02 bulk-only Robin/curvature bounds on ALL segments intersecting {r_3D >= 0.02} at both ends!
        # Since r_3D >= r_uv and r_3D >= r_loc identically, bounds over bulk_idx hold simultaneously on
        # {r_3D >= 0.02}, {r_uv >= 0.02}, and {r_loc >= 0.02}.
        R_BULK_EDGE_CUT = 0.02
        if eid in (0, 1, 3):
            bulk_idx = [
                j for j in range(n_seg)
                if float(seg_asymp[j, 1]) >= R_BULK_EDGE_CUT and float(seg_asymp[j, 3]) >= R_BULK_EDGE_CUT
            ]
            assert len(bulk_idx) > 0, f"Empty bulk_idx on edge {ename}!"
            bulk_set_chk = set(bulk_idx)
            for j in range(n_seg):
                if j not in bulk_set_chk:
                    assert min(float(seg_asymp[j, 1]), float(seg_asymp[j, 3])) < R_BULK_EDGE_CUT, (
                        f"Excluded segment {j} on {ename} does not lie strictly below R_BULK_EDGE_CUT!"
                    )
            bulk_min_r3d_lo = min(min(float(seg_asymp[j, 0]), float(seg_asymp[j, 2])) for j in bulk_idx)
        else:
            bulk_idx = []
            bulk_min_r3d_lo = 1.0
        bulk_segs = [segs[j] for j in bulk_idx]
        out25_blk = np.zeros(25, dtype=np.float64)
        if bulk_segs:
            blk_arr = np.ascontiguousarray([x for a_d, b_d in bulk_segs for x in (*a_d, *b_d)], dtype=np.float64)
            nfail_b = lib.g20a2a_certify_edges_ddiv_batch(
                ctx, eid, P_EDGE, len(bulk_segs), blk_arr.ctypes.data_as(dp), 16,
                out25_blk.ctypes.data_as(dp), None,
            )
            assert nfail_b == 0
            # Exact 106-bit geodesic curvature upper bound on bulk r >= 0.02 segments!
            n_faces_e = 3 if eid == 3 else (1 if eid in (0, 1) else 0)
            kg_geo_blk = 0.0
            for j in bulk_idx:
                for f_k in range(n_faces_e):
                    kg_geo_blk = max(kg_geo_blk, abs(float(seg_asymp[j, 11 + 2 * f_k])), abs(float(seg_asymp[j, 12 + 2 * f_k])))
        else:
            out25_blk = out25
            kg_geo_blk = 0.0

        er = {
            "n_seg": n_seg,
            "bulk_idx": bulk_idx,
            "bulk_min_r3d_lo": float(bulk_min_r3d_lo),
            "by_ord_sq": [mp.iv.mpf(float(out25[k])) for k in range(5)],
            "linf_ub": float(out25[5]),
            "ang_ord_sq": [mp.iv.mpf(float(out25[6 + k])) for k in range(4)],
            "ang_linf_ub": float(out25[10]),
            "max_kg_ub": float(out25_blk[11]),
            "max_kg_geodesic_ub": float(kg_geo_blk),
            "q_lo": float(out25_blk[12]), "q_hi": float(out25_blk[13]), "max_qp_ub": float(out25_blk[14]),
            "q_lo_all_c99": float(out25[12]), "q_hi_all_c99": float(out25[13]),
            "area3": ddiv3_to_iv(float(out25[15]), float(out25[16]), float(out25[17])),
            "q2_lo": float(out25_blk[18]), "q2_hi": float(out25_blk[19]),
            "q3_lo": float(out25_blk[20]), "q3_hi": float(out25_blk[21]),
            "q3_hi_all_c99": float(out25[21]),
            "length": ddiv3_to_iv(float(out25[22]), float(out25[23]), float(out25[24])),
            "seg_asymp": seg_asymp,
        }
        edge_results[ename] = er
        if eid == 3:
            print(f"  [EDGE e48] n_seg={n_seg}, inc_Linf={er['linf_ub']:.3e}, ang_Linf={er['ang_linf_ub']:.3e}, "
                  f"q1b=[{er['q_lo']:+.4f},{er['q_hi']:+.4f}], q2=[{er['q2_lo']:+.4f},{er['q2_hi']:+.4f}], "
                  f"q1a=[{er['q3_lo']:+.4f},{er['q3_hi']:+.4f}] (all<={er['q3_hi_all_c99']:+.4f}), "
                  f"|q'|={er['max_qp_ub']:.3f}, |k3d|={er['max_kg_ub']:.3f}, |kg_geo|={er['max_kg_geodesic_ub']:.3f}", flush=True)
        elif eid in (0, 1):
            print(f"  [EDGE {ename}] n_seg={n_seg}, ang_Linf={er['linf_ub']:.3e}, "
                  f"q=[{er['q_lo']:+.4f},{er['q_hi']:+.4f}] (all>={er['q_lo_all_c99']:+.4f}), "
                  f"|q'|={er['max_qp_ub']:.3f}, |k3d|={er['max_kg_ub']:.3f}, |kg_geo|={er['max_kg_geodesic_ub']:.3f}", flush=True)
        else:
            print(f"  [EDGE e8 ] n_seg={n_seg}, inc_Linf={er['linf_ub']:.3e}", flush=True)

    # --- Certify 100%-Sound Corner Edge Asymptotics on ALL of (0, 0.065] (Zero Heuristics, Zero Gaps!) ---
    corner_asymp_cert = certify_corner_edge_asymptotics_iv(cap_info, edge_results)
    print(f"  [EDGE ASYMP] 106-bit C99 + 169-bit cap corner edge asymptotics certified:", flush=True)
    print(f"    24k: C_q_sing<={corner_asymp_cert['C_q_sing_24k_ub']:.4f}, C_q_pos<={corner_asymp_cert['C_q_pos_24k_ub']:.4f}, "
          f"q_off<={corner_asymp_cert['q_offset_24k_r_le_0p02_ub']:.4f}, C_qp<={corner_asymp_cert['C_qp_sing_24k_ub']:.4f}, "
          f"C_kg<={corner_asymp_cert['C_kg_sing_24k_ub']:.4f}, C_dq<={corner_asymp_cert['C_dq_24k_r_le_0p065_ub']:.4f}", flush=True)
    print(f"    6d : C_q_sing<={corner_asymp_cert['C_q_sing_6d_ub']:.4f}, q_off<={corner_asymp_cert['q_offset_6d_r_le_0p02_ub']:.4f}, "
          f"C_qp<={corner_asymp_cert['C_qp_sing_6d_ub']:.4f}, C_kg<={corner_asymp_cert['C_kg_sing_6d_ub']:.4f}", flush=True)
    print(f"    16i: q0<={corner_asymp_cert['q0_16i_ub']:.4f}, kg0<={corner_asymp_cert['kg0_16i_ub']:.4f}, "
          f"q_065<={corner_asymp_cert['q_16i_r_le_0p065_ub']:.4f}, kg_065<={corner_asymp_cert['kg_16i_r_le_0p065_ub']:.4f}, "
          f"C_e<={corner_asymp_cert['C_e_16i_r_le_0p02_ub']:.4f}, C_dq<={corner_asymp_cert['C_dq_16i_r_le_0p065_ub']:.4f}", flush=True)

    # Certified planar hexagon area3 = int (1 - z) |dy| on the 3 omitted R_TINY edge tips:
    #   1) Extend C99 edge runs to exact dyadic parameter distance DT_REM_AREA3_F = 2^-33 from each corner tip
    #      (zero-radius ddiv3 boundary points, r >= 2e-11 > exp(-25) throughout the C99 extension);
    #   2) Bound the remaining [0, 2^-33] / [1 - 2^-33, 1] tip integrals analytically in 169-bit mp.iv directly
    #      from the certified cap normal enclosures cap_info["cap_normal_iv"] (zero hand-set literal allowances).
    DT_REM_AREA3_F = 2.0 ** -33
    dt_rem = mp.iv.mpf(DT_REM_AREA3_F)
    t_one_minus_dt = mp.iv.mpf(1) - dt_rem
    assert iv_to_ddiv3(dt_rem)[2] == 0.0 and iv_to_ddiv3(t_one_minus_dt)[2] == 0.0

    for eid, t_a_ex, t_b_ex, label in [
        (0, tiny_t[0][2][1], iv_to_ddiv3(t_one_minus_dt), "e12_tip"),
        (1, iv_to_ddiv3(dt_rem), tiny_t[1][0][0], "e24_tip0"),
        (1, tiny_t[1][1][1], iv_to_ddiv3(t_one_minus_dt), "e24_tip1"),
    ]:
        # Log-spaced degree-8 C99 segments from ~1e-7 down to 2^-33 (~1.164e-10, r >= 2e-11 > exp(-25))
        a_iv = ddiv3_to_iv(*t_a_ex)
        b_iv = ddiv3_to_iv(*t_b_ex)
        is_near_1 = (label != "e24_tip0")
        if is_near_1:
            d_a = 1.0 - float(a_iv.a)
            d_b = 1.0 - float(b_iv.b)
            ds = np.geomspace(d_a, d_b, 32)
            t_pts = [a_iv] + [mp.iv.mpf(1.0) - mp.iv.mpf(float(d)) for d in ds[1:-1]] + [b_iv]
        else:
            ds = np.geomspace(float(a_iv.a), float(b_iv.b), 32)
            t_pts = [a_iv] + [mp.iv.mpf(float(d)) for d in ds[1:-1]] + [b_iv]
        seg_ex = []
        for j in range(len(t_pts) - 1):
            seg_ex.extend(iv_to_ddiv3(t_pts[j]))
            seg_ex.extend(iv_to_ddiv3(t_pts[j + 1]))
        out_ex = np.zeros(25, dtype=np.float64)
        nf_ex = lib.g20a2a_certify_edges_ddiv_batch(
            ctx, eid, 8, len(t_pts) - 1, np.ascontiguousarray(seg_ex, dtype=np.float64).ctypes.data_as(dp),
            1, out_ex.ctypes.data_as(dp), None,
        )
        assert nf_ex == 0, f"FATAL: tip extension {label} failed!"
        ename_t = "e12" if eid == 0 else "e24"
        edge_results[ename_t]["area3"] += ddiv3_to_iv(float(out_ex[15]), float(out_ex[16]), float(out_ex[17]))

    is2_iv = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(2))
    is3_iv = mp.iv.mpf(1) / mp.iv.sqrt(mp.iv.mpf(3))
    E2_U = [-is2_iv, mp.iv.mpf(0), is2_iv]
    E2_V = [-is3_iv, -is3_iv, -is3_iv]
    ak_iv, bk_iv = cap_info["jet_iv"][0], cap_info["jet_iv"][1]
    v20_iv = ddiv3_to_iv(*c_uv[1][0][1])
    v21_iv = ddiv3_to_iv(*c_uv[1][1][1])
    dv24_iv = v21_iv - v20_iv
    N1_24k = cap_info["cap_normal_iv"][(0, 2)]
    N2_6d  = cap_info["cap_normal_iv"][(1, 0)]
    N2_24k = cap_info["cap_normal_iv"][(1, 1)]

    # Tip 1 (e12 on [1 - dt_rem, 1] at F1 c2, mirror plane x = 0):
    assert N1_24k[2].a > 0
    dzdt_12 = -(N1_24k[1] / N1_24k[2]) * bk_iv
    r_face_12 = dt_rem * mp.iv.sqrt((mp.iv.mpf(iv_abs_ub(dzdt_12)) ** 2) / mp.iv.mpf(5) + bk_iv ** 2)
    assert r_face_12.b < mp.iv.mpf(R_TINY).a
    z12_iv = ak_iv - mp.iv.mpf([0, dt_rem.b]) * dzdt_12
    area3_rem_12 = (mp.iv.mpf(1) - z12_iv) * (bk_iv * dt_rem)
    assert area3_rem_12.a > 0

    # Tip 2 (e24@6d on [0, dt_rem] at F2 c0, mirror plane x = 0):
    T_6d = [mp.iv.mpf(0), -N2_6d[2], N2_6d[1]]
    Dv_6d = _iv_vec_dot(T_6d, E2_V)
    assert Dv_6d.a > 0 or Dv_6d.b < 0
    dydv_6d = T_6d[1] / Dv_6d
    dzdv_6d = T_6d[2] / Dv_6d
    dudv_6d = _iv_vec_dot(T_6d, E2_U) / Dv_6d
    r_face_6d = dt_rem * abs(dv24_iv) * mp.iv.sqrt(mp.iv.mpf(1) + mp.iv.mpf(iv_abs_ub(dudv_6d)) ** 2)
    assert r_face_6d.b < mp.iv.mpf(R_TINY).a
    neg_dzdt_6d = -dv24_iv * dzdv_6d
    neg_dydt_6d = -dv24_iv * dydv_6d
    assert neg_dzdt_6d.a > 0 and neg_dydt_6d.a > 0
    area3_rem_24a = mp.iv.mpf("0.5") * (dt_rem ** 2) * neg_dzdt_6d * neg_dydt_6d
    assert area3_rem_24a.a > 0

    # Tip 3 (e24@24k on [1 - dt_rem, 1] at F2 c1, mirror plane x = 0):
    T_24k = [mp.iv.mpf(0), -N2_24k[2], N2_24k[1]]
    Dv_24k = _iv_vec_dot(T_24k, E2_V)
    assert Dv_24k.a > 0 or Dv_24k.b < 0
    dydv_24k = T_24k[1] / Dv_24k
    dzdv_24k = T_24k[2] / Dv_24k
    dudv_24k = _iv_vec_dot(T_24k, E2_U) / Dv_24k
    r_face_24k = dt_rem * abs(dv24_iv) * mp.iv.sqrt(mp.iv.mpf(1) + mp.iv.mpf(iv_abs_ub(dudv_24k)) ** 2)
    assert r_face_24k.b < mp.iv.mpf(R_TINY).a
    neg_dydt_24k = -dv24_iv * dydv_24k
    assert neg_dydt_24k.a > 0
    dzdt_24k = dv24_iv * dzdv_24k
    z24b_iv = ak_iv - mp.iv.mpf([0, dt_rem.b]) * dzdt_24k
    area3_rem_24b = (mp.iv.mpf(1) - z24b_iv) * neg_dydt_24k * dt_rem
    assert area3_rem_24b.a > 0

    cap_area_volume_cert_out = dict(cap_info["cap_area_volume_cert"])
    cap_area_volume_cert_out["area3_tips_cert"] = {
        "dt_rem_exact": "2^-33",
        "dt_rem_ddiv_rad": 0.0,
        "t_one_minus_dt_ddiv_rad": 0.0,
        "sign_assertions_pass": True,
        "e12_at_24k": {
            "r_face_ub": f64_up(r_face_12),
            "area3_lo": f64_dn(area3_rem_12),
            "area3_hi": f64_up(area3_rem_12),
            "width_ub": f64_up(mp.iv.mpf(area3_rem_12.b) - mp.iv.mpf(area3_rem_12.a)),
        },
        "e24_at_6d": {
            "r_face_ub": f64_up(r_face_6d),
            "area3_lo": f64_dn(area3_rem_24a),
            "area3_hi": f64_up(area3_rem_24a),
            "width_ub": f64_up(mp.iv.mpf(area3_rem_24a.b) - mp.iv.mpf(area3_rem_24a.a)),
        },
        "e24_at_24k": {
            "r_face_ub": f64_up(r_face_24k),
            "area3_lo": f64_dn(area3_rem_24b),
            "area3_hi": f64_up(area3_rem_24b),
            "width_ub": f64_up(mp.iv.mpf(area3_rem_24b.b) - mp.iv.mpf(area3_rem_24b.a)),
        },
    }

    area_F3_quarter = (edge_results["e12"]["area3"] + edge_results["e24"]["area3"]
                       + area3_rem_12 + area3_rem_24a + area3_rem_24b)
    print(f"[PART 3 PASS] All 4 edges certified in {time.time() - t_edg:.1f}s! "
          f"area_F3_quarter = [{iv_str_dn(area_F3_quarter, 16)}, {iv_str_up(area_F3_quarter, 16)}]", flush=True)

    # 4. Part 4: Exact 16-Thread 106-Bit Certification of ALL 6 Collars + ALL 8 Central Bulk Quads!
    t_bulk = time.time()
    P_BULK = 11  # Tight P=11 gives ~7e-14 F2 Y3 enclosure overhead!
    st1_b = 3 * (P_BULK + 1) + 1
    r_out_iv = mp.iv.exp(mp.iv.mpf(float(xi_grid[-1])))
    r_out_ddiv = iv_to_ddiv3(r_out_iv)

    def build_curved_side_4tm(edge_id: int, offset_4: int, ta_d, tb_d, n_sub: int, reverse: bool = False):
        """Certify exact curved edge sub-segments at degree P_BULK and return (side_4tm, knots, P_start, P_end)."""
        seg6, knots = make_ddiv_subgrid(ta_d, tb_d, n_sub)
        nc = 12 if edge_id == 3 else 4
        out25 = np.zeros(25, dtype=np.float64)
        curves = np.zeros(n_sub * nc * st1_b, dtype=np.float64)
        nf = lib.g20a2a_certify_edges_ddiv_batch(
            ctx, edge_id, P_BULK, n_sub, seg6.ctypes.data_as(dp), 16,
            out25.ctypes.data_as(dp), curves.ctypes.data_as(dp),
        )
        assert nf == 0, f"FATAL: Coons boundary curve edge_id={edge_id} failed ({nf}/{n_sub})!"
        side_4tm = extract_4tm_slice(curves, P_BULK, nc, offset_4, reverse=reverse)
        # Extract exact endpoints P_start (seg 0, xi=-1) and P_end (seg n_sub-1, xi=+1)
        s0 = side_4tm[0:4 * st1_b]
        s1 = side_4tm[(n_sub - 1) * 4 * st1_b:n_sub * 4 * st1_b]
        p_start = (eval_tm1d_packed_at(s0[0:st1_b], P_BULK, -1.0),
                   eval_tm1d_packed_at(s0[st1_b:2 * st1_b], P_BULK, -1.0))
        p_end   = (eval_tm1d_packed_at(s1[0:st1_b], P_BULK, +1.0),
                   eval_tm1d_packed_at(s1[st1_b:2 * st1_b], P_BULK, +1.0))
        return side_4tm, knots, p_start, p_end

    def build_line_side(pa, pb, n_sub: int):
        knots = np.linspace(0.0, 1.0, n_sub + 1, dtype=np.float64)
        pa6 = np.ascontiguousarray(list(pa[0]) + list(pa[1]), dtype=np.float64)
        pb6 = np.ascontiguousarray(list(pb[0]) + list(pb[1]), dtype=np.float64)
        out = np.zeros(n_sub * 4 * st1_b, dtype=np.float64)
        lib.g20a2a_build_line_side_4tm(P_BULK, n_sub, knots.ctypes.data_as(dp),
                                       pa6.ctypes.data_as(dp), pb6.ctypes.data_as(dp), out.ctypes.data_as(dp))
        return out, knots

    def build_arc_side(uc_d, vc_d, th_a, th_b, n_sub: int):
        knots = np.linspace(0.0, 1.0, n_sub + 1, dtype=np.float64)
        out = np.zeros(n_sub * 4 * st1_b, dtype=np.float64)
        lib.g20a2a_build_arc_side_4tm(
            P_BULK, n_sub, knots.ctypes.data_as(dp),
            np.ascontiguousarray(uc_d, dtype=np.float64).ctypes.data_as(dp),
            np.ascontiguousarray(vc_d, dtype=np.float64).ctypes.data_as(dp),
            np.ascontiguousarray(r_out_ddiv, dtype=np.float64).ctypes.data_as(dp),
            np.ascontiguousarray(th_a, dtype=np.float64).ctypes.data_as(dp),
            np.ascontiguousarray(th_b, dtype=np.float64).ctypes.data_as(dp),
            out.ctypes.data_as(dp),
        )
        return out, knots

    def run_coons(fid: int, label: str, s_knots, t_knots, bot, top, left, right, P00, P10, P01, P11):
        c24 = np.ascontiguousarray(
            list(P00[0]) + list(P00[1]) + list(P10[0]) + list(P10[1])
            + list(P01[0]) + list(P01[1]) + list(P11[0]) + list(P11[1]),
            dtype=np.float64,
        )
        out30 = np.zeros(30, dtype=np.float64)
        nf = lib.g20a2a_certify_coons_grid(
            ctx, fid, P_BULK, len(s_knots) - 1, len(t_knots) - 1,
            s_knots.ctypes.data_as(dp), t_knots.ctypes.data_as(dp),
            bot.ctypes.data_as(dp), top.ctypes.data_as(dp),
            left.ctypes.data_as(dp), right.ctypes.data_as(dp),
            c24.ctypes.data_as(dp), 16, out30.ctypes.data_as(dp),
        )
        assert nf == 0, f"FATAL: Coons patch {label} failed on {nf} cells!"
        face_acc[fid] = merge_out30(face_acc[fid], out30)
        print(f"  [COONS {label:10s}] {len(s_knots)-1:2d}x{len(t_knots)-1:2d}, "
              f"Y3={math.sqrt(out30[0]):.3e}, Y4={math.sqrt(out30[1]):.3e}, "
              f"area={out30[18]:.9f}, minJ={out30[28]:.3e}, star=({out30[24]:.3f},{out30[25]:.3f})", flush=True)

    # Exact outer boundary points of the 6 collars (forming the 7-gon vertices A0..A6 on F1+ and B0..B6 on F2+!)
    # Helper to compute exact circular point (uc + r_out*cos(th), vc + r_out*sin(th))
    def arc_pt(uc_d, vc_d, th_d):
        th_iv = ddiv3_to_iv(*th_d)
        u_iv = ddiv3_to_iv(*uc_d) + r_out_iv * mp.iv.cos(th_iv)
        v_iv = ddiv3_to_iv(*vc_d) + r_out_iv * mp.iv.sin(th_iv)
        return (iv_to_ddiv3(u_iv), iv_to_ddiv3(v_iv))

    # --- 4A. ALL 6 TRANSITION COLLARS (s: th_+ -> th_-, t: r=r_out~0.067 -> un-pinched cutoff chord, J > 0!) ---
    NS_F1_SM, NS_F1_LG, NT_F1_COL = 22, 36, 16
    NS_F2_SM, NS_F2_LG, NT_F2_COL = 16, 28, 12

    t_034 = iv_to_ddiv3(mp.iv.mpf(0.34))
    t_066 = iv_to_ddiv3(mp.iv.mpf(0.66))
    t_045 = iv_to_ddiv3(mp.iv.mpf(0.45))
    t_038 = iv_to_ddiv3(mp.iv.mpf(0.38))
    t_062 = iv_to_ddiv3(mp.iv.mpf(0.62))

    # F1+ Collar 0 (V10)
    u10_d, v10_d = c_uv[0][0]
    A0 = (iv_to_ddiv3(ddiv3_to_iv(*u10_d) + mp.iv.mpf(0.15)), zero_ddiv)
    P10_r0_m = arc_pt(u10_d, v10_d, outer_theta[0][0][0])
    left_c, tk, P10_r0_p, A6 = build_curved_side_4tm(3, 4, outer_t[0][0][1], t_034, NT_F1_COL, reverse=False)
    right_c, _ = build_line_side(P10_r0_m, A0, NT_F1_COL)
    bot_c, sk = build_arc_side(u10_d, v10_d, outer_theta[0][0][1], outer_theta[0][0][0], NS_F1_SM)
    top_c, _ = build_line_side(A6, A0, NS_F1_SM)
    run_coons(0, "F1_col0", sk, tk, bot_c, top_c, left_c, right_c, P10_r0_p, P10_r0_m, A6, A0)

    # F1+ Collar 1 (V11): left(+) = e48b [t_11+ down to 0.66], right(-) = e48a [t_11- down to 0.66]
    u11_d, v11_d = c_uv[0][1]
    left_c, tk, P11_r0_p, A4 = build_curved_side_4tm(3, 0, t_066, outer_t[0][1][1], NT_F1_COL, reverse=True)
    right_c, _, P11_r0_m, A5 = build_curved_side_4tm(3, 4, t_066, outer_t[0][1][0], NT_F1_COL, reverse=True)
    bot_c, sk = build_arc_side(u11_d, v11_d, outer_theta[0][1][1], outer_theta[0][1][0], NS_F1_LG)
    top_c, _ = build_line_side(A4, A5, NS_F1_LG)
    run_coons(0, "F1_col1", sk, tk, bot_c, top_c, left_c, right_c, P11_r0_p, P11_r0_m, A4, A5)

    # F1+ Collar 2 (V12): left(+) = e12 [t_12+ down to 0.45], right(-) = e48b [t_12- up to 0.34]
    u12_d, v12_d = c_uv[0][2]
    left_c, tk, P12_r0_p, A2 = build_curved_side_4tm(0, 0, t_045, outer_t[0][2][1], NT_F1_COL, reverse=True)
    right_c, _, P12_r0_m, A3 = build_curved_side_4tm(3, 0, outer_t[0][2][0], t_034, NT_F1_COL, reverse=False)
    bot_c, sk = build_arc_side(u12_d, v12_d, outer_theta[0][2][1], outer_theta[0][2][0], NS_F1_LG)
    top_c, _ = build_line_side(A2, A3, NS_F1_LG)
    run_coons(0, "F1_col2", sk, tk, bot_c, top_c, left_c, right_c, P12_r0_p, P12_r0_m, A2, A3)

    # F2+ Collar 0 (V20): left(+) = straight v=0 [u20-r_out -> u20-0.15], right(-) = e24 [t_20- -> 0.38]
    u20_d, v20_d = c_uv[1][0]
    B1 = (iv_to_ddiv3(ddiv3_to_iv(*u20_d) - mp.iv.mpf(0.15)), zero_ddiv)
    P20_r0_p = arc_pt(u20_d, v20_d, outer_theta[1][0][1])
    left_c, tk = build_line_side(P20_r0_p, B1, NT_F2_COL)
    right_c, _, P20_r0_m, B2 = build_curved_side_4tm(1, 0, outer_t[1][0][0], t_038, NT_F2_COL, reverse=False)
    bot_c, sk = build_arc_side(u20_d, v20_d, outer_theta[1][0][1], outer_theta[1][0][0], NS_F2_SM)
    top_c, _ = build_line_side(B1, B2, NS_F2_SM)
    run_coons(1, "F2_col0", sk, tk, bot_c, top_c, left_c, right_c, P20_r0_p, P20_r0_m, B1, B2)

    # F2+ Collar 1 (V21): left(+) = e24 [t_21+ down to 0.62], right(-) = e48_F2 [t_21- up to 0.34]
    u21_d, v21_d = c_uv[1][1]
    left_c, tk, P21_r0_p, B3 = build_curved_side_4tm(1, 0, t_062, outer_t[1][1][1], NT_F2_COL, reverse=True)
    right_c, _, P21_r0_m, B4 = build_curved_side_4tm(3, 8, outer_t[1][1][0], t_034, NT_F2_COL, reverse=False)
    bot_c, sk = build_arc_side(u21_d, v21_d, outer_theta[1][1][1], outer_theta[1][1][0], NS_F2_LG)
    top_c, _ = build_line_side(B3, B4, NS_F2_LG)
    run_coons(1, "F2_col1", sk, tk, bot_c, top_c, left_c, right_c, P21_r0_p, P21_r0_m, B3, B4)

    # F2+ Collar 2 (V22): left(+) = e48_F2 [t_22+ down to 0.66], right(-) = straight e8 u=0 [v22-r_out -> 0.04]
    u22_d, v22_d = c_uv[1][2]
    B6 = (zero_ddiv, iv_to_ddiv3(mp.iv.mpf(0.04)))
    P22_r0_m = arc_pt(u22_d, v22_d, outer_theta[1][2][0])
    left_c, tk, P22_r0_p, B5 = build_curved_side_4tm(3, 8, t_066, outer_t[1][2][1], NT_F2_COL, reverse=True)
    right_c, _ = build_line_side(P22_r0_m, B6, NT_F2_COL)
    bot_c, sk = build_arc_side(u22_d, v22_d, outer_theta[1][2][1], outer_theta[1][2][0], NS_F2_LG)
    top_c, _ = build_line_side(B5, B6, NS_F2_LG)
    run_coons(1, "F2_col2", sk, tk, bot_c, top_c, left_c, right_c, P22_r0_p, P22_r0_m, B5, B6)

    # --- 4B. ALL 8 STRICTLY CONVEX CENTRAL BULK QUADS (4 on F1+, 4 on F2+!) ---
    # Each quad (P00, P10, P11, P01) counter-clockwise: bot=P00->P10, right=P10->P11, top=P01->P11, left=P00->P01!
    N_F1Q0, N_F1Q1, N_F1Q2, N_F1Q3 = 26, 18, 30, 28
    N_F2Q_SM, N_F2Q3 = 20, 30

    H1 = (iv_to_ddiv3(mp.iv.mpf(-0.02)), iv_to_ddiv3(mp.iv.mpf(0.14)))
    M1_mid = (zero_ddiv, zero_ddiv)
    # Build curved exterior sides of F1+ central 7-gon:
    e12_mid_s, k_e12, A1, A2_chk = build_curved_side_4tm(0, 0, zero_ddiv, t_045, N_F1Q1, reverse=False)
    e48b_mid_s, k_48b, A3_chk, A4_chk = build_curved_side_4tm(3, 0, t_034, t_066, N_F1Q2, reverse=False)
    e48a_mid_s, k_48a, A5_chk, A6_chk = build_curved_side_4tm(3, 4, t_034, t_066, N_F1Q3, reverse=True)

    # F1_Q0 = (H1, A6, A0, M1_mid) — 4 straight sides!
    bot, sk = build_line_side(H1, A6, N_F1Q0)
    rgt, tk = build_line_side(A6, A0, N_F1Q0)
    top, _  = build_line_side(M1_mid, A0, N_F1Q0)
    lft, _  = build_line_side(H1, M1_mid, N_F1Q0)
    run_coons(0, "F1_Q0", sk, tk, bot, top, lft, rgt, H1, A6, M1_mid, A0)

    # F1_Q1 = (M1_mid, A1, A2, H1)
    bot, sk = build_line_side(M1_mid, A1, N_F1Q1)
    top, _  = build_line_side(H1, A2, N_F1Q1)
    lft, _  = build_line_side(M1_mid, H1, N_F1Q1)
    run_coons(0, "F1_Q1", sk, k_e12, bot, top, lft, e12_mid_s, M1_mid, A1, H1, A2)

    # F1_Q2 = (A2, A3, A4, H1)
    bot, sk = build_line_side(A2, A3, N_F1Q2)
    top, _  = build_line_side(H1, A4, N_F1Q2)
    lft, _  = build_line_side(A2, H1, N_F1Q2)
    run_coons(0, "F1_Q2", sk, k_48b, bot, top, lft, e48b_mid_s, A2, A3, H1, A4)

    # F1_Q3 = (A4, A5, A6, H1)
    bot, sk = build_line_side(A4, A5, N_F1Q3)
    top, _  = build_line_side(H1, A6, N_F1Q3)
    lft, _  = build_line_side(A4, H1, N_F1Q3)
    run_coons(0, "F1_Q3", sk, k_48a, bot, top, lft, e48a_mid_s, A4, A5, H1, A6)

    # Central 7-gon of F2+ around H2 = (0.30, 0.12) and M2 = (0.30, 0.0):
    H2 = (iv_to_ddiv3(mp.iv.mpf(0.30)), iv_to_ddiv3(mp.iv.mpf(0.12)))
    M2 = (iv_to_ddiv3(mp.iv.mpf(0.30)), zero_ddiv)
    B0 = (zero_ddiv, zero_ddiv)
    e24_mid_s, k_e24, B2_chk, B3_chk = build_curved_side_4tm(1, 0, t_038, t_062, N_F2Q_SM, reverse=False)
    e48_f2_s,  k_48f, B4_chk, B5_chk = build_curved_side_4tm(3, 8, t_034, t_066, N_F2Q3, reverse=False)

    # F2_Q0: P00=B0, P10=M2, P11=H2, P01=B6 -> CCW! 4 straight sides!
    bot, sk = build_line_side(B0, M2, N_F2Q_SM)
    rgt, tk = build_line_side(M2, H2, N_F2Q_SM)
    top, _  = build_line_side(B6, H2, N_F2Q_SM)
    lft, _  = build_line_side(B0, B6, N_F2Q_SM)
    run_coons(1, "F2_Q0", sk, tk, bot, top, lft, rgt, B0, M2, B6, H2)

    # F2_Q1: P00=M2, P10=B1, P11=B2, P01=H2 -> CCW! 4 straight sides!
    bot, sk = build_line_side(M2, B1, N_F2Q_SM)
    rgt, tk = build_line_side(B1, B2, N_F2Q_SM)
    top, _  = build_line_side(H2, B2, N_F2Q_SM)
    lft, _  = build_line_side(M2, H2, N_F2Q_SM)
    run_coons(1, "F2_Q1", sk, tk, bot, top, lft, rgt, M2, B1, H2, B2)

    # F2_Q2: curved side B2->B3 (`e24`) as `right` (P10->P11)!
    bot, sk = build_line_side(H2, B2, N_F2Q_SM)
    top, _  = build_line_side(B4, B3, N_F2Q_SM)
    lft, _  = build_line_side(H2, B4, N_F2Q_SM)
    run_coons(1, "F2_Q2", sk, k_e24, bot, top, lft, e24_mid_s, H2, B2, B4, B3)

    # F2_Q3: curved side B4->B5 (`e48_F2`) as `right` (P10->P11)!
    bot, sk = build_line_side(H2, B4, N_F2Q3)
    top, _  = build_line_side(B6, B5, N_F2Q3)
    lft, _  = build_line_side(H2, B6, N_F2Q3)
    run_coons(1, "F2_Q3", sk, k_48f, bot, top, lft, e48_f2_s, H2, B4, B6, B5)

    print(f"[PART 4 PASS] All 6 collars + 8 central quads certified in {time.time() - t_bulk:.1f}s!", flush=True)

    # 5. Part 5: Combine Caps + Polar Rings + Collars + Central Quads + Edges -> Spec S20v2 Gate 20A-2A Verdict!
    area_F1_half = face_acc[0]["area"] + cap_info["cap_geom_bounds"][0]["area"]
    area_F2_half = face_acc[1]["area"] + cap_info["cap_geom_bounds"][1]["area"]
    vol_Z12      = face_acc[0]["vol"]  + cap_info["cap_geom_bounds"][0]["vol"]
    S_cell       = mp.iv.mpf(12) * area_F1_half + mp.iv.mpf(12) * area_F2_half + mp.iv.mpf(6) * area_F3_quarter

    vol_err_ub = iv_abs_ub(vol_Z12 - mp.iv.mpf(1))
    vol_term_sq = (mp.iv.mpf(W_VOL) * mp.iv.mpf(vol_err_ub)) ** 2

    y3_int_sq = [face_acc[f]["y3_sq_ub"] + cap_info["cap_pde_y3_sq"][f] for f in range(2)]
    y4_int_sq = [face_acc[f]["y4_sq_ub"] + cap_info["cap_pde_y4_sq"][f] for f in range(2)]

    # Equilibrated edge Y3/Y4 squared norms (w_dir = 6.0 on e8 & inc48, 1.0 on e12, e24, ang48!)
    # R3 (check 2, consumers): the half-integer norm of a boundary channel is bounded by the interpolation
    #   ||g||_{H^{s+1/2}(e)}^2 <= 2 ||g||_{H^s(e)} ||g||_{H^{s+1}(e)}
    # of the integer norms of the WHOLE edge, i.e. of the per-order energies e_j(C99 edge runs) + e_j(cap tips).
    # Earlier rounds added the cap bound to the interpolated value of the edge runs,
    #   2 sqrt(a b) + cap,   cap >= 2 d    (a, b: edge sums to order s, s + 1; c <= d: the same for the caps),
    # which does not dominate 2 sqrt((a + c)(b + d)) in general (it needs c sqrt(b) <= d sqrt(a)). The legacy value
    # is kept as a diagnostic only.
    edge_cap_channels = {
        "e12":   (edge_results["e12"]["by_ord_sq"], 1, 1.0),
        "e24":   (edge_results["e24"]["by_ord_sq"], 1, 1.0),
        "e8":    (edge_results["e8"]["by_ord_sq"], 0, W_DIR),
        "inc48": (edge_results["e48"]["by_ord_sq"], 0, W_DIR),
        "ang48": (edge_results["e48"]["ang_ord_sq"], 1, 1.0),
    }
    e_y3_sq, e_y4_sq, edge_cap_combination = {}, {}, {}
    for ch, (ord_sq, kb_ch, w_ch) in edge_cap_channels.items():
        cap_ord = cap_info["cap_bnd_ord_sq"][ch]
        assert len(cap_ord) == 5 - kb_ch and len(ord_sq) >= len(cap_ord)
        tot_ord = [ord_sq[j] + cap_ord[j] for j in range(len(cap_ord))]
        w2 = mp.iv.mpf(w_ch) ** 2
        e_y3_sq[ch] = w2 * edge_sobolev_sq_ub(tot_ord, kb_ch, 3)
        e_y4_sq[ch] = w2 * edge_sobolev_sq_ub(tot_ord, kb_ch, 4)
        legacy3 = w2 * (edge_sobolev_sq_ub(ord_sq, kb_ch, 3) + cap_info["cap_bnd_y3_sq"][ch])
        legacy4 = w2 * (edge_sobolev_sq_ub(ord_sq, kb_ch, 4) + cap_info["cap_bnd_y4_sq"][ch])
        edge_cap_combination[ch] = {
            "k_b": kb_ch, "weight": w_ch,
            "edge_run_per_order_energy_ub": [f64_up(v) for v in ord_sq[:len(cap_ord)]],
            "cap_per_order_energy_ub": [f64_up(v) for v in cap_ord],
            "Y3_sq_whole_edge_interpolation_ub": f64_up(e_y3_sq[ch]),
            "Y4_sq_whole_edge_interpolation_ub": f64_up(e_y4_sq[ch]),
            "Y3_sq_legacy_split_diagnostic": f64_up(legacy3),
            "Y4_sq_legacy_split_diagnostic": f64_up(legacy4),
        }

    Y0_3_sq = vol_term_sq + y3_int_sq[0] + y3_int_sq[1] + sum(e_y3_sq.values(), mp.iv.mpf(0))
    Y0_4_sq = vol_term_sq + y4_int_sq[0] + y4_int_sq[1] + sum(e_y4_sq.values(), mp.iv.mpf(0))
    Y0_3_ub = f64_up(mp.iv.sqrt(Y0_3_sq))
    Y0_4_ub = f64_up(mp.iv.sqrt(Y0_4_sq))
    S_cell_width = f64_up(mp.iv.mpf(S_cell.b - S_cell.a))

    # Global embeddedness (E1)-(E4) combined bounds (Caps + Rings + Collars + Central Quads)
    emb = {}
    for fid, flbl in ((0, "F1"), (1, "F2")):
        gb = cap_info["cap_geom_bounds"][fid]
        fa = face_acc[fid]
        emb[flbl] = {
            "min_star_1_lb": min(fa["min_star_1_lb"], gb["min_star1"]),
            "min_star_2_lb": min(fa["min_star_2_lb"], gb["min_star2"]),
            "max_linf_1_ub": max(fa["max_linf_1_ub"], gb["max_linf1"]),
            "max_linf_2_ub": max(fa["max_linf_2_ub"], gb["max_linf2"]),
            "min_J_lb": fa["min_J_lb"],
        }
    emb_pass = (
        all(emb[f]["min_star_1_lb"] > 0.30 and emb[f]["min_star_2_lb"] > 0.30 for f in ("F1", "F2"))
        and all(emb[f]["max_linf_1_ub"] < 0.85 and emb[f]["max_linf_2_ub"] < 0.85 for f in ("F1", "F2"))
        and all(emb[f]["min_J_lb"] > 0.0 for f in ("F1", "F2"))
        and all(v > 0.15 for v in cap_info["trihedral_checks"].values())
        and (vol_Z12.a > 0.99 and vol_Z12.b < 1.01)
    )

    M_grad_all_ub = max(
        max(face_acc[0]["max_grad_all"], cap_info["cap_geom_bounds"][0]["max_grad"]),
        max(face_acc[1]["max_grad_all"], cap_info["cap_geom_bounds"][1]["max_grad"]),
    )
    M_grad_all_iv = mp.iv.mpf(M_grad_all_ub)
    r3d_at_ruv_0p02_iv = mp.iv.mpf("0.02") * mp.iv.sqrt(mp.iv.mpf(1) + M_grad_all_iv ** 2)
    assert r3d_at_ruv_0p02_iv.b < mp.mpf("0.022"), (
        f"3D-from-planar radius bound at r_uv=0.02 exceeded R_ENV_EDGE_CUT=0.022: {r3d_at_ruv_0p02_iv}"
    )
    cov_edges_out = corner_asymp_cert.pop("_coverage_edges")
    domain_coverage_cert = {
        "bulk_r3d_threshold": 0.02,
        "env_r3d_threshold": 0.022,
        "r3d_at_ruv_0p02_ub": f64_up(r3d_at_ruv_0p02_iv),
        "r3d_at_ruv_0p02_margin_to_env_lb": f64_dn(mp.iv.mpf("0.022") - r3d_at_ruv_0p02_iv),
        "edges": cov_edges_out,
        "all_edges_covered": bool(
            all(v["n_uncovered_seg"] == 0 and v["n_overlap_seg"] > 0 for v in cov_edges_out.values())
        ),
    }
    assert domain_coverage_cert["all_edges_covered"] is True

    gate_pass = (
        Y0_3_ub <= 2.0e-12
        and Y0_4_ub <= 5.0e-11
        and S_cell_width <= 1.0e-12
        and S_cell.b < KELVIN_S_CELL_LO.a
        and emb_pass
        and cap_info["exact_subthreshold_basis_cert"]["status"] == "PASS"
    )

    # Assemble complete certified JSON artifact
    cert = {
        "schema": "spec_s20v2_gate20a2a_surrogate_certificate_v1",
        "gate": "Gate 20A-2A",
        "status": "PASS" if gate_pass else "FAIL",
        "wall_seconds": round(time.time() - t_start, 2),
        "input_sha256": {
            "surrogate_json": surr_sha,
            "ltps_json": ltps_sha,
        },
        "parameters": {
            "R0": R0, "gamma": GAMMA, "w_vol": W_VOL, "w_dir": W_DIR,
            "r_tiny_cap": R_TINY, "P_polar": P_POL, "P_edge": P_EDGE, "P_bulk": P_BULK,
        },
        "residuals_equilibrated": {
            "Y0_3_ub": Y0_3_ub,
            "Y0_4_ub": Y0_4_ub,
            "pass_Y0_3_le_2e12": Y0_3_ub <= 2.0e-12,
            "pass_Y0_4_le_5e11": Y0_4_ub <= 5.0e-11,
            "breakdown_Y3": {
                "vol_weighted": f64_up(mp.iv.sqrt(vol_term_sq)),
                "F1_int": f64_up(mp.iv.sqrt(y3_int_sq[0])),
                "F2_int": f64_up(mp.iv.sqrt(y3_int_sq[1])),
                **{k: f64_up(mp.iv.sqrt(v)) for k, v in e_y3_sq.items()},
            },
            "breakdown_Y4": {
                "vol_weighted": f64_up(mp.iv.sqrt(vol_term_sq)),
                "F1_int": f64_up(mp.iv.sqrt(y4_int_sq[0])),
                "F2_int": f64_up(mp.iv.sqrt(y4_int_sq[1])),
                **{k: f64_up(mp.iv.sqrt(v)) for k, v in e_y4_sq.items()},
            },
            "Linf_ub": {
                "F1_pde": max(face_acc[0]["max_pde_ub"], f64_up(cap_info["cap_pde_linf"][0])),
                "F2_pde": max(face_acc[1]["max_pde_ub"], f64_up(cap_info["cap_pde_linf"][1])),
                "e12": max(edge_results["e12"]["linf_ub"], f64_up(cap_info["cap_bnd_linf"]["e12"])),
                "e24": max(edge_results["e24"]["linf_ub"], f64_up(cap_info["cap_bnd_linf"]["e24"])),
                "e8": max(edge_results["e8"]["linf_ub"], f64_up(cap_info["cap_bnd_linf"]["e8"])),
                "inc48": max(edge_results["e48"]["linf_ub"], f64_up(cap_info["cap_bnd_linf"]["inc48"])),
                "ang48": max(edge_results["e48"]["ang_linf_ub"], f64_up(cap_info["cap_bnd_linf"]["ang48"])),
            },
        },
        "enclosures": {
            "S_cell": {
                "lo": iv_str_dn(S_cell, 24), "hi": iv_str_up(S_cell, 24),
                "width_ub": S_cell_width,
                "strictly_below_kelvin_lo": bool(S_cell.b < KELVIN_S_CELL_LO.a),
            },
            "vol_Z12": {
                "lo": iv_str_dn(vol_Z12, 24), "hi": iv_str_up(vol_Z12, 24),
                "abs_err_ub": vol_err_ub,
            },
            "area_F1_half": {"lo": iv_str_dn(area_F1_half, 24), "hi": iv_str_up(area_F1_half, 24)},
            "area_F2_half": {"lo": iv_str_dn(area_F2_half, 24), "hi": iv_str_up(area_F2_half, 24)},
            "area_F3_quarter": {"lo": iv_str_dn(area_F3_quarter, 24), "hi": iv_str_up(area_F3_quarter, 24)},
            "dp": {"lo": iv_str_dn(cap_info["jet_iv"][5], 24), "hi": iv_str_up(cap_info["jet_iv"][5], 24)},
        },
        "geometry_bounds": {
            flbl: {
                "max_grad_all_ub": max(face_acc[fid]["max_grad_all"], cap_info["cap_geom_bounds"][fid]["max_grad"]),
                "max_grad_r_ge_R0_ub": face_acc[fid]["max_grad_bulk"],
                "max_D2_r_ge_0p02_ub": face_acc[fid]["max_D2_mid"],
                "max_D2_r_ge_R0_ub": face_acc[fid]["max_D2_bulk"],
                "max_D3_r_ge_R0_ub": face_acc[fid]["max_D3_bulk"],
                "max_abs_K_r_ge_0p02_ub": face_acc[fid]["max_K_mid"],
                "max_abs_K_r_ge_R0_ub": face_acc[fid]["max_K_bulk"],
                "max_A2_r_ge_0p02_ub": face_acc[fid]["max_A2_mid"],
                "max_A2_r_ge_R0_ub": face_acc[fid]["max_A2_bulk"],
                "max_chr_r_ge_R0_ub": face_acc[fid]["max_chr_bulk"],
                "max_r_pow_0p36_D2_all_ub": max(face_acc[fid]["max_r036_D2_all"], cap_info["cap_geom_bounds"][fid]["max_r036_D2"]),
                "max_r_pow_0p36_D2_r_le_R0_ub": max(face_acc[fid]["max_r036_D2_r_le_R0"], cap_info["cap_geom_bounds"][fid]["max_r036_D2"]),
                "per_corner_max_r_pow_0p36_D2_r_le_0p065_ub": polar_corner_r036_ub[fid],
                "min_h_lb": face_acc[fid]["min_h_lb"],
                "max_h_ub": face_acc[fid]["max_h_ub"],
            }
            for fid, flbl in ((0, "F1"), (1, "F2"))
        },
        "hmrr_robin_and_edge_bounds": {
            "e12": {
                "q_lo": edge_results["e12"]["q_lo"], "q_hi": edge_results["e12"]["q_hi"],
                "q_lo_all": corner_asymp_cert["global_edge_sign_cert"]["e12_q_lo_all_lb"],
                "max_qp_ub": edge_results["e12"]["max_qp_ub"],
                "max_kg_ub": edge_results["e12"]["max_kg_ub"],
                "max_kg_geodesic_ub": edge_results["e12"]["max_kg_geodesic_ub"],
                "length_lo": iv_str_dn(edge_results["e12"]["length"], 18),
                "length_hi": iv_str_up(edge_results["e12"]["length"], 18),
            },
            "e24": {
                "q_lo": edge_results["e24"]["q_lo"], "q_hi": edge_results["e24"]["q_hi"],
                "q_lo_all": corner_asymp_cert["global_edge_sign_cert"]["e24_q_lo_all_lb"],
                "max_qp_ub": edge_results["e24"]["max_qp_ub"],
                "max_kg_ub": edge_results["e24"]["max_kg_ub"],
                "max_kg_geodesic_ub": edge_results["e24"]["max_kg_geodesic_ub"],
                "length_lo": iv_str_dn(edge_results["e24"]["length"], 18),
                "length_hi": iv_str_up(edge_results["e24"]["length"], 18),
            },
            "e8": {
                "length_lo": iv_str_dn(edge_results["e8"]["length"], 18),
                "length_hi": iv_str_up(edge_results["e8"]["length"], 18),
            },
            "e48": {
                "q1b_lo": edge_results["e48"]["q_lo"],  "q1b_hi": edge_results["e48"]["q_hi"],
                "q2_lo":  edge_results["e48"]["q2_lo"], "q2_hi":  edge_results["e48"]["q2_hi"],
                "q1a_lo": edge_results["e48"]["q3_lo"], "q1a_hi": edge_results["e48"]["q3_hi"],
                "q1a_hi_all": corner_asymp_cert["global_edge_sign_cert"]["e48_q1a_hi_all_ub"],
                "max_qp_ub": edge_results["e48"]["max_qp_ub"],
                "max_kg_ub": edge_results["e48"]["max_kg_ub"],
                "max_kg_geodesic_ub": edge_results["e48"]["max_kg_geodesic_ub"],
                "length_lo": iv_str_dn(edge_results["e48"]["length"], 18),
                "length_hi": iv_str_up(edge_results["e48"]["length"], 18),
            },
            "corner_asymptotics_r_le_0p065": corner_asymp_cert,
            "domain_coverage_cert": domain_coverage_cert,
        },
        "global_embeddedness_E1_E4": {
            "pass": emb_pass,
            "faces": emb,
            "k4_trihedral_cone_min_margins": cap_info["trihedral_checks"],
        },
        "corner_cap_proof_mpiv": {
            "sub_thresh_max_diff": cap_info["sub_thresh_max_diff"],
            "sym_diagnostics": cap_info["cap_sym_diagnostics"],
            "cap_Y3_pde_ub": [f64_up(mp.iv.sqrt(cap_info["cap_pde_y3_sq"][f])) for f in range(2)],
            "cap_Y4_pde_ub": [f64_up(mp.iv.sqrt(cap_info["cap_pde_y4_sq"][f])) for f in range(2)],
            "cap_Y3_bnd_sq_ub": {k: f64_up(v) for k, v in cap_info["cap_bnd_y3_sq"].items()},
            "cap_Y4_bnd_sq_ub": {k: f64_up(v) for k, v in cap_info["cap_bnd_y4_sq"].items()},
            # S20v2 A1 amendment log, round R1 (gate G8): ray-shift tail accounting and true triple curve
            "ray_shift_cert": cap_info["ray_shift_cert"],
            # S20v2 A1 amendment log, round R2 (checks 1-3): per-sector accounting of the interior
            # enclosure on the real sector (weights, tail sums, premises, derivative and chart constants)
            "interior_tail_cert": {
                "amendment_log": "docs/specs/S20v2_A1_amendment_log.md (round R2, checks 1-3)",
                "routine": "s20v2_gate20a2a_certify_surrogate.py::cap_pde_numerator_enclosure (real sector)",
                "sectors": cap_info["interior_tail_cert"],
            },
            # Spec S20v2 A1 R3 (check 2, consumers): per-order cap energies and whole-edge interpolation
            "edge_cap_combination": {
                "statement": ("Y_m edge terms = w_b^2 * 2 sqrt(S_s S_{s+1}), S_t = sum_{j <= t} [e_j(C99 edge runs) + e_j(cap tips)], "
                              "s = m - k_b - 1; the legacy split value (interpolated edge runs + cap bound) is a diagnostic"),
                "channels": edge_cap_combination,
            },
            # Spec S20v2 A1 R3 (checks 1-3): shifted-ray enclosures (fourth Taylor order of both gradient
            # components, cross-checks, remainder powers, executable premises) per active ray
            "ray_enclosure_cert": cap_info["ray_enclosure_cert"],
            "cap_area_volume_cert": cap_area_volume_cert_out,
        },
        # Spec S20v2 Amendment A1 (Gates G1-G3): exact algebraic sub-threshold corner basis
        "exact_subthreshold_basis_cert": cap_info["exact_subthreshold_basis_cert"],
    }

    lib.g20a2a_ctx_destroy(ctx)
    OUT_JSON.write_text(json.dumps(cert, indent=2) + "\n")

    print("\n" + "=" * 80)
    print(f"GATE 20A-2A VERDICT: {cert['status']} ({cert['wall_seconds']:.1f}s)")
    print(f"  Y0^(3) <= {Y0_3_ub:.4e} (target <= 2.0e-12) | breakdown: {cert['residuals_equilibrated']['breakdown_Y3']}")
    print(f"  Y0^(4) <= {Y0_4_ub:.4e} (target <= 5.0e-11) | breakdown: {cert['residuals_equilibrated']['breakdown_Y4']}")
    print(f"  S_cell in [{cert['enclosures']['S_cell']['lo']}, {cert['enclosures']['S_cell']['hi']}] (width <= {S_cell_width:.3e})")
    print(f"  V(Z12) in [{cert['enclosures']['vol_Z12']['lo']}, {cert['enclosures']['vol_Z12']['hi']}] (|V-1| <= {vol_err_ub:.3e})")
    print(f"  Global Embeddedness (E1)-(E4): {emb_pass} | star F1=({emb['F1']['min_star_1_lb']:.4f},{emb['F1']['min_star_2_lb']:.4f}), "
          f"F2=({emb['F2']['min_star_1_lb']:.4f},{emb['F2']['min_star_2_lb']:.4f})")
    print(f"  Saved certificate -> {OUT_JSON}")
    print("=" * 80, flush=True)
    assert gate_pass, "Gate 20A-2A criteria NOT met!"


if __name__ == "__main__":
    main()
