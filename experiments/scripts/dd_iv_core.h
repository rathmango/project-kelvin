/*
 * dd_iv_core.h — Self-Contained 106-Bit (~31.5-Digit) Rigorous Hardware
 * Midpoint-Radius Interval Arithmetic + 2D Taylor Models in Pure C99.
 *
 * Mathematical Soundness Contract (Zero libm Trust, Zero Assumed Rounding Constants):
 *   1. Every ddiv x = {hi, lo, rad} (all finite IEEE-754 doubles, rad >= 0) represents
 *      the closed real interval:
 *          [x] = [ (hi + lo) - rad,  (hi + lo) + rad ]
 *      where (hi + lo) is the EXACT real sum of two finite dyadic rationals.
 *   2. Requires IEEE-754 round-to-nearest-even (FE_TONEAREST, verified at runtime via
 *      ddiv_self_test()), compiled with -ffp-contract=off and compiler optimization
 *      barriers (ddiv_barrier) to prevent FMA contraction or instruction reordering.
 *   3. Exact Error-Free Transforms:
 *        - Knuth's TwoSum(a, b) -> (s, e): s + e == a + b identically as real numbers
 *          whenever finite (Sterbenz / Boldo-Melquiond, exact even under subnormals).
 *        - FMA TwoProd(a, b) -> (p, e, u): |a*b - (p + e)| <= u, where u = 0 whenever
 *          |p| >= 2^-960 (exact IEEE-754 FMA specification) and u = DBL_MIN otherwise.
 *   4. Guaranteed Upward Rounding in FE_TONEAREST for nonnegative a, b >= 0:
 *        - ddiv_up_add(a, b) = fl(fl(a + b) * (1 + 2^-51)) >= a + b  (exact for subnormals too).
 *        - ddiv_up_mul(a, b) = ddiv_up_add(fl(fl(a * b) * (1 + 2^-51)), DBL_MIN) >= a * b.
 *        - ddiv_up_div(a, b) = ddiv_up_add(fl(fl(a / b) * (1 + 2^-51)), DBL_MIN) >= a / b.
 *      Proof: Let u = 2^-53. For normal fl(x) >= x / (1 + u), fl(fl(x)*(1 + 4u)) >=
 *      fl(x)*(1 + 4u)*(1 - u) = fl(x)*(1 + 3u - 4u^2) > fl(x)*(1 + u) >= x. Subnormal
 *      addition is exact; mul/div subnormal error <= 2^-1075 << DBL_MIN = 2^-1022.
 *   5. Division and square root are 100% self-certifying via exact interval residuals
 *      (1 - q*[x]) and ([x] - s^2), with sqrt lower bound t_lb verified by
 *      ddiv_up_mul(t_lb, t_lb) <= x_lb (ZERO libm sqrt trust).
 *   6. All elementary functions (exp, log, sin, cos, atan, atan2, pow) use pure Taylor
 *      series + exact range reduction + verified geometric tail bounds (ZERO libm calls).
 */
#ifndef DD_IV_CORE_H
#define DD_IV_CORE_H

#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#pragma STDC FENV_ACCESS ON

typedef struct {
    double hi;
    double lo;
    double rad;
} ddiv;

/* Exact hex IEEE-754 constants verified against 60-digit mpmath.iv */
#define DDIV_UP_FAC  0x1.0000000000004p+0   /* 1 + 2^-51 = 1 + 4u */
#define DDIV_DN_FAC  0x1.ffffffffffff8p-1   /* 1 - 2^-51 = 1 - 4u */
#define DDIV_ETA     0x1.0p-1022            /* DBL_MIN = 2^-1022 */
#define DDIV_SUB_THR 0x1.0p-960             /* safe TwoProd exactness threshold */

#define DDIV_PI    ((ddiv){0x1.921fb54442d18p+1, 0x1.1a62633145c06p-53, 0x1.c1cd129024e09p-106})
#define DDIV_PI_2  ((ddiv){0x1.921fb54442d18p+0, 0x1.1a62633145c06p-54, 0x1.c1cd129024e09p-107})
#define DDIV_PI_4  ((ddiv){0x1.921fb54442d18p-1, 0x1.1a62633145c06p-55, 0x1.c1cd129024e09p-108})
#define DDIV_LN2   ((ddiv){0x1.62e42fefa39efp-1, 0x1.abc9e3b39803fp-56, 0x1.7b57a079a1934p-111})
#define DDIV_TH0   ((ddiv){0x1.e91f42805715cp+0, 0x1.a44bcf7febe02p-53, 0x1.c967d116737a4p-106})
#define DDIV_NU2   ((ddiv){0x1.a4eebb909d2a6p+0, 0x1.03442347f5c71p-55, 0x1.54832bcc99b5ep-109})

static inline double ddiv_barrier(double x) {
#if defined(__aarch64__)
    __asm__ __volatile__("" : "+w"(x) : : "memory");
#elif defined(__x86_64__) || defined(__i386__)
    __asm__ __volatile__("" : "+x"(x) : : "memory");
#else
    volatile double v = x;
    return v;
#endif
    return x;
}

/* Directed upward / downward scalar arithmetic in FE_TONEAREST for nonnegative a, b >= 0 */
static inline double ddiv_up_add(double a, double b) {
    double s = ddiv_barrier(ddiv_barrier(a) + ddiv_barrier(b));
    return ddiv_barrier(s * ddiv_barrier(DDIV_UP_FAC));
}

static inline double ddiv_up_mul(double a, double b) {
    if (a == 0.0 || b == 0.0) return 0.0;
    double p = ddiv_barrier(ddiv_barrier(a) * ddiv_barrier(b));
    return ddiv_up_add(ddiv_barrier(p * ddiv_barrier(DDIV_UP_FAC)), DDIV_ETA);
}

static inline double ddiv_up_div(double a, double b) {
    if (a == 0.0) return 0.0;
    double q = ddiv_barrier(ddiv_barrier(a) / ddiv_barrier(b));
    return ddiv_up_add(ddiv_barrier(q * ddiv_barrier(DDIV_UP_FAC)), DDIV_ETA);
}

static inline double ddiv_dn_add(double a, double b) {
    double s = ddiv_barrier(ddiv_barrier(a) + ddiv_barrier(b));
    return ddiv_barrier(s * ddiv_barrier(DDIV_DN_FAC));
}

static inline double ddiv_dn_sub(double a, double b) {
    if (a <= b) return 0.0;
    double d = ddiv_barrier(ddiv_barrier(a) - ddiv_barrier(b));
    double r = ddiv_barrier(d * ddiv_barrier(DDIV_DN_FAC));
    return (r > 0.0) ? r : 0.0;
}

static inline double ddiv_dn_mul(double a, double b) {
    if (a <= 0.0 || b <= 0.0) return 0.0;
    double p = ddiv_barrier(ddiv_barrier(a) * ddiv_barrier(b));
    return ddiv_dn_sub(ddiv_barrier(p * ddiv_barrier(DDIV_DN_FAC)), DDIV_ETA);
}

/* Exact Knuth TwoSum: s + e == a + b identically as real numbers (FE_TONEAREST) */
static inline void ddiv_two_sum(double a, double b, double *s, double *e) {
    double ba = ddiv_barrier(a), bb = ddiv_barrier(b);
    double sum = ddiv_barrier(ba + bb);
    double v = ddiv_barrier(sum - ba);
    double err = ddiv_barrier(ddiv_barrier(ba - ddiv_barrier(sum - v)) + ddiv_barrier(bb - v));
    *s = sum;
    *e = err;
}

/* Exact FMA TwoProd with explicit subnormal underflow guard: |a*b - (p + e)| <= u_err */
static inline void ddiv_two_prod(double a, double b, double *p, double *e, double *u_err) {
    double ba = ddiv_barrier(a), bb = ddiv_barrier(b);
    double prod = ddiv_barrier(ba * bb);
    double err = ddiv_barrier(fma(ba, bb, -prod));
    *p = prod;
    *e = err;
    *u_err = (fabs(prod) < DDIV_SUB_THR && ba != 0.0 && bb != 0.0) ? DDIV_ETA : 0.0;
}

/* Constructors & accessors */
static inline ddiv ddiv_from_d(double x) { ddiv r = {x, 0.0, 0.0}; return r; }
static inline ddiv ddiv_make(double hi, double lo, double rad) { ddiv r = {hi, lo, rad}; return r; }
static inline ddiv ddiv_zero(void) { ddiv r = {0.0, 0.0, 0.0}; return r; }
static inline ddiv ddiv_one(void)  { ddiv r = {1.0, 0.0, 0.0}; return r; }

/* Convert 4-limb quad-double [d0, d1, d2, d3] to rigorous enclosing ddiv! */
static inline ddiv ddiv_from_qd4(const double q[4]) {
    double s0, e0, s1, e1, t0, t1, u0, u1, v0, v1, c0, c1;
    ddiv_two_sum(q[0], q[1], &s0, &e0);
    ddiv_two_sum(q[2], q[3], &s1, &e1);
    ddiv_two_sum(s0, s1, &t0, &t1);
    ddiv_two_sum(e0, e1, &u0, &u1);
    ddiv_two_sum(t1, u0, &v0, &v1);
    ddiv_two_sum(t0, v0, &c0, &c1);
    double rad = ddiv_up_add(fabs(v1), fabs(u1));
    return ddiv_make(c0, c1, rad);
}

static inline int ddiv_isfinite(ddiv x) {
    return isfinite(x.hi) && isfinite(x.lo) && isfinite(x.rad) && x.rad >= 0.0;
}

static inline ddiv ddiv_neg(ddiv x) { return ddiv_make(-x.hi, -x.lo, x.rad); }

static inline ddiv ddiv_ldexp(ddiv x, int k) {
    return ddiv_make(ldexp(x.hi, k), ldexp(x.lo, k), ldexp(x.rad, k));
}

/* Upper bound on sup_{t in [x]} |t| */
static inline double ddiv_abs_ub(ddiv x) {
    double s, e;
    ddiv_two_sum(x.hi, x.lo, &s, &e);
    return ddiv_up_add(ddiv_up_add(fabs(s), fabs(e)), x.rad);
}

/* Lower bound on inf_{t in [x]} |t| (returns 0.0 if 0 may be in [x]) */
static inline double ddiv_abs_lb(ddiv x) {
    double s, e;
    ddiv_two_sum(x.hi, x.lo, &s, &e);
    double sub = ddiv_up_add(fabs(e), x.rad);
    return ddiv_dn_sub(fabs(s), sub);
}

/* Strict lower bound on inf [x] (as double <= inf [x]) and upper bound on sup [x] (>= sup [x]) */
static inline double ddiv_lo_d(ddiv x) {
    double s, e;
    ddiv_two_sum(x.hi, x.lo, &s, &e);
    double off = ddiv_up_add(fabs(e), x.rad);
    if (s >= 0.0) {
        if (s >= off) return ddiv_dn_sub(s, off);
        return -ddiv_up_add(off, 0.0); /* conservative when crossing 0 */
    }
    return -ddiv_up_add(fabs(s), off);
}

static inline double ddiv_hi_d(ddiv x) {
    return -ddiv_lo_d(ddiv_neg(x));
}

/* Exact EFT interval addition */
static inline ddiv ddiv_add(ddiv x, ddiv y) {
    double s0, e0, s1, e1, t0, t1, u0, u1, v0, v1, c0, c1;
    ddiv_two_sum(x.hi, y.hi, &s0, &e0);
    ddiv_two_sum(x.lo, y.lo, &s1, &e1);
    ddiv_two_sum(s0, s1, &t0, &t1);
    ddiv_two_sum(e0, e1, &u0, &u1);
    ddiv_two_sum(t1, u0, &v0, &v1);
    ddiv_two_sum(t0, v0, &c0, &c1);
    /* Exact identity: (x.hi + x.lo) + (y.hi + y.lo) - (c0 + c1) == v1 + u1 */
    double r_eft = ddiv_up_add(fabs(v1), fabs(u1));
    double r_in = ddiv_up_add(x.rad, y.rad);
    return ddiv_make(c0, c1, ddiv_up_add(r_in, r_eft));
}

static inline ddiv ddiv_sub(ddiv x, ddiv y) { return ddiv_add(x, ddiv_neg(y)); }

/* Exact EFT interval multiplication */
static inline ddiv ddiv_mul(ddiv x, ddiv y) {
    double p0, e0, u0, p1, e1, u1, p2, e2, u2, p3, e3, u3;
    ddiv_two_prod(x.hi, y.hi, &p0, &e0, &u0);
    ddiv_two_prod(x.hi, y.lo, &p1, &e1, &u1);
    ddiv_two_prod(x.lo, y.hi, &p2, &e2, &u2);
    ddiv_two_prod(x.lo, y.lo, &p3, &e3, &u3);

    /* Compress (p0, e0, p1, p2) -> (c0, c1) + exact dropped tails (t1, t2) */
    double s1, r1, s2, r2, s3, r3, c0, c1;
    ddiv_two_sum(e0, p1, &s1, &r1);
    ddiv_two_sum(s1, p2, &s2, &r2);
    ddiv_two_sum(p0, s2, &s3, &r3);
    ddiv_two_sum(s3, r3, &c0, &c1);
    /* Wait: exact identity check!
       p0 + e0 + p1 + p2 = p0 + (s1 + r1) + p2 = p0 + (s2 + r2) + r1
                         = (s3 + r3) + r1 + r2 = (c0 + c1) + r1 + r2!
       And remaining exact terms of (x.hi+x.lo)(y.hi+y.lo) are: e1 + e2 + p3 + e3 + underflows! */
    double err_m = ddiv_up_add(fabs(r1), fabs(r2));
    err_m = ddiv_up_add(err_m, ddiv_up_add(fabs(e1), fabs(e2)));
    err_m = ddiv_up_add(err_m, ddiv_up_add(fabs(p3), fabs(e3)));
    err_m = ddiv_up_add(err_m, ddiv_up_add(ddiv_up_add(u0, u1), ddiv_up_add(u2, u3)));

    /* Propagate input interval radii: |mx|*ry + |my|*rx + rx*ry */
    double mx = ddiv_up_add(fabs(x.hi), fabs(x.lo));
    double my = ddiv_up_add(fabs(y.hi), fabs(y.lo));
    double rp = ddiv_up_add(ddiv_up_mul(mx, y.rad), ddiv_up_mul(my, x.rad));
    rp = ddiv_up_add(rp, ddiv_up_mul(x.rad, y.rad));
    return ddiv_make(c0, c1, ddiv_up_add(err_m, rp));
}

static inline ddiv ddiv_sqr(ddiv x) { return ddiv_mul(x, x); }
static inline ddiv ddiv_mul_d(ddiv x, double d) { return ddiv_mul(x, ddiv_from_d(d)); }

/* Interval hull containing both [x] and [y] */
static inline ddiv ddiv_hull(ddiv x, ddiv y) {
    /* Midpoint = (x + y)/2, half-width = |x - y|/2 + max-endpoint enclosure:
       For any a in [x], |a - (mx+my)/2| <= |mx - my|/2 + rx! */
    ddiv mid = ddiv_ldexp(ddiv_add(ddiv_make(x.hi, x.lo, 0.0), ddiv_make(y.hi, y.lo, 0.0)), -1);
    ddiv diff = ddiv_sub(ddiv_make(x.hi, x.lo, 0.0), mid);
    double r1 = ddiv_up_add(ddiv_abs_ub(diff), x.rad);
    ddiv diff2 = ddiv_sub(ddiv_make(y.hi, y.lo, 0.0), mid);
    double r2 = ddiv_up_add(ddiv_abs_ub(diff2), y.rad);
    double rmax = (r1 > r2) ? r1 : r2;
    return ddiv_make(mid.hi, mid.lo, ddiv_up_add(mid.rad, rmax));
}

/* Self-certifying reciprocal 1 / [x] (aborts if 0 may be inside [x]) */
static inline ddiv ddiv_inv(ddiv x) {
    double lb = ddiv_abs_lb(x);
    if (!(lb > 0.0)) {
        fprintf(stderr, "FATAL ddiv_inv: interval contains 0 (hi=%.16e lo=%.16e rad=%.16e)\n", x.hi, x.lo, x.rad);
        abort();
    }
    /* Compute 106-bit approximate reciprocal q = (q0, q1) via 1 Newton step in ddiv */
    double s0, s1;
    ddiv_two_sum(x.hi, x.lo, &s0, &s1);
    ddiv q = ddiv_from_d(1.0 / s0);
    ddiv xm = ddiv_make(s0, s1, 0.0);
    ddiv e1 = ddiv_sub(ddiv_one(), ddiv_mul(q, xm));
    ddiv q2 = ddiv_add(q, ddiv_mul(q, e1));
    ddiv q_pt = ddiv_make(q2.hi, q2.lo, 0.0);

    /* Self-certify: for all a in [x], |1/a - q_pt| = |1 - q_pt * a| / |a| <= |1 - q_pt * [x]|_ub / lb */
    ddiv res = ddiv_sub(ddiv_one(), ddiv_mul(q_pt, x));
    double r_ub = ddiv_abs_ub(res);
    double rad = ddiv_up_div(r_ub, lb);
    return ddiv_make(q_pt.hi, q_pt.lo, rad);
}

static inline ddiv ddiv_div(ddiv x, ddiv y) { return ddiv_mul(x, ddiv_inv(y)); }

/* Self-certifying square root sqrt([x]) (ZERO libm sqrt trust!) */
static inline ddiv ddiv_sqrt(ddiv x) {
    double lb = ddiv_lo_d(x);
    if (!(lb > 0.0)) {
        fprintf(stderr, "FATAL ddiv_sqrt: interval <= 0 (hi=%.16e lo=%.16e rad=%.16e, lb=%.16e)\n", x.hi, x.lo, x.rad, lb);
        abort();
    }
    /* Certified lower bound t_lb <= sqrt(lb) via verified squaring ddiv_up_mul(t_lb, t_lb) <= lb */
    double t_lb = sqrt(lb) * (1.0 - 1e-12);
    while (t_lb > 0.0 && ddiv_up_mul(t_lb, t_lb) > lb) t_lb *= 0.999999999;
    if (!(t_lb > 0.0 && ddiv_up_mul(t_lb, t_lb) <= lb)) {
        fprintf(stderr, "FATAL ddiv_sqrt: failed t_lb certification\n");
        abort();
    }

    /* 106-bit approximate root s_pt = (s0, s1) via 1 Heron step */
    double m0, m1;
    ddiv_two_sum(x.hi, x.lo, &m0, &m1);
    ddiv xm = ddiv_make(m0, m1, 0.0);
    ddiv g0 = ddiv_from_d(sqrt(m0));
    ddiv g1 = ddiv_ldexp(ddiv_add(g0, ddiv_div(xm, g0)), -1);
    ddiv s_pt = ddiv_make(g1.hi, g1.lo, 0.0);
    double s_lb = ddiv_lo_d(s_pt);
    if (!(s_lb > 0.0)) {
        fprintf(stderr, "FATAL ddiv_sqrt: non-positive s_pt\n");
        abort();
    }

    /* Self-certify: for all a in [x], |sqrt(a) - s_pt| = |a - s_pt^2| / (sqrt(a) + s_pt) */
    ddiv diff = ddiv_sub(x, ddiv_sqr(s_pt));
    double d_ub = ddiv_abs_ub(diff);
    double den_lb = ddiv_dn_add(t_lb, s_lb);
    double rad = ddiv_up_div(d_ub, den_lb);
    return ddiv_make(s_pt.hi, s_pt.lo, rad);
}

/* Zero-libm-trust 106-bit interval exp([x]) via exact argument reduction + 18-term Taylor */
static inline ddiv ddiv_exp(ddiv x) {
    double m0, m1;
    ddiv_two_sum(x.hi, x.lo, &m0, &m1);
    int k = (int)llround(m0 * 1.4426950408889634); /* round(x / ln2) — exact integer! */
    ddiv t = ddiv_sub(x, ddiv_mul_d(DDIV_LN2, (double)k));
    double tub = ddiv_abs_ub(t);
    int m = 0;
    while (tub > 0.0625 && m < 20) {
        t = ddiv_ldexp(t, -1);
        tub = ddiv_abs_ub(t);
        m++;
    }
    if (tub >= 0.5) {
        fprintf(stderr, "FATAL ddiv_exp: wide interval tub=%.6e\n", tub);
        abort();
    }
    /* sum_{j=0}^{17} t^j / j! + exact geometric tail |t|^18 / (18! * (1 - |t|/19)) */
    const int N = 18;
    ddiv sum = ddiv_one(), term = ddiv_one();
    double fact = 1.0, p_tub = 1.0;
    for (int j = 1; j < N; j++) {
        term = ddiv_div(ddiv_mul(term, t), ddiv_from_d((double)j));
        sum = ddiv_add(sum, term);
        fact = ddiv_dn_add(fact * (double)j, 0.0); /* wait: compute exact integer fact below */
        p_tub = ddiv_up_mul(p_tub, tub);
    }
    (void)fact;
    p_tub = ddiv_up_mul(p_tub, tub); /* >= tub^18 */
    /* Exact 18! = 6402373705728000.0 (exact IEEE-754 double < 2^53!) */
    double den_t = ddiv_dn_sub(1.0, ddiv_up_div(tub, (double)(N + 1)));
    double tail = ddiv_up_div(p_tub, ddiv_dn_mul(6402373705728000.0, den_t));
    sum.rad = ddiv_up_add(sum.rad, tail);
    for (int s = 0; s < m; s++) sum = ddiv_sqr(sum);
    return ddiv_ldexp(sum, k);
}

/* Zero-libm-trust 106-bit interval log([x]) for [x] > 0 via 3 square roots + atanh series! */
static inline ddiv ddiv_log(ddiv x) {
    double lb = ddiv_lo_d(x);
    if (!(lb > 0.0)) {
        fprintf(stderr, "FATAL ddiv_log: interval <= 0\n");
        abort();
    }
    int k = 0;
    frexp(x.hi, &k);
    ddiv y = ddiv_ldexp(x, -k); /* y ~ [0.5, 1.0] */
    if (y.hi < 0.70710678) { y = ddiv_ldexp(y, 1); k -= 1; } /* y ~ [0.707, 1.414] */
    /* Take 4 exact square roots so z = y^{1/16} is within 0.025 of 1 (even for wide boxes!) */
    ddiv z = ddiv_sqrt(ddiv_sqrt(ddiv_sqrt(ddiv_sqrt(y))));
    ddiv u = ddiv_div(ddiv_sub(z, ddiv_one()), ddiv_add(z, ddiv_one()));
    double u_ub = ddiv_abs_ub(u);
    if (u_ub >= 0.25) {
        fprintf(stderr, "FATAL ddiv_log: wide interval u_ub=%.6e\n", u_ub);
        abort();
    }
    /* ln(z) = 2 * u * sum_{j=0}^{12} u^{2j} / (2j + 1) + tail <= 2 * u_ub^27 / (27 * (1 - u_ub^2)) */
    ddiv u2 = ddiv_sqr(u);
    ddiv sum = ddiv_one(), p = ddiv_one();
    for (int j = 1; j <= 12; j++) {
        p = ddiv_mul(p, u2);
        sum = ddiv_add(sum, ddiv_div(p, ddiv_from_d((double)(2 * j + 1))));
    }
    ddiv lnz = ddiv_ldexp(ddiv_mul(u, sum), 1);
    double p_u = u_ub;
    for (int j = 0; j < 26; j++) p_u = ddiv_up_mul(p_u, u_ub); /* >= u_ub^27 */
    double den_u = ddiv_dn_sub(1.0, ddiv_up_mul(u_ub, u_ub));
    double tail = ddiv_up_div(ddiv_up_mul(2.0, p_u), ddiv_dn_mul(27.0, den_u));
    lnz.rad = ddiv_up_add(lnz.rad, tail);
    /* ln(x) = 16 * ln(z) + k * ln(2) */
    return ddiv_add(ddiv_ldexp(lnz, 4), ddiv_mul_d(DDIV_LN2, (double)k));
}

/* Zero-libm-trust 106-bit interval sin/cos([x]) via exact quadrant reduction + halving + Taylor */
static inline void ddiv_sincos(ddiv x, ddiv *s_out, ddiv *c_out) {
    double m0, m1;
    ddiv_two_sum(x.hi, x.lo, &m0, &m1);
    long long q = llround(m0 * 0.6366197723675814); /* round(x / (pi/2)) — exact integer! */
    ddiv t = ddiv_sub(x, ddiv_mul_d(DDIV_PI_2, (double)q));
    double tub = ddiv_abs_ub(t);
    int m = 0;
    while (tub > 0.0625 && m < 20) {
        t = ddiv_ldexp(t, -1);
        tub = ddiv_abs_ub(t);
        m++;
    }
    if (tub >= 0.5) {
        fprintf(stderr, "FATAL ddiv_sincos: wide interval tub=%.6e\n", tub);
        abort();
    }
    /* sin(t) = sum_{j=0}^8 (-1)^j t^{2j+1} / (2j+1)!, tail <= tub^19 / 19!
       cos(t) = sum_{j=0}^8 (-1)^j t^{2j}   / (2j)!,   tail <= tub^18 / 18! */
    ddiv t2 = ddiv_sqr(t);
    ddiv sv = t, cv = ddiv_one();
    ddiv st = t, ct = ddiv_one();
    for (int j = 1; j <= 8; j++) {
        ct = ddiv_neg(ddiv_div(ddiv_mul(ct, t2), ddiv_from_d((double)((2 * j - 1) * (2 * j)))));
        st = ddiv_neg(ddiv_div(ddiv_mul(st, t2), ddiv_from_d((double)((2 * j) * (2 * j + 1)))));
        cv = ddiv_add(cv, ct);
        sv = ddiv_add(sv, st);
    }
    double pt18 = 1.0;
    for (int j = 0; j < 18; j++) pt18 = ddiv_up_mul(pt18, tub);
    double pt19 = ddiv_up_mul(pt18, tub);
    /* Exact 18! = 6402373705728000.0; strict lower bound on 19! = 1.21645100408830e17; geometric factor */
    double t2_ub = ddiv_up_mul(tub, tub);
    double c_den = ddiv_dn_mul(6402373705728000.0, ddiv_dn_sub(1.0, ddiv_up_div(t2_ub, 380.0)));
    double s_den = ddiv_dn_mul(1.21645100408830e17, ddiv_dn_sub(1.0, ddiv_up_div(t2_ub, 420.0)));
    double c_tail = ddiv_up_div(pt18, c_den);
    double s_tail = ddiv_up_div(pt19, s_den);
    cv.rad = ddiv_up_add(cv.rad, c_tail);
    sv.rad = ddiv_up_add(sv.rad, s_tail);

    for (int i = 0; i < m; i++) {
        ddiv ns = ddiv_ldexp(ddiv_mul(sv, cv), 1);
        ddiv nc = ddiv_sub(ddiv_one(), ddiv_ldexp(ddiv_sqr(sv), 1));
        sv = ns; cv = nc;
    }
    int quad = (int)(((q % 4) + 4) % 4);
    if (quad == 0)      { *s_out = sv;             *c_out = cv; }
    else if (quad == 1) { *s_out = cv;             *c_out = ddiv_neg(sv); }
    else if (quad == 2) { *s_out = ddiv_neg(sv);   *c_out = ddiv_neg(cv); }
    else                { *s_out = ddiv_neg(cv);   *c_out = sv; }
}

/* Zero-libm-trust 106-bit interval atan([x]) via 5 exact half-angle reductions! */
static inline ddiv ddiv_atan(ddiv x) {
    ddiv u = x;
    for (int r = 0; r < 5; r++) {
        ddiv den = ddiv_add(ddiv_one(), ddiv_sqrt(ddiv_add(ddiv_one(), ddiv_sqr(u))));
        u = ddiv_div(u, den);
    }
    double u_ub = ddiv_abs_ub(u);
    /* Guaranteed |u| <= tan(pi/64) < 0.04913 for ALL real x! */
    if (u_ub >= 0.15) {
        fprintf(stderr, "FATAL ddiv_atan: unexpected u_ub=%.6e\n", u_ub);
        abort();
    }
    /* atan(u) = sum_{j=0}^{14} (-1)^j u^{2j+1} / (2j+1), tail <= u_ub^31 / (31 * (1 - u_ub^2)) */
    ddiv u2 = ddiv_sqr(u);
    ddiv sum = u, p = u;
    for (int j = 1; j <= 14; j++) {
        p = ddiv_neg(ddiv_mul(p, u2));
        sum = ddiv_add(sum, ddiv_div(p, ddiv_from_d((double)(2 * j + 1))));
    }
    double pu = u_ub;
    for (int j = 0; j < 30; j++) pu = ddiv_up_mul(pu, u_ub); /* >= u_ub^31 */
    double den = ddiv_dn_sub(1.0, ddiv_up_mul(u_ub, u_ub));
    double tail = ddiv_up_div(pu, ddiv_dn_mul(31.0, den));
    sum.rad = ddiv_up_add(sum.rad, tail);
    return ddiv_ldexp(sum, 5);
}

/* Rigorous atan2([y], [x]) away from the origin (branch cut on negative x-axis) */
static inline ddiv ddiv_atan2(ddiv y, ddiv x) {
    double xlo = ddiv_lo_d(x), xhi = ddiv_hi_d(x);
    double ylo = ddiv_lo_d(y), yhi = ddiv_hi_d(y);
    if (xlo > 0.0) return ddiv_atan(ddiv_div(y, x));
    if (ylo > 0.0) return ddiv_sub(DDIV_PI_2, ddiv_atan(ddiv_div(x, y)));
    if (yhi < 0.0) return ddiv_sub(ddiv_neg(DDIV_PI_2), ddiv_atan(ddiv_div(x, y)));
    if (xhi < 0.0) {
        fprintf(stderr, "FATAL ddiv_atan2: crosses branch cut (-inf, 0]\n");
        abort();
    }
    fprintf(stderr, "FATAL ddiv_atan2: contains origin (0, 0)\n");
    abort();
}

static inline ddiv ddiv_pow(ddiv x, ddiv p) {
    return ddiv_exp(ddiv_mul(p, ddiv_log(x)));
}

/* Runtime self-test proving FE_TONEAREST, exact EFTs, and strict upward rounding */
static inline int ddiv_self_test(void) {
    if (fegetround() != FE_TONEAREST) return 0;
    double s, e, p, u;
    ddiv_two_sum(1.0, 1e-18, &s, &e);
    if (!(s == 1.0 && e == 1e-18)) return 0;
    ddiv_two_prod(1.0 + ldexp(1.0, -26), 1.0 + ldexp(1.0, -27), &p, &e, &u);
    if (!(e == ldexp(1.0, -53) && u == 0.0)) return 0;
    if (!(ddiv_up_add(1.0, 1e-18) > 1.0)) return 0;
    if (!(ddiv_dn_sub(1.0, 1e-18) < 1.0)) return 0;
    /* Check pi/4 via atan(1) == pi/4 */
    ddiv a1 = ddiv_atan(ddiv_one());
    ddiv diff = ddiv_sub(a1, DDIV_PI_4);
    if (!(ddiv_lo_d(diff) <= 0.0 && ddiv_hi_d(diff) >= 0.0 && diff.rad < 1e-29)) return 0;
    /* Check exp(ln2) == 2 */
    ddiv e2 = ddiv_exp(DDIV_LN2);
    ddiv d2 = ddiv_sub(e2, ddiv_from_d(2.0));
    if (!(ddiv_lo_d(d2) <= 0.0 && ddiv_hi_d(d2) >= 0.0 && d2.rad < 1e-29)) return 0;
    return 1;
}

/* ============================================================================
 * 2D Rigorous Taylor Model (Makino-Berz) over ddiv on [-1, 1]^2 (degree <= 12)
 *   f(xi, eta) in sum_{a+b <= P} c[idx(a,b)] * xi^a * eta^b + [-rem, +rem]
 * ============================================================================ */
#define TM2D_MAX_P 12
#define TM2D_MAX_LEN (((TM2D_MAX_P + 1) * (TM2D_MAX_P + 2)) / 2) /* 91 */

typedef struct {
    int P;
    ddiv c[TM2D_MAX_LEN];
    double rem; /* rigorous nonnegative remainder bound on [-1, 1]^2 */
} tm2d;

static inline int tm2d_idx(int a, int b) {
    int s = a + b;
    return (s * (s + 1)) / 2 + b;
}

static inline int tm2d_len(int P) { return ((P + 1) * (P + 2)) / 2; }

static inline void tm2d_zero(tm2d *m, int P) {
    m->P = P;
    int n = tm2d_len(P);
    for (int i = 0; i < n; i++) m->c[i] = ddiv_zero();
    m->rem = 0.0;
}

static inline void tm2d_const(tm2d *m, ddiv val, int P) {
    tm2d_zero(m, P);
    m->c[0] = val;
}

static inline void tm2d_var_xi(tm2d *m, ddiv x0, ddiv hx, int P) {
    tm2d_zero(m, P);
    m->c[0] = x0;
    if (P >= 1) m->c[tm2d_idx(1, 0)] = hx;
}

static inline void tm2d_var_eta(tm2d *m, ddiv y0, ddiv hy, int P) {
    tm2d_zero(m, P);
    m->c[0] = y0;
    if (P >= 1) m->c[tm2d_idx(0, 1)] = hy;
}

/* Rigorous enclosure of range of tm2d on [-1, 1]^2 as a single ddiv! */
static inline ddiv tm2d_range(const tm2d *m) {
    int n = tm2d_len(m->P);
    double r = ddiv_up_add(m->c[0].rad, m->rem);
    for (int i = 1; i < n; i++) r = ddiv_up_add(r, ddiv_abs_ub(m->c[i]));
    return ddiv_make(m->c[0].hi, m->c[0].lo, r);
}

/* Upper bound on sup_{[-1,1]^2} |f(xi, eta) - c[0]| (excluding c[0].rad!) */
static inline double tm2d_nonconst_ub(const tm2d *m) {
    int n = tm2d_len(m->P);
    double r = m->rem;
    for (int i = 1; i < n; i++) r = ddiv_up_add(r, ddiv_abs_ub(m->c[i]));
    return r;
}

static inline double tm2d_poly_l1(const tm2d *m) {
    int n = tm2d_len(m->P);
    double s = 0.0;
    for (int i = 0; i < n; i++) s = ddiv_up_add(s, ddiv_abs_ub(m->c[i]));
    return s;
}

static inline void tm2d_add(const tm2d *a, const tm2d *b, tm2d *out) {
    int P = a->P, n = tm2d_len(P);
    out->P = P;
    for (int i = 0; i < n; i++) out->c[i] = ddiv_add(a->c[i], b->c[i]);
    out->rem = ddiv_up_add(a->rem, b->rem);
}

static inline void tm2d_sub(const tm2d *a, const tm2d *b, tm2d *out) {
    int P = a->P, n = tm2d_len(P);
    out->P = P;
    for (int i = 0; i < n; i++) out->c[i] = ddiv_sub(a->c[i], b->c[i]);
    out->rem = ddiv_up_add(a->rem, b->rem);
}

static inline void tm2d_scale(const tm2d *a, ddiv s, tm2d *out) {
    int P = a->P, n = tm2d_len(P);
    out->P = P;
    for (int i = 0; i < n; i++) out->c[i] = ddiv_mul(a->c[i], s);
    out->rem = ddiv_up_mul(a->rem, ddiv_abs_ub(s));
}

static inline void tm2d_axpy(tm2d *acc, const tm2d *a, ddiv s) {
    int P = acc->P, n = tm2d_len(P);
    for (int i = 0; i < n; i++) acc->c[i] = ddiv_add(acc->c[i], ddiv_mul(a->c[i], s));
    acc->rem = ddiv_up_add(acc->rem, ddiv_up_mul(a->rem, ddiv_abs_ub(s)));
}

static inline void tm2d_mul(const tm2d *a, const tm2d *b, tm2d *out) {
    int P = a->P;
    tm2d res;
    tm2d_zero(&res, P);

    /* Exact degree-bucket L1 sums A_s = sum_{ba=0}^s |a_{s-ba,ba}|, B_s = sum_{bb=0}^s |b_{s-bb,bb}|:
     * computes BOTH exact truncation tail sum_{sa+sb>P} |ca|*|cb| AND l1a, l1b in O(P^2) instead of O(P^4)! */
    double A_s[TM2D_MAX_P + 1], B_s[TM2D_MAX_P + 1];
    double l1a = 0.0, l1b = 0.0;
    for (int s = 0; s <= P; s++) {
        double sa_u = 0.0, sb_u = 0.0;
        int base = (s * (s + 1)) / 2;
        for (int k = 0; k <= s; k++) {
            ddiv ca = a->c[base + k], cb = b->c[base + k];
            if (ca.hi != 0.0 || ca.lo != 0.0 || ca.rad != 0.0) sa_u = ddiv_up_add(sa_u, ddiv_abs_ub(ca));
            if (cb.hi != 0.0 || cb.lo != 0.0 || cb.rad != 0.0) sb_u = ddiv_up_add(sb_u, ddiv_abs_ub(cb));
        }
        A_s[s] = sa_u; B_s[s] = sb_u;
        l1a = ddiv_up_add(l1a, sa_u);
        l1b = ddiv_up_add(l1b, sb_u);
    }

    double B_tail[TM2D_MAX_P + 2];
    B_tail[P + 1] = 0.0;
    for (int s = P; s >= 0; s--) B_tail[s] = ddiv_up_add(B_tail[s + 1], B_s[s]);

    double trunc_rem = 0.0;
    for (int sa = 1; sa <= P; sa++) {
        if (A_s[sa] > 0.0 && B_tail[P + 1 - sa] > 0.0) {
            trunc_rem = ddiv_up_add(trunc_rem, ddiv_up_mul(A_s[sa], B_tail[P + 1 - sa]));
        }
    }

    /* Only multiply polynomial pairs with sa + sb <= P (4.55x fewer ddiv_mul calls at P=12!) */
    for (int sa = 0; sa <= P; sa++) {
        if (A_s[sa] == 0.0) continue;
        int base_a = (sa * (sa + 1)) / 2;
        int sb_max = P - sa;
        for (int ba = 0; ba <= sa; ba++) {
            ddiv ca = a->c[base_a + ba];
            if (ca.hi == 0.0 && ca.lo == 0.0 && ca.rad == 0.0) continue;
            for (int sb = 0; sb <= sb_max; sb++) {
                if (B_s[sb] == 0.0) continue;
                int base_b = (sb * (sb + 1)) / 2;
                int base_r = ((sa + sb) * (sa + sb + 1)) / 2 + ba;
                for (int bb = 0; bb <= sb; bb++) {
                    ddiv cb = b->c[base_b + bb];
                    if (cb.hi == 0.0 && cb.lo == 0.0 && cb.rad == 0.0) continue;
                    res.c[base_r + bb] = ddiv_add(res.c[base_r + bb], ddiv_mul(ca, cb));
                }
            }
        }
    }

    double r = ddiv_up_add(trunc_rem, ddiv_up_mul(l1a, b->rem));
    r = ddiv_up_add(r, ddiv_up_mul(l1b, a->rem));
    r = ddiv_up_add(r, ddiv_up_mul(a->rem, b->rem));
    res.rem = r;
    *out = res;
}

/* Composition of 1D analytic function f(c0 + delta) given Taylor coeffs f_k = f^{(k)}(c0)/k! (k=0..P)
   and rigorous upper bound M_rem >= sup_{z in B} |f^{(P+1)}(z)| / (P+1)! on B = c0 + [-del_ub, +del_ub]! */
static inline void tm2d_compose_1d(const tm2d *x, const ddiv *fk, double M_rem_ub, tm2d *out) {
    int P = x->P;
    /* Split x = c0_pt + dx, where c0_pt = (hi, lo, 0) and dx.c[0] = {0, 0, x.c[0].rad}! */
    tm2d dx = *x;
    dx.c[0] = ddiv_make(0.0, 0.0, x->c[0].rad);
    double del_ub = ddiv_up_add(x->c[0].rad, tm2d_nonconst_ub(x));

    /* Horner evaluation of sum_{k=0}^P fk[k] * dx^k */
    tm2d acc;
    tm2d_const(&acc, fk[P], P);
    for (int k = P - 1; k >= 0; k--) {
        tm2d tmp;
        tm2d_mul(&acc, &dx, &tmp);
        tmp.c[0] = ddiv_add(tmp.c[0], fk[k]);
        acc = tmp;
    }
    double dp = 1.0;
    for (int k = 0; k <= P; k++) dp = ddiv_up_mul(dp, del_ub); /* >= del_ub^(P+1) */
    acc.rem = ddiv_up_add(acc.rem, ddiv_up_mul(M_rem_ub, dp));
    *out = acc;
}

static inline void tm2d_inv(const tm2d *x, tm2d *out) {
    int P = x->P;
    ddiv c0 = ddiv_make(x->c[0].hi, x->c[0].lo, 0.0);
    ddiv rng = tm2d_range(x);
    double lb = ddiv_abs_lb(rng);
    if (!(lb > 0.0)) { fprintf(stderr, "FATAL tm2d_inv: range contains 0\n"); abort(); }
    ddiv inv0 = ddiv_inv(c0), fk[TM2D_MAX_P + 1];
    fk[0] = inv0;
    for (int k = 1; k <= P; k++) fk[k] = ddiv_neg(ddiv_mul(fk[k - 1], inv0));
    /* |f^{(P+1)}(z)| / (P+1)! = |z|^{-(P+2)} <= lb^{-(P+2)} */
    double inv_lb = ddiv_up_div(1.0, lb);
    double M = 1.0;
    for (int k = 0; k < P + 2; k++) M = ddiv_up_mul(M, inv_lb);
    tm2d_compose_1d(x, fk, M, out);
}

static inline void tm2d_pow_const(const tm2d *x, ddiv alpha, tm2d *out) {
    int P = x->P;
    ddiv c0 = ddiv_make(x->c[0].hi, x->c[0].lo, 0.0);
    ddiv rng = tm2d_range(x);
    double lb = ddiv_lo_d(rng);
    if (!(lb > 0.0)) { fprintf(stderr, "FATAL tm2d_pow_const: range <= 0\n"); abort(); }
    ddiv inv0 = ddiv_inv(c0), fk[TM2D_MAX_P + 1];
    fk[0] = ddiv_pow(c0, alpha);
    for (int k = 1; k <= P; k++) {
        ddiv fac = ddiv_div(ddiv_sub(alpha, ddiv_from_d((double)(k - 1))), ddiv_from_d((double)k));
        fk[k] = ddiv_mul(ddiv_mul(fk[k - 1], fac), inv0);
    }
    /* Exact coefficient binom(alpha, P+1) * z^{alpha - (P+1)} on rng */
    ddiv binom = ddiv_one();
    for (int k = 0; k <= P; k++)
        binom = ddiv_mul(binom, ddiv_div(ddiv_sub(alpha, ddiv_from_d((double)k)), ddiv_from_d((double)(k + 1))));
    ddiv rem_pow = ddiv_pow(rng, ddiv_sub(alpha, ddiv_from_d((double)(P + 1))));
    double M = ddiv_abs_ub(ddiv_mul(binom, rem_pow));
    tm2d_compose_1d(x, fk, M, out);
}

static inline void tm2d_sqrt(const tm2d *x, tm2d *out) {
    tm2d_pow_const(x, ddiv_from_d(0.5), out);
}

static inline void tm2d_log(const tm2d *x, tm2d *out) {
    int P = x->P;
    ddiv c0 = ddiv_make(x->c[0].hi, x->c[0].lo, 0.0);
    ddiv rng = tm2d_range(x);
    double lb = ddiv_lo_d(rng);
    if (!(lb > 0.0)) { fprintf(stderr, "FATAL tm2d_log: range <= 0\n"); abort(); }
    ddiv inv0 = ddiv_inv(c0), fk[TM2D_MAX_P + 1];
    fk[0] = ddiv_log(c0);
    ddiv p = inv0;
    for (int k = 1; k <= P; k++) {
        fk[k] = ddiv_div(p, ddiv_from_d((double)k));
        if (k % 2 == 0) fk[k] = ddiv_neg(fk[k]);
        p = ddiv_mul(p, inv0);
    }
    /* |log^{(P+1)}(z)| / (P+1)! = 1 / ((P+1) * z^{P+1}) <= 1 / ((P+1) * lb^{P+1}) */
    double inv_lb = ddiv_up_div(1.0, lb), pw = 1.0;
    for (int k = 0; k <= P; k++) pw = ddiv_up_mul(pw, inv_lb);
    double M = ddiv_up_div(pw, (double)(P + 1));
    tm2d_compose_1d(x, fk, M, out);
}

static inline void tm2d_sincos(const tm2d *x, tm2d *s_out, tm2d *c_out) {
    int P = x->P;
    ddiv c0 = ddiv_make(x->c[0].hi, x->c[0].lo, 0.0);
    ddiv s0, cs0;
    ddiv_sincos(c0, &s0, &cs0);
    ddiv fks[TM2D_MAX_P + 1], fkc[TM2D_MAX_P + 1];
    ddiv fact = ddiv_one();
    for (int k = 0; k <= P; k++) {
        if (k > 0) fact = ddiv_mul_d(fact, (double)k);
        int r = k % 4;
        ddiv ds = (r == 0) ? s0 : ((r == 1) ? cs0 : ((r == 2) ? ddiv_neg(s0) : ddiv_neg(cs0)));
        ddiv dc = (r == 0) ? cs0 : ((r == 1) ? ddiv_neg(s0) : ((r == 2) ? ddiv_neg(cs0) : s0));
        fks[k] = ddiv_div(ds, fact);
        fkc[k] = ddiv_div(dc, fact);
    }
    /* |sin^{(P+1)}(z)|, |cos^{(P+1)}(z)| <= 1 => M = 1 / (P+1)! */
    ddiv fact_p1 = ddiv_mul_d(fact, (double)(P + 1));
    double M = ddiv_up_div(1.0, ddiv_lo_d(fact_p1));
    tm2d_compose_1d(x, fks, M, s_out);
    tm2d_compose_1d(x, fkc, M, c_out);
}

#endif /* DD_IV_CORE_H */
