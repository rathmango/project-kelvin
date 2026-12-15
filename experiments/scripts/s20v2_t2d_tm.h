/*
 * s20v2_t2d_tm.h — Rigorous 106-Bit 1D/2D Taylor Models + 2D Automatic-Differentiation
 * Jet Arithmetic (K <= 4) Built Strictly on Zero-libm-Trust dd_iv_core.h.
 *
 * Soundness Contract:
 *   - Every scalar interval is a dd_iv_core.h `ddiv` (exact EFT Knuth TwoSum + FMA TwoProd
 *     with subnormal guards and verified FE_TONEAREST upward/downward rounding).
 *   - Every `tm2d` represents f(xi, eta) in sum_{a+b<=P} c[a,b] xi^a eta^b + [-rem, +rem]
 *     for all (xi, eta) in [-1, 1]^2.
 *   - Every `t2d_tm` of order K <= 4 stores exact spatial Taylor-jet slots
 *     c[idx(a,b)] = (1 / (a! b!)) * d_u^a d_v^b f(u(xi,eta), v(xi,eta)) as `tm2d`s.
 *   - Remainders of `tm2d` are NEVER differentiated; all derivatives are propagated by
 *     exact nilpotent jet algebra (du, dv)^{K+1} == 0 over rigorous `tm2d` arithmetic.
 */
#ifndef S20V2_T2D_TM_H
#define S20V2_T2D_TM_H

#include "dd_iv_core.h"

#define T2D_TM_MAX_K 4
#define T2D_TM_MAX_LEN 15 /* (4+1)*(4+2)/2 */

static inline int t2d_tm_idx(int a, int b) {
    int s = a + b;
    return (s * (s + 1)) / 2 + b;
}

static inline int t2d_tm_len(int K) {
    return ((K + 1) * (K + 2)) / 2;
}

/* ============================================================================
 * Extensions to dd_iv_core.h `tm2d`: abs_ub, atan, atan2, exact integrals
 * ============================================================================ */

static inline double tm2d_abs_ub(const tm2d *m) {
    return ddiv_abs_ub(tm2d_range(m));
}

static inline void tm2d_neg(const tm2d *a, tm2d *out) {
    int P = a->P, n = tm2d_len(P);
    out->P = P;
    for (int i = 0; i < n; i++) out->c[i] = ddiv_neg(a->c[i]);
    out->rem = a->rem;
}

/* Rigorous tm2d_atan(x): exact Taylor coeffs via 1/(1 + (c0 + t)^2) recurrence,
 * exact Lagrange bound |atan^{(P+1)}(z)|/(P+1)! <= 1 / ((P+1) * (1 + z_lb^2)^{(P+1)/2}). */
static inline void tm2d_atan(const tm2d *x, tm2d *out) {
    int P = x->P;
    ddiv c0 = ddiv_make(x->c[0].hi, x->c[0].lo, 0.0);
    ddiv rng = tm2d_range(x);
    double lb = ddiv_abs_lb(rng);

    ddiv q0 = ddiv_inv(ddiv_add(ddiv_one(), ddiv_sqr(c0)));
    ddiv two_c0 = ddiv_ldexp(c0, 1);
    ddiv dk[TM2D_MAX_P + 1], fk[TM2D_MAX_P + 1];
    fk[0] = ddiv_atan(c0);
    if (P >= 1) {
        dk[0] = q0;
        fk[1] = dk[0];
    }
    if (P >= 2) {
        dk[1] = ddiv_neg(ddiv_mul(q0, ddiv_mul(two_c0, dk[0])));
        fk[2] = ddiv_ldexp(dk[1], -1);
    }
    for (int k = 2; k < P; k++) {
        ddiv num = ddiv_add(ddiv_mul(two_c0, dk[k - 1]), dk[k - 2]);
        dk[k] = ddiv_neg(ddiv_mul(q0, num));
        fk[k + 1] = ddiv_div(dk[k], ddiv_from_d((double)(k + 1)));
    }

    /* Rigorous upper bound on 1 / ((P+1) * (1 + lb^2)^{(P+1)/2}) */
    ddiv base = ddiv_add(ddiv_one(), ddiv_sqr(ddiv_from_d(lb)));
    ddiv pow_b = ddiv_pow(base, ddiv_ldexp(ddiv_from_d((double)(P + 1)), -1));
    double den_lb = ddiv_dn_mul((double)(P + 1), ddiv_lo_d(pow_b));
    double M = ddiv_up_div(1.0, den_lb);
    tm2d_compose_1d(x, fk, M, out);
}

static inline void tm2d_atan2(const tm2d *y, const tm2d *x, tm2d *out) {
    ddiv xr = tm2d_range(x), yr = tm2d_range(y);
    double xlo = ddiv_lo_d(xr), xhi = ddiv_hi_d(xr);
    double ylo = ddiv_lo_d(yr), yhi = ddiv_hi_d(yr);
    double xabs = ddiv_abs_ub(xr), yabs = ddiv_abs_ub(yr);
    /* Always pick dominant-axis branch (|ratio| <= 2) first to avoid huge y/x when x -> 0+! */
    int use_x = (xlo > 0.0) && (yabs <= 2.0 * xlo || (ylo <= 0.0 && yhi >= 0.0));
    if (use_x) {
        tm2d ix, q;
        tm2d_inv(x, &ix);
        tm2d_mul(y, &ix, &q);
        tm2d_atan(&q, out);
        return;
    }
    if (ylo > 0.0 && (xabs <= 2.0 * ylo || xlo <= 0.0)) {
        tm2d iy, q, at;
        tm2d_inv(y, &iy);
        tm2d_mul(x, &iy, &q);
        tm2d_atan(&q, &at);
        tm2d_neg(&at, out);
        out->c[0] = ddiv_add(out->c[0], DDIV_PI_2);
        return;
    }
    if (yhi < 0.0 && (xabs <= 2.0 * (-yhi) || xlo <= 0.0)) {
        tm2d iy, q, at;
        tm2d_inv(y, &iy);
        tm2d_mul(x, &iy, &q);
        tm2d_atan(&q, &at);
        tm2d_neg(&at, out);
        out->c[0] = ddiv_sub(out->c[0], DDIV_PI_2);
        return;
    }
    if (xlo > 0.0) {
        tm2d ix, q;
        tm2d_inv(x, &ix);
        tm2d_mul(y, &ix, &q);
        tm2d_atan(&q, out);
        return;
    }
    if (ylo > 0.0) {
        tm2d iy, q, at;
        tm2d_inv(y, &iy);
        tm2d_mul(x, &iy, &q);
        tm2d_atan(&q, &at);
        tm2d_neg(&at, out);
        out->c[0] = ddiv_add(out->c[0], DDIV_PI_2);
        return;
    }
    if (yhi < 0.0) {
        tm2d iy, q, at;
        tm2d_inv(y, &iy);
        tm2d_mul(x, &iy, &q);
        tm2d_atan(&q, &at);
        tm2d_neg(&at, out);
        out->c[0] = ddiv_sub(out->c[0], DDIV_PI_2);
        return;
    }
    if (xhi < 0.0) {
        fprintf(stderr, "FATAL tm2d_atan2: crosses branch cut (-inf, 0]\n");
        abort();
    }
    fprintf(stderr, "FATAL tm2d_atan2: box contains origin\n");
    abort();
}

/* Exact closed-form integral of tm2d over [-1, 1]^2 (zero quadrature truncation error!) */
static inline ddiv tm2d_integral_unit_sq(const tm2d *m) {
    int P = m->P;
    ddiv acc = ddiv_zero();
    for (int s = 0; s <= P; s += 2) {
        for (int b = 0; b <= s; b += 2) {
            int a = s - b;
            ddiv c = m->c[tm2d_idx(a, b)];
            double den = (double)((a + 1) * (b + 1));
            acc = ddiv_add(acc, ddiv_div(ddiv_ldexp(c, 2), ddiv_from_d(den)));
        }
    }
    acc.rad = ddiv_up_add(acc.rad, ddiv_up_mul(4.0, m->rem));
    return acc;
}

/* Rigorous upper bound on int_{[-1,1]^2} f(xi, eta)^2 dxi deta using exact degree-2P
 * polynomial L^2 norm + Minkowski remainder bound (ZERO tm2d_mul truncation loss!). */
static inline double tm2d_l2_sq_ub(const tm2d *m) {
    int P = m->P;
    ddiv p2 = ddiv_zero();
    for (int s1 = 0; s1 <= P; s1++) {
        for (int b1 = 0; b1 <= s1; b1++) {
            int a1 = s1 - b1;
            ddiv c1 = m->c[tm2d_idx(a1, b1)];
            if (c1.hi == 0.0 && c1.lo == 0.0 && c1.rad == 0.0) continue;
            for (int s2 = 0; s2 <= P; s2++) {
                for (int b2 = 0; b2 <= s2; b2++) {
                    int a2 = s2 - b2;
                    if (((a1 + a2) & 1) || ((b1 + b2) & 1)) continue;
                    ddiv c2 = m->c[tm2d_idx(a2, b2)];
                    if (c2.hi == 0.0 && c2.lo == 0.0 && c2.rad == 0.0) continue;
                    double den = (double)((a1 + a2 + 1) * (b1 + b2 + 1));
                    ddiv term = ddiv_div(ddiv_ldexp(ddiv_mul(c1, c2), 2), ddiv_from_d(den));
                    p2 = ddiv_add(p2, term);
                }
            }
        }
    }
    double p2_ub = ddiv_hi_d(p2);
    if (p2_ub < 0.0) p2_ub = 0.0;
    if (m->rem == 0.0) return p2_ub;
    /* ||P + r||_{L^2} <= sqrt(p2_ub) + 2*rem; compute rigorous upper bound on sqrt(p2_ub) */
    double p_norm_ub = 0.0;
    if (p2_ub > 0.0) {
        ddiv sq = ddiv_sqrt(ddiv_from_d(p2_ub));
        p_norm_ub = ddiv_hi_d(sq);
    }
    double tot = ddiv_up_add(p_norm_ub, ddiv_up_mul(2.0, m->rem));
    return ddiv_up_mul(tot, tot);
}

/* ============================================================================
 * 1D Rigorous Taylor Model `tm1d` on [-1, 1] (degree P <= 12) for Edge Certifier
 * ============================================================================ */
#define TM1D_MAX_P 12

typedef struct {
    int P;
    ddiv c[TM1D_MAX_P + 1];
    double rem;
} tm1d;

static inline void tm1d_zero(tm1d *m, int P) {
    m->P = P;
    for (int i = 0; i <= P; i++) m->c[i] = ddiv_zero();
    m->rem = 0.0;
}

static inline void tm1d_const(tm1d *m, ddiv val, int P) {
    tm1d_zero(m, P);
    m->c[0] = val;
}

static inline void tm1d_var(tm1d *m, ddiv x0, ddiv hx, int P) {
    tm1d_zero(m, P);
    m->c[0] = x0;
    if (P >= 1) m->c[1] = hx;
}

static inline ddiv tm1d_range(const tm1d *m) {
    double r = ddiv_up_add(m->c[0].rad, m->rem);
    for (int i = 1; i <= m->P; i++) r = ddiv_up_add(r, ddiv_abs_ub(m->c[i]));
    return ddiv_make(m->c[0].hi, m->c[0].lo, r);
}

static inline double tm1d_abs_ub(const tm1d *m) { return ddiv_abs_ub(tm1d_range(m)); }

static inline double tm1d_poly_l1(const tm1d *m) {
    double s = 0.0;
    for (int i = 0; i <= m->P; i++) s = ddiv_up_add(s, ddiv_abs_ub(m->c[i]));
    return s;
}

static inline void tm1d_add(const tm1d *a, const tm1d *b, tm1d *out) {
    int P = a->P;
    out->P = P;
    for (int i = 0; i <= P; i++) out->c[i] = ddiv_add(a->c[i], b->c[i]);
    out->rem = ddiv_up_add(a->rem, b->rem);
}

static inline void tm1d_sub(const tm1d *a, const tm1d *b, tm1d *out) {
    int P = a->P;
    out->P = P;
    for (int i = 0; i <= P; i++) out->c[i] = ddiv_sub(a->c[i], b->c[i]);
    out->rem = ddiv_up_add(a->rem, b->rem);
}

static inline void tm1d_scale(const tm1d *a, ddiv s, tm1d *out) {
    int P = a->P;
    out->P = P;
    for (int i = 0; i <= P; i++) out->c[i] = ddiv_mul(a->c[i], s);
    out->rem = ddiv_up_mul(a->rem, ddiv_abs_ub(s));
}

static inline void tm1d_mul(const tm1d *a, const tm1d *b, tm1d *out) {
    int P = a->P;
    tm1d res;
    tm1d_zero(&res, P);
    double trunc = 0.0;
    for (int i = 0; i <= P; i++) {
        ddiv ca = a->c[i];
        if (ca.hi == 0.0 && ca.lo == 0.0 && ca.rad == 0.0) continue;
        for (int j = 0; j <= P; j++) {
            ddiv cb = b->c[j];
            if (cb.hi == 0.0 && cb.lo == 0.0 && cb.rad == 0.0) continue;
            ddiv prod = ddiv_mul(ca, cb);
            if (i + j <= P) res.c[i + j] = ddiv_add(res.c[i + j], prod);
            else trunc = ddiv_up_add(trunc, ddiv_abs_ub(prod));
        }
    }
    double l1a = tm1d_poly_l1(a), l1b = tm1d_poly_l1(b);
    double r = ddiv_up_add(trunc, ddiv_up_mul(l1a, b->rem));
    r = ddiv_up_add(r, ddiv_up_mul(l1b, a->rem));
    r = ddiv_up_add(r, ddiv_up_mul(a->rem, b->rem));
    res.rem = r;
    *out = res;
}

static inline void tm1d_to_tm2d_xi(const tm1d *a, tm2d *out) {
    tm2d_zero(out, a->P);
    for (int i = 0; i <= a->P; i++) out->c[tm2d_idx(i, 0)] = a->c[i];
    out->rem = a->rem;
}

static inline void tm2d_to_tm1d_xi(const tm2d *a, tm1d *out) {
    /* Valid ONLY when a depends strictly on xi (all b > 0 coeffs zero — verified!) */
    int P = a->P;
    tm1d_zero(out, P);
    double extra = 0.0;
    for (int s = 0; s <= P; s++) {
        for (int b = 0; b <= s; b++) {
            int k = s - b;
            ddiv v = a->c[tm2d_idx(k, b)];
            if (b == 0) out->c[k] = v;
            else extra = ddiv_up_add(extra, ddiv_abs_ub(v));
        }
    }
    out->rem = ddiv_up_add(a->rem, extra);
}

static inline ddiv tm1d_integral_unit(const tm1d *m) {
    ddiv acc = ddiv_zero();
    for (int k = 0; k <= m->P; k += 2) {
        acc = ddiv_add(acc, ddiv_div(ddiv_ldexp(m->c[k], 1), ddiv_from_d((double)(k + 1))));
    }
    acc.rad = ddiv_up_add(acc.rad, ddiv_up_mul(2.0, m->rem));
    return acc;
}

static inline double tm1d_l2_sq_ub(const tm1d *m) {
    int P = m->P;
    ddiv p2 = ddiv_zero();
    for (int i = 0; i <= P; i++) {
        for (int j = 0; j <= P; j++) {
            if ((i + j) & 1) continue;
            ddiv term = ddiv_div(ddiv_ldexp(ddiv_mul(m->c[i], m->c[j]), 1), ddiv_from_d((double)(i + j + 1)));
            p2 = ddiv_add(p2, term);
        }
    }
    double p2_ub = ddiv_hi_d(p2);
    if (p2_ub < 0.0) p2_ub = 0.0;
    if (m->rem == 0.0) return p2_ub;
    double p_norm_ub = (p2_ub > 0.0) ? ddiv_hi_d(ddiv_sqrt(ddiv_from_d(p2_ub))) : 0.0;
    /* ||1||_{L^2([-1,1])} = sqrt(2) < 1.414213562373096 */
    double tot = ddiv_up_add(p_norm_ub, ddiv_up_mul(1.414213562373096, m->rem));
    return ddiv_up_mul(tot, tot);
}

/* ============================================================================
 * 2D Automatic-Differentiation Jet (Order K <= 4) over `tm2d`
 * ============================================================================ */
typedef struct {
    int K;
    int P;
    tm2d c[T2D_TM_MAX_LEN];
} t2d_tm;

static inline void t2d_tm_zero(t2d_tm *x, int K, int P) {
    x->K = K;
    x->P = P;
    int n = t2d_tm_len(K);
    for (int i = 0; i < n; i++) tm2d_zero(&x->c[i], P);
}

static inline void t2d_tm_const_ddiv(t2d_tm *x, ddiv v, int K, int P) {
    t2d_tm_zero(x, K, P);
    tm2d_const(&x->c[0], v, P);
}

static inline void t2d_tm_const_tm(t2d_tm *x, const tm2d *v, int K) {
    t2d_tm_zero(x, K, v->P);
    x->c[0] = *v;
}

static inline void t2d_tm_var_u(t2d_tm *x, const tm2d *u, int K) {
    t2d_tm_zero(x, K, u->P);
    x->c[0] = *u;
    if (K >= 1) tm2d_const(&x->c[1], ddiv_one(), u->P);
}

static inline void t2d_tm_var_v(t2d_tm *x, const tm2d *v, int K) {
    t2d_tm_zero(x, K, v->P);
    x->c[0] = *v;
    if (K >= 1) tm2d_const(&x->c[2], ddiv_one(), v->P);
}

static inline void t2d_tm_add(const t2d_tm *a, const t2d_tm *b, t2d_tm *out, int K) {
    out->K = K;
    out->P = a->P;
    int n = t2d_tm_len(K);
    for (int i = 0; i < n; i++) tm2d_add(&a->c[i], &b->c[i], &out->c[i]);
}

static inline void t2d_tm_sub(const t2d_tm *a, const t2d_tm *b, t2d_tm *out, int K) {
    out->K = K;
    out->P = a->P;
    int n = t2d_tm_len(K);
    for (int i = 0; i < n; i++) tm2d_sub(&a->c[i], &b->c[i], &out->c[i]);
}

static inline void t2d_tm_scale(const t2d_tm *a, ddiv s, t2d_tm *out, int K) {
    out->K = K;
    out->P = a->P;
    int n = t2d_tm_len(K);
    for (int i = 0; i < n; i++) tm2d_scale(&a->c[i], s, &out->c[i]);
}

static inline void t2d_tm_axpy(t2d_tm *acc, const t2d_tm *a, ddiv s, int K) {
    int n = t2d_tm_len(K);
    for (int i = 0; i < n; i++) tm2d_axpy(&acc->c[i], &a->c[i], s);
}

static inline void t2d_tm_mul(const t2d_tm *a, const t2d_tm *b, t2d_tm *out, int K) {
    t2d_tm res;
    t2d_tm_zero(&res, K, a->P);
    for (int sa = 0; sa <= K; sa++) {
        for (int ba = 0; ba <= sa; ba++) {
            int aa = sa - ba;
            const tm2d *ca = &a->c[t2d_tm_idx(aa, ba)];
            for (int sb = 0; sb <= K - sa; sb++) {
                for (int bb = 0; bb <= sb; bb++) {
                    int ab = sb - bb;
                    const tm2d *cb = &b->c[t2d_tm_idx(ab, bb)];
                    tm2d prod, sum;
                    tm2d_mul(ca, cb, &prod);
                    int idx = t2d_tm_idx(aa + ab, ba + bb);
                    tm2d_add(&res.c[idx], &prod, &sum);
                    res.c[idx] = sum;
                }
            }
        }
    }
    *out = res;
}

/* Exact 1D analytic composition g(X0 + dX) = sum_{k=0}^K g_k(X0) * dX^k in the
 * nilpotent jet algebra (dX^{K+1} == 0 -> ZERO truncation error in K!). */
static inline void t2d_tm_compose_1d(const t2d_tm *X, const tm2d gk[T2D_TM_MAX_K + 1], t2d_tm *out, int K) {
    int P = X->P;
    t2d_tm dx = *X;
    tm2d_zero(&dx.c[0], P);

    t2d_tm res;
    t2d_tm_zero(&res, K, P);
    res.c[0] = gk[0];
    if (K == 0) { *out = res; return; }

    t2d_tm pw = dx;
    for (int k = 1; k <= K; k++) {
        int n = t2d_tm_len(K);
        /* Only slots of degree >= k can be nonzero in pw = dx^k */
        int start = t2d_tm_len(k - 1);
        for (int i = start; i < n; i++) {
            tm2d prod, sum;
            tm2d_mul(&gk[k], &pw.c[i], &prod);
            tm2d_add(&res.c[i], &prod, &sum);
            res.c[i] = sum;
        }
        if (k < K) {
            t2d_tm next;
            t2d_tm_mul(&pw, &dx, &next, K);
            pw = next;
        }
    }
    *out = res;
}

static inline void t2d_tm_inv(const t2d_tm *X, t2d_tm *out, int K) {
    tm2d inv0, gk[T2D_TM_MAX_K + 1];
    tm2d_inv(&X->c[0], &inv0);
    gk[0] = inv0;
    for (int k = 1; k <= K; k++) {
        tm2d prod;
        tm2d_mul(&gk[k - 1], &inv0, &prod);
        tm2d_neg(&prod, &gk[k]);
    }
    t2d_tm_compose_1d(X, gk, out, K);
}

static inline void t2d_tm_div(const t2d_tm *a, const t2d_tm *b, t2d_tm *out, int K) {
    t2d_tm ib;
    t2d_tm_inv(b, &ib, K);
    t2d_tm_mul(a, &ib, out, K);
}

static inline void t2d_tm_pow_const(const t2d_tm *X, ddiv alpha, t2d_tm *out, int K) {
    tm2d inv0, gk[T2D_TM_MAX_K + 1];
    tm2d_pow_const(&X->c[0], alpha, &gk[0]);
    if (K >= 1) tm2d_inv(&X->c[0], &inv0);
    for (int k = 1; k <= K; k++) {
        ddiv fac = ddiv_div(ddiv_sub(alpha, ddiv_from_d((double)(k - 1))), ddiv_from_d((double)k));
        tm2d prod;
        tm2d_mul(&gk[k - 1], &inv0, &prod);
        tm2d_scale(&prod, fac, &gk[k]);
    }
    t2d_tm_compose_1d(X, gk, out, K);
}

static inline void t2d_tm_sqrt(const t2d_tm *X, t2d_tm *out, int K) {
    t2d_tm_pow_const(X, ddiv_from_d(0.5), out, K);
}

static inline void t2d_tm_log(const t2d_tm *X, t2d_tm *out, int K) {
    tm2d inv0, pw, gk[T2D_TM_MAX_K + 1];
    tm2d_log(&X->c[0], &gk[0]);
    if (K >= 1) {
        tm2d_inv(&X->c[0], &inv0);
        pw = inv0;
        gk[1] = inv0;
    }
    for (int k = 2; k <= K; k++) {
        tm2d next;
        tm2d_mul(&pw, &inv0, &next);
        pw = next;
        ddiv sc = ddiv_div(ddiv_from_d((k % 2 == 0) ? -1.0 : 1.0), ddiv_from_d((double)k));
        tm2d_scale(&pw, sc, &gk[k]);
    }
    t2d_tm_compose_1d(X, gk, out, K);
}

static inline void t2d_tm_sincos(const t2d_tm *X, t2d_tm *s_out, t2d_tm *c_out, int K) {
    tm2d s0, c0, gks[T2D_TM_MAX_K + 1], gkc[T2D_TM_MAX_K + 1];
    tm2d_sincos(&X->c[0], &s0, &c0);
    double inv_f[5] = {1.0, 1.0, 0.5, 1.0, 1.0}; /* use exact ddiv_inv below */
    (void)inv_f;
    ddiv fact = ddiv_one();
    for (int k = 0; k <= K; k++) {
        if (k > 0) fact = ddiv_mul_d(fact, (double)k);
        ddiv invf = ddiv_inv(fact);
        int r = k % 4;
        tm2d ds, dc;
        if (r == 0)      { ds = s0; dc = c0; }
        else if (r == 1) { ds = c0; tm2d_neg(&s0, &dc); }
        else if (r == 2) { tm2d_neg(&s0, &ds); tm2d_neg(&c0, &dc); }
        else             { tm2d_neg(&c0, &ds); dc = s0; }
        tm2d_scale(&ds, invf, &gks[k]);
        tm2d_scale(&dc, invf, &gkc[k]);
    }
    t2d_tm_compose_1d(X, gks, s_out, K);
    t2d_tm_compose_1d(X, gkc, c_out, K);
}

static inline void t2d_tm_atan(const t2d_tm *X, t2d_tm *out, int K) {
    tm2d x0 = X->c[0], x02, q0, two_x0, dk[T2D_TM_MAX_K + 1], gk[T2D_TM_MAX_K + 1];
    tm2d_atan(&x0, &gk[0]);
    if (K >= 1) {
        tm2d_mul(&x0, &x0, &x02);
        x02.c[0] = ddiv_add(x02.c[0], ddiv_one());
        tm2d_inv(&x02, &q0);
        tm2d_scale(&x0, ddiv_from_d(2.0), &two_x0);
        dk[0] = q0;
        gk[1] = dk[0];
    }
    if (K >= 2) {
        tm2d p1, p2;
        tm2d_mul(&two_x0, &dk[0], &p1);
        tm2d_mul(&q0, &p1, &p2);
        tm2d_neg(&p2, &dk[1]);
        tm2d_scale(&dk[1], ddiv_from_d(0.5), &gk[2]);
    }
    for (int k = 2; k < K; k++) {
        tm2d p1, num, p2;
        tm2d_mul(&two_x0, &dk[k - 1], &p1);
        tm2d_add(&p1, &dk[k - 2], &num);
        tm2d_mul(&q0, &num, &p2);
        tm2d_neg(&p2, &dk[k]);
        tm2d_scale(&dk[k], ddiv_inv(ddiv_from_d((double)(k + 1))), &gk[k + 1]);
    }
    t2d_tm_compose_1d(X, gk, out, K);
}

static inline void t2d_tm_atan2(const t2d_tm *y, const t2d_tm *x, t2d_tm *out, int K) {
    ddiv xr = tm2d_range(&x->c[0]), yr = tm2d_range(&y->c[0]);
    double xlo = ddiv_lo_d(xr), ylo = ddiv_lo_d(yr), yhi = ddiv_hi_d(yr);
    double xabs = ddiv_abs_ub(xr), yabs = ddiv_abs_ub(yr);
    if (xlo > 0.0 && (yabs <= 2.0 * xlo || (ylo <= 0.0 && yhi >= 0.0))) {
        t2d_tm q;
        t2d_tm_div(y, x, &q, K);
        t2d_tm_atan(&q, out, K);
        return;
    }
    if (ylo > 0.0 && (xabs <= 2.0 * ylo || xlo <= 0.0)) {
        t2d_tm q, at;
        t2d_tm_div(x, y, &q, K);
        t2d_tm_atan(&q, &at, K);
        t2d_tm_scale(&at, ddiv_from_d(-1.0), out, K);
        out->c[0].c[0] = ddiv_add(out->c[0].c[0], DDIV_PI_2);
        return;
    }
    if (yhi < 0.0 && (xabs <= 2.0 * (-yhi) || xlo <= 0.0)) {
        t2d_tm q, at;
        t2d_tm_div(x, y, &q, K);
        t2d_tm_atan(&q, &at, K);
        t2d_tm_scale(&at, ddiv_from_d(-1.0), out, K);
        out->c[0].c[0] = ddiv_sub(out->c[0].c[0], DDIV_PI_2);
        return;
    }
    if (xlo > 0.0) {
        t2d_tm q;
        t2d_tm_div(y, x, &q, K);
        t2d_tm_atan(&q, out, K);
        return;
    }
    if (ylo > 0.0) {
        t2d_tm q, at;
        t2d_tm_div(x, y, &q, K);
        t2d_tm_atan(&q, &at, K);
        t2d_tm_scale(&at, ddiv_from_d(-1.0), out, K);
        out->c[0].c[0] = ddiv_add(out->c[0].c[0], DDIV_PI_2);
        return;
    }
    if (yhi < 0.0) {
        t2d_tm q, at;
        t2d_tm_div(x, y, &q, K);
        t2d_tm_atan(&q, &at, K);
        t2d_tm_scale(&at, ddiv_from_d(-1.0), out, K);
        out->c[0].c[0] = ddiv_sub(out->c[0].c[0], DDIV_PI_2);
        return;
    }
    fprintf(stderr, "FATAL t2d_tm_atan2: box crosses negative x-axis or origin\n");
    abort();
}

static inline void t2d_tm_smoothstep5(const t2d_tm *t, t2d_tm *out, int K) {
    /* Exact shifted 1D composition S_5(t0 + dt) with zero polynomial cancellation!
     * S_5(t) = 126 t^5 - 420 t^6 + 540 t^7 - 315 t^8 + 70 t^9 */
    int P = t->P;
    ddiv t0 = ddiv_make(t->c[0].c[0].hi, t->c[0].c[0].lo, 0.0);
    ddiv a[10] = {
        ddiv_zero(), ddiv_zero(), ddiv_zero(), ddiv_zero(), ddiv_zero(),
        ddiv_from_d(126.0), ddiv_from_d(-420.0), ddiv_from_d(540.0),
        ddiv_from_d(-315.0), ddiv_from_d(70.0)
    };
    for (int j = 0; j < 9; j++) {
        for (int i = 8; i >= j; i--) {
            a[i] = ddiv_add(a[i], ddiv_mul(a[i + 1], t0));
        }
    }
    static const double bin9[10][5] = {
        {1,0,0,0,0}, {1,1,0,0,0}, {1,2,1,0,0}, {1,3,3,1,0}, {1,4,6,4,1},
        {1,5,10,10,5}, {1,6,15,20,15}, {1,7,21,35,35}, {1,8,28,56,70}, {1,9,36,84,126}
    };
    tm2d dt = t->c[0];
    dt.c[0] = ddiv_sub(dt.c[0], t0);
    tm2d gk[T2D_TM_MAX_K + 1];
    for (int k = 0; k <= K; k++) {
        tm2d acc;
        tm2d_const(&acc, ddiv_mul_d(a[9], bin9[9][k]), P);
        for (int j = 8; j >= k; j--) {
            tm2d tmp;
            tm2d_mul(&acc, &dt, &tmp);
            tmp.c[0] = ddiv_add(tmp.c[0], ddiv_mul_d(a[j], bin9[j][k]));
            acc = tmp;
        }
        gk[k] = acc;
    }
    t2d_tm_compose_1d(t, gk, out, K);
}

/* Exact complex-log polar spatial jets (K <= 4) from (xi, r, 1/r, th, cos th, sin th):
 *   ln(r e^{i th} + du + i dv) = (xi + i th) + sum_{k=1}^K ((-1)^{k-1}/k) * w^k
 *   where w = (e^{-i th} / r) * (du + i dv) = (ct*du + st*dv)/r + i*(-st*du + ct*dv)/r.
 * Uses ZERO tm2d_sqrt / tm2d_log / tm2d_inv / tm2d_atan2 calls! */
static inline void t2d_tm_build_polar_jets(const tm2d *xi_tm, const tm2d *r_tm, const tm2d *inv_r,
                                           const tm2d *th_tm, const tm2d *ct, const tm2d *st,
                                           int K,
                                           t2d_tm *txi_out, t2d_tm *tth_out, t2d_tm *tr_out) {
    int P = r_tm->P;
    t2d_tm dxi, dth;
    t2d_tm_zero(&dxi, K, P);
    t2d_tm_zero(&dth, K, P);
    if (K >= 1) {
        t2d_tm wR, wI, pR, pI;
        t2d_tm_zero(&wR, K, P);
        t2d_tm_zero(&wI, K, P);
        tm2d_mul(ct, inv_r, &wR.c[1]);
        tm2d_mul(st, inv_r, &wR.c[2]);
        tm2d_neg(&wR.c[2], &wI.c[1]);
        wI.c[2] = wR.c[1];
        pR = wR; pI = wI;
        for (int k = 1; k <= K; k++) {
            ddiv sc = ddiv_div(ddiv_from_d((k % 2 == 1) ? 1.0 : -1.0), ddiv_from_d((double)k));
            int s0 = t2d_tm_len(k - 1), s1 = t2d_tm_len(k);
            for (int i = s0; i < s1; i++) {
                tm2d_axpy(&dxi.c[i], &pR.c[i], sc);
                tm2d_axpy(&dth.c[i], &pI.c[i], sc);
            }
            if (k < K) {
                t2d_tm nR, nI, t1, t2;
                t2d_tm_mul(&pR, &wR, &t1, K);
                t2d_tm_mul(&pI, &wI, &t2, K);
                t2d_tm_sub(&t1, &t2, &nR, K);
                t2d_tm_mul(&pR, &wI, &t1, K);
                t2d_tm_mul(&pI, &wR, &t2, K);
                t2d_tm_add(&t1, &t2, &nI, K);
                pR = nR; pI = nI;
            }
        }
    }
    if (txi_out) {
        *txi_out = dxi;
        if (xi_tm) txi_out->c[0] = *xi_tm;
    }
    if (tth_out) {
        *tth_out = dth;
        if (th_tm) tth_out->c[0] = *th_tm;
    }
    if (tr_out) {
        /* r(z0 + dz) = r_tm * exp(dxi) = r_tm * sum_{k=0}^K dxi^k / k! */
        t2d_tm exp_dxi, pw;
        t2d_tm_const_ddiv(&exp_dxi, ddiv_one(), K, P);
        pw = dxi;
        ddiv fact = ddiv_one();
        for (int k = 1; k <= K; k++) {
            fact = ddiv_mul_d(fact, (double)k);
            ddiv invf = ddiv_inv(fact);
            int s0 = t2d_tm_len(k - 1), lenK = t2d_tm_len(K);
            for (int i = s0; i < lenK; i++) tm2d_axpy(&exp_dxi.c[i], &pw.c[i], invf);
            if (k < K) {
                t2d_tm nxt;
                t2d_tm_mul(&pw, &dxi, &nxt, K);
                pw = nxt;
            }
        }
        tr_out->K = K; tr_out->P = P;
        int lenK = t2d_tm_len(K);
        for (int i = 0; i < lenK; i++) tm2d_mul(r_tm, &exp_dxi.c[i], &tr_out->c[i]);
    }
}

static inline void t2d_tm_cheb_seq(const t2d_tm *x, int p, t2d_tm *T, int K) {
    t2d_tm_const_ddiv(&T[0], ddiv_one(), K, x->P);
    if (p >= 1) T[1] = *x;
    t2d_tm two_x;
    t2d_tm_scale(x, ddiv_from_d(2.0), &two_x, K);
    for (int k = 2; k <= p; k++) {
        t2d_tm prod;
        t2d_tm_mul(&two_x, &T[k - 1], &prod, K);
        t2d_tm_sub(&prod, &T[k - 2], &T[k], K);
    }
}

/* Exact PDE residual jet (K=2: F, Fu, Fv, Fuu/2, Fuv, Fvv/2) from h jet (K=4)!
 * Also outputs exact tm2d enclosures of g = 1 + hu^2 + hv^2, K_gauss, A2 = |A|^2! */
static inline void t2d_tm_eval_pde_k2(const t2d_tm *h, ddiv dp,
                                      t2d_tm *F_out,
                                      tm2d *g_out, tm2d *K_out, tm2d *A2_out) {
    int P = h->P;
    t2d_tm hu, hv, huu, huv, hvv;
    t2d_tm_zero(&hu, 2, P);
    t2d_tm_zero(&hv, 2, P);
    t2d_tm_zero(&huu, 2, P);
    t2d_tm_zero(&huv, 2, P);
    t2d_tm_zero(&hvv, 2, P);

    for (int s = 0; s <= 2; s++) {
        for (int b = 0; b <= s; b++) {
            int a = s - b;
            int dst = t2d_tm_idx(a, b);
            tm2d_scale(&h->c[t2d_tm_idx(a + 1, b)], ddiv_from_d((double)(a + 1)), &hu.c[dst]);
            tm2d_scale(&h->c[t2d_tm_idx(a, b + 1)], ddiv_from_d((double)(b + 1)), &hv.c[dst]);
            tm2d_scale(&h->c[t2d_tm_idx(a + 2, b)], ddiv_from_d((double)((a + 2) * (a + 1))), &huu.c[dst]);
            tm2d_scale(&h->c[t2d_tm_idx(a + 1, b + 1)], ddiv_from_d((double)((a + 1) * (b + 1))), &huv.c[dst]);
            tm2d_scale(&h->c[t2d_tm_idx(a, b + 2)], ddiv_from_d((double)((b + 2) * (b + 1))), &hvv.c[dst]);
        }
    }
    t2d_tm hu2, hv2, g, op_hv2, op_hu2, t1, t2, t3, huhv, num, gm32;
    t2d_tm_mul(&hu, &hu, &hu2, 2);
    t2d_tm_mul(&hv, &hv, &hv2, 2);
    t2d_tm_add(&hu2, &hv2, &g, 2);
    g.c[0].c[0] = ddiv_add(g.c[0].c[0], ddiv_one());

    op_hv2 = hv2; op_hv2.c[0].c[0] = ddiv_add(op_hv2.c[0].c[0], ddiv_one());
    op_hu2 = hu2; op_hu2.c[0].c[0] = ddiv_add(op_hu2.c[0].c[0], ddiv_one());

    t2d_tm_mul(&op_hv2, &huu, &t1, 2);
    t2d_tm_mul(&hu, &hv, &huhv, 2);
    t2d_tm_mul(&huhv, &huv, &t2, 2);
    t2d_tm_scale(&t2, ddiv_from_d(-2.0), &t2, 2);
    t2d_tm_mul(&op_hu2, &hvv, &t3, 2);
    t2d_tm_add(&t1, &t2, &num, 2);
    t2d_tm_add(&num, &t3, &num, 2);

    t2d_tm_pow_const(&g, ddiv_from_d(-1.5), &gm32, 2);
    t2d_tm_mul(&num, &gm32, F_out, 2);

    if (g_out) *g_out = g.c[0];
    if (K_out || A2_out) {
        /* Exact K = (huu*hvv - huv^2) / g^2 and |A|^2 = (2H)^2 - 2*K */
        tm2d p1, p2, det, g2, ig2, Kg;
        tm2d_mul(&huu.c[0], &hvv.c[0], &p1);
        tm2d_mul(&huv.c[0], &huv.c[0], &p2);
        tm2d_sub(&p1, &p2, &det);
        tm2d_mul(&g.c[0], &g.c[0], &g2);
        tm2d_inv(&g2, &ig2);
        tm2d_mul(&det, &ig2, &Kg);
        if (K_out) *K_out = Kg;
        if (A2_out) {
            tm2d H2sq, twoK;
            tm2d_mul(&F_out->c[0], &F_out->c[0], &H2sq);
            tm2d_scale(&Kg, ddiv_from_d(2.0), &twoK);
            tm2d_sub(&H2sq, &twoK, A2_out);
        }
    }
    F_out->c[0].c[0] = ddiv_sub(F_out->c[0].c[0], dp);
}

#endif /* S20V2_T2D_TM_H */
