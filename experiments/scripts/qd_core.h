/*
 * qd_core.h — Self-contained C99 Quad-Double (212-bit, ~63.8 decimal digits)
 * arithmetic, 63-digit elementary functions, 2D truncated Taylor automatic
 * differentiation (Taylor2D up to total degree 7), and multi-threaded
 * Householder QR least-squares solver.
 *
 * Uses exact IEEE-754 FMA error-free transformations (Hida-Li-Bailey libqd).
 * Compile with: -O3 -ffp-contract=off -lpthread -lm
 */
#ifndef QD_CORE_H
#define QD_CORE_H

#include <math.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>

typedef struct { double x[4]; } qd;

static inline double two_sum(double a, double b, double *err) {
    double s = a + b;
    double bb = s - a;
    *err = (a - (s - bb)) + (b - bb);
    return s;
}

static inline double quick_two_sum(double a, double b, double *err) {
    double s = a + b;
    *err = b - (s - a);
    return s;
}

static inline double two_prod(double a, double b, double *err) {
    double p = a * b;
    *err = fma(a, b, -p);
    return p;
}

static inline void three_sum(double *a, double *b, double *c) {
    double t1, t2, t3;
    t1 = two_sum(*a, *b, &t2);
    *a = two_sum(*c, t1, &t3);
    *b = two_sum(t2, t3, c);
}

static inline void three_sum2(double *a, double *b, double *c) {
    double t1, t2, t3;
    t1 = two_sum(*a, *b, &t2);
    *a = two_sum(*c, t1, &t3);
    *b = t2 + t3;
}

static inline void renorm5(double *c0, double *c1, double *c2, double *c3, double *c4) {
    double s0, s1, s2 = 0.0, s3 = 0.0;
    s0 = quick_two_sum(*c3, *c4, c4);
    s0 = quick_two_sum(*c2, s0, c3);
    s0 = quick_two_sum(*c1, s0, c2);
    *c0 = quick_two_sum(*c0, s0, c1);
    s0 = *c0; s1 = *c1;
    if (s1 != 0.0) {
        s1 = quick_two_sum(s1, *c2, &s2);
        if (s2 != 0.0) {
            s2 = quick_two_sum(s2, *c3, &s3);
            if (s3 != 0.0) s3 += *c4;
            else s2 += *c4;
        } else {
            s1 = quick_two_sum(s1, *c3, &s2);
            if (s2 != 0.0) s2 = quick_two_sum(s2, *c4, &s3);
            else s1 = quick_two_sum(s1, *c4, &s2);
        }
    } else {
        s0 = quick_two_sum(s0, *c2, &s1);
        if (s1 != 0.0) {
            s1 = quick_two_sum(s1, *c3, &s2);
            if (s2 != 0.0) s2 = quick_two_sum(s2, *c4, &s3);
            else s1 = quick_two_sum(s1, *c4, &s2);
        } else {
            s0 = quick_two_sum(s0, *c3, &s1);
            if (s1 != 0.0) s1 = quick_two_sum(s1, *c4, &s2);
            else s0 = quick_two_sum(s0, *c4, &s1);
        }
    }
    *c0 = s0; *c1 = s1; *c2 = s2; *c3 = s3;
}

static inline qd qd_make(double a, double b, double c, double d) {
    double e = 0.0;
    renorm5(&a, &b, &c, &d, &e);
    qd r = {{a, b, c, d}};
    return r;
}

static inline qd qd_from_d(double a) { qd r = {{a, 0.0, 0.0, 0.0}}; return r; }
static inline qd qd_zero(void) { qd r = {{0.0, 0.0, 0.0, 0.0}}; return r; }
static inline qd qd_one(void) { qd r = {{1.0, 0.0, 0.0, 0.0}}; return r; }
static inline qd qd_neg(qd a) { qd r = {{-a.x[0], -a.x[1], -a.x[2], -a.x[3]}}; return r; }
static inline qd qd_abs(qd a) { return (a.x[0] < 0.0) ? qd_neg(a) : a; }

static inline qd qd_add(qd a, qd b) {
    double s0, s1, s2, s3;
    double t0, t1, t2, t3;
    s0 = two_sum(a.x[0], b.x[0], &t0);
    s1 = two_sum(a.x[1], b.x[1], &t1);
    s2 = two_sum(a.x[2], b.x[2], &t2);
    s3 = two_sum(a.x[3], b.x[3], &t3);
    s1 = two_sum(s1, t0, &t0);
    three_sum(&s2, &t0, &t1);
    three_sum2(&s3, &t0, &t2);
    t0 = t0 + t1 + t3;
    renorm5(&s0, &s1, &s2, &s3, &t0);
    qd r = {{s0, s1, s2, s3}};
    return r;
}

static inline qd qd_sub(qd a, qd b) { return qd_add(a, qd_neg(b)); }

static inline qd qd_mul_d(qd a, double b) {
    double p0, p1, p2, p3, q0, q1, q2;
    double s0, s1, s2, s3, s4;
    p0 = two_prod(a.x[0], b, &q0);
    p1 = two_prod(a.x[1], b, &q1);
    p2 = two_prod(a.x[2], b, &q2);
    p3 = a.x[3] * b;
    s0 = p0;
    s1 = two_sum(q0, p1, &s2);
    three_sum(&s2, &q1, &p2);
    three_sum2(&q1, &q2, &p3);
    s3 = q1;
    s4 = q2 + p2;
    renorm5(&s0, &s1, &s2, &s3, &s4);
    qd r = {{s0, s1, s2, s3}};
    return r;
}

static inline qd qd_mul(qd a, qd b) {
    double p0, p1, p2, p3, p4, p5;
    double q0, q1, q2, q3, q4, q5;
    double p6, p7, p8, p9, q6, q7, q8, q9;
    double t0, t1, s0, s1, s2;

    p0 = two_prod(a.x[0], b.x[0], &q0);
    p1 = two_prod(a.x[0], b.x[1], &q1);
    p2 = two_prod(a.x[1], b.x[0], &q2);
    p3 = two_prod(a.x[0], b.x[2], &q3);
    p4 = two_prod(a.x[1], b.x[1], &q4);
    p5 = two_prod(a.x[2], b.x[0], &q5);

    three_sum(&p1, &p2, &q0);
    three_sum(&p2, &q1, &q2);
    three_sum(&p3, &p4, &p5);
    s0 = two_sum(p2, p3, &t0);
    s1 = two_sum(q1, p4, &t1);
    s2 = q2 + p5;
    s1 = two_sum(s1, t0, &t0);
    s2 += (t0 + t1);

    p6 = two_prod(a.x[0], b.x[3], &q6);
    p7 = two_prod(a.x[1], b.x[2], &q7);
    p8 = two_prod(a.x[2], b.x[1], &q8);
    p9 = two_prod(a.x[3], b.x[0], &q9);

    three_sum(&p6, &p7, &q3);
    three_sum(&p8, &p9, &q4);
    three_sum(&p6, &p8, &q5);
    t0 = p7 + p9 + q3 + q4 + q5 + q6 + q7 + q8 + q9
         + a.x[1] * b.x[3] + a.x[2] * b.x[2] + a.x[3] * b.x[1];
    s1 = two_sum(s1, p6, &t1);
    s2 += (t0 + t1);
    renorm5(&p0, &p1, &s0, &s1, &s2);
    qd r = {{p0, p1, s0, s1}};
    return r;
}

static inline qd qd_sqr(qd a) { return qd_mul(a, a); }

static inline qd qd_div(qd a, qd b) {
    double q0 = a.x[0] / b.x[0];
    qd r = qd_sub(a, qd_mul_d(b, q0));
    double q1 = r.x[0] / b.x[0];
    r = qd_sub(r, qd_mul_d(b, q1));
    double q2 = r.x[0] / b.x[0];
    r = qd_sub(r, qd_mul_d(b, q2));
    double q3 = r.x[0] / b.x[0];
    r = qd_sub(r, qd_mul_d(b, q3));
    double q4 = r.x[0] / b.x[0];
    renorm5(&q0, &q1, &q2, &q3, &q4);
    qd out = {{q0, q1, q2, q3}};
    return out;
}

static inline qd qd_inv(qd b) { return qd_div(qd_one(), b); }

static inline qd qd_ldexp(qd a, int k) {
    qd r = {{ldexp(a.x[0], k), ldexp(a.x[1], k), ldexp(a.x[2], k), ldexp(a.x[3], k)}};
    return r;
}

static inline qd qd_sqrt(qd a) {
    if (a.x[0] <= 0.0) return qd_zero();
    qd x = qd_from_d(1.0 / sqrt(a.x[0]));
    qd half = qd_from_d(0.5);
    qd one = qd_one();
    for (int i = 0; i < 3; i++) {
        qd diff = qd_sub(one, qd_mul(a, qd_sqr(x)));
        x = qd_add(x, qd_mul(qd_mul(x, half), diff));
    }
    return qd_mul(a, x);
}

/* Exact 64-digit constants (pi, pi/2, ln(2)) */
static inline qd qd_pi(void) {
    /* Verified against mpmath.pi to 212 bits */
    static const qd PI = {{
        3.141592653589793115997963468544185161590576171875e+00,
        1.22464679914735320717376402945839660462569212467758e-16,
       -2.9947698097183396660394058504691032639738327613808e-33,
        1.1124542208633652815715060643018725093165018873207e-49
    }};
    return PI;
}

static inline qd qd_ln2(void) {
    /* Verified against mpmath.log(2) to 212 bits */
    static const qd LN2 = {{
        6.93147180559945286226763982995180413126945495605469e-01,
        2.31904681384629955841777130972235962721912924570549e-17,
        5.7077084384162120661719400729098002849281910939006e-34,
       -3.5824322106018114231072227490334517545276640223007e-50
    }};
    return LN2;
}

static inline qd qd_exp(qd x) {
    qd ln2 = qd_ln2();
    double kd = floor(x.x[0] / ln2.x[0] + 0.5);
    int k = (int)kd;
    qd r = qd_sub(x, qd_mul_d(ln2, kd));
    /* Scale down by 2^9 = 512 so |s| <= 6.8e-4 => 22 Taylor terms give < 1e-69 */
    qd s = qd_ldexp(r, -9);
    qd sum = qd_one();
    qd term = qd_one();
    for (int n = 1; n <= 24; n++) {
        term = qd_div(qd_mul(term, s), qd_from_d((double)n));
        sum = qd_add(sum, term);
        if (fabs(term.x[0]) < 1e-66) break;
    }
    for (int i = 0; i < 9; i++) sum = qd_sqr(sum);
    return qd_ldexp(sum, k);
}

static inline qd qd_log(qd a) {
    /* 3 Newton iterations: y <- y + (a * exp(-y) - 1) */
    qd y = qd_from_d(log(a.x[0]));
    qd one = qd_one();
    for (int i = 0; i < 3; i++) {
        qd e = qd_exp(qd_neg(y));
        y = qd_add(y, qd_sub(qd_mul(a, e), one));
    }
    return y;
}

static inline void qd_sincos(qd x, qd *s_out, qd *c_out) {
    qd pi2 = qd_ldexp(qd_pi(), -1);
    double kd = floor(x.x[0] / pi2.x[0] + 0.5);
    int q = ((int)kd) & 3;
    qd r = qd_sub(x, qd_mul_d(pi2, kd));
    /* Scale down by 2^9 = 512 so |u| <= 1.54e-3 => 12 even/odd terms give < 1e-68 */
    qd u = qd_ldexp(r, -9);
    qd u2 = qd_sqr(u);
    qd s = u, c = qd_one();
    qd ts = u, tc = qd_one();
    for (int n = 1; n <= 14; n++) {
        tc = qd_div(qd_mul(tc, qd_neg(u2)), qd_from_d((double)(2 * n - 1) * (double)(2 * n)));
        c = qd_add(c, tc);
        ts = qd_div(qd_mul(ts, qd_neg(u2)), qd_from_d((double)(2 * n) * (double)(2 * n + 1)));
        s = qd_add(s, ts);
        if (fabs(tc.x[0]) < 1e-66 && fabs(ts.x[0]) < 1e-66) break;
    }
    for (int i = 0; i < 9; i++) {
        qd ns = qd_ldexp(qd_mul(s, c), 1);
        qd nc = qd_sub(qd_sqr(c), qd_sqr(s));
        s = ns; c = nc;
    }
    if (q == 0) { *s_out = s; *c_out = c; }
    else if (q == 1) { *s_out = c; *c_out = qd_neg(s); }
    else if (q == 2) { *s_out = qd_neg(s); *c_out = qd_neg(c); }
    else { *s_out = qd_neg(c); *c_out = s; }
}

static inline qd qd_atan2(qd y, qd x) {
    qd r = qd_sqrt(qd_add(qd_sqr(x), qd_sqr(y)));
    qd inv_r = qd_inv(r);
    qd ux = qd_mul(x, inv_r);
    qd uy = qd_mul(y, inv_r);
    qd th = qd_from_d(atan2(y.x[0], x.x[0]));
    for (int i = 0; i < 3; i++) {
        qd st, ct;
        qd_sincos(th, &st, &ct);
        /* sin(th_true - th) = uy*ct - ux*st */
        qd d = qd_sub(qd_mul(uy, ct), qd_mul(ux, st));
        th = qd_add(th, d);
    }
    return th;
}

static inline qd qd_pow(qd a, qd b) {
    if (a.x[0] <= 0.0) return qd_zero();
    return qd_exp(qd_mul(b, qd_log(a)));
}

/* ============================================================================
 * 2D Truncated Taylor Auto-Diff (Taylor2D) up to total degree K <= 7
 * Stores power-series coefficients f(u0+du, v0+dv) = sum_{a+b<=K} c[a,b] du^a dv^b.
 * Index of (a, b) with s = a + b: idx(a, b) = s*(s+1)/2 + b.
 * Total coefficients: (K+1)*(K+2)/2 (K=2 -> 6, K=4 -> 15, K=6 -> 28, K=7 -> 36).
 * ============================================================================ */
#define T2D_MAX_K 7
#define T2D_MAX_N 36

static inline int t2d_idx(int a, int b) { int s = a + b; return (s * (s + 1)) / 2 + b; }
static inline int t2d_len(int K) { return ((K + 1) * (K + 2)) / 2; }

typedef struct { qd c[T2D_MAX_N]; } t2d;

static inline void t2d_zero(t2d *out, int K) {
    int n = t2d_len(K);
    for (int i = 0; i < n; i++) out->c[i] = qd_zero();
}

static inline void t2d_const(t2d *out, qd val, int K) {
    t2d_zero(out, K);
    out->c[0] = val;
}

static inline void t2d_add(const t2d *a, const t2d *b, t2d *out, int K) {
    int n = t2d_len(K);
    for (int i = 0; i < n; i++) out->c[i] = qd_add(a->c[i], b->c[i]);
}

static inline void t2d_sub(const t2d *a, const t2d *b, t2d *out, int K) {
    int n = t2d_len(K);
    for (int i = 0; i < n; i++) out->c[i] = qd_sub(a->c[i], b->c[i]);
}

static inline void t2d_scale(const t2d *a, qd s, t2d *out, int K) {
    int n = t2d_len(K);
    for (int i = 0; i < n; i++) out->c[i] = qd_mul(a->c[i], s);
}

static inline void t2d_axpy(t2d *acc, const t2d *a, qd s, int K) {
    int n = t2d_len(K);
    for (int i = 0; i < n; i++) acc->c[i] = qd_add(acc->c[i], qd_mul(a->c[i], s));
}

static inline void t2d_mul(const t2d *a, const t2d *b, t2d *out, int K) {
    t2d tmp;
    t2d_zero(&tmp, K);
    for (int s1 = 0; s1 <= K; s1++) {
        for (int b1 = 0; b1 <= s1; b1++) {
            int a1 = s1 - b1;
            qd va = a->c[t2d_idx(a1, b1)];
            if (va.x[0] == 0.0) continue;
            for (int s2 = 0; s1 + s2 <= K; s2++) {
                for (int b2 = 0; b2 <= s2; b2++) {
                    int a2 = s2 - b2;
                    qd vb = b->c[t2d_idx(a2, b2)];
                    if (vb.x[0] == 0.0) continue;
                    int idx = t2d_idx(a1 + a2, b1 + b2);
                    tmp.c[idx] = qd_add(tmp.c[idx], qd_mul(va, vb));
                }
            }
        }
    }
    int n = t2d_len(K);
    for (int i = 0; i < n; i++) out->c[i] = tmp.c[i];
}

/* Exact order-by-order inversion out = 1 / a in Taylor2D */
static inline void t2d_inv(const t2d *a, t2d *out, int K) {
    t2d r;
    t2d_zero(&r, K);
    qd inv0 = qd_inv(a->c[0]);
    r.c[0] = inv0;
    for (int s = 1; s <= K; s++) {
        for (int b = 0; b <= s; b++) {
            int al = s - b;
            qd sum = qd_zero();
            for (int s2 = 1; s2 <= s; s2++) {
                for (int b2 = 0; b2 <= s2; b2++) {
                    int a2 = s2 - b2;
                    if (a2 <= al && b2 <= b) {
                        sum = qd_add(sum, qd_mul(a->c[t2d_idx(a2, b2)], r.c[t2d_idx(al - a2, b - b2)]));
                    }
                }
            }
            r.c[t2d_idx(al, b)] = qd_mul(qd_neg(sum), inv0);
        }
    }
    int n = t2d_len(K);
    for (int i = 0; i < n; i++) out->c[i] = r.c[i];
}

static inline void t2d_div(const t2d *a, const t2d *b, t2d *out, int K) {
    t2d bi;
    t2d_inv(b, &bi, K);
    t2d_mul(a, &bi, out, K);
}

/* Exact order-by-order square root out = sqrt(a) in Taylor2D */
static inline void t2d_sqrt(const t2d *a, t2d *out, int K) {
    t2d r;
    t2d_zero(&r, K);
    qd r0 = qd_sqrt(a->c[0]);
    qd inv2r0 = qd_inv(qd_ldexp(r0, 1));
    r.c[0] = r0;
    for (int s = 1; s <= K; s++) {
        for (int b = 0; b <= s; b++) {
            int al = s - b;
            qd sum = a->c[t2d_idx(al, b)];
            for (int s1 = 1; s1 < s; s1++) {
                for (int b1 = 0; b1 <= s1; b1++) {
                    int a1 = s1 - b1;
                    if (a1 <= al && b1 <= b) {
                        sum = qd_sub(sum, qd_mul(r.c[t2d_idx(a1, b1)], r.c[t2d_idx(al - a1, b - b1)]));
                    }
                }
            }
            r.c[t2d_idx(al, b)] = qd_mul(sum, inv2r0);
        }
    }
    int n = t2d_len(K);
    for (int i = 0; i < n; i++) out->c[i] = r.c[i];
}

/* Compose F(g) = F(g0) + sum_{m=1}^K (F^{(m)}(g0)/m!) * (g - g0)^m (exact for any analytic F!) */
static inline void t2d_compose_poly(const t2d *g, const qd *f_deriv_over_fact, t2d *out, int K) {
    t2d dg = *g;
    dg.c[0] = qd_zero();
    t2d_const(out, f_deriv_over_fact[0], K);
    if (K == 0) return;
    t2d pw = dg;
    t2d_axpy(out, &pw, f_deriv_over_fact[1], K);
    for (int m = 2; m <= K; m++) {
        t2d_mul(&pw, &dg, &pw, K);
        t2d_axpy(out, &pw, f_deriv_over_fact[m], K);
    }
}

static inline void t2d_log(const t2d *g, t2d *out, int K) {
    qd c[T2D_MAX_K + 1];
    qd inv0 = qd_inv(g->c[0]);
    c[0] = qd_log(g->c[0]);
    qd p = inv0;
    for (int m = 1; m <= K; m++) {
        c[m] = qd_div((m % 2 == 1) ? p : qd_neg(p), qd_from_d((double)m));
        p = qd_mul(p, inv0);
    }
    t2d_compose_poly(g, c, out, K);
}

static inline void t2d_pow_const(const t2d *g, qd alpha, t2d *out, int K) {
    qd c[T2D_MAX_K + 1];
    qd g0 = g->c[0];
    qd inv0 = qd_inv(g0);
    c[0] = qd_pow(g0, alpha);
    for (int m = 1; m <= K; m++) {
        c[m] = qd_mul(c[m - 1], qd_mul(qd_div(qd_sub(alpha, qd_from_d((double)(m - 1))), qd_from_d((double)m)), inv0));
    }
    t2d_compose_poly(g, c, out, K);
}

static inline void t2d_sincos(const t2d *g, t2d *s_out, t2d *c_out, int K) {
    qd s0, c0;
    qd_sincos(g->c[0], &s0, &c0);
    qd cs[T2D_MAX_K + 1], cc[T2D_MAX_K + 1];
    cs[0] = s0; cc[0] = c0;
    qd fact = qd_one();
    for (int m = 1; m <= K; m++) {
        fact = qd_mul(fact, qd_from_d((double)m));
        qd invf = qd_inv(fact);
        int r = m & 3;
        if (r == 1) { cs[m] = qd_mul(c0, invf); cc[m] = qd_mul(qd_neg(s0), invf); }
        else if (r == 2) { cs[m] = qd_mul(qd_neg(s0), invf); cc[m] = qd_mul(qd_neg(c0), invf); }
        else if (r == 3) { cs[m] = qd_mul(qd_neg(c0), invf); cc[m] = qd_mul(s0, invf); }
        else { cs[m] = qd_mul(s0, invf); cc[m] = qd_mul(c0, invf); }
    }
    t2d_compose_poly(g, cs, s_out, K);
    t2d_compose_poly(g, cc, c_out, K);
}

/* Exact atan2(y, x) in Taylor2D via Euler derivative: d(atan2) = (x dy - y dx) / (x^2 + y^2) -> integrate radially,
   or equivalently 3 Taylor-Newton steps: th <- th + (uy*cos(th) - ux*sin(th))! (3 steps -> exact to K <= 7!) */
static inline void t2d_atan2(const t2d *y, const t2d *x, t2d *out, int K) {
    t2d x2, y2, r2, r, ux, uy, th;
    t2d_mul(x, x, &x2, K);
    t2d_mul(y, y, &y2, K);
    t2d_add(&x2, &y2, &r2, K);
    t2d_sqrt(&r2, &r, K);
    t2d_div(x, &r, &ux, K);
    t2d_div(y, &r, &uy, K);
    t2d_const(&th, qd_atan2(y->c[0], x->c[0]), K);
    /* Newton convergence in Taylor2D doubles the exact polynomial order each step: 0 -> 1 -> 3 -> 7! */
    for (int it = 0; it < 4; it++) {
        t2d st, ct, p1, p2, d;
        t2d_sincos(&th, &st, &ct, K);
        t2d_mul(&uy, &ct, &p1, K);
        t2d_mul(&ux, &st, &p2, K);
        t2d_sub(&p1, &p2, &d, K);
        t2d_add(&th, &d, &th, K);
    }
    *out = th;
}

/* ============================================================================
 * Multi-Threaded Quad-Double Householder QR Least-Squares Solver
 * Solves min ||A x - b||_2, A is m x n (column-major!).
 * ============================================================================ */
typedef struct {
    int m, k, j_start, j_end;
    const qd *v;
    qd beta;
    qd *A;
} qr_task_t;

static void *qr_worker(void *arg) {
    qr_task_t *t = (qr_task_t *)arg;
    int m = t->m, k = t->k;
    const qd *v = t->v;
    qd beta = t->beta;
    for (int j = t->j_start; j < t->j_end; j++) {
        qd *cj = t->A + (size_t)j * m;
        qd dot = qd_zero();
        for (int i = k; i < m; i++) dot = qd_add(dot, qd_mul(v[i], cj[i]));
        qd s = qd_mul(beta, dot);
        for (int i = k; i < m; i++) cj[i] = qd_sub(cj[i], qd_mul(s, v[i]));
    }
    return NULL;
}

static void qd_qr_ls_mt(int m, int n, qd *A, qd *b, qd *x, int n_threads) {
    if (n_threads < 1) n_threads = 1;
    if (n_threads > 16) n_threads = 16;
    pthread_t ths[16];
    qr_task_t tasks[16];

    for (int k = 0; k < n; k++) {
        qd *col = A + (size_t)k * m;
        qd norm2 = qd_zero();
        for (int i = k; i < m; i++) norm2 = qd_add(norm2, qd_sqr(col[i]));
        qd norm = qd_sqrt(norm2);
        if (norm.x[0] == 0.0) continue;
        qd alpha = (col[k].x[0] >= 0.0) ? qd_neg(norm) : norm;
        col[k] = qd_sub(col[k], alpha);
        qd vnorm2 = qd_zero();
        for (int i = k; i < m; i++) vnorm2 = qd_add(vnorm2, qd_sqr(col[i]));
        qd beta = qd_div(qd_from_d(2.0), vnorm2);

        int rem = n - (k + 1);
        if (rem >= 16 && n_threads > 1) {
            int nt = (rem < n_threads) ? rem : n_threads;
            int chunk = (rem + nt - 1) / nt;
            int active = 0;
            for (int t = 0; t < nt; t++) {
                int js = k + 1 + t * chunk;
                int je = js + chunk;
                if (js >= n) break;
                if (je > n) je = n;
                tasks[active] = (qr_task_t){m, k, js, je, col, beta, A};
                pthread_create(&ths[active], NULL, qr_worker, &tasks[active]);
                active++;
            }
            for (int t = 0; t < active; t++) pthread_join(ths[t], NULL);
        } else {
            qr_task_t one = {m, k, k + 1, n, col, beta, A};
            qr_worker(&one);
        }
        /* Apply to b */
        qd dotb = qd_zero();
        for (int i = k; i < m; i++) dotb = qd_add(dotb, qd_mul(col[i], b[i]));
        qd sb = qd_mul(beta, dotb);
        for (int i = k; i < m; i++) b[i] = qd_sub(b[i], qd_mul(sb, col[i]));

        col[k] = alpha;
    }
    for (int k = n - 1; k >= 0; k--) {
        qd sum = b[k];
        for (int j = k + 1; j < n; j++) sum = qd_sub(sum, qd_mul(A[(size_t)j * m + k], x[j]));
        x[k] = qd_div(sum, A[(size_t)k * m + k]);
    }
}

#endif /* QD_CORE_H */
