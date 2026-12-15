/*
 * k4_series_qd.h — Blazing-fast 64-digit C99 Quad-Double automated arbitrary-order
 * local K4 nonlinear CMC + Plateau asymptotic corner series engine.
 *
 * Represents exact 6-sector local expansions:
 *   w_f(r, th) = sum c * r^{na + nb*nu2} * (ln r)^p * th^q * {cos/sin}((ma + mb*nu2) th)
 * Automatically computes ALL nonlinear interior particular solutions, ALL nonlinear 3D
 * triple-curve incidence & 120-deg Plateau angle boundary terms, and ALL resonant
 * Mellin Jordan-block logarithmic terms Re/Im(z^nu (ln z)^p) through arbitrary nu_max!
 */
#ifndef K4_SERIES_QD_H
#define K4_SERIES_QD_H

#include "qd_core.h"
#include <stdint.h>
#include <stdio.h>

/* Exact K4 constants computed once in 64-digit qd */
typedef struct {
    qd th0;     /* arccos(-1/3) */
    qd nu2;     /* pi / th0 */
    double nu2_f;
    qd rays[4][3];
    qd b_v[6][3], w_v[6][3], n_v[6][3];
    qd tau[6][4][3];
    int sigma[6][4];
    int ray_inc[4][3];
    int s_i[6], s_j[6];
} k4_geom_t;

static inline qd qd_vec3_dot(const qd a[3], const qd b[3]) {
    return qd_add(qd_add(qd_mul(a[0], b[0]), qd_mul(a[1], b[1])), qd_mul(a[2], b[2]));
}

static inline void qd_vec3_cross(const qd a[3], const qd b[3], qd out[3]) {
    out[0] = qd_sub(qd_mul(a[1], b[2]), qd_mul(a[2], b[1]));
    out[1] = qd_sub(qd_mul(a[2], b[0]), qd_mul(a[0], b[2]));
    out[2] = qd_sub(qd_mul(a[0], b[1]), qd_mul(a[1], b[0]));
}

static inline void qd_vec3_unit(qd v[3]) {
    qd inv = qd_inv(qd_sqrt(qd_vec3_dot(v, v)));
    v[0] = qd_mul(v[0], inv); v[1] = qd_mul(v[1], inv); v[2] = qd_mul(v[2], inv);
}

static void k4_geom_init(k4_geom_t *g) {
    memset(g, 0, sizeof(*g));
    /* th0 = arccos(-1/3) = atan2(sqrt(8)/3, -1/3) = atan2(2*sqrt(2), -1) */
    qd s8 = qd_sqrt(qd_from_d(8.0));
    g->th0 = qd_atan2(s8, qd_from_d(-1.0));
    g->nu2 = qd_div(qd_pi(), g->th0);
    g->nu2_f = g->nu2.x[0];

    qd inv_s3 = qd_inv(qd_sqrt(qd_from_d(3.0)));
    qd s_half = qd_sqrt(qd_div(qd_from_d(2.0), qd_from_d(3.0)));
    qd c_half = inv_s3;
    const int r_sgn[4][3] = {{1,1,1}, {1,-1,-1}, {-1,-1,1}, {-1,1,-1}};
    for (int k = 0; k < 4; k++)
        for (int m = 0; m < 3; m++)
            g->rays[k][m] = qd_mul_d(inv_s3, (double)r_sgn[k][m]);

    const int sec[6][2] = {{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
    int inc_cnt[4] = {0,0,0,0};
    for (int f = 0; f < 6; f++) {
        int i = sec[f][0], j = sec[f][1];
        g->s_i[f] = i; g->s_j[f] = j;
        for (int m = 0; m < 3; m++) {
            g->b_v[f][m] = qd_add(g->rays[i][m], g->rays[j][m]);
            g->w_v[f][m] = qd_sub(g->rays[j][m], g->rays[i][m]);
        }
        qd_vec3_unit(g->b_v[f]);
        qd_vec3_unit(g->w_v[f]);
        qd_vec3_cross(g->b_v[f], g->w_v[f], g->n_v[f]);
        qd_vec3_unit(g->n_v[f]);

        int ks[2] = {i, j};
        double ws[2] = {1.0, -1.0};
        for (int s = 0; s < 2; s++) {
            int k = ks[s];
            qd tk[3], cr[3];
            for (int m = 0; m < 3; m++)
                tk[m] = qd_add(qd_mul(s_half, g->b_v[f][m]), qd_mul(qd_mul_d(c_half, ws[s]), g->w_v[f][m]));
            qd_vec3_cross(g->rays[k], tk, cr);
            int sig = (qd_vec3_dot(cr, g->n_v[f]).x[0] > 0.0) ? 1 : -1;
            for (int m = 0; m < 3; m++) g->tau[f][k][m] = tk[m];
            g->sigma[f][k] = sig;
            g->ray_inc[k][inc_cnt[k]++] = f;
        }
    }
}

/* ============================================================================
 * 12x12 64-digit One-Sided Jacobi SVD: M = U * diag(S) * V^T
 * ============================================================================ */
static void svd12_qd(const qd M[12][12], qd U[12][12], qd S[12], qd V[12][12]) {
    for (int i = 0; i < 12; i++)
        for (int j = 0; j < 12; j++) {
            U[i][j] = M[i][j];
            V[i][j] = (i == j) ? qd_one() : qd_zero();
        }
    for (int sw = 0; sw < 14; sw++) {
        int changed = 0;
        for (int p = 0; p < 12; p++) {
            for (int q = p + 1; q < 12; q++) {
                qd a = qd_zero(), b = qd_zero(), c = qd_zero();
                for (int i = 0; i < 12; i++) {
                    a = qd_add(a, qd_sqr(U[i][p]));
                    b = qd_add(b, qd_sqr(U[i][q]));
                    c = qd_add(c, qd_mul(U[i][p], U[i][q]));
                }
                double scale = sqrt(a.x[0] * b.x[0]);
                if (scale == 0.0 || fabs(c.x[0]) <= 1e-62 * scale) continue;
                changed = 1;
                qd tau = qd_div(qd_sub(b, a), qd_ldexp(c, 1));
                qd root = qd_sqrt(qd_add(qd_one(), qd_sqr(tau)));
                qd t = (tau.x[0] >= 0.0) ? qd_inv(qd_add(tau, root)) : qd_neg(qd_inv(qd_sub(root, tau)));
                qd cs = qd_inv(qd_sqrt(qd_add(qd_one(), qd_sqr(t))));
                qd sn = qd_mul(t, cs);
                for (int i = 0; i < 12; i++) {
                    qd up = U[i][p], uq = U[i][q];
                    U[i][p] = qd_sub(qd_mul(cs, up), qd_mul(sn, uq));
                    U[i][q] = qd_add(qd_mul(sn, up), qd_mul(cs, uq));
                    qd vp = V[i][p], vq = V[i][q];
                    V[i][p] = qd_sub(qd_mul(cs, vp), qd_mul(sn, vq));
                    V[i][q] = qd_add(qd_mul(sn, vp), qd_mul(cs, vq));
                }
            }
        }
        if (!changed) break;
    }
    for (int j = 0; j < 12; j++) {
        qd n2 = qd_zero();
        for (int i = 0; i < 12; i++) n2 = qd_add(n2, qd_sqr(U[i][j]));
        S[j] = qd_sqrt(n2);
    }
    /* Sort descending by S[j] */
    for (int i = 0; i < 12; i++) {
        int best = i;
        for (int j = i + 1; j < 12; j++)
            if (S[j].x[0] > S[best].x[0]) best = j;
        if (best != i) {
            qd ts = S[i]; S[i] = S[best]; S[best] = ts;
            for (int r = 0; r < 12; r++) {
                qd tu = U[r][i]; U[r][i] = U[r][best]; U[r][best] = tu;
                qd tv = V[r][i]; V[r][i] = V[r][best]; V[r][best] = tv;
            }
        }
    }
    int rank = 0;
    for (int j = 0; j < 12; j++) {
        if (S[j].x[0] > 1e-40) {
            qd invs = qd_inv(S[j]);
            for (int i = 0; i < 12; i++) U[i][j] = qd_mul(U[i][j], invs);
            rank++;
        }
    }
    /* Complete orthonormal columns of U for nullspace via modified Gram-Schmidt (2 passes!) */
    for (int j = rank; j < 12; j++) {
        int best_e = 0;
        double best_n = -1.0;
        qd best_v[12];
        for (int e = 0; e < 12; e++) {
            qd v[12];
            for (int i = 0; i < 12; i++) v[i] = (i == e) ? qd_one() : qd_zero();
            for (int pass = 0; pass < 2; pass++) {
                for (int k = 0; k < j; k++) {
                    qd d = qd_zero();
                    for (int i = 0; i < 12; i++) d = qd_add(d, qd_mul(U[i][k], v[i]));
                    for (int i = 0; i < 12; i++) v[i] = qd_sub(v[i], qd_mul(d, U[i][k]));
                }
            }
            qd n2 = qd_zero();
            for (int i = 0; i < 12; i++) n2 = qd_add(n2, qd_sqr(v[i]));
            if (n2.x[0] > best_n) {
                best_n = n2.x[0];
                best_e = e;
                memcpy(best_v, v, sizeof(v));
            }
        }
        (void)best_e;
        qd n2 = qd_zero();
        for (int i = 0; i < 12; i++) n2 = qd_add(n2, qd_sqr(best_v[i]));
        qd invn = qd_inv(qd_sqrt(n2));
        for (int i = 0; i < 12; i++) U[i][j] = qd_mul(best_v[i], invn);
    }
}

/* Exact 12x12 linear solve (Gaussian elimination with partial pivoting) */
static void lu_solve_small(int n, qd A_in[12][12], const qd b_in[12], qd x_out[12]) {
    qd A[12][12], b[12];
    for (int i = 0; i < n; i++) {
        b[i] = b_in[i];
        for (int j = 0; j < n; j++) A[i][j] = A_in[i][j];
    }
    for (int k = 0; k < n; k++) {
        int piv = k;
        double mx = fabs(A[k][k].x[0]);
        for (int i = k + 1; i < n; i++) {
            double v = fabs(A[i][k].x[0]);
            if (v > mx) { mx = v; piv = i; }
        }
        if (piv != k) {
            for (int j = k; j < n; j++) { qd t = A[k][j]; A[k][j] = A[piv][j]; A[piv][j] = t; }
            qd tb = b[k]; b[k] = b[piv]; b[piv] = tb;
        }
        qd invp = qd_inv(A[k][k]);
        for (int i = k + 1; i < n; i++) {
            qd f = qd_mul(A[i][k], invp);
            for (int j = k + 1; j < n; j++) A[i][j] = qd_sub(A[i][j], qd_mul(f, A[k][j]));
            b[i] = qd_sub(b[i], qd_mul(f, b[k]));
        }
    }
    for (int i = n - 1; i >= 0; i--) {
        qd s = b[i];
        for (int j = i + 1; j < n; j++) s = qd_sub(s, qd_mul(A[i][j], x_out[j]));
        x_out[i] = qd_div(s, A[i][i]);
    }
}

/* ============================================================================
 * Compact Sorted-Array LogThetaPowerSeries (2D) and RSeries (1D) in C99 qd
 * ============================================================================ */
#define K4_ZERO_TOL 1e-52

typedef struct {
    int16_t na, nb;
    int8_t  p, q;
    int16_t ma, mb;
    int8_t  kind; /* 0 = cos, 1 = sin */
    qd      val;
} ltps_term_t;

typedef struct {
    ltps_term_t *t;
    int n, cap;
} ltps_t;

typedef struct {
    int16_t na, nb;
    int8_t  p;
    qd      val;
} rs_term_t;

typedef struct {
    rs_term_t *t;
    int n, cap;
} rs_t;

static inline void ltps_init(ltps_t *s) { s->t = NULL; s->n = 0; s->cap = 0; }
static inline void ltps_free(ltps_t *s) { free(s->t); s->t = NULL; s->n = s->cap = 0; }
static inline void ltps_reserve(ltps_t *s, int c) {
    if (c > s->cap) {
        int nc = (s->cap == 0) ? 64 : s->cap * 2;
        while (nc < c) nc *= 2;
        s->t = (ltps_term_t *)realloc(s->t, (size_t)nc * sizeof(ltps_term_t));
        s->cap = nc;
    }
}
static inline void ltps_push(ltps_t *s, int16_t na, int16_t nb, int8_t p, int8_t q,
                             int16_t ma, int16_t mb, int8_t kind, qd val) {
    if (fabs(val.x[0]) <= K4_ZERO_TOL) return;
    if (s->n == s->cap) ltps_reserve(s, s->n + 1);
    s->t[s->n++] = (ltps_term_t){na, nb, p, q, ma, mb, kind, val};
}
static inline ltps_t ltps_copy(const ltps_t *a) {
    ltps_t r; ltps_init(&r);
    if (a->n > 0) {
        ltps_reserve(&r, a->n);
        memcpy(r.t, a->t, (size_t)a->n * sizeof(ltps_term_t));
        r.n = a->n;
    }
    return r;
}

static double G_NU2_F = 1.6442677715360021;

static inline double ab_f(int na, int nb) { return (double)na + (double)nb * G_NU2_F; }
static inline qd ab_qd(const k4_geom_t *g, int na, int nb) {
    return qd_add(qd_from_d((double)na), qd_mul_d(g->nu2, (double)nb));
}

static int ltps_cmp(const void *pa, const void *pb) {
    const ltps_term_t *a = (const ltps_term_t *)pa;
    const ltps_term_t *b = (const ltps_term_t *)pb;
    double va = ab_f(a->na, a->nb), vb = ab_f(b->na, b->nb);
    if (va < vb - 1e-12) return -1;
    if (va > vb + 1e-12) return 1;
    if (a->na != b->na) return (a->na < b->na) ? -1 : 1;
    if (a->nb != b->nb) return (a->nb < b->nb) ? -1 : 1;
    if (a->p != b->p) return (a->p < b->p) ? -1 : 1;
    if (a->q != b->q) return (a->q < b->q) ? -1 : 1;
    if (a->ma != b->ma) return (a->ma < b->ma) ? -1 : 1;
    if (a->mb != b->mb) return (a->mb < b->mb) ? -1 : 1;
    return (int)a->kind - (int)b->kind;
}

static inline int ltps_same_key(const ltps_term_t *a, const ltps_term_t *b) {
    return a->na == b->na && a->nb == b->nb && a->p == b->p && a->q == b->q
        && a->ma == b->ma && a->mb == b->mb && a->kind == b->kind;
}

static void ltps_coalesce(ltps_t *s, double nu_max) {
    if (s->n == 0) return;
    qsort(s->t, (size_t)s->n, sizeof(ltps_term_t), ltps_cmp);
    int w = 0;
    for (int i = 0; i < s->n; i++) {
        if (ab_f(s->t[i].na, s->t[i].nb) > nu_max + 1e-9) continue;
        if (w > 0 && ltps_same_key(&s->t[w - 1], &s->t[i])) {
            s->t[w - 1].val = qd_add(s->t[w - 1].val, s->t[i].val);
        } else {
            if (w > 0 && fabs(s->t[w - 1].val.x[0]) <= K4_ZERO_TOL) w--;
            s->t[w++] = s->t[i];
        }
    }
    if (w > 0 && fabs(s->t[w - 1].val.x[0]) <= K4_ZERO_TOL) w--;
    s->n = w;
}

static ltps_t ltps_add(const ltps_t *a, const ltps_t *b, qd scale, double nu_max) {
    ltps_t r; ltps_init(&r);
    ltps_reserve(&r, a->n + b->n);
    for (int i = 0; i < a->n; i++)
        if (ab_f(a->t[i].na, a->t[i].nb) <= nu_max + 1e-9) r.t[r.n++] = a->t[i];
    for (int i = 0; i < b->n; i++)
        if (ab_f(b->t[i].na, b->t[i].nb) <= nu_max + 1e-9) {
            ltps_term_t tm = b->t[i];
            tm.val = qd_mul(tm.val, scale);
            if (fabs(tm.val.x[0]) > K4_ZERO_TOL) r.t[r.n++] = tm;
        }
    ltps_coalesce(&r, nu_max);
    return r;
}

static inline int norm_freq_c(int16_t *ma, int16_t *mb, int8_t *kind) {
    if (*ma == 0 && *mb == 0) {
        if (*kind == 1) return 0;
        *kind = 0; return 1;
    }
    if (ab_f(*ma, *mb) < 0.0) {
        *ma = -(*ma); *mb = -(*mb);
        return (*kind == 1) ? -1 : 1;
    }
    return 1;
}

static ltps_t ltps_mul(const ltps_t *a, const ltps_t *b, double nu_max) {
    ltps_t r; ltps_init(&r);
    for (int i = 0; i < a->n; i++) {
        const ltps_term_t *ta = &a->t[i];
        double va = ab_f(ta->na, ta->nb);
        for (int j = 0; j < b->n; j++) {
            const ltps_term_t *tb = &b->t[j];
            if (va + ab_f(tb->na, tb->nb) > nu_max + 1e-9) break;
            int16_t na = (int16_t)(ta->na + tb->na), nb = (int16_t)(ta->nb + tb->nb);
            int8_t p = (int8_t)(ta->p + tb->p), q = (int8_t)(ta->q + tb->q);
            qd prod = qd_ldexp(qd_mul(ta->val, tb->val), -1);
            int16_t ms_a = (int16_t)(ta->ma + tb->ma), ms_b = (int16_t)(ta->mb + tb->mb);
            int16_t md_a = (int16_t)(ta->ma - tb->ma), md_b = (int16_t)(ta->mb - tb->mb);
            int16_t ma1, mb1, ma2, mb2;
            int8_t k1, k2; int s1, s2;
            if (ta->kind == 0 && tb->kind == 0) {
                ma1 = md_a; mb1 = md_b; k1 = 0; s1 = 1;
                ma2 = ms_a; mb2 = ms_b; k2 = 0; s2 = 1;
            } else if (ta->kind == 1 && tb->kind == 1) {
                ma1 = md_a; mb1 = md_b; k1 = 0; s1 = 1;
                ma2 = ms_a; mb2 = ms_b; k2 = 0; s2 = -1;
            } else if (ta->kind == 1 && tb->kind == 0) {
                ma1 = ms_a; mb1 = ms_b; k1 = 1; s1 = 1;
                ma2 = md_a; mb2 = md_b; k2 = 1; s2 = 1;
            } else {
                ma1 = ms_a; mb1 = ms_b; k1 = 1; s1 = 1;
                ma2 = md_a; mb2 = md_b; k2 = 1; s2 = -1;
            }
            int cs1 = norm_freq_c(&ma1, &mb1, &k1);
            if (cs1 != 0) ltps_push(&r, na, nb, p, q, ma1, mb1, k1, (s1 * cs1 > 0) ? prod : qd_neg(prod));
            int cs2 = norm_freq_c(&ma2, &mb2, &k2);
            if (cs2 != 0) ltps_push(&r, na, nb, p, q, ma2, mb2, k2, (s2 * cs2 > 0) ? prod : qd_neg(prod));
        }
    }
    ltps_coalesce(&r, nu_max);
    return r;
}

static ltps_t ltps_dr(const k4_geom_t *g, const ltps_t *s, double nu_max) {
    ltps_t r; ltps_init(&r);
    for (int i = 0; i < s->n; i++) {
        const ltps_term_t *t = &s->t[i];
        int16_t n1a = (int16_t)(t->na - 1);
        if (ab_f(n1a, t->nb) > nu_max + 1e-9) continue;
        qd nv = ab_qd(g, t->na, t->nb);
        if (nv.x[0] != 0.0) ltps_push(&r, n1a, t->nb, t->p, t->q, t->ma, t->mb, t->kind, qd_mul(t->val, nv));
        if (t->p > 0) ltps_push(&r, n1a, t->nb, (int8_t)(t->p - 1), t->q, t->ma, t->mb, t->kind, qd_mul_d(t->val, (double)t->p));
    }
    ltps_coalesce(&r, nu_max);
    return r;
}

static ltps_t ltps_dth_over_r(const k4_geom_t *g, const ltps_t *s, double nu_max) {
    ltps_t r; ltps_init(&r);
    for (int i = 0; i < s->n; i++) {
        const ltps_term_t *t = &s->t[i];
        int16_t n1a = (int16_t)(t->na - 1);
        if (ab_f(n1a, t->nb) > nu_max + 1e-9) continue;
        if (t->q > 0) ltps_push(&r, n1a, t->nb, t->p, (int8_t)(t->q - 1), t->ma, t->mb, t->kind, qd_mul_d(t->val, (double)t->q));
        if (t->ma != 0 || t->mb != 0) {
            qd mv = ab_qd(g, t->ma, t->mb);
            if (t->kind == 0) ltps_push(&r, n1a, t->nb, t->p, t->q, t->ma, t->mb, 1, qd_neg(qd_mul(t->val, mv)));
            else ltps_push(&r, n1a, t->nb, t->p, t->q, t->ma, t->mb, 0, qd_mul(t->val, mv));
        }
    }
    ltps_coalesce(&r, nu_max);
    return r;
}

static void ltps_dx_dy(const k4_geom_t *g, const ltps_t *s, double nu_max, ltps_t *sx, ltps_t *sy) {
    ltps_t sr = ltps_dr(g, s, nu_max);
    ltps_t st = ltps_dth_over_r(g, s, nu_max);
    ltps_t cth, sth;
    ltps_init(&cth); ltps_push(&cth, 0, 0, 0, 0, 1, 0, 0, qd_one());
    ltps_init(&sth); ltps_push(&sth, 0, 0, 0, 0, 1, 0, 1, qd_one());
    ltps_t a1 = ltps_mul(&sr, &cth, nu_max), a2 = ltps_mul(&st, &sth, nu_max);
    ltps_t b1 = ltps_mul(&sr, &sth, nu_max), b2 = ltps_mul(&st, &cth, nu_max);
    *sx = ltps_add(&a1, &a2, qd_from_d(-1.0), nu_max);
    *sy = ltps_add(&b1, &b2, qd_one(), nu_max);
    ltps_free(&sr); ltps_free(&st); ltps_free(&cth); ltps_free(&sth);
    ltps_free(&a1); ltps_free(&a2); ltps_free(&b1); ltps_free(&b2);
}

static ltps_t ltps_pow_1_plus_u(const ltps_t *u, qd alpha, double nu_max) {
    ltps_t res; ltps_init(&res);
    ltps_push(&res, 0, 0, 0, 0, 0, 0, 0, qd_one());
    if (u->n == 0) return res;
    double min_u = ab_f(u->t[0].na, u->t[0].nb);
    int max_k = (int)(nu_max / min_u) + 2;
    ltps_t up = ltps_copy(&res);
    qd binom = qd_one();
    for (int k = 1; k <= max_k; k++) {
        binom = qd_div(qd_mul(binom, qd_sub(alpha, qd_from_d((double)(k - 1)))), qd_from_d((double)k));
        ltps_t nxt = ltps_mul(&up, u, nu_max);
        ltps_free(&up); up = nxt;
        if (up.n == 0) break;
        ltps_t nr = ltps_add(&res, &up, binom, nu_max);
        ltps_free(&res); res = nr;
    }
    ltps_free(&up);
    return res;
}

/* 1D RSeries helpers */
static inline void rs_init(rs_t *s) { s->t = NULL; s->n = 0; s->cap = 0; }
static inline void rs_free(rs_t *s) { free(s->t); s->t = NULL; s->n = s->cap = 0; }
static inline void rs_reserve(rs_t *s, int c) {
    if (c > s->cap) {
        int nc = (s->cap == 0) ? 32 : s->cap * 2;
        while (nc < c) nc *= 2;
        s->t = (rs_term_t *)realloc(s->t, (size_t)nc * sizeof(rs_term_t));
        s->cap = nc;
    }
}
static inline void rs_push(rs_t *s, int16_t na, int16_t nb, int8_t p, qd val) {
    if (fabs(val.x[0]) <= K4_ZERO_TOL) return;
    if (s->n == s->cap) rs_reserve(s, s->n + 1);
    s->t[s->n++] = (rs_term_t){na, nb, p, val};
}
static inline rs_t rs_copy(const rs_t *a) {
    rs_t r; rs_init(&r);
    if (a->n > 0) {
        rs_reserve(&r, a->n);
        memcpy(r.t, a->t, (size_t)a->n * sizeof(rs_term_t));
        r.n = a->n;
    }
    return r;
}
static int rs_cmp(const void *pa, const void *pb) {
    const rs_term_t *a = (const rs_term_t *)pa;
    const rs_term_t *b = (const rs_term_t *)pb;
    double va = ab_f(a->na, a->nb), vb = ab_f(b->na, b->nb);
    if (va < vb - 1e-12) return -1;
    if (va > vb + 1e-12) return 1;
    if (a->na != b->na) return (a->na < b->na) ? -1 : 1;
    if (a->nb != b->nb) return (a->nb < b->nb) ? -1 : 1;
    return (int)a->p - (int)b->p;
}
static void rs_coalesce(rs_t *s, double nu_max) {
    if (s->n == 0) return;
    qsort(s->t, (size_t)s->n, sizeof(rs_term_t), rs_cmp);
    int w = 0;
    for (int i = 0; i < s->n; i++) {
        if (ab_f(s->t[i].na, s->t[i].nb) > nu_max + 1e-9) continue;
        if (w > 0 && s->t[w - 1].na == s->t[i].na && s->t[w - 1].nb == s->t[i].nb && s->t[w - 1].p == s->t[i].p) {
            s->t[w - 1].val = qd_add(s->t[w - 1].val, s->t[i].val);
        } else {
            if (w > 0 && fabs(s->t[w - 1].val.x[0]) <= K4_ZERO_TOL) w--;
            s->t[w++] = s->t[i];
        }
    }
    if (w > 0 && fabs(s->t[w - 1].val.x[0]) <= K4_ZERO_TOL) w--;
    s->n = w;
}
static rs_t rs_add(const rs_t *a, const rs_t *b, qd scale, double nu_max) {
    rs_t r; rs_init(&r);
    rs_reserve(&r, a->n + b->n);
    for (int i = 0; i < a->n; i++)
        if (ab_f(a->t[i].na, a->t[i].nb) <= nu_max + 1e-9) r.t[r.n++] = a->t[i];
    for (int i = 0; i < b->n; i++)
        if (ab_f(b->t[i].na, b->t[i].nb) <= nu_max + 1e-9) {
            rs_term_t tm = b->t[i];
            tm.val = qd_mul(tm.val, scale);
            if (fabs(tm.val.x[0]) > K4_ZERO_TOL) r.t[r.n++] = tm;
        }
    rs_coalesce(&r, nu_max);
    return r;
}
static rs_t rs_mul(const rs_t *a, const rs_t *b, double nu_max) {
    rs_t r; rs_init(&r);
    for (int i = 0; i < a->n; i++) {
        double va = ab_f(a->t[i].na, a->t[i].nb);
        for (int j = 0; j < b->n; j++) {
            if (va + ab_f(b->t[j].na, b->t[j].nb) > nu_max + 1e-9) break;
            rs_push(&r, (int16_t)(a->t[i].na + b->t[j].na), (int16_t)(a->t[i].nb + b->t[j].nb),
                    (int8_t)(a->t[i].p + b->t[j].p), qd_mul(a->t[i].val, b->t[j].val));
        }
    }
    rs_coalesce(&r, nu_max);
    return r;
}
static rs_t rs_pow_1_plus_u(const rs_t *u, qd alpha, double nu_max) {
    rs_t res; rs_init(&res);
    rs_push(&res, 0, 0, 0, qd_one());
    if (u->n == 0) return res;
    double min_u = ab_f(u->t[0].na, u->t[0].nb);
    int max_k = (int)(nu_max / min_u) + 2;
    rs_t up = rs_copy(&res);
    qd binom = qd_one();
    for (int k = 1; k <= max_k; k++) {
        binom = qd_div(qd_mul(binom, qd_sub(alpha, qd_from_d((double)(k - 1)))), qd_from_d((double)k));
        rs_t nxt = rs_mul(&up, u, nu_max);
        rs_free(&up); up = nxt;
        if (up.n == 0) break;
        rs_t nr = rs_add(&res, &up, binom, nu_max);
        rs_free(&res); res = nr;
    }
    rs_free(&up);
    return res;
}

static rs_t eval_ltps_at_ray_qd(const k4_geom_t *g, const ltps_t *s, qd th_ray, double nu_max) {
    rs_t r; rs_init(&r);
    for (int i = 0; i < s->n; i++) {
        const ltps_term_t *t = &s->t[i];
        if (ab_f(t->na, t->nb) > nu_max + 1e-9) break;
        qd mv = ab_qd(g, t->ma, t->mb);
        qd sv, cv;
        qd_sincos(qd_mul(mv, th_ray), &sv, &cv);
        qd tv = (t->kind == 0) ? cv : sv;
        for (int q = 0; q < t->q; q++) tv = qd_mul(tv, th_ray);
        rs_push(&r, t->na, t->nb, t->p, qd_mul(t->val, tv));
    }
    rs_coalesce(&r, nu_max);
    return r;
}

/* Exact inverse Laplacian at target_nu = (ta, tb) */
static ltps_t ltps_inv_laplacian_qd(const k4_geom_t *g, const ltps_t *pde_f, int16_t ta, int16_t tb) {
    ltps_t sol; ltps_init(&sol);
    int16_t m2a = (int16_t)(ta - 2);
    /* Collect all terms with na==ta-2, nb==tb, negated (-pde_f) */
    ltps_t rhs; ltps_init(&rhs);
    for (int i = 0; i < pde_f->n; i++) {
        if (pde_f->t[i].na == m2a && pde_f->t[i].nb == tb) {
            ltps_term_t tm = pde_f->t[i];
            tm.val = qd_neg(tm.val);
            ltps_push(&rhs, tm.na, tm.nb, tm.p, tm.q, tm.ma, tm.mb, tm.kind, tm.val);
        }
    }
    if (rhs.n == 0) { ltps_free(&rhs); return sol; }
    qd nu_v = ab_qd(g, ta, tb);
    qd nu2v = qd_sqr(nu_v);

    /* Find distinct (ma, mb) groups */
    int16_t seen_a[256], seen_b[256];
    int n_m = 0;
    for (int i = 0; i < rhs.n; i++) {
        int found = 0;
        for (int j = 0; j < n_m; j++)
            if (seen_a[j] == rhs.t[i].ma && seen_b[j] == rhs.t[i].mb) { found = 1; break; }
        if (!found) { seen_a[n_m] = rhs.t[i].ma; seen_b[n_m] = rhs.t[i].mb; n_m++; }
    }
    for (int mi = 0; mi < n_m; mi++) {
        int16_t ma = seen_a[mi], mb = seen_b[mi];
        qd mv = ab_qd(g, ma, mb);
        qd diff = qd_sub(nu2v, qd_sqr(mv));
        /* Build small dense table rem[p][q][kind], p,q <= 8 */
        qd rem[10][10][2];
        memset(rem, 0, sizeof(rem));
        int max_pq = 0;
        for (int i = 0; i < rhs.n; i++) {
            if (rhs.t[i].ma == ma && rhs.t[i].mb == mb) {
                int p = rhs.t[i].p, q = rhs.t[i].q, k = rhs.t[i].kind;
                rem[p][q][k] = qd_add(rem[p][q][k], rhs.t[i].val);
                if (p + q > max_pq) max_pq = p + q;
            }
        }
        if (fabs(diff.x[0]) > 1e-20) {
            qd invd = qd_inv(diff);
            for (int tot = max_pq; tot >= 0; tot--) {
                for (int p = tot; p >= 0; p--) {
                    int q = tot - p;
                    for (int k = 0; k < 2; k++) {
                        qd rv = rem[p][q][k];
                        if (fabs(rv.x[0]) <= K4_ZERO_TOL) continue;
                        qd c = qd_mul(rv, invd);
                        ltps_push(&sol, ta, tb, (int8_t)p, (int8_t)q, ma, mb, (int8_t)k, c);
                        if (p >= 1) rem[p - 1][q][k] = qd_sub(rem[p - 1][q][k], qd_mul(qd_mul_d(nu_v, 2.0 * p), c));
                        if (p >= 2) rem[p - 2][q][k] = qd_sub(rem[p - 2][q][k], qd_mul_d(c, (double)(p * (p - 1))));
                        if (q >= 1 && (ma != 0 || mb != 0)) {
                            qd term = qd_mul(qd_mul_d(mv, 2.0 * q), c);
                            if (k == 0) rem[p][q - 1][1] = qd_add(rem[p][q - 1][1], term);
                            else rem[p][q - 1][0] = qd_sub(rem[p][q - 1][0], term);
                        }
                        if (q >= 2) rem[p][q - 2][k] = qd_sub(rem[p][q - 2][k], qd_mul_d(c, (double)(q * (q - 1))));
                    }
                }
            }
        } else {
            for (int tot = max_pq; tot >= 0; tot--) {
                for (int q = tot; q >= 0; q--) {
                    int p = tot - q;
                    for (int k = 0; k < 2; k++) {
                        qd rv = rem[p][q][k];
                        if (fabs(rv.x[0]) <= K4_ZERO_TOL) continue;
                        qd c = qd_div(rv, qd_mul_d(nu_v, 2.0 * (p + 1)));
                        ltps_push(&sol, ta, tb, (int8_t)(p + 1), (int8_t)q, ma, mb, (int8_t)k, c);
                        if (p >= 1) rem[p - 1][q][k] = qd_sub(rem[p - 1][q][k], qd_mul_d(c, (double)((p + 1) * p)));
                        if (q >= 1) {
                            qd term = qd_mul(qd_mul_d(mv, 2.0 * q), c);
                            if (k == 0) rem[p + 1][q - 1][1] = qd_add(rem[p + 1][q - 1][1], term);
                            else rem[p + 1][q - 1][0] = qd_sub(rem[p + 1][q - 1][0], term);
                        }
                        if (q >= 2) rem[p + 1][q - 2][k] = qd_sub(rem[p + 1][q - 2][k], qd_mul_d(c, (double)(q * (q - 1))));
                    }
                }
            }
        }
    }
    ltps_free(&rhs);
    ltps_coalesce(&sol, 99.0);
    return sol;
}

static void add_z_nu_lnz_p_qd(ltps_t w_list[6], int16_t na, int16_t nb, int p, const qd c12[12]) {
    static const double binom[8][8] = {
        {1}, {1,1}, {1,2,1}, {1,3,3,1}, {1,4,6,4,1}, {1,5,10,10,5,1},
        {1,6,15,20,15,6,1}, {1,7,21,35,35,21,7,1}
    };
    for (int f = 0; f < 6; f++) {
        qd Af = c12[f], Bf = c12[6 + f];
        if (fabs(Af.x[0]) <= K4_ZERO_TOL && fabs(Bf.x[0]) <= K4_ZERO_TOL) continue;
        for (int j = 0; j <= p; j++) {
            double cb = binom[p][j];
            if (j % 2 == 0) {
                double sj = ((j / 2) % 2 == 0) ? cb : -cb;
                ltps_push(&w_list[f], na, nb, (int8_t)(p - j), (int8_t)j, na, nb, 0, qd_mul_d(Af, sj));
                ltps_push(&w_list[f], na, nb, (int8_t)(p - j), (int8_t)j, na, nb, 1, qd_mul_d(Bf, sj));
            } else {
                double sj = (((j - 1) / 2) % 2 == 0) ? cb : -cb;
                ltps_push(&w_list[f], na, nb, (int8_t)(p - j), (int8_t)j, na, nb, 1, qd_mul_d(Af, -sj));
                ltps_push(&w_list[f], na, nb, (int8_t)(p - j), (int8_t)j, na, nb, 0, qd_mul_d(Bf, sj));
            }
        }
        ltps_coalesce(&w_list[f], 99.0);
    }
}

static void build_M_dM_qd(const k4_geom_t *g, qd nu, qd M[12][12], qd dM[12][12]) {
    memset(M, 0, 144 * sizeof(qd));
    memset(dM, 0, 144 * sizeof(qd));
    qd h = qd_ldexp(g->th0, -1);
    qd s, c;
    qd_sincos(qd_mul(nu, h), &s, &c);
    qd dc = qd_neg(qd_mul(h, s)), ds = qd_mul(h, c);
    int row = 0;
    for (int k = 0; k < 4; k++) {
        for (int idx = 0; idx < 3; idx++) {
            int f = g->ray_inc[k][idx];
            double sig = (double)g->sigma[f][k];
            double sgn = (k == g->s_i[f]) ? -1.0 : 1.0;
            M[row][f] = qd_mul_d(c, sig); M[row][6 + f] = qd_mul_d(s, sig * sgn);
            dM[row][f] = qd_mul_d(dc, sig); dM[row][6 + f] = qd_mul_d(ds, sig * sgn);
        }
        int f0 = g->ray_inc[k][0], f1 = g->ray_inc[k][1], f2 = g->ray_inc[k][2];
        int fs[3] = {f0, f1, f2};
        qd v[3][12], dv[3][12];
        memset(v, 0, sizeof(v)); memset(dv, 0, sizeof(dv));
        for (int t = 0; t < 3; t++) {
            int f = fs[t];
            double sig = (double)g->sigma[f][k];
            double sgn = (k == g->s_i[f]) ? -1.0 : 1.0;
            v[t][f] = qd_mul_d(s, sig); v[t][6 + f] = qd_mul_d(c, -sig * sgn);
            dv[t][f] = qd_mul_d(ds, sig); dv[t][6 + f] = qd_mul_d(dc, -sig * sgn);
        }
        for (int j = 0; j < 12; j++) {
            M[row + 1][j] = qd_sub(v[0][j], v[1][j]);
            M[row + 2][j] = qd_sub(v[1][j], v[2][j]);
            dM[row + 1][j] = qd_sub(dv[0][j], dv[1][j]);
            dM[row + 2][j] = qd_sub(dv[1][j], dv[2][j]);
        }
        row += 3;
    }
}

/* Ray Taylor table up to order MAX_TORD = 14 */
#define MAX_TORD 14
#define MAX_TTAB ((MAX_TORD + 1) * (MAX_TORD + 2) / 2)
typedef struct {
    rs_t tab[MAX_TTAB];
    int has[MAX_TTAB];
    int max_k;
    double min_val_exp;
} ray_table_t;

static inline int rt_idx(int a, int b) { int s = a + b; return s * (s + 1) / 2 + b; }

static void ray_table_free(ray_table_t *rt) {
    for (int i = 0; i < MAX_TTAB; i++) if (rt->has[i]) rs_free(&rt->tab[i]);
}

static void precompute_ray_table_qd(const k4_geom_t *g, const ltps_t *s, qd th_ray,
                                    double min_d, double nu_max, ray_table_t *rt) {
    memset(rt->has, 0, sizeof(rt->has));
    rt->max_k = 0;
    rt->min_val_exp = 0.0;
    if (s->n == 0) return;
    double min_s = ab_f(s->t[0].na, s->t[0].nb);
    int max_ord = (int)((nu_max - min_s) / ((min_d - 1.0 > 0.5) ? (min_d - 1.0) : 0.5)) + 2;
    if (max_ord < 0) max_ord = 0;
    if (max_ord > MAX_TORD) max_ord = MAX_TORD;

    rt->tab[0] = eval_ltps_at_ray_qd(g, s, th_ray, nu_max);
    rt->has[0] = 1;
    if (rt->tab[0].n > 0) {
        double mv = ab_f(rt->tab[0].t[0].na, rt->tab[0].t[0].nb);
        if (mv < rt->min_val_exp) rt->min_val_exp = mv;
    }
    ltps_t cur[MAX_TORD + 1], nxt[MAX_TORD + 1];
    cur[0] = ltps_copy(s);
    int cur_k = 0;
    for (int k = 1; k <= max_ord; k++) {
        double d_cap = nu_max - k * min_d + 0.05;
        if (d_cap < min_s - k - 0.1) break;
        rt->max_k = k;
        for (int a = 0; a <= k; a++) {
            int b = k - a;
            ltps_t dx, dy;
            if (a > 0) {
                ltps_dx_dy(g, &cur[b], d_cap, &dx, &dy);
                ltps_free(&dy);
                qd inva = qd_inv(qd_from_d((double)a));
                for (int q = 0; q < dx.n; q++) dx.t[q].val = qd_mul(dx.t[q].val, inva);
                nxt[b] = dx;
            } else {
                ltps_dx_dy(g, &cur[b - 1], d_cap, &dx, &dy);
                ltps_free(&dx);
                qd invb = qd_inv(qd_from_d((double)b));
                for (int q = 0; q < dy.n; q++) dy.t[q].val = qd_mul(dy.t[q].val, invb);
                nxt[b] = dy;
            }
            if (nxt[b].n > 0) {
                int id = rt_idx(a, b);
                rt->tab[id] = eval_ltps_at_ray_qd(g, &nxt[b], th_ray, d_cap);
                rt->has[id] = 1;
                if (rt->tab[id].n > 0) {
                    double mv = ab_f(rt->tab[id].t[0].na, rt->tab[id].t[0].nb);
                    if (mv < rt->min_val_exp) rt->min_val_exp = mv;
                }
            }
        }
        for (int b = 0; b <= cur_k; b++) ltps_free(&cur[b]);
        for (int b = 0; b <= k; b++) cur[b] = nxt[b];
        cur_k = k;
    }
    for (int b = 0; b <= cur_k; b++) ltps_free(&cur[b]);
}

static rs_t eval_from_ray_table_qd(const ray_table_t *rt, const rs_t *dx, const rs_t *dy, double nu_max) {
    rs_t res = rt->has[0] ? rs_copy(&rt->tab[0]) : (rs_t){NULL, 0, 0};
    if ((dx->n == 0 && dy->n == 0) || rt->max_k == 0) return res;
    double shift_cap = nu_max - ((rt->min_val_exp < 0.0) ? rt->min_val_exp : 0.0) + 1.0;
    rs_t dxp[MAX_TORD + 1], dyp[MAX_TORD + 1];
    rs_init(&dxp[0]); rs_push(&dxp[0], 0, 0, 0, qd_one());
    rs_init(&dyp[0]); rs_push(&dyp[0], 0, 0, 0, qd_one());
    for (int k = 1; k <= rt->max_k; k++) {
        dxp[k] = rs_mul(&dxp[k - 1], dx, shift_cap);
        dyp[k] = rs_mul(&dyp[k - 1], dy, shift_cap);
        for (int a = 0; a <= k; a++) {
            int b = k - a;
            int id = rt_idx(a, b);
            if (!rt->has[id] || rt->tab[id].n == 0) continue;
            rs_t sp = rs_mul(&dxp[a], &dyp[b], shift_cap);
            rs_t tm = rs_mul(&rt->tab[id], &sp, nu_max);
            rs_t nr = rs_add(&res, &tm, qd_one(), nu_max);
            rs_free(&sp); rs_free(&tm); rs_free(&res); res = nr;
        }
    }
    for (int k = 0; k <= rt->max_k; k++) { rs_free(&dxp[k]); rs_free(&dyp[k]); }
    return res;
}

static void compute_pde_series_qd(const k4_geom_t *g, const ltps_t w_list[6], const qd dp6[6],
                                  double nu_cap, ltps_t out[6]) {
    double pde_cap = nu_cap - 2.0;
    double g_cap = pde_cap + 1.0;
    double d1_cap = (nu_cap - 1.0 > g_cap + 0.5) ? (nu_cap - 1.0) : (g_cap + 0.5);
    ltps_t one; ltps_init(&one); ltps_push(&one, 0, 0, 0, 0, 0, 0, 0, qd_one());
    for (int f = 0; f < 6; f++) {
        ltps_t wx, wy, wxx, wxy, dum, wyy;
        ltps_dx_dy(g, &w_list[f], d1_cap, &wx, &wy);
        ltps_dx_dy(g, &wx, pde_cap, &wxx, &wxy);
        ltps_dx_dy(g, &wy, pde_cap, &dum, &wyy); ltps_free(&dum);
        ltps_t wx2 = ltps_mul(&wx, &wx, g_cap);
        ltps_t wy2 = ltps_mul(&wy, &wy, g_cap);
        ltps_t wxwy = ltps_mul(&wx, &wy, g_cap);
        ltps_t g2 = ltps_add(&wx2, &wy2, qd_one(), g_cap);
        ltps_t inv32 = ltps_pow_1_plus_u(&g2, qd_from_d(-1.5), g_cap);
        ltps_t p_wy = ltps_add(&one, &wy2, qd_one(), g_cap);
        ltps_t p_wx = ltps_add(&one, &wx2, qd_one(), g_cap);
        ltps_t t1 = ltps_mul(&p_wy, &wxx, pde_cap);
        ltps_t t2 = ltps_mul(&wxwy, &wxy, pde_cap);
        ltps_t t3 = ltps_mul(&p_wx, &wyy, pde_cap);
        ltps_t n1 = ltps_add(&t1, &t2, qd_from_d(-2.0), pde_cap);
        ltps_t num = ltps_add(&n1, &t3, qd_one(), pde_cap);
        out[f] = ltps_mul(&num, &inv32, pde_cap);
        if (fabs(dp6[f].x[0]) > K4_ZERO_TOL) {
            ltps_t dp_s; ltps_init(&dp_s); ltps_push(&dp_s, 0, 0, 0, 0, 0, 0, 0, dp6[f]);
            ltps_t nh = ltps_add(&out[f], &dp_s, qd_one(), pde_cap);
            ltps_free(&out[f]); ltps_free(&dp_s); out[f] = nh;
        }
        ltps_free(&wx); ltps_free(&wy); ltps_free(&wxx); ltps_free(&wxy); ltps_free(&wyy);
        ltps_free(&wx2); ltps_free(&wy2); ltps_free(&wxwy); ltps_free(&g2); ltps_free(&inv32);
        ltps_free(&p_wy); ltps_free(&p_wx); ltps_free(&t1); ltps_free(&t2); ltps_free(&t3);
        ltps_free(&n1); ltps_free(&num);
    }
    ltps_free(&one);
}

static void compute_bnd_series_qd(const k4_geom_t *g, const ltps_t w_list[6], double nu_cap, rs_t res12[12]) {
    double ang_cap = nu_cap - 1.0;
    double min_d = 2.0;
    for (int f = 0; f < 6; f++)
        if (w_list[f].n > 0) {
            double v = ab_f(w_list[f].t[0].na, w_list[f].t[0].nb);
            if (v < min_d) min_d = v;
        }
    ltps_t wxs[6], wys[6];
    for (int f = 0; f < 6; f++) ltps_dx_dy(g, &w_list[f], ang_cap + 0.1, &wxs[f], &wys[f]);

    qd two3 = qd_div(qd_from_d(2.0), qd_from_d(3.0));
    qd h_th = qd_ldexp(g->th0, -1);

    for (int k = 0; k < 4; k++) {
        ray_table_t wt[3], wxt[3], wyt[3];
        for (int idx = 0; idx < 3; idx++) {
            int f = g->ray_inc[k][idx];
            qd th_r = (k == g->s_i[f]) ? qd_neg(h_th) : h_th;
            precompute_ray_table_qd(g, &w_list[f], th_r, min_d, nu_cap, &wt[idx]);
            precompute_ray_table_qd(g, &wxs[f], th_r, min_d, ang_cap, &wxt[idx]);
            precompute_ray_table_qd(g, &wys[f], th_r, min_d, ang_cap, &wyt[idx]);
        }
        rs_t D_k[3];
        for (int m = 0; m < 3; m++) rs_init(&D_k[m]);
        for (int it = 0; it < 16; it++) {
            rs_t D_new[3];
            for (int m = 0; m < 3; m++) rs_init(&D_new[m]);
            for (int idx = 0; idx < 3; idx++) {
                int f = g->ray_inc[k][idx];
                rs_t dx, dy; rs_init(&dx); rs_init(&dy);
                for (int m = 0; m < 3; m++) {
                    rs_t ndx = rs_add(&dx, &D_k[m], g->b_v[f][m], nu_cap); rs_free(&dx); dx = ndx;
                    rs_t ndy = rs_add(&dy, &D_k[m], g->w_v[f][m], nu_cap); rs_free(&dy); dy = ndy;
                }
                rs_t wf = eval_from_ray_table_qd(&wt[idx], &dx, &dy, nu_cap);
                for (int m = 0; m < 3; m++) {
                    rs_t nd = rs_add(&D_new[m], &wf, qd_mul(two3, g->n_v[f][m]), nu_cap);
                    rs_free(&D_new[m]); D_new[m] = nd;
                }
                rs_free(&dx); rs_free(&dy); rs_free(&wf);
            }
            double max_diff = 0.0;
            for (int m = 0; m < 3; m++) {
                rs_t df = rs_add(&D_new[m], &D_k[m], qd_from_d(-1.0), nu_cap);
                for (int q = 0; q < df.n; q++)
                    if (fabs(df.t[q].val.x[0]) > max_diff) max_diff = fabs(df.t[q].val.x[0]);
                rs_free(&df);
                rs_free(&D_k[m]); D_k[m] = D_new[m];
            }
            if (max_diff < 1e-50) break;
        }
        rs_t inc_rs, V_tot[3];
        rs_init(&inc_rs);
        for (int m = 0; m < 3; m++) rs_init(&V_tot[m]);
        for (int idx = 0; idx < 3; idx++) {
            int f = g->ray_inc[k][idx];
            qd sig = qd_from_d((double)g->sigma[f][k]);
            rs_t dx, dy; rs_init(&dx); rs_init(&dy);
            for (int m = 0; m < 3; m++) {
                rs_t ndx = rs_add(&dx, &D_k[m], g->b_v[f][m], nu_cap); rs_free(&dx); dx = ndx;
                rs_t ndy = rs_add(&dy, &D_k[m], g->w_v[f][m], nu_cap); rs_free(&dy); dy = ndy;
            }
            rs_t wf = eval_from_ray_table_qd(&wt[idx], &dx, &dy, nu_cap);
            rs_t ni = rs_add(&inc_rs, &wf, sig, nu_cap); rs_free(&inc_rs); inc_rs = ni;
            rs_t wx = eval_from_ray_table_qd(&wxt[idx], &dx, &dy, ang_cap);
            rs_t wy = eval_from_ray_table_qd(&wyt[idx], &dx, &dy, ang_cap);
            rs_t wx2 = rs_mul(&wx, &wx, ang_cap), wy2 = rs_mul(&wy, &wy, ang_cap);
            rs_t g2 = rs_add(&wx2, &wy2, qd_one(), ang_cap);
            rs_t isq = rs_pow_1_plus_u(&g2, qd_from_d(-0.5), ang_cap);
            for (int m = 0; m < 3; m++) {
                rs_t num; rs_init(&num); rs_push(&num, 0, 0, 0, g->n_v[f][m]);
                rs_t n1 = rs_add(&num, &wx, qd_neg(g->b_v[f][m]), ang_cap); rs_free(&num);
                rs_t n2 = rs_add(&n1, &wy, qd_neg(g->w_v[f][m]), ang_cap); rs_free(&n1);
                rs_t nf = rs_mul(&n2, &isq, ang_cap); rs_free(&n2);
                rs_t nv = rs_add(&V_tot[m], &nf, sig, ang_cap); rs_free(&nf); rs_free(&V_tot[m]); V_tot[m] = nv;
            }
            rs_free(&dx); rs_free(&dy); rs_free(&wf); rs_free(&wx); rs_free(&wy);
            rs_free(&wx2); rs_free(&wy2); rs_free(&g2); rs_free(&isq);
        }
        int f0 = g->ray_inc[k][0], f1 = g->ray_inc[k][1], f2 = g->ray_inc[k][2];
        res12[3 * k + 0] = inc_rs;
        qd d1 = qd_vec3_dot(g->tau[f0][k], g->n_v[f2]);
        qd d2 = qd_vec3_dot(g->tau[f1][k], g->n_v[f0]);
        rs_t r1, r2; rs_init(&r1); rs_init(&r2);
        for (int m = 0; m < 3; m++) {
            rs_t nr1 = rs_add(&r1, &V_tot[m], qd_div(qd_neg(g->n_v[f2][m]), d1), ang_cap); rs_free(&r1); r1 = nr1;
            rs_t nr2 = rs_add(&r2, &V_tot[m], qd_div(qd_neg(g->n_v[f0][m]), d2), ang_cap); rs_free(&r2); r2 = nr2;
        }
        res12[3 * k + 1] = r1;
        res12[3 * k + 2] = r2;
        for (int m = 0; m < 3; m++) { rs_free(&D_k[m]); rs_free(&V_tot[m]); }
        for (int idx = 0; idx < 3; idx++) {
            ray_table_free(&wt[idx]); ray_table_free(&wxt[idx]); ray_table_free(&wyt[idx]);
        }
    }
    for (int f = 0; f < 6; f++) { ltps_free(&wxs[f]); ltps_free(&wys[f]); }
}

static void eval_linear_bnd_mode_qd(const k4_geom_t *g, const ltps_t w_single[6],
                                    int16_t na, int16_t nb, qd out_by_p[8][12]) {
    memset(out_by_p, 0, 8 * 12 * sizeof(qd));
    double nu_f = ab_f(na, nb);
    qd h_th = qd_ldexp(g->th0, -1);
    ltps_t dth[6];
    for (int f = 0; f < 6; f++) dth[f] = ltps_dth_over_r(g, &w_single[f], nu_f - 1.0 + 0.1);
    for (int k = 0; k < 4; k++) {
        for (int idx = 0; idx < 3; idx++) {
            int f = g->ray_inc[k][idx];
            double sig = (double)g->sigma[f][k];
            qd th_r = (k == g->s_i[f]) ? qd_neg(h_th) : h_th;
            rs_t wr = eval_ltps_at_ray_qd(g, &w_single[f], th_r, nu_f + 0.1);
            for (int q = 0; q < wr.n; q++)
                if (wr.t[q].na == na && wr.t[q].nb == nb && wr.t[q].p < 8)
                    out_by_p[wr.t[q].p][3 * k + 0] = qd_add(out_by_p[wr.t[q].p][3 * k + 0], qd_mul_d(wr.t[q].val, sig));
            rs_free(&wr);
        }
        qd dtau[3][8];
        memset(dtau, 0, sizeof(dtau));
        for (int idx = 0; idx < 3; idx++) {
            int f = g->ray_inc[k][idx];
            double sig = (double)g->sigma[f][k];
            double sgn = (k == g->s_i[f]) ? -1.0 : 1.0;
            qd th_r = (k == g->s_i[f]) ? qd_neg(h_th) : h_th;
            rs_t dr = eval_ltps_at_ray_qd(g, &dth[f], th_r, nu_f - 1.0 + 0.1);
            for (int q = 0; q < dr.n; q++)
                if (dr.t[q].na == na - 1 && dr.t[q].nb == nb && dr.t[q].p < 8)
                    dtau[idx][dr.t[q].p] = qd_add(dtau[idx][dr.t[q].p], qd_mul_d(dr.t[q].val, sig * (-sgn)));
            rs_free(&dr);
        }
        for (int p = 0; p < 8; p++) {
            out_by_p[p][3 * k + 1] = qd_sub(dtau[0][p], dtau[1][p]);
            out_by_p[p][3 * k + 2] = qd_sub(dtau[1][p], dtau[2][p]);
        }
    }
    for (int f = 0; f < 6; f++) ltps_free(&dth[f]);
}

static void solve_bnd_at_nu_qd(const k4_geom_t *g, ltps_t w_list[6], int16_t na, int16_t nb,
                               const rs_t bnd12[12], int *n_logs_out) {
    qd nu_v = ab_qd(g, na, nb);
    qd inv_nu = qd_inv(nu_v);
    qd rem[8][12];
    memset(rem, 0, sizeof(rem));
    int max_p = -1;
    for (int r = 0; r < 12; r++) {
        int16_t ta = (r % 3 == 0) ? na : (int16_t)(na - 1);
        for (int q = 0; q < bnd12[r].n; q++) {
            if (bnd12[r].t[q].na == ta && bnd12[r].t[q].nb == nb) {
                int p = bnd12[r].t[q].p;
                if (p < 8) {
                    rem[p][r] = (r % 3 == 0) ? bnd12[r].t[q].val : qd_mul(bnd12[r].t[q].val, inv_nu);
                    if (p > max_p) max_p = p;
                }
            }
        }
    }
    if (max_p < 0) return;

    qd M[12][12], dM[12][12], U[12][12], S[12], V[12][12];
    build_M_dM_qd(g, nu_v, M, dM);
    svd12_qd(M, U, S, V);
    int nullity = 0;
    for (int j = 0; j < 12; j++) if (S[j].x[0] < 1e-12) nullity++;
    int rank = 12 - nullity;

    if (nullity == 0) {
        for (int p = max_p; p >= 0; p--) {
            double mx = 0.0;
            for (int r = 0; r < 12; r++) if (fabs(rem[p][r].x[0]) > mx) mx = fabs(rem[p][r].x[0]);
            if (mx <= K4_ZERO_TOL) continue;
            qd rhs[12], c12[12];
            for (int r = 0; r < 12; r++) rhs[r] = qd_neg(rem[p][r]);
            lu_solve_small(12, M, rhs, c12);
            add_z_nu_lnz_p_qd(w_list, na, nb, p, c12);
            if (p >= 1) {
                ltps_t ws[6]; for (int f = 0; f < 6; f++) ltps_init(&ws[f]);
                add_z_nu_lnz_p_qd(ws, na, nb, p, c12);
                qd bs[8][12]; eval_linear_bnd_mode_qd(g, ws, na, nb, bs);
                for (int ql = 0; ql < p; ql++)
                    for (int r = 0; r < 12; r++)
                        rem[ql][r] = qd_add(rem[ql][r], (r % 3 == 0) ? bs[ql][r] : qd_mul(bs[ql][r], inv_nu));
                for (int f = 0; f < 6; f++) ltps_free(&ws[f]);
            }
        }
    } else {
        /* C_log = U[:, rank:]^T * dM * V[:, rank:] (nullity x nullity) */
        qd C_log[12][12];
        memset(C_log, 0, sizeof(C_log));
        for (int a = 0; a < nullity; a++) {
            for (int b = 0; b < nullity; b++) {
                qd sum = qd_zero();
                for (int i = 0; i < 12; i++) {
                    qd dmv = qd_zero();
                    for (int j = 0; j < 12; j++) dmv = qd_add(dmv, qd_mul(dM[i][j], V[j][rank + b]));
                    sum = qd_add(sum, qd_mul(U[i][rank + a], dmv));
                }
                C_log[a][b] = sum;
            }
        }
        for (int p = max_p; p >= 0; p--) {
            double mx = 0.0;
            for (int r = 0; r < 12; r++) if (fabs(rem[p][r].x[0]) > mx) mx = fabs(rem[p][r].x[0]);
            if (mx <= K4_ZERO_TOL) continue;
            qd proj[12];
            double mp_max = 0.0;
            for (int a = 0; a < nullity; a++) {
                qd s = qd_zero();
                for (int i = 0; i < 12; i++) s = qd_add(s, qd_mul(U[i][rank + a], rem[p][i]));
                proj[a] = s;
                if (fabs(s.x[0]) > mp_max) mp_max = fabs(s.x[0]);
            }
            if (mp_max > 1e-42) {
                qd A_sc[12][12], rhs_a[12], alpha[12];
                for (int a = 0; a < nullity; a++) {
                    rhs_a[a] = qd_neg(proj[a]);
                    for (int b = 0; b < nullity; b++) A_sc[a][b] = qd_mul_d(C_log[a][b], (double)(p + 1));
                }
                lu_solve_small(nullity, A_sc, rhs_a, alpha);
                qd c_log[12];
                for (int i = 0; i < 12; i++) {
                    qd s = qd_zero();
                    for (int b = 0; b < nullity; b++) s = qd_add(s, qd_mul(V[i][rank + b], alpha[b]));
                    c_log[i] = s;
                }
                add_z_nu_lnz_p_qd(w_list, na, nb, p + 1, c_log);
                if (n_logs_out) (*n_logs_out)++;
                ltps_t ws[6]; for (int f = 0; f < 6; f++) ltps_init(&ws[f]);
                add_z_nu_lnz_p_qd(ws, na, nb, p + 1, c_log);
                qd bs[8][12]; eval_linear_bnd_mode_qd(g, ws, na, nb, bs);
                for (int ql = 0; ql <= p; ql++)
                    for (int r = 0; r < 12; r++)
                        rem[ql][r] = qd_add(rem[ql][r], (r % 3 == 0) ? bs[ql][r] : qd_mul(bs[ql][r], inv_nu));
                for (int f = 0; f < 6; f++) ltps_free(&ws[f]);
            }
            /* Minimal-norm particular solution c_part = V[:, :rank] * S^{-1} * U[:, :rank]^T * (-rem[p]) */
            qd ur[12], c_part[12];
            for (int k = 0; k < rank; k++) {
                qd s = qd_zero();
                for (int i = 0; i < 12; i++) s = qd_add(s, qd_mul(U[i][k], qd_neg(rem[p][i])));
                ur[k] = qd_div(s, S[k]);
            }
            for (int i = 0; i < 12; i++) {
                qd s = qd_zero();
                for (int k = 0; k < rank; k++) s = qd_add(s, qd_mul(V[i][k], ur[k]));
                c_part[i] = s;
            }
            add_z_nu_lnz_p_qd(w_list, na, nb, p, c_part);
            if (p >= 1) {
                ltps_t ws[6]; for (int f = 0; f < 6; f++) ltps_init(&ws[f]);
                add_z_nu_lnz_p_qd(ws, na, nb, p, c_part);
                qd bs[8][12]; eval_linear_bnd_mode_qd(g, ws, na, nb, bs);
                for (int ql = 0; ql < p; ql++)
                    for (int r = 0; r < 12; r++)
                        rem[ql][r] = qd_add(rem[ql][r], (r % 3 == 0) ? bs[ql][r] : qd_mul(bs[ql][r], inv_nu));
                for (int f = 0; f < 6; f++) ltps_free(&ws[f]);
            }
        }
    }
}

typedef struct { int16_t a, b; double val; } exp_pair_t;
static int exp_pair_cmp(const void *pa, const void *pb) {
    double d = ((const exp_pair_t *)pa)->val - ((const exp_pair_t *)pb)->val;
    return (d < 0.0) ? -1 : ((d > 0.0) ? 1 : 0);
}

/* Main automated K4 solver up to nu_max: takes initialized w_list[6] (already containing
   all free homogeneous Mellin modes + -(dp/4) r^2) and appends ALL exact particular &
   resonant log solutions through nu_max! */
static int k4_solve_auto_qd(const k4_geom_t *g, ltps_t w_list[6], const qd dp6[6], double nu_max) {
    G_NU2_F = g->nu2_f;
    exp_pair_t exps[512];
    int n_exp = 0;
    int max_b = (int)((nu_max + 2.0) / (g->nu2_f - 1.0)) + 2;
    for (int a = 0; a <= (int)nu_max + 2; a++) {
        for (int b = 0; b <= max_b; b++) {
            int16_t na = (int16_t)(1 + a - b), nb = (int16_t)b;
            double v = ab_f(na, nb);
            if (v > 2.1 && v <= nu_max + 1e-9) {
                exps[n_exp++] = (exp_pair_t){na, nb, v};
            }
        }
    }
    qsort(exps, (size_t)n_exp, sizeof(exp_pair_t), exp_pair_cmp);

    int n_logs = 0;
    for (int e = 0; e < n_exp; e++) {
        int16_t na = exps[e].a, nb = exps[e].b;
        double val = exps[e].val;
        ltps_t pde[6];
        compute_pde_series_qd(g, w_list, dp6, val, pde);
        for (int f = 0; f < 6; f++) {
            ltps_t wa = ltps_inv_laplacian_qd(g, &pde[f], na, nb);
            if (wa.n > 0) {
                ltps_t nw = ltps_add(&w_list[f], &wa, qd_one(), nu_max + 1.0);
                ltps_free(&w_list[f]); w_list[f] = nw;
            }
            ltps_free(&wa); ltps_free(&pde[f]);
        }
        rs_t bnd[12];
        compute_bnd_series_qd(g, w_list, val, bnd);
        solve_bnd_at_nu_qd(g, w_list, na, nb, bnd, &n_logs);
        for (int r = 0; r < 12; r++) rs_free(&bnd[r]);
    }
    return n_logs;
}

#endif /* K4_SERIES_QD_H */
