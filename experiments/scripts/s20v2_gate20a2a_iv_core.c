/*
 * s20v2_gate20a2a_iv_core.c — Pure Zero-libm-Trust 106-Bit Taylor-Model C99 Core
 * for Spec S20v2 Gate 20A-2A (A15_RECT48_Y3REG Surrogate Interval Certification).
 *
 * Trusted Computing Base (TCB):
 *   ONLY dd_iv_core.h + s20v2_t2d_tm.h + this file (ZERO qd_core.h, ZERO k4_series_qd.h,
 *   ZERO libm transcendental trust, runtime-asserted ddiv_self_test()).
 *
 * Compile:
 *   clang -O3 -ffp-contract=off -march=native -Wall -Wextra -shared -fPIC \
 *         experiments/scripts/s20v2_gate20a2a_iv_core.c -lpthread -lm \
 *         -o experiments/scripts/libs20v2_gate20a2a_iv.so
 */
#include "s20v2_t2d_tm.h"
#include <pthread.h>

static inline double maxd(double a, double b) { return (a > b) ? a : b; }
static inline double mind(double a, double b) { return (a < b) ? a : b; }

static inline void tm2d_exp(const tm2d *x, tm2d *out) {
    int P = x->P;
    ddiv c0 = ddiv_make(x->c[0].hi, x->c[0].lo, 0.0);
    ddiv e0 = ddiv_exp(c0);
    ddiv fk[TM2D_MAX_P + 1];
    ddiv fact = ddiv_one();
    for (int k = 0; k <= P; k++) {
        if (k > 0) fact = ddiv_mul_d(fact, (double)k);
        fk[k] = ddiv_div(e0, fact);
    }
    ddiv rng = tm2d_range(x);
    ddiv e_hi = ddiv_exp(ddiv_from_d(ddiv_hi_d(rng)));
    ddiv fact_p1 = ddiv_mul_d(fact, (double)(P + 1));
    double M = ddiv_up_div(ddiv_hi_d(e_hi), ddiv_lo_d(fact_p1));
    tm2d_compose_1d(x, fk, M, out);
}

/* ============================================================================
 * 1. Grouped 106-Bit LTPS Representation & Evaluators (K=1 fast + K<=4 full)
 * ============================================================================ */
#define IV_LUT_MIN_A (-16)
#define IV_LUT_MAX_A 16
#define IV_LUT_NA (IV_LUT_MAX_A - IV_LUT_MIN_A + 1)
#define IV_LUT_MIN_B (-6)
#define IV_LUT_MAX_B 16
#define IV_LUT_NB (IV_LUT_MAX_B - IV_LUT_MIN_B + 1)
#define IV_LUT_MAX_P 6
#define IV_LUT_MAX_Q 6
#define IV_LUT_MIN_MA (-16)
#define IV_LUT_MAX_MA 16
#define IV_LUT_NMA (IV_LUT_MAX_MA - IV_LUT_MIN_MA + 1)
#define IV_LUT_MIN_MB (-16)
#define IV_LUT_MAX_MB 16
#define IV_LUT_NMB (IV_LUT_MAX_MB - IV_LUT_MIN_MB + 1)

typedef struct {
    int16_t ma, mb;
    int8_t  q, kind;
    int16_t trig_id;
    ddiv    val;
} ltps_iv_ang_t;

typedef struct {
    int16_t na, nb;
    int8_t  p;
    int     off, cnt;
} ltps_iv_grp_t;

typedef struct {
    int n_terms;
    int n_groups;
    int n_trigs;
    int16_t *trig_ma;
    int16_t *trig_mb;
    ltps_iv_grp_t *grps;
    ltps_iv_ang_t *angs;
    int min_a, max_a, min_b, max_b, max_p, max_q;
    int max_ma, max_mb;
} ltps_iv_t;

static ddiv iv_ab(int a, int b) {
    if (b == 0) return ddiv_from_d((double)a);
    if (a == 0) return ddiv_mul_d(DDIV_NU2, (double)b);
    return ddiv_add(ddiv_from_d((double)a), ddiv_mul_d(DDIV_NU2, (double)b));
}

static void ltps_iv_build(ltps_iv_t *out, int n,
                          const int *na, const int *nb, const int *p, const int *q,
                          const int *ma, const int *mb, const int *kind,
                          const double *val_ddiv3) {
    memset(out, 0, sizeof(*out));
    out->n_terms = n;
    if (n == 0) return;

    /* Sort indices by (na, nb, p) so each distinct radial factor is multiplied ONCE! */
    int *ord = (int *)malloc((size_t)n * sizeof(int));
    for (int i = 0; i < n; i++) ord[i] = i;
    for (int i = 1; i < n; i++) {
        int key = ord[i], j = i - 1;
        while (j >= 0) {
            int a = ord[j];
            int cmp = (na[a] != na[key]) ? (na[a] - na[key])
                    : ((nb[a] != nb[key]) ? (nb[a] - nb[key]) : (p[a] - p[key]));
            if (cmp <= 0) break;
            ord[j + 1] = ord[j];
            j--;
        }
        ord[j + 1] = key;
    }

    out->angs = (ltps_iv_ang_t *)malloc((size_t)n * sizeof(ltps_iv_ang_t));
    out->grps = (ltps_iv_grp_t *)malloc((size_t)n * sizeof(ltps_iv_grp_t));
    out->trig_ma = (int16_t *)malloc((size_t)n * sizeof(int16_t));
    out->trig_mb = (int16_t *)malloc((size_t)n * sizeof(int16_t));
    int ng = 0, nt = 0;
    for (int i = 0; i < n; i++) {
        int idx = ord[i];
        int16_t c_ma = (int16_t)ma[idx], c_mb = (int16_t)mb[idx];
        int tid = -1;
        if (c_ma != 0 || c_mb != 0) {
            for (int t = 0; t < nt; t++) {
                if (out->trig_ma[t] == c_ma && out->trig_mb[t] == c_mb) { tid = t; break; }
            }
            if (tid < 0) {
                tid = nt++;
                out->trig_ma[tid] = c_ma;
                out->trig_mb[tid] = c_mb;
            }
        }
        out->angs[i].ma = c_ma;
        out->angs[i].mb = c_mb;
        out->angs[i].q  = (int8_t)q[idx];
        out->angs[i].kind = (int8_t)kind[idx];
        out->angs[i].trig_id = (int16_t)tid;
        out->angs[i].val = ddiv_make(val_ddiv3[3 * idx], val_ddiv3[3 * idx + 1], val_ddiv3[3 * idx + 2]);

        if (na[idx] < out->min_a) out->min_a = na[idx];
        if (na[idx] > out->max_a) out->max_a = na[idx];
        if (nb[idx] < out->min_b) out->min_b = nb[idx];
        if (nb[idx] > out->max_b) out->max_b = nb[idx];
        if (p[idx]  > out->max_p) out->max_p = p[idx];
        if (q[idx]  > out->max_q) out->max_q = q[idx];
        int ama = abs(ma[idx]), amb = abs(mb[idx]);
        if (ama > out->max_ma) out->max_ma = ama;
        if (amb > out->max_mb) out->max_mb = amb;

        if (ng == 0 || out->grps[ng - 1].na != na[idx]
            || out->grps[ng - 1].nb != nb[idx] || out->grps[ng - 1].p != p[idx]) {
            out->grps[ng].na = (int16_t)na[idx];
            out->grps[ng].nb = (int16_t)nb[idx];
            out->grps[ng].p  = (int8_t)p[idx];
            out->grps[ng].off = i;
            out->grps[ng].cnt = 1;
            ng++;
        } else {
            out->grps[ng - 1].cnt++;
        }
    }
    out->n_groups = ng;
    out->n_trigs = nt;
    free(ord);
}

static void ltps_iv_free(ltps_iv_t *s) {
    free(s->grps); free(s->angs); free(s->trig_ma); free(s->trig_mb);
    memset(s, 0, sizeof(*s));
}

typedef struct {
    int corner_idx;
    const tm2d *xi_tm;
    const tm2d *th_tm;
    const tm2d *r_tm;
    const tm2d *inv_r;
    const tm2d *ct;
    const tm2d *st;
} polar_hint_t;

/* Exact rounding split b * nu2 = q(b) + delta(b) with |delta(b)| <= 0.5!
 * Eliminates opposite-sign exponent cancellation (e.g. r^{-13} * r^{+16.43} -> r^{+3} * r^{+0.43})! */
static inline int tm2d_nonzero(const tm2d *a) {
    ddiv r = tm2d_range(a);
    return (ddiv_lo_d(r) > 0.0 || ddiv_hi_d(r) < 0.0);
}

static inline int ltps_q_nu2(int nb) {
    return (int)llround((double)nb * DDIV_NU2.hi);
}

/* Precompute exact small-integer powers rk[k - IV_LUT_MIN_A] = r^k and fractional powers
 * fb[b - IV_LUT_MIN_B] = exp(delta(b) * lr) with |delta(b)| <= 0.5 (ZERO opposite-sign blowup!). */
static void ltps_build_r_pow_tables(const ltps_iv_t *s, int K_drv,
                                    const tm2d *lr, const tm2d *r_val, const tm2d *inv_r,
                                    tm2d rk[IV_LUT_NA], tm2d fb[IV_LUT_NB]) {
    int P = r_val->P;
    int min_k = 0, max_k = 0, min_b = 0, max_b = 0;
    uint8_t need_b[IV_LUT_NB];
    memset(need_b, 0, sizeof(need_b));
    for (int gi = 0; gi < s->n_groups; gi++) {
        int na = s->grps[gi].na, nb = s->grps[gi].nb;
        if (nb < IV_LUT_MIN_B || nb > IV_LUT_MAX_B) {
            fprintf(stderr, "FATAL ltps_build_r_pow_tables: nb=%d out of range\n", nb);
            abort();
        }
        int qb = ltps_q_nu2(nb);
        int k_hi = na + qb;
        int k_lo = k_hi - K_drv;
        if (k_lo < min_k) min_k = k_lo;
        if (k_hi > max_k) max_k = k_hi;
        if (nb < min_b) min_b = nb;
        if (nb > max_b) max_b = nb;
        need_b[nb - IV_LUT_MIN_B] = 1;
    }
    if (min_k < IV_LUT_MIN_A || max_k > IV_LUT_MAX_A) {
        fprintf(stderr, "FATAL ltps_build_r_pow_tables: k out of range k=[%d,%d] b=[%d,%d]\n",
                min_k, max_k, min_b, max_b);
        abort();
    }
    tm2d_const(&rk[0 - IV_LUT_MIN_A], ddiv_one(), P);
    for (int k = 1; k <= max_k; k++)
        tm2d_mul(&rk[k - 1 - IV_LUT_MIN_A], r_val, &rk[k - IV_LUT_MIN_A]);
    for (int k = -1; k >= min_k; k--)
        tm2d_mul(&rk[k + 1 - IV_LUT_MIN_A], inv_r, &rk[k - IV_LUT_MIN_A]);

    tm2d_const(&fb[0 - IV_LUT_MIN_B], ddiv_one(), P);
    for (int b = min_b; b <= max_b; b++) {
        if (b == 0 || !need_b[b - IV_LUT_MIN_B]) continue;
        int qb = ltps_q_nu2(b);
        ddiv delta_b = ddiv_sub(ddiv_mul_d(DDIV_NU2, (double)b), ddiv_from_d((double)qb));
        tm2d alr;
        tm2d_scale(lr, delta_b, &alr);
        tm2d_exp(&alr, &fb[b - IV_LUT_MIN_B]);
    }
}

static inline void ltps_lookup_r_pow(const tm2d rk[IV_LUT_NA], const tm2d fb[IV_LUT_NB],
                                     int na, int nb, tm2d *out) {
    int k = na + ltps_q_nu2(nb);
    if (nb == 0) *out = rk[k - IV_LUT_MIN_A];
    else if (k == 0) *out = fb[nb - IV_LUT_MIN_B];
    else tm2d_mul(&rk[k - IV_LUT_MIN_A], &fb[nb - IV_LUT_MIN_B], out);
}

/* Fast zero-wrapping K=1 evaluator (cached direct sincos + O(1) power table!)
 * When scale_xi != NULL: x_in = x / exp(scale_xi), y_in = y / exp(scale_xi) (O(1) scaled!). */
static void eval_ltps_val_grad_tm_ex(const ltps_iv_t *s, const tm2d *x_in, const tm2d *y_in,
                                     const tm2d *scale_xi, const tm2d *r_scale, const tm2d *inv_r_scale,
                                     tm2d *w_out, tm2d *wx_out, tm2d *wy_out) {
    int P = x_in->P;
    if (s->n_terms == 0) {
        tm2d_zero(w_out, P);
        if (wx_out) tm2d_zero(wx_out, P);
        if (wy_out) tm2d_zero(wy_out, P);
        return;
    }
    tm2d x2, y2, r2, rh, inv_rh, r_val, inv_r, ct, st, th, lr;
    tm2d_mul(x_in, x_in, &x2); tm2d_mul(y_in, y_in, &y2); tm2d_add(&x2, &y2, &r2);
    tm2d_sqrt(&r2, &rh); tm2d_inv(&rh, &inv_rh);
    tm2d_mul(x_in, &inv_rh, &ct); tm2d_mul(y_in, &inv_rh, &st);
    tm2d_atan2(y_in, x_in, &th);
    if (scale_xi) {
        tm2d lrh;
        tm2d_log(&rh, &lrh);
        tm2d_add(scale_xi, &lrh, &lr);
        tm2d_mul(r_scale, &rh, &r_val);
        tm2d_mul(inv_r_scale, &inv_rh, &inv_r);
    } else {
        tm2d_log(&rh, &lr);
        r_val = rh;
        inv_r = inv_rh;
    }

    int need_g = (wx_out != NULL || wy_out != NULL);
    tm2d ra[IV_LUT_NA], rb[IV_LUT_NB];
    ltps_build_r_pow_tables(s, need_g ? 1 : 0, &lr, &r_val, &inv_r, ra, rb);

    int hi_p = (s->max_p < IV_LUT_MAX_P) ? s->max_p : IV_LUT_MAX_P;
    int hi_q = (s->max_q < IV_LUT_MAX_Q) ? s->max_q : IV_LUT_MAX_Q;
    tm2d lp[IV_LUT_MAX_P + 1], tq[IV_LUT_MAX_Q + 1];
    tm2d_const(&lp[0], ddiv_one(), P);
    for (int p = 1; p <= hi_p; p++) tm2d_mul(&lp[p - 1], &lr, &lp[p]);
    tm2d_const(&tq[0], ddiv_one(), P);
    for (int q = 1; q <= hi_q; q++) tm2d_mul(&tq[q - 1], &th, &tq[q]);

    tm2d *cm_c = (tm2d *)malloc((size_t)(s->n_trigs + 1) * sizeof(tm2d));
    tm2d *sm_c = (tm2d *)malloc((size_t)(s->n_trigs + 1) * sizeof(tm2d));
    for (int t = 0; t < s->n_trigs; t++) {
        tm2d mth;
        tm2d_scale(&th, iv_ab(s->trig_ma[t], s->trig_mb[t]), &mth);
        tm2d_sincos(&mth, &sm_c[t], &cm_c[t]);
    }
    tm2d one_tm, zero_tm;
    tm2d_const(&one_tm, ddiv_one(), P); tm2d_zero(&zero_tm, P);

    tm2d w, wr, wt;
    tm2d_zero(&w, P); tm2d_zero(&wr, P); tm2d_zero(&wt, P);

    int prev_na = 99999, prev_nb = 99999;
    tm2d rn_cur, rn_m1_cur;

    for (int gi = 0; gi < s->n_groups; gi++) {
        const ltps_iv_grp_t *gr = &s->grps[gi];
        tm2d T0_sum, T1_sum;
        tm2d_zero(&T0_sum, P);
        if (need_g) tm2d_zero(&T1_sum, P);

        for (int k = 0; k < gr->cnt; k++) {
            const ltps_iv_ang_t *ag = &s->angs[gr->off + k];
            const tm2d *cm = (ag->trig_id >= 0) ? &cm_c[ag->trig_id] : &one_tm;
            const tm2d *sm = (ag->trig_id >= 0) ? &sm_c[ag->trig_id] : &zero_tm;
            const tm2d *tr0 = (ag->kind == 0) ? cm : sm;
            if (ag->q == 0) {
                tm2d_axpy(&T0_sum, tr0, ag->val);
            } else {
                tm2d T0; tm2d_mul(&tq[ag->q], tr0, &T0);
                tm2d_axpy(&T0_sum, &T0, ag->val);
            }
            if (need_g) {
                ddiv mv = iv_ab(ag->ma, ag->mb);
                if (ag->q == 0) {
                    if (ag->kind == 0) tm2d_axpy(&T1_sum, sm, ddiv_neg(ddiv_mul(ag->val, mv)));
                    else tm2d_axpy(&T1_sum, cm, ddiv_mul(ag->val, mv));
                } else {
                    tm2d tr1, p1, p2, T1;
                    if (ag->kind == 0) tm2d_scale(sm, ddiv_neg(mv), &tr1);
                    else tm2d_scale(cm, mv, &tr1);
                    tm2d_mul(&tq[ag->q - 1], tr0, &p1);
                    tm2d_scale(&p1, ddiv_from_d((double)ag->q), &p1);
                    tm2d_mul(&tq[ag->q], &tr1, &p2);
                    tm2d_add(&p1, &p2, &T1);
                    tm2d_axpy(&T1_sum, &T1, ag->val);
                }
            }
        }

        if (gr->na != prev_na || gr->nb != prev_nb) {
            ltps_lookup_r_pow(ra, rb, gr->na, gr->nb, &rn_cur);
            if (need_g) ltps_lookup_r_pow(ra, rb, gr->na - 1, gr->nb, &rn_m1_cur);
            prev_na = gr->na; prev_nb = gr->nb;
        }
        tm2d R0 = rn_cur;
        if (gr->p > 0) tm2d_mul(&rn_cur, &lp[gr->p], &R0);

        tm2d prod, sum;
        tm2d_mul(&R0, &T0_sum, &prod);
        tm2d_add(&w, &prod, &sum); w = sum;

        if (need_g) {
            ddiv nu_v = iv_ab(gr->na, gr->nb);
            tm2d R1;
            if (gr->p == 0) {
                tm2d_scale(&rn_m1_cur, nu_v, &R1);
            } else {
                tm2d p1, p2, bracket;
                tm2d_scale(&lp[gr->p], nu_v, &p1);
                tm2d_scale(&lp[gr->p - 1], ddiv_from_d((double)gr->p), &p2);
                tm2d_add(&p1, &p2, &bracket);
                tm2d_mul(&rn_m1_cur, &bracket, &R1);
            }
            tm2d_mul(&R1, &T0_sum, &prod); tm2d_add(&wr, &prod, &sum); wr = sum;
            tm2d_mul(&R0, &T1_sum, &prod); tm2d_add(&wt, &prod, &sum); wt = sum;
        }
    }
    *w_out = w;
    if (need_g) {
        tm2d wt_r, p1, p2;
        tm2d_mul(&wt, &inv_r, &wt_r);
        if (wx_out) {
            tm2d_mul(&ct, &wr, &p1); tm2d_mul(&st, &wt_r, &p2); tm2d_sub(&p1, &p2, wx_out);
        }
        if (wy_out) {
            tm2d_mul(&st, &wr, &p1); tm2d_mul(&ct, &wt_r, &p2); tm2d_add(&p1, &p2, wy_out);
        }
    }
    free(cm_c); free(sm_c);
}

static inline void eval_ltps_val_grad_tm(const ltps_iv_t *s, const tm2d *x, const tm2d *y,
                                         tm2d *w_out, tm2d *wx_out, tm2d *wy_out) {
    eval_ltps_val_grad_tm_ex(s, x, y, NULL, NULL, NULL, w_out, wx_out, wy_out);
}

/* Compose a 2D jet W(dr, dth) (stored as t2d_tm(K)) with nilpotent jets dr, dth (dr.c[0]=dth.c[0]=0)! */
static void compose_t2d_tm_2d(const t2d_tm *W_loc, const t2d_tm *d1, const t2d_tm *d2, int K, t2d_tm *out) {
    int P = W_loc->P;
    t2d_tm d1p[T2D_TM_MAX_K + 1], d2p[T2D_TM_MAX_K + 1];
    t2d_tm_const_ddiv(&d1p[0], ddiv_one(), K, P);
    t2d_tm_const_ddiv(&d2p[0], ddiv_one(), K, P);
    for (int m = 1; m <= K; m++) {
        t2d_tm_mul(&d1p[m - 1], d1, &d1p[m], K);
        t2d_tm_mul(&d2p[m - 1], d2, &d2p[m], K);
    }
    t2d_tm_zero(out, K, P);
    out->c[0] = W_loc->c[0];
    int lenK = t2d_tm_len(K);
    for (int s = 1; s <= K; s++) {
        int start = t2d_tm_len(s - 1);
        for (int b = 0; b <= s; b++) {
            int a = s - b;
            const tm2d *wc = &W_loc->c[t2d_tm_idx(a, b)];
            t2d_tm mon;
            if (b == 0) mon = d1p[a];
            else if (a == 0) mon = d2p[b];
            else t2d_tm_mul(&d1p[a], &d2p[b], &mon, K);
            for (int i = start; i < lenK; i++) {
                tm2d prod, sum;
                tm2d_mul(wc, &mon.c[i], &prod);
                tm2d_add(&out->c[i], &prod, &sum);
                out->c[i] = sum;
            }
        }
    }
}

/* Polar-separated analytical K<=4 `t2d_tm` evaluator of ltps_iv_t (~150x faster than direct t2d_tm)!
 * When scale_xi != NULL: x_in = x / exp(scale_xi), y_in = y / exp(scale_xi) (O(1) scaled, entire exp(nu*xi)!) */
static void eval_ltps_t2d_tm_ex(const ltps_iv_t *s, const tm2d *x_in, const tm2d *y_in,
                                const tm2d *scale_xi, const tm2d *r_scale, const tm2d *inv_r_scale,
                                int K, t2d_tm *W_out) {
    int P = x_in->P;
    t2d_tm_zero(W_out, K, P);
    if (s->n_terms == 0) return;

    /* 1) Build exact polar jets tr(x0+dx, y0+dy) and tth(x0+dx, y0+dy)! */
    t2d_tm tr, tth;
    tm2d rh, r_val, inv_r, lr;
    if (scale_xi) {
        tm2d x2, y2, rh2, inv_rh, ct, st, th_v, lrh;
        tm2d_mul(x_in, x_in, &x2); tm2d_mul(y_in, y_in, &y2); tm2d_add(&x2, &y2, &rh2);
        tm2d_sqrt(&rh2, &rh); tm2d_inv(&rh, &inv_rh);
        tm2d_mul(x_in, &inv_rh, &ct); tm2d_mul(y_in, &inv_rh, &st);
        tm2d_atan2(y_in, x_in, &th_v);
        tm2d_log(&rh, &lrh); tm2d_add(scale_xi, &lrh, &lr);
        tm2d_mul(r_scale, &rh, &r_val);
        tm2d_mul(inv_r_scale, &inv_rh, &inv_r);
        t2d_tm_build_polar_jets(&lr, &r_val, &inv_r, &th_v, &ct, &st, K, NULL, &tth, &tr);
    } else {
        t2d_tm tx, ty, tx2, ty2, tr2;
        t2d_tm_var_u(&tx, x_in, K);
        t2d_tm_var_v(&ty, y_in, K);
        t2d_tm_mul(&tx, &tx, &tx2, K);
        t2d_tm_mul(&ty, &ty, &ty2, K);
        t2d_tm_add(&tx2, &ty2, &tr2, K);
        t2d_tm_sqrt(&tr2, &tr, K);
        t2d_tm_atan2(&ty, &tx, &tth, K);
        rh = tr.c[0];
        r_val = rh;
        tm2d_inv(&rh, &inv_r);
        tm2d_log(&rh, &lr);
    }

    tm2d ra[IV_LUT_NA], rb[IV_LUT_NB];
    ltps_build_r_pow_tables(s, K, &lr, &r_val, &inv_r, ra, rb);

    const tm2d *th = &tth.c[0];

    int hi_p = (s->max_p < IV_LUT_MAX_P) ? s->max_p : IV_LUT_MAX_P;
    int hi_q = (s->max_q < IV_LUT_MAX_Q) ? s->max_q : IV_LUT_MAX_Q;
    tm2d lp[IV_LUT_MAX_P + 1], tq[IV_LUT_MAX_Q + 1];
    tm2d_const(&lp[0], ddiv_one(), P);
    for (int p = 1; p <= hi_p; p++) tm2d_mul(&lp[p - 1], &lr, &lp[p]);
    tm2d_const(&tq[0], ddiv_one(), P);
    for (int q = 1; q <= hi_q; q++) tm2d_mul(&tq[q - 1], th, &tq[q]);

    /* Direct zero-wrapping cached sincos for ONLY the unique (ma, mb) pairs! */
    tm2d *cm_c = (tm2d *)malloc((size_t)(s->n_trigs + 1) * sizeof(tm2d));
    tm2d *sm_c = (tm2d *)malloc((size_t)(s->n_trigs + 1) * sizeof(tm2d));
    for (int t = 0; t < s->n_trigs; t++) {
        tm2d mth;
        tm2d_scale(th, iv_ab(s->trig_ma[t], s->trig_mb[t]), &mth);
        tm2d_sincos(&mth, &sm_c[t], &cm_c[t]);
    }
    tm2d one_tm, zero_tm;
    tm2d_const(&one_tm, ddiv_one(), P); tm2d_zero(&zero_tm, P);

    ddiv inv_fact[5];
    inv_fact[0] = ddiv_one();
    for (int k = 1; k <= K; k++) inv_fact[k] = ddiv_div(inv_fact[k - 1], ddiv_from_d((double)k));

    /* 2) Accumulate pure harmonic terms directly in Cartesian via exact complex power z^nu
     *    (ZERO polar->Cartesian 1/r^4 chain rule!) and non-harmonic terms via W_pol! */
    static const double cb_tab[5][5] = {
        {1.0, 0.0, 0.0, 0.0, 0.0},
        {1.0, 1.0, 0.0, 0.0, 0.0},
        {1.0, 2.0, 1.0, 0.0, 0.0},
        {1.0, 3.0, 3.0, 1.0, 0.0},
        {1.0, 4.0, 6.0, 4.0, 1.0}
    };
    t2d_tm W_pol, W_harm;
    t2d_tm_zero(&W_pol, K, P);
    t2d_tm_zero(&W_harm, K, P);
    int any_nonharm = 0;

    int prev_na = 99999, prev_nb = 99999;
    tm2d rn_drv_cache[T2D_TM_MAX_K + 1];

    for (int gi = 0; gi < s->n_groups; gi++) {
        const ltps_iv_grp_t *gr = &s->grps[gi];

        tm2d T_sum[T2D_TM_MAX_K + 1];
        for (int b = 0; b <= K; b++) tm2d_zero(&T_sum[b], P);
        ddiv c_harm = ddiv_zero(), s_harm = ddiv_zero();
        int has_harm = 0, has_nonharm = 0;

        for (int k = 0; k < gr->cnt; k++) {
            const ltps_iv_ang_t *ag = &s->angs[gr->off + k];
            if (gr->p == 0 && ag->q == 0 && ag->ma == gr->na && ag->mb == gr->nb
                && (gr->na != 0 || gr->nb != 0)) {
                if (ag->kind == 0) c_harm = ddiv_add(c_harm, ag->val);
                else               s_harm = ddiv_add(s_harm, ag->val);
                has_harm = 1;
                continue;
            }
            has_nonharm = 1;
            const tm2d *cm = (ag->trig_id >= 0) ? &cm_c[ag->trig_id] : &one_tm;
            const tm2d *sm = (ag->trig_id >= 0) ? &sm_c[ag->trig_id] : &zero_tm;

            ddiv mv = iv_ab(ag->ma, ag->mb);
            int q0 = ag->q;
            ddiv cc[T2D_TM_MAX_K + 1][IV_LUT_MAX_Q + 1], cs_c[T2D_TM_MAX_K + 1][IV_LUT_MAX_Q + 1];
            memset(cc, 0, sizeof(cc)); memset(cs_c, 0, sizeof(cs_c));
            if (ag->kind == 0) cc[0][q0] = ag->val;
            else cs_c[0][q0] = ag->val;

            for (int b = 1; b <= K; b++) {
                for (int j = 0; j <= q0; j++) {
                    ddiv c_up = (j + 1 <= q0) ? ddiv_mul_d(cc[b - 1][j + 1], (double)(j + 1)) : ddiv_zero();
                    ddiv s_up = (j + 1 <= q0) ? ddiv_mul_d(cs_c[b - 1][j + 1], (double)(j + 1)) : ddiv_zero();
                    cc[b][j]   = ddiv_add(c_up, ddiv_mul(mv, cs_c[b - 1][j]));
                    cs_c[b][j] = ddiv_sub(s_up, ddiv_mul(mv, cc[b - 1][j]));
                }
            }
            if (q0 == 0) {
                for (int b = 0; b <= K; b++) {
                    ddiv fc = ddiv_mul(cc[b][0], inv_fact[b]);
                    ddiv fs = ddiv_mul(cs_c[b][0], inv_fact[b]);
                    if (fc.hi != 0.0 || fc.lo != 0.0 || fc.rad != 0.0) tm2d_axpy(&T_sum[b], cm, fc);
                    if (fs.hi != 0.0 || fs.lo != 0.0 || fs.rad != 0.0) tm2d_axpy(&T_sum[b], sm, fs);
                }
            } else {
                tm2d tq_c[IV_LUT_MAX_Q + 1], tq_s[IV_LUT_MAX_Q + 1];
                tq_c[0] = *cm; tq_s[0] = *sm;
                for (int j = 1; j <= q0; j++) {
                    tm2d_mul(&tq[j], cm, &tq_c[j]);
                    tm2d_mul(&tq[j], sm, &tq_s[j]);
                }
                for (int b = 0; b <= K; b++) {
                    for (int j = 0; j <= q0; j++) {
                        ddiv fc = ddiv_mul(cc[b][j], inv_fact[b]);
                        ddiv fs = ddiv_mul(cs_c[b][j], inv_fact[b]);
                        if (fc.hi != 0.0 || fc.lo != 0.0 || fc.rad != 0.0) tm2d_axpy(&T_sum[b], &tq_c[j], fc);
                        if (fs.hi != 0.0 || fs.lo != 0.0 || fs.rad != 0.0) tm2d_axpy(&T_sum[b], &tq_s[j], fs);
                    }
                }
            }
        }

        ddiv nu_v = iv_ab(gr->na, gr->nb);
        if (gr->na != prev_na || gr->nb != prev_nb) {
            for (int a = 0; a <= K; a++) {
                ltps_lookup_r_pow(ra, rb, gr->na - a, gr->nb, &rn_drv_cache[a]);
            }
            prev_na = gr->na; prev_nb = gr->nb;
        }

        if (has_harm) {
            ddiv bin_nu = ddiv_one();
            for (int s_deg = 0; s_deg <= K; s_deg++) {
                if (s_deg > 0) {
                    bin_nu = ddiv_div(ddiv_mul(bin_nu, ddiv_sub(nu_v, ddiv_from_d((double)(s_deg - 1)))),
                                      ddiv_from_d((double)s_deg));
                }
                if (bin_nu.hi == 0.0 && bin_nu.lo == 0.0 && bin_nu.rad == 0.0) break;
                tm2d c_tr, s_tr, r_bin, As, Bs;
                if (gr->nb == 0 && gr->na == s_deg) {
                    c_tr = one_tm; s_tr = zero_tm;
                } else {
                    tm2d mth;
                    tm2d_scale(th, ddiv_sub(nu_v, ddiv_from_d((double)s_deg)), &mth);
                    tm2d_sincos(&mth, &s_tr, &c_tr);
                }
                tm2d_scale(&rn_drv_cache[s_deg], bin_nu, &r_bin);
                tm2d_mul(&r_bin, &c_tr, &As);
                tm2d_mul(&r_bin, &s_tr, &Bs);
                for (int b = 0; b <= s_deg; b++) {
                    int idx = t2d_tm_idx(s_deg - b, b);
                    double cb = cb_tab[s_deg][b];
                    ddiv kA, kB;
                    int r4 = b & 3;
                    if (r4 == 0)      { kA = c_harm;           kB = s_harm; }
                    else if (r4 == 1) { kA = s_harm;           kB = ddiv_neg(c_harm); }
                    else if (r4 == 2) { kA = ddiv_neg(c_harm); kB = ddiv_neg(s_harm); }
                    else              { kA = ddiv_neg(s_harm); kB = c_harm; }
                    if (kA.hi != 0.0 || kA.lo != 0.0 || kA.rad != 0.0)
                        tm2d_axpy(&W_harm.c[idx], &As, ddiv_mul_d(kA, cb));
                    if (kB.hi != 0.0 || kB.lo != 0.0 || kB.rad != 0.0)
                        tm2d_axpy(&W_harm.c[idx], &Bs, ddiv_mul_d(kB, cb));
                }
            }
        }

        if (!has_nonharm) continue;
        any_nonharm = 1;

        /* Exact analytical radial derivatives R_drv[a] = (1/a!) d_r^a (r^nu * (ln r)^p) */
        int p0 = gr->p;
        ddiv rc[T2D_TM_MAX_K + 1][IV_LUT_MAX_P + 1];
        memset(rc, 0, sizeof(rc));
        rc[0][p0] = ddiv_one();
        for (int a = 1; a <= K; a++) {
            ddiv exp_prev = ddiv_sub(nu_v, ddiv_from_d((double)(a - 1)));
            for (int j = 0; j <= p0; j++) {
                ddiv t1 = ddiv_mul(exp_prev, rc[a - 1][j]);
                ddiv t2 = (j + 1 <= p0) ? ddiv_mul_d(rc[a - 1][j + 1], (double)(j + 1)) : ddiv_zero();
                rc[a][j] = ddiv_add(t1, t2);
            }
        }
        tm2d R_drv[T2D_TM_MAX_K + 1];
        for (int a = 0; a <= K; a++) {
            if (p0 == 0) {
                tm2d_scale(&rn_drv_cache[a], ddiv_mul(rc[a][0], inv_fact[a]), &R_drv[a]);
            } else {
                tm2d lsum; tm2d_zero(&lsum, P);
                for (int j = 0; j <= p0; j++) {
                    ddiv f = ddiv_mul(rc[a][j], inv_fact[a]);
                    if (f.hi != 0.0 || f.lo != 0.0 || f.rad != 0.0) tm2d_axpy(&lsum, &lp[j], f);
                }
                tm2d_mul(&rn_drv_cache[a], &lsum, &R_drv[a]);
            }
        }

        for (int s_deg = 0; s_deg <= K; s_deg++) {
            for (int b = 0; b <= s_deg; b++) {
                int a = s_deg - b;
                tm2d prod, sum;
                tm2d_mul(&R_drv[a], &T_sum[b], &prod);
                int idx = t2d_tm_idx(a, b);
                tm2d_add(&W_pol.c[idx], &prod, &sum);
                W_pol.c[idx] = sum;
            }
        }
    }

    /* 3) Single Polar -> Cartesian composition for non-harmonic terms + exact harmonic jet! */
    if (any_nonharm) {
        t2d_tm dr = tr, dth = tth;
        tm2d_zero(&dr.c[0], P);
        tm2d_zero(&dth.c[0], P);
        compose_t2d_tm_2d(&W_pol, &dr, &dth, K, W_out);
        t2d_tm_add(W_out, &W_harm, W_out, K);
    } else {
        *W_out = W_harm;
    }

    free(cm_c); free(sm_c);
}

static inline void eval_ltps_t2d_tm(const ltps_iv_t *s, const tm2d *x0, const tm2d *y0,
                                    int K, t2d_tm *W_out) {
    eval_ltps_t2d_tm_ex(s, x0, y0, NULL, NULL, NULL, K, W_out);
}

/* ============================================================================
 * 2. Exact Krawczyk-Certified Implicit SO(3) Corner Reparameterization
 * ============================================================================ */
typedef struct {
    ddiv u0, v0, h0;
    ddiv M[2][2];
    ddiv c0, inv_c0;
    ddiv gu, gv;
    ddiv ax, ay;
    const ltps_iv_t *w_sec;
} corner_so3_iv_t;

/* Strip all interval radii & remainders of a tm2d to get a pure midpoint polynomial! */
static inline void tm2d_midpoint_poly(const tm2d *a, tm2d *out) {
    int P = a->P, n = tm2d_len(P);
    out->P = P;
    for (int i = 0; i < n; i++) out->c[i] = ddiv_make(a->c[i].hi, a->c[i].lo, 0.0);
    out->rem = 0.0;
}

/* Exact Krawczyk-certified implicit SO(3) corner evaluation in `t2d_tm(K)`!
 * When hint != NULL (polar active corner): works in O(1) scaled s_hat = s / r with exact
 * du = r*ct, dv = r*st and entire exp(nu*xi) factorization (zero u - u0 cancellation!).
 * Returns 1 on certified success, 0 on Krawczyk failure (box too wide -> caller splits). */
static int eval_corner_so3_t2d_tm_ex(const corner_so3_iv_t *cs,
                                     const tm2d *u, const tm2d *v,
                                     const polar_hint_t *hint, int K,
                                     t2d_tm *h_out) {
    int P = u->P;
    tm2d du, dv, p1, p2, tx, ty;
    if (hint) {
        tm2d_mul(hint->r_tm, hint->ct, &du);
        tm2d_mul(hint->r_tm, hint->st, &dv);
        /* Scaled O(1) tx_hat = M00*ct + M01*st, ty_hat = M10*ct + M11*st */
        tm2d_scale(hint->ct, cs->M[0][0], &p1); tm2d_scale(hint->st, cs->M[0][1], &p2); tm2d_add(&p1, &p2, &tx);
        tm2d_scale(hint->ct, cs->M[1][0], &p1); tm2d_scale(hint->st, cs->M[1][1], &p2); tm2d_add(&p1, &p2, &ty);
    } else {
        du = *u; dv = *v;
        du.c[0] = ddiv_sub(du.c[0], cs->u0);
        dv.c[0] = ddiv_sub(dv.c[0], cs->v0);
        tm2d_scale(&du, cs->M[0][0], &p1); tm2d_scale(&dv, cs->M[0][1], &p2); tm2d_add(&p1, &p2, &tx);
        tm2d_scale(&du, cs->M[1][0], &p1); tm2d_scale(&dv, cs->M[1][1], &p2); tm2d_add(&p1, &p2, &ty);
    }

    /* Step A: Fast P=0 center warm-start + <= 4 midpoint-poly Newton steps in tm2d!
     * Note: when hint != NULL, s0 represents s_hat = s / r (O(r^{0.643})); else s itself! */
    tm2d s0;
    tm2d_zero(&s0, P);
    {
        tm2d tx0, ty0, s_pt, xi_pt, r_pt, invr_pt;
        tm2d_const(&tx0, ddiv_make(tx.c[0].hi, tx.c[0].lo, 0.0), 0);
        tm2d_const(&ty0, ddiv_make(ty.c[0].hi, ty.c[0].lo, 0.0), 0);
        if (hint) {
            ddiv xic = ddiv_make(hint->xi_tm->c[0].hi, hint->xi_tm->c[0].lo, 0.0);
            tm2d_const(&xi_pt, xic, 0);
            tm2d_const(&r_pt, ddiv_exp(xic), 0);
            tm2d_const(&invr_pt, ddiv_exp(ddiv_neg(xic)), 0);
        }
        tm2d_zero(&s_pt, 0);
        for (int it = 0; it < 5; it++) {
            tm2d ax_s, ay_s, xc, yc, w, wx, wy, f, fp, inv_fp, step, sn;
            tm2d_scale(&s_pt, cs->ax, &ax_s); tm2d_sub(&tx0, &ax_s, &xc);
            tm2d_scale(&s_pt, cs->ay, &ay_s); tm2d_sub(&ty0, &ay_s, &yc);
            if (hint) {
                eval_ltps_val_grad_tm_ex(cs->w_sec, &xc, &yc, &xi_pt, &r_pt, &invr_pt, &w, &wx, &wy);
                tm2d w_hat; tm2d_mul(&w, &invr_pt, &w_hat);
                tm2d_sub(&s_pt, &w_hat, &f);
            } else {
                eval_ltps_val_grad_tm(cs->w_sec, &xc, &yc, &w, &wx, &wy);
                tm2d_sub(&s_pt, &w, &f);
            }
            tm2d_scale(&wx, cs->ax, &p1); tm2d_scale(&wy, cs->ay, &p2); tm2d_add(&p1, &p2, &fp);
            fp.c[0] = ddiv_add(fp.c[0], ddiv_one());
            if (!tm2d_nonzero(&fp)) return 0;
            tm2d_inv(&fp, &inv_fp); tm2d_mul(&f, &inv_fp, &step);
            tm2d_sub(&s_pt, &step, &sn); tm2d_midpoint_poly(&sn, &s_pt);
            if (ddiv_abs_ub(step.c[0]) < 1e-26) break;
        }
        s0.c[0] = s_pt.c[0];
    }
    for (int it = 0; it < 4; it++) {
        tm2d ax_s, ay_s, xc, yc, w, wx, wy, f, fp, inv_fp, step, s_next;
        tm2d_scale(&s0, cs->ax, &ax_s); tm2d_sub(&tx, &ax_s, &xc);
        tm2d_scale(&s0, cs->ay, &ay_s); tm2d_sub(&ty, &ay_s, &yc);
        if (hint) {
            eval_ltps_val_grad_tm_ex(cs->w_sec, &xc, &yc, hint->xi_tm, hint->r_tm, hint->inv_r, &w, &wx, &wy);
            tm2d w_hat; tm2d_mul(&w, hint->inv_r, &w_hat);
            tm2d_sub(&s0, &w_hat, &f);
        } else {
            eval_ltps_val_grad_tm(cs->w_sec, &xc, &yc, &w, &wx, &wy);
            tm2d_sub(&s0, &w, &f);
        }
        tm2d_scale(&wx, cs->ax, &p1); tm2d_scale(&wy, cs->ay, &p2); tm2d_add(&p1, &p2, &fp);
        fp.c[0] = ddiv_add(fp.c[0], ddiv_one());
        if (!tm2d_nonzero(&fp)) return 0;
        tm2d_inv(&fp, &inv_fp);
        tm2d_mul(&f, &inv_fp, &step);
        tm2d_sub(&s0, &step, &s_next);
        tm2d_midpoint_poly(&s_next, &s0);
        double max_c = 0.0;
        int n_p = tm2d_len(P);
        for (int i = 0; i < n_p; i++) {
            double v = ddiv_abs_ub(step.c[i]);
            if (v > max_c) max_c = v;
        }
        if (max_c < 1e-26) break;
    }

    /* Step B: Rigorous Banach fixed-point certification of s* (or s_hat*) in s0 + [-R_s, +R_s]!
     * Both F(s) = w(tx - ax*s, ty - ay*s) and F_hat(s_hat) = r^{-1} w(r(txh - ax*sh), r(tyh - ay*sh))
     * have IDENTICAL derivative F' = -(ax*wx + ay*wy) with |F'| <= 0.25 < 1! */
    tm2d ax_s0, ay_s0, x0, y0, w0, res0;
    tm2d_scale(&s0, cs->ax, &ax_s0); tm2d_sub(&tx, &ax_s0, &x0);
    tm2d_scale(&s0, cs->ay, &ay_s0); tm2d_sub(&ty, &ay_s0, &y0);
    if (hint) {
        eval_ltps_val_grad_tm_ex(cs->w_sec, &x0, &y0, hint->xi_tm, hint->r_tm, hint->inv_r, &w0, NULL, NULL);
        tm2d w0_hat; tm2d_mul(&w0, hint->inv_r, &w0_hat);
        tm2d_sub(&s0, &w0_hat, &res0);
    } else {
        eval_ltps_val_grad_tm(cs->w_sec, &x0, &y0, &w0, NULL, NULL);
        tm2d_sub(&s0, &w0, &res0);
    }
    double res_ub = tm2d_abs_ub(&res0);

    double R_s = ddiv_up_add(ddiv_up_mul(4.0, res_ub), 1e-30);
    tm2d s_cert = s0;
    int ok = 0;
    for (int tr_i = 0; tr_i < 6; tr_i++) {
        s_cert = s0;
        s_cert.rem = R_s;
        tm2d ax_sb, ay_sb, xb, yb, wb, wxb, wyb, dF;
        tm2d_scale(&s_cert, cs->ax, &ax_sb); tm2d_sub(&tx, &ax_sb, &xb);
        tm2d_scale(&s_cert, cs->ay, &ay_sb); tm2d_sub(&ty, &ay_sb, &yb);
        if (hint) eval_ltps_val_grad_tm_ex(cs->w_sec, &xb, &yb, hint->xi_tm, hint->r_tm, hint->inv_r, &wb, &wxb, &wyb);
        else      eval_ltps_val_grad_tm(cs->w_sec, &xb, &yb, &wb, &wxb, &wyb);
        tm2d_scale(&wxb, cs->ax, &p1); tm2d_scale(&wyb, cs->ay, &p2); tm2d_add(&p1, &p2, &dF);
        double lip_ub = tm2d_abs_ub(&dF);
        if (lip_ub < 0.85) {
            double req = ddiv_up_div(res_ub, ddiv_dn_sub(1.0, lip_ub));
            if (req <= R_s) {
                s_cert.rem = req; /* tighten to exact Banach radius! */
                ok = 1;
                break;
            }
            R_s = ddiv_up_mul(2.0, req);
        } else {
            return 0;
        }
    }
    if (!ok) return 0;

    tm2d s_phys;
    if (hint) tm2d_mul(hint->r_tm, &s_cert, &s_phys);
    else      s_phys = s_cert;

    if (K == 0) {
        t2d_tm_zero(h_out, 0, P);
        tm2d lin, tmp;
        tm2d_scale(&du, cs->gu, &p1); tm2d_scale(&dv, cs->gv, &p2); tm2d_add(&p1, &p2, &lin);
        lin.c[0] = ddiv_add(lin.c[0], cs->h0);
        tm2d_scale(&s_phys, cs->inv_c0, &tmp);
        tm2d_add(&lin, &tmp, &h_out->c[0]);
        return 1;
    }

    /* Step C: Evaluate exact `t2d_tm(K)` of w_sec ONCE at certified (x*, y*)! */
    tm2d ax_sc, ay_sc, x_cert, y_cert;
    tm2d_scale(&s_cert, cs->ax, &ax_sc); tm2d_sub(&tx, &ax_sc, &x_cert);
    tm2d_scale(&s_cert, cs->ay, &ay_sc); tm2d_sub(&ty, &ay_sc, &y_cert);
    t2d_tm W;
    if (hint) eval_ltps_t2d_tm_ex(cs->w_sec, &x_cert, &y_cert, hint->xi_tm, hint->r_tm, hint->inv_r, K, &W);
    else      eval_ltps_t2d_tm(cs->w_sec, &x_cert, &y_cert, K, &W);

    /* Exact 4-stage algebraic implicit differentiation (k = 1..K):
     *   (1 + ax*W10 + ay*W01) * ds = (W10*M00 + W01*M10) du + (W10*M01 + W01*M11) dv
     *                              + sum_{2 <= a+b <= K} W[a,b] * (dx)^a (dy)^b
     * where dx = dtx - ax*ds, dy = dty - ay*ds; at order k, RHS depends ONLY on orders < k! */
    tm2d D, inv_D;
    tm2d_scale(&W.c[1], cs->ax, &p1); tm2d_scale(&W.c[2], cs->ay, &p2); tm2d_add(&p1, &p2, &D);
    D.c[0] = ddiv_add(D.c[0], ddiv_one());
    if (!tm2d_nonzero(&D)) return 0;
    tm2d_inv(&D, &inv_D);

    t2d_tm ds, dtx, dty;
    t2d_tm_zero(&ds, K, P);
    t2d_tm_zero(&dtx, K, P); tm2d_const(&dtx.c[1], cs->M[0][0], P); tm2d_const(&dtx.c[2], cs->M[0][1], P);
    t2d_tm_zero(&dty, K, P); tm2d_const(&dty.c[1], cs->M[1][0], P); tm2d_const(&dty.c[2], cs->M[1][1], P);

    /* Order k = 1 */
    {
        tm2d nu, nv;
        tm2d_scale(&W.c[1], cs->M[0][0], &p1); tm2d_scale(&W.c[2], cs->M[1][0], &p2); tm2d_add(&p1, &p2, &nu);
        tm2d_scale(&W.c[1], cs->M[0][1], &p1); tm2d_scale(&W.c[2], cs->M[1][1], &p2); tm2d_add(&p1, &p2, &nv);
        tm2d_mul(&nu, &inv_D, &ds.c[1]);
        tm2d_mul(&nv, &inv_D, &ds.c[2]);
    }
    /* Orders k = 2..K */
    for (int k = 2; k <= K; k++) {
        t2d_tm dx, dy, dxp[T2D_TM_MAX_K + 1], dyp[T2D_TM_MAX_K + 1];
        t2d_tm t1, t2;
        t2d_tm_scale(&ds, ddiv_neg(cs->ax), &t1, k - 1);
        t2d_tm_add(&dtx, &t1, &dx, k - 1);
        t2d_tm_scale(&ds, ddiv_neg(cs->ay), &t2, k - 1);
        t2d_tm_add(&dty, &t2, &dy, k - 1);
        /* Pad dx, dy to order k with 0 in degree-k slots (since deg>=2 terms only read <= k-1!) */
        dx.K = k; dy.K = k;
        for (int b = 0; b <= k; b++) {
            tm2d_zero(&dx.c[t2d_tm_idx(k - b, b)], P);
            tm2d_zero(&dy.c[t2d_tm_idx(k - b, b)], P);
        }
        t2d_tm_const_ddiv(&dxp[0], ddiv_one(), k, P);
        t2d_tm_const_ddiv(&dyp[0], ddiv_one(), k, P);
        for (int m = 1; m <= k; m++) {
            t2d_tm_mul(&dxp[m - 1], &dx, &dxp[m], k);
            t2d_tm_mul(&dyp[m - 1], &dy, &dyp[m], k);
        }
        /* Accumulate ONLY degree-k slots of sum_{2 <= a+b <= k} W[a,b] * dx^a * dy^b */
        tm2d rhs_k[T2D_TM_MAX_K + 1];
        for (int b = 0; b <= k; b++) tm2d_zero(&rhs_k[b], P);
        for (int s = 2; s <= k; s++) {
            for (int bb = 0; bb <= s; bb++) {
                int aa = s - bb;
                const tm2d *wc = &W.c[t2d_tm_idx(aa, bb)];
                if (bb == 0) {
                    for (int b = 0; b <= k; b++) {
                        tm2d term, sum;
                        tm2d_mul(wc, &dxp[aa].c[t2d_tm_idx(k - b, b)], &term);
                        tm2d_add(&rhs_k[b], &term, &sum);
                        rhs_k[b] = sum;
                    }
                } else if (aa == 0) {
                    for (int b = 0; b <= k; b++) {
                        tm2d term, sum;
                        tm2d_mul(wc, &dyp[bb].c[t2d_tm_idx(k - b, b)], &term);
                        tm2d_add(&rhs_k[b], &term, &sum);
                        rhs_k[b] = sum;
                    }
                } else {
                    /* Only compute degree-k slots of dxp[aa] * dyp[bb]! (min deg of dxp[aa] is aa, dyp[bb] is bb) */
                    tm2d degk[T2D_TM_MAX_K + 1];
                    for (int b = 0; b <= k; b++) tm2d_zero(&degk[b], P);
                    for (int s1 = aa; s1 <= k - bb; s1++) {
                        int s2 = k - s1;
                        for (int b1 = 0; b1 <= s1; b1++) {
                            const tm2d *ca = &dxp[aa].c[t2d_tm_idx(s1 - b1, b1)];
                            for (int b2 = 0; b2 <= s2; b2++) {
                                tm2d prod, sum;
                                tm2d_mul(ca, &dyp[bb].c[t2d_tm_idx(s2 - b2, b2)], &prod);
                                tm2d_add(&degk[b1 + b2], &prod, &sum);
                                degk[b1 + b2] = sum;
                            }
                        }
                    }
                    for (int b = 0; b <= k; b++) {
                        tm2d term, sum;
                        tm2d_mul(wc, &degk[b], &term);
                        tm2d_add(&rhs_k[b], &term, &sum);
                        rhs_k[b] = sum;
                    }
                }
            }
        }
        for (int b = 0; b <= k; b++) {
            tm2d_mul(&rhs_k[b], &inv_D, &ds.c[t2d_tm_idx(k - b, b)]);
        }
    }

    /* h_out = h0 + gu*du + gv*dv + inv_c0 * (s_phys + ds) */
    t2d_tm_scale(&ds, cs->inv_c0, h_out, K);
    tm2d lin, sc_s;
    tm2d_scale(&du, cs->gu, &p1); tm2d_scale(&dv, cs->gv, &p2); tm2d_add(&p1, &p2, &lin);
    lin.c[0] = ddiv_add(lin.c[0], cs->h0);
    tm2d_scale(&s_phys, cs->inv_c0, &sc_s);
    tm2d_add(&lin, &sc_s, &h_out->c[0]);
    h_out->c[1].c[0] = ddiv_add(h_out->c[1].c[0], cs->gu);
    h_out->c[2].c[0] = ddiv_add(h_out->c[2].c[0], cs->gv);
    return 1;
}

static inline int eval_corner_so3_t2d_tm(const corner_so3_iv_t *cs,
                                         const tm2d *u, const tm2d *v, int K,
                                         t2d_tm *h_out) {
    return eval_corner_so3_t2d_tm_ex(cs, u, v, NULL, K, h_out);
}

/* ============================================================================
 * 3. Complete A15_RECT48_Y3REG Context & Exact Face Evaluator in `t2d_tm(K)`
 * ============================================================================ */
typedef struct {
    int face_id;
    int n_rings;
    ddiv xi0, dxi, delta, bulk_a, xiM, inv_2delta;
    ddiv gamma_scale;
    int r_pow;
    ddiv u_mid, u_rad, v_rad;
    int n_bulk, max_i, max_j;
    int *bulk_i, *bulk_j;
    ddiv c0_param;
    ddiv rot_c[3], rot_s[3], th_half[3];
    int *ring_off, *ring_cnt, *ring_a, *ring_b;
    int n_total;
    ddiv *coeffs;
} face_ring_iv_t;

typedef struct {
    ddiv ak, bk, si, om24, om16, dp;
    ddiv E1_U[3], E1_V[3], N1_0[3], O1[3];
    ddiv E2_U[3], E2_V[3], N2_0[3], O2[3];
    ltps_iv_t ltps_f1[3], ltps_f2[3];
    corner_so3_iv_t f1_c[3], f2_c[3];
    face_ring_iv_t fspec[2];
} g20a2a_ctx_t;

static ddiv ddiv_vec3_dot(const ddiv a[3], const ddiv b[3]) {
    return ddiv_add(ddiv_add(ddiv_mul(a[0], b[0]), ddiv_mul(a[1], b[1])), ddiv_mul(a[2], b[2]));
}

static void ddiv_vec3_cross(const ddiv a[3], const ddiv b[3], ddiv out[3]) {
    out[0] = ddiv_sub(ddiv_mul(a[1], b[2]), ddiv_mul(a[2], b[1]));
    out[1] = ddiv_sub(ddiv_mul(a[2], b[0]), ddiv_mul(a[0], b[2]));
    out[2] = ddiv_sub(ddiv_mul(a[0], b[1]), ddiv_mul(a[1], b[0]));
}

static void ddiv_vec3_unit(ddiv v[3]) {
    ddiv inv = ddiv_inv(ddiv_sqrt(ddiv_vec3_dot(v, v)));
    for (int m = 0; m < 3; m++) v[m] = ddiv_mul(v[m], inv);
}

static void build_sector_frame_iv(const ddiv rays[4][3], int i, int j, ddiv b[3], ddiv w[3], ddiv n[3]) {
    for (int m = 0; m < 3; m++) {
        b[m] = ddiv_add(rays[i][m], rays[j][m]);
        w[m] = ddiv_sub(rays[j][m], rays[i][m]);
    }
    ddiv_vec3_unit(b); ddiv_vec3_unit(w);
    ddiv_vec3_cross(b, w, n); ddiv_vec3_unit(n);
}

static void init_corner_so3_iv(corner_so3_iv_t *out,
                               const ddiv pt[3], const ddiv b[3], const ddiv w[3], const ddiv n[3],
                               const ddiv Eu[3], const ddiv Ev[3], const ddiv N0[3], const ddiv Of[3],
                               const ltps_iv_t *w_sec) {
    ddiv D[3] = {ddiv_sub(pt[0], Of[0]), ddiv_sub(pt[1], Of[1]), ddiv_sub(pt[2], Of[2])};
    out->u0 = ddiv_vec3_dot(D, Eu);
    out->v0 = ddiv_vec3_dot(D, Ev);
    out->h0 = ddiv_vec3_dot(D, N0);
    ddiv P00 = ddiv_vec3_dot(b, Eu), P01 = ddiv_vec3_dot(w, Eu);
    ddiv P10 = ddiv_vec3_dot(b, Ev), P11 = ddiv_vec3_dot(w, Ev);
    ddiv inv_det = ddiv_inv(ddiv_sub(ddiv_mul(P00, P11), ddiv_mul(P01, P10)));
    out->M[0][0] = ddiv_mul(P11, inv_det); out->M[0][1] = ddiv_mul(ddiv_neg(P01), inv_det);
    out->M[1][0] = ddiv_mul(ddiv_neg(P10), inv_det); out->M[1][1] = ddiv_mul(P00, inv_det);
    out->c0 = ddiv_vec3_dot(n, N0);
    out->inv_c0 = ddiv_inv(out->c0);
    ddiv au = ddiv_vec3_dot(n, Eu), av = ddiv_vec3_dot(n, Ev);
    out->gu = ddiv_neg(ddiv_mul(au, out->inv_c0));
    out->gv = ddiv_neg(ddiv_mul(av, out->inv_c0));
    out->ax = ddiv_add(ddiv_mul(out->M[0][0], au), ddiv_mul(out->M[0][1], av));
    out->ay = ddiv_add(ddiv_mul(out->M[1][0], au), ddiv_mul(out->M[1][1], av));
    out->w_sec = w_sec;
}

static inline void iv_ring_bounds(const face_ring_iv_t *cfg, int k,
                                  ddiv *alo, ddiv *ahi, ddiv *blo, ddiv *bhi) {
    int M = cfg->n_rings;
    ddiv xk = ddiv_add(cfg->xi0, ddiv_mul_d(cfg->dxi, (double)k));
    ddiv xk1 = ddiv_add(cfg->xi0, ddiv_mul_d(cfg->dxi, (double)(k + 1)));
    ddiv d = cfg->delta, d2 = ddiv_ldexp(d, 1);
    if (k == 0) { *alo = xk; *ahi = ddiv_add(xk, d2); }
    else        { *alo = ddiv_sub(xk, d); *ahi = ddiv_add(xk, d); }
    if (k == M - 1) { *blo = ddiv_sub(xk1, d2); *bhi = xk1; }
    else            { *blo = ddiv_sub(xk1, d); *bhi = ddiv_add(xk1, d); }
}

/* Zero-wrapping exact shifted-Chebyshev 2D evaluator in 106-bit `ddiv` + `tm2d(P)`!
 * Given sparse terms (idx_i[m], idx_j[m], coeff[m]) for sum c_{i,j} T_i(su) T_j(sv),
 * computes exact shifted polynomial B = U^T C V around (su0, sv0) with ZERO recurrence wrapping,
 * then builds exact (1/(a!b!)) * inv_ur^a * inv_vr^b * d_{su}^a d_{sv}^b sum in `t2d_tm(K)`! */
static void eval_cheb2d_shifted_t2d_tm(int n_terms, const int *idx_i, const int *idx_j, const ddiv *coeffs,
                                       int mi, int mj, const tm2d *su, const tm2d *sv,
                                       ddiv inv_ur, ddiv inv_vr, int K, t2d_tm *out) {
    int P = su->P;
    t2d_tm_zero(out, K, P);
    if (n_terms == 0) return;

    ddiv su0 = ddiv_make(su->c[0].hi, su->c[0].lo, 0.0);
    ddiv sv0 = ddiv_make(sv->c[0].hi, sv->c[0].lo, 0.0);
    tm2d du = *su, dv = *sv;
    du.c[0] = ddiv_sub(du.c[0], su0);
    dv.c[0] = ddiv_sub(dv.c[0], sv0);
    double Du = tm2d_abs_ub(&du), Dv = tm2d_abs_ub(&dv);

    int si = mi + 1, sj = mj + 1;
    ddiv *U = (ddiv *)calloc((size_t)si * si, sizeof(ddiv));
    ddiv *V = (ddiv *)calloc((size_t)sj * sj, sizeof(ddiv));
    U[0] = ddiv_one();
    if (mi >= 1) { U[si + 0] = su0; U[si + 1] = ddiv_one(); }
    ddiv two_su0 = ddiv_ldexp(su0, 1);
    for (int i = 2; i <= mi; i++) {
        for (int k = 0; k <= i; k++) {
            ddiv t1 = ddiv_sub(ddiv_mul(two_su0, U[(i - 1) * si + k]), U[(i - 2) * si + k]);
            if (k > 0) t1 = ddiv_add(t1, ddiv_ldexp(U[(i - 1) * si + (k - 1)], 1));
            U[i * si + k] = t1;
        }
    }
    V[0] = ddiv_one();
    if (mj >= 1) { V[sj + 0] = sv0; V[sj + 1] = ddiv_one(); }
    ddiv two_sv0 = ddiv_ldexp(sv0, 1);
    for (int j = 2; j <= mj; j++) {
        for (int k = 0; k <= j; k++) {
            ddiv t1 = ddiv_sub(ddiv_mul(two_sv0, V[(j - 1) * sj + k]), V[(j - 2) * sj + k]);
            if (k > 0) t1 = ddiv_add(t1, ddiv_ldexp(V[(j - 1) * sj + (k - 1)], 1));
            V[j * sj + k] = t1;
        }
    }

    /* Contract S[i][q] = sum_j C[i,j] * V[j][q] (sparse!), then B[p][q] = sum_i U[i][p] * S[i][q] */
    ddiv *S = (ddiv *)calloc((size_t)si * sj, sizeof(ddiv));
    int *max_q_i = (int *)malloc((size_t)si * sizeof(int));
    for (int i = 0; i < si; i++) max_q_i[i] = -1;
    for (int m = 0; m < n_terms; m++) {
        int ii = idx_i[m], jj = idx_j[m];
        ddiv c = coeffs[m];
        if (jj > max_q_i[ii]) max_q_i[ii] = jj;
        ddiv *Srow = S + (size_t)ii * sj;
        const ddiv *Vrow = V + (size_t)jj * sj;
        for (int q = 0; q <= jj; q++) Srow[q] = ddiv_add(Srow[q], ddiv_mul(c, Vrow[q]));
    }
    ddiv *B = (ddiv *)calloc((size_t)si * sj, sizeof(ddiv));
    for (int i = 0; i <= mi; i++) {
        if (max_q_i[i] < 0) continue;
        const ddiv *Urow = U + (size_t)i * si;
        const ddiv *Srow = S + (size_t)i * sj;
        int mq = max_q_i[i];
        for (int p = 0; p <= i; p++) {
            ddiv uip = Urow[p];
            if (uip.hi == 0.0 && uip.lo == 0.0 && uip.rad == 0.0) continue;
            ddiv *Brow = B + (size_t)p * sj;
            for (int q = 0; q <= mq; q++) Brow[q] = ddiv_add(Brow[q], ddiv_mul(uip, Srow[q]));
        }
    }

    /* Precompute tm2d monomials mon[idx(pa, qb)] = du^pa * dv^qb for pa + qb <= P! */
    int lenP = tm2d_len(P);
    tm2d *du_pw = (tm2d *)malloc((size_t)(P + 1) * sizeof(tm2d));
    tm2d *dv_pw = (tm2d *)malloc((size_t)(P + 1) * sizeof(tm2d));
    tm2d_const(&du_pw[0], ddiv_one(), P);
    tm2d_const(&dv_pw[0], ddiv_one(), P);
    for (int k = 1; k <= P; k++) {
        tm2d_mul(&du_pw[k - 1], &du, &du_pw[k]);
        tm2d_mul(&dv_pw[k - 1], &dv, &dv_pw[k]);
    }
    tm2d *mon = (tm2d *)malloc((size_t)lenP * sizeof(tm2d));
    for (int s_d = 0; s_d <= P; s_d++) {
        for (int qb = 0; qb <= s_d; qb++) {
            int pa = s_d - qb;
            int id = tm2d_idx(pa, qb);
            if (qb == 0) mon[id] = du_pw[pa];
            else if (pa == 0) mon[id] = dv_pw[qb];
            else tm2d_mul(&du_pw[pa], &dv_pw[qb], &mon[id]);
        }
    }

    /* Upper bounds Du^pa and Dv^qb */
    double *Du_pw = (double *)malloc((size_t)si * sizeof(double));
    double *Dv_pw = (double *)malloc((size_t)sj * sizeof(double));
    Du_pw[0] = 1.0; for (int k = 1; k <= mi; k++) Du_pw[k] = ddiv_up_mul(Du_pw[k - 1], Du);
    Dv_pw[0] = 1.0; for (int k = 1; k <= mj; k++) Dv_pw[k] = ddiv_up_mul(Dv_pw[k - 1], Dv);

    /* Exact binomial table binom(n, k) for k = 0..4, n = 0..max(mi,mj) */
    int mn = (mi > mj) ? mi : mj;
    double *bin = (double *)calloc((size_t)(mn + 1) * 5, sizeof(double));
    for (int n = 0; n <= mn; n++) {
        bin[n * 5 + 0] = 1.0;
        for (int k = 1; k <= 4 && k <= n; k++)
            bin[n * 5 + k] = bin[(n - 1) * 5 + (k - 1)] + bin[(n - 1) * 5 + k];
    }

    ddiv pu[5], pv[5];
    pu[0] = ddiv_one(); pv[0] = ddiv_one();
    for (int k = 1; k <= K; k++) {
        pu[k] = ddiv_mul(pu[k - 1], inv_ur);
        pv[k] = ddiv_mul(pv[k - 1], inv_vr);
    }

    for (int s_d = 0; s_d <= K; s_d++) {
        for (int b = 0; b <= s_d; b++) {
            int a = s_d - b;
            tm2d acc; tm2d_zero(&acc, P);
            double tail = 0.0;
            for (int p = a; p <= mi; p++) {
                double bp = bin[p * 5 + a];
                int pa = p - a;
                const ddiv *Brow = B + (size_t)p * sj;
                for (int q = b; q <= mj; q++) {
                    ddiv bpq = Brow[q];
                    if (bpq.hi == 0.0 && bpq.lo == 0.0 && bpq.rad == 0.0) continue;
                    int qb = q - b;
                    double bf = bp * bin[q * 5 + b]; /* exact integer < 2^53! */
                    if (pa + qb <= P) {
                        tm2d_axpy(&acc, &mon[tm2d_idx(pa, qb)], ddiv_mul_d(bpq, bf));
                    } else {
                        double t = ddiv_up_mul(ddiv_up_mul(ddiv_abs_ub(bpq), bf),
                                               ddiv_up_mul(Du_pw[pa], Dv_pw[qb]));
                        tail = ddiv_up_add(tail, t);
                    }
                }
            }
            acc.rem = ddiv_up_add(acc.rem, tail);
            ddiv sc = ddiv_mul(pu[a], pv[b]);
            tm2d_scale(&acc, sc, &out->c[t2d_tm_idx(a, b)]);
        }
    }

    free(U); free(V); free(S); free(max_q_i); free(B);
    free(du_pw); free(dv_pw); free(mon); free(Du_pw); free(Dv_pw); free(bin);
}

static void eval_bulk_rect_t2d_tm(const face_ring_iv_t *cfg, const tm2d *u, const tm2d *v,
                                  int K, t2d_tm *out) {
    if (cfg->n_bulk == 0) { t2d_tm_zero(out, K, u->P); return; }
    ddiv inv_ur = ddiv_inv(cfg->u_rad), inv_vr = ddiv_inv(cfg->v_rad);
    tm2d su = *u, sv = *v;
    su.c[0] = ddiv_sub(su.c[0], cfg->u_mid);
    tm2d_scale(&su, inv_ur, &su);
    tm2d_scale(&sv, inv_vr, &sv);
    eval_cheb2d_shifted_t2d_tm(cfg->n_bulk, cfg->bulk_i, cfg->bulk_j, cfg->coeffs,
                               cfg->max_i, cfg->max_j, &su, &sv, inv_ur, inv_vr, K, out);
}

/* Exact C^{4,1} clamped smoothstep5:
 *   S(t) = 0 for t <= 0,  t^5*(126 - 420*t + 540*t^2 - 315*t^3 + 70*t^4) for 0 <= t <= 1,  1 for t >= 1.
 * Soundly encloses S(tt) and all partial derivatives up to order K <= 4 even when tt straddles
 * the C^{4,1} knots t = 0 or t = 1 by <= 0.01 (returns 0 only if straddle width > 0.01). */
static void ddiv_s5_derivs_on_0_hi(double hi, ddiv out_dk_over_fact[5]) {
    /* Exact hull [0, hi]: mid = 0.5*hi, rad = max(hi - mid, mid) rounded up safely! */
    double mid = 0.5 * hi;
    double rad = ddiv_up_add(maxd(ddiv_up_add(hi, -mid), mid), 1e-300);
    ddiv t = ddiv_make(mid, 0.0, rad);
    ddiv t2 = ddiv_mul(t, t), t3 = ddiv_mul(t2, t), t4 = ddiv_mul(t2, t2), t5 = ddiv_mul(t4, t);
    /* S(t)/0! = t^5 * (126 - 420 t + 540 t^2 - 315 t^3 + 70 t^4) */
    ddiv p0 = ddiv_add(ddiv_from_d(126.0), ddiv_mul(t, ddiv_add(ddiv_from_d(-420.0),
              ddiv_mul(t, ddiv_add(ddiv_from_d(540.0), ddiv_mul(t,
              ddiv_add(ddiv_from_d(-315.0), ddiv_mul_d(t, 70.0))))))));
    out_dk_over_fact[0] = ddiv_mul(t5, p0);
    /* S'(t)/1! = 630 t^4 (1 - t)^4 */
    ddiv omt = ddiv_sub(ddiv_one(), t);
    ddiv omt2 = ddiv_mul(omt, omt), omt4 = ddiv_mul(omt2, omt2);
    out_dk_over_fact[1] = ddiv_mul_d(ddiv_mul(t4, omt4), 630.0);
    /* S''(t)/2! = 1260 t^3 (1 - t)^3 (1 - 2t) */
    ddiv omt3 = ddiv_mul(omt2, omt);
    ddiv om2t = ddiv_sub(ddiv_one(), ddiv_ldexp(t, 1));
    out_dk_over_fact[2] = ddiv_mul_d(ddiv_mul(ddiv_mul(t3, omt3), om2t), 1260.0);
    /* S'''(t)/3! = 1260 t^2 - 8400 t^3 + 18900 t^4 - 17640 t^5 + 5880 t^6 */
    ddiv p3 = ddiv_add(ddiv_from_d(1260.0), ddiv_mul(t, ddiv_add(ddiv_from_d(-8400.0),
              ddiv_mul(t, ddiv_add(ddiv_from_d(18900.0), ddiv_mul(t,
              ddiv_add(ddiv_from_d(-17640.0), ddiv_mul_d(t, 5880.0))))))));
    out_dk_over_fact[3] = ddiv_mul(t2, p3);
    /* S^(4)(t)/4! = 630 t - 6300 t^2 + 18900 t^3 - 22050 t^4 + 8820 t^5 */
    ddiv p4 = ddiv_add(ddiv_from_d(630.0), ddiv_mul(t, ddiv_add(ddiv_from_d(-6300.0),
              ddiv_mul(t, ddiv_add(ddiv_from_d(18900.0), ddiv_mul(t,
              ddiv_add(ddiv_from_d(-22050.0), ddiv_mul_d(t, 8820.0))))))));
    out_dk_over_fact[4] = ddiv_mul(t, p4);
}

static int t2d_tm_clamped_smoothstep5(const t2d_tm *tt, t2d_tm *out, int K) {
    int P = tt->P;
    ddiv rng = tm2d_range(&tt->c[0]);
    double lo = ddiv_lo_d(rng), hi = ddiv_hi_d(rng);
    if (hi <= 0.0) { t2d_tm_zero(out, K, P); return 1; }
    if (lo >= 1.0) { t2d_tm_const_ddiv(out, ddiv_one(), K, P); return 1; }
    if (lo >= 0.0 && hi <= 1.0) { t2d_tm_smoothstep5(tt, out, K); return 1; }
    if (lo < 0.0 && hi > 0.0) {
        double neg_lo = ddiv_up_add(0.0, -lo);
        if (neg_lo < hi && neg_lo <= 1e-9 && hi <= 1.0) {
            /* Box lies in [0, 1] with microscopic <= 1e-9 rounding overhang below 0! */
            t2d_tm_smoothstep5(tt, out, K);
            ddiv dk[5];
            ddiv_s5_derivs_on_0_hi(neg_lo, dk);
            tm2d ek[T2D_TM_MAX_K + 1];
            for (int k = 0; k <= K; k++) {
                double eb = ddiv_up_mul(2.0, ddiv_abs_ub(dk[k]));
                tm2d_const(&ek[k], ddiv_make(0.0, 0.0, eb), P);
            }
            t2d_tm err_j;
            t2d_tm_compose_1d(tt, ek, &err_j, K);
            t2d_tm_add(out, &err_j, out, K);
            return 1;
        }
        double straddle_cap = (K <= 2) ? 0.04 : 1.0e-4;
        if (hi <= straddle_cap) {
            ddiv dk[5];
            ddiv_s5_derivs_on_0_hi(hi, dk);
            tm2d gk[T2D_TM_MAX_K + 1];
            for (int k = 0; k <= K; k++) tm2d_const(&gk[k], dk[k], P);
            t2d_tm_compose_1d(tt, gk, out, K);
            return 1;
        }
        return 0;
    }
    if (lo < 1.0 && hi > 1.0) {
        double s_hi = ddiv_up_add(1.0, -lo);
        double over = ddiv_up_add(hi, -1.0);
        if (over < s_hi && over <= 1e-9 && lo >= 0.0) {
            /* Box lies in [0, 1] with microscopic <= 1e-9 rounding overhang above 1! */
            t2d_tm_smoothstep5(tt, out, K);
            ddiv dk[5];
            ddiv_s5_derivs_on_0_hi(over, dk);
            tm2d ek[T2D_TM_MAX_K + 1];
            for (int k = 0; k <= K; k++) {
                double eb = ddiv_up_mul(2.0, ddiv_abs_ub(dk[k]));
                tm2d_const(&ek[k], ddiv_make(0.0, 0.0, eb), P);
            }
            t2d_tm err_j;
            t2d_tm_compose_1d(tt, ek, &err_j, K);
            t2d_tm_add(out, &err_j, out, K);
            return 1;
        }
        double straddle_cap = (K <= 2) ? 0.04 : 1.0e-4;
        if (s_hi <= straddle_cap) {
            ddiv dk[5];
            ddiv_s5_derivs_on_0_hi(s_hi, dk);
            tm2d gk[T2D_TM_MAX_K + 1];
            tm2d_const(&gk[0], ddiv_sub(ddiv_one(), dk[0]), P);
            for (int k = 1; k <= K; k++) {
                ddiv v = (k % 2 == 1) ? dk[k] : ddiv_neg(dk[k]);
                tm2d_const(&gk[k], v, P);
            }
            t2d_tm_compose_1d(tt, gk, out, K);
            return 1;
        }
        return 0;
    }
    return 0;
}

/* Evaluate COMPLETE surrogate h_f(u, v) in `t2d_tm(K)` on any smooth box (u, v)!
 * When hint != NULL (polar cell around hint->corner_idx): uses exact linear xi_tm,
 * entire exp(+-xi_tm) factorization, and complex-log polar spatial jets (zero knot overhang,
 * zero u - u0 cancellation, 10^10x tighter remainders!). */
static int eval_h_face_t2d_tm_ex(const g20a2a_ctx_t *ctx, int face_id,
                                 const tm2d *u, const tm2d *v,
                                 const polar_hint_t *hint, int K,
                                 t2d_tm *h_out) {
    int P = u->P;
    const face_ring_iv_t *cfg = &ctx->fspec[face_id];
    const corner_so3_iv_t *cs = (face_id == 0) ? ctx->f1_c : ctx->f2_c;
    double mir_sgn = (face_id == 0) ? 1.0 : -1.0;

    t2d_tm tu, tv;
    t2d_tm_var_u(&tu, u, K);
    t2d_tm_var_v(&tv, v, K);

    /* Classify box wrt all 3 corner balls (disjoint r_c <= r_out = exp(xiM))! */
    int active_corner = -1;
    int regime = 0; /* 0 = pure bulk, 1 = ramp-out / straddle, 2 = inner ring (xi <= bulk_a) */
    t2d_tm tr_act, txi_act, tth_act, tdx_act, tdy_act;
    double xi_lo_act = 0.0, xi_hi_act = 0.0;
    int has_polar_act = 0;

    double bulk_a_lo = ddiv_lo_d(cfg->bulk_a);
    double xiM_hi = ddiv_hi_d(cfg->xiM);

    for (int c = 0; c < 3; c++) {
        if (hint && c == hint->corner_idx) {
            ddiv xi_rng = tm2d_range(hint->xi_tm);
            double xlo = ddiv_lo_d(xi_rng), xhi = ddiv_hi_d(xi_rng);
            if (xlo >= xiM_hi) continue;
            if (xlo < -25.0) return 0;
            if (active_corner >= 0) return 0;
            active_corner = c;
            xi_lo_act = xlo; xi_hi_act = xhi;
            regime = (xhi <= bulk_a_lo) ? 2 : 1;
            t2d_tm_build_polar_jets(hint->xi_tm, hint->r_tm, hint->inv_r,
                                    hint->th_tm, hint->ct, hint->st, K,
                                    &txi_act, &tth_act, &tr_act);
            has_polar_act = 1;
            continue;
        }
        tm2d dx = *u, dy = *v, dx2, dy2, r2, r;
        dx.c[0] = ddiv_sub(dx.c[0], cs[c].u0);
        dy.c[0] = ddiv_sub(dy.c[0], cs[c].v0);
        tm2d_mul(&dx, &dx, &dx2); tm2d_mul(&dy, &dy, &dy2); tm2d_add(&dx2, &dy2, &r2);
        ddiv r2_rng = tm2d_range(&r2);
        if (!(ddiv_lo_d(r2_rng) > 0.0)) return 0; /* contains corner! */
        if (!(ddiv_lo_d(r2_rng) > 0.25 * ddiv_hi_d(r2_rng))) return 0; /* wide near-corner box -> bisect! */
        tm2d_sqrt(&r2, &r);
        if (!(ddiv_lo_d(tm2d_range(&r)) > 0.0)) return 0;
        tm2d xi;
        tm2d_log(&r, &xi);
        ddiv xi_rng = tm2d_range(&xi);
        double xlo = ddiv_lo_d(xi_rng), xhi = ddiv_hi_d(xi_rng);

        if (xlo >= xiM_hi) continue; /* strictly outside corner ball c! */
        if (xlo < -25.0) return 0;   /* inside microscopic cap r < 1.4e-11 -> handled analytically in mp.iv! */
        if (active_corner >= 0) return 0; /* balls must be disjoint! */
        active_corner = c;
        xi_lo_act = xlo; xi_hi_act = xhi;

        if (xhi <= bulk_a_lo) regime = 2;
        else regime = 1;

        tdx_act = tu; tdx_act.c[0].c[0] = ddiv_sub(tdx_act.c[0].c[0], cs[c].u0);
        tdy_act = tv; tdy_act.c[0].c[0] = ddiv_sub(tdy_act.c[0].c[0], cs[c].v0);
        t2d_tm dx2t, dy2t, r2t;
        t2d_tm_mul(&tdx_act, &tdx_act, &dx2t, K);
        t2d_tm_mul(&tdy_act, &tdy_act, &dy2t, K);
        t2d_tm_add(&dx2t, &dy2t, &r2t, K);
        t2d_tm_sqrt(&r2t, &tr_act, K);
        t2d_tm_log(&tr_act, &txi_act, K);
    }

    t2d_tm_zero(h_out, K, P);

    t2d_tm chi_bulk;
    if (regime == 0) {
        t2d_tm_const_ddiv(&chi_bulk, ddiv_one(), K, P);
    } else if (regime == 1) {
        t2d_tm tt = txi_act;
        tt.c[0].c[0] = ddiv_sub(tt.c[0].c[0], cfg->bulk_a);
        t2d_tm_scale(&tt, cfg->inv_2delta, &tt, K);
        if (!t2d_tm_clamped_smoothstep5(&tt, &chi_bulk, K)) return 0;
    }

    if (regime == 2) {
        if (!eval_corner_so3_t2d_tm_ex(&cs[active_corner], u, v, has_polar_act ? hint : NULL, K, h_out)) return 0;
    } else {
        t2d_tm s_other;
        t2d_tm_zero(&s_other, K, P);
        tm2d neg_v;
        tm2d_neg(v, &neg_v);
        for (int c = 0; c < 3; c++) {
            t2d_tm sc;
            const polar_hint_t *ch = (has_polar_act && c == active_corner) ? hint : NULL;
            if (!eval_corner_so3_t2d_tm_ex(&cs[c], u, v, ch, K, &sc)) return 0;
            if (regime == 1 && c == active_corner) t2d_tm_add(h_out, &sc, h_out, K);
            else t2d_tm_add(&s_other, &sc, &s_other, K);

            if (c >= 1) {
                t2d_tm sm;
                if (!eval_corner_so3_t2d_tm(&cs[c], u, &neg_v, K, &sm)) return 0;
                for (int s = 0; s <= K; s++) {
                    for (int b = 0; b <= s; b++) {
                        int idx = t2d_tm_idx(s - b, b);
                        double sgn = (b % 2 == 1) ? -mir_sgn : mir_sgn;
                        tm2d_axpy(&s_other.c[idx], &sm.c[idx], ddiv_from_d(sgn));
                    }
                }
            }
        }
        if (regime == 0) {
            t2d_tm_add(h_out, &s_other, h_out, K);
        } else {
            t2d_tm prod;
            t2d_tm_mul(&chi_bulk, &s_other, &prod, K);
            t2d_tm_add(h_out, &prod, h_out, K);
        }
    }

    if (regime == 0 || regime == 1) {
        t2d_tm pb;
        eval_bulk_rect_t2d_tm(cfg, u, v, K, &pb);
        if (regime == 0) {
            t2d_tm_add(h_out, &pb, h_out, K);
        } else {
            t2d_tm prod;
            t2d_tm_mul(&chi_bulk, &pb, &prod, K);
            t2d_tm_add(h_out, &prod, h_out, K);
        }
    }

    if (active_corner >= 0) {
        int c = active_corner;
        int M = cfg->n_rings;
        int act_k[4], n_act = 0;
        t2d_tm act_phi[4];
        for (int k = 0; k < M; k++) {
            ddiv alo, ahi, blo, bhi;
            iv_ring_bounds(cfg, k, &alo, &ahi, &blo, &bhi);
            if (xi_hi_act <= ddiv_lo_d(alo) || xi_lo_act >= ddiv_hi_d(bhi)) continue;
            t2d_tm phi_up, phi_dn, phi;
            int has_up = (xi_lo_act < ddiv_hi_d(ahi));
            int has_dn = (xi_hi_act > ddiv_lo_d(blo));
            if (has_up) {
                t2d_tm tt = txi_act;
                tt.c[0].c[0] = ddiv_sub(tt.c[0].c[0], alo);
                t2d_tm_scale(&tt, cfg->inv_2delta, &tt, K);
                if (!t2d_tm_clamped_smoothstep5(&tt, &phi_up, K)) return 0;
            }
            if (has_dn) {
                t2d_tm tt = txi_act, s5;
                tt.c[0].c[0] = ddiv_sub(tt.c[0].c[0], blo);
                t2d_tm_scale(&tt, cfg->inv_2delta, &tt, K);
                if (!t2d_tm_clamped_smoothstep5(&tt, &s5, K)) return 0;
                t2d_tm_scale(&s5, ddiv_from_d(-1.0), &phi_dn, K);
                phi_dn.c[0].c[0] = ddiv_add(phi_dn.c[0].c[0], ddiv_one());
            }
            if (has_up && has_dn) t2d_tm_mul(&phi_up, &phi_dn, &phi, K);
            else if (has_up) phi = phi_up;
            else if (has_dn) phi = phi_dn;
            else t2d_tm_const_ddiv(&phi, ddiv_one(), K, P);
            act_k[n_act] = k;
            act_phi[n_act] = phi;
            n_act++;
        }
        if (n_act > 0) {
            t2d_tm hat_th, odd_pref;
            int has_odd = 0;
            if (c == 0 && face_id == 0) {
                t2d_tm cth, tmp;
                if (has_polar_act) {
                    tm2d gkc[T2D_TM_MAX_K + 1];
                    ddiv fact = ddiv_one();
                    for (int kk = 0; kk <= K; kk++) {
                        if (kk > 0) fact = ddiv_mul_d(fact, (double)kk);
                        ddiv invf = ddiv_inv(fact);
                        int rem4 = kk % 4;
                        tm2d dc;
                        if (rem4 == 0)      dc = *hint->ct;
                        else if (rem4 == 1) tm2d_neg(hint->st, &dc);
                        else if (rem4 == 2) tm2d_neg(hint->ct, &dc);
                        else                dc = *hint->st;
                        tm2d_scale(&dc, invf, &gkc[kk]);
                    }
                    t2d_tm_compose_1d(&tth_act, gkc, &cth, K);
                } else {
                    t2d_tm inv_r;
                    t2d_tm_inv(&tr_act, &inv_r, K);
                    t2d_tm_mul(&tdx_act, &inv_r, &cth, K);
                }
                ddiv sc = ddiv_div(ddiv_from_d(2.0), ddiv_sub(ddiv_one(), cfg->c0_param));
                tmp = cth; tmp.c[0].c[0] = ddiv_sub(tmp.c[0].c[0], cfg->c0_param);
                t2d_tm_scale(&tmp, sc, &hat_th, K);
                hat_th.c[0].c[0] = ddiv_sub(hat_th.c[0].c[0], ddiv_one());
            } else if (c == 0 && face_id == 1) {
                t2d_tm sth, sth2;
                if (has_polar_act) {
                    tm2d gks[T2D_TM_MAX_K + 1];
                    ddiv fact = ddiv_one();
                    for (int kk = 0; kk <= K; kk++) {
                        if (kk > 0) fact = ddiv_mul_d(fact, (double)kk);
                        ddiv invf = ddiv_inv(fact);
                        int rem4 = kk % 4;
                        tm2d ds;
                        if (rem4 == 0)      ds = *hint->st;
                        else if (rem4 == 1) ds = *hint->ct;
                        else if (rem4 == 2) tm2d_neg(hint->st, &ds);
                        else                tm2d_neg(hint->ct, &ds);
                        tm2d_scale(&ds, invf, &gks[kk]);
                    }
                    t2d_tm_compose_1d(&tth_act, gks, &sth, K);
                } else {
                    t2d_tm inv_r;
                    t2d_tm_inv(&tr_act, &inv_r, K);
                    t2d_tm_mul(&tdy_act, &inv_r, &sth, K);
                }
                t2d_tm_scale(&sth, ddiv_inv(cfg->c0_param), &odd_pref, K);
                t2d_tm_mul(&odd_pref, &odd_pref, &sth2, K);
                t2d_tm_scale(&sth2, ddiv_from_d(2.0), &hat_th, K);
                hat_th.c[0].c[0] = ddiv_sub(hat_th.c[0].c[0], ddiv_one());
                has_odd = 1;
            } else {
                t2d_tm th;
                if (has_polar_act) {
                    tm2d p1, p2, xl_h, yl_h;
                    tm2d_scale(hint->ct, cfg->rot_c[c], &p1);
                    tm2d_scale(hint->st, cfg->rot_s[c], &p2);
                    tm2d_sub(&p1, &p2, &xl_h);
                    tm2d_scale(hint->ct, cfg->rot_s[c], &p1);
                    tm2d_scale(hint->st, cfg->rot_c[c], &p2);
                    tm2d_add(&p1, &p2, &yl_h);
                    th = tth_act;
                    tm2d_atan2(&yl_h, &xl_h, &th.c[0]);
                } else {
                    t2d_tm p1, p2, xl, yl;
                    t2d_tm_scale(&tdx_act, cfg->rot_c[c], &p1, K);
                    t2d_tm_scale(&tdy_act, cfg->rot_s[c], &p2, K);
                    t2d_tm_sub(&p1, &p2, &xl, K);
                    t2d_tm_scale(&tdx_act, cfg->rot_s[c], &p1, K);
                    t2d_tm_scale(&tdy_act, cfg->rot_c[c], &p2, K);
                    t2d_tm_add(&p1, &p2, &yl, K);
                    t2d_tm_atan2(&yl, &xl, &th, K);
                }
                t2d_tm_scale(&th, ddiv_inv(cfg->th_half[c]), &hat_th, K);
            }

            for (int ai = 0; ai < n_act; ai++) {
                int k = act_k[ai];
                const t2d_tm *phi = &act_phi[ai];
                int rk = c * M + k;
                int off = cfg->ring_off[rk], cnt = cfg->ring_cnt[rk];
                if (cnt == 0) continue;
                ddiv alo, ahi, blo, bhi;
                iv_ring_bounds(cfg, k, &alo, &ahi, &blo, &bhi);

                ddiv xi_mid = ddiv_ldexp(ddiv_add(alo, bhi), -1);
                ddiv xi_half = ddiv_ldexp(ddiv_sub(bhi, alo), -1);
                ddiv r_mid = ddiv_exp(xi_mid);
                ddiv r_sc = ddiv_pow(r_mid, cfg->gamma_scale);
                t2d_tm r_hat, r_pow_t, W;
                t2d_tm_scale(&tr_act, ddiv_inv(r_mid), &r_hat, K);
                t2d_tm_const_ddiv(&r_pow_t, ddiv_one(), K, P);
                for (int pw = 0; pw < cfg->r_pow; pw++) {
                    t2d_tm tmp; t2d_tm_mul(&r_pow_t, &r_hat, &tmp, K); r_pow_t = tmp;
                }
                t2d_tm_mul(phi, &r_pow_t, &W, K);
                t2d_tm_scale(&W, r_sc, &W, K);

                t2d_tm hat_xi = txi_act;
                hat_xi.c[0].c[0] = ddiv_sub(hat_xi.c[0].c[0], xi_mid);
                t2d_tm_scale(&hat_xi, ddiv_inv(xi_half), &hat_xi, K);

                int max_a = 0, max_b_k = 0;
                for (int m = 0; m < cnt; m++) {
                    if (cfg->ring_a[off + m] > max_a) max_a = cfg->ring_a[off + m];
                    if (cfg->ring_b[off + m] > max_b_k) max_b_k = cfg->ring_b[off + m];
                }
                int col_base = cfg->n_bulk + off;
                t2d_tm P_loc, d_hxi = hat_xi, d_hth = hat_th, r_sum;
                tm2d_zero(&d_hxi.c[0], P); tm2d_zero(&d_hth.c[0], P);
                eval_cheb2d_shifted_t2d_tm(cnt, cfg->ring_a + off, cfg->ring_b + off, cfg->coeffs + col_base,
                                           max_a, max_b_k, &hat_xi.c[0], &hat_th.c[0],
                                           ddiv_one(), ddiv_one(), K, &P_loc);
                compose_t2d_tm_2d(&P_loc, &d_hxi, &d_hth, K, &r_sum);
                if (has_odd) {
                    t2d_tm tmp; t2d_tm_mul(&odd_pref, &r_sum, &tmp, K); r_sum = tmp;
                }
                t2d_tm val;
                t2d_tm_mul(&W, &r_sum, &val, K);
                t2d_tm_add(h_out, &val, h_out, K);
            }
        }
    }
    return 1;
}

static inline int eval_h_face_t2d_tm(const g20a2a_ctx_t *ctx, int face_id,
                                     const tm2d *u, const tm2d *v, int K,
                                     t2d_tm *h_out) {
    return eval_h_face_t2d_tm_ex(ctx, face_id, u, v, NULL, K, h_out);
}

/* ============================================================================
 * 4. Exported Self-Test, Context Builder & Single-Box / Batch Certifiers
 * ============================================================================ */

int g20a2a_selftest(void) {
    if (!ddiv_self_test()) return -1;

    /* Test 1: tm2d_atan & tm2d_atan2 on [-1,1]^2 box around (0.8, 0.3), hx=0.01, hy=0.01 */
    int P = 6;
    tm2d x, y, th, s, c, sc_diff;
    tm2d_var_xi(&x, ddiv_from_d(0.8), ddiv_from_d(0.01), P);
    tm2d_var_eta(&y, ddiv_from_d(0.3), ddiv_from_d(0.01), P);
    tm2d_atan2(&y, &x, &th);
    tm2d_sincos(&th, &s, &c);
    /* Verify 0 in sin(atan2(y,x))/cos(atan2(y,x)) - y/x and width < 1e-12! */
    tm2d ic, tan_th, ix, yx;
    tm2d_inv(&c, &ic); tm2d_mul(&s, &ic, &tan_th);
    tm2d_inv(&x, &ix); tm2d_mul(&y, &ix, &yx);
    tm2d_sub(&tan_th, &yx, &sc_diff);
    ddiv sc_rng = tm2d_range(&sc_diff);
    if (!(ddiv_lo_d(sc_rng) <= 0.0 && ddiv_hi_d(sc_rng) >= 0.0 && tm2d_abs_ub(&sc_diff) < 1e-11)) return -2;
    for (int i = 0; i < tm2d_len(P); i++) {
        if (!(ddiv_abs_ub(sc_diff.c[i]) < 1e-27)) return -20 - i;
    }

    /* Test 2: Exact minimal surface catenoid / Scherk PDE test in t2d_tm(K=4)!
     * Test spherical cap h(u, v) = sqrt(R^2 - u^2 - v^2) with R = 2.0 => 2H === -2/R = -1.0 IDENTICALLY! */
    t2d_tm tu, tv, u2, v2, arg, h_sph, F_sph;
    t2d_tm_var_u(&tu, &x, 4);
    t2d_tm_var_v(&tv, &y, 4);
    t2d_tm_mul(&tu, &tu, &u2, 4);
    t2d_tm_mul(&tv, &tv, &v2, 4);
    t2d_tm_add(&u2, &v2, &arg, 4);
    t2d_tm_scale(&arg, ddiv_from_d(-1.0), &arg, 4);
    arg.c[0].c[0] = ddiv_add(arg.c[0].c[0], ddiv_from_d(4.0));
    t2d_tm_sqrt(&arg, &h_sph, 4);
    tm2d g_sph, K_sph, A2_sph;
    t2d_tm_eval_pde_k2(&h_sph, ddiv_from_d(-1.0), &F_sph, &g_sph, &K_sph, &A2_sph);
    /* Exact 2H - (-1) === 0, K === 1/4, |A|^2 === 1/2! */
    for (int i = 0; i < 6; i++) {
        ddiv r_i = tm2d_range(&F_sph.c[i]);
        if (!(ddiv_lo_d(r_i) <= 0.0 && ddiv_hi_d(r_i) >= 0.0 && tm2d_abs_ub(&F_sph.c[i]) < 5e-11)) return -3 - i;
        for (int j = 0; j < tm2d_len(P); j++) {
            if (!(ddiv_abs_ub(F_sph.c[i].c[j]) < 1e-27)) return -60 - i;
        }
    }
    tm2d K_err = K_sph; K_err.c[0] = ddiv_sub(K_err.c[0], ddiv_from_d(0.25));
    tm2d A_err = A2_sph; A_err.c[0] = ddiv_sub(A_err.c[0], ddiv_from_d(0.5));
    ddiv Kr = tm2d_range(&K_err), Ar = tm2d_range(&A_err);
    if (!(ddiv_lo_d(Kr) <= 0.0 && ddiv_hi_d(Kr) >= 0.0 && tm2d_abs_ub(&K_err) < 5e-11)) return -10;
    if (!(ddiv_lo_d(Ar) <= 0.0 && ddiv_hi_d(Ar) >= 0.0 && tm2d_abs_ub(&A_err) < 5e-11)) return -13;
    for (int j = 0; j < tm2d_len(P); j++) {
        if (!(ddiv_abs_ub(K_err.c[j]) < 1e-27 && ddiv_abs_ub(A_err.c[j]) < 1e-27)) return -14;
    }

    /* Test 3: Exact tm2d_integral_unit_sq & tm2d_l2_sq_ub on f(xi, eta) = 1 + 2*xi^2 + 3*eta^2 */
    tm2d f;
    tm2d_zero(&f, P);
    f.c[tm2d_idx(0, 0)] = ddiv_from_d(1.0);
    f.c[tm2d_idx(2, 0)] = ddiv_from_d(2.0);
    f.c[tm2d_idx(0, 2)] = ddiv_from_d(3.0);
    /* Exact int_{-1}^1 int_{-1}^1 (1 + 2 xi^2 + 3 eta^2) = 4*(1 + 2/3 + 1) = 32/3 */
    ddiv iv_int = tm2d_integral_unit_sq(&f);
    ddiv exact_int = ddiv_div(ddiv_from_d(32.0), ddiv_from_d(3.0));
    if (!(ddiv_abs_ub(ddiv_sub(iv_int, exact_int)) < 1e-28)) return -11;
    /* Exact int (1 + 2x^2 + 3y^2)^2 = 4*(1 + 4/3 + 2 + 4/5 + 4/3 + 9/5) = 4*(124/15) = 496/15 = 33.066666... */
    double l2_ub = tm2d_l2_sq_ub(&f);
    if (!(l2_ub >= 496.0 / 15.0 && l2_ub <= 496.0 / 15.0 + 1e-12)) return -12;

    /* Test 4: Clamped C^{4,1} smoothstep5 across knots t=0 and t=1! */
    {
        tm2d t_z, t_o;
        tm2d_var_xi(&t_z, ddiv_zero(), ddiv_from_d(1e-6), P);
        tm2d_var_xi(&t_o, ddiv_one(),  ddiv_from_d(1e-6), P);
        t2d_tm tz, to, sz, so;
        t2d_tm_var_u(&tz, &t_z, 4);
        t2d_tm_var_u(&to, &t_o, 4);
        if (!t2d_tm_clamped_smoothstep5(&tz, &sz, 4)) return -15;
        if (!t2d_tm_clamped_smoothstep5(&to, &so, 4)) return -16;
        ddiv r0 = tm2d_range(&sz.c[0]), r1 = tm2d_range(&so.c[0]);
        if (!(ddiv_lo_d(r0) <= 0.0 && ddiv_hi_d(r0) >= 0.0 && ddiv_hi_d(r0) < 1e-25)) return -17;
        if (!(ddiv_lo_d(r1) <= 1.0 && ddiv_hi_d(r1) >= 1.0 && ddiv_abs_ub(ddiv_sub(r1, ddiv_one())) < 1e-25)) return -18;
        ddiv r4 = tm2d_range(&sz.c[t2d_tm_idx(4, 0)]);
        if (!(ddiv_lo_d(r4) <= 0.0 && ddiv_hi_d(r4) >= 629.0e-6 && ddiv_hi_d(r4) < 632.0e-6)) return -19;
    }

    /* Test 5: Exact shifted t2d_tm_smoothstep5 + complex-log polar spatial jets vs Cartesian! */
    {
        tm2d xi_t, th_t, r_t, invr_t, st_t, ct_t, x_t, y_t, nxi_t;
        tm2d_var_xi(&xi_t, ddiv_from_d(-2.5), ddiv_from_d(0.01), P);
        tm2d_var_eta(&th_t, ddiv_from_d(0.7), ddiv_from_d(0.01), P);
        tm2d_exp(&xi_t, &r_t);
        tm2d_neg(&xi_t, &nxi_t);
        tm2d_exp(&nxi_t, &invr_t);
        tm2d_sincos(&th_t, &st_t, &ct_t);
        tm2d_mul(&r_t, &ct_t, &x_t);
        tm2d_mul(&r_t, &st_t, &y_t);

        t2d_tm p_xi, p_th, p_r;
        t2d_tm_build_polar_jets(&xi_t, &r_t, &invr_t, &th_t, &ct_t, &st_t, 4, &p_xi, &p_th, &p_r);

        t2d_tm tx, ty, tx2, ty2, tr2, c_r, c_xi, c_th;
        t2d_tm_var_u(&tx, &x_t, 4); t2d_tm_var_v(&ty, &y_t, 4);
        t2d_tm_mul(&tx, &tx, &tx2, 4); t2d_tm_mul(&ty, &ty, &ty2, 4); t2d_tm_add(&tx2, &ty2, &tr2, 4);
        t2d_tm_sqrt(&tr2, &c_r, 4); t2d_tm_log(&c_r, &c_xi, 4); t2d_tm_atan2(&ty, &tx, &c_th, 4);
        for (int i = 0; i < 15; i++) {
            tm2d d1, d2, d3;
            tm2d_sub(&p_xi.c[i], &c_xi.c[i], &d1);
            tm2d_sub(&p_th.c[i], &c_th.c[i], &d2);
            tm2d_sub(&p_r.c[i],  &c_r.c[i],  &d3);
            if (!(ddiv_lo_d(tm2d_range(&d1)) <= 0.0 && ddiv_hi_d(tm2d_range(&d1)) >= 0.0)) return -100 - i;
            if (!(ddiv_lo_d(tm2d_range(&d2)) <= 0.0 && ddiv_hi_d(tm2d_range(&d2)) >= 0.0)) return -120 - i;
            if (!(ddiv_lo_d(tm2d_range(&d3)) <= 0.0 && ddiv_hi_d(tm2d_range(&d3)) >= 0.0)) return -140 - i;
            if (!(ddiv_abs_ub(d1.c[0]) < 1e-24 && ddiv_abs_ub(d2.c[0]) < 1e-24 && ddiv_abs_ub(d3.c[0]) < 1e-24)) return -160 - i;
        }

        /* Shifted t2d_tm_smoothstep5 vs exact monomial formula at t = 0.37 + 0.01*xi (P=9 -> exact!) */
        tm2d tv_s;
        tm2d_var_xi(&tv_s, ddiv_from_d(0.37), ddiv_from_d(0.01), 9);
        t2d_tm tt_s, s_new, t2, t4, t5, acc, tmp, s_ref;
        t2d_tm_var_u(&tt_s, &tv_s, 4);
        t2d_tm_smoothstep5(&tt_s, &s_new, 4);
        t2d_tm_mul(&tt_s, &tt_s, &t2, 4); t2d_tm_mul(&t2, &t2, &t4, 4); t2d_tm_mul(&t4, &tt_s, &t5, 4);
        t2d_tm_scale(&tt_s, ddiv_from_d(70.0), &acc, 4); acc.c[0].c[0] = ddiv_add(acc.c[0].c[0], ddiv_from_d(-315.0));
        t2d_tm_mul(&acc, &tt_s, &tmp, 4); tmp.c[0].c[0] = ddiv_add(tmp.c[0].c[0], ddiv_from_d(540.0));
        t2d_tm_mul(&tmp, &tt_s, &acc, 4); acc.c[0].c[0] = ddiv_add(acc.c[0].c[0], ddiv_from_d(-420.0));
        t2d_tm_mul(&acc, &tt_s, &tmp, 4); tmp.c[0].c[0] = ddiv_add(tmp.c[0].c[0], ddiv_from_d(126.0));
        t2d_tm_mul(&t5, &tmp, &s_ref, 4);
        for (int i = 0; i < 15; i++) {
            tm2d d; tm2d_sub(&s_new.c[i], &s_ref.c[i], &d);
            if (!(ddiv_lo_d(tm2d_range(&d)) <= 0.0 && ddiv_hi_d(tm2d_range(&d)) >= 0.0)) return -180 - i;
            if (!(tm2d_abs_ub(&d) < 1e-24)) return -200 - i;
        }
    }

    /* Test 6: Exact complex-power harmonic fast path & small-exponent r_pow table vs Cartesian AD! */
    {
        int na_t[3] = {0, 0, 3}, nb_t[3] = {1, 1, 0}, pw_t[3] = {0, 0, 0}, qw_t[3] = {0, 0, 0};
        int ma_t[3] = {0, 0, 3}, mb_t[3] = {1, 1, 0}, kd_t[3] = {0, 1, 0};
        double vd_t[9] = {1.0, 0.0, 0.0, 0.7, 0.0, 0.0, -0.5, 0.0, 0.0};
        ltps_iv_t s_h;
        ltps_iv_build(&s_h, 3, na_t, nb_t, pw_t, qw_t, ma_t, mb_t, kd_t, vd_t);

        /* Compare against exact Cartesian AD for Re(z^nu2) + 0.7 Im(z^nu2) - 0.5*(x^3 - 3*x*y^2)! */
        tm2d xt, yt;
        tm2d_var_xi(&xt, ddiv_from_d(0.25), ddiv_from_d(0.005), 6);
        tm2d_var_eta(&yt, ddiv_from_d(0.12), ddiv_from_d(0.005), 6);
        t2d_tm W_fast;
        eval_ltps_t2d_tm(&s_h, &xt, &yt, 4, &W_fast);

        /* Verify exact harmonicity of ALL 3 terms: W_xx + W_yy === 0, D(W_xx+W_yy) === 0, D^2(W_xx+W_yy) === 0! */
        tm2d lap0, lapx, lapy, lapxx, lapxy, lapyy, p1t, p2t;
        /* c[3]=Wxx/2, c[5]=Wyy/2; c[6]=Wxxx/6, c[7]=Wxxy/2, c[8]=Wxyy/2, c[9]=Wyyy/6;
         * c[10]=Wxxxx/24, c[11]=Wxxxy/6, c[12]=Wxxyy/4, c[13]=Wxyyy/6, c[14]=Wyyyy/24 */
        tm2d_add(&W_fast.c[3], &W_fast.c[5], &lap0);
        tm2d_scale(&W_fast.c[6], ddiv_from_d(6.0), &p1t); tm2d_scale(&W_fast.c[8], ddiv_from_d(2.0), &p2t); tm2d_add(&p1t, &p2t, &lapx);
        tm2d_scale(&W_fast.c[7], ddiv_from_d(2.0), &p1t); tm2d_scale(&W_fast.c[9], ddiv_from_d(6.0), &p2t); tm2d_add(&p1t, &p2t, &lapy);
        tm2d_scale(&W_fast.c[10], ddiv_from_d(24.0), &p1t); tm2d_scale(&W_fast.c[12], ddiv_from_d(4.0), &p2t); tm2d_add(&p1t, &p2t, &lapxx);
        tm2d_scale(&W_fast.c[11], ddiv_from_d(6.0), &p1t);  tm2d_scale(&W_fast.c[13], ddiv_from_d(6.0), &p2t); tm2d_add(&p1t, &p2t, &lapxy);
        tm2d_scale(&W_fast.c[12], ddiv_from_d(4.0), &p1t);  tm2d_scale(&W_fast.c[14], ddiv_from_d(24.0), &p2t); tm2d_add(&p1t, &p2t, &lapyy);
        const tm2d *laps[6] = {&lap0, &lapx, &lapy, &lapxx, &lapxy, &lapyy};
        for (int k = 0; k < 6; k++) {
            ddiv rg = tm2d_range(laps[k]);
            if (!(ddiv_lo_d(rg) <= 0.0 && ddiv_hi_d(rg) >= 0.0)) { ltps_iv_free(&s_h); return -220 - k; }
            for (int j = 0; j < tm2d_len(6); j++) {
                if (!(ddiv_abs_ub(laps[k]->c[j]) < 1e-26)) { ltps_iv_free(&s_h); return -230 - k; }
            }
        }
        /* Also cross-check W_fast.c[0..2] against eval_ltps_val_grad_tm! */
        tm2d w_vg, wx_vg, wy_vg, d0, d1, d2;
        eval_ltps_val_grad_tm(&s_h, &xt, &yt, &w_vg, &wx_vg, &wy_vg);
        tm2d_sub(&W_fast.c[0], &w_vg, &d0);
        tm2d_sub(&W_fast.c[1], &wx_vg, &d1);
        tm2d_sub(&W_fast.c[2], &wy_vg, &d2);
        const tm2d *ds[3] = {&d0, &d1, &d2};
        for (int k = 0; k < 3; k++) {
            ddiv rg = tm2d_range(ds[k]);
            if (!(ddiv_lo_d(rg) <= 0.0 && ddiv_hi_d(rg) >= 0.0 && tm2d_abs_ub(ds[k]) < 1e-9)) {
                ltps_iv_free(&s_h);
                return -240 - k;
            }
            for (int j = 0; j < tm2d_len(6); j++) {
                if (!(ddiv_abs_ub(ds[k]->c[j]) < 1e-26)) {
                    ltps_iv_free(&s_h);
                    return -250 - k;
                }
            }
        }
        ltps_iv_free(&s_h);
    }
    return 1;
}

void *g20a2a_ctx_create(const double *jet6_ddiv3) {
    if (!ddiv_self_test()) { fprintf(stderr, "FATAL: ddiv_self_test failed\n"); abort(); }
    g20a2a_ctx_t *ctx = (g20a2a_ctx_t *)calloc(1, sizeof(g20a2a_ctx_t));
    ctx->ak   = ddiv_make(jet6_ddiv3[0],  jet6_ddiv3[1],  jet6_ddiv3[2]);
    ctx->bk   = ddiv_make(jet6_ddiv3[3],  jet6_ddiv3[4],  jet6_ddiv3[5]);
    ctx->si   = ddiv_make(jet6_ddiv3[6],  jet6_ddiv3[7],  jet6_ddiv3[8]);
    ctx->om24 = ddiv_make(jet6_ddiv3[9],  jet6_ddiv3[10], jet6_ddiv3[11]);
    ctx->om16 = ddiv_make(jet6_ddiv3[12], jet6_ddiv3[13], jet6_ddiv3[14]);
    ctx->dp   = ddiv_make(jet6_ddiv3[15], jet6_ddiv3[16], jet6_ddiv3[17]);

    ddiv is5 = ddiv_inv(ddiv_sqrt(ddiv_from_d(5.0)));
    ctx->E1_U[0] = ddiv_mul_d(is5, -2.0); ctx->E1_U[1] = ddiv_zero(); ctx->E1_U[2] = is5;
    ctx->E1_V[0] = ddiv_zero(); ctx->E1_V[1] = ddiv_one(); ctx->E1_V[2] = ddiv_zero();
    ctx->N1_0[0] = is5; ctx->N1_0[1] = ddiv_zero(); ctx->N1_0[2] = ddiv_mul_d(is5, 2.0);
    ctx->O1[0] = ctx->O1[1] = ctx->O1[2] = ddiv_zero();

    ddiv is2 = ddiv_inv(ddiv_sqrt(ddiv_from_d(2.0)));
    ddiv is3 = ddiv_inv(ddiv_sqrt(ddiv_from_d(3.0)));
    ddiv is6 = ddiv_inv(ddiv_sqrt(ddiv_from_d(6.0)));
    ctx->O2[0] = ctx->O2[1] = ctx->O2[2] = ddiv_from_d(0.5);
    ctx->E2_U[0] = ddiv_neg(is2); ctx->E2_U[1] = ddiv_zero(); ctx->E2_U[2] = is2;
    ctx->E2_V[0] = ddiv_neg(is3); ctx->E2_V[1] = ddiv_neg(is3); ctx->E2_V[2] = ddiv_neg(is3);
    ctx->N2_0[0] = ddiv_neg(is6); ctx->N2_0[1] = ddiv_mul_d(is6, 2.0); ctx->N2_0[2] = ddiv_neg(is6);

    /* Build exact 106-bit SO(3) corner frames directly in ddiv! */
    ddiv s23 = ddiv_sqrt(ddiv_div(ddiv_from_d(2.0), ddiv_from_d(3.0)));
    ddiv sin24, cos24, s24m, c24m, s24h, c24h;
    ddiv_sincos(ctx->om24, &sin24, &cos24);
    ddiv_sincos(ddiv_sub(ctx->om24, DDIV_TH0), &s24m, &c24m);
    ddiv_sincos(ddiv_sub(ctx->om24, ddiv_ldexp(DDIV_TH0, -1)), &s24h, &c24h);
    ddiv rays_24[4][3] = {
        {ddiv_zero(), cos24, sin24},
        {ddiv_zero(), c24m, s24m},
        {s23, ddiv_mul(is3, ddiv_neg(c24h)), ddiv_mul(is3, ddiv_neg(s24h))},
        {ddiv_neg(s23), ddiv_mul(is3, ddiv_neg(c24h)), ddiv_mul(is3, ddiv_neg(s24h))}
    };
    ddiv p24[3] = {ddiv_zero(), ctx->bk, ctx->ak};
    ddiv p10[3] = {ctx->ak, ddiv_zero(), ctx->bk};
    ddiv b[3], w[3], n[3], b10[3], w10[3], n10[3];

    /* v10: C3^T of sector (2,3) at 24k -> (z, x, y) */
    build_sector_frame_iv(rays_24, 2, 3, b, w, n);
    b10[0]=b[2]; b10[1]=b[0]; b10[2]=b[1];
    w10[0]=w[2]; w10[1]=w[0]; w10[2]=w[1];
    n10[0]=n[2]; n10[1]=n[0]; n10[2]=n[1];
    init_corner_so3_iv(&ctx->f1_c[0], p10, b10, w10, n10, ctx->E1_U, ctx->E1_V, ctx->N1_0, ctx->O1, &ctx->ltps_f1[0]);

    build_sector_frame_iv(rays_24, 0, 2, b, w, n);
    init_corner_so3_iv(&ctx->f1_c[2], p24, b, w, n, ctx->E1_U, ctx->E1_V, ctx->N1_0, ctx->O1, &ctx->ltps_f1[2]);

    build_sector_frame_iv(rays_24, 1, 2, b, w, n);
    init_corner_so3_iv(&ctx->f2_c[1], p24, b, w, n, ctx->E2_U, ctx->E2_V, ctx->N2_0, ctx->O2, &ctx->ltps_f2[1]);

    /* 16i at (si, si, si) */
    ddiv p16[3] = {ctx->si, ctx->si, ctx->si};
    ddiv ea[3] = {ddiv_neg(is2), ddiv_zero(), is2};
    ddiv eb[3] = {ddiv_neg(is6), ddiv_mul_d(is6, 2.0), ddiv_neg(is6)};
    ddiv sin16, cos16; ddiv_sincos(ctx->om16, &sin16, &cos16);
    ddiv rays_16[4][3];
    for (int m = 0; m < 3; m++) rays_16[0][m] = is3;
    ddiv m13 = ddiv_div(ddiv_from_d(-1.0), ddiv_from_d(3.0));
    ddiv k28 = ddiv_div(ddiv_sqrt(ddiv_from_d(8.0)), ddiv_from_d(3.0));
    for (int m = 0; m < 3; m++)
        rays_16[1][m] = ddiv_add(ddiv_mul(m13, rays_16[0][m]),
                                 ddiv_mul(k28, ddiv_add(ddiv_mul(cos16, ea[m]), ddiv_mul(sin16, eb[m]))));
    /* apply_c3: (x,y,z) -> (y,z,x) */
    rays_16[2][0]=rays_16[1][1]; rays_16[2][1]=rays_16[1][2]; rays_16[2][2]=rays_16[1][0];
    rays_16[3][0]=rays_16[2][1]; rays_16[3][1]=rays_16[2][2]; rays_16[3][2]=rays_16[2][0];

    build_sector_frame_iv(rays_16, 1, 3, b, w, n);
    init_corner_so3_iv(&ctx->f1_c[1], p16, b, w, n, ctx->E1_U, ctx->E1_V, ctx->N1_0, ctx->O1, &ctx->ltps_f1[1]);

    build_sector_frame_iv(rays_16, 0, 1, b, w, n);
    init_corner_so3_iv(&ctx->f2_c[2], p16, b, w, n, ctx->E2_U, ctx->E2_V, ctx->N2_0, ctx->O2, &ctx->ltps_f2[2]);

    /* 6d at (0, 0.5, 1.0) */
    ddiv p6d[3] = {ddiv_zero(), ddiv_from_d(0.5), ddiv_one()};
    ddiv rays_6d[4][3] = {
        {ddiv_zero(), ddiv_neg(is3), ddiv_neg(s23)},
        {ddiv_zero(), ddiv_neg(is3), s23},
        {s23, is3, ddiv_zero()},
        {ddiv_neg(s23), is3, ddiv_zero()}
    };
    build_sector_frame_iv(rays_6d, 0, 2, b, w, n);
    init_corner_so3_iv(&ctx->f2_c[0], p6d, b, w, n, ctx->E2_U, ctx->E2_V, ctx->N2_0, ctx->O2, &ctx->ltps_f2[0]);

    return ctx;
}

void g20a2a_ctx_set_ltps(void *p, int face_id, int c_idx, int n_terms,
                         const int *na, const int *nb, const int *pw, const int *qw,
                         const int *ma, const int *mb, const int *kind,
                         const double *val_ddiv3) {
    g20a2a_ctx_t *ctx = (g20a2a_ctx_t *)p;
    ltps_iv_t *dst = (face_id == 0) ? &ctx->ltps_f1[c_idx] : &ctx->ltps_f2[c_idx];
    ltps_iv_free(dst);
    ltps_iv_build(dst, n_terms, na, nb, pw, qw, ma, mb, kind, val_ddiv3);
}

void g20a2a_ctx_set_face_spec(void *p, int face_id, int n_rings,
                              double xi0, double dxi, double delta, double gamma_scale, int r_pow,
                              double u_mid, double u_rad, double v_rad,
                              int n_bulk, const int *bulk_i, const int *bulk_j,
                              double c0_param, const double *rot_c, const double *rot_s, const double *th_half,
                              const int *ring_off, const int *ring_cnt,
                              int n_ring_terms, const int *ring_a, const int *ring_b,
                              int n_total, const double *coeffs_qd4) {
    g20a2a_ctx_t *ctx = (g20a2a_ctx_t *)p;
    face_ring_iv_t *cfg = &ctx->fspec[face_id];
    cfg->face_id = face_id;
    cfg->n_rings = n_rings;
    cfg->xi0 = ddiv_from_d(xi0);
    cfg->dxi = ddiv_from_d(dxi);
    cfg->delta = ddiv_from_d(delta);
    cfg->xiM = ddiv_add(cfg->xi0, ddiv_mul_d(cfg->dxi, (double)n_rings));
    cfg->bulk_a = ddiv_sub(cfg->xiM, ddiv_ldexp(cfg->delta, 1));
    cfg->inv_2delta = ddiv_inv(ddiv_ldexp(cfg->delta, 1));
    cfg->gamma_scale = ddiv_from_d(gamma_scale);
    cfg->r_pow = r_pow;
    cfg->u_mid = ddiv_from_d(u_mid);
    cfg->u_rad = ddiv_from_d(u_rad);
    cfg->v_rad = ddiv_from_d(v_rad);
    cfg->n_bulk = n_bulk;
    cfg->bulk_i = (int *)malloc((size_t)n_bulk * sizeof(int));
    cfg->bulk_j = (int *)malloc((size_t)n_bulk * sizeof(int));
    memcpy(cfg->bulk_i, bulk_i, (size_t)n_bulk * sizeof(int));
    memcpy(cfg->bulk_j, bulk_j, (size_t)n_bulk * sizeof(int));
    cfg->max_i = cfg->max_j = 0;
    for (int m = 0; m < n_bulk; m++) {
        if (bulk_i[m] > cfg->max_i) cfg->max_i = bulk_i[m];
        if (bulk_j[m] > cfg->max_j) cfg->max_j = bulk_j[m];
    }
    cfg->c0_param = ddiv_from_d(c0_param);
    for (int c = 0; c < 3; c++) {
        cfg->rot_c[c] = ddiv_from_d(rot_c[c]);
        cfg->rot_s[c] = ddiv_from_d(rot_s[c]);
        cfg->th_half[c] = ddiv_from_d(th_half[c]);
    }
    int nr = 3 * n_rings;
    cfg->ring_off = (int *)malloc((size_t)nr * sizeof(int));
    cfg->ring_cnt = (int *)malloc((size_t)nr * sizeof(int));
    memcpy(cfg->ring_off, ring_off, (size_t)nr * sizeof(int));
    memcpy(cfg->ring_cnt, ring_cnt, (size_t)nr * sizeof(int));
    cfg->ring_a = (int *)malloc((size_t)n_ring_terms * sizeof(int));
    cfg->ring_b = (int *)malloc((size_t)n_ring_terms * sizeof(int));
    memcpy(cfg->ring_a, ring_a, (size_t)n_ring_terms * sizeof(int));
    memcpy(cfg->ring_b, ring_b, (size_t)n_ring_terms * sizeof(int));
    cfg->n_total = n_total;
    cfg->coeffs = (ddiv *)malloc((size_t)n_total * sizeof(ddiv));
    for (int j = 0; j < n_total; j++) {
        cfg->coeffs[j] = ddiv_from_qd4(coeffs_qd4 + (size_t)j * 4);
    }
}

void g20a2a_ctx_destroy(void *p) {
    g20a2a_ctx_t *ctx = (g20a2a_ctx_t *)p;
    if (!ctx) return;
    for (int c = 0; c < 3; c++) {
        ltps_iv_free(&ctx->ltps_f1[c]);
        ltps_iv_free(&ctx->ltps_f2[c]);
    }
    for (int f = 0; f < 2; f++) {
        free(ctx->fspec[f].bulk_i); free(ctx->fspec[f].bulk_j);
        free(ctx->fspec[f].ring_off); free(ctx->fspec[f].ring_cnt);
        free(ctx->fspec[f].ring_a); free(ctx->fspec[f].ring_b);
        free(ctx->fspec[f].coeffs);
    }
    free(ctx);
}

/* ============================================================================
 * 5. Box-Level Certifier (16-Thread Parallel!) for Arbitrary Smooth 2D Maps
 *
 * Each cell i is given by its exact 2D map (u(xi, eta), v(xi, eta)) as `tm2d(P)`s
 * on [-1, 1]^2 (covering BOTH exact polar ring/chord cells AND exact Coons bulk cells!)
 * plus its exact Jacobian tm2d `J(xi, eta) > 0`!
 *
 * Outputs per-cell rigorous enclosures (accumulated safely across threads):
 *   - Y3_sq_ub, Y4_sq_ub (exact Kondratiev weights R0=0.14, gamma=2.75!)
 *   - area_ddiv (two-sided 106-bit enclosure of int sqrt(1+|grad h|^2) J dxi deta!)
 *   - vol_ddiv  (two-sided 106-bit enclosure of 8*int (h - u*hu - v*hv) J dxi deta on F1!)
 *   - Geometry suprema (all, and r >= R0): max|grad h|, max|D^2 h|, max|D^3 h|,
 *     max|K|, max|A|^2, max|Gamma|, max(r^{0.36} |D^2 h|), min_J_lb, max_pde_Linf!
 * ============================================================================ */

typedef struct {
    double y3_sq_ub;
    double y4_sq_ub;
    double max_pde_ub;
    double max_grad_all, max_grad_bulk;
    double max_D2_all, max_D2_bulk, max_D2_mid;
    double max_D3_bulk;
    double max_K_mid, max_K_bulk;
    double max_A2_mid, max_A2_bulk;
    double max_chr_bulk;
    double max_r036_D2_all;
    double max_r036_D2_r_le_R0;
    double min_r_lb;
    double max_h_ub, min_h_lb;
    ddiv   area_sum;
    ddiv   vol_sum;
    double min_star_1_lb, min_star_2_lb;
    double max_linf_1_ub, max_linf_2_ub;
    double min_J_lb;
    int    n_fail;
} box_accum_t;

static void box_accum_init(box_accum_t *a) {
    memset(a, 0, sizeof(*a));
    a->min_r_lb = 1e30;
    a->min_h_lb = 1e30;
    a->max_h_ub = -1e30;
    a->area_sum = ddiv_zero();
    a->vol_sum = ddiv_zero();
    a->min_star_1_lb = 1e30;
    a->min_star_2_lb = 1e30;
    a->max_linf_1_ub = 0.0;
    a->max_linf_2_ub = 0.0;
    a->min_J_lb = 1e30;
}

static void box_accum_merge(box_accum_t *dst, const box_accum_t *src) {
    dst->y3_sq_ub = ddiv_up_add(dst->y3_sq_ub, src->y3_sq_ub);
    dst->y4_sq_ub = ddiv_up_add(dst->y4_sq_ub, src->y4_sq_ub);
    dst->max_pde_ub = maxd(dst->max_pde_ub, src->max_pde_ub);
    dst->max_grad_all = maxd(dst->max_grad_all, src->max_grad_all);
    dst->max_grad_bulk = maxd(dst->max_grad_bulk, src->max_grad_bulk);
    dst->max_D2_all = maxd(dst->max_D2_all, src->max_D2_all);
    dst->max_D2_mid = maxd(dst->max_D2_mid, src->max_D2_mid);
    dst->max_D2_bulk = maxd(dst->max_D2_bulk, src->max_D2_bulk);
    dst->max_D3_bulk = maxd(dst->max_D3_bulk, src->max_D3_bulk);
    dst->max_K_mid = maxd(dst->max_K_mid, src->max_K_mid);
    dst->max_K_bulk = maxd(dst->max_K_bulk, src->max_K_bulk);
    dst->max_A2_mid = maxd(dst->max_A2_mid, src->max_A2_mid);
    dst->max_A2_bulk = maxd(dst->max_A2_bulk, src->max_A2_bulk);
    dst->max_chr_bulk = maxd(dst->max_chr_bulk, src->max_chr_bulk);
    dst->max_r036_D2_all = maxd(dst->max_r036_D2_all, src->max_r036_D2_all);
    dst->max_r036_D2_r_le_R0 = maxd(dst->max_r036_D2_r_le_R0, src->max_r036_D2_r_le_R0);
    dst->min_r_lb = mind(dst->min_r_lb, src->min_r_lb);
    dst->max_h_ub = maxd(dst->max_h_ub, src->max_h_ub);
    dst->min_h_lb = mind(dst->min_h_lb, src->min_h_lb);
    dst->area_sum = ddiv_add(dst->area_sum, src->area_sum);
    dst->vol_sum  = ddiv_add(dst->vol_sum, src->vol_sum);
    dst->min_star_1_lb = mind(dst->min_star_1_lb, src->min_star_1_lb);
    dst->min_star_2_lb = mind(dst->min_star_2_lb, src->min_star_2_lb);
    dst->max_linf_1_ub = maxd(dst->max_linf_1_ub, src->max_linf_1_ub);
    dst->max_linf_2_ub = maxd(dst->max_linf_2_ub, src->max_linf_2_ub);
    dst->min_J_lb = mind(dst->min_J_lb, src->min_J_lb);
    dst->n_fail += src->n_fail;
}

static void box_accum_pack30(const box_accum_t *tot, double *out_30) {
    out_30[0]  = tot->y3_sq_ub;
    out_30[1]  = tot->y4_sq_ub;
    out_30[2]  = tot->max_pde_ub;
    out_30[3]  = tot->max_grad_all;
    out_30[4]  = tot->max_grad_bulk;
    out_30[5]  = tot->max_D2_all;
    out_30[6]  = tot->max_D2_mid;
    out_30[7]  = tot->max_D2_bulk;
    out_30[8]  = tot->max_D3_bulk;
    out_30[9]  = tot->max_K_mid;
    out_30[10] = tot->max_K_bulk;
    out_30[11] = tot->max_A2_mid;
    out_30[12] = tot->max_A2_bulk;
    out_30[13] = tot->max_chr_bulk;
    out_30[14] = tot->max_r036_D2_all;
    out_30[15] = tot->min_r_lb;
    out_30[16] = tot->min_h_lb;
    out_30[17] = tot->max_h_ub;
    out_30[18] = tot->area_sum.hi; out_30[19] = tot->area_sum.lo; out_30[20] = tot->area_sum.rad;
    out_30[21] = tot->vol_sum.hi;  out_30[22] = tot->vol_sum.lo;  out_30[23] = tot->vol_sum.rad;
    out_30[24] = tot->min_star_1_lb;
    out_30[25] = tot->min_star_2_lb;
    out_30[26] = tot->max_linf_1_ub;
    out_30[27] = tot->max_linf_2_ub;
    out_30[28] = tot->min_J_lb;
    out_30[29] = tot->max_r036_D2_r_le_R0;
}

static void certify_one_cell_ex(const g20a2a_ctx_t *ctx, int face_id,
                                const tm2d *u, const tm2d *v, const tm2d *J,
                                const polar_hint_t *hint,
                                box_accum_t *acc) {
    /* Verify strict positive Jacobian on cell */
    ddiv J_rng = tm2d_range(J);
    double J_lo = ddiv_lo_d(J_rng), J_ub = ddiv_hi_d(J_rng);
    if (!(J_lo > 0.0)) { acc->n_fail++; return; }
    acc->min_J_lb = mind(acc->min_J_lb, J_lo);

    t2d_tm h;
    if (!eval_h_face_t2d_tm_ex(ctx, face_id, u, v, hint, 4, &h)) { acc->n_fail++; return; }

    /* Exact A15 sign: 2H(h_1) + dp == 0 on F1 (t2d_tm_eval_pde_k2 computes 2H - dp_arg -> pass -dp!) */
    ddiv dp_f = (face_id == 0) ? ddiv_neg(ctx->dp) : ddiv_zero();
    t2d_tm F;
    tm2d g_tm, K_tm, A2_tm;
    t2d_tm_eval_pde_k2(&h, dp_f, &F, &g_tm, &K_tm, &A2_tm);

    /* Distance r_min_lb and tight sound r_min_ub = min_c hi_c >= sup_{x in cell} min_c |x - V_c| */
    const corner_so3_iv_t *cs = (face_id == 0) ? ctx->f1_c : ctx->f2_c;
    double r_lb = 1e30, r_ub = 1e30;
    for (int c = 0; c < 3; c++) {
        double lo, hi;
        if (hint && c == hint->corner_idx) {
            ddiv rr = tm2d_range(hint->r_tm);
            lo = ddiv_lo_d(rr); hi = ddiv_hi_d(rr);
            if (!(lo > 0.0)) { acc->n_fail++; return; }
        } else {
            tm2d dx = *u, dy = *v, dx2, dy2, r2;
            dx.c[0] = ddiv_sub(dx.c[0], cs[c].u0);
            dy.c[0] = ddiv_sub(dy.c[0], cs[c].v0);
            tm2d_mul(&dx, &dx, &dx2); tm2d_mul(&dy, &dy, &dy2); tm2d_add(&dx2, &dy2, &r2);
            ddiv r2r = tm2d_range(&r2);
            if (!(ddiv_lo_d(r2r) > 0.0)) { acc->n_fail++; return; }
            ddiv rr = ddiv_sqrt(r2r);
            lo = ddiv_lo_d(rr); hi = ddiv_hi_d(rr);
        }
        if (lo < r_lb) r_lb = lo;
        if (hi < r_ub) r_ub = hi;
    }
    acc->min_r_lb = mind(acc->min_r_lb, r_lb);

    /* Exact Kondratiev weights R0 = 0.14, gamma = 2.75:
     *   rho_lb = min(1, r_lb / R0), rho_ub = min(1, r_ub / R0)
     *   j=0 weight^2: rho^{2*(1 - 2.75)} * R0^2 = rho^{-3.5} * R0^2  <= rho_lb^{-3.5} * R0^2
     *   j=1 weight^2: rho^{2*(2 - 2.75)} * R0^4 = rho^{-1.5} * R0^4  <= rho_lb^{-1.5} * R0^4
     *   j=2 weight^2: rho^{2*(3 - 2.75)} * R0^6 = rho^{+0.5} * R0^6  <= rho_ub^{+0.5} * R0^6 */
    ddiv R0_iv = ddiv_from_d(0.14);
    ddiv rho_lb_iv = ddiv_div(ddiv_from_d(r_lb), R0_iv);
    ddiv rho_ub_iv = ddiv_div(ddiv_from_d(r_ub), R0_iv);
    if (ddiv_lo_d(rho_lb_iv) > 1.0) rho_lb_iv = ddiv_one();
    if (ddiv_hi_d(rho_ub_iv) > 1.0) rho_ub_iv = ddiv_one();
    double r0_sq = ddiv_up_mul(0.14, 0.14);
    double r0_4  = ddiv_up_mul(r0_sq, r0_sq);
    double r0_6  = ddiv_up_mul(r0_4, r0_sq);

    double w0_sq_ub = ddiv_up_mul(ddiv_hi_d(ddiv_pow(rho_lb_iv, ddiv_from_d(-3.5))), r0_sq);
    double w1_sq_ub = ddiv_up_mul(ddiv_hi_d(ddiv_pow(rho_lb_iv, ddiv_from_d(-1.5))), r0_4);
    double w2_sq_ub = ddiv_up_mul(ddiv_hi_d(ddiv_pow(rho_ub_iv, ddiv_from_d(0.5))),  r0_6);

    /* Exact L^2([-1,1]^2) upper bounds of F, Fu, Fv, Fuu, Fuv, Fvv (multiplied by J_ub)! */
    double f0_l2 = tm2d_l2_sq_ub(&F.c[0]);
    double f1_l2 = ddiv_up_add(tm2d_l2_sq_ub(&F.c[1]), tm2d_l2_sq_ub(&F.c[2]));
    /* Remember F.c[3]=Fuu/2, F.c[4]=Fuv, F.c[5]=Fvv/2 -> |D^2 F|^2 = 4*c3^2 + 2*c4^2 + 4*c5^2 */
    double f2_l2 = ddiv_up_add(
        ddiv_up_add(ddiv_up_mul(4.0, tm2d_l2_sq_ub(&F.c[3])), ddiv_up_mul(2.0, tm2d_l2_sq_ub(&F.c[4]))),
        ddiv_up_mul(4.0, tm2d_l2_sq_ub(&F.c[5]))
    );

    double e0 = ddiv_up_mul(ddiv_up_mul(w0_sq_ub, J_ub), f0_l2);
    double e1 = ddiv_up_mul(ddiv_up_mul(w1_sq_ub, J_ub), f1_l2);
    double e2 = ddiv_up_mul(ddiv_up_mul(w2_sq_ub, J_ub), f2_l2);

    double y3_c = ddiv_up_add(e0, e1);
    double y4_c = ddiv_up_add(y3_c, e2);
    acc->y3_sq_ub = ddiv_up_add(acc->y3_sq_ub, y3_c);
    acc->y4_sq_ub = ddiv_up_add(acc->y4_sq_ub, y4_c);
    acc->max_pde_ub = maxd(acc->max_pde_ub, tm2d_abs_ub(&F.c[0]));

    /* Exact 2-sided area & volume integrals on cell */
    tm2d sqg, inv_sqg, area_int;
    tm2d_sqrt(&g_tm, &sqg);
    tm2d_inv(&sqg, &inv_sqg);
    tm2d_mul(&sqg, J, &area_int);
    acc->area_sum = ddiv_add(acc->area_sum, tm2d_integral_unit_sq(&area_int));

    if (face_id == 0) {
        /* vol = 8 * int (h - u*hu - v*hv) * J dxi deta */
        tm2d uhu, vhv, s1, s2, v_int;
        tm2d_mul(u, &h.c[1], &uhu);
        tm2d_mul(v, &h.c[2], &vhv);
        tm2d_sub(&h.c[0], &uhu, &s1);
        tm2d_sub(&s1, &vhv, &s2);
        tm2d_mul(&s2, J, &v_int);
        tm2d_scale(&v_int, ddiv_from_d(8.0), &v_int);
        acc->vol_sum = ddiv_add(acc->vol_sum, tm2d_integral_unit_sq(&v_int));
    }

    /* Exact global embeddedness (E1)-(E4): strict two-sided star-shapedness & L^inf cell radius < 1!
     *   F1+: C1 = C12 = (0, 0, 0) [outward +N1], C2 = C14a = (0.5, 0, 1.0) [outward -N1]
     *   F2+: C1 = C14a = (0.5, 0, 1.0) [outward +N2], C2 = C14b = (0, 1.0, 0.5) [outward -N2] */
    {
        const ddiv *Of = (face_id == 0) ? ctx->O1   : ctx->O2;
        const ddiv *Eu = (face_id == 0) ? ctx->E1_U : ctx->E2_U;
        const ddiv *Ev = (face_id == 0) ? ctx->E1_V : ctx->E2_V;
        const ddiv *N0 = (face_id == 0) ? ctx->N1_0 : ctx->N2_0;
        double C1[3] = { (face_id == 0) ? 0.0 : 0.5, 0.0, (face_id == 0) ? 0.0 : 1.0 };
        double C2[3] = { (face_id == 0) ? 0.5 : 0.0, (face_id == 0) ? 0.0 : 1.0, (face_id == 0) ? 1.0 : 0.5 };
        tm2d s1_num, s2_num;
        tm2d_zero(&s1_num, u->P);
        tm2d_zero(&s2_num, u->P);
        for (int m = 0; m < 3; m++) {
            tm2d Xm, Nm;
            tm2d_zero(&Xm, u->P);
            Xm.c[0] = Of[m];
            tm2d_axpy(&Xm, u, Eu[m]);
            tm2d_axpy(&Xm, v, Ev[m]);
            tm2d_axpy(&Xm, &h.c[0], N0[m]);
            tm2d_zero(&Nm, u->P);
            Nm.c[0] = N0[m];
            tm2d_axpy(&Nm, &h.c[1], ddiv_neg(Eu[m]));
            tm2d_axpy(&Nm, &h.c[2], ddiv_neg(Ev[m]));
            tm2d d1 = Xm, d2 = Xm, pr1, pr2;
            d1.c[0] = ddiv_sub(d1.c[0], ddiv_from_d(C1[m]));
            d2.c[0] = ddiv_sub(d2.c[0], ddiv_from_d(C2[m]));
            acc->max_linf_1_ub = maxd(acc->max_linf_1_ub, tm2d_abs_ub(&d1));
            acc->max_linf_2_ub = maxd(acc->max_linf_2_ub, tm2d_abs_ub(&d2));
            tm2d_mul(&d1, &Nm, &pr1);
            tm2d_mul(&d2, &Nm, &pr2);
            tm2d_add(&s1_num, &pr1, &s1_num);
            tm2d_sub(&s2_num, &pr2, &s2_num); /* -(X - C2) . N */
        }
        tm2d star1, star2;
        tm2d_mul(&s1_num, &inv_sqg, &star1);
        tm2d_mul(&s2_num, &inv_sqg, &star2);
        acc->min_star_1_lb = mind(acc->min_star_1_lb, ddiv_lo_d(tm2d_range(&star1)));
        acc->min_star_2_lb = mind(acc->min_star_2_lb, ddiv_lo_d(tm2d_range(&star2)));
    }

    /* Geometry & curvature upper bounds */
    ddiv h_rng = tm2d_range(&h.c[0]);
    acc->max_h_ub = maxd(acc->max_h_ub, ddiv_hi_d(h_rng));
    acc->min_h_lb = mind(acc->min_h_lb, ddiv_lo_d(h_rng));

    double hu_u = tm2d_abs_ub(&h.c[1]), hv_u = tm2d_abs_ub(&h.c[2]);
    double grad_sq = ddiv_up_add(ddiv_up_mul(hu_u, hu_u), ddiv_up_mul(hv_u, hv_u));
    double grad_ub = (grad_sq > 0.0) ? ddiv_hi_d(ddiv_sqrt(ddiv_from_d(grad_sq))) : 0.0;

    double huu_u = ddiv_up_mul(2.0, tm2d_abs_ub(&h.c[3]));
    double huv_u = tm2d_abs_ub(&h.c[4]);
    double hvv_u = ddiv_up_mul(2.0, tm2d_abs_ub(&h.c[5]));
    double d2_sq = ddiv_up_add(
        ddiv_up_add(ddiv_up_mul(huu_u, huu_u), ddiv_up_mul(2.0, ddiv_up_mul(huv_u, huv_u))),
        ddiv_up_mul(hvv_u, hvv_u)
    );
    double d2_ub = (d2_sq > 0.0) ? ddiv_hi_d(ddiv_sqrt(ddiv_from_d(d2_sq))) : 0.0;

    double K_ub = tm2d_abs_ub(&K_tm);
    double A2_ub = ddiv_hi_d(tm2d_range(&A2_tm));
    if (A2_ub < 0.0) A2_ub = 0.0;

    acc->max_grad_all = maxd(acc->max_grad_all, grad_ub);
    acc->max_D2_all = maxd(acc->max_D2_all, d2_ub);
    double r036 = ddiv_hi_d(ddiv_pow(ddiv_from_d(r_ub), ddiv_from_d(0.36)));
    double r036_d2 = ddiv_up_mul(r036, d2_ub);
    acc->max_r036_D2_all = maxd(acc->max_r036_D2_all, r036_d2);
    if (r_lb <= 0.14) acc->max_r036_D2_r_le_R0 = maxd(acc->max_r036_D2_r_le_R0, r036_d2);

    if (r_ub >= 0.02) {
        acc->max_D2_mid = maxd(acc->max_D2_mid, d2_ub);
        acc->max_K_mid  = maxd(acc->max_K_mid, K_ub);
        acc->max_A2_mid = maxd(acc->max_A2_mid, A2_ub);
    }
    if (r_ub >= 0.14) {
        double h30 = ddiv_up_mul(6.0, tm2d_abs_ub(&h.c[6]));
        double h21 = ddiv_up_mul(2.0, tm2d_abs_ub(&h.c[7]));
        double h12 = ddiv_up_mul(2.0, tm2d_abs_ub(&h.c[8]));
        double h03 = ddiv_up_mul(6.0, tm2d_abs_ub(&h.c[9]));
        double d3_sq = ddiv_up_add(
            ddiv_up_add(ddiv_up_mul(h30, h30), ddiv_up_mul(3.0, ddiv_up_mul(h21, h21))),
            ddiv_up_add(ddiv_up_mul(3.0, ddiv_up_mul(h12, h12)), ddiv_up_mul(h03, h03))
        );
        double d3_ub = (d3_sq > 0.0) ? ddiv_hi_d(ddiv_sqrt(ddiv_from_d(d3_sq))) : 0.0;
        double chr_ub = ddiv_up_mul(grad_ub, d2_ub); /* / g >= 1 */
        acc->max_grad_bulk = maxd(acc->max_grad_bulk, grad_ub);
        acc->max_D2_bulk   = maxd(acc->max_D2_bulk, d2_ub);
        acc->max_D3_bulk   = maxd(acc->max_D3_bulk, d3_ub);
        acc->max_K_bulk    = maxd(acc->max_K_bulk, K_ub);
        acc->max_A2_bulk   = maxd(acc->max_A2_bulk, A2_ub);
        acc->max_chr_bulk  = maxd(acc->max_chr_bulk, chr_ub);
    }
}

static inline void certify_one_cell(const g20a2a_ctx_t *ctx, int face_id,
                                    const tm2d *u, const tm2d *v, const tm2d *J,
                                    box_accum_t *acc) {
    certify_one_cell_ex(ctx, face_id, u, v, J, NULL, acc);
}

/* Single-box evaluation API for bit-exact cross-check against D18_p3a */
int g20a2a_eval_rect_box(const void *p, int face_id, int P,
                         double u0, double hu, double v0, double hv,
                         double *out_stats) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    tm2d u, v, J;
    tm2d_var_xi(&u, ddiv_from_d(u0), ddiv_from_d(hu), P);
    tm2d_var_eta(&v, ddiv_from_d(v0), ddiv_from_d(hv), P);
    tm2d_const(&J, ddiv_mul(ddiv_from_d(hu), ddiv_from_d(hv)), P);
    box_accum_t acc;
    box_accum_init(&acc);
    certify_one_cell(ctx, face_id, &u, &v, &J, &acc);
    if (acc.n_fail > 0) return 0;
    out_stats[0] = acc.y3_sq_ub;
    out_stats[1] = acc.y4_sq_ub;
    out_stats[2] = acc.max_pde_ub;
    out_stats[3] = ddiv_lo_d(acc.area_sum);
    out_stats[4] = ddiv_hi_d(acc.area_sum);
    out_stats[5] = acc.max_grad_all;
    out_stats[6] = acc.max_D2_all;
    out_stats[7] = acc.max_A2_mid;
    return 1;
}

/* ============================================================================
 * 6. 16-Thread Batch Certifier for General Packed `tm2d` Cell Arrays
 *    (Each cell provides 3 packed tm2ds: u(xi,eta), v(xi,eta), J(xi,eta)!)
 *    Layout per tm2d: (lenP * 3 + 1) doubles = [c[0].hi, c[0].lo, c[0].rad, ..., rem]
 * ============================================================================ */
typedef struct {
    const g20a2a_ctx_t *ctx;
    int face_id, P, n_cells;
    const double *cells_packed;
    int tid, n_threads;
    box_accum_t acc;
} cell_job_t;

static void unpack_tm2d(const double *src, int P, tm2d *out) {
    int n = tm2d_len(P);
    out->P = P;
    for (int i = 0; i < n; i++) {
        out->c[i] = ddiv_make(src[3 * i], src[3 * i + 1], src[3 * i + 2]);
    }
    out->rem = src[3 * n];
}

static void *cell_worker(void *arg) {
    cell_job_t *j = (cell_job_t *)arg;
    box_accum_init(&j->acc);
    int stride_tm = 3 * tm2d_len(j->P) + 1;
    int stride_cell = 3 * stride_tm;
    for (int i = j->tid; i < j->n_cells; i += j->n_threads) {
        const double *base = j->cells_packed + (size_t)i * stride_cell;
        tm2d u, v, J;
        unpack_tm2d(base, j->P, &u);
        unpack_tm2d(base + stride_tm, j->P, &v);
        unpack_tm2d(base + 2 * stride_tm, j->P, &J);
        certify_one_cell(j->ctx, j->face_id, &u, &v, &J, &j->acc);
    }
    return NULL;
}

/* Exported 16-thread batch certifier. Writes 30 doubles into `out_30` via box_accum_pack30. */
int g20a2a_certify_cells_batch(const void *p, int face_id, int P, int n_cells,
                               const double *cells_packed, int n_threads,
                               double *out_30) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    if (n_threads < 1) n_threads = 1;
    if (n_threads > n_cells) n_threads = (n_cells > 0) ? n_cells : 1;

    box_accum_t tot;
    box_accum_init(&tot);
    if (n_threads == 1) {
        cell_job_t job = {ctx, face_id, P, n_cells, cells_packed, 0, 1, {0}};
        cell_worker(&job);
        tot = job.acc;
    } else {
        pthread_attr_t attr;
        pthread_attr_init(&attr);
        pthread_attr_setstacksize(&attr, 16 * 1024 * 1024);
        pthread_t *ths = (pthread_t *)malloc((size_t)n_threads * sizeof(pthread_t));
        cell_job_t *jobs = (cell_job_t *)malloc((size_t)n_threads * sizeof(cell_job_t));
        for (int t = 0; t < n_threads; t++) {
            jobs[t] = (cell_job_t){ctx, face_id, P, n_cells, cells_packed, t, n_threads, {0}};
            pthread_create(&ths[t], &attr, cell_worker, &jobs[t]);
        }
        pthread_attr_destroy(&attr);
        for (int t = 0; t < n_threads; t++) {
            pthread_join(ths[t], NULL);
            box_accum_merge(&tot, &jobs[t].acc);
        }
        free(ths); free(jobs);
    }

    box_accum_pack30(&tot, out_30);
    return tot.n_fail;
}

/* ============================================================================
 * 7. 16-Thread 1D Edge Curve Krawczyk Certifier & Exact Arclength Derivatives!
 *
 * Certifies ALL 4 edge orbits on 1D intervals [t_a, t_b] mapped to xi in [-1, 1]:
 *   - edge_id == 0 (e12): y(xi) = bk * t(xi), solves h_1(u, y) - 2*u = 0 for u(xi)
 *     Residual: g_e12 = N_1 . (1,0,0) - (-1/2) [actually 60 deg with x=0 mirror: N_1_x + 1/2 = 0!]
 *     Also integrates planar hexagon area_3a = int (1 - z_{e12}) dy!
 *   - edge_id == 1 (e24): v(xi) linear on [v20, v21], solves X_2(u, v).x = 0 for u(xi)
 *     Residual: g_e24 = N_2 . (1,0,0) - (-1/2) [60 deg with x=0 mirror]
 *     Also integrates planar hexagon area_3b = int (1 - z_{e24}) (-dy)!
 *   - edge_id == 2 (e8):  u === 0, v(xi) = v22 * t(xi) on F2
 *     Residual (k_b = 0): g_e8 = h_2(0, v)
 *   - edge_id == 3 (e48): chord X(t) = p0 + t*d_ch + a(t)*q1 + b(t)*q2;
 *     2D Krawczyk solves r1 = h1(u1b,v1b) - h1bt = 0, r2 = h1(u1a,v1a) - h1at = 0!
 *     Residuals: inc48 (k_b=0: h2(u2,v2) - h2t), ang48_{x,y,z} (k_b=1: N1b + C3^T N1a + N2 = 0)!
 *
 * Also computes exact `t1d(K=4)` derivatives d^j g / ds^j along the certified edge curve
 * (using exact 1D chain rule wrt arclength s with ds/dt = |X'(t)| > 0), exact Y3 & Y4 edge
 * norms, exact signed HMRR Robin weights q_b and |q_b'|, and returns the exact `tm1d` edge
 * polynomials `(u_e, v_e)` for bit-exact 2D domain patching!
 * ============================================================================ */

/* Helper: 1D jet of order K <= 4 over `tm1d` (exact chain rule for arclength derivs!) */
typedef struct {
    int K, P;
    tm1d c[5]; /* c[k] = (1/k!) d^k f / dt^k */
} t1d_tm;

static inline void t1d_zero(t1d_tm *x, int K, int P) {
    x->K = K; x->P = P;
    for (int k = 0; k <= K; k++) tm1d_zero(&x->c[k], P);
}
static inline void t1d_add(const t1d_tm *a, const t1d_tm *b, t1d_tm *out, int K) {
    out->K = K; out->P = a->P;
    for (int k = 0; k <= K; k++) tm1d_add(&a->c[k], &b->c[k], &out->c[k]);
}
static inline void t1d_sub(const t1d_tm *a, const t1d_tm *b, t1d_tm *out, int K) {
    out->K = K; out->P = a->P;
    for (int k = 0; k <= K; k++) tm1d_sub(&a->c[k], &b->c[k], &out->c[k]);
}
static inline void t1d_scale(const t1d_tm *a, ddiv s, t1d_tm *out, int K) {
    out->K = K; out->P = a->P;
    for (int k = 0; k <= K; k++) tm1d_scale(&a->c[k], s, &out->c[k]);
}
static inline void t1d_mul(const t1d_tm *a, const t1d_tm *b, t1d_tm *out, int K) {
    t1d_tm res; t1d_zero(&res, K, a->P);
    for (int i = 0; i <= K; i++)
        for (int j = 0; j <= K - i; j++) {
            tm1d prod, sum;
            tm1d_mul(&a->c[i], &b->c[j], &prod);
            tm1d_add(&res.c[i + j], &prod, &sum);
            res.c[i + j] = sum;
        }
    *out = res;
}

static inline int tm1d_nonzero(const tm1d *a) {
    ddiv r = tm1d_range(a);
    return (ddiv_lo_d(r) > 0.0 || ddiv_hi_d(r) < 0.0);
}

static inline int tm1d_pos(const tm1d *a) {
    ddiv r = tm1d_range(a);
    return (ddiv_lo_d(r) > 0.0);
}

static void tm1d_inv_via_tm2d(const tm1d *a, tm1d *out) {
    tm2d m, im; tm1d_to_tm2d_xi(a, &m); tm2d_inv(&m, &im); tm2d_to_tm1d_xi(&im, out);
}
static void tm1d_sqrt_via_tm2d(const tm1d *a, tm1d *out) {
    tm2d m, sm; tm1d_to_tm2d_xi(a, &m); tm2d_sqrt(&m, &sm); tm2d_to_tm1d_xi(&sm, out);
}

static void t1d_inv(const t1d_tm *a, t1d_tm *out, int K) {
    /* Exact 1D jet reciprocal: b[0] = 1/a[0], b[k] = -(1/a[0]) * sum_{j=1}^k a[j]*b[k-j] */
    t1d_tm res; t1d_zero(&res, K, a->P);
    tm1d inv0; tm1d_inv_via_tm2d(&a->c[0], &inv0);
    res.c[0] = inv0;
    for (int k = 1; k <= K; k++) {
        tm1d acc; tm1d_zero(&acc, a->P);
        for (int j = 1; j <= k; j++) {
            tm1d prod, sum;
            tm1d_mul(&a->c[j], &res.c[k - j], &prod);
            tm1d_add(&acc, &prod, &sum); acc = sum;
        }
        tm1d_mul(&inv0, &acc, &res.c[k]);
        tm1d_scale(&res.c[k], ddiv_from_d(-1.0), &res.c[k]);
    }
    *out = res;
}

static void t1d_sqrt(const t1d_tm *a, t1d_tm *out, int K) {
    /* Exact 1D jet square root: b[0] = sqrt(a[0]), b[k] = (a[k] - sum_{j=1}^{k-1} b[j]b[k-j]) / (2 b[0]) */
    t1d_tm res; t1d_zero(&res, K, a->P);
    tm1d s0, inv2s0;
    tm1d_sqrt_via_tm2d(&a->c[0], &s0);
    tm1d_scale(&s0, ddiv_from_d(2.0), &inv2s0);
    tm1d_inv_via_tm2d(&inv2s0, &inv2s0);
    res.c[0] = s0;
    for (int k = 1; k <= K; k++) {
        tm1d acc = a->c[k];
        for (int j = 1; j < k; j++) {
            tm1d prod, diff;
            tm1d_mul(&res.c[j], &res.c[k - j], &prod);
            tm1d_sub(&acc, &prod, &diff); acc = diff;
        }
        tm1d_mul(&acc, &inv2s0, &res.c[k]);
    }
    *out = res;
}

/* Compose a 2D jet h(u, v) (`t2d_tm(K)`) along a 1D curve jet (u(t), v(t)) (`t1d_tm(K)` with du[0]=dv[0]=0)! */
static void compose_2d_along_1d(const t2d_tm *h2, const t1d_tm *du, const t1d_tm *dv, int K, t1d_tm *out) {
    int P = du->P;
    t1d_tm dup[5], dvp[5];
    t1d_zero(&dup[0], K, P); tm1d_const(&dup[0].c[0], ddiv_one(), P);
    t1d_zero(&dvp[0], K, P); tm1d_const(&dvp[0].c[0], ddiv_one(), P);
    for (int m = 1; m <= K; m++) {
        t1d_mul(&dup[m - 1], du, &dup[m], K);
        t1d_mul(&dvp[m - 1], dv, &dvp[m], K);
    }
    t1d_zero(out, K, P);
    for (int s = 0; s <= K; s++) {
        for (int b = 0; b <= s; b++) {
            int a = s - b;
            tm1d hc;
            tm2d_to_tm1d_xi(&h2->c[t2d_tm_idx(a, b)], &hc);
            t1d_tm mon;
            t1d_mul(&dup[a], &dvp[b], &mon, K);
            for (int k = s; k <= K; k++) {
                tm1d prod, sum;
                tm1d_mul(&hc, &mon.c[k], &prod);
                tm1d_add(&out->c[k], &prod, &sum);
                out->c[k] = sum;
            }
        }
    }
}

/* Convert t-derivatives f_t (t1d_tm(K): c[k] = (1/k!) d^k f / dt^k) to exact arclength
 * derivatives d^j f / ds^j (j = 0..K) given speed ds/dt = spd_t (t1d_tm(K-1))!
 * Uses exact Faà di Bruno recurrence: (d/ds) g = (1/spd) * (d/dt) g! */
static void t1d_to_arclength_derivs(const t1d_tm *f_t, const t1d_tm *spd_t, int K, tm1d ds_out[5]) {
    t1d_tm inv_spd;
    t1d_inv(spd_t, &inv_spd, (K > 0) ? (K - 1) : 0);

    t1d_tm cur = *f_t;
    ds_out[0] = cur.c[0];
    for (int j = 1; j <= K; j++) {
        int km = K - j;
        t1d_tm df_dt, next;
        t1d_zero(&df_dt, km, cur.P);
        for (int m = 0; m <= km; m++) {
            tm1d_scale(&cur.c[m + 1], ddiv_from_d((double)(m + 1)), &df_dt.c[m]);
        }
        t1d_mul(&inv_spd, &df_dt, &next, km);
        ds_out[j] = next.c[0];
        cur = next;
    }
}

/* Evaluate exact 1D face normal jet N(t) = (N0 - hu*Eu - hv*Ev) / sqrt(1 + hu^2 + hv^2) of order K <= 3! */
static void eval_normal_1d_jet(const g20a2a_ctx_t *ctx, int face_id,
                               const t2d_tm *h2, const t1d_tm *du, const t1d_tm *dv, int K,
                               t1d_tm N_out[3], t1d_tm *hu_out, t1d_tm *hv_out) {
    /* Build 2D jets of hu and hv (order K) from h2 (order K+1)! */
    t2d_tm hu2, hv2;
    t2d_tm_zero(&hu2, K, h2->P);
    t2d_tm_zero(&hv2, K, h2->P);
    for (int s = 0; s <= K; s++) {
        for (int b = 0; b <= s; b++) {
            int a = s - b, dst = t2d_tm_idx(a, b);
            tm2d_scale(&h2->c[t2d_tm_idx(a + 1, b)], ddiv_from_d((double)(a + 1)), &hu2.c[dst]);
            tm2d_scale(&h2->c[t2d_tm_idx(a, b + 1)], ddiv_from_d((double)(b + 1)), &hv2.c[dst]);
        }
    }
    t1d_tm hu, hv;
    compose_2d_along_1d(&hu2, du, dv, K, &hu);
    compose_2d_along_1d(&hv2, du, dv, K, &hv);
    if (hu_out) *hu_out = hu;
    if (hv_out) *hv_out = hv;

    t1d_tm hu2t, hv2t, g, sqg, ig;
    t1d_mul(&hu, &hu, &hu2t, K);
    t1d_mul(&hv, &hv, &hv2t, K);
    t1d_add(&hu2t, &hv2t, &g, K);
    g.c[0].c[0] = ddiv_add(g.c[0].c[0], ddiv_one());
    t1d_sqrt(&g, &sqg, K);
    t1d_inv(&sqg, &ig, K);

    const ddiv *Eu = (face_id == 0) ? ctx->E1_U : ctx->E2_U;
    const ddiv *Ev = (face_id == 0) ? ctx->E1_V : ctx->E2_V;
    const ddiv *N0 = (face_id == 0) ? ctx->N1_0 : ctx->N2_0;
    for (int m = 0; m < 3; m++) {
        t1d_tm p1, p2, num;
        t1d_scale(&hu, ddiv_neg(Eu[m]), &p1, K);
        t1d_scale(&hv, ddiv_neg(Ev[m]), &p2, K);
        t1d_add(&p1, &p2, &num, K);
        num.c[0].c[0] = ddiv_add(num.c[0].c[0], N0[m]);
        t1d_mul(&num, &ig, &N_out[m], K);
    }
}

/* Accumulate weighted 1D edge norm squared (Y3 and Y4) on interval xi in [-1, 1] with speed ds/dxi = spd_xi:
 *   For k_b = 0: j = 0..4, weight^2(j) = rho^{2*(j - gamma) - 1} * R0^{2*j - 1}
 *   For k_b = 1: j = 0..3, weight^2(j) = rho^{2*(j + 1 - gamma) - 1} * R0^{2*j + 1}
 *   Note: `by_ord_sq[j]` stores exact upper bound on int weight^2(j) |d^j g / ds^j|^2 ds! */
static void accum_edge_deriv_norms(const tm1d ds_g[5], int kb, double r_lb, double r_ub,
                                   double spd_ub, double by_ord_sq[5], double *linf_ub) {
    int max_j = 4 - kb;
    *linf_ub = maxd(*linf_ub, tm1d_abs_ub(&ds_g[0]));

    ddiv R0_iv = ddiv_from_d(0.14);
    ddiv rho_lb_iv = ddiv_div(ddiv_from_d(r_lb), R0_iv);
    ddiv rho_ub_iv = ddiv_div(ddiv_from_d(r_ub), R0_iv);
    if (ddiv_lo_d(rho_lb_iv) > 1.0) rho_lb_iv = ddiv_one();
    if (ddiv_hi_d(rho_ub_iv) > 1.0) rho_ub_iv = ddiv_one();

    for (int j = 0; j <= max_j; j++) {
        double p_rho = 2.0 * ((double)(j + kb) - 2.75) - 1.0; /* exponent of rho^2 */
        int p_r0 = 2 * (j + kb) - 1;
        ddiv rho_w = (p_rho < 0.0)
                   ? ddiv_pow(rho_lb_iv, ddiv_from_d(p_rho))
                   : ddiv_pow(rho_ub_iv, ddiv_from_d(p_rho));
        ddiv r0_w = ddiv_pow(R0_iv, ddiv_from_d((double)p_r0));
        double w_sq = ddiv_up_mul(ddiv_hi_d(rho_w), ddiv_hi_d(r0_w));
        double l2_sq = tm1d_l2_sq_ub(&ds_g[j]);
        double contrib = ddiv_up_mul(ddiv_up_mul(w_sq, spd_ub), l2_sq);
        by_ord_sq[j] = ddiv_up_add(by_ord_sq[j], contrib);
    }
}

static void t1d_cross(const t1d_tm a[3], const t1d_tm b[3], t1d_tm out[3], int K) {
    t1d_tm p1, p2;
    t1d_mul(&a[1], &b[2], &p1, K); t1d_mul(&a[2], &b[1], &p2, K); t1d_sub(&p1, &p2, &out[0], K);
    t1d_mul(&a[2], &b[0], &p1, K); t1d_mul(&a[0], &b[2], &p2, K); t1d_sub(&p1, &p2, &out[1], K);
    t1d_mul(&a[0], &b[1], &p1, K); t1d_mul(&a[1], &b[0], &p2, K); t1d_sub(&p1, &p2, &out[2], K);
}

static void t1d_dot(const t1d_tm a[3], const t1d_tm b[3], t1d_tm *out, int K) {
    t1d_tm p0, p1, p2, s;
    t1d_mul(&a[0], &b[0], &p0, K);
    t1d_mul(&a[1], &b[1], &p1, K);
    t1d_mul(&a[2], &b[2], &p2, K);
    t1d_add(&p0, &p1, &s, K);
    t1d_add(&s, &p2, out, K);
}

static void t1d_normalize3(const t1d_tm v[3], t1d_tm out[3], int K) {
    t1d_tm n2, n, inv_n;
    t1d_dot(v, v, &n2, K);
    t1d_sqrt(&n2, &n, K);
    t1d_inv(&n, &inv_n, K);
    for (int m = 0; m < 3; m++) t1d_mul(&v[m], &inv_n, &out[m], K);
}

/* Exact 1D jet (order K=1) of conormal normal curvature kappa_eta = sign_N * II(eta, eta)
 * along a unit tangent vector `eta_face[3]` already in face `face_id`'s 3D frame! */
static void eval_conormal_kappa_1d(const g20a2a_ctx_t *ctx, int face_id,
                                   const t2d_tm *h, const t1d_tm *du, const t1d_tm *dv,
                                   const t1d_tm *hu, const t1d_tm *hv,
                                   const t1d_tm eta_face[3], double sign_N,
                                   t1d_tm *kappa_out) {
    int P = hu->P;
    const ddiv *Eu = (face_id == 0) ? ctx->E1_U : ctx->E2_U;
    const ddiv *Ev = (face_id == 0) ? ctx->E1_V : ctx->E2_V;
    const ddiv *N0 = (face_id == 0) ? ctx->N1_0 : ctx->N2_0;

    /* X_u = E_u + hu * N0, X_v = E_v + hv * N0 in t1d_tm(K=1) */
    t1d_tm Xu[3], Xv[3], ru, rv;
    for (int m = 0; m < 3; m++) {
        t1d_scale(hu, N0[m], &Xu[m], 1); Xu[m].c[0].c[0] = ddiv_add(Xu[m].c[0].c[0], Eu[m]);
        t1d_scale(hv, N0[m], &Xv[m], 1); Xv[m].c[0].c[0] = ddiv_add(Xv[m].c[0].c[0], Ev[m]);
    }
    t1d_dot(eta_face, Xu, &ru, 1);
    t1d_dot(eta_face, Xv, &rv, 1);

    /* Metric M = [[1+hu^2, hu*hv], [hu*hv, 1+hv^2]], det = g = 1 + hu^2 + hv^2 */
    t1d_tm hu2, hv2, huhv, g, inv_g, sqg, inv_sqg, op_hv2, op_hu2;
    t1d_mul(hu, hu, &hu2, 1);
    t1d_mul(hv, hv, &hv2, 1);
    t1d_mul(hu, hv, &huhv, 1);
    t1d_add(&hu2, &hv2, &g, 1); g.c[0].c[0] = ddiv_add(g.c[0].c[0], ddiv_one());
    t1d_inv(&g, &inv_g, 1);
    t1d_sqrt(&g, &sqg, 1);
    t1d_inv(&sqg, &inv_sqg, 1);

    op_hv2 = hv2; op_hv2.c[0].c[0] = ddiv_add(op_hv2.c[0].c[0], ddiv_one());
    op_hu2 = hu2; op_hu2.c[0].c[0] = ddiv_add(op_hu2.c[0].c[0], ddiv_one());

    t1d_tm p1, p2, a_num, b_num, a_c, b_c;
    t1d_mul(&op_hv2, &ru, &p1, 1); t1d_mul(&huhv, &rv, &p2, 1); t1d_sub(&p1, &p2, &a_num, 1);
    t1d_mul(&op_hu2, &rv, &p1, 1); t1d_mul(&huhv, &ru, &p2, 1); t1d_sub(&p1, &p2, &b_num, 1);
    t1d_mul(&a_num, &inv_g, &a_c, 1);
    t1d_mul(&b_num, &inv_g, &b_c, 1);

    /* Build K=1 2D jets of huu, huv, hvv from h (K>=3) and compose along (du, dv)! */
    t2d_tm huu2, huv2, hvv2;
    t2d_tm_zero(&huu2, 1, P); t2d_tm_zero(&huv2, 1, P); t2d_tm_zero(&hvv2, 1, P);
    for (int s = 0; s <= 1; s++) {
        for (int b = 0; b <= s; b++) {
            int a = s - b, dst = t2d_tm_idx(a, b);
            tm2d_scale(&h->c[t2d_tm_idx(a + 2, b)], ddiv_from_d((double)((a + 2) * (a + 1))), &huu2.c[dst]);
            tm2d_scale(&h->c[t2d_tm_idx(a + 1, b + 1)], ddiv_from_d((double)((a + 1) * (b + 1))), &huv2.c[dst]);
            tm2d_scale(&h->c[t2d_tm_idx(a, b + 2)], ddiv_from_d((double)((b + 2) * (b + 1))), &hvv2.c[dst]);
        }
    }
    t1d_tm huu, huv, hvv;
    compose_2d_along_1d(&huu2, du, dv, 1, &huu);
    compose_2d_along_1d(&huv2, du, dv, 1, &huv);
    compose_2d_along_1d(&hvv2, du, dv, 1, &hvv);

    t1d_tm a2, ab, b2, t1, t2, t3, ii_num;
    t1d_mul(&a_c, &a_c, &a2, 1);
    t1d_mul(&a_c, &b_c, &ab, 1);
    t1d_mul(&b_c, &b_c, &b2, 1);
    t1d_mul(&huu, &a2, &t1, 1);
    t1d_mul(&huv, &ab, &t2, 1); t1d_scale(&t2, ddiv_from_d(2.0), &t2, 1);
    t1d_mul(&hvv, &b2, &t3, 1);
    t1d_add(&t1, &t2, &ii_num, 1);
    t1d_add(&ii_num, &t3, &ii_num, 1);
    t1d_mul(&ii_num, &inv_sqg, kappa_out, 1);
    if (sign_N < 0.0) t1d_scale(kappa_out, ddiv_from_d(-1.0), kappa_out, 1);
}

static void pack_tm1d(const tm1d *a, double *dst) {
    int P = a->P;
    for (int k = 0; k <= P; k++) {
        dst[3 * k]     = a->c[k].hi;
        dst[3 * k + 1] = a->c[k].lo;
        dst[3 * k + 2] = a->c[k].rad;
    }
    dst[3 * (P + 1)] = a->rem;
}

static void unpack_tm1d(const double *src, int P, tm1d *out) {
    out->P = P;
    for (int k = 0; k <= P; k++) {
        out->c[k] = ddiv_make(src[3 * k], src[3 * k + 1], src[3 * k + 2]);
    }
    out->rem = src[3 * (P + 1)];
}

/* Compute exact 1D implicit curve derivatives (u(t), v(t)) on e12, e24, e8, e48, certify residuals,
 * exact conormal HMRR Robin weights q_b and |q_b'|, curvature |kappa_3D|, planar hexagon area_3,
 * exact edge length, and optionally export certified (u, v, du/dxi, dv/dxi) `tm1d`s! */
static int certify_edge_seg(const g20a2a_ctx_t *ctx, int edge_id, int P,
                            ddiv t0, ddiv ht,
                            double by_ord_sq[5], double *linf_ub,
                            double ang_ord_sq[5], double *ang_linf_ub,
                            double *max_kg_ub, double *q_lo, double *q_hi, double *max_qp_ub,
                            double *q2_lo, double *q2_hi,
                            double *q3_lo, double *q3_hi,
                            ddiv *area3_acc, ddiv *len_acc,
                            double *curve_out_packed,
                            double *seg_asymp20) {
    /* Parameterize t(xi) = t0 + ht * xi, xi in [-1, 1] (dt/dxi = ht!) */
    tm1d t_tm;
    tm1d_var(&t_tm, t0, ht, P);

    if (edge_id == 0) {
        /* e12 on F1: y(xi) = bk * t(xi), solve h_1(u, y) - 2*u = 0 for u(xi)! */
        tm1d y_tm;
        tm1d_scale(&t_tm, ctx->bk, &y_tm);
        tm2d y2; tm1d_to_tm2d_xi(&y_tm, &y2);

        /* Candidate polynomial u0(xi) via 6 Newton steps in tm2d (K=1) */
        tm2d u0;
        tm2d_const(&u0, ddiv_from_d(0.289), P);
        for (int it = 0; it < 7; it++) {
            t2d_tm h1;
            if (!eval_h_face_t2d_tm(ctx, 0, &u0, &y2, 1, &h1)) return 0;
            tm2d two_u, f, fp, inv_fp, step, un;
            tm2d_scale(&u0, ddiv_from_d(2.0), &two_u);
            tm2d_sub(&h1.c[0], &two_u, &f);
            fp = h1.c[1]; fp.c[0] = ddiv_sub(fp.c[0], ddiv_from_d(2.0));
            if (!tm2d_nonzero(&fp)) return 0;
            tm2d_inv(&fp, &inv_fp);
            tm2d_mul(&f, &inv_fp, &step);
            tm2d_sub(&u0, &step, &un);
            tm2d_midpoint_poly(&un, &u0);
            if (tm2d_abs_ub(&step) < 1e-26) break;
        }
        /* Krawczyk certification of u* in u0 + [-R_u, +R_u]: fixed point of G(u) = h1(u, y) / 2!
         * Since |h1_u / 2| <= 0.1 << 1, Banach contraction closes in 1 step! */
        t2d_tm h1_0;
        if (!eval_h_face_t2d_tm(ctx, 0, &u0, &y2, 1, &h1_0)) return 0;
        tm2d half_h1, diff0;
        tm2d_scale(&h1_0.c[0], ddiv_from_d(0.5), &half_h1);
        tm2d_sub(&u0, &half_h1, &diff0);
        double res_ub = tm2d_abs_ub(&diff0);
        double R_u = ddiv_up_add(ddiv_up_mul(4.0, res_ub), 1e-30);
        tm2d u_cert = u0; u_cert.rem = R_u;
        t2d_tm h1_b;
        if (!eval_h_face_t2d_tm(ctx, 0, &u_cert, &y2, 1, &h1_b)) return 0;
        double lip = ddiv_up_mul(0.5, tm2d_abs_ub(&h1_b.c[1]));
        if (!(lip < 0.8)) return 0;
        double req = ddiv_up_div(res_ub, ddiv_dn_sub(1.0, lip));
        if (!(req <= R_u)) return 0;
        u_cert.rem = req;

        /* Evaluate full K=4 jet of h1 at certified (u_cert, y2)! */
        t2d_tm h1;
        if (!eval_h_face_t2d_tm(ctx, 0, &u_cert, &y2, 4, &h1)) return 0;

        /* Exact 1D implicit differentiation of h1(u(xi), y(xi)) = 2 u(xi) for u(xi) jet (K=4)!
         * Parameter xi has dy/dxi = bk*ht (exact constant!), higher y derivs == 0! */
        ddiv dy_dxi = ddiv_mul(ctx->bk, ht);
        t1d_tm du, dv;
        t1d_zero(&du, 4, P); t1d_zero(&dv, 4, P);
        tm1d_const(&dv.c[1], dy_dxi, P);
        tm1d h1u_0, h1v_0, den, inv_den;
        tm2d_to_tm1d_xi(&h1.c[1], &h1u_0);
        tm2d_to_tm1d_xi(&h1.c[2], &h1v_0);
        den = h1u_0; den.c[0] = ddiv_sub(den.c[0], ddiv_from_d(2.0));
        if (!tm1d_nonzero(&den)) return 0;
        tm1d_inv_via_tm2d(&den, &inv_den);
        /* k = 1: (h1_u - 2) u' + h1_v y' = 0 => u' = -h1_v * y' / (h1_u - 2) */
        tm1d_scale(&h1v_0, ddiv_neg(dy_dxi), &du.c[1]);
        tm1d_mul(&du.c[1], &inv_den, &du.c[1]);
        for (int k = 2; k <= 4; k++) {
            t1d_tm comp;
            /* Zero degree-k of du so compose gives strictly lower-order nonlinear terms! */
            tm1d_zero(&du.c[k], P);
            compose_2d_along_1d(&h1, &du, &dv, k, &comp);
            /* At order k: comp.c[k] = (h1_u * 0 + nonlinear(du_{<k}, dv)) = - (h1_u - 2) * du.c[k]! */
            tm1d neg_rhs;
            tm1d_scale(&comp.c[k], ddiv_from_d(-1.0), &neg_rhs);
            tm1d_mul(&neg_rhs, &inv_den, &du.c[k]);
        }

        /* Exact 3D curve X(xi) = u*E1_U + y*E1_V + h1*N1_0 (with h1 === 2*u on e12 -> X_x = 0 identically!):
         * X'(xi) = u'*(E1_U + 2*N1_0) + y'*E1_V = (0, y', sqrt(5)*u')! Speed = sqrt(y'^2 + 5*u'^2)! */
        t1d_tm u_pr, y_pr, u_pr2, y_pr2, spd2, spd;
        t1d_zero(&u_pr, 3, P); t1d_zero(&y_pr, 3, P);
        for (int m = 0; m <= 3; m++) tm1d_scale(&du.c[m + 1], ddiv_from_d((double)(m + 1)), &u_pr.c[m]);
        tm1d_const(&y_pr.c[0], dy_dxi, P);
        t1d_mul(&u_pr, &u_pr, &u_pr2, 3);
        t1d_scale(&u_pr2, ddiv_from_d(5.0), &u_pr2, 3);
        t1d_mul(&y_pr, &y_pr, &y_pr2, 3);
        t1d_add(&u_pr2, &y_pr2, &spd2, 3);
        if (!tm1d_pos(&spd2.c[0])) return 0;
        t1d_sqrt(&spd2, &spd, 3);
        if (!tm1d_pos(&spd.c[0])) return 0;

        /* Exact normal N1(xi) jet (K=3) and e12 residual g_e12 = N1_x - (-1/2) = N1_x + 0.5 (60 deg with x=0)!
         * Wait: verify sign of N1_x on e12! E1_U=(-2/s5,0,1/s5), N1_0=(1/s5,0,2/s5), hu ~ 0:
         * N1_x ~ +1/sqrt(5) ~ +0.4472 -> at 60 deg with x=0 mirror, N1_x = +1/2!
         * Let's verify: mirror sends (x,y,z)->(-x,y,z), N1_mir = (-N1_x, N1_y, N1_z),
         * N1 . N1_mir = -N1_x^2 + N1_y^2 + N1_z^2 = 1 - 2*N1_x^2 = cos(120 deg) = -1/2 => N1_x^2 = 3/4?
         * WAIT A SECOND!! CHECK THAT SIGN RIGHT NOW!
         * Between F1 and its x=0 mirror image F1', the planar hexagon lies ON x=0 with normal (1,0,0)!
         * So F1 meets the planar hexagon at 120 deg (angle between normals = 60 deg or 120 deg -> |N1_x| = 1/2)!
         * Check N1_0 . (1,0,0) = +1/sqrt(5) = +0.4472 -> close to +0.5! So g_e12 = N1_x - 0.5!! */
        t1d_tm N1[3], hu1, hv1;
        eval_normal_1d_jet(ctx, 0, &h1, &du, &dv, 3, N1, &hu1, &hv1);
        t1d_tm g_e12 = N1[0];
        g_e12.c[0].c[0] = ddiv_sub(g_e12.c[0].c[0], ddiv_from_d(0.5));
        tm1d ds_g[5];
        t1d_to_arclength_derivs(&g_e12, &spd, 3, ds_g);

        /* Distance r to corner v12 = (u12, v12) (the only corner on e12!) */
        tm2d dx = u_cert, dy = y2, dx2, dy2, r2;
        dx.c[0] = ddiv_sub(dx.c[0], ctx->f1_c[2].u0);
        dy.c[0] = ddiv_sub(dy.c[0], ctx->f1_c[2].v0);
        tm2d_mul(&dx, &dx, &dx2); tm2d_mul(&dy, &dy, &dy2); tm2d_add(&dx2, &dy2, &r2);
        ddiv rr = ddiv_sqrt(tm2d_range(&r2));
        double spd_ub = ddiv_hi_d(tm1d_range(&spd.c[0]));
        accum_edge_deriv_norms(ds_g, 1, ddiv_lo_d(rr), ddiv_hi_d(rr), spd_ub, by_ord_sq, linf_ub);
        ddiv seg_len = tm1d_integral_unit(&spd.c[0]);
        *len_acc = ddiv_add(*len_acc, seg_len);

        /* Exact planar hexagon quarter-area piece: int (1 - z_e12) dy = int_{-1}^1 (1 - sqrt(5)*u) * dy_dxi dxi! */
        tm1d u1d, z1d, omz;
        tm2d_to_tm1d_xi(&u_cert, &u1d);
        ddiv s5 = ddiv_sqrt(ddiv_from_d(5.0));
        tm1d_scale(&u1d, ddiv_neg(s5), &z1d);
        z1d.c[0] = ddiv_add(z1d.c[0], ddiv_one());
        tm1d_scale(&z1d, dy_dxi, &omz);
        *area3_acc = ddiv_add(*area3_acc, tm1d_integral_unit(&omz));

        /* Exact HMRR Robin weight q_e12 via conormal normal curvature kappa_1 = II(eta_1, eta_1)!
         * On e12: X'(xi) = (0, dy_dxi, sqrt(5)*u'(xi)), unit tangent tau = X' / spd;
         * Outward conormal eta_1 = N1 x tau (strictly verified eta_1 . E1_U > 0 => tau x eta_1 = +N1!).
         * Across x=0 mirror (nh = (1,0,0), N1_x ~ +0.5): N2_t = (+N1_x, -N1_y, -N1_z), k2 = -k1, k3 = 0. */
        t1d_tm X_pr3[3], tau[3], eta1[3], inv_spd1;
        t1d_inv(&spd, &inv_spd1, 1);
        t1d_zero(&X_pr3[0], 1, P);
        t1d_zero(&X_pr3[1], 1, P); tm1d_const(&X_pr3[1].c[0], dy_dxi, P);
        t1d_scale(&u_pr, s5, &X_pr3[2], 1);
        for (int m = 0; m < 3; m++) t1d_mul(&X_pr3[m], &inv_spd1, &tau[m], 1);
        t1d_cross(N1, tau, eta1, 1);
        /* Verify outward orientation eta1 . E1_U > 0 (flip tau if < 0; fail if straddles 0) */
        ddiv dot_out = ddiv_zero();
        for (int m = 0; m < 3; m++) dot_out = ddiv_add(dot_out, ddiv_mul(tm1d_range(&eta1[m].c[0]), ctx->E1_U[m]));
        if (ddiv_hi_d(dot_out) < 0.0) {
            for (int m = 0; m < 3; m++) {
                t1d_scale(&tau[m], ddiv_from_d(-1.0), &tau[m], 1);
                t1d_scale(&eta1[m], ddiv_from_d(-1.0), &eta1[m], 1);
            }
        } else if (!(ddiv_lo_d(dot_out) > 0.0)) return 0;

        t1d_tm k1, q_e12;
        eval_conormal_kappa_1d(ctx, 0, &h1, &du, &dv, &hu1, &hv1, eta1, +1.0, &k1);
        /* Check cyclic order sign: eta1 . N2_t where N2_t = (+N1[0], -N1[1], -N1[2])! */
        ddiv dot_c = ddiv_sub(ddiv_sub(ddiv_mul(tm1d_range(&eta1[0].c[0]), tm1d_range(&N1[0].c[0])),
                                       ddiv_mul(tm1d_range(&eta1[1].c[0]), tm1d_range(&N1[1].c[0]))),
                              ddiv_mul(tm1d_range(&eta1[2].c[0]), tm1d_range(&N1[2].c[0])));
        ddiv is3 = ddiv_inv(ddiv_sqrt(ddiv_from_d(3.0)));
        if (ddiv_lo_d(dot_c) > 0.0) t1d_scale(&k1, ddiv_neg(is3), &q_e12, 1);
        else if (ddiv_hi_d(dot_c) < 0.0) t1d_scale(&k1, is3, &q_e12, 1);
        else return 0;

        tm1d dq_ds[5];
        t1d_to_arclength_derivs(&q_e12, &spd, 1, dq_ds);
        ddiv q_rng = tm1d_range(&q_e12.c[0]);
        *q_lo = mind(*q_lo, ddiv_lo_d(q_rng));
        *q_hi = maxd(*q_hi, ddiv_hi_d(q_rng));
        *max_qp_ub = maxd(*max_qp_ub, tm1d_abs_ub(&dq_ds[1]));

        /* Planar curve curvature |kappa_3D| = |y' * sqrt(5) * u''| / spd^3 >= |kappa_g| */
        tm1d X_tt_z0, spd3;
        tm1d_scale(&du.c[2], ddiv_mul_d(s5, 2.0), &X_tt_z0);
        tm1d_mul(&spd2.c[0], &spd.c[0], &spd3);
        double k3d_ub = ddiv_up_div(ddiv_up_mul(ddiv_abs_ub(dy_dxi), tm1d_abs_ub(&X_tt_z0)), ddiv_lo_d(tm1d_range(&spd3)));
        *max_kg_ub = maxd(*max_kg_ub, k3d_ub);

        if (seg_asymp20) {
            /* Exact 3D Euclidean distance to 24k corner v12 = (u0, v0, h0) and exact signed geodesic curvature! */
            tm2d dh1 = h1.c[0], dh1_2, r3d_sq;
            dh1.c[0] = ddiv_sub(dh1.c[0], ctx->f1_c[2].h0);
            tm2d_mul(&dh1, &dh1, &dh1_2);
            tm2d_add(&r2, &dh1_2, &r3d_sq);
            ddiv r3d = ddiv_sqrt(tm2d_range(&r3d_sq));
            tm1d kg_num;
            tm1d_mul(&X_tt_z0, &eta1[2].c[0], &kg_num);
            ddiv kg_rng = ddiv_div(tm1d_range(&kg_num), tm1d_range(&spd2.c[0]));
            memset(seg_asymp20, 0, 20 * sizeof(double));
            seg_asymp20[0]  = 1.0; seg_asymp20[1] = 1.0;
            seg_asymp20[2]  = ddiv_lo_d(r3d); seg_asymp20[3] = ddiv_hi_d(r3d);
            seg_asymp20[4]  = ddiv_lo_d(q_rng); seg_asymp20[5] = ddiv_hi_d(q_rng);
            seg_asymp20[10] = tm1d_abs_ub(&dq_ds[1]);
            seg_asymp20[11] = ddiv_lo_d(kg_rng); seg_asymp20[12] = ddiv_hi_d(kg_rng);
            seg_asymp20[17] = k3d_ub;
            seg_asymp20[18] = ddiv_lo_d(seg_len); seg_asymp20[19] = ddiv_hi_d(seg_len);
        }

        if (curve_out_packed) {
            /* Pack 4 tm1ds: u1d, y_tm, du/dxi, dy/dxi! */
            tm1d dy_tm; tm1d_const(&dy_tm, dy_dxi, P);
            int st1 = 3 * (P + 1) + 1;
            pack_tm1d(&u1d,     curve_out_packed + 0 * st1);
            pack_tm1d(&y_tm,    curve_out_packed + 1 * st1);
            pack_tm1d(&du.c[1], curve_out_packed + 2 * st1);
            pack_tm1d(&dy_tm,   curve_out_packed + 3 * st1);
        }
        return 1;
    }

    if (edge_id == 1) {
        /* e24 on F2: v(xi) = v20 + t*(v21 - v20), solve X_2.x = 0.5 + u*E2_U[0] + v*E2_V[0] + h2(u,v)*N2_0[0] = 0! */
        ddiv v20 = ctx->f2_c[0].v0, v21 = ctx->f2_c[1].v0;
        ddiv dv_dt = ddiv_sub(v21, v20);
        tm1d v_tm;
        tm1d_scale(&t_tm, dv_dt, &v_tm);
        v_tm.c[0] = ddiv_add(v_tm.c[0], v20);
        tm2d v2; tm1d_to_tm2d_xi(&v_tm, &v2);

        ddiv cu = ctx->E2_U[0], cv = ctx->E2_V[0], cn = ctx->N2_0[0], half = ddiv_from_d(0.5);
        ddiv u_lin = ddiv_add(ctx->f2_c[0].u0, ddiv_mul(t0, ddiv_sub(ctx->f2_c[1].u0, ctx->f2_c[0].u0)));
        tm2d u0; tm2d_const(&u0, u_lin, P);
        for (int it = 0; it < 7; it++) {
            t2d_tm h2;
            if (!eval_h_face_t2d_tm(ctx, 1, &u0, &v2, 1, &h2)) return 0;
            tm2d p1, p2, p3, f, fp, inv_fp, step, un;
            tm2d_scale(&u0, cu, &p1); tm2d_scale(&v2, cv, &p2); tm2d_scale(&h2.c[0], cn, &p3);
            tm2d_add(&p1, &p2, &f); tm2d_add(&f, &p3, &f); f.c[0] = ddiv_add(f.c[0], half);
            tm2d_scale(&h2.c[1], cn, &fp); fp.c[0] = ddiv_add(fp.c[0], cu);
            if (!tm2d_nonzero(&fp)) return 0;
            tm2d_inv(&fp, &inv_fp);
            tm2d_mul(&f, &inv_fp, &step);
            tm2d_sub(&u0, &step, &un);
            tm2d_midpoint_poly(&un, &u0);
            if (tm2d_abs_ub(&step) < 1e-26) break;
        }
        /* Banach/Krawczyk on G(u) = -(0.5 + cv*v + cn*h2(u, v)) / cu (|cn/cu * h2_u| <= 0.15 << 1!) */
        ddiv inv_cu = ddiv_inv(cu);
        t2d_tm h2_0;
        if (!eval_h_face_t2d_tm(ctx, 1, &u0, &v2, 1, &h2_0)) return 0;
        tm2d p1, p2, p3, g0, diff0;
        tm2d_scale(&v2, cv, &p1); tm2d_scale(&h2_0.c[0], cn, &p2); tm2d_add(&p1, &p2, &p3);
        p3.c[0] = ddiv_add(p3.c[0], half);
        tm2d_scale(&p3, ddiv_neg(inv_cu), &g0);
        tm2d_sub(&u0, &g0, &diff0);
        double res_ub = tm2d_abs_ub(&diff0);
        double R_u = ddiv_up_add(ddiv_up_mul(4.0, res_ub), 1e-30);
        tm2d u_cert = u0; u_cert.rem = R_u;
        t2d_tm h2_b;
        if (!eval_h_face_t2d_tm(ctx, 1, &u_cert, &v2, 1, &h2_b)) return 0;
        double lip = ddiv_up_mul(ddiv_abs_ub(ddiv_mul(cn, inv_cu)), tm2d_abs_ub(&h2_b.c[1]));
        if (!(lip < 0.8)) return 0;
        double req = ddiv_up_div(res_ub, ddiv_dn_sub(1.0, lip));
        if (!(req <= R_u)) return 0;
        u_cert.rem = req;

        t2d_tm h2;
        if (!eval_h_face_t2d_tm(ctx, 1, &u_cert, &v2, 4, &h2)) return 0;

        /* Exact 1D implicit differentiation of cu*u + cv*v + cn*h2(u, v) + 0.5 = 0 (dv/dxi = dv_dt*ht) */
        ddiv dv_dxi = ddiv_mul(dv_dt, ht);
        t1d_tm du, dv;
        t1d_zero(&du, 4, P); t1d_zero(&dv, 4, P);
        tm1d_const(&dv.c[1], dv_dxi, P);
        tm1d h2u_0, h2v_0, den, inv_den;
        tm2d_to_tm1d_xi(&h2.c[1], &h2u_0);
        tm2d_to_tm1d_xi(&h2.c[2], &h2v_0);
        tm1d_scale(&h2u_0, cn, &den); den.c[0] = ddiv_add(den.c[0], cu);
        if (!tm1d_nonzero(&den)) return 0;
        tm1d_inv_via_tm2d(&den, &inv_den);
        tm1d num1;
        tm1d_scale(&h2v_0, cn, &num1); num1.c[0] = ddiv_add(num1.c[0], cv);
        tm1d_scale(&num1, ddiv_neg(dv_dxi), &num1);
        tm1d_mul(&num1, &inv_den, &du.c[1]);
        for (int k = 2; k <= 4; k++) {
            t1d_tm comp;
            tm1d_zero(&du.c[k], P);
            compose_2d_along_1d(&h2, &du, &dv, k, &comp);
            tm1d rhs;
            tm1d_scale(&comp.c[k], ddiv_neg(cn), &rhs);
            tm1d_mul(&rhs, &inv_den, &du.c[k]);
        }

        /* Exact 3D curve jet X_2(xi) = O2 + u*E2_U + v*E2_V + h2*N2_0 (order 4) */
        t1d_tm dh2;
        compose_2d_along_1d(&h2, &du, &dv, 4, &dh2);
        t1d_tm X_pr[3], spd2, spd;
        t1d_zero(&spd2, 3, P);
        for (int m = 0; m < 3; m++) {
            t1d_zero(&X_pr[m], 3, P);
            for (int k = 0; k <= 3; k++) {
                ddiv sc = ddiv_from_d((double)(k + 1));
                tm1d a1, a2, a3, s1;
                tm1d_scale(&du.c[k + 1], ddiv_mul(sc, ctx->E2_U[m]), &a1);
                tm1d_scale(&dv.c[k + 1], ddiv_mul(sc, ctx->E2_V[m]), &a2);
                tm1d_scale(&dh2.c[k + 1], ddiv_mul(sc, ctx->N2_0[m]), &a3);
                tm1d_add(&a1, &a2, &s1); tm1d_add(&s1, &a3, &X_pr[m].c[k]);
            }
            t1d_tm sq; t1d_mul(&X_pr[m], &X_pr[m], &sq, 3);
            t1d_add(&spd2, &sq, &spd2, 3);
        }
        if (!tm1d_pos(&spd2.c[0])) return 0;
        t1d_sqrt(&spd2, &spd, 3);
        if (!tm1d_pos(&spd.c[0])) return 0;

        /* Residual g_e24 = N2_x - (-0.5) = N2_x + 0.5 (N2_0[0] = -1/sqrt(6) ~ -0.408 -> -0.5!) */
        t1d_tm N2[3], hu2, hv2;
        eval_normal_1d_jet(ctx, 1, &h2, &du, &dv, 3, N2, &hu2, &hv2);
        t1d_tm g_e24 = N2[0];
        g_e24.c[0].c[0] = ddiv_add(g_e24.c[0].c[0], ddiv_from_d(0.5));
        tm1d ds_g[5];
        t1d_to_arclength_derivs(&g_e24, &spd, 3, ds_g);

        /* Nearest of v20 (c=0, 6d) and v21 (c=1, 24k) corners on e24 */
        double r_lb = 1e30, r_ub = 0.0;
        double r_ep_lo[2], r_ep_hi[2];
        for (int c = 0; c < 2; c++) {
            tm2d dx = u_cert, dy = v2, dx2, dy2, r2;
            dx.c[0] = ddiv_sub(dx.c[0], ctx->f2_c[c].u0);
            dy.c[0] = ddiv_sub(dy.c[0], ctx->f2_c[c].v0);
            tm2d_mul(&dx, &dx, &dx2); tm2d_mul(&dy, &dy, &dy2); tm2d_add(&dx2, &dy2, &r2);
            ddiv rr = ddiv_sqrt(tm2d_range(&r2));
            r_ep_lo[c] = ddiv_lo_d(rr); r_ep_hi[c] = ddiv_hi_d(rr);
            if (r_ep_lo[c] < r_lb) { r_lb = r_ep_lo[c]; r_ub = r_ep_hi[c]; }
        }
        accum_edge_deriv_norms(ds_g, 1, r_lb, r_ub, ddiv_hi_d(tm1d_range(&spd.c[0])), by_ord_sq, linf_ub);
        ddiv seg_len = tm1d_integral_unit(&spd.c[0]);
        *len_acc = ddiv_add(*len_acc, seg_len);

        /* Planar hexagon quarter-area piece: int (1 - z_e24) * (-dy_e24/dxi) dxi! */
        tm1d u1d, h1d, z1d, omz, neg_dy, integr;
        tm2d_to_tm1d_xi(&u_cert, &u1d);
        tm2d_to_tm1d_xi(&h2.c[0], &h1d);
        tm1d z1, z2, z3, zs;
        tm1d_scale(&u1d, ctx->E2_U[2], &z1);
        tm1d_scale(&v_tm, ctx->E2_V[2], &z2);
        tm1d_scale(&h1d, ctx->N2_0[2], &z3);
        tm1d_add(&z1, &z2, &zs); tm1d_add(&zs, &z3, &z1d);
        z1d.c[0] = ddiv_add(z1d.c[0], ctx->O2[2]);
        tm1d_scale(&z1d, ddiv_from_d(-1.0), &omz);
        omz.c[0] = ddiv_add(omz.c[0], ddiv_one());
        tm1d_scale(&X_pr[1].c[0], ddiv_from_d(-1.0), &neg_dy);
        tm1d_mul(&omz, &neg_dy, &integr);
        *area3_acc = ddiv_add(*area3_acc, tm1d_integral_unit(&integr));

        /* Exact HMRR Robin weight q_e24 via conormal normal curvature kappa_1 = II(eta_1, eta_1)! */
        t1d_tm tau[3], eta1[3], inv_spd1;
        t1d_inv(&spd, &inv_spd1, 1);
        for (int m = 0; m < 3; m++) t1d_mul(&X_pr[m], &inv_spd1, &tau[m], 1);
        t1d_cross(N2, tau, eta1, 1);
        /* Verify outward from F2+ interior (0.35, 0.10) */
        ddiv du_out = ddiv_sub(tm1d_range(&u1d), ddiv_from_d(0.35));
        ddiv dv_out = ddiv_sub(tm1d_range(&v_tm), ddiv_from_d(0.10));
        ddiv hu_r = tm1d_range(&hu2.c[0]), hv_r = tm1d_range(&hv2.c[0]);
        ddiv dot_out = ddiv_zero();
        for (int m = 0; m < 3; m++) {
            ddiv Xu_m = ddiv_add(ctx->E2_U[m], ddiv_mul(hu_r, ctx->N2_0[m]));
            ddiv Xv_m = ddiv_add(ctx->E2_V[m], ddiv_mul(hv_r, ctx->N2_0[m]));
            ddiv out_m = ddiv_add(ddiv_mul(du_out, Xu_m), ddiv_mul(dv_out, Xv_m));
            dot_out = ddiv_add(dot_out, ddiv_mul(tm1d_range(&eta1[m].c[0]), out_m));
        }
        if (ddiv_hi_d(dot_out) < 0.0) {
            for (int m = 0; m < 3; m++) {
                t1d_scale(&tau[m], ddiv_from_d(-1.0), &tau[m], 1);
                t1d_scale(&eta1[m], ddiv_from_d(-1.0), &eta1[m], 1);
            }
        } else if (!(ddiv_lo_d(dot_out) > 0.0)) return 0;

        t1d_tm k1, q_e24;
        eval_conormal_kappa_1d(ctx, 1, &h2, &du, &dv, &hu2, &hv2, eta1, +1.0, &k1);
        /* Across x=0 mirror (nh = (-1,0,0), N2_x ~ -0.5): N2_t = (+N2[0], -N2[1], -N2[2]), k2 = -k1, k3 = 0! */
        ddiv dot_c = ddiv_sub(ddiv_sub(ddiv_mul(tm1d_range(&eta1[0].c[0]), tm1d_range(&N2[0].c[0])),
                                       ddiv_mul(tm1d_range(&eta1[1].c[0]), tm1d_range(&N2[1].c[0]))),
                              ddiv_mul(tm1d_range(&eta1[2].c[0]), tm1d_range(&N2[2].c[0])));
        ddiv is3 = ddiv_inv(ddiv_sqrt(ddiv_from_d(3.0)));
        if (ddiv_lo_d(dot_c) > 0.0) t1d_scale(&k1, ddiv_neg(is3), &q_e24, 1);
        else if (ddiv_hi_d(dot_c) < 0.0) t1d_scale(&k1, is3, &q_e24, 1);
        else return 0;

        tm1d dq_ds[5];
        t1d_to_arclength_derivs(&q_e24, &spd, 1, dq_ds);
        ddiv q_rng = tm1d_range(&q_e24.c[0]);
        *q_lo = mind(*q_lo, ddiv_lo_d(q_rng));
        *q_hi = maxd(*q_hi, ddiv_hi_d(q_rng));
        *max_qp_ub = maxd(*max_qp_ub, tm1d_abs_ub(&dq_ds[1]));

        /* |kappa_3D| = |X' x X''| / |X'|^3 */
        tm1d cr0, cr1, cr2, t1, t2;
        tm1d_mul(&X_pr[1].c[0], &X_pr[2].c[1], &t1); tm1d_mul(&X_pr[2].c[0], &X_pr[1].c[1], &t2); tm1d_sub(&t1, &t2, &cr0);
        tm1d_mul(&X_pr[2].c[0], &X_pr[0].c[1], &t1); tm1d_mul(&X_pr[0].c[0], &X_pr[2].c[1], &t2); tm1d_sub(&t1, &t2, &cr1);
        tm1d_mul(&X_pr[0].c[0], &X_pr[1].c[1], &t1); tm1d_mul(&X_pr[1].c[0], &X_pr[0].c[1], &t2); tm1d_sub(&t1, &t2, &cr2);
        double csq = ddiv_up_add(ddiv_up_add(ddiv_up_mul(tm1d_abs_ub(&cr0), tm1d_abs_ub(&cr0)),
                                             ddiv_up_mul(tm1d_abs_ub(&cr1), tm1d_abs_ub(&cr1))),
                                 ddiv_up_mul(tm1d_abs_ub(&cr2), tm1d_abs_ub(&cr2)));
        double cnorm = (csq > 0.0) ? ddiv_hi_d(ddiv_sqrt(ddiv_from_d(csq))) : 0.0;
        tm1d spd3; tm1d_mul(&spd2.c[0], &spd.c[0], &spd3);
        double k3d_ub = ddiv_up_div(cnorm, ddiv_lo_d(tm1d_range(&spd3)));
        *max_kg_ub = maxd(*max_kg_ub, k3d_ub);

        if (seg_asymp20) {
            /* Exact 3D Euclidean distances to 6d (c=0) and 24k (c=1), plus signed geodesic curvature! */
            double r3d_lo[2], r3d_hi[2];
            for (int c = 0; c < 2; c++) {
                tm2d dx = u_cert, dy = v2, dz = h2.c[0], dx2, dy2, dz2, r2_xy, r2_3d;
                dx.c[0] = ddiv_sub(dx.c[0], ctx->f2_c[c].u0);
                dy.c[0] = ddiv_sub(dy.c[0], ctx->f2_c[c].v0);
                dz.c[0] = ddiv_sub(dz.c[0], ctx->f2_c[c].h0);
                tm2d_mul(&dx, &dx, &dx2); tm2d_mul(&dy, &dy, &dy2); tm2d_mul(&dz, &dz, &dz2);
                tm2d_add(&dx2, &dy2, &r2_xy); tm2d_add(&r2_xy, &dz2, &r2_3d);
                ddiv r3d = ddiv_sqrt(tm2d_range(&r2_3d));
                r3d_lo[c] = ddiv_lo_d(r3d); r3d_hi[c] = ddiv_hi_d(r3d);
            }
            tm1d kg_num, prod, sm;
            tm1d_zero(&kg_num, P);
            for (int m = 0; m < 3; m++) {
                tm1d_mul(&X_pr[m].c[1], &eta1[m].c[0], &prod);
                tm1d_add(&kg_num, &prod, &sm); kg_num = sm;
            }
            ddiv kg_rng = ddiv_div(tm1d_range(&kg_num), tm1d_range(&spd2.c[0]));
            memset(seg_asymp20, 0, 20 * sizeof(double));
            seg_asymp20[0]  = r3d_lo[0]; seg_asymp20[1] = r3d_hi[0];
            seg_asymp20[2]  = r3d_lo[1]; seg_asymp20[3] = r3d_hi[1];
            seg_asymp20[4]  = ddiv_lo_d(q_rng); seg_asymp20[5] = ddiv_hi_d(q_rng);
            seg_asymp20[10] = tm1d_abs_ub(&dq_ds[1]);
            seg_asymp20[11] = ddiv_lo_d(kg_rng); seg_asymp20[12] = ddiv_hi_d(kg_rng);
            seg_asymp20[17] = k3d_ub;
            seg_asymp20[18] = ddiv_lo_d(seg_len); seg_asymp20[19] = ddiv_hi_d(seg_len);
        }

        if (curve_out_packed) {
            /* Pack 4 tm1ds: u1d, v_tm, du/dxi, dv/dxi! */
            tm1d dv_tm; tm1d_const(&dv_tm, dv_dxi, P);
            int st1 = 3 * (P + 1) + 1;
            pack_tm1d(&u1d,     curve_out_packed + 0 * st1);
            pack_tm1d(&v_tm,    curve_out_packed + 1 * st1);
            pack_tm1d(&du.c[1], curve_out_packed + 2 * st1);
            pack_tm1d(&dv_tm,   curve_out_packed + 3 * st1);
        }
        return 1;
    }

    if (edge_id == 2) {
        /* e8 on F2: exact straight C3 axis u === 0, v(xi) = v22 * t(xi)! Residual (kb=0): g_e8 = h2(0, v)! */
        ddiv v22 = ctx->f2_c[2].v0;
        tm1d v_tm; tm1d_scale(&t_tm, v22, &v_tm);
        tm2d u2, v2;
        tm2d_zero(&u2, P); tm1d_to_tm2d_xi(&v_tm, &v2);
        t2d_tm h2;
        if (!eval_h_face_t2d_tm(ctx, 1, &u2, &v2, 4, &h2)) return 0;

        /* Exact arclength s === v (since u=0, h=0 -> exact straight line in R^3!), ds/dxi = v22 * ht!
         * Partial derivs d^j h2 / dv^j = j! * h2.c[idx(0, j)]! */
        tm1d ds_g[5];
        double fact[5] = {1.0, 1.0, 2.0, 6.0, 24.0};
        for (int j = 0; j <= 4; j++) {
            tm1d tmp; tm2d_to_tm1d_xi(&h2.c[t2d_tm_idx(0, j)], &tmp);
            tm1d_scale(&tmp, ddiv_from_d(fact[j]), &ds_g[j]);
        }
        ddiv r_iv = ddiv_sub(v22, tm1d_range(&v_tm));
        ddiv spd_iv = ddiv_mul(v22, ht);
        double spd_ub = ddiv_abs_ub(spd_iv);
        accum_edge_deriv_norms(ds_g, 0, ddiv_lo_d(r_iv), ddiv_hi_d(r_iv), spd_ub, by_ord_sq, linf_ub);
        *len_acc = ddiv_add(*len_acc, ddiv_ldexp(spd_iv, 1));
        if (seg_asymp20) {
            memset(seg_asymp20, 0, 20 * sizeof(double));
            seg_asymp20[0] = 1.0; seg_asymp20[1] = 1.0;
            seg_asymp20[2] = ddiv_lo_d(r_iv); seg_asymp20[3] = ddiv_hi_d(r_iv);
        }
        return 1;
    }

    if (edge_id == 3) {
        /* e48: 3D intersection of F1b and C3(F1a), chord p0=(0, bk, ak) -> p1=(si, si, si)! */
        ddiv p0[3] = {ddiv_zero(), ctx->bk, ctx->ak};
        ddiv p1[3] = {ctx->si, ctx->si, ctx->si};
        ddiv dch[3] = {ddiv_sub(p1[0], p0[0]), ddiv_sub(p1[1], p0[1]), ddiv_sub(p1[2], p0[2])};
        ddiv ech[3] = {dch[0], dch[1], dch[2]}; ddiv_vec3_unit(ech);
        ddiv tmpv[3] = {ddiv_one(), ddiv_zero(), ddiv_zero()};
        if (ddiv_abs_ub(ech[0]) >= 0.8) { tmpv[0] = ddiv_zero(); tmpv[1] = ddiv_one(); }
        ddiv q1[3], q2[3];
        ddiv_vec3_cross(ech, tmpv, q1); ddiv_vec3_unit(q1);
        ddiv_vec3_cross(ech, q1, q2); ddiv_vec3_unit(q2);

        /* Helper linear projections: X = p0 + t*dch + a*q1 + b*q2 -> (u1b, v1b, h1bt), (u1a, v1a, h1at) */
        ddiv q1_c3[3] = {q1[2], q1[0], q1[1]}, q2_c3[3] = {q2[2], q2[0], q2[1]};
        ddiv dch_c3[3] = {dch[2], dch[0], dch[1]};

        /* Candidate midpoint polynomials a0(xi), b0(xi) via 7 2D Newton steps in tm2d */
        tm2d t2; tm1d_to_tm2d_xi(&t_tm, &t2);
        tm2d a0, b0;
        tm2d_zero(&a0, P); tm2d_zero(&b0, P);
        tm2d Jinv[2][2]; /* save midpoint inverse Jacobian for Krawczyk! */
        for (int it = 0; it < 8; it++) {
            tm2d X[3], Xc[3], u1b, v1b, h1bt, u1a, v1a, h1at;
            for (int m = 0; m < 3; m++) {
                tm2d s1, s2, s3, sm;
                tm2d_scale(&t2, dch[m], &s1); tm2d_scale(&a0, q1[m], &s2); tm2d_scale(&b0, q2[m], &s3);
                tm2d_add(&s1, &s2, &sm); tm2d_add(&sm, &s3, &X[m]); X[m].c[0] = ddiv_add(X[m].c[0], p0[m]);
            }
            Xc[0] = X[2]; Xc[1] = X[0]; Xc[2] = X[1];
            tm2d_zero(&u1b, P); tm2d_zero(&v1b, P); tm2d_zero(&h1bt, P);
            tm2d_zero(&u1a, P); tm2d_zero(&v1a, P); tm2d_zero(&h1at, P);
            for (int m = 0; m < 3; m++) {
                tm2d_axpy(&u1b, &X[m], ctx->E1_U[m]); tm2d_axpy(&v1b, &X[m], ctx->E1_V[m]); tm2d_axpy(&h1bt, &X[m], ctx->N1_0[m]);
                tm2d_axpy(&u1a, &Xc[m], ctx->E1_U[m]); tm2d_axpy(&v1a, &Xc[m], ctx->E1_V[m]); tm2d_axpy(&h1at, &Xc[m], ctx->N1_0[m]);
            }
            t2d_tm hb, ha;
            if (!eval_h_face_t2d_tm(ctx, 0, &u1b, &v1b, 1, &hb)) return 0;
            if (!eval_h_face_t2d_tm(ctx, 0, &u1a, &v1a, 1, &ha)) return 0;
            tm2d r1, r2, g1[3], g2[3], j11, j12, j21, j22, p1t, p2t, det, idet;
            tm2d_sub(&hb.c[0], &h1bt, &r1);
            tm2d_sub(&ha.c[0], &h1at, &r2);
            for (int m = 0; m < 3; m++) {
                tm2d_scale(&hb.c[1], ctx->E1_U[m], &p1t); tm2d_scale(&hb.c[2], ctx->E1_V[m], &p2t);
                tm2d_add(&p1t, &p2t, &g1[m]); g1[m].c[0] = ddiv_sub(g1[m].c[0], ctx->N1_0[m]);
                tm2d_scale(&ha.c[1], ctx->E1_U[m], &p1t); tm2d_scale(&ha.c[2], ctx->E1_V[m], &p2t);
                tm2d_add(&p1t, &p2t, &g2[m]); g2[m].c[0] = ddiv_sub(g2[m].c[0], ctx->N1_0[m]);
            }
            tm2d_zero(&j11, P); tm2d_zero(&j12, P); tm2d_zero(&j21, P); tm2d_zero(&j22, P);
            for (int m = 0; m < 3; m++) {
                tm2d_axpy(&j11, &g1[m], q1[m]); tm2d_axpy(&j12, &g1[m], q2[m]);
                tm2d_axpy(&j21, &g2[m], q1_c3[m]); tm2d_axpy(&j22, &g2[m], q2_c3[m]);
            }
            tm2d_mul(&j11, &j22, &p1t); tm2d_mul(&j12, &j21, &p2t); tm2d_sub(&p1t, &p2t, &det);
            if (!tm2d_nonzero(&det)) return 0;
            tm2d_inv(&det, &idet);
            tm2d_mul(&j22, &idet, &Jinv[0][0]);
            tm2d_mul(&j12, &idet, &p1t); tm2d_neg(&p1t, &Jinv[0][1]);
            tm2d_mul(&j21, &idet, &p1t); tm2d_neg(&p1t, &Jinv[1][0]);
            tm2d_mul(&j11, &idet, &Jinv[1][1]);
            tm2d da, db, an, bn;
            tm2d_mul(&Jinv[0][0], &r1, &p1t); tm2d_mul(&Jinv[0][1], &r2, &p2t); tm2d_add(&p1t, &p2t, &da);
            tm2d_mul(&Jinv[1][0], &r1, &p1t); tm2d_mul(&Jinv[1][1], &r2, &p2t); tm2d_add(&p1t, &p2t, &db);
            tm2d_sub(&a0, &da, &an); tm2d_sub(&b0, &db, &bn);
            tm2d_midpoint_poly(&an, &a0); tm2d_midpoint_poly(&bn, &b0);
            if (maxd(tm2d_abs_ub(&da), tm2d_abs_ub(&db)) < 1e-26) break;
        }
        /* Rigorous 2D Krawczyk Certification of (a*, b*) in (a0, b0) + [-R, +R]^2!
         * Using constant-midpoint preconditioning matrix C = Jinv(center), K(x) = x0 - C*F(x0) + (I - C*DF(X))*(x - x0)! */
        ddiv C[2][2];
        for (int r = 0; r < 2; r++)
            for (int c = 0; c < 2; c++)
                C[r][c] = ddiv_make(Jinv[r][c].c[0].hi, Jinv[r][c].c[0].lo, 0.0);

        tm2d X0[3], Xc0[3], u1b0, v1b0, h1bt0, u1a0, v1a0, h1at0;
        for (int m = 0; m < 3; m++) {
            tm2d s1, s2, s3, sm;
            tm2d_scale(&t2, dch[m], &s1); tm2d_scale(&a0, q1[m], &s2); tm2d_scale(&b0, q2[m], &s3);
            tm2d_add(&s1, &s2, &sm); tm2d_add(&sm, &s3, &X0[m]); X0[m].c[0] = ddiv_add(X0[m].c[0], p0[m]);
        }
        Xc0[0] = X0[2]; Xc0[1] = X0[0]; Xc0[2] = X0[1];
        tm2d_zero(&u1b0, P); tm2d_zero(&v1b0, P); tm2d_zero(&h1bt0, P);
        tm2d_zero(&u1a0, P); tm2d_zero(&v1a0, P); tm2d_zero(&h1at0, P);
        for (int m = 0; m < 3; m++) {
            tm2d_axpy(&u1b0, &X0[m], ctx->E1_U[m]); tm2d_axpy(&v1b0, &X0[m], ctx->E1_V[m]); tm2d_axpy(&h1bt0, &X0[m], ctx->N1_0[m]);
            tm2d_axpy(&u1a0, &Xc0[m], ctx->E1_U[m]); tm2d_axpy(&v1a0, &Xc0[m], ctx->E1_V[m]); tm2d_axpy(&h1at0, &Xc0[m], ctx->N1_0[m]);
        }
        t2d_tm hb0, ha0;
        if (!eval_h_face_t2d_tm(ctx, 0, &u1b0, &v1b0, 1, &hb0)) return 0;
        if (!eval_h_face_t2d_tm(ctx, 0, &u1a0, &v1a0, 1, &ha0)) return 0;
        tm2d r10, r20, cr1, cr2, p1t, p2t;
        tm2d_sub(&hb0.c[0], &h1bt0, &r10); tm2d_sub(&ha0.c[0], &h1at0, &r20);
        tm2d_scale(&r10, C[0][0], &p1t); tm2d_scale(&r20, C[0][1], &p2t); tm2d_add(&p1t, &p2t, &cr1);
        tm2d_scale(&r10, C[1][0], &p1t); tm2d_scale(&r20, C[1][1], &p2t); tm2d_add(&p1t, &p2t, &cr2);
        double res_ub = maxd(tm2d_abs_ub(&cr1), tm2d_abs_ub(&cr2));

        double R_ab = ddiv_up_add(ddiv_up_mul(4.0, res_ub), 1e-30);
        tm2d a_cert = a0, b_cert = b0;
        a_cert.rem = R_ab; b_cert.rem = R_ab;
        tm2d Xb[3], Xcb[3], u1b, v1b, u1a, v1a;
        for (int m = 0; m < 3; m++) {
            tm2d s1, s2, s3, sm;
            tm2d_scale(&t2, dch[m], &s1); tm2d_scale(&a_cert, q1[m], &s2); tm2d_scale(&b_cert, q2[m], &s3);
            tm2d_add(&s1, &s2, &sm); tm2d_add(&sm, &s3, &Xb[m]); Xb[m].c[0] = ddiv_add(Xb[m].c[0], p0[m]);
        }
        Xcb[0] = Xb[2]; Xcb[1] = Xb[0]; Xcb[2] = Xb[1];
        tm2d_zero(&u1b, P); tm2d_zero(&v1b, P); tm2d_zero(&u1a, P); tm2d_zero(&v1a, P);
        for (int m = 0; m < 3; m++) {
            tm2d_axpy(&u1b, &Xb[m], ctx->E1_U[m]); tm2d_axpy(&v1b, &Xb[m], ctx->E1_V[m]);
            tm2d_axpy(&u1a, &Xcb[m], ctx->E1_U[m]); tm2d_axpy(&v1a, &Xcb[m], ctx->E1_V[m]);
        }
        t2d_tm hb_chk, ha_chk;
        if (!eval_h_face_t2d_tm(ctx, 0, &u1b, &v1b, 1, &hb_chk)) return 0;
        if (!eval_h_face_t2d_tm(ctx, 0, &u1a, &v1a, 1, &ha_chk)) return 0;
        tm2d g1[3], g2[3], Jm[2][2];
        for (int m = 0; m < 3; m++) {
            tm2d_scale(&hb_chk.c[1], ctx->E1_U[m], &p1t); tm2d_scale(&hb_chk.c[2], ctx->E1_V[m], &p2t);
            tm2d_add(&p1t, &p2t, &g1[m]); g1[m].c[0] = ddiv_sub(g1[m].c[0], ctx->N1_0[m]);
            tm2d_scale(&ha_chk.c[1], ctx->E1_U[m], &p1t); tm2d_scale(&ha_chk.c[2], ctx->E1_V[m], &p2t);
            tm2d_add(&p1t, &p2t, &g2[m]); g2[m].c[0] = ddiv_sub(g2[m].c[0], ctx->N1_0[m]);
        }
        tm2d_zero(&Jm[0][0], P); tm2d_zero(&Jm[0][1], P); tm2d_zero(&Jm[1][0], P); tm2d_zero(&Jm[1][1], P);
        for (int m = 0; m < 3; m++) {
            tm2d_axpy(&Jm[0][0], &g1[m], q1[m]); tm2d_axpy(&Jm[0][1], &g1[m], q2[m]);
            tm2d_axpy(&Jm[1][0], &g2[m], q1_c3[m]); tm2d_axpy(&Jm[1][1], &g2[m], q2_c3[m]);
        }
        /* Infinity norm of M = I - C * Jm */
        double M_inf = 0.0;
        for (int r = 0; r < 2; r++) {
            double row_s = 0.0;
            for (int c = 0; c < 2; c++) {
                tm2d mrc;
                tm2d_scale(&Jm[0][c], C[r][0], &p1t); tm2d_scale(&Jm[1][c], C[r][1], &p2t);
                tm2d_add(&p1t, &p2t, &mrc);
                tm2d_neg(&mrc, &mrc);
                if (r == c) mrc.c[0] = ddiv_add(mrc.c[0], ddiv_one());
                row_s = ddiv_up_add(row_s, tm2d_abs_ub(&mrc));
            }
            M_inf = maxd(M_inf, row_s);
        }
        if (!(M_inf < 0.85)) return 0;
        double req = ddiv_up_div(res_ub, ddiv_dn_sub(1.0, M_inf));
        if (!(req <= R_ab)) return 0;
        a_cert.rem = req; b_cert.rem = req;

        /* Recompute certified X, u1b, v1b, u1a, v1a, u2, v2, h2t with tightened req! */
        tm2d u2, v2, h2t;
        for (int m = 0; m < 3; m++) {
            tm2d s1, s2, s3, sm;
            tm2d_scale(&t2, dch[m], &s1); tm2d_scale(&a_cert, q1[m], &s2); tm2d_scale(&b_cert, q2[m], &s3);
            tm2d_add(&s1, &s2, &sm); tm2d_add(&sm, &s3, &Xb[m]); Xb[m].c[0] = ddiv_add(Xb[m].c[0], p0[m]);
        }
        Xcb[0] = Xb[2]; Xcb[1] = Xb[0]; Xcb[2] = Xb[1];
        tm2d_zero(&u1b, P); tm2d_zero(&v1b, P); tm2d_zero(&u1a, P); tm2d_zero(&v1a, P);
        tm2d_zero(&u2, P); tm2d_zero(&v2, P); tm2d_zero(&h2t, P);
        for (int m = 0; m < 3; m++) {
            tm2d_axpy(&u1b, &Xb[m], ctx->E1_U[m]); tm2d_axpy(&v1b, &Xb[m], ctx->E1_V[m]);
            tm2d_axpy(&u1a, &Xcb[m], ctx->E1_U[m]); tm2d_axpy(&v1a, &Xcb[m], ctx->E1_V[m]);
            tm2d xm = Xb[m]; xm.c[0] = ddiv_sub(xm.c[0], ctx->O2[m]);
            tm2d_axpy(&u2, &xm, ctx->E2_U[m]); tm2d_axpy(&v2, &xm, ctx->E2_V[m]); tm2d_axpy(&h2t, &xm, ctx->N2_0[m]);
        }

        /* Evaluate full K=4 jets on F1b, F1a, and F2! */
        t2d_tm hb, ha, h2f;
        if (!eval_h_face_t2d_tm(ctx, 0, &u1b, &v1b, 4, &hb)) return 0;
        if (!eval_h_face_t2d_tm(ctx, 0, &u1a, &v1a, 4, &ha)) return 0;
        if (!eval_h_face_t2d_tm(ctx, 1, &u2,  &v2,  4, &h2f)) return 0;

        /* Exact 4-order 1D implicit differentiation of (a(xi), b(xi))! */
        ddiv dch_xi[3] = {ddiv_mul(dch[0], ht), ddiv_mul(dch[1], ht), ddiv_mul(dch[2], ht)};
        ddiv dch_c3_xi[3] = {ddiv_mul(dch_c3[0], ht), ddiv_mul(dch_c3[1], ht), ddiv_mul(dch_c3[2], ht)};

        /* Build exact 2x2 Jacobian J0(xi) in tm1d and its exact inverse J0_inv(xi)! */
        tm1d hbu, hbv, hau, hav, j00, j01, j10, j11, det1, idet1, ji[2][2];
        tm2d_to_tm1d_xi(&hb.c[1], &hbu); tm2d_to_tm1d_xi(&hb.c[2], &hbv);
        tm2d_to_tm1d_xi(&ha.c[1], &hau); tm2d_to_tm1d_xi(&ha.c[2], &hav);
        ddiv u1b_q1 = ddiv_vec3_dot(q1, ctx->E1_U), v1b_q1 = ddiv_vec3_dot(q1, ctx->E1_V), h1b_q1 = ddiv_vec3_dot(q1, ctx->N1_0);
        ddiv u1b_q2 = ddiv_vec3_dot(q2, ctx->E1_U), v1b_q2 = ddiv_vec3_dot(q2, ctx->E1_V), h1b_q2 = ddiv_vec3_dot(q2, ctx->N1_0);
        ddiv u1b_t  = ddiv_vec3_dot(dch_xi, ctx->E1_U), v1b_t = ddiv_vec3_dot(dch_xi, ctx->E1_V), h1b_t = ddiv_vec3_dot(dch_xi, ctx->N1_0);
        ddiv u1a_q1 = ddiv_vec3_dot(q1_c3, ctx->E1_U), v1a_q1 = ddiv_vec3_dot(q1_c3, ctx->E1_V), h1a_q1 = ddiv_vec3_dot(q1_c3, ctx->N1_0);
        ddiv u1a_q2 = ddiv_vec3_dot(q2_c3, ctx->E1_U), v1a_q2 = ddiv_vec3_dot(q2_c3, ctx->E1_V), h1a_q2 = ddiv_vec3_dot(q2_c3, ctx->N1_0);
        ddiv u1a_t  = ddiv_vec3_dot(dch_c3_xi, ctx->E1_U), v1a_t = ddiv_vec3_dot(dch_c3_xi, ctx->E1_V), h1a_t = ddiv_vec3_dot(dch_c3_xi, ctx->N1_0);

        {
            tm1d a1, a2;
            tm1d_scale(&hbu, u1b_q1, &a1); tm1d_scale(&hbv, v1b_q1, &a2); tm1d_add(&a1, &a2, &j00); j00.c[0] = ddiv_sub(j00.c[0], h1b_q1);
            tm1d_scale(&hbu, u1b_q2, &a1); tm1d_scale(&hbv, v1b_q2, &a2); tm1d_add(&a1, &a2, &j01); j01.c[0] = ddiv_sub(j01.c[0], h1b_q2);
            tm1d_scale(&hau, u1a_q1, &a1); tm1d_scale(&hav, v1a_q1, &a2); tm1d_add(&a1, &a2, &j10); j10.c[0] = ddiv_sub(j10.c[0], h1a_q1);
            tm1d_scale(&hau, u1a_q2, &a1); tm1d_scale(&hav, v1a_q2, &a2); tm1d_add(&a1, &a2, &j11); j11.c[0] = ddiv_sub(j11.c[0], h1a_q2);
            tm1d_mul(&j00, &j11, &a1); tm1d_mul(&j01, &j10, &a2); tm1d_sub(&a1, &a2, &det1);
            if (!tm1d_nonzero(&det1)) return 0;
            tm1d_inv_via_tm2d(&det1, &idet1);
            tm1d_mul(&j11, &idet1, &ji[0][0]);
            tm1d_mul(&j01, &idet1, &a1); tm1d_scale(&a1, ddiv_from_d(-1.0), &ji[0][1]);
            tm1d_mul(&j10, &idet1, &a1); tm1d_scale(&a1, ddiv_from_d(-1.0), &ji[1][0]);
            tm1d_mul(&j00, &idet1, &ji[1][1]);
        }

        t1d_tm da_j, db_j, du1b, dv1b, du1a, dv1a;
        t1d_zero(&da_j, 4, P); t1d_zero(&db_j, 4, P);
        t1d_zero(&du1b, 4, P); t1d_zero(&dv1b, 4, P);
        t1d_zero(&du1a, 4, P); t1d_zero(&dv1a, 4, P);

        /* Order k = 1 */
        {
            tm1d r1, r2, a1, a2;
            tm1d_scale(&hbu, u1b_t, &a1); tm1d_scale(&hbv, v1b_t, &a2); tm1d_add(&a1, &a2, &r1); r1.c[0] = ddiv_sub(r1.c[0], h1b_t);
            tm1d_scale(&hau, u1a_t, &a1); tm1d_scale(&hav, v1a_t, &a2); tm1d_add(&a1, &a2, &r2); r2.c[0] = ddiv_sub(r2.c[0], h1a_t);
            tm1d_scale(&r1, ddiv_from_d(-1.0), &r1); tm1d_scale(&r2, ddiv_from_d(-1.0), &r2);
            tm1d_mul(&ji[0][0], &r1, &a1); tm1d_mul(&ji[0][1], &r2, &a2); tm1d_add(&a1, &a2, &da_j.c[1]);
            tm1d_mul(&ji[1][0], &r1, &a1); tm1d_mul(&ji[1][1], &r2, &a2); tm1d_add(&a1, &a2, &db_j.c[1]);
        }
        /* Helper macro/block to populate du1b, dv1b, du1a, dv1a at order k from da_j, db_j */
        for (int k = 1; k <= 4; k++) {
            if (k >= 2) {
                /* Zero degree-k of du1b..dv1a, compose hb and ha to get nonlinear rhs_k! */
                tm1d_zero(&du1b.c[k], P); tm1d_zero(&dv1b.c[k], P);
                tm1d_zero(&du1a.c[k], P); tm1d_zero(&dv1a.c[k], P);
                t1d_tm cb, ca;
                compose_2d_along_1d(&hb, &du1b, &dv1b, k, &cb);
                compose_2d_along_1d(&ha, &du1a, &dv1a, k, &ca);
                tm1d r1, r2, a1, a2;
                tm1d_scale(&cb.c[k], ddiv_from_d(-1.0), &r1);
                tm1d_scale(&ca.c[k], ddiv_from_d(-1.0), &r2);
                tm1d_mul(&ji[0][0], &r1, &a1); tm1d_mul(&ji[0][1], &r2, &a2); tm1d_add(&a1, &a2, &da_j.c[k]);
                tm1d_mul(&ji[1][0], &r1, &a1); tm1d_mul(&ji[1][1], &r2, &a2); tm1d_add(&a1, &a2, &db_j.c[k]);
            }
            tm1d a1, a2;
            tm1d_scale(&da_j.c[k], u1b_q1, &a1); tm1d_scale(&db_j.c[k], u1b_q2, &a2); tm1d_add(&a1, &a2, &du1b.c[k]);
            tm1d_scale(&da_j.c[k], v1b_q1, &a1); tm1d_scale(&db_j.c[k], v1b_q2, &a2); tm1d_add(&a1, &a2, &dv1b.c[k]);
            tm1d_scale(&da_j.c[k], u1a_q1, &a1); tm1d_scale(&db_j.c[k], u1a_q2, &a2); tm1d_add(&a1, &a2, &du1a.c[k]);
            tm1d_scale(&da_j.c[k], v1a_q1, &a1); tm1d_scale(&db_j.c[k], v1a_q2, &a2); tm1d_add(&a1, &a2, &dv1a.c[k]);
            if (k == 1) {
                du1b.c[1].c[0] = ddiv_add(du1b.c[1].c[0], u1b_t);
                dv1b.c[1].c[0] = ddiv_add(dv1b.c[1].c[0], v1b_t);
                du1a.c[1].c[0] = ddiv_add(du1a.c[1].c[0], u1a_t);
                dv1a.c[1].c[0] = ddiv_add(dv1a.c[1].c[0], v1a_t);
            }
        }

        /* Exact 3D curve jet X(xi) (order 4) and F2 projections du2, dv2, dh2t! */
        t1d_tm X_j[3], X_pr[3], spd2, spd, du2, dv2, dh2t;
        t1d_zero(&du2, 4, P); t1d_zero(&dv2, 4, P); t1d_zero(&dh2t, 4, P);
        t1d_zero(&spd2, 3, P);
        for (int m = 0; m < 3; m++) {
            t1d_zero(&X_j[m], 4, P);
            tm2d_to_tm1d_xi(&Xb[m], &X_j[m].c[0]);
            for (int k = 1; k <= 4; k++) {
                tm1d a1, a2;
                tm1d_scale(&da_j.c[k], q1[m], &a1); tm1d_scale(&db_j.c[k], q2[m], &a2);
                tm1d_add(&a1, &a2, &X_j[m].c[k]);
                if (k == 1) X_j[m].c[1].c[0] = ddiv_add(X_j[m].c[1].c[0], dch_xi[m]);
            }
            t1d_zero(&X_pr[m], 3, P);
            for (int k = 0; k <= 3; k++) tm1d_scale(&X_j[m].c[k + 1], ddiv_from_d((double)(k + 1)), &X_pr[m].c[k]);
            t1d_tm sq; t1d_mul(&X_pr[m], &X_pr[m], &sq, 3);
            t1d_add(&spd2, &sq, &spd2, 3);
            for (int k = 1; k <= 4; k++) {
                tm1d a1, s1;
                tm1d_scale(&X_j[m].c[k], ctx->E2_U[m], &a1); tm1d_add(&du2.c[k], &a1, &s1); du2.c[k] = s1;
                tm1d_scale(&X_j[m].c[k], ctx->E2_V[m], &a1); tm1d_add(&dv2.c[k], &a1, &s1); dv2.c[k] = s1;
                tm1d_scale(&X_j[m].c[k], ctx->N2_0[m], &a1); tm1d_add(&dh2t.c[k], &a1, &s1); dh2t.c[k] = s1;
            }
        }
        if (!tm1d_pos(&spd2.c[0])) return 0;
        t1d_sqrt(&spd2, &spd, 3);
        if (!tm1d_pos(&spd.c[0])) return 0;
        tm2d_to_tm1d_xi(&h2t, &dh2t.c[0]);

        /* 1) inc48 residual (kb = 0): h2(u2, v2) - h2t */
        t1d_tm h2_on_e, g_inc;
        compose_2d_along_1d(&h2f, &du2, &dv2, 4, &h2_on_e);
        t1d_sub(&h2_on_e, &dh2t, &g_inc, 4);
        tm1d ds_inc[5];
        t1d_to_arclength_derivs(&g_inc, &spd, 4, ds_inc);

        /* Distance r to endpoints p0=(0,bk,ak) [24k] and p1=(si,si,si) [16i] */
        double r_lb = 1e30, r_ub = 0.0;
        double r_ep_lo[2], r_ep_hi[2];
        for (int ep = 0; ep < 2; ep++) {
            const ddiv *pe = (ep == 0) ? p0 : p1;
            tm1d d2; tm1d_zero(&d2, P);
            for (int m = 0; m < 3; m++) {
                tm1d dm = X_j[m].c[0], dms, sm;
                dm.c[0] = ddiv_sub(dm.c[0], pe[m]);
                tm1d_mul(&dm, &dm, &dms); tm1d_add(&d2, &dms, &sm); d2 = sm;
            }
            ddiv rr = ddiv_sqrt(tm1d_range(&d2));
            r_ep_lo[ep] = ddiv_lo_d(rr); r_ep_hi[ep] = ddiv_hi_d(rr);
            if (r_ep_lo[ep] < r_lb) { r_lb = r_ep_lo[ep]; r_ub = r_ep_hi[ep]; }
        }
        double spd_ub = ddiv_hi_d(tm1d_range(&spd.c[0]));
        accum_edge_deriv_norms(ds_inc, 0, r_lb, r_ub, spd_ub, by_ord_sq, linf_ub);
        ddiv seg_len = tm1d_integral_unit(&spd.c[0]);
        *len_acc = ddiv_add(*len_acc, seg_len);

        /* 2) ang48_{x,y,z} residuals (kb = 1): tilde_N_1b + tilde_N_1a + tilde_N_2 = N1b - C3^T N1a + N2 = 0! */
        t1d_tm N1b[3], N1a_raw[3], N1a[3], N2[3];
        t1d_tm hub, hvb, hua, hva, hu2_f, hv2_f;
        eval_normal_1d_jet(ctx, 0, &hb,  &du1b, &dv1b, 3, N1b,     &hub,   &hvb);
        eval_normal_1d_jet(ctx, 0, &ha,  &du1a, &dv1a, 3, N1a_raw, &hua,   &hva);
        eval_normal_1d_jet(ctx, 1, &h2f, &du2,  &dv2,  3, N2,      &hu2_f, &hv2_f);
        /* C3^T (v0,v1,v2) = (v1,v2,v0), negated for tilde_N_1a! */
        t1d_scale(&N1a_raw[1], ddiv_from_d(-1.0), &N1a[0], 3);
        t1d_scale(&N1a_raw[2], ddiv_from_d(-1.0), &N1a[1], 3);
        t1d_scale(&N1a_raw[0], ddiv_from_d(-1.0), &N1a[2], 3);

        for (int m = 0; m < 3; m++) {
            t1d_tm s1, ang;
            t1d_add(&N1b[m], &N1a[m], &s1, 3);
            t1d_add(&s1, &N2[m], &ang, 3);
            tm1d ds_ang[5];
            t1d_to_arclength_derivs(&ang, &spd, 3, ds_ang);
            accum_edge_deriv_norms(ds_ang, 1, r_lb, r_ub, spd_ub, ang_ord_sq, ang_linf_ub);
        }

        /* Exact HMRR Robin weights on e48 via conormal normal curvatures kappa_j = II_j(eta_j, eta_j)!
         * A = F1b (N_A = +N1b), B = F2 (N_B = +N2), C = C3^T(F1a) (N_C = -C3^T N1a)! */
        t1d_tm tau[3], eA[3], eB[3], eC[3], eC_1a[3], inv_spd1;
        t1d_inv(&spd, &inv_spd1, 1);
        for (int m = 0; m < 3; m++) t1d_mul(&X_pr[m], &inv_spd1, &tau[m], 1);
        t1d_cross(N1b, tau, eA, 1);
        /* Verify outward from F1b interior (-0.04, 0.14) */
        ddiv duA = ddiv_add(tm2d_range(&u1b), ddiv_from_d(0.04));
        ddiv dvA = ddiv_sub(tm2d_range(&v1b), ddiv_from_d(0.14));
        ddiv hub_r = tm1d_range(&hub.c[0]), hvb_r = tm1d_range(&hvb.c[0]);
        ddiv dotA = ddiv_zero();
        for (int m = 0; m < 3; m++) {
            ddiv Xu_m = ddiv_add(ctx->E1_U[m], ddiv_mul(hub_r, ctx->N1_0[m]));
            ddiv Xv_m = ddiv_add(ctx->E1_V[m], ddiv_mul(hvb_r, ctx->N1_0[m]));
            ddiv oA_m = ddiv_add(ddiv_mul(duA, Xu_m), ddiv_mul(dvA, Xv_m));
            dotA = ddiv_add(dotA, ddiv_mul(tm1d_range(&eA[m].c[0]), oA_m));
        }
        if (ddiv_hi_d(dotA) < 0.0) {
            for (int m = 0; m < 3; m++) {
                t1d_scale(&tau[m], ddiv_from_d(-1.0), &tau[m], 1);
                t1d_scale(&eA[m],  ddiv_from_d(-1.0), &eA[m],  1);
            }
        } else if (!(ddiv_lo_d(dotA) > 0.0)) return 0;

        /* Normalize eA, eB = N2 x tau, eC = N1a x tau */
        t1d_normalize3(eA, eA, 1);
        t1d_cross(N2, tau, eB, 1); t1d_normalize3(eB, eB, 1);
        t1d_cross(N1a, tau, eC, 1); t1d_normalize3(eC, eC, 1);
        /* Verify eB . oB > 0 and eC . oC > 0 strictly! */
        ddiv duB = ddiv_sub(tm2d_range(&u2), ddiv_from_d(0.35)), dvB = ddiv_sub(tm2d_range(&v2), ddiv_from_d(0.10));
        ddiv hu2_r = tm1d_range(&hu2_f.c[0]), hv2_r = tm1d_range(&hv2_f.c[0]);
        ddiv duC = ddiv_add(tm2d_range(&u1a), ddiv_from_d(0.04)), dvC = ddiv_sub(tm2d_range(&v1a), ddiv_from_d(0.14));
        ddiv hua_r = tm1d_range(&hua.c[0]), hva_r = tm1d_range(&hva.c[0]);
        ddiv dotB = ddiv_zero(), dotC = ddiv_zero(), oC_1a[3];
        for (int m = 0; m < 3; m++) {
            ddiv XuB = ddiv_add(ctx->E2_U[m], ddiv_mul(hu2_r, ctx->N2_0[m]));
            ddiv XvB = ddiv_add(ctx->E2_V[m], ddiv_mul(hv2_r, ctx->N2_0[m]));
            dotB = ddiv_add(dotB, ddiv_mul(tm1d_range(&eB[m].c[0]), ddiv_add(ddiv_mul(duB, XuB), ddiv_mul(dvB, XvB))));
            ddiv XuC = ddiv_add(ctx->E1_U[m], ddiv_mul(hua_r, ctx->N1_0[m]));
            ddiv XvC = ddiv_add(ctx->E1_V[m], ddiv_mul(hva_r, ctx->N1_0[m]));
            oC_1a[m] = ddiv_add(ddiv_mul(duC, XuC), ddiv_mul(dvC, XvC));
        }
        /* C3^T(oC_1a) = (oC_1a[1], oC_1a[2], oC_1a[0]) */
        dotC = ddiv_add(ddiv_add(ddiv_mul(tm1d_range(&eC[0].c[0]), oC_1a[1]),
                                 ddiv_mul(tm1d_range(&eC[1].c[0]), oC_1a[2])),
                        ddiv_mul(tm1d_range(&eC[2].c[0]), oC_1a[0]));
        if (!(ddiv_lo_d(dotB) > 0.0 && ddiv_lo_d(dotC) > 0.0)) return 0;

        /* Pull eC back to F1a frame via C3 = (C3^T)^T: (w0,w1,w2) -> (w2,w0,w1)! */
        eC_1a[0] = eC[2]; eC_1a[1] = eC[0]; eC_1a[2] = eC[1];

        t1d_tm kA, kB, kC;
        eval_conormal_kappa_1d(ctx, 0, &hb,  &du1b, &dv1b, &hub,   &hvb,   eA,    +1.0, &kA);
        eval_conormal_kappa_1d(ctx, 1, &h2f, &du2,  &dv2,  &hu2_f, &hv2_f, eB,    +1.0, &kB);
        eval_conormal_kappa_1d(ctx, 0, &ha,  &du1a, &dv1a, &hua,   &hva,   eC_1a, -1.0, &kC);

        ddiv dot_AB = ddiv_zero();
        for (int m = 0; m < 3; m++) dot_AB = ddiv_add(dot_AB, ddiv_mul(tm1d_range(&eA[m].c[0]), tm1d_range(&N2[m].c[0])));
        ddiv is3 = ddiv_inv(ddiv_sqrt(ddiv_from_d(3.0)));
        t1d_tm qA, qB, qC, d1, d2, d3;
        if (ddiv_lo_d(dot_AB) > 0.0) {
            t1d_sub(&kB, &kC, &d1, 1); t1d_scale(&d1, is3, &qA, 1);
            t1d_sub(&kC, &kA, &d2, 1); t1d_scale(&d2, is3, &qB, 1);
            t1d_sub(&kA, &kB, &d3, 1); t1d_scale(&d3, is3, &qC, 1);
        } else if (ddiv_hi_d(dot_AB) < 0.0) {
            t1d_sub(&kC, &kB, &d1, 1); t1d_scale(&d1, is3, &qA, 1);
            t1d_sub(&kA, &kC, &d2, 1); t1d_scale(&d2, is3, &qB, 1);
            t1d_sub(&kB, &kA, &d3, 1); t1d_scale(&d3, is3, &qC, 1);
        } else return 0;

        t1d_tm *q_arr[3] = {&qA, &qB, &qC};
        double *ql_arr[3] = {q_lo, q2_lo, q3_lo};
        double *qh_arr[3] = {q_hi, q2_hi, q3_hi};
        double seg_ql[3], seg_qh[3], seg_qp = 0.0;
        for (int f = 0; f < 3; f++) {
            tm1d dq[5];
            t1d_to_arclength_derivs(q_arr[f], &spd, 1, dq);
            ddiv qr = tm1d_range(&q_arr[f]->c[0]);
            seg_ql[f] = ddiv_lo_d(qr); seg_qh[f] = ddiv_hi_d(qr);
            *ql_arr[f] = mind(*ql_arr[f], seg_ql[f]);
            *qh_arr[f] = maxd(*qh_arr[f], seg_qh[f]);
            double qpf = tm1d_abs_ub(&dq[1]);
            seg_qp = maxd(seg_qp, qpf);
            *max_qp_ub = maxd(*max_qp_ub, qpf);
        }

        /* |kappa_3D| = |X' x X''| / |X'|^3 and exact signed geodesic curvatures kappa_g,f = (X'' . eta_f) / |X'|^2! */
        double k3d_ub = 0.0;
        {
            tm1d cx0, cx1, cx2, u1, u2_t;
            tm1d_mul(&X_pr[1].c[0], &X_pr[2].c[1], &u1); tm1d_mul(&X_pr[2].c[0], &X_pr[1].c[1], &u2_t); tm1d_sub(&u1, &u2_t, &cx0);
            tm1d_mul(&X_pr[2].c[0], &X_pr[0].c[1], &u1); tm1d_mul(&X_pr[0].c[0], &X_pr[2].c[1], &u2_t); tm1d_sub(&u1, &u2_t, &cx1);
            tm1d_mul(&X_pr[0].c[0], &X_pr[1].c[1], &u1); tm1d_mul(&X_pr[1].c[0], &X_pr[0].c[1], &u2_t); tm1d_sub(&u1, &u2_t, &cx2);
            double csq = ddiv_up_add(ddiv_up_add(ddiv_up_mul(tm1d_abs_ub(&cx0), tm1d_abs_ub(&cx0)),
                                                 ddiv_up_mul(tm1d_abs_ub(&cx1), tm1d_abs_ub(&cx1))),
                                     ddiv_up_mul(tm1d_abs_ub(&cx2), tm1d_abs_ub(&cx2)));
            double cnorm = (csq > 0.0) ? ddiv_hi_d(ddiv_sqrt(ddiv_from_d(csq))) : 0.0;
            tm1d spd3; tm1d_mul(&spd2.c[0], &spd.c[0], &spd3);
            k3d_ub = ddiv_up_div(cnorm, ddiv_lo_d(tm1d_range(&spd3)));
            *max_kg_ub = maxd(*max_kg_ub, k3d_ub);
        }
        if (seg_asymp20) {
            t1d_tm *eta_arr[3] = {eA, eB, eC};
            ddiv spd2_r = tm1d_range(&spd2.c[0]);
            memset(seg_asymp20, 0, 20 * sizeof(double));
            seg_asymp20[0]  = r_ep_lo[0]; seg_asymp20[1] = r_ep_hi[0];
            seg_asymp20[2]  = r_ep_lo[1]; seg_asymp20[3] = r_ep_hi[1];
            seg_asymp20[4]  = seg_ql[0];  seg_asymp20[5] = seg_qh[0];
            seg_asymp20[6]  = seg_ql[1];  seg_asymp20[7] = seg_qh[1];
            seg_asymp20[8]  = seg_ql[2];  seg_asymp20[9] = seg_qh[2];
            seg_asymp20[10] = seg_qp;
            for (int f = 0; f < 3; f++) {
                tm1d kg_num, prod, sm;
                tm1d_zero(&kg_num, P);
                for (int m = 0; m < 3; m++) {
                    tm1d_mul(&X_pr[m].c[1], &eta_arr[f][m].c[0], &prod);
                    tm1d_add(&kg_num, &prod, &sm); kg_num = sm;
                }
                ddiv kg_rng = ddiv_div(tm1d_range(&kg_num), spd2_r);
                seg_asymp20[11 + 2 * f] = ddiv_lo_d(kg_rng);
                seg_asymp20[12 + 2 * f] = ddiv_hi_d(kg_rng);
            }
            seg_asymp20[17] = k3d_ub;
            seg_asymp20[18] = ddiv_lo_d(seg_len); seg_asymp20[19] = ddiv_hi_d(seg_len);
        }

        if (curve_out_packed) {
            /* Pack 12 tm1ds: u1b, v1b, du1b, dv1b, u1a, v1a, du1a, dv1a, u2, v2, du2, dv2! */
            tm1d u1b_1, v1b_1, u1a_1, v1a_1, u2_1, v2_1;
            tm2d_to_tm1d_xi(&u1b, &u1b_1); tm2d_to_tm1d_xi(&v1b, &v1b_1);
            tm2d_to_tm1d_xi(&u1a, &u1a_1); tm2d_to_tm1d_xi(&v1a, &v1a_1);
            tm2d_to_tm1d_xi(&u2,  &u2_1);  tm2d_to_tm1d_xi(&v2,  &v2_1);
            const tm1d *arr12[12] = {
                &u1b_1, &v1b_1, &du1b.c[1], &dv1b.c[1],
                &u1a_1, &v1a_1, &du1a.c[1], &dv1a.c[1],
                &u2_1,  &v2_1,  &du2.c[1],  &dv2.c[1]
            };
            int st1 = 3 * (P + 1) + 1;
            for (int c = 0; c < 12; c++) pack_tm1d(arr12[c], curve_out_packed + (size_t)c * st1);
        }
        return 1;
    }
    return 0;
}

typedef struct {
    const g20a2a_ctx_t *ctx;
    int edge_id, P, n_seg, is_ddiv_t;
    const double *t_ab; /* 2*n_seg doubles OR 6*n_seg doubles if is_ddiv_t */
    double *curves_out; /* optional: n_seg * n_curves * (3*(P+1)+1) */
    double *seg_y4_out; /* optional: n_seg doubles (-1 on fail, else top-order Y4^2) */
    double *seg_asymp_out; /* optional: n_seg * 20 doubles per-segment exact 3D geodesic/Robin asymptotics */
    int n_curves_per_seg;
    int tid, n_threads;
    double by_ord_sq[5], linf_ub, ang_ord_sq[5], ang_linf_ub;
    double max_kg_ub, q_lo, q_hi, max_qp_ub, q2_lo, q2_hi, q3_lo, q3_hi;
    ddiv area3_acc, len_acc;
    int n_fail;
} edge_job_t;

static void *edge_worker(void *arg) {
    edge_job_t *j = (edge_job_t *)arg;
    memset(j->by_ord_sq, 0, sizeof(j->by_ord_sq));
    memset(j->ang_ord_sq, 0, sizeof(j->ang_ord_sq));
    j->linf_ub = j->ang_linf_ub = j->max_kg_ub = j->max_qp_ub = 0.0;
    j->q_lo = j->q2_lo = j->q3_lo = 1e30;
    j->q_hi = j->q2_hi = j->q3_hi = -1e30;
    j->area3_acc = ddiv_zero();
    j->len_acc = ddiv_zero();
    j->n_fail = 0;
    int stride = j->n_curves_per_seg * (3 * (j->P + 1) + 1);
    for (int i = j->tid; i < j->n_seg; i += j->n_threads) {
        ddiv ta, tb;
        if (j->is_ddiv_t) {
            ta = ddiv_make(j->t_ab[6 * i + 0], j->t_ab[6 * i + 1], j->t_ab[6 * i + 2]);
            tb = ddiv_make(j->t_ab[6 * i + 3], j->t_ab[6 * i + 4], j->t_ab[6 * i + 5]);
        } else {
            ta = ddiv_from_d(j->t_ab[2 * i]);
            tb = ddiv_from_d(j->t_ab[2 * i + 1]);
        }
        ddiv t0 = ddiv_ldexp(ddiv_add(ta, tb), -1);
        ddiv ht = ddiv_ldexp(ddiv_sub(tb, ta), -1);
        double *cp = j->curves_out ? (j->curves_out + (size_t)i * stride) : NULL;
        double *ap = j->seg_asymp_out ? (j->seg_asymp_out + (size_t)i * 20) : NULL;
        double prev_y4 = j->by_ord_sq[4] + j->by_ord_sq[3] + j->ang_ord_sq[3];
        int ok = certify_edge_seg(j->ctx, j->edge_id, j->P, t0, ht,
                                  j->by_ord_sq, &j->linf_ub, j->ang_ord_sq, &j->ang_linf_ub,
                                  &j->max_kg_ub, &j->q_lo, &j->q_hi, &j->max_qp_ub,
                                  &j->q2_lo, &j->q2_hi, &j->q3_lo, &j->q3_hi,
                                  &j->area3_acc, &j->len_acc, cp, ap);
        if (!ok) {
            j->n_fail++;
            if (j->seg_y4_out) j->seg_y4_out[i] = -1.0;
        } else if (j->seg_y4_out) {
            double cur_y4 = j->by_ord_sq[4] + j->by_ord_sq[3] + j->ang_ord_sq[3];
            j->seg_y4_out[i] = (cur_y4 > prev_y4) ? (cur_y4 - prev_y4) : 0.0;
        }
    }
    return NULL;
}

static int run_edges_batch_impl(const void *p, int edge_id, int P, int n_seg, int is_ddiv_t,
                                const double *t_ab, int n_threads,
                                double *out_25, double *curves_out, double *seg_y4_out,
                                double *seg_asymp_out) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    int nc = (edge_id == 3) ? 12 : ((edge_id == 0 || edge_id == 1) ? 4 : 0);
    if (n_threads < 1) n_threads = 1;
    if (n_threads > n_seg) n_threads = (n_seg > 0) ? n_seg : 1;

    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 16 * 1024 * 1024);
    pthread_t *ths = (pthread_t *)malloc((size_t)n_threads * sizeof(pthread_t));
    edge_job_t *jobs = (edge_job_t *)malloc((size_t)n_threads * sizeof(edge_job_t));
    for (int t = 0; t < n_threads; t++) {
        memset(&jobs[t], 0, sizeof(edge_job_t));
        jobs[t].ctx = ctx; jobs[t].edge_id = edge_id; jobs[t].P = P;
        jobs[t].n_seg = n_seg; jobs[t].is_ddiv_t = is_ddiv_t;
        jobs[t].t_ab = t_ab; jobs[t].curves_out = curves_out;
        jobs[t].seg_y4_out = seg_y4_out; jobs[t].seg_asymp_out = seg_asymp_out;
        jobs[t].n_curves_per_seg = nc; jobs[t].tid = t; jobs[t].n_threads = n_threads;
        pthread_create(&ths[t], &attr, edge_worker, &jobs[t]);
    }
    pthread_attr_destroy(&attr);
    double by_ord[5] = {0}, ang_ord[5] = {0};
    double linf = 0, alinf = 0, mkg = 0, mqp = 0;
    double qlo = 1e30, qhi = -1e30, q2lo = 1e30, q2hi = -1e30, q3lo = 1e30, q3hi = -1e30;
    ddiv a3 = ddiv_zero(), elen = ddiv_zero();
    int n_fail = 0;
    for (int t = 0; t < n_threads; t++) {
        pthread_join(ths[t], NULL);
        for (int k = 0; k < 5; k++) {
            by_ord[k]  = ddiv_up_add(by_ord[k], jobs[t].by_ord_sq[k]);
            ang_ord[k] = ddiv_up_add(ang_ord[k], jobs[t].ang_ord_sq[k]);
        }
        linf  = maxd(linf, jobs[t].linf_ub);
        alinf = maxd(alinf, jobs[t].ang_linf_ub);
        mkg   = maxd(mkg, jobs[t].max_kg_ub);
        mqp   = maxd(mqp, jobs[t].max_qp_ub);
        qlo   = mind(qlo, jobs[t].q_lo);   qhi  = maxd(qhi, jobs[t].q_hi);
        q2lo  = mind(q2lo, jobs[t].q2_lo); q2hi = maxd(q2hi, jobs[t].q2_hi);
        q3lo  = mind(q3lo, jobs[t].q3_lo); q3hi = maxd(q3hi, jobs[t].q3_hi);
        a3    = ddiv_add(a3, jobs[t].area3_acc);
        elen  = ddiv_add(elen, jobs[t].len_acc);
        n_fail += jobs[t].n_fail;
    }
    free(ths); free(jobs);
    for (int k = 0; k < 5; k++) out_25[k] = by_ord[k];
    out_25[5] = linf;
    for (int k = 0; k < 4; k++) out_25[6 + k] = ang_ord[k];
    out_25[10] = alinf;
    out_25[11] = mkg;
    out_25[12] = qlo;  out_25[13] = qhi;  out_25[14] = mqp;
    out_25[15] = a3.hi; out_25[16] = a3.lo; out_25[17] = a3.rad;
    out_25[18] = q2lo; out_25[19] = q2hi;
    out_25[20] = q3lo; out_25[21] = q3hi;
    out_25[22] = elen.hi; out_25[23] = elen.lo; out_25[24] = elen.rad;
    return n_fail;
}

int g20a2a_certify_edges_batch(const void *p, int edge_id, int P, int n_seg,
                               const double *t_ab, int n_threads,
                               double *out_25, double *curves_out) {
    return run_edges_batch_impl(p, edge_id, P, n_seg, 0, t_ab, n_threads, out_25, curves_out, NULL, NULL);
}

int g20a2a_certify_edges_ddiv_batch(const void *p, int edge_id, int P, int n_seg,
                                    const double *t_ab_ddiv6, int n_threads,
                                    double *out_25, double *curves_out) {
    return run_edges_batch_impl(p, edge_id, P, n_seg, 1, t_ab_ddiv6, n_threads, out_25, curves_out, NULL, NULL);
}

int g20a2a_certify_edges_ddiv_batch_ex(const void *p, int edge_id, int P, int n_seg,
                                       const double *t_ab_ddiv6, int n_threads,
                                       double *out_25, double *curves_out, double *seg_y4_out) {
    return run_edges_batch_impl(p, edge_id, P, n_seg, 1, t_ab_ddiv6, n_threads, out_25, curves_out, seg_y4_out, NULL);
}

int g20a2a_certify_edges_ddiv_batch_asymp(const void *p, int edge_id, int P, int n_seg,
                                          const double *t_ab_ddiv6, int n_threads,
                                          double *out_25, double *seg_asymp20_out) {
    return run_edges_batch_impl(p, edge_id, P, n_seg, 1, t_ab_ddiv6, n_threads, out_25, NULL, NULL, seg_asymp20_out);
}

/* ============================================================================
 * 8. Exact 16-Thread Log-Polar Ring Zone Certifier (All 6 Corners, Zero Sliver!)
 *
 * Covers Omega_f \cap {exp(xi_0) <= r_c <= exp(xi_M)} around corner (face_id, corner_idx)
 * with exact Krawczyk-certified curved boundary angles theta_-(xi), theta_+(xi)
 * and exact Jacobian J(xi, eta) = r(xi)^2 * h_xi * h_th(xi) (ZERO d(theta)/dxi dependence!).
 * ============================================================================ */

/* Evaluate tm1d at exact scalar xi_val in [-1, 1] (Horner in ddiv + rem)! */
static ddiv tm1d_eval_at(const tm1d *a, ddiv xi_val) {
    ddiv acc = a->c[a->P];
    for (int k = a->P - 1; k >= 0; k--) {
        acc = ddiv_add(ddiv_mul(acc, xi_val), a->c[k]);
    }
    acc.rad = ddiv_up_add(acc.rad, a->rem);
    return acc;
}

/* 3x3 exact Gaussian elimination in ddiv (for small 3x3 midpoint Jacobian inverse)! */
static int ddiv_inv3x3(const ddiv A[3][3], ddiv inv[3][3]) {
    ddiv c00 = ddiv_sub(ddiv_mul(A[1][1], A[2][2]), ddiv_mul(A[1][2], A[2][1]));
    ddiv c01 = ddiv_sub(ddiv_mul(A[1][2], A[2][0]), ddiv_mul(A[1][0], A[2][2]));
    ddiv c02 = ddiv_sub(ddiv_mul(A[1][0], A[2][1]), ddiv_mul(A[1][1], A[2][0]));
    ddiv det = ddiv_add(ddiv_add(ddiv_mul(A[0][0], c00), ddiv_mul(A[0][1], c01)), ddiv_mul(A[0][2], c02));
    if (ddiv_lo_d(det) <= 0.0 && ddiv_hi_d(det) >= 0.0) return 0;
    ddiv idet = ddiv_inv(det);
    inv[0][0] = ddiv_mul(c00, idet);
    inv[1][0] = ddiv_mul(c01, idet);
    inv[2][0] = ddiv_mul(c02, idet);
    inv[0][1] = ddiv_mul(ddiv_sub(ddiv_mul(A[0][2], A[2][1]), ddiv_mul(A[0][1], A[2][2])), idet);
    inv[1][1] = ddiv_mul(ddiv_sub(ddiv_mul(A[0][0], A[2][2]), ddiv_mul(A[0][2], A[2][0])), idet);
    inv[2][1] = ddiv_mul(ddiv_sub(ddiv_mul(A[0][1], A[2][0]), ddiv_mul(A[0][0], A[2][1])), idet);
    inv[0][2] = ddiv_mul(ddiv_sub(ddiv_mul(A[0][1], A[1][2]), ddiv_mul(A[0][2], A[1][1])), idet);
    inv[1][2] = ddiv_mul(ddiv_sub(ddiv_mul(A[0][2], A[1][0]), ddiv_mul(A[0][0], A[1][2])), idet);
    inv[2][2] = ddiv_mul(ddiv_sub(ddiv_mul(A[0][0], A[1][1]), ddiv_mul(A[0][1], A[1][0])), idet);
    return 1;
}

/* Helper: evaluate F1 (face 0) at (u0 + r*du_h, v0 + r*dv_h) around corner c_idx using exact polar scaling! */
static int eval_f1_polar_scaled(const g20a2a_ctx_t *ctx, int c_idx,
                                const tm2d *xi_s, const tm2d *r_s, const tm2d *invr_s,
                                const tm2d *du_h, const tm2d *dv_h, int K,
                                t2d_tm *h_out) {
    const corner_so3_iv_t *cs = &ctx->f1_c[c_idx];
    tm2d du2, dv2, rh2, rh, inv_rh, ct, st, th, lrh, xi_l, r_l, invr_l, du, dv, u, v;
    tm2d_mul(du_h, du_h, &du2); tm2d_mul(dv_h, dv_h, &dv2); tm2d_add(&du2, &dv2, &rh2);
    if (!(ddiv_lo_d(tm2d_range(&rh2)) > 0.0)) return 0;
    tm2d_sqrt(&rh2, &rh); tm2d_inv(&rh, &inv_rh);
    tm2d_mul(du_h, &inv_rh, &ct); tm2d_mul(dv_h, &inv_rh, &st);
    tm2d_atan2(dv_h, du_h, &th);
    tm2d_log(&rh, &lrh); tm2d_add(xi_s, &lrh, &xi_l);
    tm2d_mul(r_s, &rh, &r_l); tm2d_mul(invr_s, &inv_rh, &invr_l);
    tm2d_mul(r_s, du_h, &du); tm2d_mul(r_s, dv_h, &dv);
    u = du; u.c[0] = ddiv_add(u.c[0], cs->u0);
    v = dv; v.c[0] = ddiv_add(v.c[0], cs->v0);
    polar_hint_t hint = { c_idx, &xi_l, &th, &r_l, &invr_l, &ct, &st };
    return eval_h_face_t2d_tm_ex(ctx, 0, &u, &v, &hint, K, h_out);
}

/* Solve exact certified boundary angle th_out(xi) (`tm1d(P)`) and optional outer parameter t_end
 * along radial strip xi_tm (`tm2d(P)` in xi only), r2 = exp(xi_tm), inv_r2 = exp(-xi_tm)
 * using exact O(1) polar-scaled equations (ZERO p0 - uc cancellation, ~1e-22 remainders!). */
static int solve_corner_edge_theta_1d(const g20a2a_ctx_t *ctx, int face_id, int corner_idx, int side,
                                      const tm2d *xi_tm, const tm2d *r2_in, const tm2d *inv_r2_in,
                                      tm1d *th_out, ddiv *t_at_plus1) {
    int P = xi_tm->P;
    const corner_so3_iv_t *cs = (face_id == 0) ? &ctx->f1_c[corner_idx] : &ctx->f2_c[corner_idx];
    ddiv uc = cs->u0, vc = cs->v0;
    tm2d r2 = *r2_in, inv_r2 = *inv_r2_in;
    tm1d r_tm; tm2d_to_tm1d_xi(&r2, &r_tm);

    /* Straight-ray boundaries: exact constants! */
    if (face_id == 0 && corner_idx == 0 && side == 0) {
        tm1d_zero(th_out, P);
        if (t_at_plus1) *t_at_plus1 = ddiv_zero();
        return 1;
    }
    if (face_id == 1 && corner_idx == 0 && side == 1) {
        tm1d_const(th_out, DDIV_PI, P);
        if (t_at_plus1) *t_at_plus1 = ddiv_zero();
        return 1;
    }
    if (face_id == 1 && corner_idx == 2 && side == 0) {
        tm1d_const(th_out, ddiv_neg(DDIV_PI_2), P);
        if (t_at_plus1) {
            ddiv r_p1 = tm1d_eval_at(&r_tm, ddiv_one());
            *t_at_plus1 = ddiv_div(ddiv_sub(vc, r_p1), vc);
        }
        return 1;
    }

    /* Case 1: e12 (F1+, c=2, side=1): (h1(uc+r*cos th, vc+r*sin th) - 2*(uc+r*cos th)) / r = 0! */
    if (face_id == 0 && corner_idx == 2 && side == 1) {
        tm2d th0; tm2d_const(&th0, ddiv_from_d(4.895), P); /* ~ -1.388 + 2*pi */
        ddiv inv_fp_mid = ddiv_one();
        for (int it = 0; it < 8; it++) {
            tm2d st, ct, rct, rst, u, v, two_u, num, f, fp, p1, p2, ifp, step, thn;
            tm2d_sincos(&th0, &st, &ct);
            tm2d_mul(&r2, &ct, &rct); tm2d_mul(&r2, &st, &rst);
            u = rct; u.c[0] = ddiv_add(u.c[0], uc);
            v = rst; v.c[0] = ddiv_add(v.c[0], vc);
            polar_hint_t hnt = { 2, xi_tm, &th0, &r2, &inv_r2, &ct, &st };
            t2d_tm h1;
            if (!eval_h_face_t2d_tm_ex(ctx, 0, &u, &v, &hnt, 1, &h1)) return 0;
            tm2d_scale(&u, ddiv_from_d(2.0), &two_u);
            tm2d_sub(&h1.c[0], &two_u, &num);
            tm2d_mul(&num, &inv_r2, &f);
            tm2d h1u_m2 = h1.c[1]; h1u_m2.c[0] = ddiv_sub(h1u_m2.c[0], ddiv_from_d(2.0));
            tm2d_mul(&h1u_m2, &st, &p1); tm2d_neg(&p1, &p1);
            tm2d_mul(&h1.c[2], &ct, &p2);
            tm2d_add(&p1, &p2, &fp);
            tm2d_inv(&fp, &ifp);
            inv_fp_mid = ddiv_make(ifp.c[0].hi, ifp.c[0].lo, 0.0);
            tm2d_mul(&f, &ifp, &step);
            tm2d_sub(&th0, &step, &thn);
            tm2d_midpoint_poly(&thn, &th0);
            double mc = 0.0;
            for (int i = 0; i <= P; i++) mc = maxd(mc, ddiv_abs_ub(step.c[tm2d_idx(i, 0)]));
            if (mc < 1e-26) break;
        }
        tm2d st, ct, rct, rst, u, v, two_u, num, f0, cf0;
        tm2d_sincos(&th0, &st, &ct);
        tm2d_mul(&r2, &ct, &rct); tm2d_mul(&r2, &st, &rst);
        u = rct; u.c[0] = ddiv_add(u.c[0], uc);
        v = rst; v.c[0] = ddiv_add(v.c[0], vc);
        polar_hint_t hnt0 = { 2, xi_tm, &th0, &r2, &inv_r2, &ct, &st };
        t2d_tm h10;
        if (!eval_h_face_t2d_tm_ex(ctx, 0, &u, &v, &hnt0, 1, &h10)) return 0;
        tm2d_scale(&u, ddiv_from_d(2.0), &two_u); tm2d_sub(&h10.c[0], &two_u, &num);
        tm2d_mul(&num, &inv_r2, &f0); tm2d_scale(&f0, inv_fp_mid, &cf0);
        double res_ub = tm2d_abs_ub(&cf0);
        double R_th = ddiv_up_add(ddiv_up_mul(4.0, res_ub), 1e-30);
        tm2d th_c = th0; th_c.rem = R_th;
        tm2d_sincos(&th_c, &st, &ct);
        tm2d_mul(&r2, &ct, &rct); tm2d_mul(&r2, &st, &rst);
        u = rct; u.c[0] = ddiv_add(u.c[0], uc);
        v = rst; v.c[0] = ddiv_add(v.c[0], vc);
        polar_hint_t hntb = { 2, xi_tm, &th_c, &r2, &inv_r2, &ct, &st };
        t2d_tm h1b;
        if (!eval_h_face_t2d_tm_ex(ctx, 0, &u, &v, &hntb, 1, &h1b)) return 0;
        tm2d h1u_m2 = h1b.c[1], p1, p2, fp, m_op;
        h1u_m2.c[0] = ddiv_sub(h1u_m2.c[0], ddiv_from_d(2.0));
        tm2d_mul(&h1u_m2, &st, &p1); tm2d_neg(&p1, &p1);
        tm2d_mul(&h1b.c[2], &ct, &p2); tm2d_add(&p1, &p2, &fp);
        tm2d_scale(&fp, ddiv_neg(inv_fp_mid), &m_op);
        m_op.c[0] = ddiv_add(m_op.c[0], ddiv_one());
        double lip = tm2d_abs_ub(&m_op);
        if (!(lip < 0.85)) return 0;
        double req = ddiv_up_div(res_ub, ddiv_dn_sub(1.0, lip));
        if (!(req <= R_th)) return 0;
        th_c.rem = req;
        tm2d_to_tm1d_xi(&th_c, th_out);
        if (t_at_plus1) {
            ddiv th1 = tm1d_eval_at(th_out, ddiv_one());
            ddiv r1 = tm1d_eval_at(&r_tm, ddiv_one());
            ddiv s1, c1; ddiv_sincos(th1, &s1, &c1);
            ddiv v1 = ddiv_add(vc, ddiv_mul(r1, s1));
            *t_at_plus1 = ddiv_div(v1, ctx->bk);
        }
        return 1;
    }

    /* Case 2: e24 (F2+, c=0, side=0 OR c=1, side=1): X_2.x(uc+r*cos th, vc+r*sin th) / r = 0! */
    if (face_id == 1 && ((corner_idx == 0 && side == 0) || (corner_idx == 1 && side == 1))) {
        double th_init = (corner_idx == 0) ? 2.232 : -0.910;
        ddiv cu = ctx->E2_U[0], cv = ctx->E2_V[0], cn = ctx->N2_0[0], half = ddiv_from_d(0.5);
        tm2d th0; tm2d_const(&th0, ddiv_from_d(th_init), P);
        ddiv inv_fp_mid = ddiv_one();
        for (int it = 0; it < 8; it++) {
            tm2d st, ct, rct, rst, u, v, p1, p2, p3, num, f, df_du, df_dv, fp, ifp, step, thn;
            tm2d_sincos(&th0, &st, &ct);
            tm2d_mul(&r2, &ct, &rct); tm2d_mul(&r2, &st, &rst);
            u = rct; u.c[0] = ddiv_add(u.c[0], uc);
            v = rst; v.c[0] = ddiv_add(v.c[0], vc);
            polar_hint_t hnt = { corner_idx, xi_tm, &th0, &r2, &inv_r2, &ct, &st };
            t2d_tm h2;
            if (!eval_h_face_t2d_tm_ex(ctx, 1, &u, &v, &hnt, 1, &h2)) return 0;
            tm2d_scale(&u, cu, &p1); tm2d_scale(&v, cv, &p2); tm2d_scale(&h2.c[0], cn, &p3);
            tm2d_add(&p1, &p2, &num); tm2d_add(&num, &p3, &num); num.c[0] = ddiv_add(num.c[0], half);
            tm2d_mul(&num, &inv_r2, &f);
            tm2d_scale(&h2.c[1], cn, &df_du); df_du.c[0] = ddiv_add(df_du.c[0], cu);
            tm2d_scale(&h2.c[2], cn, &df_dv); df_dv.c[0] = ddiv_add(df_dv.c[0], cv);
            tm2d_mul(&df_du, &st, &p1); tm2d_neg(&p1, &p1);
            tm2d_mul(&df_dv, &ct, &p2); tm2d_add(&p1, &p2, &fp);
            tm2d_inv(&fp, &ifp);
            inv_fp_mid = ddiv_make(ifp.c[0].hi, ifp.c[0].lo, 0.0);
            tm2d_mul(&f, &ifp, &step);
            tm2d_sub(&th0, &step, &thn);
            tm2d_midpoint_poly(&thn, &th0);
            double mc = 0.0;
            for (int i = 0; i <= P; i++) mc = maxd(mc, ddiv_abs_ub(step.c[tm2d_idx(i, 0)]));
            if (mc < 1e-26) break;
        }
        tm2d st, ct, rct, rst, u, v, p1, p2, p3, num, f0, cf0;
        tm2d_sincos(&th0, &st, &ct);
        tm2d_mul(&r2, &ct, &rct); tm2d_mul(&r2, &st, &rst);
        u = rct; u.c[0] = ddiv_add(u.c[0], uc);
        v = rst; v.c[0] = ddiv_add(v.c[0], vc);
        polar_hint_t hnt0 = { corner_idx, xi_tm, &th0, &r2, &inv_r2, &ct, &st };
        t2d_tm h20;
        if (!eval_h_face_t2d_tm_ex(ctx, 1, &u, &v, &hnt0, 1, &h20)) return 0;
        tm2d_scale(&u, cu, &p1); tm2d_scale(&v, cv, &p2); tm2d_scale(&h20.c[0], cn, &p3);
        tm2d_add(&p1, &p2, &num); tm2d_add(&num, &p3, &num); num.c[0] = ddiv_add(num.c[0], half);
        tm2d_mul(&num, &inv_r2, &f0); tm2d_scale(&f0, inv_fp_mid, &cf0);
        double res_ub = tm2d_abs_ub(&cf0);
        double R_th = ddiv_up_add(ddiv_up_mul(4.0, res_ub), 1e-30);
        tm2d th_c = th0; th_c.rem = R_th;
        tm2d_sincos(&th_c, &st, &ct);
        tm2d_mul(&r2, &ct, &rct); tm2d_mul(&r2, &st, &rst);
        u = rct; u.c[0] = ddiv_add(u.c[0], uc);
        v = rst; v.c[0] = ddiv_add(v.c[0], vc);
        polar_hint_t hntb = { corner_idx, xi_tm, &th_c, &r2, &inv_r2, &ct, &st };
        t2d_tm h2b;
        if (!eval_h_face_t2d_tm_ex(ctx, 1, &u, &v, &hntb, 1, &h2b)) return 0;
        tm2d df_du, df_dv, fp, m_op;
        tm2d_scale(&h2b.c[1], cn, &df_du); df_du.c[0] = ddiv_add(df_du.c[0], cu);
        tm2d_scale(&h2b.c[2], cn, &df_dv); df_dv.c[0] = ddiv_add(df_dv.c[0], cv);
        tm2d_mul(&df_du, &st, &p1); tm2d_neg(&p1, &p1);
        tm2d_mul(&df_dv, &ct, &p2); tm2d_add(&p1, &p2, &fp);
        tm2d_scale(&fp, ddiv_neg(inv_fp_mid), &m_op);
        m_op.c[0] = ddiv_add(m_op.c[0], ddiv_one());
        double lip = tm2d_abs_ub(&m_op);
        if (!(lip < 0.85)) return 0;
        double req = ddiv_up_div(res_ub, ddiv_dn_sub(1.0, lip));
        if (!(req <= R_th)) return 0;
        th_c.rem = req;
        tm2d_to_tm1d_xi(&th_c, th_out);
        if (t_at_plus1) {
            ddiv th1 = tm1d_eval_at(th_out, ddiv_one());
            ddiv r1 = tm1d_eval_at(&r_tm, ddiv_one());
            ddiv s1, c1; ddiv_sincos(th1, &s1, &c1);
            ddiv v1 = ddiv_add(vc, ddiv_mul(r1, s1));
            ddiv v20 = ctx->f2_c[0].v0, v21 = ctx->f2_c[1].v0;
            *t_at_plus1 = ddiv_div(ddiv_sub(v1, v20), ddiv_sub(v21, v20));
        }
        return 1;
    }

    /* Case 3: e48 (all remaining curved corner sides) in O(1) scaled (sh, ah, bh) = (s/r, a/r, b/r)!
     *   proj_mode: 0 = F1b (F1+ c=1 side=1 or c=2 side=0),
     *              1 = F1a (F1+ c=0 side=1 or c=1 side=0),
     *              2 = F2  (F2+ c=1 side=0 or c=2 side=1).
     *   near_t1:   1 if corner is 16i (s = 1 - t), 0 if 24k (s = t). */
    int proj_mode = 0, near_t1 = 0;
    if (face_id == 0 && corner_idx == 0 && side == 1)      { proj_mode = 1; near_t1 = 0; }
    else if (face_id == 0 && corner_idx == 1 && side == 0) { proj_mode = 1; near_t1 = 1; }
    else if (face_id == 0 && corner_idx == 1 && side == 1) { proj_mode = 0; near_t1 = 1; }
    else if (face_id == 0 && corner_idx == 2 && side == 0) { proj_mode = 0; near_t1 = 0; }
    else if (face_id == 1 && corner_idx == 1 && side == 0) { proj_mode = 2; near_t1 = 0; }
    else if (face_id == 1 && corner_idx == 2 && side == 1) { proj_mode = 2; near_t1 = 1; }
    else return 0;

    int c_b = near_t1 ? 1 : 2;
    int c_a = near_t1 ? 1 : 0;
    ddiv p0[3] = {ddiv_zero(), ctx->bk, ctx->ak};
    ddiv p1[3] = {ctx->si, ctx->si, ctx->si};
    ddiv dch[3] = {ddiv_sub(p1[0], p0[0]), ddiv_sub(p1[1], p0[1]), ddiv_sub(p1[2], p0[2])};
    ddiv ech[3] = {dch[0], dch[1], dch[2]}; ddiv_vec3_unit(ech);
    ddiv tmpv[3] = {ddiv_one(), ddiv_zero(), ddiv_zero()};
    if (ddiv_abs_ub(ech[0]) >= 0.8) { tmpv[0] = ddiv_zero(); tmpv[1] = ddiv_one(); }
    ddiv q1[3], q2[3];
    ddiv_vec3_cross(ech, tmpv, q1); ddiv_vec3_unit(q1);
    ddiv_vec3_cross(ech, q1, q2); ddiv_vec3_unit(q2);

    /* Vertex-centered displacement basis: (X - p_v) / r = sh * dv + ah * q1 + bh * q2 */
    ddiv dv[3];
    for (int m = 0; m < 3; m++) dv[m] = near_t1 ? ddiv_neg(dch[m]) : dch[m];
    ddiv dv_c3[3] = {dv[2], dv[0], dv[1]};
    ddiv q1_c3[3] = {q1[2], q1[0], q1[1]};
    ddiv q2_c3[3] = {q2[2], q2[0], q2[1]};
    const ddiv *v1[3] = {dv, q1, q2};
    const ddiv *v2[3] = {dv_c3, q1_c3, q2_c3};

    ddiv dub_v[3], dvb_v[3], dhb_v[3], dua_v[3], dva_v[3], dha_v[3], du2_v[3], dv2_v[3];
    for (int col = 0; col < 3; col++) {
        dub_v[col] = ddiv_vec3_dot(v1[col], ctx->E1_U);
        dvb_v[col] = ddiv_vec3_dot(v1[col], ctx->E1_V);
        dhb_v[col] = ddiv_vec3_dot(v1[col], ctx->N1_0);
        dua_v[col] = ddiv_vec3_dot(v2[col], ctx->E1_U);
        dva_v[col] = ddiv_vec3_dot(v2[col], ctx->E1_V);
        dha_v[col] = ddiv_vec3_dot(v2[col], ctx->N1_0);
        du2_v[col] = ddiv_vec3_dot(v1[col], ctx->E2_U);
        dv2_v[col] = ddiv_vec3_dot(v1[col], ctx->E2_V);
    }
    const ddiv *dup_v = (proj_mode == 0) ? dub_v : ((proj_mode == 1) ? dua_v : du2_v);
    const ddiv *dvp_v = (proj_mode == 0) ? dvb_v : ((proj_mode == 1) ? dva_v : dv2_v);
    double chord_proj_len = sqrt(dup_v[0].hi * dup_v[0].hi + dvp_v[0].hi * dvp_v[0].hi);

    tm2d s0, a0, b0;
    tm2d_const(&s0, ddiv_from_d(1.0 / chord_proj_len), P);
    tm2d_zero(&a0, P); tm2d_zero(&b0, P);

    ddiv C_pre[3][3];
    for (int stage = 0; stage < 2; stage++) {
        int curP = (stage == 0) ? 0 : P;
        int n_it = (stage == 0) ? 10 : 18;
        tm2d sc, ac, bc, xic, rc, irc;
        if (stage == 0) {
            tm2d_const(&sc, ddiv_make(s0.c[0].hi, s0.c[0].lo, 0.0), 0);
            tm2d_zero(&ac, 0); tm2d_zero(&bc, 0);
            ddiv x0_s = ddiv_make(xi_tm->c[0].hi, xi_tm->c[0].lo, 0.0);
            tm2d_const(&xic, x0_s, 0);
            tm2d_const(&rc, ddiv_exp(x0_s), 0);
            tm2d_const(&irc, ddiv_exp(ddiv_neg(x0_s)), 0);
        } else {
            sc = s0; ac = a0; bc = b0; xic = *xi_tm; rc = r2; irc = inv_r2;
        }
        for (int it = 0; it < n_it; it++) {
            tm2d du_b, dv_b, dh_b, du_a, dv_a, dh_a, du_p, dv_p;
            tm2d_zero(&du_b, curP); tm2d_zero(&dv_b, curP); tm2d_zero(&dh_b, curP);
            tm2d_zero(&du_a, curP); tm2d_zero(&dv_a, curP); tm2d_zero(&dh_a, curP);
            tm2d_zero(&du_p, curP); tm2d_zero(&dv_p, curP);
            const tm2d *vars[3] = {&sc, &ac, &bc};
            for (int col = 0; col < 3; col++) {
                tm2d_axpy(&du_b, vars[col], dub_v[col]); tm2d_axpy(&dv_b, vars[col], dvb_v[col]); tm2d_axpy(&dh_b, vars[col], dhb_v[col]);
                tm2d_axpy(&du_a, vars[col], dua_v[col]); tm2d_axpy(&dv_a, vars[col], dva_v[col]); tm2d_axpy(&dh_a, vars[col], dha_v[col]);
                tm2d_axpy(&du_p, vars[col], dup_v[col]); tm2d_axpy(&dv_p, vars[col], dvp_v[col]);
            }
            t2d_tm hb, ha;
            if (!eval_f1_polar_scaled(ctx, c_b, &xic, &rc, &irc, &du_b, &dv_b, 1, &hb)) return 0;
            if (!eval_f1_polar_scaled(ctx, c_a, &xic, &rc, &irc, &du_a, &dv_a, 1, &ha)) return 0;

            tm2d d2u, d2v, rho2, rho, inv_rho, cu_r, cv_r;
            tm2d_mul(&du_p, &du_p, &d2u); tm2d_mul(&dv_p, &dv_p, &d2v); tm2d_add(&d2u, &d2v, &rho2);
            tm2d_sqrt(&rho2, &rho); tm2d_inv(&rho, &inv_rho);
            tm2d_mul(&du_p, &inv_rho, &cu_r); tm2d_mul(&dv_p, &inv_rho, &cv_r);

            tm2d F[3], J[3][3], g1[3], g2[3], p1t, p2t, hbm, ham;
            hbm = hb.c[0]; hbm.c[0] = ddiv_sub(hbm.c[0], ctx->f1_c[c_b].h0);
            tm2d_mul(&hbm, &irc, &p1t); tm2d_sub(&p1t, &dh_b, &F[0]);
            ham = ha.c[0]; ham.c[0] = ddiv_sub(ham.c[0], ctx->f1_c[c_a].h0);
            tm2d_mul(&ham, &irc, &p1t); tm2d_sub(&p1t, &dh_a, &F[1]);
            F[2] = rho; F[2].c[0] = ddiv_sub(F[2].c[0], ddiv_one());

            for (int m = 0; m < 3; m++) {
                tm2d_scale(&hb.c[1], ctx->E1_U[m], &p1t); tm2d_scale(&hb.c[2], ctx->E1_V[m], &p2t);
                tm2d_add(&p1t, &p2t, &g1[m]); g1[m].c[0] = ddiv_sub(g1[m].c[0], ctx->N1_0[m]);
                tm2d_scale(&ha.c[1], ctx->E1_U[m], &p1t); tm2d_scale(&ha.c[2], ctx->E1_V[m], &p2t);
                tm2d_add(&p1t, &p2t, &g2[m]); g2[m].c[0] = ddiv_sub(g2[m].c[0], ctx->N1_0[m]);
            }
            for (int col = 0; col < 3; col++) {
                tm2d_zero(&J[0][col], curP); tm2d_zero(&J[1][col], curP);
                for (int m = 0; m < 3; m++) {
                    tm2d_axpy(&J[0][col], &g1[m], v1[col][m]);
                    tm2d_axpy(&J[1][col], &g2[m], v2[col][m]);
                }
                tm2d_scale(&cu_r, dup_v[col], &p1t); tm2d_scale(&cv_r, dvp_v[col], &p2t);
                tm2d_add(&p1t, &p2t, &J[2][col]);
            }
            ddiv Jmid[3][3], Cmid[3][3];
            for (int r = 0; r < 3; r++)
                for (int c = 0; c < 3; c++)
                    Jmid[r][c] = ddiv_make(J[r][c].c[0].hi, J[r][c].c[0].lo, 0.0);
            if (!ddiv_inv3x3(Jmid, Cmid)) return 0;
            for (int r = 0; r < 3; r++) for (int c = 0; c < 3; c++) C_pre[r][c] = Cmid[r][c];

            tm2d step[3];
            double mc = 0.0;
            for (int r = 0; r < 3; r++) {
                tm2d_zero(&step[r], curP);
                for (int c = 0; c < 3; c++) tm2d_axpy(&step[r], &F[c], Cmid[r][c]);
                for (int i = 0; i <= curP; i++) mc = maxd(mc, ddiv_abs_ub(step[r].c[tm2d_idx(i, 0)]));
            }
            tm2d sn, an, bn;
            tm2d_sub(&sc, &step[0], &sn); tm2d_midpoint_poly(&sn, &sc);
            tm2d_sub(&ac, &step[1], &an); tm2d_midpoint_poly(&an, &ac);
            tm2d_sub(&bc, &step[2], &bn); tm2d_midpoint_poly(&bn, &bc);
            if (mc < 1e-26) break;
        }
        if (stage == 0) {
            s0.c[0] = sc.c[0]; a0.c[0] = ac.c[0]; b0.c[0] = bc.c[0];
        } else {
            s0 = sc; a0 = ac; b0 = bc;
        }
    }

    /* Rigorous 3D Krawczyk certification of O(1) (sh*, ah*, bh*) in (s0, a0, b0) + [-R_k, +R_k]^3! */
    tm2d F0[3], cf[3];
    {
        tm2d du_b, dv_b, dh_b, du_a, dv_a, dh_a, du_p, dv_p;
        tm2d_zero(&du_b, P); tm2d_zero(&dv_b, P); tm2d_zero(&dh_b, P);
        tm2d_zero(&du_a, P); tm2d_zero(&dv_a, P); tm2d_zero(&dh_a, P);
        tm2d_zero(&du_p, P); tm2d_zero(&dv_p, P);
        const tm2d *vars[3] = {&s0, &a0, &b0};
        for (int col = 0; col < 3; col++) {
            tm2d_axpy(&du_b, vars[col], dub_v[col]); tm2d_axpy(&dv_b, vars[col], dvb_v[col]); tm2d_axpy(&dh_b, vars[col], dhb_v[col]);
            tm2d_axpy(&du_a, vars[col], dua_v[col]); tm2d_axpy(&dv_a, vars[col], dva_v[col]); tm2d_axpy(&dh_a, vars[col], dha_v[col]);
            tm2d_axpy(&du_p, vars[col], dup_v[col]); tm2d_axpy(&dv_p, vars[col], dvp_v[col]);
        }
        t2d_tm hb, ha;
        if (!eval_f1_polar_scaled(ctx, c_b, xi_tm, &r2, &inv_r2, &du_b, &dv_b, 1, &hb)) return 0;
        if (!eval_f1_polar_scaled(ctx, c_a, xi_tm, &r2, &inv_r2, &du_a, &dv_a, 1, &ha)) return 0;
        tm2d d2u, d2v, rho2, rho, hbm, ham, p1t;
        tm2d_mul(&du_p, &du_p, &d2u); tm2d_mul(&dv_p, &dv_p, &d2v); tm2d_add(&d2u, &d2v, &rho2); tm2d_sqrt(&rho2, &rho);
        hbm = hb.c[0]; hbm.c[0] = ddiv_sub(hbm.c[0], ctx->f1_c[c_b].h0);
        tm2d_mul(&hbm, &inv_r2, &p1t); tm2d_sub(&p1t, &dh_b, &F0[0]);
        ham = ha.c[0]; ham.c[0] = ddiv_sub(ham.c[0], ctx->f1_c[c_a].h0);
        tm2d_mul(&ham, &inv_r2, &p1t); tm2d_sub(&p1t, &dh_a, &F0[1]);
        F0[2] = rho; F0[2].c[0] = ddiv_sub(F0[2].c[0], ddiv_one());
    }
    double res_ub = 0.0;
    for (int r = 0; r < 3; r++) {
        tm2d_zero(&cf[r], P);
        for (int c = 0; c < 3; c++) tm2d_axpy(&cf[r], &F0[c], C_pre[r][c]);
        res_ub = maxd(res_ub, tm2d_abs_ub(&cf[r]));
    }
    double R_k = ddiv_up_add(ddiv_up_mul(4.0, res_ub), 1e-30);
    tm2d sc = s0, ac = a0, bc = b0;
    int kraw_ok = 0;
    for (int tr_i = 0; tr_i < 4; tr_i++) {
        sc = s0; ac = a0; bc = b0;
        sc.rem = R_k; ac.rem = R_k; bc.rem = R_k;
        tm2d du_b, dv_b, du_a, dv_a, du_p, dv_p;
        tm2d_zero(&du_b, P); tm2d_zero(&dv_b, P);
        tm2d_zero(&du_a, P); tm2d_zero(&dv_a, P);
        tm2d_zero(&du_p, P); tm2d_zero(&dv_p, P);
        const tm2d *vars[3] = {&sc, &ac, &bc};
        for (int col = 0; col < 3; col++) {
            tm2d_axpy(&du_b, vars[col], dub_v[col]); tm2d_axpy(&dv_b, vars[col], dvb_v[col]);
            tm2d_axpy(&du_a, vars[col], dua_v[col]); tm2d_axpy(&dv_a, vars[col], dva_v[col]);
            tm2d_axpy(&du_p, vars[col], dup_v[col]); tm2d_axpy(&dv_p, vars[col], dvp_v[col]);
        }
        t2d_tm hb, ha;
        if (!eval_f1_polar_scaled(ctx, c_b, xi_tm, &r2, &inv_r2, &du_b, &dv_b, 1, &hb)) return 0;
        if (!eval_f1_polar_scaled(ctx, c_a, xi_tm, &r2, &inv_r2, &du_a, &dv_a, 1, &ha)) return 0;
        tm2d d2u, d2v, rho2, rho, inv_rho, cu_r, cv_r;
        tm2d_mul(&du_p, &du_p, &d2u); tm2d_mul(&dv_p, &dv_p, &d2v); tm2d_add(&d2u, &d2v, &rho2);
        tm2d_sqrt(&rho2, &rho); tm2d_inv(&rho, &inv_rho);
        tm2d_mul(&du_p, &inv_rho, &cu_r); tm2d_mul(&dv_p, &inv_rho, &cv_r);

        tm2d J[3][3], g1[3], g2[3], p1t, p2t;
        for (int m = 0; m < 3; m++) {
            tm2d_scale(&hb.c[1], ctx->E1_U[m], &p1t); tm2d_scale(&hb.c[2], ctx->E1_V[m], &p2t);
            tm2d_add(&p1t, &p2t, &g1[m]); g1[m].c[0] = ddiv_sub(g1[m].c[0], ctx->N1_0[m]);
            tm2d_scale(&ha.c[1], ctx->E1_U[m], &p1t); tm2d_scale(&ha.c[2], ctx->E1_V[m], &p2t);
            tm2d_add(&p1t, &p2t, &g2[m]); g2[m].c[0] = ddiv_sub(g2[m].c[0], ctx->N1_0[m]);
        }
        for (int col = 0; col < 3; col++) {
            tm2d_zero(&J[0][col], P); tm2d_zero(&J[1][col], P);
            for (int m = 0; m < 3; m++) {
                tm2d_axpy(&J[0][col], &g1[m], v1[col][m]);
                tm2d_axpy(&J[1][col], &g2[m], v2[col][m]);
            }
            tm2d_scale(&cu_r, dup_v[col], &p1t); tm2d_scale(&cv_r, dvp_v[col], &p2t);
            tm2d_add(&p1t, &p2t, &J[2][col]);
        }
        double M_inf = 0.0;
        for (int r = 0; r < 3; r++) {
            double rs = 0.0;
            for (int c = 0; c < 3; c++) {
                tm2d mrc; tm2d_zero(&mrc, P);
                for (int k = 0; k < 3; k++) tm2d_axpy(&mrc, &J[k][c], ddiv_neg(C_pre[r][k]));
                if (r == c) mrc.c[0] = ddiv_add(mrc.c[0], ddiv_one());
                rs = ddiv_up_add(rs, tm2d_abs_ub(&mrc));
            }
            M_inf = maxd(M_inf, rs);
        }
        if (!(M_inf < 0.85)) return 0;
        double req = ddiv_up_div(res_ub, ddiv_dn_sub(1.0, M_inf));
        if (req <= R_k) {
            sc.rem = req; ac.rem = req; bc.rem = req;
            kraw_ok = 1;
            break;
        }
        R_k = ddiv_up_mul(2.0, req);
    }
    if (!kraw_ok) return 0;

    /* Exact O(1) th_out = atan2(dv_p_hat, du_p_hat) with ZERO u - uc cancellation! */
    tm2d du_p, dv_p, th2;
    tm2d_zero(&du_p, P); tm2d_zero(&dv_p, P);
    const tm2d *vars_f[3] = {&sc, &ac, &bc};
    for (int col = 0; col < 3; col++) {
        tm2d_axpy(&du_p, vars_f[col], dup_v[col]);
        tm2d_axpy(&dv_p, vars_f[col], dvp_v[col]);
    }
    tm2d_atan2(&dv_p, &du_p, &th2);
    tm2d_to_tm1d_xi(&th2, th_out);
    if (t_at_plus1) {
        tm1d sh1d; tm2d_to_tm1d_xi(&sc, &sh1d);
        ddiv s1 = ddiv_mul(tm1d_eval_at(&r_tm, ddiv_one()), tm1d_eval_at(&sh1d, ddiv_one()));
        *t_at_plus1 = near_t1 ? ddiv_sub(ddiv_one(), s1) : s1;
    }
    return 1;
}

typedef struct {
    const g20a2a_ctx_t *ctx;
    int face_id, corner_idx, P, n_rad;
    const double *xi_knots;
    const int *n_th_per_strip;
    const tm1d *th_minus_arr;
    const tm1d *th_plus_arr;
    int tid, n_threads;
    box_accum_t acc;
} polar_job_t;

static void *polar_worker(void *arg) {
    polar_job_t *j = (polar_job_t *)arg;
    box_accum_init(&j->acc);
    int P = j->P;
    const corner_so3_iv_t *cs = (j->face_id == 0) ? &j->ctx->f1_c[j->corner_idx] : &j->ctx->f2_c[j->corner_idx];
    int cell_id = 0;
    for (int ir = 0; ir < j->n_rad; ir++) {
        ddiv xia = ddiv_from_d(j->xi_knots[ir]);
        ddiv xib = ddiv_from_d(j->xi_knots[ir + 1]);
        ddiv xi0 = ddiv_ldexp(ddiv_add(xia, xib), -1);
        ddiv hxi = ddiv_ldexp(ddiv_sub(xib, xia), -1);
        int nth = j->n_th_per_strip[ir];
        for (int it = 0; it < nth; it++, cell_id++) {
            if (cell_id % j->n_threads != j->tid) continue;
            tm2d xi_tm, nxi_tm, r_tm, inv_r_tm, r2_tm, thm2, thp2, dth, th0, hth, eta_tm, th, st, ct, rct, rst, u, v, J;
            tm2d_var_xi(&xi_tm, xi0, hxi, P);
            tm2d_exp(&xi_tm, &r_tm);
            tm2d_neg(&xi_tm, &nxi_tm);
            tm2d_exp(&nxi_tm, &inv_r_tm);
            tm2d_mul(&r_tm, &r_tm, &r2_tm);

            tm1d_to_tm2d_xi(&j->th_minus_arr[ir], &thm2);
            tm1d_to_tm2d_xi(&j->th_plus_arr[ir],  &thp2);
            tm2d_sub(&thp2, &thm2, &dth);

            ddiv sa = ddiv_div(ddiv_from_d((double)it), ddiv_from_d((double)nth));
            ddiv sb = ddiv_div(ddiv_from_d((double)(it + 1)), ddiv_from_d((double)nth));
            ddiv s0 = ddiv_ldexp(ddiv_add(sa, sb), -1);
            ddiv hs = ddiv_ldexp(ddiv_sub(sb, sa), -1);

            tm2d s0_dth, eta_hth;
            tm2d_scale(&dth, s0, &s0_dth);
            tm2d_add(&thm2, &s0_dth, &th0);
            tm2d_scale(&dth, hs, &hth);

            tm2d_var_eta(&eta_tm, ddiv_zero(), ddiv_one(), P);
            tm2d_mul(&hth, &eta_tm, &eta_hth);
            tm2d_add(&th0, &eta_hth, &th);

            tm2d_sincos(&th, &st, &ct);
            tm2d_mul(&r_tm, &ct, &rct); tm2d_mul(&r_tm, &st, &rst);
            u = rct; u.c[0] = ddiv_add(u.c[0], cs->u0);
            v = rst; v.c[0] = ddiv_add(v.c[0], cs->v0);

            /* Exact Jacobian J(xi, eta) = r(xi)^2 * h_xi * h_th(xi)! */
            tm2d_mul(&r2_tm, &hth, &J);
            tm2d_scale(&J, hxi, &J);

            polar_hint_t hint = { j->corner_idx, &xi_tm, &th, &r_tm, &inv_r_tm, &ct, &st };
            certify_one_cell_ex(j->ctx, j->face_id, &u, &v, &J, &hint, &j->acc);
        }
    }
    return NULL;
}

typedef struct {
    const g20a2a_ctx_t *ctx;
    int face_id, corner_idx, P, n_rad;
    const double *xi_knots;
    const double *xi_pairs; /* optional: 2*n_rad doubles [a_0,b_0, a_1,b_1, ...] */
    double max_th_rem;      /* if > 0: require max(thm.rem, thp.rem) <= max_th_rem unless width <= 1e-6 */
    tm1d *thm, *thp;
    int *ok_arr;
    ddiv t_m_out, t_p_out;
    int tid, n_threads;
} polar_bdry_job_t;

static void *polar_bdry_worker(void *arg) {
    polar_bdry_job_t *j = (polar_bdry_job_t *)arg;
    for (int ir = j->tid; ir < j->n_rad; ir += j->n_threads) {
        double a_d = j->xi_pairs ? j->xi_pairs[2 * ir]     : j->xi_knots[ir];
        double b_d = j->xi_pairs ? j->xi_pairs[2 * ir + 1] : j->xi_knots[ir + 1];
        ddiv xia = ddiv_from_d(a_d);
        ddiv xib = ddiv_from_d(b_d);
        ddiv xi0 = ddiv_ldexp(ddiv_add(xia, xib), -1);
        ddiv hxi = ddiv_ldexp(ddiv_sub(xib, xia), -1);
        tm2d xi2, nxi2, r2, inv_r2;
        tm2d_var_xi(&xi2, xi0, hxi, j->P);
        tm2d_exp(&xi2, &r2);
        tm2d_neg(&xi2, &nxi2);
        tm2d_exp(&nxi2, &inv_r2);
        int last = (!j->xi_pairs && ir == j->n_rad - 1);
        tm1d tm_loc, tp_loc;
        int ok0 = solve_corner_edge_theta_1d(j->ctx, j->face_id, j->corner_idx, 0, &xi2, &r2, &inv_r2, &tm_loc, last ? &j->t_m_out : NULL);
        int ok1 = solve_corner_edge_theta_1d(j->ctx, j->face_id, j->corner_idx, 1, &xi2, &r2, &inv_r2, &tp_loc, last ? &j->t_p_out : NULL);
        int tight = 1;
        if (ok0 && ok1 && j->max_th_rem > 0.0 && (b_d - a_d) > 1e-6) {
            if (!(tm_loc.rem <= j->max_th_rem && tp_loc.rem <= j->max_th_rem)) tight = 0;
        }
        if (j->thm) j->thm[ir] = tm_loc;
        if (j->thp) j->thp[ir] = tp_loc;
        if (j->ok_arr) j->ok_arr[ir] = (ok0 && ok1 && tight) ? 1 : 0;
    }
    return NULL;
}

int g20a2a_find_polar_cross_knots(const void *p, int face_id, int corner_idx,
                                  int n_knots, const double *knots_xi, double *out_cross_xi) {
    /* Fast P=0 scalar fixed-point locator for all cross-face e48 ring knots along sides 0 & 1!
     * For each curved e48 side, finds xi_self such that xi_b(xi_self) == k_m or xi_a(xi_self) == k_m. */
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    int n_found = 0;
    ddiv p0[3] = {ddiv_zero(), ctx->bk, ctx->ak};
    ddiv p1[3] = {ctx->si, ctx->si, ctx->si};
    ddiv dch[3] = {ddiv_sub(p1[0], p0[0]), ddiv_sub(p1[1], p0[1]), ddiv_sub(p1[2], p0[2])};
    ddiv ech[3] = {dch[0], dch[1], dch[2]}; ddiv_vec3_unit(ech);
    ddiv tmpv[3] = {ddiv_one(), ddiv_zero(), ddiv_zero()};
    if (ddiv_abs_ub(ech[0]) >= 0.8) { tmpv[0] = ddiv_zero(); tmpv[1] = ddiv_one(); }
    ddiv q1[3], q2[3];
    ddiv_vec3_cross(ech, tmpv, q1); ddiv_vec3_unit(q1);
    ddiv_vec3_cross(ech, q1, q2); ddiv_vec3_unit(q2);

    for (int side = 0; side < 2; side++) {
        int proj_mode = -1, near_t1 = 0;
        if (face_id == 0 && corner_idx == 0 && side == 1)      { proj_mode = 1; near_t1 = 0; }
        else if (face_id == 0 && corner_idx == 1 && side == 0) { proj_mode = 1; near_t1 = 1; }
        else if (face_id == 0 && corner_idx == 1 && side == 1) { proj_mode = 0; near_t1 = 1; }
        else if (face_id == 0 && corner_idx == 2 && side == 0) { proj_mode = 0; near_t1 = 0; }
        else if (face_id == 1 && corner_idx == 1 && side == 0) { proj_mode = 2; near_t1 = 0; }
        else if (face_id == 1 && corner_idx == 2 && side == 1) { proj_mode = 2; near_t1 = 1; }
        if (proj_mode < 0) continue;

        int c_b = near_t1 ? 1 : 2;
        int c_a = near_t1 ? 1 : 0;
        ddiv dv[3];
        for (int m = 0; m < 3; m++) dv[m] = near_t1 ? ddiv_neg(dch[m]) : dch[m];
        ddiv dv_c3[3] = {dv[2], dv[0], dv[1]};
        ddiv q1_c3[3] = {q1[2], q1[0], q1[1]};
        ddiv q2_c3[3] = {q2[2], q2[0], q2[1]};
        const ddiv *v1[3] = {dv, q1, q2};
        const ddiv *v2[3] = {dv_c3, q1_c3, q2_c3};
        ddiv dub_v[3], dvb_v[3], dhb_v[3], dua_v[3], dva_v[3], dha_v[3], du2_v[3], dv2_v[3];
        for (int col = 0; col < 3; col++) {
            dub_v[col] = ddiv_vec3_dot(v1[col], ctx->E1_U); dvb_v[col] = ddiv_vec3_dot(v1[col], ctx->E1_V); dhb_v[col] = ddiv_vec3_dot(v1[col], ctx->N1_0);
            dua_v[col] = ddiv_vec3_dot(v2[col], ctx->E1_U); dva_v[col] = ddiv_vec3_dot(v2[col], ctx->E1_V); dha_v[col] = ddiv_vec3_dot(v2[col], ctx->N1_0);
            du2_v[col] = ddiv_vec3_dot(v1[col], ctx->E2_U); dv2_v[col] = ddiv_vec3_dot(v1[col], ctx->E2_V);
        }
        const ddiv *dup_v = (proj_mode == 0) ? dub_v : ((proj_mode == 1) ? dua_v : du2_v);
        const ddiv *dvp_v = (proj_mode == 0) ? dvb_v : ((proj_mode == 1) ? dva_v : dv2_v);
        double chord_proj_len = sqrt(dup_v[0].hi * dup_v[0].hi + dvp_v[0].hi * dvp_v[0].hi);

        for (int target = 0; target < 2; target++) {
            /* target == 0 checks xi_b (skip if proj_mode == 0); target == 1 checks xi_a (skip if proj_mode == 1) */
            if (target == 0 && proj_mode == 0) continue;
            if (target == 1 && proj_mode == 1) continue;
            for (int ki = 0; ki < n_knots; ki++) {
                double xi_cur = knots_xi[ki];
                int ok_root = 1;
                for (int fp_it = 0; fp_it < 10; fp_it++) {
                    ddiv x0_s = ddiv_from_d(xi_cur);
                    tm2d sc, ac, bc, xic, rc, irc;
                    tm2d_const(&sc, ddiv_from_d(1.0 / chord_proj_len), 0);
                    tm2d_zero(&ac, 0); tm2d_zero(&bc, 0);
                    tm2d_const(&xic, x0_s, 0);
                    tm2d_const(&rc, ddiv_exp(x0_s), 0);
                    tm2d_const(&irc, ddiv_exp(ddiv_neg(x0_s)), 0);
                    double log_rh = 0.0;
                    int conv = 0;
                    for (int it = 0; it < 12; it++) {
                        tm2d du_b, dv_b, dh_b, du_a, dv_a, dh_a, du_p, dv_p;
                        tm2d_zero(&du_b, 0); tm2d_zero(&dv_b, 0); tm2d_zero(&dh_b, 0);
                        tm2d_zero(&du_a, 0); tm2d_zero(&dv_a, 0); tm2d_zero(&dh_a, 0);
                        tm2d_zero(&du_p, 0); tm2d_zero(&dv_p, 0);
                        const tm2d *vars[3] = {&sc, &ac, &bc};
                        for (int col = 0; col < 3; col++) {
                            tm2d_axpy(&du_b, vars[col], dub_v[col]); tm2d_axpy(&dv_b, vars[col], dvb_v[col]); tm2d_axpy(&dh_b, vars[col], dhb_v[col]);
                            tm2d_axpy(&du_a, vars[col], dua_v[col]); tm2d_axpy(&dv_a, vars[col], dva_v[col]); tm2d_axpy(&dh_a, vars[col], dha_v[col]);
                            tm2d_axpy(&du_p, vars[col], dup_v[col]); tm2d_axpy(&dv_p, vars[col], dvp_v[col]);
                        }
                        t2d_tm hb, ha;
                        if (!eval_f1_polar_scaled(ctx, c_b, &xic, &rc, &irc, &du_b, &dv_b, 1, &hb)) { ok_root = 0; break; }
                        if (!eval_f1_polar_scaled(ctx, c_a, &xic, &rc, &irc, &du_a, &dv_a, 1, &ha)) { ok_root = 0; break; }
                        tm2d d2u, d2v, rho2, rho, inv_rho, cu_r, cv_r;
                        tm2d_mul(&du_p, &du_p, &d2u); tm2d_mul(&dv_p, &dv_p, &d2v); tm2d_add(&d2u, &d2v, &rho2);
                        tm2d_sqrt(&rho2, &rho); tm2d_inv(&rho, &inv_rho);
                        tm2d_mul(&du_p, &inv_rho, &cu_r); tm2d_mul(&dv_p, &inv_rho, &cv_r);
                        tm2d F[3], J[3][3], g1[3], g2[3], p1t, p2t, hbm, ham;
                        hbm = hb.c[0]; hbm.c[0] = ddiv_sub(hbm.c[0], ctx->f1_c[c_b].h0);
                        tm2d_mul(&hbm, &irc, &p1t); tm2d_sub(&p1t, &dh_b, &F[0]);
                        ham = ha.c[0]; ham.c[0] = ddiv_sub(ham.c[0], ctx->f1_c[c_a].h0);
                        tm2d_mul(&ham, &irc, &p1t); tm2d_sub(&p1t, &dh_a, &F[1]);
                        F[2] = rho; F[2].c[0] = ddiv_sub(F[2].c[0], ddiv_one());
                        for (int m = 0; m < 3; m++) {
                            tm2d_scale(&hb.c[1], ctx->E1_U[m], &p1t); tm2d_scale(&hb.c[2], ctx->E1_V[m], &p2t);
                            tm2d_add(&p1t, &p2t, &g1[m]); g1[m].c[0] = ddiv_sub(g1[m].c[0], ctx->N1_0[m]);
                            tm2d_scale(&ha.c[1], ctx->E1_U[m], &p1t); tm2d_scale(&ha.c[2], ctx->E1_V[m], &p2t);
                            tm2d_add(&p1t, &p2t, &g2[m]); g2[m].c[0] = ddiv_sub(g2[m].c[0], ctx->N1_0[m]);
                        }
                        for (int col = 0; col < 3; col++) {
                            tm2d_zero(&J[0][col], 0); tm2d_zero(&J[1][col], 0);
                            for (int m = 0; m < 3; m++) {
                                tm2d_axpy(&J[0][col], &g1[m], v1[col][m]);
                                tm2d_axpy(&J[1][col], &g2[m], v2[col][m]);
                            }
                            tm2d_scale(&cu_r, dup_v[col], &p1t); tm2d_scale(&cv_r, dvp_v[col], &p2t);
                            tm2d_add(&p1t, &p2t, &J[2][col]);
                        }
                        ddiv Jmid[3][3], Cmid[3][3];
                        for (int r = 0; r < 3; r++) for (int c = 0; c < 3; c++) Jmid[r][c] = ddiv_make(J[r][c].c[0].hi, J[r][c].c[0].lo, 0.0);
                        if (!ddiv_inv3x3(Jmid, Cmid)) { ok_root = 0; break; }
                        tm2d step[3]; double mc = 0.0;
                        for (int r = 0; r < 3; r++) {
                            tm2d_zero(&step[r], 0);
                            for (int c = 0; c < 3; c++) tm2d_axpy(&step[r], &F[c], Cmid[r][c]);
                            mc = maxd(mc, ddiv_abs_ub(step[r].c[0]));
                        }
                        tm2d sn, an, bn;
                        tm2d_sub(&sc, &step[0], &sn); tm2d_midpoint_poly(&sn, &sc);
                        tm2d_sub(&ac, &step[1], &an); tm2d_midpoint_poly(&an, &ac);
                        tm2d_sub(&bc, &step[2], &bn); tm2d_midpoint_poly(&bn, &bc);
                        if (mc < 1e-18) {
                            const tm2d *du_t = (target == 0) ? &du_b : &du_a;
                            const tm2d *dv_t = (target == 0) ? &dv_b : &dv_a;
                            double ux = du_t->c[0].hi, vx = dv_t->c[0].hi;
                            log_rh = 0.5 * log(ux * ux + vx * vx);
                            conv = 1;
                            break;
                        }
                    }
                    if (!ok_root || !conv) { ok_root = 0; break; }
                    double err = (xi_cur + log_rh) - knots_xi[ki];
                    xi_cur -= err;
                    if (fabs(err) < 1e-14) break;
                }
                if (ok_root) out_cross_xi[n_found++] = xi_cur;
            }
        }
    }
    return n_found;
}

int g20a2a_probe_polar_bdry_pairs(const void *p, int face_id, int corner_idx, int P,
                                  int n_pairs, const double *xi_pairs, double max_th_rem,
                                  int n_threads, int *out_ok) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    if (n_threads < 1) n_threads = 1;
    if (n_threads > n_pairs) n_threads = (n_pairs > 0) ? n_pairs : 1;
    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 16 * 1024 * 1024);
    pthread_t *ths = (pthread_t *)malloc((size_t)n_threads * sizeof(pthread_t));
    polar_bdry_job_t *jobs = (polar_bdry_job_t *)malloc((size_t)n_threads * sizeof(polar_bdry_job_t));
    for (int t = 0; t < n_threads; t++) {
        jobs[t] = (polar_bdry_job_t){ctx, face_id, corner_idx, P, n_pairs, NULL, xi_pairs, max_th_rem,
                                     NULL, NULL, out_ok, ddiv_zero(), ddiv_zero(), t, n_threads};
        pthread_create(&ths[t], &attr, polar_bdry_worker, &jobs[t]);
    }
    pthread_attr_destroy(&attr);
    for (int t = 0; t < n_threads; t++) pthread_join(ths[t], NULL);
    free(ths); free(jobs);
    int n_fail = 0;
    for (int ir = 0; ir < n_pairs; ir++) if (!out_ok[ir]) n_fail++;
    return n_fail;
}

int g20a2a_probe_polar_bdry_strips(const void *p, int face_id, int corner_idx, int P,
                                   int n_rad, const double *xi_knots, int n_threads,
                                   int *out_ok) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    if (n_threads < 1) n_threads = 1;
    if (n_threads > n_rad) n_threads = (n_rad > 0) ? n_rad : 1;
    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 16 * 1024 * 1024);
    pthread_t *ths = (pthread_t *)malloc((size_t)n_threads * sizeof(pthread_t));
    polar_bdry_job_t *jobs = (polar_bdry_job_t *)malloc((size_t)n_threads * sizeof(polar_bdry_job_t));
    for (int t = 0; t < n_threads; t++) {
        jobs[t] = (polar_bdry_job_t){ctx, face_id, corner_idx, P, n_rad, xi_knots, NULL, 1e-20,
                                     NULL, NULL, out_ok, ddiv_zero(), ddiv_zero(), t, n_threads};
        pthread_create(&ths[t], &attr, polar_bdry_worker, &jobs[t]);
    }
    pthread_attr_destroy(&attr);
    for (int t = 0; t < n_threads; t++) pthread_join(ths[t], NULL);
    free(ths); free(jobs);
    int n_fail = 0;
    for (int ir = 0; ir < n_rad; ir++) if (!out_ok[ir]) n_fail++;
    return n_fail;
}

int g20a2a_certify_polar_ring_zone(const void *p, int face_id, int corner_idx, int P,
                                   int n_rad, const double *xi_knots, const int *n_th_per_strip,
                                   int n_threads, double *out_30,
                                   double *out_outer_theta_ddiv6, double *out_outer_t_ddiv6) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    tm1d *thm = (tm1d *)malloc((size_t)n_rad * sizeof(tm1d));
    tm1d *thp = (tm1d *)malloc((size_t)n_rad * sizeof(tm1d));
    int *ok_arr = (int *)calloc((size_t)n_rad, sizeof(int));
    if (n_threads < 1) n_threads = 1;
    int nt_b = (n_threads > n_rad) ? ((n_rad > 0) ? n_rad : 1) : n_threads;

    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 16 * 1024 * 1024);
    pthread_t *ths_b = (pthread_t *)malloc((size_t)nt_b * sizeof(pthread_t));
    polar_bdry_job_t *bjobs = (polar_bdry_job_t *)malloc((size_t)nt_b * sizeof(polar_bdry_job_t));
    for (int t = 0; t < nt_b; t++) {
        bjobs[t] = (polar_bdry_job_t){ctx, face_id, corner_idx, P, n_rad, xi_knots, NULL, 1e-17,
                                      thm, thp, ok_arr, ddiv_zero(), ddiv_zero(), t, nt_b};
        pthread_create(&ths_b[t], &attr, polar_bdry_worker, &bjobs[t]);
    }
    ddiv t_m_out = ddiv_zero(), t_p_out = ddiv_zero();
    for (int t = 0; t < nt_b; t++) {
        pthread_join(ths_b[t], NULL);
        if ((n_rad - 1) % nt_b == t) { t_m_out = bjobs[t].t_m_out; t_p_out = bjobs[t].t_p_out; }
    }
    free(ths_b); free(bjobs);
    int bdry_fail = 0;
    for (int ir = 0; ir < n_rad; ir++) if (!ok_arr[ir]) bdry_fail++;
    free(ok_arr);
    if (bdry_fail > 0) {
        pthread_attr_destroy(&attr);
        free(thm); free(thp);
        return bdry_fail;
    }
    if (out_outer_theta_ddiv6) {
        ddiv tm1 = tm1d_eval_at(&thm[n_rad - 1], ddiv_one());
        ddiv tp1 = tm1d_eval_at(&thp[n_rad - 1], ddiv_one());
        out_outer_theta_ddiv6[0] = tm1.hi; out_outer_theta_ddiv6[1] = tm1.lo; out_outer_theta_ddiv6[2] = tm1.rad;
        out_outer_theta_ddiv6[3] = tp1.hi; out_outer_theta_ddiv6[4] = tp1.lo; out_outer_theta_ddiv6[5] = tp1.rad;
    }
    if (out_outer_t_ddiv6) {
        out_outer_t_ddiv6[0] = t_m_out.hi; out_outer_t_ddiv6[1] = t_m_out.lo; out_outer_t_ddiv6[2] = t_m_out.rad;
        out_outer_t_ddiv6[3] = t_p_out.hi; out_outer_t_ddiv6[4] = t_p_out.lo; out_outer_t_ddiv6[5] = t_p_out.rad;
    }

    pthread_t *ths = (pthread_t *)malloc((size_t)n_threads * sizeof(pthread_t));
    polar_job_t *jobs = (polar_job_t *)malloc((size_t)n_threads * sizeof(polar_job_t));
    for (int t = 0; t < n_threads; t++) {
        jobs[t] = (polar_job_t){ctx, face_id, corner_idx, P, n_rad, xi_knots, n_th_per_strip, thm, thp, t, n_threads, {0}};
        pthread_create(&ths[t], &attr, polar_worker, &jobs[t]);
    }
    pthread_attr_destroy(&attr);
    box_accum_t tot;
    box_accum_init(&tot);
    for (int t = 0; t < n_threads; t++) {
        pthread_join(ths[t], NULL);
        box_accum_merge(&tot, &jobs[t].acc);
    }
    free(ths); free(jobs); free(thm); free(thp);
    box_accum_pack30(&tot, out_30);
    return tot.n_fail;
}

/* ============================================================================
 * 9. Exact 16-Thread 4-Sided Coons Patch Grid Certifier (Zero Remainder Diff!)
 *
 * Covers ALL 6 circular-to-chord collars AND ALL 8 central bulk quads!
 * Each side segment stores 4 packed `tm1d(P)`s: [u, v, du/d(local_coord), dv/d(local_coord)].
 * corners_ddiv24 stores 4 exact ddiv points: P00(u,v), P10(u,v), P01(u,v), P11(u,v) (24 doubles).
 * ============================================================================ */

static void tm1d_to_tm2d_eta(const tm1d *a, tm2d *out) {
    tm2d_zero(out, a->P);
    for (int k = 0; k <= a->P; k++) out->c[tm2d_idx(0, k)] = a->c[k];
    out->rem = a->rem;
}

typedef struct {
    const g20a2a_ctx_t *ctx;
    int face_id, P, Ns, Nt;
    const double *s_knots, *t_knots;       /* Ns+1 and Nt+1 doubles in [0, 1] */
    const double *bot_4tm, *top_4tm;       /* Ns * 4 * (3*(P+1)+1) */
    const double *left_4tm, *right_4tm;    /* Nt * 4 * (3*(P+1)+1) */
    ddiv P00[2], P10[2], P01[2], P11[2];
    int tid, n_threads;
    box_accum_t acc;
} coons_job_t;

static void *coons_worker(void *arg) {
    coons_job_t *j = (coons_job_t *)arg;
    box_accum_init(&j->acc);
    int P = j->P;
    int st1 = 3 * (P + 1) + 1;
    int st4 = 4 * st1;
    int total = j->Ns * j->Nt;

    for (int idx = j->tid; idx < total; idx += j->n_threads) {
        int is = idx % j->Ns;
        int it = idx / j->Ns;

        ddiv sa = ddiv_from_d(j->s_knots[is]), sb = ddiv_from_d(j->s_knots[is + 1]);
        ddiv s0 = ddiv_ldexp(ddiv_add(sa, sb), -1), hs = ddiv_ldexp(ddiv_sub(sb, sa), -1);
        ddiv ta = ddiv_from_d(j->t_knots[it]), tb = ddiv_from_d(j->t_knots[it + 1]);
        ddiv t0 = ddiv_ldexp(ddiv_add(ta, tb), -1), ht = ddiv_ldexp(ddiv_sub(tb, ta), -1);

        tm2d s, oms, t, omt;
        tm2d_var_xi(&s, s0, hs, P);
        tm2d_neg(&s, &oms); oms.c[0] = ddiv_add(oms.c[0], ddiv_one());
        tm2d_var_eta(&t, t0, ht, P);
        tm2d_neg(&t, &omt); omt.c[0] = ddiv_add(omt.c[0], ddiv_one());

        const double *bp = j->bot_4tm   + (size_t)is * st4;
        const double *tp = j->top_4tm   + (size_t)is * st4;
        const double *lp = j->left_4tm  + (size_t)it * st4;
        const double *rp = j->right_4tm + (size_t)it * st4;

        tm2d phi[2], phi_xi[2], phi_eta[2];
        for (int m = 0; m < 2; m++) {
            tm1d b1, bd1, t1, td1, l1, ld1, r1, rd1;
            unpack_tm1d(bp + (m + 0) * st1, P, &b1); unpack_tm1d(bp + (m + 2) * st1, P, &bd1);
            unpack_tm1d(tp + (m + 0) * st1, P, &t1); unpack_tm1d(tp + (m + 2) * st1, P, &td1);
            unpack_tm1d(lp + (m + 0) * st1, P, &l1); unpack_tm1d(lp + (m + 2) * st1, P, &ld1);
            unpack_tm1d(rp + (m + 0) * st1, P, &r1); unpack_tm1d(rp + (m + 2) * st1, P, &rd1);

            tm2d b2, bd2, t2, td2, l2, ld2, r2, rd2;
            tm1d_to_tm2d_xi(&b1, &b2);  tm1d_to_tm2d_xi(&bd1, &bd2);
            tm1d_to_tm2d_xi(&t1, &t2);  tm1d_to_tm2d_xi(&td1, &td2);
            tm1d_to_tm2d_eta(&l1, &l2); tm1d_to_tm2d_eta(&ld1, &ld2);
            tm1d_to_tm2d_eta(&r1, &r2); tm1d_to_tm2d_eta(&rd1, &rd2);

            ddiv p00 = j->P00[m], p10 = j->P10[m], p01 = j->P01[m], p11 = j->P11[m];

            /* Bilinear corner term B(s,t) = (1-t)*((1-s)*p00 + s*p10) + t*((1-s)*p01 + s*p11) */
            tm2d b_bot, b_top, B, p1_t, p2_t, p3_t, p4_t;
            tm2d_scale(&oms, p00, &p1_t); tm2d_scale(&s, p10, &p2_t); tm2d_add(&p1_t, &p2_t, &b_bot);
            tm2d_scale(&oms, p01, &p1_t); tm2d_scale(&s, p11, &p2_t); tm2d_add(&p1_t, &p2_t, &b_top);
            tm2d_mul(&omt, &b_bot, &p1_t); tm2d_mul(&t, &b_top, &p2_t); tm2d_add(&p1_t, &p2_t, &B);

            /* Phi = (1-t)*bot + t*top + (1-s)*left + s*right - B */
            tm2d_mul(&omt, &b2, &p1_t); tm2d_mul(&t, &t2, &p2_t); tm2d_add(&p1_t, &p2_t, &p3_t);
            tm2d_mul(&oms, &l2, &p1_t); tm2d_mul(&s, &r2, &p2_t); tm2d_add(&p1_t, &p2_t, &p4_t);
            tm2d_add(&p3_t, &p4_t, &p1_t);
            tm2d_sub(&p1_t, &B, &phi[m]);

            /* Phi_xi = (1-t)*bot' + t*top' + hs*(right - left) - hs*((1-t)*(p10-p00) + t*(p11-p01)) */
            tm2d_mul(&omt, &bd2, &p1_t); tm2d_mul(&t, &td2, &p2_t); tm2d_add(&p1_t, &p2_t, &p3_t);
            tm2d_sub(&r2, &l2, &p1_t); tm2d_scale(&p1_t, hs, &p2_t); tm2d_add(&p3_t, &p2_t, &p4_t);
            tm2d_scale(&omt, ddiv_sub(p10, p00), &p1_t);
            tm2d_scale(&t,   ddiv_sub(p11, p01), &p2_t);
            tm2d_add(&p1_t, &p2_t, &p3_t); tm2d_scale(&p3_t, hs, &p3_t);
            tm2d_sub(&p4_t, &p3_t, &phi_xi[m]);

            /* Phi_eta = ht*(top - bot) + (1-s)*left' + s*right' - ht*((1-s)*(p01-p00) + s*(p11-p10)) */
            tm2d_sub(&t2, &b2, &p1_t); tm2d_scale(&p1_t, ht, &p3_t);
            tm2d_mul(&oms, &ld2, &p1_t); tm2d_mul(&s, &rd2, &p2_t); tm2d_add(&p1_t, &p2_t, &p4_t);
            tm2d_add(&p3_t, &p4_t, &p4_t);
            tm2d_scale(&oms, ddiv_sub(p01, p00), &p1_t);
            tm2d_scale(&s,   ddiv_sub(p11, p10), &p2_t);
            tm2d_add(&p1_t, &p2_t, &p3_t); tm2d_scale(&p3_t, ht, &p3_t);
            tm2d_sub(&p4_t, &p3_t, &phi_eta[m]);
        }

        tm2d p1_t, p2_t, J;
        tm2d_mul(&phi_xi[0], &phi_eta[1], &p1_t);
        tm2d_mul(&phi_eta[0], &phi_xi[1], &p2_t);
        tm2d_sub(&p1_t, &p2_t, &J);

        certify_one_cell(j->ctx, j->face_id, &phi[0], &phi[1], &J, &j->acc);
    }
    return NULL;
}

int g20a2a_certify_coons_grid(const void *p, int face_id, int P, int Ns, int Nt,
                              const double *s_knots, const double *t_knots,
                              const double *bot_4tm, const double *top_4tm,
                              const double *left_4tm, const double *right_4tm,
                              const double *corners_ddiv24, int n_threads,
                              double *out_30) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    int total = Ns * Nt;
    if (n_threads < 1) n_threads = 1;
    if (n_threads > total) n_threads = (total > 0) ? total : 1;

    ddiv P00[2], P10[2], P01[2], P11[2];
    for (int m = 0; m < 2; m++) {
        P00[m] = ddiv_make(corners_ddiv24[0  + 3*m], corners_ddiv24[1  + 3*m], corners_ddiv24[2  + 3*m]);
        P10[m] = ddiv_make(corners_ddiv24[6  + 3*m], corners_ddiv24[7  + 3*m], corners_ddiv24[8  + 3*m]);
        P01[m] = ddiv_make(corners_ddiv24[12 + 3*m], corners_ddiv24[13 + 3*m], corners_ddiv24[14 + 3*m]);
        P11[m] = ddiv_make(corners_ddiv24[18 + 3*m], corners_ddiv24[19 + 3*m], corners_ddiv24[20 + 3*m]);
    }

    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 16 * 1024 * 1024);
    pthread_t *ths = (pthread_t *)malloc((size_t)n_threads * sizeof(pthread_t));
    coons_job_t *jobs = (coons_job_t *)malloc((size_t)n_threads * sizeof(coons_job_t));
    for (int t = 0; t < n_threads; t++) {
        memset(&jobs[t], 0, sizeof(coons_job_t));
        jobs[t].ctx = ctx; jobs[t].face_id = face_id; jobs[t].P = P;
        jobs[t].Ns = Ns; jobs[t].Nt = Nt;
        jobs[t].s_knots = s_knots; jobs[t].t_knots = t_knots;
        jobs[t].bot_4tm = bot_4tm; jobs[t].top_4tm = top_4tm;
        jobs[t].left_4tm = left_4tm; jobs[t].right_4tm = right_4tm;
        for (int m = 0; m < 2; m++) {
            jobs[t].P00[m] = P00[m]; jobs[t].P10[m] = P10[m];
            jobs[t].P01[m] = P01[m]; jobs[t].P11[m] = P11[m];
        }
        jobs[t].tid = t; jobs[t].n_threads = n_threads;
        pthread_create(&ths[t], &attr, coons_worker, &jobs[t]);
    }
    pthread_attr_destroy(&attr);
    box_accum_t tot;
    box_accum_init(&tot);
    for (int t = 0; t < n_threads; t++) {
        pthread_join(ths[t], NULL);
        box_accum_merge(&tot, &jobs[t].acc);
    }
    free(ths); free(jobs);
    box_accum_pack30(&tot, out_30);
    return tot.n_fail;
}

/* Helper: generate exact packed 4-tm1d circular arc segments on r = r_arc, theta in [th_a, th_b]
 * subdivided at s_knots[0..Ns] (each segment returns u, v, du/dxi, dv/dxi in 106-bit tm1d)! */
void g20a2a_build_arc_side_4tm(int P, int Ns, const double *s_knots,
                               const double *uc_ddiv3, const double *vc_ddiv3, const double *r_ddiv3,
                               const double *tha_ddiv3, const double *thb_ddiv3,
                               double *out_4tm) {
    ddiv uc  = ddiv_make(uc_ddiv3[0],  uc_ddiv3[1],  uc_ddiv3[2]);
    ddiv vc  = ddiv_make(vc_ddiv3[0],  vc_ddiv3[1],  vc_ddiv3[2]);
    ddiv r   = ddiv_make(r_ddiv3[0],   r_ddiv3[1],   r_ddiv3[2]);
    ddiv tha = ddiv_make(tha_ddiv3[0], tha_ddiv3[1], tha_ddiv3[2]);
    ddiv thb = ddiv_make(thb_ddiv3[0], thb_ddiv3[1], thb_ddiv3[2]);
    ddiv dth = ddiv_sub(thb, tha);
    int st1 = 3 * (P + 1) + 1;
    int st4 = 4 * st1;
    for (int is = 0; is < Ns; is++) {
        ddiv sa = ddiv_from_d(s_knots[is]), sb = ddiv_from_d(s_knots[is + 1]);
        ddiv s0 = ddiv_ldexp(ddiv_add(sa, sb), -1), hs = ddiv_ldexp(ddiv_sub(sb, sa), -1);
        ddiv th0 = ddiv_add(tha, ddiv_mul(s0, dth));
        ddiv hth = ddiv_mul(hs, dth);
        tm2d th2, st2, ct2, u2, v2, du2, dv2;
        tm2d_var_xi(&th2, th0, hth, P);
        tm2d_sincos(&th2, &st2, &ct2);
        tm2d_scale(&ct2, r, &u2); u2.c[0] = ddiv_add(u2.c[0], uc);
        tm2d_scale(&st2, r, &v2); v2.c[0] = ddiv_add(v2.c[0], vc);
        ddiv rh = ddiv_mul(r, hth);
        tm2d_scale(&st2, ddiv_neg(rh), &du2);
        tm2d_scale(&ct2, rh, &dv2);
        tm1d u1, v1, du1, dv1;
        tm2d_to_tm1d_xi(&u2, &u1);   tm2d_to_tm1d_xi(&v2, &v1);
        tm2d_to_tm1d_xi(&du2, &du1); tm2d_to_tm1d_xi(&dv2, &dv1);
        double *dst = out_4tm + (size_t)is * st4;
        pack_tm1d(&u1,  dst + 0 * st1);
        pack_tm1d(&v1,  dst + 1 * st1);
        pack_tm1d(&du1, dst + 2 * st1);
        pack_tm1d(&dv1, dst + 3 * st1);
    }
}

/* Helper: generate exact packed 4-tm1d straight segment from P_a to P_b subdivided at s_knots[0..Ns]! */
void g20a2a_build_line_side_4tm(int P, int Ns, const double *s_knots,
                                const double *pa_ddiv6, const double *pb_ddiv6,
                                double *out_4tm) {
    ddiv ua = ddiv_make(pa_ddiv6[0], pa_ddiv6[1], pa_ddiv6[2]);
    ddiv va = ddiv_make(pa_ddiv6[3], pa_ddiv6[4], pa_ddiv6[5]);
    ddiv ub = ddiv_make(pb_ddiv6[0], pb_ddiv6[1], pb_ddiv6[2]);
    ddiv vb = ddiv_make(pb_ddiv6[3], pb_ddiv6[4], pb_ddiv6[5]);
    ddiv du = ddiv_sub(ub, ua), dv = ddiv_sub(vb, va);
    int st1 = 3 * (P + 1) + 1;
    int st4 = 4 * st1;
    for (int is = 0; is < Ns; is++) {
        ddiv sa = ddiv_from_d(s_knots[is]), sb = ddiv_from_d(s_knots[is + 1]);
        ddiv s0 = ddiv_ldexp(ddiv_add(sa, sb), -1), hs = ddiv_ldexp(ddiv_sub(sb, sa), -1);
        tm1d u1, v1, du1, dv1;
        tm1d_var(&u1, ddiv_add(ua, ddiv_mul(s0, du)), ddiv_mul(hs, du), P);
        tm1d_var(&v1, ddiv_add(va, ddiv_mul(s0, dv)), ddiv_mul(hs, dv), P);
        tm1d_const(&du1, ddiv_mul(hs, du), P);
        tm1d_const(&dv1, ddiv_mul(hs, dv), P);
        double *dst = out_4tm + (size_t)is * st4;
        pack_tm1d(&u1,  dst + 0 * st1);
        pack_tm1d(&v1,  dst + 1 * st1);
        pack_tm1d(&du1, dst + 2 * st1);
        pack_tm1d(&dv1, dst + 3 * st1);
    }
}

/* Helper: query exact 106-bit corner coordinates (u0, v0, h0) stored in ctx! */
void g20a2a_get_corner_uv(const void *p, int face_id, int corner_idx, double *out_uv_ddiv6) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    const corner_so3_iv_t *cs = (face_id == 0) ? &ctx->f1_c[corner_idx] : &ctx->f2_c[corner_idx];
    out_uv_ddiv6[0] = cs->u0.hi; out_uv_ddiv6[1] = cs->u0.lo; out_uv_ddiv6[2] = cs->u0.rad;
    out_uv_ddiv6[3] = cs->v0.hi; out_uv_ddiv6[4] = cs->v0.lo; out_uv_ddiv6[5] = cs->v0.rad;
}
