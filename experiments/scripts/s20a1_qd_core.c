/*
 * s20a1_qd_core.c — 64-Digit Quad-Double Core Engine for Spec S20 Gate 20A-1
 *
 * Implements:
 *   1. Automated arbitrary-order 64-digit local K4 corner series (24k, 16i, 6d)
 *      via k4_series_qd.h (with exact symmetry-invariant homogeneous Mellin modes).
 *   2. Exact implicit SO(3) tangent-cone reparameterization S_c(u, v) in Taylor2D(K)
 *      (K = 2 for collocation, K = 4 for H^2_{0.75}(cyl) norm, K = 7 for Hermite locking).
 *   3. Fast lookup-table evaluation of LogThetaPowerSeries in Taylor2D(K).
 *   4. Multi-threaded (16 pthreads) evaluation of all collocation residuals, exact
 *      analytic IFT bulk Jacobian, 26-column parallel corner-jet FD Jacobian, and
 *      64-digit Householder QR least-squares step.
 *   5. Exact 64-digit Taylor2D(4) evaluation of H^2_{0.75}(cyl) interior & boundary
 *      residual norms, S_cell, Delta_p, and V(Z12).
 *
 * Compile:
 *   clang -O3 -ffp-contract=off -march=native -shared -fPIC \
 *         experiments/scripts/s20a1_qd_core.c -lpthread -lm \
 *         -o experiments/scripts/libs20a1_qd.so
 */
#include "k4_series_qd.h"
#include <stdio.h>

/* ============================================================================
 * Fast Lookup-Table Evaluator for ltps_t at a point (x0, y0) in Taylor2D(K)
 * ============================================================================ */
#define LUT_MIN_A (-10)
#define LUT_MAX_A 16
#define LUT_NA (LUT_MAX_A - LUT_MIN_A + 1)
#define LUT_MIN_B (-6)
#define LUT_MAX_B 16
#define LUT_NB (LUT_MAX_B - LUT_MIN_B + 1)
#define LUT_MAX_P 6
#define LUT_MAX_Q 6
#define LUT_MIN_MA (-16)
#define LUT_MAX_MA 16
#define LUT_NMA (LUT_MAX_MA - LUT_MIN_MA + 1)
#define LUT_MIN_MB (-16)
#define LUT_MAX_MB 16
#define LUT_NMB (LUT_MAX_MB - LUT_MIN_MB + 1)

/* Ultra-fast double-precision (w, wx, wy) evaluator to warm-start scalar Newton to 1e-15! */
static void eval_ltps_double_val_grad(const k4_geom_t *g, const ltps_t *s, double x, double y,
                                      double *w_out, double *wx_out, double *wy_out) {
    double r = hypot(x, y);
    if (r < 1e-300) { *w_out = *wx_out = *wy_out = 0.0; return; }
    double inv_r = 1.0 / r;
    double ct = x * inv_r, st = y * inv_r;
    double th = atan2(y, x);
    double lr = log(r);
    double r_nu2 = pow(r, g->nu2_f);
    double inv_r_nu2 = 1.0 / r_nu2;

    double ra[LUT_NA], rb[LUT_NB], lp[LUT_MAX_P + 1], tq[LUT_MAX_Q + 1];
    double cma[LUT_NMA], sma[LUT_NMA], cmb[LUT_NMB], smb[LUT_NMB];
    int za = -LUT_MIN_A, zb = -LUT_MIN_B, zma = -LUT_MIN_MA, zmb = -LUT_MIN_MB;

    ra[za] = 1.0;
    for (int a = 1; a <= LUT_MAX_A; a++) ra[za + a] = ra[za + a - 1] * r;
    for (int a = -1; a >= LUT_MIN_A; a--) ra[za + a] = ra[za + a + 1] * inv_r;

    rb[zb] = 1.0;
    for (int b = 1; b <= LUT_MAX_B; b++) rb[zb + b] = rb[zb + b - 1] * r_nu2;
    for (int b = -1; b >= LUT_MIN_B; b--) rb[zb + b] = rb[zb + b + 1] * inv_r_nu2;

    lp[0] = 1.0; for (int p = 1; p <= LUT_MAX_P; p++) lp[p] = lp[p - 1] * lr;
    tq[0] = 1.0; for (int q = 1; q <= LUT_MAX_Q; q++) tq[q] = tq[q - 1] * th;

    cma[zma] = 1.0; sma[zma] = 0.0;
    for (int a = 1; a <= LUT_MAX_MA; a++) {
        cma[zma + a] = cma[zma + a - 1] * ct - sma[zma + a - 1] * st;
        sma[zma + a] = sma[zma + a - 1] * ct + cma[zma + a - 1] * st;
        cma[zma - a] = cma[zma + a];
        sma[zma - a] = -sma[zma + a];
    }
    double sn2 = sin(g->nu2_f * th), cn2 = cos(g->nu2_f * th);
    cmb[zmb] = 1.0; smb[zmb] = 0.0;
    for (int b = 1; b <= LUT_MAX_MB; b++) {
        cmb[zmb + b] = cmb[zmb + b - 1] * cn2 - smb[zmb + b - 1] * sn2;
        smb[zmb + b] = smb[zmb + b - 1] * cn2 + cmb[zmb + b - 1] * sn2;
        cmb[zmb - b] = cmb[zmb + b];
        smb[zmb - b] = -smb[zmb + b];
    }

    double w = 0.0, wr = 0.0, wt = 0.0;
    for (int i = 0; i < s->n; i++) {
        const ltps_term_t *tm = &s->t[i];
        double c = tm->val.x[0];
        if (c == 0.0) continue;
        double nu_v = (double)tm->na + (double)tm->nb * g->nu2_f;
        double rn = (tm->na >= LUT_MIN_A && tm->na <= LUT_MAX_A && tm->nb >= LUT_MIN_B && tm->nb <= LUT_MAX_B)
                  ? (ra[za + tm->na] * rb[zb + tm->nb]) : pow(r, nu_v);
        double lp0 = lp[tm->p], lp1 = (tm->p > 0) ? lp[tm->p - 1] : 0.0;
        double R0 = rn * lp0;
        double R1 = (rn * inv_r) * (nu_v * lp0 + (double)tm->p * lp1);

        double mv = (double)tm->ma + (double)tm->mb * g->nu2_f;
        double cm, sm;
        if (tm->ma >= LUT_MIN_MA && tm->ma <= LUT_MAX_MA && tm->mb >= LUT_MIN_MB && tm->mb <= LUT_MAX_MB) {
            double ca = cma[zma + tm->ma], sa = sma[zma + tm->ma];
            double cb = cmb[zmb + tm->mb], sb = smb[zmb + tm->mb];
            cm = ca * cb - sa * sb;
            sm = sa * cb + ca * sb;
        } else {
            cm = cos(mv * th); sm = sin(mv * th);
        }
        double tr0 = (tm->kind == 0) ? cm : sm;
        double tr1 = (tm->kind == 0) ? (-mv * sm) : (mv * cm);
        double tq0 = tq[tm->q], tq1 = (tm->q > 0) ? tq[tm->q - 1] : 0.0;
        double T0 = tq0 * tr0;
        double T1 = (double)tm->q * tq1 * tr0 + tq0 * tr1;

        w += c * R0 * T0;
        wr += c * R1 * T0;
        wt += c * R0 * T1;
    }
    *w_out = w;
    double wt_r = wt * inv_r;
    *wx_out = ct * wr - st * wt_r;
    *wy_out = st * wr + ct * wt_r;
}

/* Evaluate scalar (w, wx, wy) AND optionally exact 2nd derivs (wxx/2, wxy, wyy/2) in 64-digit qd! */
static void eval_ltps_scalar_k2(const k4_geom_t *g, const ltps_t *s, qd x, qd y, int need_k2,
                                qd *w_out, qd *wx_out, qd *wy_out,
                                qd *c20_out, qd *c11_out, qd *c02_out) {
    qd r2 = qd_add(qd_sqr(x), qd_sqr(y));
    qd r = qd_sqrt(r2);
    qd inv_r = qd_inv(r);
    qd ct = qd_mul(x, inv_r), st = qd_mul(y, inv_r);
    qd th = qd_atan2(y, x);
    qd lr = qd_log(r);
    qd r_nu2 = qd_pow(r, g->nu2);
    qd inv_r_nu2 = qd_inv(r_nu2);

    qd ra[LUT_NA], rb[LUT_NB], lp[LUT_MAX_P + 1], tq[LUT_MAX_Q + 1];
    qd cma[LUT_NMA], sma[LUT_NMA], cmb[LUT_NMB], smb[LUT_NMB];
    int za = -LUT_MIN_A, zb = -LUT_MIN_B, zma = -LUT_MIN_MA, zmb = -LUT_MIN_MB;

    ra[za] = qd_one();
    for (int a = 1; a <= LUT_MAX_A; a++) ra[za + a] = qd_mul(ra[za + a - 1], r);
    for (int a = -1; a >= LUT_MIN_A; a--) ra[za + a] = qd_mul(ra[za + a + 1], inv_r);

    rb[zb] = qd_one();
    for (int b = 1; b <= LUT_MAX_B; b++) rb[zb + b] = qd_mul(rb[zb + b - 1], r_nu2);
    for (int b = -1; b >= LUT_MIN_B; b--) rb[zb + b] = qd_mul(rb[zb + b + 1], inv_r_nu2);

    lp[0] = qd_one();
    for (int p = 1; p <= LUT_MAX_P; p++) lp[p] = qd_mul(lp[p - 1], lr);
    tq[0] = qd_one();
    for (int q = 1; q <= LUT_MAX_Q; q++) tq[q] = qd_mul(tq[q - 1], th);

    cma[zma] = qd_one(); sma[zma] = qd_zero();
    for (int a = 1; a <= LUT_MAX_MA; a++) {
        cma[zma + a] = qd_sub(qd_mul(cma[zma + a - 1], ct), qd_mul(sma[zma + a - 1], st));
        sma[zma + a] = qd_add(qd_mul(sma[zma + a - 1], ct), qd_mul(cma[zma + a - 1], st));
        cma[zma - a] = cma[zma + a];
        sma[zma - a] = qd_neg(sma[zma + a]);
    }
    qd sn2, cn2;
    qd_sincos(qd_mul(g->nu2, th), &sn2, &cn2);
    cmb[zmb] = qd_one(); smb[zmb] = qd_zero();
    for (int b = 1; b <= LUT_MAX_MB; b++) {
        cmb[zmb + b] = qd_sub(qd_mul(cmb[zmb + b - 1], cn2), qd_mul(smb[zmb + b - 1], sn2));
        smb[zmb + b] = qd_add(qd_mul(smb[zmb + b - 1], cn2), qd_mul(cmb[zmb + b - 1], sn2));
        cmb[zmb - b] = cmb[zmb + b];
        smb[zmb - b] = qd_neg(smb[zmb + b]);
    }

    qd inv_r2 = qd_sqr(inv_r);
    qd w = qd_zero(), wr = qd_zero(), wt = qd_zero();
    qd wrr = qd_zero(), wrt = qd_zero(), wtt = qd_zero();
    for (int i = 0; i < s->n; i++) {
        const ltps_term_t *tm = &s->t[i];
        qd rn;
        if (tm->na >= LUT_MIN_A && tm->na <= LUT_MAX_A && tm->nb >= LUT_MIN_B && tm->nb <= LUT_MAX_B)
            rn = (tm->nb == 0) ? ra[za + tm->na] : ((tm->na == 0) ? rb[zb + tm->nb] : qd_mul(ra[za + tm->na], rb[zb + tm->nb]));
        else
            rn = qd_pow(r, ab_qd(g, tm->na, tm->nb));

        qd nu_v = ab_qd(g, tm->na, tm->nb);
        qd lp0 = lp[tm->p];
        qd lp1 = (tm->p > 0) ? lp[tm->p - 1] : qd_zero();
        qd R0 = (tm->p == 0) ? rn : qd_mul(rn, lp0);
        qd rn_ir = qd_mul(rn, inv_r);
        qd R1 = (tm->p == 0) ? qd_mul(rn_ir, nu_v)
                             : qd_mul(rn_ir, qd_add(qd_mul(nu_v, lp0), qd_mul_d(lp1, (double)tm->p)));

        qd cm, sm;
        if (tm->ma == 0 && tm->mb == 0) {
            cm = qd_one(); sm = qd_zero();
        } else if (tm->ma >= LUT_MIN_MA && tm->ma <= LUT_MAX_MA && tm->mb >= LUT_MIN_MB && tm->mb <= LUT_MAX_MB) {
            if (tm->mb == 0) { cm = cma[zma + tm->ma]; sm = sma[zma + tm->ma]; }
            else if (tm->ma == 0) { cm = cmb[zmb + tm->mb]; sm = smb[zmb + tm->mb]; }
            else {
                qd ca = cma[zma + tm->ma], sa = sma[zma + tm->ma];
                qd cb = cmb[zmb + tm->mb], sb = smb[zmb + tm->mb];
                cm = qd_sub(qd_mul(ca, cb), qd_mul(sa, sb));
                sm = qd_add(qd_mul(sa, cb), qd_mul(ca, sb));
            }
        } else {
            qd_sincos(qd_mul(ab_qd(g, tm->ma, tm->mb), th), &sm, &cm);
        }
        qd mv = ab_qd(g, tm->ma, tm->mb);
        qd tr0 = (tm->kind == 0) ? cm : sm;
        qd tr1 = (tm->kind == 0) ? qd_neg(qd_mul(mv, sm)) : qd_mul(mv, cm);
        qd tq0 = tq[tm->q];
        qd tq1 = (tm->q > 0) ? tq[tm->q - 1] : qd_zero();
        qd T0 = (tm->q == 0) ? tr0 : qd_mul(tq0, tr0);
        qd T1 = (tm->q == 0) ? tr1 : qd_add(qd_mul(qd_mul_d(tq1, (double)tm->q), tr0), qd_mul(tq0, tr1));

        qd c = tm->val;
        qd cT0 = qd_mul(c, T0), cT1 = qd_mul(c, T1);
        w = qd_add(w, qd_mul(cT0, R0));
        wr = qd_add(wr, qd_mul(cT0, R1));
        wt = qd_add(wt, qd_mul(cT1, R0));

        if (need_k2) {
            /* R2 = d^2/dr^2 (r^nu (ln r)^p) = r^{nu-2} * [nu(nu-1) lp0 + p(2*nu-1) lp1 + p(p-1) lp2] */
            qd num1 = qd_sub(nu_v, qd_one());
            qd rn_ir2 = qd_mul(rn, inv_r2);
            qd R2;
            if (tm->p == 0) {
                R2 = qd_mul(rn_ir2, qd_mul(nu_v, num1));
            } else {
                qd lp2 = (tm->p > 1) ? lp[tm->p - 2] : qd_zero();
                qd term_p = qd_mul(qd_mul(nu_v, num1), lp0);
                term_p = qd_add(term_p, qd_mul(qd_mul_d(qd_sub(qd_ldexp(nu_v, 1), qd_one()), (double)tm->p), lp1));
                if (tm->p > 1) term_p = qd_add(term_p, qd_mul_d(lp2, (double)(tm->p * (tm->p - 1))));
                R2 = qd_mul(rn_ir2, term_p);
            }
            /* T2 = d^2/dth^2 (th^q tr0) = -mv^2 * T0 + 2*q*th^{q-1}*tr1 + q(q-1)*th^{q-2}*tr0 */
            qd T2 = qd_neg(qd_mul(qd_sqr(mv), T0));
            if (tm->q > 0) {
                T2 = qd_add(T2, qd_mul(qd_mul_d(tq1, (double)(2 * tm->q)), tr1));
                if (tm->q > 1) T2 = qd_add(T2, qd_mul(qd_mul_d(tq[tm->q - 2], (double)(tm->q * (tm->q - 1))), tr0));
            }
            wrr = qd_add(wrr, qd_mul(cT0, R2));
            wrt = qd_add(wrt, qd_mul(cT1, R1));
            wtt = qd_add(wtt, qd_mul(qd_mul(c, T2), R0));
        }
    }
    *w_out = w;
    qd wt_r = qd_mul(wt, inv_r);
    *wx_out = qd_sub(qd_mul(ct, wr), qd_mul(st, wt_r));
    *wy_out = qd_add(qd_mul(st, wr), qd_mul(ct, wt_r));
    if (need_k2) {
        /* Exact polar -> Cartesian Hessian:
             A = wr / r + wtt / r^2
             B = wrt / r - wt / r^2
             wxx = c^2 wrr + s^2 A - 2 c s B
             wyy = s^2 wrr + c^2 A + 2 c s B
             wxy = c s (wrr - A) + (c^2 - s^2) B */
        qd c2 = qd_sqr(ct), s2 = qd_sqr(st), cs = qd_mul(ct, st);
        qd A = qd_add(qd_mul(wr, inv_r), qd_mul(wtt, inv_r2));
        qd B = qd_sub(qd_mul(wrt, inv_r), qd_mul(wt, inv_r2));
        qd two_cs_B = qd_ldexp(qd_mul(cs, B), 1);
        qd wxx = qd_sub(qd_add(qd_mul(c2, wrr), qd_mul(s2, A)), two_cs_B);
        qd wyy = qd_add(qd_add(qd_mul(s2, wrr), qd_mul(c2, A)), two_cs_B);
        qd wxy = qd_add(qd_mul(cs, qd_sub(wrr, A)), qd_mul(qd_sub(c2, s2), B));
        *c20_out = qd_ldexp(wxx, -1);
        *c11_out = wxy;
        *c02_out = qd_ldexp(wyy, -1);
    }
}

static void eval_ltps_scalar_val_grad(const k4_geom_t *g, const ltps_t *s, qd x, qd y,
                                      qd *w_out, qd *wx_out, qd *wy_out) {
    eval_ltps_scalar_k2(g, s, x, y, 0, w_out, wx_out, wy_out, NULL, NULL, NULL);
}

/* Fast Taylor2D(K) evaluator of ltps_t centered at (x0, y0) wrt (dx, dy)! */
static void eval_ltps_t2d(const k4_geom_t *g, const ltps_t *s, qd x0, qd y0, int K, t2d *W_out) {
    if (K <= 2) {
        t2d_zero(W_out, K);
        qd w, wx, wy, c20 = qd_zero(), c11 = qd_zero(), c02 = qd_zero();
        eval_ltps_scalar_k2(g, s, x0, y0, (K == 2), &w, &wx, &wy, &c20, &c11, &c02);
        W_out->c[0] = w;
        if (K >= 1) { W_out->c[1] = wx; W_out->c[2] = wy; }
        if (K >= 2) { W_out->c[3] = c20; W_out->c[4] = c11; W_out->c[5] = c02; }
        return;
    }

    t2d tx, ty, tx2, ty2, tr2, tr, tinv_r, tlr, tth, tr_nu2, tinv_r_nu2;
    t2d_zero(&tx, K); tx.c[t2d_idx(0, 0)] = x0; if (K >= 1) tx.c[t2d_idx(1, 0)] = qd_one();
    t2d_zero(&ty, K); ty.c[t2d_idx(0, 0)] = y0; if (K >= 1) ty.c[t2d_idx(0, 1)] = qd_one();
    t2d_mul(&tx, &tx, &tx2, K);
    t2d_mul(&ty, &ty, &ty2, K);
    t2d_add(&tx2, &ty2, &tr2, K);
    t2d_sqrt(&tr2, &tr, K);
    t2d_inv(&tr, &tinv_r, K);
    t2d_log(&tr, &tlr, K);
    t2d_atan2(&ty, &tx, &tth, K);
    t2d_pow_const(&tr, g->nu2, &tr_nu2, K);
    t2d_inv(&tr_nu2, &tinv_r_nu2, K);

    t2d ra[LUT_NA], rb[LUT_NB], lp[LUT_MAX_P + 1], tq[LUT_MAX_Q + 1];
    t2d cma[LUT_NMA], sma[LUT_NMA], cmb[LUT_NMB], smb[LUT_NMB];
    int za = -LUT_MIN_A, zb = -LUT_MIN_B, zma = -LUT_MIN_MA, zmb = -LUT_MIN_MB;

    t2d_const(&ra[za], qd_one(), K);
    for (int a = 1; a <= LUT_MAX_A; a++) t2d_mul(&ra[za + a - 1], &tr, &ra[za + a], K);
    for (int a = -1; a >= LUT_MIN_A; a--) t2d_mul(&ra[za + a + 1], &tinv_r, &ra[za + a], K);

    t2d_const(&rb[zb], qd_one(), K);
    for (int b = 1; b <= LUT_MAX_B; b++) t2d_mul(&rb[zb + b - 1], &tr_nu2, &rb[zb + b], K);
    for (int b = -1; b >= LUT_MIN_B; b--) t2d_mul(&rb[zb + b + 1], &tinv_r_nu2, &rb[zb + b], K);

    t2d_const(&lp[0], qd_one(), K);
    for (int p = 1; p <= LUT_MAX_P; p++) t2d_mul(&lp[p - 1], &tlr, &lp[p], K);
    t2d_const(&tq[0], qd_one(), K);
    for (int q = 1; q <= LUT_MAX_Q; q++) t2d_mul(&tq[q - 1], &tth, &tq[q], K);

    t2d ct, st;
    t2d_mul(&tx, &tinv_r, &ct, K);
    t2d_mul(&ty, &tinv_r, &st, K);
    t2d_const(&cma[zma], qd_one(), K); t2d_zero(&sma[zma], K);
    for (int a = 1; a <= LUT_MAX_MA; a++) {
        t2d p1, p2;
        t2d_mul(&cma[zma + a - 1], &ct, &p1, K); t2d_mul(&sma[zma + a - 1], &st, &p2, K);
        t2d_sub(&p1, &p2, &cma[zma + a], K);
        t2d_mul(&sma[zma + a - 1], &ct, &p1, K); t2d_mul(&cma[zma + a - 1], &st, &p2, K);
        t2d_add(&p1, &p2, &sma[zma + a], K);
        cma[zma - a] = cma[zma + a];
        t2d_scale(&sma[zma + a], qd_from_d(-1.0), &sma[zma - a], K);
    }
    t2d n2th, sn2, cn2;
    t2d_scale(&tth, g->nu2, &n2th, K);
    t2d_sincos(&n2th, &sn2, &cn2, K);
    t2d_const(&cmb[zmb], qd_one(), K); t2d_zero(&smb[zmb], K);
    for (int b = 1; b <= LUT_MAX_MB; b++) {
        t2d p1, p2;
        t2d_mul(&cmb[zmb + b - 1], &cn2, &p1, K); t2d_mul(&smb[zmb + b - 1], &sn2, &p2, K);
        t2d_sub(&p1, &p2, &cmb[zmb + b], K);
        t2d_mul(&smb[zmb + b - 1], &cn2, &p1, K); t2d_mul(&cmb[zmb + b - 1], &sn2, &p2, K);
        t2d_add(&p1, &p2, &smb[zmb + b], K);
        cmb[zmb - b] = cmb[zmb + b];
        t2d_scale(&smb[zmb + b], qd_from_d(-1.0), &smb[zmb - b], K);
    }

    t2d_zero(W_out, K);
    for (int i = 0; i < s->n; i++) {
        const ltps_term_t *tm = &s->t[i];
        t2d rn, tr0, term;
        if (tm->na >= LUT_MIN_A && tm->na <= LUT_MAX_A && tm->nb >= LUT_MIN_B && tm->nb <= LUT_MAX_B) {
            if (tm->nb == 0) rn = ra[za + tm->na];
            else if (tm->na == 0) rn = rb[zb + tm->nb];
            else t2d_mul(&ra[za + tm->na], &rb[zb + tm->nb], &rn, K);
        } else {
            t2d_pow_const(&tr, ab_qd(g, tm->na, tm->nb), &rn, K);
        }
        if (tm->p > 0) t2d_mul(&rn, &lp[tm->p], &rn, K);
        if (tm->q > 0) t2d_mul(&rn, &tq[tm->q], &rn, K);

        if (tm->ma == 0 && tm->mb == 0) {
            if (tm->kind == 0) { t2d_axpy(W_out, &rn, tm->val, K); }
            continue;
        }
        if (tm->ma >= LUT_MIN_MA && tm->ma <= LUT_MAX_MA && tm->mb >= LUT_MIN_MB && tm->mb <= LUT_MAX_MB) {
            if (tm->mb == 0) {
                tr0 = (tm->kind == 0) ? cma[zma + tm->ma] : sma[zma + tm->ma];
            } else if (tm->ma == 0) {
                tr0 = (tm->kind == 0) ? cmb[zmb + tm->mb] : smb[zmb + tm->mb];
            } else {
                t2d p1, p2;
                if (tm->kind == 0) {
                    t2d_mul(&cma[zma + tm->ma], &cmb[zmb + tm->mb], &p1, K);
                    t2d_mul(&sma[zma + tm->ma], &smb[zmb + tm->mb], &p2, K);
                    t2d_sub(&p1, &p2, &tr0, K);
                } else {
                    t2d_mul(&sma[zma + tm->ma], &cmb[zmb + tm->mb], &p1, K);
                    t2d_mul(&cma[zma + tm->ma], &smb[zmb + tm->mb], &p2, K);
                    t2d_add(&p1, &p2, &tr0, K);
                }
            }
        } else {
            t2d mth, sm, cm;
            t2d_scale(&tth, ab_qd(g, tm->ma, tm->mb), &mth, K);
            t2d_sincos(&mth, &sm, &cm, K);
            tr0 = (tm->kind == 0) ? cm : sm;
        }
        t2d_mul(&rn, &tr0, &term, K);
        t2d_axpy(W_out, &term, tm->val, K);
    }
}

/* ============================================================================
 * Exact Implicit SO(3) Reparameterization of Local K4 Sector into Global (u, v)
 * ============================================================================ */
typedef struct {
    qd u0, v0, h0;
    qd M[2][2];       /* P^{-1} */
    qd c0, inv_c0;
    qd gu, gv;
    qd ax, ay;        /* alpha = M * a_uv */
    const ltps_t *w_sec;
} corner_so3_t;

/* Evaluate Taylor2D(K) of W(dx, dy) (where W is a Taylor polynomial around (x0,y0))
   composed with Taylor2D inputs (dx, dy) having dx.c[0] = dy.c[0] = 0!
   Also returns dW/dx and dW/dy at (dx, dy) if desired. */
static void eval_poly_t2d(const t2d *W, const t2d *dx, const t2d *dy, int K,
                          t2d *val_out, t2d *wx_out, t2d *wy_out) {
    t2d dxp[T2D_MAX_K + 1], dyp[T2D_MAX_K + 1];
    t2d_const(&dxp[0], qd_one(), K);
    t2d_const(&dyp[0], qd_one(), K);
    for (int m = 1; m <= K; m++) {
        t2d_mul(&dxp[m - 1], dx, &dxp[m], K);
        t2d_mul(&dyp[m - 1], dy, &dyp[m], K);
    }
    t2d_zero(val_out, K);
    if (wx_out) t2d_zero(wx_out, K);
    if (wy_out) t2d_zero(wy_out, K);
    for (int s = 0; s <= K; s++) {
        for (int b = 0; b <= s; b++) {
            int a = s - b;
            qd c = W->c[t2d_idx(a, b)];
            if (c.x[0] == 0.0) continue;
            t2d prod;
            t2d_mul(&dxp[a], &dyp[b], &prod, K);
            t2d_axpy(val_out, &prod, c, K);
            if (wx_out && a >= 1) {
                t2d_mul(&dxp[a - 1], &dyp[b], &prod, K);
                t2d_axpy(wx_out, &prod, qd_mul_d(c, (double)a), K);
            }
            if (wy_out && b >= 1) {
                t2d_mul(&dxp[a], &dyp[b - 1], &prod, K);
                t2d_axpy(wy_out, &prod, qd_mul_d(c, (double)b), K);
            }
        }
    }
}

/* Evaluate exact SO(3)-reparameterized S_c(u, v) as a Taylor2D(K) in (du, dv)! */
static void eval_corner_so3_t2d(const k4_geom_t *g, const corner_so3_t *cs,
                                qd u, qd v, int K, t2d *h_out) {
    qd du = qd_sub(u, cs->u0), dv = qd_sub(v, cs->v0);
    qd tx0 = qd_add(qd_mul(cs->M[0][0], du), qd_mul(cs->M[0][1], dv));
    qd ty0 = qd_add(qd_mul(cs->M[1][0], du), qd_mul(cs->M[1][1], dv));

    /* Check if at the corner itself (should only happen when evaluating other corners!) */
    double r2_0 = tx0.x[0] * tx0.x[0] + ty0.x[0] * ty0.x[0];
    if (r2_0 < 1e-120) {
        t2d_zero(h_out, K);
        h_out->c[t2d_idx(0, 0)] = cs->h0;
        if (K >= 1) { h_out->c[t2d_idx(1, 0)] = cs->gu; h_out->c[t2d_idx(0, 1)] = cs->gv; }
        return;
    }

    /* 1) Ultra-fast double-precision Newton warm-start to 1e-15 (~2 microseconds),
       followed by 2-3 quad-double Newton steps to 1e-62! */
    double s0_d = 0.0, tx_d = tx0.x[0], ty_d = ty0.x[0], ax_d = cs->ax.x[0], ay_d = cs->ay.x[0];
    for (int it = 0; it < 6; it++) {
        double wd, wxd, wyd;
        eval_ltps_double_val_grad(g, cs->w_sec, tx_d - ax_d * s0_d, ty_d - ay_d * s0_d, &wd, &wxd, &wyd);
        double ds_d = (s0_d - wd) / (1.0 + ax_d * wxd + ay_d * wyd);
        s0_d -= ds_d;
        if (fabs(ds_d) < 1e-15) break;
    }
    qd s0 = qd_from_d(s0_d);
    for (int it = 0; it < 6; it++) {
        qd x = qd_sub(tx0, qd_mul(cs->ax, s0));
        qd y = qd_sub(ty0, qd_mul(cs->ay, s0));
        qd w, wx, wy;
        eval_ltps_scalar_val_grad(g, cs->w_sec, x, y, &w, &wx, &wy);
        qd f = qd_sub(s0, w);
        qd fp = qd_add(qd_one(), qd_add(qd_mul(cs->ax, wx), qd_mul(cs->ay, wy)));
        qd ds = qd_div(f, fp);
        s0 = qd_sub(s0, ds);
        if (fabs(ds.x[0]) < 1e-61) break;
    }
    qd x0 = qd_sub(tx0, qd_mul(cs->ax, s0));
    qd y0 = qd_sub(ty0, qd_mul(cs->ay, s0));

    if (K == 0) {
        t2d_zero(h_out, 0);
        qd lin = qd_add(cs->h0, qd_add(qd_mul(cs->gu, du), qd_mul(cs->gv, dv)));
        h_out->c[0] = qd_add(lin, qd_mul(cs->inv_c0, s0));
        return;
    }

    /* 2) Single Taylor2D(K) evaluation of local w_c(x0 + dx, y0 + dy) */
    t2d W;
    eval_ltps_t2d(g, cs->w_sec, x0, y0, K, &W);
    /* Subtract constant W.c[0] = s0 so dW(0,0) = 0 */
    W.c[0] = qd_zero();

    /* dtx = M00*du + M01*dv, dty = M10*du + M11*dv */
    t2d dtx, dty;
    t2d_zero(&dtx, K); dtx.c[t2d_idx(1, 0)] = cs->M[0][0]; dtx.c[t2d_idx(0, 1)] = cs->M[0][1];
    t2d_zero(&dty, K); dty.c[t2d_idx(1, 0)] = cs->M[1][0]; dty.c[t2d_idx(0, 1)] = cs->M[1][1];

    /* 3) Solve ds = W(dtx - ax*ds, dty - ay*ds) in Taylor2D(K) via 4 Taylor-Newton steps (0->1->3->7!) */
    t2d ds;
    t2d_zero(&ds, K);
    int n_tn = (K <= 1) ? 1 : ((K <= 3) ? 2 : 3);
    for (int it = 0; it < n_tn; it++) {
        t2d dx, dy, wv, wx, wy, f, fp, p1, p2, step;
        t2d_scale(&ds, qd_neg(cs->ax), &p1, K); t2d_add(&dtx, &p1, &dx, K);
        t2d_scale(&ds, qd_neg(cs->ay), &p2, K); t2d_add(&dty, &p2, &dy, K);
        eval_poly_t2d(&W, &dx, &dy, K, &wv, &wx, &wy);
        t2d_sub(&ds, &wv, &f, K);
        t2d_scale(&wx, cs->ax, &p1, K); t2d_scale(&wy, cs->ay, &p2, K);
        t2d_add(&p1, &p2, &fp, K);
        fp.c[0] = qd_add(fp.c[0], qd_one());
        t2d_div(&f, &fp, &step, K);
        t2d_sub(&ds, &step, &ds, K);
    }

    /* h_out = h0 + gu*du + gv*dv + inv_c0 * (s0 + ds) */
    t2d_scale(&ds, cs->inv_c0, h_out, K);
    qd lin0 = qd_add(cs->h0, qd_add(qd_mul(cs->gu, du), qd_mul(cs->gv, dv)));
    h_out->c[t2d_idx(0, 0)] = qd_add(lin0, qd_mul(cs->inv_c0, s0));
    h_out->c[t2d_idx(1, 0)] = qd_add(h_out->c[t2d_idx(1, 0)], cs->gu);
    h_out->c[t2d_idx(0, 1)] = qd_add(h_out->c[t2d_idx(0, 1)], cs->gv);
}

/* ============================================================================
 * Global A15 State & C-API Exported to Python (ctypes)
 * ============================================================================ */
typedef struct {
    k4_geom_t g;
    /* Canonical frames */
    qd E1_U[3], E1_V[3], N1_0[3], O1[3];
    qd E2_U[3], E2_V[3], N2_0[3], O2[3];
    /* Exact 64-digit homogeneous Mellin bases per orbit:
       n_hom_24k, n_hom_16i, n_hom_6d (passed from Python mpmath!) */
    int n_hom_24k, n_hom_16i, n_hom_6d;
    int16_t h24_a[32], h24_b[32]; qd h24_v[32][12];
    int16_t h16_a[32], h16_b[32]; qd h16_v[32][12];
    int16_t h6d_a[32], h6d_b[32]; qd h6d_v[32][12];
    double nu_max;
    int k_herm;
    /* Solved K4 series for current jet parameters */
    ltps_t w24[6], w16[6], w6d[6];
    int has_series;
    /* 6 corners: F1: v10, v11, v12; F2: v20, v21, v22 */
    corner_so3_t f1_c[3], f2_c[3];
} a15_ctx_t;

static void init_corner_so3(corner_so3_t *out,
                            const qd pt[3], const qd b_loc[3], const qd w_loc[3], const qd n_loc[3],
                            const qd E_u[3], const qd E_v[3], const qd N_0[3], const qd O_f[3],
                            const ltps_t *w_sec) {
    qd D[3] = {qd_sub(pt[0], O_f[0]), qd_sub(pt[1], O_f[1]), qd_sub(pt[2], O_f[2])};
    out->u0 = qd_vec3_dot(D, E_u);
    out->v0 = qd_vec3_dot(D, E_v);
    out->h0 = qd_vec3_dot(D, N_0);
    qd P00 = qd_vec3_dot(b_loc, E_u), P01 = qd_vec3_dot(w_loc, E_u);
    qd P10 = qd_vec3_dot(b_loc, E_v), P11 = qd_vec3_dot(w_loc, E_v);
    qd inv_det = qd_inv(qd_sub(qd_mul(P00, P11), qd_mul(P01, P10)));
    out->M[0][0] = qd_mul(P11, inv_det); out->M[0][1] = qd_mul(qd_neg(P01), inv_det);
    out->M[1][0] = qd_mul(qd_neg(P10), inv_det); out->M[1][1] = qd_mul(P00, inv_det);
    out->c0 = qd_vec3_dot(n_loc, N_0);
    out->inv_c0 = qd_inv(out->c0);
    qd au = qd_vec3_dot(n_loc, E_u), av = qd_vec3_dot(n_loc, E_v);
    out->gu = qd_neg(qd_mul(au, out->inv_c0));
    out->gv = qd_neg(qd_mul(av, out->inv_c0));
    out->ax = qd_add(qd_mul(out->M[0][0], au), qd_mul(out->M[0][1], av));
    out->ay = qd_add(qd_mul(out->M[1][0], au), qd_mul(out->M[1][1], av));
    out->w_sec = w_sec;
}

static void build_sector_frame_qd(const qd rays[4][3], int i, int j, qd b[3], qd w[3], qd n[3]) {
    for (int m = 0; m < 3; m++) {
        b[m] = qd_add(rays[i][m], rays[j][m]);
        w[m] = qd_sub(rays[j][m], rays[i][m]);
    }
    qd_vec3_unit(b); qd_vec3_unit(w);
    qd_vec3_cross(b, w, n); qd_vec3_unit(n);
}

/* C3_MAT^T @ v: C3_MAT sends (x,y,z) -> (y,z,x), so C3_MAT^T sends (x,y,z) -> (z,x,y) */
static inline void apply_c3T(const qd v[3], qd out[3]) { out[0] = v[2]; out[1] = v[0]; out[2] = v[1]; }
static inline void apply_c3(const qd v[3], qd out[3])  { out[0] = v[1]; out[1] = v[2]; out[2] = v[0]; }

void *a15_ctx_create(double nu_max, int k_herm) {
    a15_ctx_t *ctx = (a15_ctx_t *)calloc(1, sizeof(a15_ctx_t));
    k4_geom_init(&ctx->g);
    ctx->nu_max = nu_max;
    ctx->k_herm = k_herm;
    qd is5 = qd_inv(qd_sqrt(qd_from_d(5.0)));
    ctx->E1_U[0] = qd_mul_d(is5, -2.0); ctx->E1_U[1] = qd_zero(); ctx->E1_U[2] = is5;
    ctx->E1_V[0] = qd_zero(); ctx->E1_V[1] = qd_one(); ctx->E1_V[2] = qd_zero();
    ctx->N1_0[0] = is5; ctx->N1_0[1] = qd_zero(); ctx->N1_0[2] = qd_mul_d(is5, 2.0);
    ctx->O1[0] = ctx->O1[1] = ctx->O1[2] = qd_zero();

    qd is2 = qd_inv(qd_sqrt(qd_from_d(2.0)));
    qd is3 = qd_inv(qd_sqrt(qd_from_d(3.0)));
    qd is6 = qd_inv(qd_sqrt(qd_from_d(6.0)));
    ctx->O2[0] = ctx->O2[1] = ctx->O2[2] = qd_from_d(0.5);
    ctx->E2_U[0] = qd_neg(is2); ctx->E2_U[1] = qd_zero(); ctx->E2_U[2] = is2;
    ctx->E2_V[0] = qd_neg(is3); ctx->E2_V[1] = qd_neg(is3); ctx->E2_V[2] = qd_neg(is3);
    ctx->N2_0[0] = qd_neg(is6); ctx->N2_0[1] = qd_mul_d(is6, 2.0); ctx->N2_0[2] = qd_neg(is6);
    return ctx;
}

void a15_ctx_destroy(void *p) {
    a15_ctx_t *ctx = (a15_ctx_t *)p;
    if (!ctx) return;
    for (int f = 0; f < 6; f++) {
        ltps_free(&ctx->w24[f]); ltps_free(&ctx->w16[f]); ltps_free(&ctx->w6d[f]);
    }
    free(ctx);
}

void a15_ctx_clone_series(void *dst_p, const void *src_p) {
    a15_ctx_t *dst = (a15_ctx_t *)dst_p;
    const a15_ctx_t *src = (const a15_ctx_t *)src_p;
    for (int f = 0; f < 6; f++) {
        ltps_free(&dst->w24[f]); dst->w24[f] = ltps_copy(&src->w24[f]);
        ltps_free(&dst->w16[f]); dst->w16[f] = ltps_copy(&src->w16[f]);
        ltps_free(&dst->w6d[f]); dst->w6d[f] = ltps_copy(&src->w6d[f]);
    }
    dst->has_series = src->has_series;
}

void a15_ctx_set_hom_basis(void *p, int orbit_id, int n_modes,
                           const int *na_arr, const int *nb_arr, const double *vecs_qd4) {
    a15_ctx_t *ctx = (a15_ctx_t *)p;
    int16_t *pa = (orbit_id == 0) ? ctx->h24_a : ((orbit_id == 1) ? ctx->h16_a : ctx->h6d_a);
    int16_t *pb = (orbit_id == 0) ? ctx->h24_b : ((orbit_id == 1) ? ctx->h16_b : ctx->h6d_b);
    qd (*pv)[12] = (orbit_id == 0) ? ctx->h24_v : ((orbit_id == 1) ? ctx->h16_v : ctx->h6d_v);
    if (orbit_id == 0) ctx->n_hom_24k = n_modes;
    else if (orbit_id == 1) ctx->n_hom_16i = n_modes;
    else ctx->n_hom_6d = n_modes;
    for (int m = 0; m < n_modes; m++) {
        pa[m] = (int16_t)na_arr[m];
        pb[m] = (int16_t)nb_arr[m];
        for (int j = 0; j < 12; j++) {
            const double *d4 = vecs_qd4 + ((size_t)m * 12 + j) * 4;
            pv[m][j] = qd_make(d4[0], d4[1], d4[2], d4[3]);
        }
    }
}

/* Update K4 corner series & SO(3) corner frames from jet vector (packed as qd[n_jet]):
   jet[0..5] = [ak, bk, si, om24, om16, dp]
   jet[6 .. 6+n_hom_24k-1] = 24k homogeneous amplitudes (starting with c24_2, c24_3, ...)
   next n_hom_16i = 16i homogeneous amplitudes (starting with c16_3, ...)
   next n_hom_6d  = 6d  homogeneous amplitudes (starting with c6d_2, ...)
   skip_series_mask: bit 0=recompute 24k, bit 1=recompute 16i, bit 2=recompute 6d (7 = all!) */
typedef struct {
    const k4_geom_t *g;
    ltps_t *w;
    const qd *dp6;
    double nu_max;
} orbit_task_t;

static void *orbit_worker(void *arg) {
    orbit_task_t *t = (orbit_task_t *)arg;
    k4_solve_auto_qd(t->g, t->w, t->dp6, t->nu_max);
    return NULL;
}

void a15_ctx_update_jet(void *p, const double *jet_qd4, int n_jet, int recompute_mask) {
    a15_ctx_t *ctx = (a15_ctx_t *)p;
    qd jet[64];
    for (int i = 0; i < n_jet; i++) {
        const double *d = jet_qd4 + 4 * i;
        jet[i] = qd_make(d[0], d[1], d[2], d[3]);
    }
    qd ak = jet[0], bk = jet[1], si = jet[2], om24 = jet[3], om16 = jet[4], dp = jet[5];
    const qd *c24 = jet + 6;
    const qd *c16 = c24 + ctx->n_hom_24k;
    const qd *c6d = c16 + ctx->n_hom_16i;

    qd dp_24k[6], dp_16i[6], dp_6d[6];
    memset(dp_24k, 0, sizeof(dp_24k));
    memset(dp_16i, 0, sizeof(dp_16i));
    memset(dp_6d, 0, sizeof(dp_6d));
    int f1_24[3] = {1, 2, 5};
    for (int t = 0; t < 3; t++) {
        int f = f1_24[t];
        double s = (qd_vec3_dot(ctx->g.n_v[f], ctx->g.rays[1]).x[0] > 0.0) ? 1.0 : -1.0;
        dp_24k[f] = qd_mul_d(dp, s);
    }
    int f1_16[3] = {3, 4, 5};
    for (int t = 0; t < 3; t++) {
        int f = f1_16[t];
        double s = (qd_vec3_dot(ctx->g.n_v[f], ctx->g.rays[0]).x[0] > 0.0) ? 1.0 : -1.0;
        dp_16i[f] = qd_mul_d(dp, s);
    }

    if (!ctx->has_series) recompute_mask = 7;

    pthread_t ths[3];
    orbit_task_t tasks[3];
    int n_th = 0;

    if (recompute_mask & 1) {
        for (int f = 0; f < 6; f++) { ltps_free(&ctx->w24[f]); ltps_init(&ctx->w24[f]); }
        for (int f = 0; f < 6; f++)
            if (fabs(dp_24k[f].x[0]) > K4_ZERO_TOL)
                ltps_push(&ctx->w24[f], 2, 0, 0, 0, 0, 0, 0, qd_ldexp(qd_neg(dp_24k[f]), -2));
        for (int m = 0; m < ctx->n_hom_24k; m++) {
            qd c12[12];
            for (int j = 0; j < 12; j++) c12[j] = qd_mul(c24[m], ctx->h24_v[m][j]);
            add_z_nu_lnz_p_qd(ctx->w24, ctx->h24_a[m], ctx->h24_b[m], 0, c12);
        }
        for (int f = 0; f < 6; f++) ltps_coalesce(&ctx->w24[f], 99.0);
        tasks[n_th] = (orbit_task_t){&ctx->g, ctx->w24, dp_24k, ctx->nu_max};
        pthread_create(&ths[n_th], NULL, orbit_worker, &tasks[n_th]);
        n_th++;
    }
    if (recompute_mask & 2) {
        for (int f = 0; f < 6; f++) { ltps_free(&ctx->w16[f]); ltps_init(&ctx->w16[f]); }
        for (int f = 0; f < 6; f++)
            if (fabs(dp_16i[f].x[0]) > K4_ZERO_TOL)
                ltps_push(&ctx->w16[f], 2, 0, 0, 0, 0, 0, 0, qd_ldexp(qd_neg(dp_16i[f]), -2));
        for (int m = 0; m < ctx->n_hom_16i; m++) {
            qd c12[12];
            for (int j = 0; j < 12; j++) c12[j] = qd_mul(c16[m], ctx->h16_v[m][j]);
            add_z_nu_lnz_p_qd(ctx->w16, ctx->h16_a[m], ctx->h16_b[m], 0, c12);
        }
        for (int f = 0; f < 6; f++) ltps_coalesce(&ctx->w16[f], 99.0);
        tasks[n_th] = (orbit_task_t){&ctx->g, ctx->w16, dp_16i, ctx->nu_max};
        pthread_create(&ths[n_th], NULL, orbit_worker, &tasks[n_th]);
        n_th++;
    }
    if (recompute_mask & 4) {
        for (int f = 0; f < 6; f++) { ltps_free(&ctx->w6d[f]); ltps_init(&ctx->w6d[f]); }
        for (int m = 0; m < ctx->n_hom_6d; m++) {
            qd c12[12];
            for (int j = 0; j < 12; j++) c12[j] = qd_mul(c6d[m], ctx->h6d_v[m][j]);
            add_z_nu_lnz_p_qd(ctx->w6d, ctx->h6d_a[m], ctx->h6d_b[m], 0, c12);
        }
        for (int f = 0; f < 6; f++) ltps_coalesce(&ctx->w6d[f], 99.0);
        tasks[n_th] = (orbit_task_t){&ctx->g, ctx->w6d, dp_6d, ctx->nu_max};
        pthread_create(&ths[n_th], NULL, orbit_worker, &tasks[n_th]);
        n_th++;
    }
    for (int t = 0; t < n_th; t++) pthread_join(ths[t], NULL);
    ctx->has_series = 1;

    /* Build exact 64-digit SO(3) corner frames matching s20a1_a15_locked_jet_surrogate.py! */
    qd inv_s3 = qd_inv(qd_sqrt(qd_from_d(3.0)));
    qd s23 = qd_sqrt(qd_div(qd_from_d(2.0), qd_from_d(3.0)));
    qd sin24, cos24, s24m, c24m, s24h, c24h;
    qd_sincos(om24, &sin24, &cos24);
    qd_sincos(qd_sub(om24, ctx->g.th0), &s24m, &c24m);
    qd_sincos(qd_sub(om24, qd_ldexp(ctx->g.th0, -1)), &s24h, &c24h);
    qd rays_24[4][3] = {
        {qd_zero(), cos24, sin24},
        {qd_zero(), c24m, s24m},
        {s23, qd_mul(inv_s3, qd_neg(c24h)), qd_mul(inv_s3, qd_neg(s24h))},
        {qd_neg(s23), qd_mul(inv_s3, qd_neg(c24h)), qd_mul(inv_s3, qd_neg(s24h))}
    };
    qd p24[3] = {qd_zero(), bk, ak};
    qd p10[3] = {ak, qd_zero(), bk};
    qd b[3], w[3], n[3], b10[3], w10[3], n10[3];

    /* v10 = (ak, 0, bk) on F1 -> C3^T of sector (2, 3) [idx 5] at 24k */
    build_sector_frame_qd(rays_24, 2, 3, b, w, n);
    apply_c3T(b, b10); apply_c3T(w, w10); apply_c3T(n, n10);
    init_corner_so3(&ctx->f1_c[0], p10, b10, w10, n10, ctx->E1_U, ctx->E1_V, ctx->N1_0, ctx->O1, &ctx->w24[5]);

    /* v12 = (0, bk, ak) on F1 -> sector (0, 2) [idx 1] at 24k */
    build_sector_frame_qd(rays_24, 0, 2, b, w, n);
    init_corner_so3(&ctx->f1_c[2], p24, b, w, n, ctx->E1_U, ctx->E1_V, ctx->N1_0, ctx->O1, &ctx->w24[1]);

    /* v21 = (0, bk, ak) on F2 -> sector (1, 2) [idx 3] at 24k */
    build_sector_frame_qd(rays_24, 1, 2, b, w, n);
    init_corner_so3(&ctx->f2_c[1], p24, b, w, n, ctx->E2_U, ctx->E2_V, ctx->N2_0, ctx->O2, &ctx->w24[3]);

    /* Orbit 16i at (si, si, si) */
    qd p16[3] = {si, si, si};
    qd is2 = qd_inv(qd_sqrt(qd_from_d(2.0))), is6 = qd_inv(qd_sqrt(qd_from_d(6.0)));
    qd ea[3] = {qd_neg(is2), qd_zero(), is2};
    qd eb[3] = {qd_neg(is6), qd_mul_d(is6, 2.0), qd_neg(is6)};
    qd sin16, cos16; qd_sincos(om16, &sin16, &cos16);
    qd rays_16[4][3];
    for (int m = 0; m < 3; m++) rays_16[0][m] = inv_s3;
    qd m13 = qd_div(qd_from_d(-1.0), qd_from_d(3.0));
    qd k28 = qd_div(qd_sqrt(qd_from_d(8.0)), qd_from_d(3.0));
    for (int m = 0; m < 3; m++)
        rays_16[1][m] = qd_add(qd_mul(m13, rays_16[0][m]),
                               qd_mul(k28, qd_add(qd_mul(cos16, ea[m]), qd_mul(sin16, eb[m]))));
    apply_c3(rays_16[1], rays_16[2]);
    apply_c3(rays_16[2], rays_16[3]);

    /* v11 = (si, si, si) on F1 -> sector (1, 3) [idx 4] at 16i */
    build_sector_frame_qd(rays_16, 1, 3, b, w, n);
    init_corner_so3(&ctx->f1_c[1], p16, b, w, n, ctx->E1_U, ctx->E1_V, ctx->N1_0, ctx->O1, &ctx->w16[4]);

    /* v22 = (si, si, si) on F2 -> sector (0, 1) [idx 0] at 16i */
    build_sector_frame_qd(rays_16, 0, 1, b, w, n);
    init_corner_so3(&ctx->f2_c[2], p16, b, w, n, ctx->E2_U, ctx->E2_V, ctx->N2_0, ctx->O2, &ctx->w16[0]);

    /* Orbit 6d at (0, 0.5, 1.0) -> sector (0, 2) [idx 1] at 6d */
    qd p6d[3] = {qd_zero(), qd_from_d(0.5), qd_one()};
    qd rays_6d[4][3] = {
        {qd_zero(), qd_neg(inv_s3), qd_neg(s23)},
        {qd_zero(), qd_neg(inv_s3), s23},
        {s23, inv_s3, qd_zero()},
        {qd_neg(s23), inv_s3, qd_zero()}
    };
    build_sector_frame_qd(rays_6d, 0, 2, b, w, n);
    init_corner_so3(&ctx->f2_c[0], p6d, b, w, n, ctx->E2_U, ctx->E2_V, ctx->N2_0, ctx->O2, &ctx->w6d[1]);
}

/* Evaluate sum of ALL corner S_c(u, v) (with mirror pairs!) in Taylor2D(K) on face (0=F1 even, 1=F2 odd).
   If exclude_c >= 0 (0,1,2), excludes THAT corner's primary (v > 0 / on-axis) term (keeping its mirror partner
   for c=1,2 because mirror partner is at v < 0, strictly far away!). */
static void eval_all_corners_t2d(const a15_ctx_t *ctx, int face_id, qd u, qd v, int K,
                                 int exclude_c, t2d *out) {
    t2d_zero(out, K);
    const corner_so3_t *cs = (face_id == 0) ? ctx->f1_c : ctx->f2_c;
    double mirror_sgn = (face_id == 0) ? 1.0 : -1.0;

    for (int c = 0; c < 3; c++) {
        if (c != exclude_c) {
            t2d tmp;
            eval_corner_so3_t2d(&ctx->g, &cs[c], u, v, K, &tmp);
            t2d_add(out, &tmp, out, K);
        }
        if (c >= 1) {
            /* Mirror partner at (u, -v): h_m(u, v) = mirror_sgn * S_c(u, -v)!
               For Taylor2D in (du, dv): replacing v -> -v flips sign of odd dv powers (b odd)! */
            t2d tmp;
            eval_corner_so3_t2d(&ctx->g, &cs[c], u, qd_neg(v), K, &tmp);
            for (int s = 0; s <= K; s++) {
                for (int b = 0; b <= s; b++) {
                    int idx = t2d_idx(s - b, b);
                    double sgn = (b % 2 == 1) ? -mirror_sgn : mirror_sgn;
                    out->c[idx] = qd_add(out->c[idx], qd_mul_d(tmp.c[idx], sgn));
                }
            }
        }
    }
}

/* Batch multi-threaded evaluation of sum of corners in Taylor2D(K) at npts points!
   out_qd4 has layout [npts, t2d_len(K), 4] (raw power-series coeffs c[a,b] — multiply by a!b! for partial derivs!) */
typedef struct {
    const a15_ctx_t *ctx;
    int face_id, K, exclude_c, i_start, i_end;
    const double *u_qd4, *v_qd4;
    double *out_qd4;
} batch_corner_task_t;

static void *batch_corner_worker(void *arg) {
    batch_corner_task_t *t = (batch_corner_task_t *)arg;
    int lenK = t2d_len(t->K);
    for (int i = t->i_start; i < t->i_end; i++) {
        qd u = qd_make(t->u_qd4[4*i], t->u_qd4[4*i+1], t->u_qd4[4*i+2], t->u_qd4[4*i+3]);
        qd v = qd_make(t->v_qd4[4*i], t->v_qd4[4*i+1], t->v_qd4[4*i+2], t->v_qd4[4*i+3]);
        t2d res;
        eval_all_corners_t2d(t->ctx, t->face_id, u, v, t->K, t->exclude_c, &res);
        double *dst = t->out_qd4 + (size_t)i * lenK * 4;
        for (int j = 0; j < lenK; j++) {
            dst[4*j] = res.c[j].x[0]; dst[4*j+1] = res.c[j].x[1];
            dst[4*j+2] = res.c[j].x[2]; dst[4*j+3] = res.c[j].x[3];
        }
    }
    return NULL;
}

void a15_eval_corners_batch(void *p, int face_id, int K, int exclude_c, int npts,
                            const double *u_qd4, const double *v_qd4, double *out_qd4, int n_threads) {
    a15_ctx_t *ctx = (a15_ctx_t *)p;
    if (n_threads < 1) n_threads = 1;
    if (n_threads > 16) n_threads = 16;
    if (npts < 2 || n_threads == 1) {
        batch_corner_task_t one = {ctx, face_id, K, exclude_c, 0, npts, u_qd4, v_qd4, out_qd4};
        batch_corner_worker(&one);
        return;
    }
    pthread_t ths[16];
    batch_corner_task_t tasks[16];
    int chunk = (npts + n_threads - 1) / n_threads;
    int active = 0;
    for (int t = 0; t < n_threads; t++) {
        int s = t * chunk, e = s + chunk;
        if (s >= npts) break;
        if (e > npts) e = npts;
        tasks[active] = (batch_corner_task_t){ctx, face_id, K, exclude_c, s, e, u_qd4, v_qd4, out_qd4};
        pthread_create(&ths[active], NULL, batch_corner_worker, &tasks[active]);
        active++;
    }
    for (int t = 0; t < active; t++) pthread_join(ths[t], NULL);
}

/* Batch multi-threaded Chebyshev 2D basis evaluation in Taylor2D(K) (K <= 7) at npts points!
   Evaluates T_i((u - u_mid)/u_rad) * T_j(v / v_rad) for all n_modes (p_i[m], p_j[m])!
   Also supports direct linear combination with coeff vector c_qd4 (if eval_sum == 1) OR full basis matrix! */
static void cheb_1d_t1d(qd x0, qd scale, int deg, int K, qd T_out[][T2D_MAX_K + 1]) {
    /* Evaluate T_n(x0 + scale * dx) up to dx^K for n = 0..deg! */
    for (int n = 0; n <= deg; n++)
        for (int k = 0; k <= K; k++) T_out[n][k] = qd_zero();
    T_out[0][0] = qd_one();
    if (deg >= 1) {
        T_out[1][0] = x0;
        if (K >= 1) T_out[1][1] = scale;
    }
    for (int n = 2; n <= deg; n++) {
        for (int k = 0; k <= K; k++) {
            qd v = qd_mul(qd_ldexp(x0, 1), T_out[n - 1][k]);
            if (k >= 1) v = qd_add(v, qd_mul(qd_ldexp(scale, 1), T_out[n - 1][k - 1]));
            T_out[n][k] = qd_sub(v, T_out[n - 2][k]);
        }
    }
}

typedef struct {
    int deg, K, n_modes, i_start, i_end;
    qd u_mid, inv_u_rad, inv_v_rad;
    const int *p_i, *p_j;
    const double *u_qd4, *v_qd4;
    const qd *coeffs; /* NULL -> output full basis [npts, lenK, n_modes, 4]; non-NULL -> output [npts, lenK, 4] */
    double *out_qd4;
} cheb_task_t;

static void *cheb_worker(void *arg) {
    cheb_task_t *t = (cheb_task_t *)arg;
    int K = t->K, lenK = t2d_len(K);
    qd Tu[64][T2D_MAX_K + 1], Tv[64][T2D_MAX_K + 1];
    for (int i = t->i_start; i < t->i_end; i++) {
        qd u = qd_make(t->u_qd4[4*i], t->u_qd4[4*i+1], t->u_qd4[4*i+2], t->u_qd4[4*i+3]);
        qd v = qd_make(t->v_qd4[4*i], t->v_qd4[4*i+1], t->v_qd4[4*i+2], t->v_qd4[4*i+3]);
        qd xi = qd_mul(qd_sub(u, t->u_mid), t->inv_u_rad);
        qd eta = qd_mul(v, t->inv_v_rad);
        cheb_1d_t1d(xi, t->inv_u_rad, t->deg, K, Tu);
        cheb_1d_t1d(eta, t->inv_v_rad, t->deg, K, Tv);
        if (t->coeffs) {
            t2d acc; t2d_zero(&acc, K);
            for (int m = 0; m < t->n_modes; m++) {
                int pi = t->p_i[m], pj = t->p_j[m];
                qd cm = t->coeffs[m];
                if (cm.x[0] == 0.0) continue;
                for (int s = 0; s <= K; s++) {
                    for (int b = 0; b <= s; b++) {
                        int a = s - b, id = t2d_idx(a, b);
                        acc.c[id] = qd_add(acc.c[id], qd_mul(cm, qd_mul(Tu[pi][a], Tv[pj][b])));
                    }
                }
            }
            double *dst = t->out_qd4 + (size_t)i * lenK * 4;
            for (int j = 0; j < lenK; j++) {
                dst[4*j] = acc.c[j].x[0]; dst[4*j+1] = acc.c[j].x[1];
                dst[4*j+2] = acc.c[j].x[2]; dst[4*j+3] = acc.c[j].x[3];
            }
        } else {
            /* Output layout: [lenK, npts, n_modes, 4] for fast matrix multiply */
            for (int s = 0; s <= K; s++) {
                for (int b = 0; b <= s; b++) {
                    int a = s - b, id = t2d_idx(a, b);
                    double *dst = t->out_qd4 + (((size_t)id * (size_t)0) + 0); /* computed below */
                    (void)dst;
                }
            }
            /* Actually store [i, id, m, 4] */
            for (int id = 0; id < lenK; id++) {
                /* decode (a, b) from id */
                int s = 0; while ((s + 1) * (s + 2) / 2 <= id) s++;
                int b = id - s * (s + 1) / 2, a = s - b;
                double *row = t->out_qd4 + ((size_t)i * lenK + id) * t->n_modes * 4;
                for (int m = 0; m < t->n_modes; m++) {
                    qd val = qd_mul(Tu[t->p_i[m]][a], Tv[t->p_j[m]][b]);
                    row[4*m] = val.x[0]; row[4*m+1] = val.x[1];
                    row[4*m+2] = val.x[2]; row[4*m+3] = val.x[3];
                }
            }
        }
    }
    return NULL;
}

void a15_eval_cheb_batch(int deg, int K, int n_modes, const int *p_i, const int *p_j,
                         double u_mid_d, double u_rad_d, double v_rad_d,
                         int npts, const double *u_qd4, const double *v_qd4,
                         const double *coeffs_qd4, double *out_qd4, int n_threads) {
    qd *c_arr = NULL;
    if (coeffs_qd4) {
        c_arr = (qd *)malloc((size_t)n_modes * sizeof(qd));
        for (int m = 0; m < n_modes; m++)
            c_arr[m] = qd_make(coeffs_qd4[4*m], coeffs_qd4[4*m+1], coeffs_qd4[4*m+2], coeffs_qd4[4*m+3]);
    }
    qd um = qd_from_d(u_mid_d), iur = qd_inv(qd_from_d(u_rad_d)), ivr = qd_inv(qd_from_d(v_rad_d));
    if (n_threads < 1) n_threads = 1;
    if (n_threads > 16) n_threads = 16;
    if (npts < 2 || n_threads == 1) {
        cheb_task_t one = {deg, K, n_modes, 0, npts, um, iur, ivr, p_i, p_j, u_qd4, v_qd4, c_arr, out_qd4};
        cheb_worker(&one);
    } else {
        pthread_t ths[16];
        cheb_task_t tasks[16];
        int chunk = (npts + n_threads - 1) / n_threads;
        int active = 0;
        for (int t = 0; t < n_threads; t++) {
            int s = t * chunk, e = s + chunk;
            if (s >= npts) break;
            if (e > npts) e = npts;
            tasks[active] = (cheb_task_t){deg, K, n_modes, s, e, um, iur, ivr, p_i, p_j, u_qd4, v_qd4, c_arr, out_qd4};
            pthread_create(&ths[active], NULL, cheb_worker, &tasks[active]);
            active++;
        }
        for (int t = 0; t < active; t++) pthread_join(ths[t], NULL);
    }
    free(c_arr);
}

/* Exposed 64-digit multi-threaded Householder QR least-squares solver for Python!
   A_colmajor_qd4 has shape (n, m, 4) [column-major!], b_qd4 has shape (m, 4), x_qd4 has shape (n, 4).
   Optionally adds Tikhonov damping sqrt(lam)*I (if lam_d > 0) with column equilibration! */
void a15_qd_qr_ls(int m, int n, const double *A_colmajor_qd4, const double *b_qd4,
                  double *x_qd4, double lam_d, int n_threads) {
    int m_aug = (lam_d > 0.0) ? (m + n) : m;
    qd *A = (qd *)calloc((size_t)m_aug * n, sizeof(qd));
    qd *b = (qd *)calloc((size_t)m_aug, sizeof(qd));
    qd *x = (qd *)calloc((size_t)n, sizeof(qd));
    qd *col_scale = (qd *)malloc((size_t)n * sizeof(qd));

    for (int i = 0; i < m; i++)
        b[i] = qd_make(b_qd4[4*i], b_qd4[4*i+1], b_qd4[4*i+2], b_qd4[4*i+3]);

    for (int j = 0; j < n; j++) {
        qd n2 = qd_zero();
        for (int i = 0; i < m; i++) {
            const double *p = A_colmajor_qd4 + ((size_t)j * m + i) * 4;
            qd v = qd_make(p[0], p[1], p[2], p[3]);
            A[(size_t)j * m_aug + i] = v;
            n2 = qd_add(n2, qd_sqr(v));
        }
        qd sc = qd_sqrt(n2);
        if (sc.x[0] < 1e-45) sc = qd_one();
        col_scale[j] = sc;
        qd invs = qd_inv(sc);
        for (int i = 0; i < m; i++) A[(size_t)j * m_aug + i] = qd_mul(A[(size_t)j * m_aug + i], invs);
        if (lam_d > 0.0) A[(size_t)j * m_aug + (m + j)] = qd_sqrt(qd_from_d(lam_d));
    }

    qd_qr_ls_mt(m_aug, n, A, b, x, n_threads);

    for (int j = 0; j < n; j++) {
        qd xj = qd_div(x[j], col_scale[j]);
        x_qd4[4*j] = xj.x[0]; x_qd4[4*j+1] = xj.x[1];
        x_qd4[4*j+2] = xj.x[2]; x_qd4[4*j+3] = xj.x[3];
    }
    free(A); free(b); free(x); free(col_scale);
}

/* Exposed 64-digit variable-projection reduction of a joint least-squares problem
     min || [J_c  J_j] [dc; dj] - b ||_2,   J_c: m x n_c (bulk),  J_j: m x n_j (corner jet).
   Input A_colmajor_qd4 has the n_c bulk columns FIRST and the n_j jet columns LAST (shape (n_c+n_j, m, 4)).
   One column-equilibrated Householder QR gives R = [[R_cc, R_cj], [0, R_jj]] and y = Q^T b. Outputs (true,
   un-equilibrated units):
     Rjj_out  (n_j x n_j, row-major, upper triangular) and yj_out (n_j):   reduced problem min ||R_jj dj - y_j||,
     G_out    (n_c)        = R_cc^{-1} y_c,
     H_out    (n_c x n_j, row-major) = R_cc^{-1} R_cj,                     so  dc = G - H dj,
     res2_out (1)          = sum_{i >= n_c+n_j} y_i^2  (unreachable part of ||b||^2). */
void a15_qd_qr_reduce(int m, int n_c, int n_j, const double *A_colmajor_qd4, const double *b_qd4,
                      double *Rjj_out_qd4, double *yj_out_qd4, double *G_out_qd4, double *H_out_qd4,
                      double *res2_out_qd4, int n_threads) {
    int n = n_c + n_j;
    qd *A = (qd *)calloc((size_t)m * n, sizeof(qd));
    qd *b = (qd *)calloc((size_t)m, sizeof(qd));
    qd *x = (qd *)calloc((size_t)n, sizeof(qd));
    qd *col_scale = (qd *)malloc((size_t)n * sizeof(qd));
    for (int i = 0; i < m; i++)
        b[i] = qd_make(b_qd4[4*i], b_qd4[4*i+1], b_qd4[4*i+2], b_qd4[4*i+3]);
    for (int j = 0; j < n; j++) {
        qd n2 = qd_zero();
        for (int i = 0; i < m; i++) {
            const double *p = A_colmajor_qd4 + ((size_t)j * m + i) * 4;
            qd v = qd_make(p[0], p[1], p[2], p[3]);
            A[(size_t)j * m + i] = v;
            n2 = qd_add(n2, qd_sqr(v));
        }
        qd sc = qd_sqrt(n2);
        if (sc.x[0] < 1e-45) sc = qd_one();
        col_scale[j] = sc;
        qd invs = qd_inv(sc);
        for (int i = 0; i < m; i++) A[(size_t)j * m + i] = qd_mul(A[(size_t)j * m + i], invs);
    }
    qd_qr_ls_mt(m, n, A, b, x, n_threads);   /* A upper triangle <- R (equilibrated), b <- Q^T b */

#define RQ(i, j) A[(size_t)(j) * m + (i)]
    for (int i = 0; i < n_j; i++) {
        for (int j = 0; j < n_j; j++) {
            qd v = (j >= i) ? qd_mul(RQ(n_c + i, n_c + j), col_scale[n_c + j]) : qd_zero();
            double *d = Rjj_out_qd4 + ((size_t)i * n_j + j) * 4;
            d[0] = v.x[0]; d[1] = v.x[1]; d[2] = v.x[2]; d[3] = v.x[3];
        }
        double *d = yj_out_qd4 + (size_t)i * 4;
        d[0] = b[n_c + i].x[0]; d[1] = b[n_c + i].x[1]; d[2] = b[n_c + i].x[2]; d[3] = b[n_c + i].x[3];
    }
    qd res2 = qd_zero();
    for (int i = n; i < m; i++) res2 = qd_add(res2, qd_sqr(b[i]));
    res2_out_qd4[0] = res2.x[0]; res2_out_qd4[1] = res2.x[1]; res2_out_qd4[2] = res2.x[2]; res2_out_qd4[3] = res2.x[3];

    /* Back-substitute R_cc z = rhs for rhs in {y_c, R_cj e_0, ..., R_cj e_{n_j-1}} */
    qd *z = (qd *)malloc((size_t)n_c * sizeof(qd));
    for (int r = -1; r < n_j; r++) {
        for (int k = n_c - 1; k >= 0; k--) {
            qd sum = (r < 0) ? b[k] : RQ(k, n_c + r);
            for (int j = k + 1; j < n_c; j++) sum = qd_sub(sum, qd_mul(RQ(k, j), z[j]));
            z[k] = qd_div(sum, RQ(k, k));
        }
        for (int k = 0; k < n_c; k++) {
            qd v = qd_div(z[k], col_scale[k]);
            if (r >= 0) v = qd_mul(v, col_scale[n_c + r]);
            double *d = (r < 0) ? (G_out_qd4 + (size_t)k * 4) : (H_out_qd4 + ((size_t)k * n_j + r) * 4);
            d[0] = v.x[0]; d[1] = v.x[1]; d[2] = v.x[2]; d[3] = v.x[3];
        }
    }
#undef RQ
    free(z); free(A); free(b); free(x); free(col_scale);
}

/* Exposed exact 64-digit square linear solve A X = B (n x n, B is n x nrhs, column-major!)
   Used for exact 64-digit Hermite locking H_lock^{-1} * [t_rhs, H_free]! */
void a15_qd_lu_solve_multi(int n, int nrhs, const double *A_rowmajor_qd4,
                           const double *B_colmajor_qd4, double *X_colmajor_qd4) {
    qd *A = (qd *)malloc((size_t)n * n * sizeof(qd));
    qd *B = (qd *)malloc((size_t)n * nrhs * sizeof(qd));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            const double *p = A_rowmajor_qd4 + ((size_t)i * n + j) * 4;
            A[(size_t)i * n + j] = qd_make(p[0], p[1], p[2], p[3]);
        }
    for (int r = 0; r < nrhs; r++)
        for (int i = 0; i < n; i++) {
            const double *p = B_colmajor_qd4 + ((size_t)r * n + i) * 4;
            B[(size_t)r * n + i] = qd_make(p[0], p[1], p[2], p[3]);
        }
    /* Gaussian elimination with partial pivoting */
    for (int k = 0; k < n; k++) {
        int piv = k;
        double mx = fabs(A[(size_t)k * n + k].x[0]);
        for (int i = k + 1; i < n; i++) {
            double v = fabs(A[(size_t)i * n + k].x[0]);
            if (v > mx) { mx = v; piv = i; }
        }
        if (piv != k) {
            for (int j = k; j < n; j++) {
                qd t = A[(size_t)k * n + j]; A[(size_t)k * n + j] = A[(size_t)piv * n + j]; A[(size_t)piv * n + j] = t;
            }
            for (int r = 0; r < nrhs; r++) {
                qd t = B[(size_t)r * n + k]; B[(size_t)r * n + k] = B[(size_t)r * n + piv]; B[(size_t)r * n + piv] = t;
            }
        }
        qd invp = qd_inv(A[(size_t)k * n + k]);
        for (int i = k + 1; i < n; i++) {
            qd f = qd_mul(A[(size_t)i * n + k], invp);
            for (int j = k + 1; j < n; j++)
                A[(size_t)i * n + j] = qd_sub(A[(size_t)i * n + j], qd_mul(f, A[(size_t)k * n + j]));
            for (int r = 0; r < nrhs; r++)
                B[(size_t)r * n + i] = qd_sub(B[(size_t)r * n + i], qd_mul(f, B[(size_t)r * n + k]));
        }
    }
    for (int r = 0; r < nrhs; r++) {
        qd *xr = B + (size_t)r * n;
        for (int i = n - 1; i >= 0; i--) {
            qd s = xr[i];
            for (int j = i + 1; j < n; j++) s = qd_sub(s, qd_mul(A[(size_t)i * n + j], xr[j]));
            xr[i] = qd_div(s, A[(size_t)i * n + i]);
            double *dst = X_colmajor_qd4 + ((size_t)r * n + i) * 4;
            dst[0] = xr[i].x[0]; dst[1] = xr[i].x[1]; dst[2] = xr[i].x[2]; dst[3] = xr[i].x[3];
        }
    }
    free(A); free(B);
}

/* Exposed 64-digit matrix-matrix multiply C = A @ B (row-major A: m x k, B: k x n, C: m x n), 16 pthreads! */
typedef struct {
    int m, k, n, i_start, i_end;
    const qd *A, *B;
    qd *C;
} matmul_task_t;

static void *matmul_worker(void *arg) {
    matmul_task_t *t = (matmul_task_t *)arg;
    for (int i = t->i_start; i < t->i_end; i++) {
        const qd *Ai = t->A + (size_t)i * t->k;
        qd *Ci = t->C + (size_t)i * t->n;
        for (int j = 0; j < t->n; j++) {
            qd s = qd_zero();
            for (int p = 0; p < t->k; p++) s = qd_add(s, qd_mul(Ai[p], t->B[(size_t)p * t->n + j]));
            Ci[j] = s;
        }
    }
    return NULL;
}

void a15_qd_matmul(int m, int k, int n, const double *A_qd4, const double *B_qd4,
                   double *C_qd4, int n_threads) {
    qd *A = (qd *)malloc((size_t)m * k * sizeof(qd));
    qd *B = (qd *)malloc((size_t)k * n * sizeof(qd));
    qd *C = (qd *)malloc((size_t)m * n * sizeof(qd));
    for (size_t i = 0; i < (size_t)m * k; i++) A[i] = qd_make(A_qd4[4*i], A_qd4[4*i+1], A_qd4[4*i+2], A_qd4[4*i+3]);
    for (size_t i = 0; i < (size_t)k * n; i++) B[i] = qd_make(B_qd4[4*i], B_qd4[4*i+1], B_qd4[4*i+2], B_qd4[4*i+3]);
    if (n_threads < 1) n_threads = 1;
    if (n_threads > 16) n_threads = 16;
    if (m < 16 || n_threads == 1) {
        matmul_task_t one = {m, k, n, 0, m, A, B, C};
        matmul_worker(&one);
    } else {
        pthread_t ths[16];
        matmul_task_t tasks[16];
        int chunk = (m + n_threads - 1) / n_threads;
        int active = 0;
        for (int t = 0; t < n_threads; t++) {
            int s = t * chunk, e = s + chunk;
            if (s >= m) break;
            if (e > m) e = m;
            tasks[active] = (matmul_task_t){m, k, n, s, e, A, B, C};
            pthread_create(&ths[active], NULL, matmul_worker, &tasks[active]);
            active++;
        }
        for (int t = 0; t < active; t++) pthread_join(ths[t], NULL);
    }
    for (size_t i = 0; i < (size_t)m * n; i++) {
        C_qd4[4*i] = C[i].x[0]; C_qd4[4*i+1] = C[i].x[1]; C_qd4[4*i+2] = C[i].x[2]; C_qd4[4*i+3] = C[i].x[3];
    }
    free(A); free(B); free(C);
}

/* Exposed exact 64-digit Taylor2D(4) CMC PDE evaluator:
   Given Taylor2D(4) of h(u, v) at npts points (shape [npts, 15, 4]) and dp_qd4 (shape [4]),
   computes exact Taylor2D(2) of PDE(u, v) = H2(u, v) + dp (shape [npts, 6, 4])!
   (Gives PDE, d_u PDE, d_v PDE, d_uu PDE, d_uv PDE, d_vv PDE to 62 decimal digits!!) */
void a15_eval_pde_t2d2_from_h_t2d4(int npts, const double *h_t2d4_qd4, const double *dp_qd4,
                                   double *pde_t2d2_qd4) {
    qd dp = qd_make(dp_qd4[0], dp_qd4[1], dp_qd4[2], dp_qd4[3]);
    int K2 = 2; /* output Taylor degree 2 for PDE */
    for (int i = 0; i < npts; i++) {
        const double *src = h_t2d4_qd4 + (size_t)i * 15 * 4;
        t2d H;
        for (int j = 0; j < 15; j++) H.c[j] = qd_make(src[4*j], src[4*j+1], src[4*j+2], src[4*j+3]);
        /* Extract Taylor2D(2) of hu, hv, huu, huv, hvv from Taylor2D(4) of H!
           Remember H(du, dv) = sum c[a,b] du^a dv^b =>
             d_u H = sum (a+1) c[a+1, b] du^a dv^b
             d_v H = sum (b+1) c[a, b+1] du^a dv^b
             d_uu H = sum (a+2)(a+1) c[a+2, b] du^a dv^b
             d_uv H = sum (a+1)(b+1) c[a+1, b+1] du^a dv^b
             d_vv H = sum (b+2)(b+1) c[a, b+2] du^a dv^b */
        t2d hu, hv, huu, huv, hvv;
        t2d_zero(&hu, K2); t2d_zero(&hv, K2); t2d_zero(&huu, K2); t2d_zero(&huv, K2); t2d_zero(&hvv, K2);
        for (int s = 0; s <= K2; s++) {
            for (int b = 0; b <= s; b++) {
                int a = s - b, id = t2d_idx(a, b);
                hu.c[id]  = qd_mul_d(H.c[t2d_idx(a + 1, b)], (double)(a + 1));
                hv.c[id]  = qd_mul_d(H.c[t2d_idx(a, b + 1)], (double)(b + 1));
                huu.c[id] = qd_mul_d(H.c[t2d_idx(a + 2, b)], (double)((a + 2) * (a + 1)));
                huv.c[id] = qd_mul_d(H.c[t2d_idx(a + 1, b + 1)], (double)((a + 1) * (b + 1)));
                hvv.c[id] = qd_mul_d(H.c[t2d_idx(a, b + 2)], (double)((b + 2) * (b + 1)));
            }
        }
        t2d hu2, hv2, huhv, g, g3, ig32, one, p_hv2, p_hu2, t1, t2, t3, num, pde;
        t2d_const(&one, qd_one(), K2);
        t2d_mul(&hu, &hu, &hu2, K2);
        t2d_mul(&hv, &hv, &hv2, K2);
        t2d_mul(&hu, &hv, &huhv, K2);
        t2d_add(&hu2, &hv2, &g, K2);
        g.c[0] = qd_add(g.c[0], qd_one());
        t2d_pow_const(&g, qd_from_d(-1.5), &ig32, K2);
        t2d_add(&one, &hv2, &p_hv2, K2);
        t2d_add(&one, &hu2, &p_hu2, K2);
        t2d_mul(&p_hv2, &huu, &t1, K2);
        t2d_mul(&huhv, &huv, &t2, K2);
        t2d_mul(&p_hu2, &hvv, &t3, K2);
        t2d_scale(&t2, qd_from_d(-2.0), &t2, K2);
        t2d_add(&t1, &t2, &num, K2);
        t2d_add(&num, &t3, &num, K2);
        t2d_mul(&num, &ig32, &pde, K2);
        pde.c[0] = qd_add(pde.c[0], dp);
        (void)g3;

        double *dst = pde_t2d2_qd4 + (size_t)i * 6 * 4;
        for (int j = 0; j < 6; j++) {
            dst[4*j] = pde.c[j].x[0]; dst[4*j+1] = pde.c[j].x[1];
            dst[4*j+2] = pde.c[j].x[2]; dst[4*j+3] = pde.c[j].x[3];
        }
    }
}

/* Helper to read corner coords (u0, v0, h0, M) back into Python */
void a15_ctx_get_corner_info(void *p, int face_id, int c_idx, double *out_7_qd4) {
    a15_ctx_t *ctx = (a15_ctx_t *)p;
    const corner_so3_t *c = (face_id == 0) ? &ctx->f1_c[c_idx] : &ctx->f2_c[c_idx];
    qd arr[7] = {c->u0, c->v0, c->h0, c->M[0][0], c->M[0][1], c->M[1][0], c->M[1][1]};
    for (int i = 0; i < 7; i++)
        for (int k = 0; k < 4; k++) out_7_qd4[4*i + k] = arr[i].x[k];
}

/* Fast exact 64-digit vectorized array helpers for Jacobian assembly */
void a15_qd_add_arr(size_t n, const double *a, const double *b, double *out) {
    for (size_t i = 0; i < n; i++) {
        qd va = qd_make(a[4*i], a[4*i+1], a[4*i+2], a[4*i+3]);
        qd vb = qd_make(b[4*i], b[4*i+1], b[4*i+2], b[4*i+3]);
        qd s = qd_add(va, vb);
        out[4*i] = s.x[0]; out[4*i+1] = s.x[1]; out[4*i+2] = s.x[2]; out[4*i+3] = s.x[3];
    }
}

void a15_qd_sub_arr(size_t n, const double *a, const double *b, double *out) {
    for (size_t i = 0; i < n; i++) {
        qd va = qd_make(a[4*i], a[4*i+1], a[4*i+2], a[4*i+3]);
        qd vb = qd_make(b[4*i], b[4*i+1], b[4*i+2], b[4*i+3]);
        qd s = qd_sub(va, vb);
        out[4*i] = s.x[0]; out[4*i+1] = s.x[1]; out[4*i+2] = s.x[2]; out[4*i+3] = s.x[3];
    }
}

/* Compute out[i, j] = sum_{t=0..nterms-1} w[t, i] * M[t, i, j] in exact 64-digit qd!
   w_qd4: (nterms, m, 4), M_qd4: (nterms, m, n, 4), out_qd4: (m, n, 4). */
void a15_qd_row_lincomb(int m, int n, int nterms, const double *w_qd4,
                        const double *M_qd4, double *out_qd4) {
    size_t mn = (size_t)m * n;
    for (int i = 0; i < m; i++) {
        qd wt[16];
        for (int t = 0; t < nterms; t++) {
            const double *pw = w_qd4 + ((size_t)t * m + i) * 4;
            wt[t] = qd_make(pw[0], pw[1], pw[2], pw[3]);
        }
        for (int j = 0; j < n; j++) {
            qd acc = qd_zero();
            for (int t = 0; t < nterms; t++) {
                if (wt[t].x[0] == 0.0) continue;
                const double *pm = M_qd4 + ((size_t)t * mn + (size_t)i * n + j) * 4;
                qd mv = qd_make(pm[0], pm[1], pm[2], pm[3]);
                acc = qd_add(acc, qd_mul(wt[t], mv));
            }
            double *po = out_qd4 + ((size_t)i * n + j) * 4;
            po[0] = acc.x[0]; po[1] = acc.x[1]; po[2] = acc.x[2]; po[3] = acc.x[3];
        }
    }
}

/* Fast exact 64-digit CMC/minimal PDE residual from Taylor2D(2) of h (shape [npts, 6, 4]).
   Note Taylor2D(2) stores [h, hu, hv, huu/2, huv, hvv/2]. */
void a15_eval_pde_from_h_t2d2(int npts, const double *h_t2d2_qd4, const double *dp_qd4,
                              double *res_qd4) {
    qd dp = qd_make(dp_qd4[0], dp_qd4[1], dp_qd4[2], dp_qd4[3]);
    for (int i = 0; i < npts; i++) {
        const double *s = h_t2d2_qd4 + (size_t)i * 6 * 4;
        qd hu  = qd_make(s[4], s[5], s[6], s[7]);
        qd hv  = qd_make(s[8], s[9], s[10], s[11]);
        qd huu = qd_mul_d(qd_make(s[12], s[13], s[14], s[15]), 2.0);
        qd huv = qd_make(s[16], s[17], s[18], s[19]);
        qd hvv = qd_mul_d(qd_make(s[20], s[21], s[22], s[23]), 2.0);
        qd hu2 = qd_sqr(hu), hv2 = qd_sqr(hv);
        qd g = qd_add(qd_one(), qd_add(hu2, hv2));
        qd ig32 = qd_inv(qd_mul(g, qd_sqrt(g)));
        qd t1 = qd_mul(qd_add(qd_one(), hv2), huu);
        qd t2 = qd_mul_d(qd_mul(qd_mul(hu, hv), huv), -2.0);
        qd t3 = qd_mul(qd_add(qd_one(), hu2), hvv);
        qd r = qd_add(qd_mul(qd_add(qd_add(t1, t2), t3), ig32), dp);
        double *d = res_qd4 + (size_t)i * 4;
        d[0] = r.x[0]; d[1] = r.x[1]; d[2] = r.x[2]; d[3] = r.x[3];
    }
}

/* Fast exact 64-digit Coons transfinite patch + Jacobian weights WJ[m*m] in C99 (zero Python GIL!).
   bot, top, lft, rgt: shape [m, 2, 4] (u, v); corners c00,c10,c11,c01: shape [2, 4];
   D_qd4: shape [m, m, 4] (GL diff matrix). Outputs U_out, V_out, WJ_out: shape [m*m, 4]. */
void a15_qd_transfinite_grid(int m, const double *t_qd4, const double *w_qd4, const double *D_qd4,
                             const double *bot_qd4, const double *top_qd4,
                             const double *lft_qd4, const double *rgt_qd4,
                             const double *corners_qd4,
                             double *U_out_qd4, double *V_out_qd4, double *WJ_out_qd4) {
    size_t mm = (size_t)m * m;
    qd *t = (qd *)malloc((size_t)m * sizeof(qd));
    qd *w = (qd *)malloc((size_t)m * sizeof(qd));
    qd *D = (qd *)malloc(mm * sizeof(qd));
    qd *Pu = (qd *)malloc(mm * sizeof(qd));
    qd *Pv = (qd *)malloc(mm * sizeof(qd));
    qd *bu = (qd *)malloc((size_t)m * sizeof(qd)), *bv = (qd *)malloc((size_t)m * sizeof(qd));
    qd *tu = (qd *)malloc((size_t)m * sizeof(qd)), *tv = (qd *)malloc((size_t)m * sizeof(qd));
    qd *lu = (qd *)malloc((size_t)m * sizeof(qd)), *lv = (qd *)malloc((size_t)m * sizeof(qd));
    qd *ru = (qd *)malloc((size_t)m * sizeof(qd)), *rv = (qd *)malloc((size_t)m * sizeof(qd));
    for (int i = 0; i < m; i++) {
        t[i] = qd_make(t_qd4[4*i], t_qd4[4*i+1], t_qd4[4*i+2], t_qd4[4*i+3]);
        w[i] = qd_make(w_qd4[4*i], w_qd4[4*i+1], w_qd4[4*i+2], w_qd4[4*i+3]);
        bu[i] = qd_make(bot_qd4[8*i], bot_qd4[8*i+1], bot_qd4[8*i+2], bot_qd4[8*i+3]);
        bv[i] = qd_make(bot_qd4[8*i+4], bot_qd4[8*i+5], bot_qd4[8*i+6], bot_qd4[8*i+7]);
        tu[i] = qd_make(top_qd4[8*i], top_qd4[8*i+1], top_qd4[8*i+2], top_qd4[8*i+3]);
        tv[i] = qd_make(top_qd4[8*i+4], top_qd4[8*i+5], top_qd4[8*i+6], top_qd4[8*i+7]);
        lu[i] = qd_make(lft_qd4[8*i], lft_qd4[8*i+1], lft_qd4[8*i+2], lft_qd4[8*i+3]);
        lv[i] = qd_make(lft_qd4[8*i+4], lft_qd4[8*i+5], lft_qd4[8*i+6], lft_qd4[8*i+7]);
        ru[i] = qd_make(rgt_qd4[8*i], rgt_qd4[8*i+1], rgt_qd4[8*i+2], rgt_qd4[8*i+3]);
        rv[i] = qd_make(rgt_qd4[8*i+4], rgt_qd4[8*i+5], rgt_qd4[8*i+6], rgt_qd4[8*i+7]);
    }
    for (size_t idx = 0; idx < mm; idx++)
        D[idx] = qd_make(D_qd4[4*idx], D_qd4[4*idx+1], D_qd4[4*idx+2], D_qd4[4*idx+3]);
    qd c00u = qd_make(corners_qd4[0], corners_qd4[1], corners_qd4[2], corners_qd4[3]);
    qd c00v = qd_make(corners_qd4[4], corners_qd4[5], corners_qd4[6], corners_qd4[7]);
    qd c10u = qd_make(corners_qd4[8], corners_qd4[9], corners_qd4[10], corners_qd4[11]);
    qd c10v = qd_make(corners_qd4[12], corners_qd4[13], corners_qd4[14], corners_qd4[15]);
    qd c11u = qd_make(corners_qd4[16], corners_qd4[17], corners_qd4[18], corners_qd4[19]);
    qd c11v = qd_make(corners_qd4[20], corners_qd4[21], corners_qd4[22], corners_qd4[23]);
    qd c01u = qd_make(corners_qd4[24], corners_qd4[25], corners_qd4[26], corners_qd4[27]);
    qd c01v = qd_make(corners_qd4[28], corners_qd4[29], corners_qd4[30], corners_qd4[31]);
    qd one = qd_one();
    for (int i = 0; i < m; i++) {
        qd a = t[i], oma = qd_sub(one, a);
        for (int j = 0; j < m; j++) {
            qd b = t[j], omb = qd_sub(one, b);
            qd u_ij = qd_add(qd_add(qd_mul(omb, bu[i]), qd_mul(b, tu[i])),
                             qd_add(qd_mul(oma, lu[j]), qd_mul(a, ru[j])));
            qd u_bl = qd_add(qd_add(qd_mul(qd_mul(oma, omb), c00u), qd_mul(qd_mul(a, omb), c10u)),
                             qd_add(qd_mul(qd_mul(a, b), c11u), qd_mul(qd_mul(oma, b), c01u)));
            qd v_ij = qd_add(qd_add(qd_mul(omb, bv[i]), qd_mul(b, tv[i])),
                             qd_add(qd_mul(oma, lv[j]), qd_mul(a, rv[j])));
            qd v_bl = qd_add(qd_add(qd_mul(qd_mul(oma, omb), c00v), qd_mul(qd_mul(a, omb), c10v)),
                             qd_add(qd_mul(qd_mul(a, b), c11v), qd_mul(qd_mul(oma, b), c01v)));
            size_t id = (size_t)i * m + j;
            Pu[id] = qd_sub(u_ij, u_bl);
            Pv[id] = qd_sub(v_ij, v_bl);
        }
    }
    for (int i = 0; i < m; i++) {
        const qd *Di = D + (size_t)i * m;
        for (int j = 0; j < m; j++) {
            const qd *Dj = D + (size_t)j * m;
            qd dua = qd_zero(), dva = qd_zero(), dub = qd_zero(), dvb = qd_zero();
            for (int k = 0; k < m; k++) {
                qd dik = Di[k], djk = Dj[k];
                dua = qd_add(dua, qd_mul(dik, Pu[(size_t)k * m + j]));
                dva = qd_add(dva, qd_mul(dik, Pv[(size_t)k * m + j]));
                dub = qd_add(dub, qd_mul(djk, Pu[(size_t)i * m + k]));
                dvb = qd_add(dvb, qd_mul(djk, Pv[(size_t)i * m + k]));
            }
            qd jac = qd_abs(qd_sub(qd_mul(dua, dvb), qd_mul(dva, dub)));
            qd wj = qd_mul(qd_mul(w[i], w[j]), jac);
            size_t id = (size_t)i * m + j;
            U_out_qd4[4*id] = Pu[id].x[0]; U_out_qd4[4*id+1] = Pu[id].x[1]; U_out_qd4[4*id+2] = Pu[id].x[2]; U_out_qd4[4*id+3] = Pu[id].x[3];
            V_out_qd4[4*id] = Pv[id].x[0]; V_out_qd4[4*id+1] = Pv[id].x[1]; V_out_qd4[4*id+2] = Pv[id].x[2]; V_out_qd4[4*id+3] = Pv[id].x[3];
            WJ_out_qd4[4*id] = wj.x[0]; WJ_out_qd4[4*id+1] = wj.x[1]; WJ_out_qd4[4*id+2] = wj.x[2]; WJ_out_qd4[4*id+3] = wj.x[3];
        }
    }
    free(t); free(w); free(D); free(Pu); free(Pv);
    free(bu); free(bv); free(tu); free(tv); free(lu); free(lv); free(ru); free(rv);
}

void a15_qd_vol_sum(int npts, const double *U_qd4, const double *V_qd4,
                    const double *h_t2d1_qd4, const double *WJ_qd4, double *vol_out_qd4) {
    qd acc = qd_zero();
    for (int i = 0; i < npts; i++) {
        qd u  = qd_make(U_qd4[4*i], U_qd4[4*i+1], U_qd4[4*i+2], U_qd4[4*i+3]);
        qd v  = qd_make(V_qd4[4*i], V_qd4[4*i+1], V_qd4[4*i+2], V_qd4[4*i+3]);
        const double *s = h_t2d1_qd4 + (size_t)i * 3 * 4;
        qd h  = qd_make(s[0], s[1], s[2], s[3]);
        qd hu = qd_make(s[4], s[5], s[6], s[7]);
        qd hv = qd_make(s[8], s[9], s[10], s[11]);
        qd wj = qd_make(WJ_qd4[4*i], WJ_qd4[4*i+1], WJ_qd4[4*i+2], WJ_qd4[4*i+3]);
        qd term = qd_sub(h, qd_add(qd_mul(u, hu), qd_mul(v, hv)));
        acc = qd_add(acc, qd_mul(wj, term));
    }
    acc = qd_mul_d(acc, 8.0);
    vol_out_qd4[0] = acc.x[0]; vol_out_qd4[1] = acc.x[1]; vol_out_qd4[2] = acc.x[2]; vol_out_qd4[3] = acc.x[3];
}


