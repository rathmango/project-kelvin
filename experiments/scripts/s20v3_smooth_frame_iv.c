/*
 * s20v3_smooth_frame_iv.c — 106-Bit Outward-Rounded C99 Certifier for Spec S20v3:
 *   1. Exact C^{5,1} degree-11 clamped smoothstep6 (S_6) smooth-frame evaluator
 *      eval_h_face_t2d_tm_s6 (identical to surrogate h_0 on r <= r_core and r >= r_out,
 *      differing from C^{4,1} smoothstep5 only across the 4 log-polar ring overlaps!).
 *   2. 16-thread 106-bit polar certifier for weighted sup norms of:
 *        - delta_h = h_0 - h_sm (k = 0..4, unweighted & r^{k-1+0.36}-weighted)
 *        - r^{2.36} |D^4 h_0|_F and r^{2.36} |D^4 h_sm|_F on r in [r_core, r_out].
 *   3. 16-thread 106-bit bulk box certifier for |D^4 h_0|_F = |D^4 h_sm|_F on r >= r_out.
 *   4. Exact 106-bit e48 Hanzawa strip-pullback geometry certifier (1D curve jets up to K=4
 *      for gamma_{1b}, gamma_{1a}, gamma_2 and smooth transverse basis q_{1b}, q_{1a}).
 *
 * Reuses the pinned zero-libm-trust s20v2_gate20a2a_iv_core.c directly (zero duplication).
 *
 * Compilation:
 *   clang -O3 -ffp-contract=off -march=native -shared -fPIC -Wall -Wextra -Werror \
 *     -o experiments/scripts/libs20v3_smooth_frame_iv.so experiments/scripts/s20v3_smooth_frame_iv.c -lm -lpthread
 */

#include "s20v2_gate20a2a_iv_core.c"

/* ============================================================================
 * 1. Exact C^{5,1} Degree-11 Clamped Smoothstep6:
 *    S_6(t) = t^6 * (462 - 1980*t + 3465*t^2 - 3080*t^3 + 1386*t^4 - 252*t^5)
 *    Satisfies S_6(0)=0, S_6(1)=1, S_6^{(1..5)}(0) = S_6^{(1..5)}(1) = 0.
 * ============================================================================ */

static void t2d_tm_smoothstep6(const t2d_tm *t, t2d_tm *out, int K) {
    /* Exact binomial Taylor expansion around midpoint t0 of t->c[0]:
     *   S_6(t0 + dt) = sum_{j=0}^{11} a_j (t0 + dt)^j = sum_{k=0}^K g_k(dt) * (d^k t) */
    static const double a[12] = {
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        462.0, -1980.0, 3465.0, -3080.0, 1386.0, -252.0
    };
    static const double bin11[12][5] = {
        {1,0,0,0,0}, {1,1,0,0,0}, {1,2,1,0,0}, {1,3,3,1,0},
        {1,4,6,4,1}, {1,5,10,10,5}, {1,6,15,20,15}, {1,7,21,35,35},
        {1,8,28,56,70}, {1,9,36,84,126}, {1,10,45,120,210}, {1,11,55,165,330}
    };
    int P = t->P;
    ddiv t0 = ddiv_make(t->c[0].c[0].hi, t->c[0].c[0].lo, 0.0);
    tm2d dt = t->c[0];
    dt.c[0] = ddiv_sub(dt.c[0], t0);
    tm2d gk[T2D_TM_MAX_K + 1];
    for (int k = 0; k <= K; k++) {
        tm2d acc;
        tm2d_const(&acc, ddiv_mul_d(ddiv_from_d(a[11]), bin11[11][k]), P);
        for (int j = 10; j >= k; j--) {
            tm2d tmp;
            tm2d_mul(&acc, &dt, &tmp);
            tmp.c[0] = ddiv_add(tmp.c[0], ddiv_mul_d(ddiv_from_d(a[j]), bin11[j][k]));
            acc = tmp;
        }
        gk[k] = acc;
    }
    t2d_tm_compose_1d(t, gk, out, K);
}

static void ddiv_s6_derivs_on_0_hi(double hi, ddiv out_dk_over_fact[5]) {
    double mid = 0.5 * hi;
    double rad = ddiv_up_add(maxd(ddiv_up_add(hi, -mid), mid), 1e-300);
    ddiv t = ddiv_make(mid, 0.0, rad);
    ddiv t2 = ddiv_mul(t, t), t3 = ddiv_mul(t2, t), t4 = ddiv_mul(t2, t2);
    ddiv t5 = ddiv_mul(t4, t), t6 = ddiv_mul(t4, t2);
    /* S_6(t)/0! */
    ddiv p0 = ddiv_add(ddiv_from_d(462.0), ddiv_mul(t, ddiv_add(ddiv_from_d(-1980.0),
              ddiv_mul(t, ddiv_add(ddiv_from_d(3465.0), ddiv_mul(t, ddiv_add(ddiv_from_d(-3080.0),
              ddiv_mul(t, ddiv_add(ddiv_from_d(1386.0), ddiv_mul_d(t, -252.0))))))))));
    out_dk_over_fact[0] = ddiv_mul(t6, p0);
    /* S_6'(t)/1! = t^5 * (2772 - 13860t + 27720t^2 - 27720t^3 + 13860t^4 - 2772t^5) */
    ddiv p1 = ddiv_add(ddiv_from_d(2772.0), ddiv_mul(t, ddiv_add(ddiv_from_d(-13860.0),
              ddiv_mul(t, ddiv_add(ddiv_from_d(27720.0), ddiv_mul(t, ddiv_add(ddiv_from_d(-27720.0),
              ddiv_mul(t, ddiv_add(ddiv_from_d(13860.0), ddiv_mul_d(t, -2772.0))))))))));
    out_dk_over_fact[1] = ddiv_mul(t5, p1);
    /* S_6''(t)/2! = t^4 * (6930 - 41580t + 97020t^2 - 110880t^3 + 62370t^4 - 13860t^5) */
    ddiv p2 = ddiv_add(ddiv_from_d(6930.0), ddiv_mul(t, ddiv_add(ddiv_from_d(-41580.0),
              ddiv_mul(t, ddiv_add(ddiv_from_d(97020.0), ddiv_mul(t, ddiv_add(ddiv_from_d(-110880.0),
              ddiv_mul(t, ddiv_add(ddiv_from_d(62370.0), ddiv_mul_d(t, -13860.0))))))))));
    out_dk_over_fact[2] = ddiv_mul(t4, p2);
    /* S_6'''(t)/3! = t^3 * (9240 - 69300t + 194040t^2 - 258720t^3 + 166320t^4 - 41580t^5) */
    ddiv p3 = ddiv_add(ddiv_from_d(9240.0), ddiv_mul(t, ddiv_add(ddiv_from_d(-69300.0),
              ddiv_mul(t, ddiv_add(ddiv_from_d(194040.0), ddiv_mul(t, ddiv_add(ddiv_from_d(-258720.0),
              ddiv_mul(t, ddiv_add(ddiv_from_d(166320.0), ddiv_mul_d(t, -41580.0))))))))));
    out_dk_over_fact[3] = ddiv_mul(t3, p3);
    /* S_6^(4)(t)/4! = t^2 * (6930 - 69300t + 242550t^2 - 388080t^3 + 291060t^4 - 83160t^5) */
    ddiv p4 = ddiv_add(ddiv_from_d(6930.0), ddiv_mul(t, ddiv_add(ddiv_from_d(-69300.0),
              ddiv_mul(t, ddiv_add(ddiv_from_d(242550.0), ddiv_mul(t, ddiv_add(ddiv_from_d(-388080.0),
              ddiv_mul(t, ddiv_add(ddiv_from_d(291060.0), ddiv_mul_d(t, -83160.0))))))))));
    out_dk_over_fact[4] = ddiv_mul(t2, p4);
}

static int t2d_tm_clamped_smoothstep6(const t2d_tm *tt, t2d_tm *out, int K) {
    int P = tt->P;
    ddiv rng = tm2d_range(&tt->c[0]);
    double lo = ddiv_lo_d(rng), hi = ddiv_hi_d(rng);
    if (hi <= 0.0) { t2d_tm_zero(out, K, P); return 1; }
    if (lo >= 1.0) { t2d_tm_const_ddiv(out, ddiv_one(), K, P); return 1; }
    if (lo >= 0.0 && hi <= 1.0) { t2d_tm_smoothstep6(tt, out, K); return 1; }
    /* Straddling t=0 or t=1 by <= 0.01: exact hull of S_6^{(k)} on [0, hi] or [lo, 1] */
    if (lo < 0.0 && hi > 0.0 && hi <= 0.01 && (hi - lo) <= 0.02) {
        ddiv dk[5];
        ddiv_s6_derivs_on_0_hi(hi, dk);
        tm2d gk[T2D_TM_MAX_K + 1];
        for (int k = 0; k <= K; k++) {
            double h_lo = mind(0.0, ddiv_lo_d(dk[k])), h_hi = maxd(0.0, ddiv_hi_d(dk[k]));
            double m = 0.5 * (h_lo + h_hi);
            double r = ddiv_up_add(maxd(ddiv_up_add(h_hi, -m), ddiv_up_add(m, -h_lo)), 1e-300);
            tm2d_const(&gk[k], ddiv_make(m, 0.0, r), P);
        }
        t2d_tm_compose_1d(tt, gk, out, K);
        return 1;
    }
    if (lo < 1.0 && hi > 1.0 && (1.0 - lo) <= 0.01 && (hi - lo) <= 0.02) {
        double d1 = ddiv_up_add(1.0, -lo);
        ddiv dk[5];
        ddiv_s6_derivs_on_0_hi(d1, dk);
        /* S_6(1 - u) = 1 - S_6(u) => S_6^{(k)}(t) = (-1)^{k-1} S_6^{(k)}(1 - t) for k >= 1 */
        tm2d gk[T2D_TM_MAX_K + 1];
        for (int k = 0; k <= K; k++) {
            ddiv v;
            if (k == 0) v = ddiv_sub(ddiv_one(), dk[0]);
            else        v = (k % 2 == 1) ? dk[k] : ddiv_neg(dk[k]);
            double h_lo = (k == 0) ? mind(1.0, ddiv_lo_d(v)) : mind(0.0, ddiv_lo_d(v));
            double h_hi = (k == 0) ? maxd(1.0, ddiv_hi_d(v)) : maxd(0.0, ddiv_hi_d(v));
            double m = 0.5 * (h_lo + h_hi);
            double r = ddiv_up_add(maxd(ddiv_up_add(h_hi, -m), ddiv_up_add(m, -h_lo)), 1e-300);
            tm2d_const(&gk[k], ddiv_make(m, 0.0, r), P);
        }
        t2d_tm_compose_1d(tt, gk, out, K);
        return 1;
    }
    return 0;
}

/* Exact C^{5,1} smooth-frame evaluator h_sm(u, v) using S_6 instead of S_5.
 * Note: identical to eval_h_face_t2d_tm_ex for regime == 0 (r >= r_out) and r <= r_core! */
static double jet_frob_norm_ub(const t2d_tm *h, int k);

static int eval_h_face_s5_s6_diff_ex(const g20a2a_ctx_t *ctx, int face_id,
                                     const tm2d *u, const tm2d *v,
                                     const polar_hint_t *hint, int K,
                                     t2d_tm *h0_out, t2d_tm *hsm_out, t2d_tm *dh_out,
                                     double *extra10_out,
                                     double r_lo_cell, double r_hi_cell) {
    const face_ring_iv_t *cfg = &ctx->fspec[face_id];
    const corner_so3_iv_t *cs = (face_id == 0) ? ctx->f1_c : ctx->f2_c;
    double mir_sgn = (face_id == 0) ? 1.0 : -1.0;
    int P = u->P;

    t2d_tm tu, tv;
    t2d_tm_var_u(&tu, u, K);
    t2d_tm_var_v(&tv, v, K);

    int active_corner = -1;
    int regime = 0;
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
        if (!(ddiv_lo_d(r2_rng) > 0.0)) return 0;
        if (!(ddiv_lo_d(r2_rng) > 0.25 * ddiv_hi_d(r2_rng))) return 0;
        tm2d_sqrt(&r2, &r);
        if (!(ddiv_lo_d(tm2d_range(&r)) > 0.0)) return 0;
        tm2d xi;
        tm2d_log(&r, &xi);
        ddiv xi_rng = tm2d_range(&xi);
        double xlo = ddiv_lo_d(xi_rng), xhi = ddiv_hi_d(xi_rng);
        if (xlo >= xiM_hi) continue;
        if (xlo < -25.0) return 0;
        if (active_corner >= 0) return 0;
        active_corner = c;
        xi_lo_act = xlo; xi_hi_act = xhi;
        regime = (xhi <= bulk_a_lo) ? 2 : 1;

        tdx_act = tu; tdx_act.c[0].c[0] = ddiv_sub(tdx_act.c[0].c[0], cs[c].u0);
        tdy_act = tv; tdy_act.c[0].c[0] = ddiv_sub(tdy_act.c[0].c[0], cs[c].v0);
        t2d_tm dx2t, dy2t, r2t;
        t2d_tm_mul(&tdx_act, &tdx_act, &dx2t, K);
        t2d_tm_mul(&tdy_act, &tdy_act, &dy2t, K);
        t2d_tm_add(&dx2t, &dy2t, &r2t, K);
        t2d_tm_sqrt(&r2t, &tr_act, K);
        t2d_tm_log(&tr_act, &txi_act, K);
    }

    t2d_tm_zero(h0_out, K, P);
    t2d_tm_zero(hsm_out, K, P);
    t2d_tm_zero(dh_out, K, P);

    t2d_tm chi_s5, chi_s6, chi_diff;
    if (regime == 0) {
        t2d_tm_const_ddiv(&chi_s5, ddiv_one(), K, P);
        t2d_tm_const_ddiv(&chi_s6, ddiv_one(), K, P);
        t2d_tm_zero(&chi_diff, K, P);
    } else if (regime == 1) {
        t2d_tm tt = txi_act;
        tt.c[0].c[0] = ddiv_sub(tt.c[0].c[0], cfg->bulk_a);
        t2d_tm_scale(&tt, cfg->inv_2delta, &tt, K);
        if (!t2d_tm_clamped_smoothstep5(&tt, &chi_s5, K)) return 0;
        if (!t2d_tm_clamped_smoothstep6(&tt, &chi_s6, K)) return 0;
        t2d_tm_sub(&chi_s5, &chi_s6, &chi_diff, K);
    }

    t2d_tm s_other;
    t2d_tm_zero(&s_other, K, P);
    if (regime == 2) {
        t2d_tm s_act;
        if (!eval_corner_so3_t2d_tm_ex(&cs[active_corner], u, v, has_polar_act ? hint : NULL, K, &s_act)) return 0;
        *h0_out = s_act;
        *hsm_out = s_act;
    } else {
        tm2d neg_v;
        tm2d_neg(v, &neg_v);
        for (int c = 0; c < 3; c++) {
            t2d_tm sc;
            const polar_hint_t *ch = (has_polar_act && c == active_corner) ? hint : NULL;
            if (!eval_corner_so3_t2d_tm_ex(&cs[c], u, v, ch, K, &sc)) return 0;
            if (regime == 1 && c == active_corner) {
                t2d_tm_add(h0_out, &sc, h0_out, K);
                t2d_tm_add(hsm_out, &sc, hsm_out, K);
            } else {
                t2d_tm_add(&s_other, &sc, &s_other, K);
            }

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
        t2d_tm pb, bdiff;
        eval_bulk_rect_t2d_tm(cfg, u, v, K, &pb);
        t2d_tm_add(&s_other, &pb, &bdiff, K);
        if (regime == 0) {
            t2d_tm_add(h0_out, &bdiff, h0_out, K);
            t2d_tm_add(hsm_out, &bdiff, hsm_out, K);
        } else {
            t2d_tm p5, p6, pd;
            t2d_tm_mul(&chi_s5, &bdiff, &p5, K);
            t2d_tm_mul(&chi_s6, &bdiff, &p6, K);
            t2d_tm_mul(&chi_diff, &bdiff, &pd, K);
            t2d_tm_add(h0_out, &p5, h0_out, K);
            t2d_tm_add(hsm_out, &p6, hsm_out, K);
            t2d_tm_add(dh_out, &pd, dh_out, K);
            if (extra10_out && r_lo_cell > 0.0 && r_hi_cell > 0.0) {
                static const double exps[5] = { -1.64, -0.64, 0.36, 1.36, 2.36 };
                for (int k = 0; k <= K && k <= 4; k++) {
                    double rb = (exps[k] < 0.0) ? r_lo_cell : r_hi_cell;
                    double rw = ddiv_hi_d(ddiv_pow(ddiv_from_d(rb), ddiv_from_d(exps[k])));
                    double v_ub = ddiv_up_mul(rw, jet_frob_norm_ub(&bdiff, k));
                    extra10_out[k] = maxd(extra10_out[k], v_ub);
                }
            }
        }
    }

    if (active_corner >= 0) {
        int c = active_corner;
        int M = cfg->n_rings;
        int act_k[4], act_tr[4], n_act = 0;
        t2d_tm act_phi5[4], act_phi6[4], act_phid[4];
        for (int k = 0; k < M; k++) {
            ddiv alo, ahi, blo, bhi;
            iv_ring_bounds(cfg, k, &alo, &ahi, &blo, &bhi);
            if (xi_hi_act <= ddiv_lo_d(alo) || xi_lo_act >= ddiv_hi_d(bhi)) continue;
            t2d_tm p5, p6, pd;
            int has_up = (xi_lo_act < ddiv_hi_d(ahi));
            int has_dn = (xi_hi_act > ddiv_lo_d(blo));
            if (has_up && has_dn) return 0; /* ring ramps must remain strictly disjoint */
            if (has_up) {
                t2d_tm tt = txi_act;
                tt.c[0].c[0] = ddiv_sub(tt.c[0].c[0], alo);
                t2d_tm_scale(&tt, cfg->inv_2delta, &tt, K);
                if (!t2d_tm_clamped_smoothstep5(&tt, &p5, K)) return 0;
                if (!t2d_tm_clamped_smoothstep6(&tt, &p6, K)) return 0;
                t2d_tm_sub(&p5, &p6, &pd, K);
            } else if (has_dn) {
                t2d_tm tt = txi_act, s5, s6;
                tt.c[0].c[0] = ddiv_sub(tt.c[0].c[0], blo);
                t2d_tm_scale(&tt, cfg->inv_2delta, &tt, K);
                if (!t2d_tm_clamped_smoothstep5(&tt, &s5, K)) return 0;
                if (!t2d_tm_clamped_smoothstep6(&tt, &s6, K)) return 0;
                t2d_tm_scale(&s5, ddiv_from_d(-1.0), &p5, K);
                p5.c[0].c[0] = ddiv_add(p5.c[0].c[0], ddiv_one());
                t2d_tm_scale(&s6, ddiv_from_d(-1.0), &p6, K);
                p6.c[0].c[0] = ddiv_add(p6.c[0].c[0], ddiv_one());
                t2d_tm_sub(&s6, &s5, &pd, K);
            } else {
                t2d_tm_const_ddiv(&p5, ddiv_one(), K, P);
                t2d_tm_const_ddiv(&p6, ddiv_one(), K, P);
                t2d_tm_zero(&pd, K, P);
            }
            act_k[n_act] = k;
            act_tr[n_act] = (has_up || has_dn) ? 1 : 0;
            act_phi5[n_act] = p5;
            act_phi6[n_act] = p6;
            act_phid[n_act] = pd;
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

            double ring_tr_cell[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
            for (int ai = 0; ai < n_act; ai++) {
                int k = act_k[ai];
                int rk = c * M + k;
                int off = cfg->ring_off[rk], cnt = cfg->ring_cnt[rk];
                if (cnt == 0) continue;
                ddiv alo, ahi, blo, bhi;
                iv_ring_bounds(cfg, k, &alo, &ahi, &blo, &bhi);

                ddiv xi_mid = ddiv_ldexp(ddiv_add(alo, bhi), -1);
                ddiv xi_half = ddiv_ldexp(ddiv_sub(bhi, alo), -1);
                ddiv r_mid = ddiv_exp(xi_mid);
                ddiv r_sc = ddiv_pow(r_mid, cfg->gamma_scale);
                t2d_tm r_hat, r_pow_t, W_unbl;
                t2d_tm_scale(&tr_act, ddiv_inv(r_mid), &r_hat, K);
                t2d_tm_const_ddiv(&r_pow_t, ddiv_one(), K, P);
                for (int pw = 0; pw < cfg->r_pow; pw++) {
                    t2d_tm tmp; t2d_tm_mul(&r_pow_t, &r_hat, &tmp, K); r_pow_t = tmp;
                }
                W_unbl = r_pow_t;
                if (has_odd) {
                    t2d_tm tmp; t2d_tm_mul(&W_unbl, &odd_pref, &tmp, K); W_unbl = tmp;
                }
                t2d_tm_scale(&W_unbl, r_sc, &W_unbl, K);

                t2d_tm hat_xi;
                hat_xi = txi_act;
                hat_xi.c[0].c[0] = ddiv_sub(hat_xi.c[0].c[0], xi_mid);
                t2d_tm_scale(&hat_xi, ddiv_inv(xi_half), &hat_xi, K);

                int max_a = 0, max_b = 0;
                for (int m = 0; m < cnt; m++) {
                    if (cfg->ring_a[off + m] > max_a) max_a = cfg->ring_a[off + m];
                    if (cfg->ring_b[off + m] > max_b) max_b = cfg->ring_b[off + m];
                }
                t2d_tm Ta[24], Tb[32];
                t2d_tm_cheb_seq(&hat_xi, max_a, Ta, K);
                t2d_tm_cheb_seq(&hat_th, max_b, Tb, K);

                t2d_tm psum;
                t2d_tm_zero(&psum, K, P);
                for (int m = 0; m < cnt; m++) {
                    int ia = cfg->ring_a[off + m], ib = cfg->ring_b[off + m];
                    t2d_tm prod;
                    t2d_tm_mul(&Ta[ia], &Tb[ib], &prod, K);
                    ddiv cm = cfg->coeffs[cfg->n_bulk + off + m];
                    int lenK = t2d_tm_len(K);
                    for (int s = 0; s < lenK; s++) tm2d_axpy(&psum.c[s], &prod.c[s], cm);
                }
                t2d_tm w_unbl, c5, c6, cd;
                t2d_tm_mul(&W_unbl, &psum, &w_unbl, K);
                if (extra10_out && act_tr[ai] && r_lo_cell > 0.0 && r_hi_cell > 0.0) {
                    static const double exps[5] = { -1.64, -0.64, 0.36, 1.36, 2.36 };
                    for (int kk = 0; kk <= K && kk <= 4; kk++) {
                        double rb = (exps[kk] < 0.0) ? r_lo_cell : r_hi_cell;
                        double rw = ddiv_hi_d(ddiv_pow(ddiv_from_d(rb), ddiv_from_d(exps[kk])));
                        ring_tr_cell[kk] = ddiv_up_add(ring_tr_cell[kk],
                                                       ddiv_up_mul(rw, jet_frob_norm_ub(&w_unbl, kk)));
                    }
                }
                t2d_tm_mul(&act_phi5[ai], &w_unbl, &c5, K);
                t2d_tm_mul(&act_phi6[ai], &w_unbl, &c6, K);
                t2d_tm_add(h0_out, &c5, h0_out, K);
                t2d_tm_add(hsm_out, &c6, hsm_out, K);
                if (act_tr[ai]) {
                    t2d_tm_mul(&act_phid[ai], &w_unbl, &cd, K);
                    t2d_tm_add(dh_out, &cd, dh_out, K);
                }
            }
            if (extra10_out) {
                for (int kk = 0; kk <= 4; kk++)
                    extra10_out[5 + kk] = maxd(extra10_out[5 + kk], ring_tr_cell[kk]);
            }
        }
    }
    return 1;
}

/* Frobenius norm of spatial derivative tensor of order k in {0..4} from t2d_tm jet h */
static double jet_frob_norm_ub(const t2d_tm *h, int k) {
    if (k == 0) return tm2d_abs_ub(&h->c[0]);
    if (k == 1) {
        double a = tm2d_abs_ub(&h->c[1]), b = tm2d_abs_ub(&h->c[2]);
        double s = ddiv_up_add(ddiv_up_mul(a, a), ddiv_up_mul(b, b));
        return (s > 0.0) ? ddiv_hi_d(ddiv_sqrt(ddiv_from_d(s))) : 0.0;
    }
    if (k == 2) {
        double h20 = ddiv_up_mul(2.0, tm2d_abs_ub(&h->c[3]));
        double h11 = tm2d_abs_ub(&h->c[4]);
        double h02 = ddiv_up_mul(2.0, tm2d_abs_ub(&h->c[5]));
        double s = ddiv_up_add(ddiv_up_add(ddiv_up_mul(h20, h20), ddiv_up_mul(2.0, ddiv_up_mul(h11, h11))),
                               ddiv_up_mul(h02, h02));
        return (s > 0.0) ? ddiv_hi_d(ddiv_sqrt(ddiv_from_d(s))) : 0.0;
    }
    if (k == 3) {
        double h30 = ddiv_up_mul(6.0, tm2d_abs_ub(&h->c[6]));
        double h21 = ddiv_up_mul(2.0, tm2d_abs_ub(&h->c[7]));
        double h12 = ddiv_up_mul(2.0, tm2d_abs_ub(&h->c[8]));
        double h03 = ddiv_up_mul(6.0, tm2d_abs_ub(&h->c[9]));
        double s = ddiv_up_add(
            ddiv_up_add(ddiv_up_mul(h30, h30), ddiv_up_mul(3.0, ddiv_up_mul(h21, h21))),
            ddiv_up_add(ddiv_up_mul(3.0, ddiv_up_mul(h12, h12)), ddiv_up_mul(h03, h03))
        );
        return (s > 0.0) ? ddiv_hi_d(ddiv_sqrt(ddiv_from_d(s))) : 0.0;
    }
    /* k == 4: c[10]=h40/24, c[11]=h31/6, c[12]=h22/4, c[13]=h13/6, c[14]=h04/24 */
    double h40 = ddiv_up_mul(24.0, tm2d_abs_ub(&h->c[10]));
    double h31 = ddiv_up_mul(6.0,  tm2d_abs_ub(&h->c[11]));
    double h22 = ddiv_up_mul(4.0,  tm2d_abs_ub(&h->c[12]));
    double h13 = ddiv_up_mul(6.0,  tm2d_abs_ub(&h->c[13]));
    double h04 = ddiv_up_mul(24.0, tm2d_abs_ub(&h->c[14]));
    double s = ddiv_up_add(
        ddiv_up_add(ddiv_up_mul(h40, h40), ddiv_up_mul(4.0, ddiv_up_mul(h31, h31))),
        ddiv_up_add(ddiv_up_mul(6.0, ddiv_up_mul(h22, h22)),
                    ddiv_up_add(ddiv_up_mul(4.0, ddiv_up_mul(h13, h13)), ddiv_up_mul(h04, h04)))
    );
    return (s > 0.0) ? ddiv_hi_d(ddiv_sqrt(ddiv_from_d(s))) : 0.0;
}

/* ============================================================================
 * 2A. Exact 106-Bit 2D K=5 Interval Jet (`j5_t`) for Smooth D^5 Bounds
 *     (Used ONLY on smooth regions r_c >= 0.066: Coons bulk & polar s_other + p_bulk!)
 * ============================================================================ */

typedef struct {
    ddiv c[21]; /* Taylor coeffs (1/(a!b!)) d_x^a d_y^b f, idx = (a+b)*(a+b+1)/2 + b, a+b <= 5 */
} j5_t;

static inline int j5_idx(int a, int b) {
    int s = a + b;
    return s * (s + 1) / 2 + b;
}

static inline void j5_zero(j5_t *out) {
    for (int i = 0; i < 21; i++) out->c[i] = ddiv_zero();
}

static inline void j5_add(const j5_t *a, const j5_t *b, j5_t *out) {
    for (int i = 0; i < 21; i++) out->c[i] = ddiv_add(a->c[i], b->c[i]);
}

static inline void j5_mul_deg(const j5_t *a, const j5_t *b, int K, j5_t *out) {
    j5_t r;
    j5_zero(&r);
    for (int s1 = 0; s1 <= K; s1++) {
        for (int b1 = 0; b1 <= s1; b1++) {
            ddiv ca = a->c[j5_idx(s1 - b1, b1)];
            if (ca.hi == 0.0 && ca.lo == 0.0 && ca.rad == 0.0) continue;
            for (int s2 = 0; s2 <= K - s1; s2++) {
                for (int b2 = 0; b2 <= s2; b2++) {
                    ddiv cb = b->c[j5_idx(s2 - b2, b2)];
                    if (cb.hi == 0.0 && cb.lo == 0.0 && cb.rad == 0.0) continue;
                    int id = j5_idx((s1 - b1) + (s2 - b2), b1 + b2);
                    r.c[id] = ddiv_add(r.c[id], ddiv_mul(ca, cb));
                }
            }
        }
    }
    *out = r;
}

static void j5_compose_2d(const j5_t *W, const j5_t *dr, const j5_t *dth, j5_t *out) {
    j5_t drp[6], dthp[6];
    j5_zero(&drp[0]);  drp[0].c[0] = ddiv_one();
    j5_zero(&dthp[0]); dthp[0].c[0] = ddiv_one();
    for (int m = 1; m <= 5; m++) {
        j5_mul_deg(&drp[m - 1], dr, 5, &drp[m]);
        j5_mul_deg(&dthp[m - 1], dth, 5, &dthp[m]);
    }
    j5_zero(out);
    out->c[0] = W->c[0];
    for (int s = 1; s <= 5; s++) {
        for (int b = 0; b <= s; b++) {
            int a = s - b;
            ddiv wc = W->c[j5_idx(a, b)];
            if (wc.hi == 0.0 && wc.lo == 0.0 && wc.rad == 0.0) continue;
            j5_t prod;
            if (b == 0) prod = drp[a];
            else if (a == 0) prod = dthp[b];
            else j5_mul_deg(&drp[a], &dthp[b], 5, &prod);
            for (int i = 0; i < 21; i++) {
                if (prod.c[i].hi != 0.0 || prod.c[i].lo != 0.0 || prod.c[i].rad != 0.0)
                    out->c[i] = ddiv_add(out->c[i], ddiv_mul(wc, prod.c[i]));
            }
        }
    }
}

static int eval_ltps_j5_ddiv(const ltps_iv_t *s, ddiv x, ddiv y, j5_t *W_out) {
    ddiv r2 = ddiv_add(ddiv_mul(x, x), ddiv_mul(y, y));
    if (!(ddiv_lo_d(r2) > 0.0)) return 0;
    ddiv r = ddiv_sqrt(r2);
    if (!(ddiv_lo_d(r) > 0.0)) return 0;
    ddiv inv_r2 = ddiv_inv(r2);
    ddiv lr = ddiv_log(r);
    ddiv th = ddiv_atan2(y, x);

    /* Exact K=5 jets of dr = sqrt((x+dx)^2+(y+dy)^2) - r and dth = atan2(y+dy, x+dx) - th! */
    j5_t u_j, dr_j, v_j, A_j, inv_den, q_j, q2_j, q3_j, q5_j, dth_j;
    j5_zero(&u_j);
    u_j.c[j5_idx(1, 0)] = ddiv_mul(ddiv_ldexp(x, 1), inv_r2);
    u_j.c[j5_idx(0, 1)] = ddiv_mul(ddiv_ldexp(y, 1), inv_r2);
    u_j.c[j5_idx(2, 0)] = inv_r2;
    u_j.c[j5_idx(0, 2)] = inv_r2;
    {
        j5_t up[6];
        up[1] = u_j;
        for (int k = 2; k <= 5; k++) j5_mul_deg(&up[k - 1], &u_j, 5, &up[k]);
        /* sqrt(1 + u) - 1 = u/2 - u^2/8 + u^3/16 - 5 u^4/128 + 7 u^5/256 */
        static const double c_sq[6] = {0.0, 0.5, -0.125, 0.0625, -0.0390625, 0.02734375};
        j5_zero(&dr_j);
        for (int k = 1; k <= 5; k++) {
            ddiv sc = ddiv_mul_d(r, c_sq[k]);
            for (int i = 0; i < 21; i++)
                dr_j.c[i] = ddiv_add(dr_j.c[i], ddiv_mul(sc, up[k].c[i]));
        }
    }
    j5_zero(&v_j);
    v_j.c[j5_idx(1, 0)] = ddiv_mul(x, inv_r2);
    v_j.c[j5_idx(0, 1)] = ddiv_mul(y, inv_r2);
    j5_zero(&A_j);
    A_j.c[j5_idx(1, 0)] = ddiv_mul(ddiv_neg(y), inv_r2);
    A_j.c[j5_idx(0, 1)] = ddiv_mul(x, inv_r2);
    {
        j5_t vp[5];
        vp[1] = v_j;
        for (int k = 2; k <= 4; k++) j5_mul_deg(&vp[k - 1], &v_j, 4, &vp[k]);
        j5_zero(&inv_den);
        inv_den.c[0] = ddiv_one();
        for (int k = 1; k <= 4; k++) {
            double sgn = (k & 1) ? -1.0 : 1.0;
            for (int i = 0; i < 15; i++)
                inv_den.c[i] = ddiv_add(inv_den.c[i], ddiv_mul_d(vp[k].c[i], sgn));
        }
        j5_mul_deg(&A_j, &inv_den, 5, &q_j);
        j5_mul_deg(&q_j, &q_j, 5, &q2_j);
        j5_mul_deg(&q2_j, &q_j, 5, &q3_j);
        j5_mul_deg(&q3_j, &q2_j, 5, &q5_j);
        ddiv m13 = ddiv_div(ddiv_from_d(-1.0), ddiv_from_d(3.0));
        ddiv p15 = ddiv_div(ddiv_from_d(1.0), ddiv_from_d(5.0));
        for (int i = 0; i < 21; i++) {
            ddiv t1 = ddiv_add(q_j.c[i], ddiv_mul(m13, q3_j.c[i]));
            dth_j.c[i] = ddiv_add(t1, ddiv_mul(p15, q5_j.c[i]));
        }
    }

    int hi_p = (s->max_p > 0) ? s->max_p : 0;
    int hi_q = (s->max_q > 0) ? s->max_q : 0;
    ddiv lp[IV_LUT_MAX_P + 1], tq[IV_LUT_MAX_Q + 1];
    lp[0] = ddiv_one(); for (int p = 1; p <= hi_p; p++) lp[p] = ddiv_mul(lp[p - 1], lr);
    tq[0] = ddiv_one(); for (int q = 1; q <= hi_q; q++) tq[q] = ddiv_mul(tq[q - 1], th);

    ddiv *cm_c = (ddiv *)malloc((size_t)(s->n_trigs + 1) * sizeof(ddiv));
    ddiv *sm_c = (ddiv *)malloc((size_t)(s->n_trigs + 1) * sizeof(ddiv));
    for (int t = 0; t < s->n_trigs; t++) {
        ddiv mth = ddiv_mul(th, iv_ab(s->trig_ma[t], s->trig_mb[t]));
        ddiv_sincos(mth, &sm_c[t], &cm_c[t]);
    }
    ddiv inv_fact[6];
    inv_fact[0] = ddiv_one();
    for (int k = 1; k <= 5; k++) inv_fact[k] = ddiv_div(inv_fact[k - 1], ddiv_from_d((double)k));
    static const double cb5[6][6] = {
        {1,0,0,0,0,0}, {1,1,0,0,0,0}, {1,2,1,0,0,0},
        {1,3,3,1,0,0}, {1,4,6,4,1,0}, {1,5,10,10,5,1}
    };

    j5_t W_pol, W_harm;
    j5_zero(&W_pol);
    j5_zero(&W_harm);
    int any_nonharm = 0;

    for (int gi = 0; gi < s->n_groups; gi++) {
        const ltps_iv_grp_t *gr = &s->grps[gi];
        ddiv T_sum[6];
        for (int b = 0; b <= 5; b++) T_sum[b] = ddiv_zero();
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
            ddiv cm = (ag->trig_id >= 0) ? cm_c[ag->trig_id] : ddiv_one();
            ddiv sm = (ag->trig_id >= 0) ? sm_c[ag->trig_id] : ddiv_zero();
            ddiv mv = iv_ab(ag->ma, ag->mb);
            int q0 = ag->q;
            ddiv cc[6][IV_LUT_MAX_Q + 1], cs_c[6][IV_LUT_MAX_Q + 1];
            memset(cc, 0, sizeof(cc)); memset(cs_c, 0, sizeof(cs_c));
            if (ag->kind == 0) cc[0][q0] = ag->val; else cs_c[0][q0] = ag->val;
            for (int b = 1; b <= 5; b++) {
                for (int j = 0; j <= q0; j++) {
                    ddiv c_up = (j + 1 <= q0) ? ddiv_mul_d(cc[b - 1][j + 1], (double)(j + 1)) : ddiv_zero();
                    ddiv s_up = (j + 1 <= q0) ? ddiv_mul_d(cs_c[b - 1][j + 1], (double)(j + 1)) : ddiv_zero();
                    cc[b][j]   = ddiv_add(c_up, ddiv_mul(mv, cs_c[b - 1][j]));
                    cs_c[b][j] = ddiv_sub(s_up, ddiv_mul(mv, cc[b - 1][j]));
                }
            }
            for (int b = 0; b <= 5; b++) {
                for (int j = 0; j <= q0; j++) {
                    ddiv fc = ddiv_mul(cc[b][j], inv_fact[b]);
                    ddiv fs = ddiv_mul(cs_c[b][j], inv_fact[b]);
                    if (fc.hi != 0.0 || fc.lo != 0.0 || fc.rad != 0.0)
                        T_sum[b] = ddiv_add(T_sum[b], ddiv_mul(fc, ddiv_mul(tq[j], cm)));
                    if (fs.hi != 0.0 || fs.lo != 0.0 || fs.rad != 0.0)
                        T_sum[b] = ddiv_add(T_sum[b], ddiv_mul(fs, ddiv_mul(tq[j], sm)));
                }
            }
        }

        ddiv nu_v = iv_ab(gr->na, gr->nb);
        ddiv rn[6];
        for (int a = 0; a <= 5; a++) {
            if (gr->nb == 0 && gr->na == a) rn[a] = ddiv_one();
            else rn[a] = ddiv_exp(ddiv_mul(ddiv_sub(nu_v, ddiv_from_d((double)a)), lr));
        }

        if (has_harm) {
            ddiv bin_nu = ddiv_one();
            for (int sd = 0; sd <= 5; sd++) {
                if (sd > 0) {
                    bin_nu = ddiv_div(ddiv_mul(bin_nu, ddiv_sub(nu_v, ddiv_from_d((double)(sd - 1)))),
                                      ddiv_from_d((double)sd));
                }
                if (bin_nu.hi == 0.0 && bin_nu.lo == 0.0 && bin_nu.rad == 0.0) break;
                ddiv c_tr, s_tr;
                if (gr->nb == 0 && gr->na == sd) { c_tr = ddiv_one(); s_tr = ddiv_zero(); }
                else ddiv_sincos(ddiv_mul(th, ddiv_sub(nu_v, ddiv_from_d((double)sd))), &s_tr, &c_tr);
                ddiv r_bin = ddiv_mul(rn[sd], bin_nu);
                ddiv As = ddiv_mul(r_bin, c_tr), Bs = ddiv_mul(r_bin, s_tr);
                for (int b = 0; b <= sd; b++) {
                    int id = j5_idx(sd - b, b);
                    double cb = cb5[sd][b];
                    ddiv kA, kB;
                    int r4 = b & 3;
                    if (r4 == 0)      { kA = c_harm;           kB = s_harm; }
                    else if (r4 == 1) { kA = s_harm;           kB = ddiv_neg(c_harm); }
                    else if (r4 == 2) { kA = ddiv_neg(c_harm); kB = ddiv_neg(s_harm); }
                    else              { kA = ddiv_neg(s_harm); kB = c_harm; }
                    W_harm.c[id] = ddiv_add(W_harm.c[id], ddiv_mul_d(ddiv_mul(kA, As), cb));
                    W_harm.c[id] = ddiv_add(W_harm.c[id], ddiv_mul_d(ddiv_mul(kB, Bs), cb));
                }
            }
        }
        if (!has_nonharm) continue;
        any_nonharm = 1;
        int p0 = gr->p;
        ddiv rc[6][IV_LUT_MAX_P + 1];
        memset(rc, 0, sizeof(rc));
        rc[0][p0] = ddiv_one();
        for (int a = 1; a <= 5; a++) {
            ddiv ep = ddiv_sub(nu_v, ddiv_from_d((double)(a - 1)));
            for (int j = 0; j <= p0; j++) {
                ddiv t1 = ddiv_mul(ep, rc[a - 1][j]);
                ddiv t2 = (j + 1 <= p0) ? ddiv_mul_d(rc[a - 1][j + 1], (double)(j + 1)) : ddiv_zero();
                rc[a][j] = ddiv_add(t1, t2);
            }
        }
        ddiv R_drv[6];
        for (int a = 0; a <= 5; a++) {
            ddiv lsum = ddiv_zero();
            for (int j = 0; j <= p0; j++)
                lsum = ddiv_add(lsum, ddiv_mul(ddiv_mul(rc[a][j], inv_fact[a]), lp[j]));
            R_drv[a] = ddiv_mul(rn[a], lsum);
        }
        for (int sd = 0; sd <= 5; sd++) {
            for (int b = 0; b <= sd; b++) {
                int a = sd - b;
                int id = j5_idx(a, b);
                W_pol.c[id] = ddiv_add(W_pol.c[id], ddiv_mul(R_drv[a], T_sum[b]));
            }
        }
    }
    free(cm_c); free(sm_c);

    if (any_nonharm) {
        j5_compose_2d(&W_pol, &dr_j, &dth_j, W_out);
        j5_add(W_out, &W_harm, W_out);
    } else {
        *W_out = W_harm;
    }
    return 1;
}

static int eval_corner_so3_d5_ddiv(const corner_so3_iv_t *cs, const tm2d *u, const tm2d *v,
                                   ddiv d5_out[6]) {
    t2d_tm hc;
    if (!eval_corner_so3_t2d_tm(cs, u, v, 0, &hc)) return 0;
    tm2d du = *u, dv = *v, p1, p2, lin, diff, s_phys, tx, ty, x_tm, y_tm;
    du.c[0] = ddiv_sub(du.c[0], cs->u0);
    dv.c[0] = ddiv_sub(dv.c[0], cs->v0);
    tm2d_scale(&du, cs->gu, &p1); tm2d_scale(&dv, cs->gv, &p2); tm2d_add(&p1, &p2, &lin);
    lin.c[0] = ddiv_add(lin.c[0], cs->h0);
    tm2d_sub(&hc.c[0], &lin, &diff);
    tm2d_scale(&diff, cs->c0, &s_phys);
    tm2d_scale(&du, cs->M[0][0], &p1); tm2d_scale(&dv, cs->M[0][1], &p2); tm2d_add(&p1, &p2, &tx);
    tm2d_scale(&du, cs->M[1][0], &p1); tm2d_scale(&dv, cs->M[1][1], &p2); tm2d_add(&p1, &p2, &ty);
    tm2d_scale(&s_phys, cs->ax, &p1); tm2d_sub(&tx, &p1, &x_tm);
    tm2d_scale(&s_phys, cs->ay, &p2); tm2d_sub(&ty, &p2, &y_tm);
    ddiv xc = tm2d_range(&x_tm), yc = tm2d_range(&y_tm);
    double xlo = ddiv_lo_d(xc), xhi = ddiv_hi_d(xc);
    double ylo = ddiv_lo_d(yc), yhi = ddiv_hi_d(yc);
    double wx = ddiv_up_add(xhi, -xlo), wy = ddiv_up_add(yhi, -ylo);
    double dx_min = (xlo > 0.0) ? xlo : ((xhi < 0.0) ? -xhi : 0.0);
    double dy_min = (ylo > 0.0) ? ylo : ((yhi < 0.0) ? -yhi : 0.0);
    double r_min = sqrt(dx_min * dx_min + dy_min * dy_min);
    int nsub = 1;
    if (r_min > 0.0) {
        double ratio = maxd(wx, wy) / r_min;
        if (ratio > 0.03) nsub = (int)ceil(ratio / 0.03);
        if (nsub > 8) nsub = 8;
    }

    static const double f5[6] = {120.0, 24.0, 12.0, 12.0, 24.0, 120.0};
    int first = 1;
    for (int ix = 0; ix < nsub; ix++) {
        double xa = xlo + (xhi - xlo) * (double)ix / (double)nsub;
        double xb = (ix + 1 == nsub) ? xhi : (xlo + (xhi - xlo) * (double)(ix + 1) / (double)nsub);
        double xm = 0.5 * (xa + xb);
        double xr = ddiv_up_add(maxd(ddiv_up_add(xb, -xm), ddiv_up_add(xm, -xa)), 1e-300);
        ddiv xsub = (nsub == 1) ? xc : ddiv_make(xm, 0.0, xr);
        for (int iy = 0; iy < nsub; iy++) {
            double ya = ylo + (yhi - ylo) * (double)iy / (double)nsub;
            double yb = (iy + 1 == nsub) ? yhi : (ylo + (yhi - ylo) * (double)(iy + 1) / (double)nsub);
            double ym = 0.5 * (ya + yb);
            double yr = ddiv_up_add(maxd(ddiv_up_add(yb, -ym), ddiv_up_add(ym, -ya)), 1e-300);
            ddiv ysub = (nsub == 1) ? yc : ddiv_make(ym, 0.0, yr);

            j5_t W;
            if (!eval_ltps_j5_ddiv(cs->w_sec, xsub, ysub, &W)) return 0;

            ddiv D = ddiv_add(ddiv_one(), ddiv_add(ddiv_mul(cs->ax, W.c[1]), ddiv_mul(cs->ay, W.c[2])));
            if (!(ddiv_abs_lb(D) > 0.25)) return 0;
            ddiv inv_D = ddiv_inv(D);

            j5_t ds, dtx, dty;
            j5_zero(&ds); j5_zero(&dtx); j5_zero(&dty);
            dtx.c[1] = cs->M[0][0]; dtx.c[2] = cs->M[0][1];
            dty.c[1] = cs->M[1][0]; dty.c[2] = cs->M[1][1];
            ds.c[1] = ddiv_mul(ddiv_add(ddiv_mul(W.c[1], cs->M[0][0]), ddiv_mul(W.c[2], cs->M[1][0])), inv_D);
            ds.c[2] = ddiv_mul(ddiv_add(ddiv_mul(W.c[1], cs->M[0][1]), ddiv_mul(W.c[2], cs->M[1][1])), inv_D);

            for (int k = 2; k <= 5; k++) {
                j5_t dx, dy, dxp[6], dyp[6];
                j5_zero(&dx); j5_zero(&dy);
                for (int i = 0; i < (k * (k + 1)) / 2; i++) {
                    dx.c[i] = ddiv_sub(dtx.c[i], ddiv_mul(cs->ax, ds.c[i]));
                    dy.c[i] = ddiv_sub(dty.c[i], ddiv_mul(cs->ay, ds.c[i]));
                }
                j5_zero(&dxp[0]); dxp[0].c[0] = ddiv_one();
                j5_zero(&dyp[0]); dyp[0].c[0] = ddiv_one();
                for (int m = 1; m <= k; m++) {
                    j5_mul_deg(&dxp[m - 1], &dx, k, &dxp[m]);
                    j5_mul_deg(&dyp[m - 1], &dy, k, &dyp[m]);
                }
                ddiv rhs_k[6];
                for (int b = 0; b <= k; b++) rhs_k[b] = ddiv_zero();
                for (int s = 2; s <= k; s++) {
                    for (int bb = 0; bb <= s; bb++) {
                        int aa = s - bb;
                        ddiv wc = W.c[j5_idx(aa, bb)];
                        if (wc.hi == 0.0 && wc.lo == 0.0 && wc.rad == 0.0) continue;
                        if (bb == 0) {
                            for (int b = 0; b <= k; b++)
                                rhs_k[b] = ddiv_add(rhs_k[b], ddiv_mul(wc, dxp[aa].c[j5_idx(k - b, b)]));
                        } else if (aa == 0) {
                            for (int b = 0; b <= k; b++)
                                rhs_k[b] = ddiv_add(rhs_k[b], ddiv_mul(wc, dyp[bb].c[j5_idx(k - b, b)]));
                        } else {
                            for (int s1 = aa; s1 <= k - bb; s1++) {
                                int s2 = k - s1;
                                for (int b1 = 0; b1 <= s1; b1++) {
                                    ddiv ca = dxp[aa].c[j5_idx(s1 - b1, b1)];
                                    if (ca.hi == 0.0 && ca.lo == 0.0 && ca.rad == 0.0) continue;
                                    for (int b2 = 0; b2 <= s2; b2++) {
                                        ddiv cb = dyp[bb].c[j5_idx(s2 - b2, b2)];
                                        if (cb.hi == 0.0 && cb.lo == 0.0 && cb.rad == 0.0) continue;
                                        rhs_k[b1 + b2] = ddiv_add(rhs_k[b1 + b2], ddiv_mul(wc, ddiv_mul(ca, cb)));
                                    }
                                }
                            }
                        }
                    }
                }
                for (int b = 0; b <= k; b++) ds.c[j5_idx(k - b, b)] = ddiv_mul(rhs_k[b], inv_D);
            }
            for (int b = 0; b <= 5; b++) {
                ddiv val = ddiv_mul_d(ddiv_mul(ds.c[j5_idx(5 - b, b)], cs->inv_c0), f5[b]);
                d5_out[b] = first ? val : ddiv_hull(d5_out[b], val);
            }
            first = 0;
        }
    }
    return 1;
}

static void eval_bulk_rect_d5_tm2d(const face_ring_iv_t *cfg, const tm2d *u, const tm2d *v,
                                   ddiv d5_out[6]) {
    for (int b = 0; b <= 5; b++) d5_out[b] = ddiv_zero();
    if (cfg->n_bulk == 0) return;
    int P = u->P;
    int mi = cfg->max_i, mj = cfg->max_j;
    ddiv inv_ur = ddiv_inv(cfg->u_rad), inv_vr = ddiv_inv(cfg->v_rad);
    tm2d su = *u, sv = *v;
    su.c[0] = ddiv_sub(su.c[0], cfg->u_mid);
    tm2d_scale(&su, inv_ur, &su);
    tm2d_scale(&sv, inv_vr, &sv);

    ddiv su0 = ddiv_make(su.c[0].hi, su.c[0].lo, 0.0);
    ddiv sv0 = ddiv_make(sv.c[0].hi, sv.c[0].lo, 0.0);
    tm2d du = su, dv = sv;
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
    ddiv *S = (ddiv *)calloc((size_t)si * sj, sizeof(ddiv));
    int *max_q_i = (int *)malloc((size_t)si * sizeof(int));
    for (int i = 0; i < si; i++) max_q_i[i] = -1;
    for (int m = 0; m < cfg->n_bulk; m++) {
        int ii = cfg->bulk_i[m], jj = cfg->bulk_j[m];
        ddiv c = cfg->coeffs[m];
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
    double *Du_pw = (double *)malloc((size_t)si * sizeof(double));
    double *Dv_pw = (double *)malloc((size_t)sj * sizeof(double));
    Du_pw[0] = 1.0; for (int k = 1; k <= mi; k++) Du_pw[k] = ddiv_up_mul(Du_pw[k - 1], Du);
    Dv_pw[0] = 1.0; for (int k = 1; k <= mj; k++) Dv_pw[k] = ddiv_up_mul(Dv_pw[k - 1], Dv);

    int mn = (mi > mj) ? mi : mj;
    double *bin = (double *)calloc((size_t)(mn + 1) * 6, sizeof(double));
    for (int n = 0; n <= mn; n++) {
        bin[n * 6 + 0] = 1.0;
        for (int k = 1; k <= 5 && k <= n; k++)
            bin[n * 6 + k] = bin[(n - 1) * 6 + (k - 1)] + bin[(n - 1) * 6 + k];
    }
    ddiv pu[6], pv[6];
    pu[0] = ddiv_one(); pv[0] = ddiv_one();
    for (int k = 1; k <= 5; k++) {
        pu[k] = ddiv_mul(pu[k - 1], inv_ur);
        pv[k] = ddiv_mul(pv[k - 1], inv_vr);
    }
    static const double f5[6] = {120.0, 24.0, 12.0, 12.0, 24.0, 120.0};
    for (int b = 0; b <= 5; b++) {
        int a = 5 - b;
        tm2d acc; tm2d_zero(&acc, P);
        double tail = 0.0;
        for (int p = a; p <= mi; p++) {
            double bp = bin[p * 6 + a];
            int pa = p - a;
            const ddiv *Brow = B + (size_t)p * sj;
            for (int q = b; q <= mj; q++) {
                ddiv bpq = Brow[q];
                if (bpq.hi == 0.0 && bpq.lo == 0.0 && bpq.rad == 0.0) continue;
                int qb = q - b;
                double bf = bp * bin[q * 6 + b];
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
        ddiv sc = ddiv_mul_d(ddiv_mul(pu[a], pv[b]), f5[b]);
        tm2d scaled;
        tm2d_scale(&acc, sc, &scaled);
        d5_out[b] = tm2d_range(&scaled);
    }

    free(U); free(V); free(S); free(max_q_i); free(B);
    free(du_pw); free(dv_pw); free(mon); free(Du_pw); free(Dv_pw); free(bin);
}

static double d5_frob_ub(const ddiv d5[6]) {
    static const double c5[6] = {1.0, 5.0, 10.0, 10.0, 5.0, 1.0};
    double s = 0.0;
    for (int b = 0; b <= 5; b++) {
        double v = ddiv_abs_ub(d5[b]);
        s = ddiv_up_add(s, ddiv_up_mul(c5[b], ddiv_up_mul(v, v)));
    }
    return (s > 0.0) ? ddiv_hi_d(ddiv_sqrt(ddiv_from_d(s))) : 0.0;
}

/* ============================================================================
 * 2B. 16-Thread 106-Bit Polar K=4 Certifier for delta_h = h_0 - h_sm & D^4/D^5
 *    Outputs 23 doubles:
 *      [0..4]   max |D^k delta_h|_F (unweighted, k=0..4)
 *      [5..8]   max r^{k-1} |D^k delta_h|_F (k=1..4)
 *      [9]      max r^{2.36} |D^4 h_0|_F
 *      [10]     max r^{2.36} |D^4 h_sm|_F
 *      [11]     max r^{1.36} |D^3 h_sm|_F
 *      [12..16] max r^{k-1.64} |D^k(s_other + p_bulk)|_F (k=0..4, on regime==1)
 *      [17..21] max r^{k-1.64} |D^k(w_ring_unbl)|_F (k=0..4, on ring transitions)
 *      [22]     max r^{3.36} |D^5(s_other + p_bulk)|_F (exact 106-bit on regime==1!)
 * ============================================================================ */

typedef struct {
    const g20a2a_ctx_t *ctx;
    int face_id, corner_idx, P, n_rad, n_th;
    const double *xi_knots;
    double th_lo, th_hi;
    int tid, n_threads;
    double out[23];
    int n_fail;
} polar_s6_job_t;

static int eval_polar_s6_box(const g20a2a_ctx_t *ctx, int face_id, int corner_idx, int P,
                             double xia_d, double xib_d, double th_lo, double th_hi, int n_th, int depth,
                             double out[23]) {
    const corner_so3_iv_t *cs_arr = (face_id == 0) ? ctx->f1_c : ctx->f2_c;
    const corner_so3_iv_t *cs = &cs_arr[corner_idx];
    const face_ring_iv_t *cfg = &ctx->fspec[face_id];
    double bulk_a_lo = ddiv_lo_d(cfg->bulk_a);
    double mir_sgn = (face_id == 0) ? 1.0 : -1.0;

    ddiv xia = ddiv_from_d(xia_d), xib = ddiv_from_d(xib_d);
    ddiv xi0 = ddiv_ldexp(ddiv_add(xia, xib), -1);
    ddiv hxi = ddiv_ldexp(ddiv_sub(xib, xia), -1);
    tm2d xi_tm, nxi_tm, r_tm, inv_r_tm;
    tm2d_var_xi(&xi_tm, xi0, hxi, P);
    tm2d_exp(&xi_tm, &r_tm);
    tm2d_neg(&xi_tm, &nxi_tm);
    tm2d_exp(&nxi_tm, &inv_r_tm);

    ddiv r_rng = tm2d_range(&r_tm);
    double r_lb = ddiv_lo_d(r_rng);
    double r_ub = ddiv_hi_d(r_rng);
    double r1 = r_ub;
    double r2 = ddiv_up_mul(r1, r1);
    double r3 = ddiv_up_mul(r2, r1);
    double r136 = ddiv_hi_d(ddiv_pow(ddiv_from_d(r_ub), ddiv_from_d(1.36)));
    double r236 = ddiv_hi_d(ddiv_pow(ddiv_from_d(r_ub), ddiv_from_d(2.36)));
    double r336 = ddiv_up_mul(r236, r1);
    int need_d5_outer = (xib_d > bulk_a_lo - 1e-12);

    for (int it = 0; it < n_th; it++) {
        typedef struct { double t0, t1; int dep; } ang_box_t;
        ang_box_t stk[64];
        int sp = 0;
        double ta = th_lo + (th_hi - th_lo) * (double)it / (double)n_th;
        double tb = th_lo + (th_hi - th_lo) * (double)(it + 1) / (double)n_th;
        stk[sp++] = (ang_box_t){ ta, tb, 0 };
        while (sp > 0) {
            ang_box_t ab = stk[--sp];
            ddiv t0_d = ddiv_from_d(ab.t0), t1_d = ddiv_from_d(ab.t1);
            ddiv tm_d = ddiv_ldexp(ddiv_add(t0_d, t1_d), -1);
            ddiv ht_d = ddiv_ldexp(ddiv_sub(t1_d, t0_d), -1);
            tm2d th, st, ct, rct, rst, u, v;
            tm2d_var_eta(&th, tm_d, ht_d, P);
            tm2d_sincos(&th, &st, &ct);
            tm2d_mul(&r_tm, &ct, &rct); tm2d_mul(&r_tm, &st, &rst);
            u = rct; u.c[0] = ddiv_add(u.c[0], cs->u0);
            v = rst; v.c[0] = ddiv_add(v.c[0], cs->v0);

            polar_hint_t hint = { corner_idx, &xi_tm, &th, &r_tm, &inv_r_tm, &ct, &st };
            t2d_tm h0, hsm, dh;
            double ex10[10] = {0};
            int ok_both = eval_h_face_s5_s6_diff_ex(ctx, face_id, &u, &v, &hint, 4, &h0, &hsm, &dh, ex10, r_lb, r_ub);
            ddiv d5_tot[6];
            if (ok_both && need_d5_outer) {
                eval_bulk_rect_d5_tm2d(cfg, &u, &v, d5_tot);
                tm2d neg_v;
                tm2d_neg(&v, &neg_v);
                for (int c = 0; c < 3; c++) {
                    if (c != corner_idx) {
                        ddiv d5c[6];
                        if (!eval_corner_so3_d5_ddiv(&cs_arr[c], &u, &v, d5c)) { ok_both = 0; break; }
                        for (int b = 0; b <= 5; b++) d5_tot[b] = ddiv_add(d5_tot[b], d5c[b]);
                    }
                    if (c >= 1) {
                        ddiv d5m[6];
                        if (!eval_corner_so3_d5_ddiv(&cs_arr[c], &u, &neg_v, d5m)) { ok_both = 0; break; }
                        for (int b = 0; b <= 5; b++) {
                            double sgn = (b % 2 == 1) ? -mir_sgn : mir_sgn;
                            d5_tot[b] = ddiv_add(d5_tot[b], ddiv_mul_d(d5m[b], sgn));
                        }
                    }
                }
            }
            if (!ok_both) {
                if (depth < 7 && ab.dep == 0) {
                    double xm = 0.5 * (xia_d + xib_d);
                    return eval_polar_s6_box(ctx, face_id, corner_idx, P, xia_d, xm, th_lo, th_hi, n_th, depth + 1, out)
                        && eval_polar_s6_box(ctx, face_id, corner_idx, P, xm, xib_d, th_lo, th_hi, n_th, depth + 1, out);
                }
                if (ab.dep < 5 && sp + 2 <= 64) {
                    double tm = 0.5 * (ab.t0 + ab.t1);
                    stk[sp++] = (ang_box_t){ ab.t0, tm, ab.dep + 1 };
                    stk[sp++] = (ang_box_t){ tm, ab.t1, ab.dep + 1 };
                    continue;
                }
                return 0;
            }
            double dhk[5];
            for (int k = 0; k <= 4; k++) {
                dhk[k] = jet_frob_norm_ub(&dh, k);
                out[k] = maxd(out[k], dhk[k]);
            }
            out[5] = maxd(out[5], dhk[1]);
            out[6] = maxd(out[6], ddiv_up_mul(r1, dhk[2]));
            out[7] = maxd(out[7], ddiv_up_mul(r2, dhk[3]));
            out[8] = maxd(out[8], ddiv_up_mul(r3, dhk[4]));
            out[9]  = maxd(out[9],  ddiv_up_mul(r236, jet_frob_norm_ub(&h0,  4)));
            out[10] = maxd(out[10], ddiv_up_mul(r236, jet_frob_norm_ub(&hsm, 4)));
            out[11] = maxd(out[11], ddiv_up_mul(r136, jet_frob_norm_ub(&hsm, 3)));
            for (int m = 0; m < 10; m++) out[12 + m] = maxd(out[12 + m], ex10[m]);
            if (need_d5_outer) {
                out[22] = maxd(out[22], ddiv_up_mul(r336, d5_frob_ub(d5_tot)));
            }
        }
    }
    return 1;
}

static void *polar_s6_worker(void *arg) {
    polar_s6_job_t *j = (polar_s6_job_t *)arg;
    for (int m = 0; m < 23; m++) j->out[m] = 0.0;
    j->n_fail = 0;
    for (int ir = j->tid; ir < j->n_rad; ir += j->n_threads) {
        if (!eval_polar_s6_box(j->ctx, j->face_id, j->corner_idx, j->P,
                               j->xi_knots[ir], j->xi_knots[ir + 1], j->th_lo, j->th_hi, j->n_th, 0,
                               j->out)) {
            j->n_fail++;
        }
    }
    return NULL;
}

int s20v3_certify_polar_s6_zone(const void *p, int face_id, int corner_idx, int P,
                                int n_rad, const double *xi_knots, double th_lo, double th_hi, int n_th,
                                int n_threads, double *out_23) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    if (n_threads < 1) n_threads = 1;
    if (n_threads > n_rad) n_threads = (n_rad > 0) ? n_rad : 1;
    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 16 * 1024 * 1024);
    pthread_t *ths = (pthread_t *)malloc((size_t)n_threads * sizeof(pthread_t));
    polar_s6_job_t *jobs = (polar_s6_job_t *)malloc((size_t)n_threads * sizeof(polar_s6_job_t));
    for (int t = 0; t < n_threads; t++) {
        jobs[t] = (polar_s6_job_t){ctx, face_id, corner_idx, P, n_rad, n_th, xi_knots, th_lo, th_hi, t, n_threads, {0}, 0};
        pthread_create(&ths[t], &attr, polar_s6_worker, &jobs[t]);
    }
    pthread_attr_destroy(&attr);
    for (int m = 0; m < 23; m++) out_23[m] = 0.0;
    int n_fail = 0;
    for (int t = 0; t < n_threads; t++) {
        pthread_join(ths[t], NULL);
        for (int m = 0; m < 23; m++) out_23[m] = maxd(out_23[m], jobs[t].out[m]);
        n_fail += jobs[t].n_fail;
    }
    free(ths); free(jobs);
    return n_fail;
}

/* ============================================================================
 * 3. Fast 16-Thread 106-Bit Coons Patch K=4/K=5 Certifier (Exact F1+/F2+ r >= r_out!)
 *    Verifies J > 0, r_c > 0.065 (regime == 0 -> h_0 === h_sm identically!),
 *    and computes exact 106-bit enclosures of |D^3 h_0|, |D^4 h_0|, and |D^5 h_sm|.
 *    Outputs 4 doubles: [max_d3, max_d4, max_d5, min_J_lb].
 * ============================================================================ */

typedef struct {
    const g20a2a_ctx_t *ctx;
    int face_id, P, Ns, Nt;
    const double *s_knots, *t_knots;
    const double *bot_4tm, *top_4tm, *left_4tm, *right_4tm;
    ddiv P00[2], P10[2], P01[2], P11[2];
    int tid, n_threads;
    double max_d3, max_d4, max_d5_wt, min_J_lb;
    int n_fail;
} coons_d4d5_job_t;

static void *coons_d4d5_worker(void *arg) {
    coons_d4d5_job_t *j = (coons_d4d5_job_t *)arg;
    j->max_d3 = 0.0; j->max_d4 = 0.0; j->max_d5_wt = 0.0; j->min_J_lb = 1e30; j->n_fail = 0;
    int P = j->P;
    int st1 = 3 * (P + 1) + 1;
    int st4 = 4 * st1;
    int total = j->Ns * j->Nt;
    const corner_so3_iv_t *cs_arr = (j->face_id == 0) ? j->ctx->f1_c : j->ctx->f2_c;
    const face_ring_iv_t *cfg = &j->ctx->fspec[j->face_id];
    double mir_sgn = (j->face_id == 0) ? 1.0 : -1.0;
    double r_out_sq_hi = ddiv_up_mul(0.06500001, 0.06500001);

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
            tm2d b_bot, b_top, B, p1_t, p2_t, p3_t, p4_t;
            tm2d_scale(&oms, p00, &p1_t); tm2d_scale(&s, p10, &p2_t); tm2d_add(&p1_t, &p2_t, &b_bot);
            tm2d_scale(&oms, p01, &p1_t); tm2d_scale(&s, p11, &p2_t); tm2d_add(&p1_t, &p2_t, &b_top);
            tm2d_mul(&omt, &b_bot, &p1_t); tm2d_mul(&t, &b_top, &p2_t); tm2d_add(&p1_t, &p2_t, &B);

            tm2d_mul(&omt, &b2, &p1_t); tm2d_mul(&t, &t2, &p2_t); tm2d_add(&p1_t, &p2_t, &p3_t);
            tm2d_mul(&oms, &l2, &p1_t); tm2d_mul(&s, &r2, &p2_t); tm2d_add(&p1_t, &p2_t, &p4_t);
            tm2d_add(&p3_t, &p4_t, &p1_t);
            tm2d_sub(&p1_t, &B, &phi[m]);

            tm2d_mul(&omt, &bd2, &p1_t); tm2d_mul(&t, &td2, &p2_t); tm2d_add(&p1_t, &p2_t, &p3_t);
            tm2d_sub(&r2, &l2, &p1_t); tm2d_scale(&p1_t, hs, &p2_t); tm2d_add(&p3_t, &p2_t, &p4_t);
            tm2d_scale(&omt, ddiv_sub(p10, p00), &p1_t);
            tm2d_scale(&t,   ddiv_sub(p11, p01), &p2_t);
            tm2d_add(&p1_t, &p2_t, &p3_t); tm2d_scale(&p3_t, hs, &p3_t);
            tm2d_sub(&p4_t, &p3_t, &phi_xi[m]);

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
        double J_lo = ddiv_lo_d(tm2d_range(&J));
        if (!(J_lo > 0.0)) { j->n_fail++; continue; }
        j->min_J_lb = mind(j->min_J_lb, J_lo);

        /* Verify strictly outside all 3 corner balls r_c > 0.065 (so regime == 0 -> h_0 === h_sm!)
         * and compute exact upper bound rho_ub = min(0.14, min_c r_c_hi) for Kondratiev rho^{3.36} weight! */
        int pure_bulk = 1;
        double rho_ub = 0.14;
        for (int c = 0; c < 3; c++) {
            tm2d dx = phi[0], dy = phi[1], dx2, dy2, r2;
            dx.c[0] = ddiv_sub(dx.c[0], cs_arr[c].u0);
            dy.c[0] = ddiv_sub(dy.c[0], cs_arr[c].v0);
            tm2d_mul(&dx, &dx, &dx2); tm2d_mul(&dy, &dy, &dy2); tm2d_add(&dx2, &dy2, &r2);
            ddiv r2_rng = tm2d_range(&r2);
            if (!(ddiv_lo_d(r2_rng) > r_out_sq_hi)) { pure_bulk = 0; break; }
            double r_hi = ddiv_hi_d(ddiv_sqrt(ddiv_from_d(ddiv_hi_d(r2_rng))));
            if (r_hi < rho_ub) rho_ub = r_hi;
        }
        if (!pure_bulk) { j->n_fail++; continue; }
        double rho336 = ddiv_hi_d(ddiv_pow(ddiv_from_d(rho_ub), ddiv_from_d(3.36)));

        t2d_tm h;
        if (!eval_h_face_t2d_tm(j->ctx, j->face_id, &phi[0], &phi[1], 4, &h)) {
            j->n_fail++;
            continue;
        }
        ddiv d5_tot[6];
        eval_bulk_rect_d5_tm2d(cfg, &phi[0], &phi[1], d5_tot);
        tm2d neg_v;
        tm2d_neg(&phi[1], &neg_v);
        int ok5 = 1;
        for (int c = 0; c < 3; c++) {
            ddiv d5c[6];
            if (!eval_corner_so3_d5_ddiv(&cs_arr[c], &phi[0], &phi[1], d5c)) { ok5 = 0; break; }
            for (int b = 0; b <= 5; b++) d5_tot[b] = ddiv_add(d5_tot[b], d5c[b]);
            if (c >= 1) {
                ddiv d5m[6];
                if (!eval_corner_so3_d5_ddiv(&cs_arr[c], &phi[0], &neg_v, d5m)) { ok5 = 0; break; }
                for (int b = 0; b <= 5; b++) {
                    double sgn = (b % 2 == 1) ? -mir_sgn : mir_sgn;
                    d5_tot[b] = ddiv_add(d5_tot[b], ddiv_mul_d(d5m[b], sgn));
                }
            }
        }
        if (!ok5) { j->n_fail++; continue; }

        j->max_d3 = maxd(j->max_d3, jet_frob_norm_ub(&h, 3));
        j->max_d4 = maxd(j->max_d4, jet_frob_norm_ub(&h, 4));
        j->max_d5_wt = maxd(j->max_d5_wt, ddiv_up_mul(rho336, d5_frob_ub(d5_tot)));
    }
    return NULL;
}

int s20v3_certify_coons_d4_d5_grid(const void *p, int face_id, int P, int Ns, int Nt,
                                   const double *s_knots, const double *t_knots,
                                   const double *bot_4tm, const double *top_4tm,
                                   const double *left_4tm, const double *right_4tm,
                                   const double *corners_ddiv24, int n_threads,
                                   double *out_4) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    int total = Ns * Nt;
    if (n_threads < 1) n_threads = 1;
    if (n_threads > total) n_threads = (total > 0) ? total : 1;
    ddiv P00[2], P10[2], P01[2], P11[2];
    for (int m = 0; m < 2; m++) {
        P00[m] = ddiv_make(corners_ddiv24[0  + 3 * m], corners_ddiv24[1  + 3 * m], corners_ddiv24[2  + 3 * m]);
        P10[m] = ddiv_make(corners_ddiv24[6  + 3 * m], corners_ddiv24[7  + 3 * m], corners_ddiv24[8  + 3 * m]);
        P01[m] = ddiv_make(corners_ddiv24[12 + 3 * m], corners_ddiv24[13 + 3 * m], corners_ddiv24[14 + 3 * m]);
        P11[m] = ddiv_make(corners_ddiv24[18 + 3 * m], corners_ddiv24[19 + 3 * m], corners_ddiv24[20 + 3 * m]);
    }
    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 16 * 1024 * 1024);
    pthread_t *ths = (pthread_t *)malloc((size_t)n_threads * sizeof(pthread_t));
    coons_d4d5_job_t *jobs = (coons_d4d5_job_t *)malloc((size_t)n_threads * sizeof(coons_d4d5_job_t));
    for (int t = 0; t < n_threads; t++) {
        memset(&jobs[t], 0, sizeof(coons_d4d5_job_t));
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
        pthread_create(&ths[t], &attr, coons_d4d5_worker, &jobs[t]);
    }
    pthread_attr_destroy(&attr);
    double md3 = 0.0, md4 = 0.0, md5w = 0.0, minJ = 1e30;
    int n_fail = 0;
    for (int t = 0; t < n_threads; t++) {
        pthread_join(ths[t], NULL);
        md3 = maxd(md3, jobs[t].max_d3);
        md4 = maxd(md4, jobs[t].max_d4);
        md5w = maxd(md5w, jobs[t].max_d5_wt);
        minJ = mind(minJ, jobs[t].min_J_lb);
        n_fail += jobs[t].n_fail;
    }
    free(ths); free(jobs);
    out_4[0] = md3; out_4[1] = md4; out_4[2] = md5w; out_4[3] = minJ;
    return n_fail;
}

/* Single-point diagnostic helper for independent finite-difference cross-check of D^5! */
int s20v3_eval_point_d4_d5(const void *p, int face_id, double u0, double v0,
                           double *out_d4_5, double *out_d5_6) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    tm2d u, v, neg_v;
    tm2d_const(&u, ddiv_from_d(u0), 2);
    tm2d_const(&v, ddiv_from_d(v0), 2);
    tm2d_neg(&v, &neg_v);
    t2d_tm h;
    if (!eval_h_face_t2d_tm(ctx, face_id, &u, &v, 4, &h)) return 0;
    static const double f4[5] = {24.0, 6.0, 4.0, 6.0, 24.0};
    for (int b = 0; b <= 4; b++) {
        out_d4_5[b] = f4[b] * h.c[t2d_tm_idx(4 - b, b)].c[0].hi;
    }
    const corner_so3_iv_t *cs_arr = (face_id == 0) ? ctx->f1_c : ctx->f2_c;
    const face_ring_iv_t *cfg = &ctx->fspec[face_id];
    double mir_sgn = (face_id == 0) ? 1.0 : -1.0;
    ddiv d5_tot[6];
    eval_bulk_rect_d5_tm2d(cfg, &u, &v, d5_tot);
    for (int c = 0; c < 3; c++) {
        ddiv d5c[6];
        if (!eval_corner_so3_d5_ddiv(&cs_arr[c], &u, &v, d5c)) return 0;
        for (int b = 0; b <= 5; b++) d5_tot[b] = ddiv_add(d5_tot[b], d5c[b]);
        if (c >= 1) {
            ddiv d5m[6];
            if (!eval_corner_so3_d5_ddiv(&cs_arr[c], &u, &neg_v, d5m)) return 0;
            for (int b = 0; b <= 5; b++) {
                double sgn = (b % 2 == 1) ? -mir_sgn : mir_sgn;
                d5_tot[b] = ddiv_add(d5_tot[b], ddiv_mul_d(d5m[b], sgn));
            }
        }
    }
    for (int b = 0; b <= 5; b++) out_d5_6[b] = d5_tot[b].hi;
    return 1;
}

/* ============================================================================
 * 4. Single-Pass Per-Segment 16-Thread 106-Bit Edge Certifier (Zero Redundant Pass!)
 *    Outputs per-segment 10 doubles: [ok(1/0), by_ord_sq[0..4], ang_ord_sq[0..3]]
 *    plus optional 20 doubles seg_asymp_out (when non-NULL, e.g. e24@6d)!
 * ============================================================================ */

typedef struct {
    const g20a2a_ctx_t *ctx;
    int edge_id, P, n_seg, tid, n_threads;
    const double *t_ab_ddiv6;
    double *seg_out10;
    double *seg_asymp20;
    int n_fail;
} s20v3_edge_per_seg_job_t;

static void *s20v3_edge_per_seg_worker(void *arg) {
    s20v3_edge_per_seg_job_t *j = (s20v3_edge_per_seg_job_t *)arg;
    j->n_fail = 0;
    for (int i = j->tid; i < j->n_seg; i += j->n_threads) {
        ddiv ta = ddiv_make(j->t_ab_ddiv6[6 * i + 0], j->t_ab_ddiv6[6 * i + 1], j->t_ab_ddiv6[6 * i + 2]);
        ddiv tb = ddiv_make(j->t_ab_ddiv6[6 * i + 3], j->t_ab_ddiv6[6 * i + 4], j->t_ab_ddiv6[6 * i + 5]);
        ddiv t0 = ddiv_ldexp(ddiv_add(ta, tb), -1);
        ddiv ht = ddiv_ldexp(ddiv_sub(tb, ta), -1);
        double by_ord[5] = {0}, ang_ord[5] = {0};
        double linf = 0, alinf = 0, mkg = 0, mqp = 0;
        double qlo = 1e30, qhi = -1e30, q2lo = 1e30, q2hi = -1e30, q3lo = 1e30, q3hi = -1e30;
        ddiv a3 = ddiv_zero(), elen = ddiv_zero();
        double *ap = j->seg_asymp20 ? (j->seg_asymp20 + (size_t)i * 20) : NULL;
        int ok = certify_edge_seg(j->ctx, j->edge_id, j->P, t0, ht,
                                  by_ord, &linf, ang_ord, &alinf,
                                  &mkg, &qlo, &qhi, &mqp,
                                  &q2lo, &q2hi, &q3lo, &q3hi,
                                  &a3, &elen, NULL, ap);
        double *o = j->seg_out10 + (size_t)i * 10;
        o[0] = ok ? 1.0 : 0.0;
        for (int k = 0; k < 5; k++) o[1 + k] = ok ? by_ord[k] : -1.0;
        for (int k = 0; k < 4; k++) o[6 + k] = ok ? ang_ord[k] : -1.0;
        if (!ok) j->n_fail++;
    }
    return NULL;
}

int s20v3_certify_edges_per_seg_ddiv(const void *p, int edge_id, int P, int n_seg,
                                     const double *t_ab_ddiv6, int n_threads,
                                     double *seg_out10, double *seg_asymp20) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    if (n_threads < 1) n_threads = 1;
    if (n_threads > n_seg) n_threads = (n_seg > 0) ? n_seg : 1;
    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 16 * 1024 * 1024);
    pthread_t *ths = (pthread_t *)malloc((size_t)n_threads * sizeof(pthread_t));
    s20v3_edge_per_seg_job_t *jobs = (s20v3_edge_per_seg_job_t *)malloc((size_t)n_threads * sizeof(s20v3_edge_per_seg_job_t));
    for (int t = 0; t < n_threads; t++) {
        jobs[t] = (s20v3_edge_per_seg_job_t){ctx, edge_id, P, n_seg, t, n_threads, t_ab_ddiv6, seg_out10, seg_asymp20, 0};
        pthread_create(&ths[t], &attr, s20v3_edge_per_seg_worker, &jobs[t]);
    }
    pthread_attr_destroy(&attr);
    int n_fail = 0;
    for (int t = 0; t < n_threads; t++) {
        pthread_join(ths[t], NULL);
        n_fail += jobs[t].n_fail;
    }
    free(ths); free(jobs);
    return n_fail;
}
