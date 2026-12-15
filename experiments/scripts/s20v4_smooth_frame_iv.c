/*
 * s20v4_smooth_frame_iv.c — 106-Bit Outward-Rounded C99 Certifier for Spec S20v4:
 *   1. Exact C^{5,1} degree-11 clamped smoothstep6 (S_6) smooth-frame evaluator
 *      eval_h_face_t2d_tm_s6 WITH exact synthetic-division Taylor shift (closes P1-B)
 *      and mandatory startup self-tests s20v4_s6_selftest & s20v4_hsm_continuity_selftest.
 *   2. 16-thread 106-bit polar certifier for weighted sup norms of:
 *        - delta_h = h_0 - h_sm (k = 0..4, unweighted & r^{k-1+0.36}-weighted)
 *        - r^{2.36} |D^4 h_0|_F and r^{2.36} |D^4 h_sm|_F on r in [r_core, r_out].
 *   3. 16-thread 106-bit bulk box certifier for |D^4 h_0|_F = |D^4 h_sm|_F on r >= r_out.
 *   4. Single-pass 16-thread 106-bit per-segment edge certifier for all 4 edge orbits.
 *
 * Reuses the pinned zero-libm-trust s20v2_gate20a2a_iv_core.c directly (zero duplication).
 *
 * Compilation:
 *   clang -O3 -ffp-contract=off -march=native -shared -fPIC -Wall -Wextra -Werror \
 *     -o experiments/scripts/libs20v4_smooth_frame_iv.so experiments/scripts/s20v4_smooth_frame_iv.c -lm -lpthread
 */

#include "s20v2_gate20a2a_iv_core.c"

/* ============================================================================
 * 1. Exact C^{5,1} Degree-11 Clamped Smoothstep6:
 *    S_6(t) = t^6 * (462 - 1980*t + 3465*t^2 - 3080*t^3 + 1386*t^4 - 252*t^5)
 *    Satisfies S_6(0)=0, S_6(1)=1, S_6^{(1..5)}(0) = S_6^{(1..5)}(1) = 0.
 * ============================================================================ */

static void t2d_tm_smoothstep6(const t2d_tm *t, t2d_tm *out, int K) {
    /* Exact shifted 1D composition S_6(t0 + dt) with synthetic-division Taylor shift
     * around midpoint t0 (matching t2d_tm_smoothstep5 in s20v2_t2d_tm.h, closes P1-B!):
     *   S_6(t) = 462 t^6 - 1980 t^7 + 3465 t^8 - 3080 t^9 + 1386 t^10 - 252 t^11 */
    int P = t->P;
    ddiv t0 = ddiv_make(t->c[0].c[0].hi, t->c[0].c[0].lo, 0.0);
    ddiv a[12] = {
        ddiv_zero(), ddiv_zero(), ddiv_zero(), ddiv_zero(), ddiv_zero(), ddiv_zero(),
        ddiv_from_d(462.0), ddiv_from_d(-1980.0), ddiv_from_d(3465.0),
        ddiv_from_d(-3080.0), ddiv_from_d(1386.0), ddiv_from_d(-252.0)
    };
    for (int j = 0; j < 11; j++) {
        for (int i = 10; i >= j; i--) {
            a[i] = ddiv_add(a[i], ddiv_mul(a[i + 1], t0));
        }
    }
    static const double bin11[12][5] = {
        {1,0,0,0,0}, {1,1,0,0,0}, {1,2,1,0,0}, {1,3,3,1,0},
        {1,4,6,4,1}, {1,5,10,10,5}, {1,6,15,20,15}, {1,7,21,35,35},
        {1,8,28,56,70}, {1,9,36,84,126}, {1,10,45,120,210}, {1,11,55,165,330}
    };
    tm2d dt = t->c[0];
    dt.c[0] = ddiv_sub(dt.c[0], t0);
    tm2d gk[T2D_TM_MAX_K + 1];
    for (int k = 0; k <= K; k++) {
        tm2d acc;
        tm2d_const(&acc, ddiv_mul_d(a[11], bin11[11][k]), P);
        for (int j = 10; j >= k; j--) {
            tm2d tmp;
            tm2d_mul(&acc, &dt, &tmp);
            tmp.c[0] = ddiv_add(tmp.c[0], ddiv_mul_d(a[j], bin11[j][k]));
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

/* ============================================================================
 * 5. Mandatory S20v4 Startup Unit Self-Tests (Closes Audit P1-B, N17, N18!)
 *    - s20v4_s6_selftest: checks S_6^{(0..4)}(t)/k! at 7 interior points with
 *      exact 106-bit ddiv reference & literal width <= 1e-14 (both 106-bit
 *      absolute width and double-cast relative width) + straddle boxes around
 *      0 and 1 + clamping branches t<=0, t>=1.
 *    - s20v4_hsm_continuity_selftest: checks C^0 and C^1 (d_u, d_v) continuity
 *      of BOTH hsm_out and dh_out across ALL ring ramp endpoints (alo, ahi,
 *      blo, bhi for k=0..n_rings-1) AND bulk ramp endpoints (bulk_a, xiM), plus
 *      exact dh_out === 0 (value & gradient) inside r_in and outside r_out on
 *      actual surrogate faces F1 and F2.
 * ============================================================================ */

static void ref_s6_derivs_at_point(double tv, ddiv out_dk_over_fact[5]) {
    ddiv x = ddiv_from_d(tv);
    ddiv x2 = ddiv_mul(x, x), x3 = ddiv_mul(x2, x), x4 = ddiv_mul(x2, x2);
    ddiv x5 = ddiv_mul(x4, x), x6 = ddiv_mul(x4, x2);
    ddiv p0 = ddiv_add(ddiv_from_d(462.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-1980.0),
              ddiv_mul(x, ddiv_add(ddiv_from_d(3465.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-3080.0),
              ddiv_mul(x, ddiv_add(ddiv_from_d(1386.0), ddiv_mul_d(x, -252.0))))))))));
    ddiv p1 = ddiv_add(ddiv_from_d(2772.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-13860.0),
              ddiv_mul(x, ddiv_add(ddiv_from_d(27720.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-27720.0),
              ddiv_mul(x, ddiv_add(ddiv_from_d(13860.0), ddiv_mul_d(x, -2772.0))))))))));
    ddiv p2 = ddiv_add(ddiv_from_d(6930.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-41580.0),
              ddiv_mul(x, ddiv_add(ddiv_from_d(97020.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-110880.0),
              ddiv_mul(x, ddiv_add(ddiv_from_d(62370.0), ddiv_mul_d(x, -13860.0))))))))));
    ddiv p3 = ddiv_add(ddiv_from_d(9240.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-69300.0),
              ddiv_mul(x, ddiv_add(ddiv_from_d(194040.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-258720.0),
              ddiv_mul(x, ddiv_add(ddiv_from_d(166320.0), ddiv_mul_d(x, -41580.0))))))))));
    ddiv p4 = ddiv_add(ddiv_from_d(6930.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-69300.0),
              ddiv_mul(x, ddiv_add(ddiv_from_d(242550.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-388080.0),
              ddiv_mul(x, ddiv_add(ddiv_from_d(291060.0), ddiv_mul_d(x, -83160.0))))))))));
    out_dk_over_fact[0] = ddiv_mul(x6, p0);
    out_dk_over_fact[1] = ddiv_mul(x5, p1);
    out_dk_over_fact[2] = ddiv_mul(x4, p2);
    out_dk_over_fact[3] = ddiv_mul(x3, p3);
    out_dk_over_fact[4] = ddiv_mul(x2, p4);
}

int s20v4_s6_selftest(void) {
    /* Verify S_6^{(k)}(t)/k! (k=0..4) stored in t2d_tm jet c[pure_u_idx[k]]! */
    static const double pts[7] = {0.05, 0.25, 0.30, 0.50, 0.70, 0.75, 0.95};
    static const int pure_u_idx[5] = {0, 1, 3, 6, 10};
    for (int p = 0; p < 7; p++) {
        double tv = pts[p];
        ddiv ref[5];
        ref_s6_derivs_at_point(tv, ref);
        /* Note: t2d_tm stores Taylor jet coefficients (d^k f / du^k) / k! = ref[k] */
        tm2d u_tm;
        tm2d_var_xi(&u_tm, ddiv_from_d(tv), ddiv_from_d(1e-7), 2);
        t2d_tm tt, out;
        t2d_tm_var_u(&tt, &u_tm, 4);
        if (!t2d_tm_clamped_smoothstep6(&tt, &out, 4)) return -10 - p;
        for (int k = 0; k <= 4; k++) {
            ddiv rng = tm2d_range(&out.c[pure_u_idx[k]]);
            double exact_val = ref[k].hi;
            double lo = ddiv_lo_d(rng), hi = ddiv_hi_d(rng);
            if (!(lo <= exact_val && exact_val <= hi)) return -100 - 10 * p - k;
            if ((hi - lo) > 1e-4 * (1.0 + fabs(exact_val))) return -200 - 10 * p - k;
        }
        /* Exact point interval: 106-bit ddiv width 2*rad <= 1e-14 (literal Spec S20v4 s2.1!)
         * AND 53-bit double-cast relative width <= 1e-14 * (1 + |exact|) (Closes Note N18!) */
        tm2d u_pt;
        tm2d_const(&u_pt, ddiv_from_d(tv), 2);
        t2d_tm tt_pt, out_pt;
        t2d_tm_var_u(&tt_pt, &u_pt, 4);
        if (!t2d_tm_clamped_smoothstep6(&tt_pt, &out_pt, 4)) return -300 - p;
        for (int k = 0; k <= 4; k++) {
            ddiv rng = tm2d_range(&out_pt.c[pure_u_idx[k]]);
            ddiv diff = ddiv_sub(rng, ref[k]);
            if (!(ddiv_lo_d(diff) <= 0.0 && ddiv_hi_d(diff) >= 0.0)) return -400 - 10 * p - k;
            if (2.0 * rng.rad > 1e-14) return -450 - 10 * p - k;
            double exact_val = ref[k].hi;
            double lo = ddiv_lo_d(rng), hi = ddiv_hi_d(rng);
            if (!(lo <= exact_val && exact_val <= hi)) return -480 - 10 * p - k;
            if ((hi - lo) > 1e-14 * (1.0 + fabs(exact_val))) return -500 - 10 * p - k;
        }
    }
    /* Straddle boxes [-0.005, 0.005] and [0.995, 1.005] */
    for (int side = 0; side < 2; side++) {
        double ctr = (side == 0) ? 0.0 : 1.0;
        double probe = (side == 0) ? 0.004 : 0.996;
        tm2d u_st;
        tm2d_var_xi(&u_st, ddiv_from_d(ctr), ddiv_from_d(0.005), 2);
        t2d_tm tt_st, out_st;
        t2d_tm_var_u(&tt_st, &u_st, 4);
        if (!t2d_tm_clamped_smoothstep6(&tt_st, &out_st, 4)) return -600 - side;
        ddiv ref[5];
        ref_s6_derivs_at_point(probe, ref);
        for (int k = 0; k <= 4; k++) {
            ddiv rng = tm2d_range(&out_st.c[pure_u_idx[k]]);
            double exact_val = ref[k].hi;
            if (!(ddiv_lo_d(rng) <= exact_val && exact_val <= ddiv_hi_d(rng))) return -650 - 10 * side - k;
        }
    }
    /* Clamped branches t <= 0 => 0, t >= 1 => 1 */
    for (int side = 0; side < 2; side++) {
        double tv = (side == 0) ? -0.1 : 1.1;
        tm2d u_cl;
        tm2d_const(&u_cl, ddiv_from_d(tv), 2);
        t2d_tm tt_cl, out_cl;
        t2d_tm_var_u(&tt_cl, &u_cl, 4);
        if (!t2d_tm_clamped_smoothstep6(&tt_cl, &out_cl, 4)) return -700 - side;
        double expect0 = (side == 0) ? 0.0 : 1.0;
        ddiv r0 = tm2d_range(&out_cl.c[0]);
        if (fabs(ddiv_lo_d(r0) - expect0) > 1e-15 || fabs(ddiv_hi_d(r0) - expect0) > 1e-15) return -710 - side;
        for (int k = 1; k <= 4; k++) {
            ddiv rk = tm2d_range(&out_cl.c[pure_u_idx[k]]);
            if (fabs(ddiv_lo_d(rk)) > 1e-15 || fabs(ddiv_hi_d(rk)) > 1e-15) return -720 - 10 * side - k;
        }
    }
    return 1;
}

static int eval_pt_c1_jet(const g20a2a_ctx_t *ctx, int fid, double uu, double vv, double rr,
                          double hsm_j[3], double dh_j[3]) {
    tm2d utm, vtm;
    tm2d_const(&utm, ddiv_from_d(uu), 2);
    tm2d_const(&vtm, ddiv_from_d(vv), 2);
    t2d_tm h0, hsm, dh;
    if (!eval_h_face_s5_s6_diff_ex(ctx, fid, &utm, &vtm, NULL, 2, &h0, &hsm, &dh, NULL, rr, rr)) {
        return 0;
    }
    /* t2d_tm c[0] = f, c[1] = df/du, c[2] = df/dv */
    for (int m = 0; m < 3; m++) {
        hsm_j[m] = tm2d_range(&hsm.c[m]).hi;
        dh_j[m] = tm2d_range(&dh.c[m]).hi;
    }
    return 1;
}

int s20v4_hsm_continuity_selftest(const void *p) {
    /* Verify C^0 and C^1 (d_u, d_v) continuity of BOTH hsm_out and dh_out across:
     *   - ALL ring ramp endpoints (alo, ahi, blo, bhi for k = 0 .. n_rings - 1)
     *   - BOTH bulk ramp endpoints (bulk_a, xiM)
     * AND exact vanishing of dh_out (value & gradient <= 1e-15) inside r_in and outside r_out,
     * on actual surrogate faces F1 and F2 (Closes Audit Note N17!). */
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    for (int fid = 0; fid < 2; fid++) {
        const face_ring_iv_t *cfg = &ctx->fspec[fid];
        const corner_so3_iv_t *cs = (fid == 0) ? ctx->f1_c : ctx->f2_c;
        double cu = cs[0].u0.hi, cv = cs[0].v0.hi;
        double dir_u = (fid == 0) ? 1.0 : -1.0;
        double dir_v = 0.25;
        double nrm = sqrt(dir_u * dir_u + dir_v * dir_v);
        dir_u /= nrm; dir_v /= nrm;

        /* Collect all ring ramp endpoints (4 * n_rings) + 2 bulk ramp endpoints */
        double xi_pts[64];
        int n_pts = 0;
        for (int k = 0; k < cfg->n_rings && n_pts + 4 <= 60; k++) {
            ddiv alo, ahi, blo, bhi;
            iv_ring_bounds(cfg, k, &alo, &ahi, &blo, &bhi);
            xi_pts[n_pts++] = alo.hi;
            xi_pts[n_pts++] = ahi.hi;
            xi_pts[n_pts++] = blo.hi;
            xi_pts[n_pts++] = bhi.hi;
        }
        xi_pts[n_pts++] = cfg->bulk_a.hi;
        xi_pts[n_pts++] = cfg->xiM.hi;

        for (int idx = 0; idx < n_pts; idx++) {
            double r_star = exp(xi_pts[idx]);
            /* Relative step 1e-5 * r_star (capped at 1e-7): well clear of neighboring ramps,
             * gives O(eps * r^{-0.36}) <= 1e-5 C^1 difference on every endpoint! */
            double eps = mind(1e-7, 1e-5 * r_star);
            double rm = r_star - eps, rp = r_star + eps;
            double hsm_m[3], dh_m[3], hsm_p[3], dh_p[3];
            if (!eval_pt_c1_jet(ctx, fid, cu + rm * dir_u, cv + rm * dir_v, rm, hsm_m, dh_m)) {
                return -800 - 100 * fid - 2 * idx;
            }
            if (!eval_pt_c1_jet(ctx, fid, cu + rp * dir_u, cv + rp * dir_v, rp, hsm_p, dh_p)) {
                return -800 - 100 * fid - 2 * idx - 1;
            }
            /* C^0 continuity of hsm_out & dh_out */
            if (fabs(hsm_p[0] - hsm_m[0]) > 1e-5) return -1000 - 100 * fid - idx;
            if (fabs(dh_p[0] - dh_m[0]) > 1e-9) return -1200 - 100 * fid - idx;
            /* C^1 (d_u, d_v) continuity of hsm_out & dh_out */
            for (int m = 1; m <= 2; m++) {
                if (fabs(hsm_p[m] - hsm_m[m]) > 1e-4) return -1400 - 100 * fid - 2 * idx - (m - 1);
                if (fabs(dh_p[m] - dh_m[m]) > 1e-7) return -1600 - 100 * fid - 2 * idx - (m - 1);
            }
        }

        /* Exact dh_out === 0 (value AND gradient) strictly inside r_in = exp(xi0) and outside r_out = exp(xiM) */
        double r_in_probe = 0.5 * exp(cfg->xi0.hi);
        double r_out_probe = exp(cfg->xiM.hi) + 1e-5;
        double r_mid_probe = 0.5 * (exp(cfg->bulk_a.hi) + exp(cfg->xiM.hi));
        double hsm_v[3], dh_v[3];
        if (!eval_pt_c1_jet(ctx, fid, cu + r_in_probe * dir_u, cv + r_in_probe * dir_v, r_in_probe, hsm_v, dh_v)) {
            return -1800 - fid;
        }
        for (int m = 0; m < 3; m++) {
            if (fabs(dh_v[m]) > 1e-15) return -1810 - 10 * fid - m;
        }
        if (!eval_pt_c1_jet(ctx, fid, cu + r_out_probe * dir_u, cv + r_out_probe * dir_v, r_out_probe, hsm_v, dh_v)) {
            return -1850 - fid;
        }
        for (int m = 0; m < 3; m++) {
            if (fabs(dh_v[m]) > 1e-15) return -1860 - 10 * fid - m;
        }
        if (!eval_pt_c1_jet(ctx, fid, cu + r_mid_probe * dir_u, cv + r_mid_probe * dir_v, r_mid_probe, hsm_v, dh_v)) {
            return -1880 - fid;
        }
        if (fabs(dh_v[0]) > 1e-9) return -1890 - fid;
    }
    return 1;
}

/* ============================================================================
 * 6. Full K = 5 Outward-Rounded 106-Bit Jet Engine (`t2d5` & `t1d5`) for
 *    Stage-2 Graded Garding C43 Transfer Remediation:
 *      - s20v4_c4_knot_continuity_selftest: C^4 physical (u, v) continuity of
 *        h_0, h_sm, delta_h across all 14 ring/bulk ramp knots on all 6 corners
 *        of F1+ and F2+, plus K=5 S_5/S_6 unit tests & exact inside/outside 0.
 *      - s20v4_certify_polar_s6_k5_zone: r^4 |D^5 delta_h|_F & r^{3.36} |D^5 h_sm|_F.
 *      - s20v4_certify_polar_pde_k5_zone & s20v4_certify_coons_pde_k5_grid:
 *        exact K=5 -> D^3 r_{int,0} weighted L^2 & grad r_{int,0} enclosures.
 *      - s20v4_certify_edges_k5_per_seg_ddiv: exact K=5 edge arclength norms
 *        e_5(inc48), e_4(ang48, e12, e24), e_0..e_3(g_ang'), and (R0*rho)^3 |kap_2d'''|.
 * ============================================================================ */

#define T2D5_MAX_K 5
#define T2D5_MAX_LEN 21

typedef struct {
    int K;
    int P;
    tm2d c[T2D5_MAX_LEN];
} t2d5;

static inline int t2d5_idx(int a, int b) {
    int s = a + b;
    return s * (s + 1) / 2 + b;
}

static inline int t2d5_len(int K) {
    return (K + 1) * (K + 2) / 2;
}

static inline void t2d5_zero(t2d5 *x, int K, int P) {
    x->K = K;
    x->P = P;
    int n = t2d5_len(K);
    for (int i = 0; i < n; i++) tm2d_zero(&x->c[i], P);
}

static inline void t2d5_const_ddiv(t2d5 *x, ddiv v, int K, int P) {
    t2d5_zero(x, K, P);
    tm2d_const(&x->c[0], v, P);
}

static inline void t2d5_var_u(t2d5 *x, const tm2d *u, int K) {
    t2d5_zero(x, K, u->P);
    x->c[0] = *u;
    if (K >= 1) tm2d_const(&x->c[1], ddiv_one(), u->P);
}

static inline void t2d5_var_v(t2d5 *x, const tm2d *v, int K) {
    t2d5_zero(x, K, v->P);
    x->c[0] = *v;
    if (K >= 1) tm2d_const(&x->c[2], ddiv_one(), v->P);
}

static inline void t2d5_add(const t2d5 *a, const t2d5 *b, t2d5 *out, int K) {
    out->K = K;
    out->P = a->P;
    int n = t2d5_len(K);
    for (int i = 0; i < n; i++) tm2d_add(&a->c[i], &b->c[i], &out->c[i]);
}

static inline void t2d5_sub(const t2d5 *a, const t2d5 *b, t2d5 *out, int K) {
    out->K = K;
    out->P = a->P;
    int n = t2d5_len(K);
    for (int i = 0; i < n; i++) tm2d_sub(&a->c[i], &b->c[i], &out->c[i]);
}

static inline void t2d5_scale(const t2d5 *a, ddiv s, t2d5 *out, int K) {
    out->K = K;
    out->P = a->P;
    int n = t2d5_len(K);
    for (int i = 0; i < n; i++) tm2d_scale(&a->c[i], s, &out->c[i]);
}

static inline void t2d5_mul(const t2d5 *a, const t2d5 *b, t2d5 *out, int K) {
    t2d5 res;
    t2d5_zero(&res, K, a->P);
    for (int sa = 0; sa <= K; sa++) {
        for (int ba = 0; ba <= sa; ba++) {
            int aa = sa - ba;
            const tm2d *ca = &a->c[t2d5_idx(aa, ba)];
            for (int sb = 0; sb <= K - sa; sb++) {
                for (int bb = 0; bb <= sb; bb++) {
                    int ab = sb - bb;
                    const tm2d *cb = &b->c[t2d5_idx(ab, bb)];
                    tm2d prod, sum;
                    tm2d_mul(ca, cb, &prod);
                    int idx = t2d5_idx(aa + ab, ba + bb);
                    tm2d_add(&res.c[idx], &prod, &sum);
                    res.c[idx] = sum;
                }
            }
        }
    }
    *out = res;
}

static inline void t2d5_compose_1d(const t2d5 *X, const tm2d gk[T2D5_MAX_K + 1], t2d5 *out, int K) {
    int P = X->P;
    t2d5 dx = *X;
    tm2d_zero(&dx.c[0], P);

    t2d5 res;
    t2d5_zero(&res, K, P);
    res.c[0] = gk[0];
    if (K == 0) { *out = res; return; }

    t2d5 pw = dx;
    int n = t2d5_len(K);
    for (int k = 1; k <= K; k++) {
        int start = t2d5_len(k - 1);
        for (int i = start; i < n; i++) {
            tm2d prod, sum;
            tm2d_mul(&gk[k], &pw.c[i], &prod);
            tm2d_add(&res.c[i], &prod, &sum);
            res.c[i] = sum;
        }
        if (k < K) {
            t2d5 next;
            t2d5_mul(&pw, &dx, &next, K);
            pw = next;
        }
    }
    *out = res;
}

static void t2d5_compose_2d(const t2d5 *W_loc, const t2d5 *d1, const t2d5 *d2, int K, t2d5 *out) {
    int P = W_loc->P;
    t2d5 d1p[T2D5_MAX_K + 1], d2p[T2D5_MAX_K + 1];
    t2d5_const_ddiv(&d1p[0], ddiv_one(), K, P);
    t2d5_const_ddiv(&d2p[0], ddiv_one(), K, P);
    for (int m = 1; m <= K; m++) {
        t2d5_mul(&d1p[m - 1], d1, &d1p[m], K);
        t2d5_mul(&d2p[m - 1], d2, &d2p[m], K);
    }
    t2d5_zero(out, K, P);
    out->c[0] = W_loc->c[0];
    int lenK = t2d5_len(K);
    for (int s = 1; s <= K; s++) {
        int start = t2d5_len(s - 1);
        for (int b = 0; b <= s; b++) {
            int a = s - b;
            const tm2d *wc = &W_loc->c[t2d5_idx(a, b)];
            t2d5 mon;
            if (b == 0) mon = d1p[a];
            else if (a == 0) mon = d2p[b];
            else t2d5_mul(&d1p[a], &d2p[b], &mon, K);
            for (int i = start; i < lenK; i++) {
                tm2d prod, sum;
                tm2d_mul(wc, &mon.c[i], &prod);
                tm2d_add(&out->c[i], &prod, &sum);
                out->c[i] = sum;
            }
        }
    }
}

static inline int t2d5_inv(const t2d5 *X, t2d5 *out, int K) {
    if (!tm2d_nonzero(&X->c[0])) return 0;
    tm2d inv0, gk[T2D5_MAX_K + 1];
    tm2d_inv(&X->c[0], &inv0);
    gk[0] = inv0;
    for (int k = 1; k <= K; k++) {
        tm2d prod;
        tm2d_mul(&gk[k - 1], &inv0, &prod);
        tm2d_neg(&prod, &gk[k]);
    }
    t2d5_compose_1d(X, gk, out, K);
    return 1;
}

static inline int t2d5_div(const t2d5 *a, const t2d5 *b, t2d5 *out, int K) {
    t2d5 ib;
    if (!t2d5_inv(b, &ib, K)) return 0;
    t2d5_mul(a, &ib, out, K);
    return 1;
}

static inline int t2d5_sqrt(const t2d5 *X, t2d5 *out, int K) {
    if (!(ddiv_lo_d(tm2d_range(&X->c[0])) > 0.0)) return 0;
    tm2d inv0, gk[T2D5_MAX_K + 1];
    tm2d_sqrt(&X->c[0], &gk[0]);
    if (K >= 1) tm2d_inv(&X->c[0], &inv0);
    for (int k = 1; k <= K; k++) {
        ddiv fac = ddiv_div(ddiv_sub(ddiv_from_d(0.5), ddiv_from_d((double)(k - 1))), ddiv_from_d((double)k));
        tm2d prod;
        tm2d_mul(&gk[k - 1], &inv0, &prod);
        tm2d_scale(&prod, fac, &gk[k]);
    }
    t2d5_compose_1d(X, gk, out, K);
    return 1;
}

static inline int t2d5_log(const t2d5 *X, t2d5 *out, int K) {
    if (!(ddiv_lo_d(tm2d_range(&X->c[0])) > 0.0)) return 0;
    tm2d inv0, pw, gk[T2D5_MAX_K + 1];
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
    t2d5_compose_1d(X, gk, out, K);
    return 1;
}

static inline int t2d5_atan(const t2d5 *X, t2d5 *out, int K) {
    tm2d x0 = X->c[0], x02, q0, two_x0, dk[T2D5_MAX_K + 1], gk[T2D5_MAX_K + 1];
    tm2d_atan(&x0, &gk[0]);
    if (K >= 1) {
        tm2d_mul(&x0, &x0, &x02);
        x02.c[0] = ddiv_add(x02.c[0], ddiv_one());
        if (!(ddiv_lo_d(tm2d_range(&x02)) > 0.0)) return 0;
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
    t2d5_compose_1d(X, gk, out, K);
    return 1;
}

static inline int t2d5_atan2(const t2d5 *y, const t2d5 *x, t2d5 *out, int K) {
    ddiv xr = tm2d_range(&x->c[0]), yr = tm2d_range(&y->c[0]);
    double xlo = ddiv_lo_d(xr), ylo = ddiv_lo_d(yr), yhi = ddiv_hi_d(yr);
    double xabs = ddiv_abs_ub(xr), yabs = ddiv_abs_ub(yr);
    if (xlo > 0.0 && (yabs <= 2.0 * xlo || (ylo <= 0.0 && yhi >= 0.0))) {
        t2d5 q;
        if (!t2d5_div(y, x, &q, K)) return 0;
        return t2d5_atan(&q, out, K);
    }
    if (ylo > 0.0 && (xabs <= 2.0 * ylo || xlo <= 0.0)) {
        t2d5 q, at;
        if (!t2d5_div(x, y, &q, K)) return 0;
        if (!t2d5_atan(&q, &at, K)) return 0;
        t2d5_scale(&at, ddiv_from_d(-1.0), out, K);
        out->c[0].c[0] = ddiv_add(out->c[0].c[0], DDIV_PI_2);
        return 1;
    }
    if (yhi < 0.0 && (xabs <= 2.0 * (-yhi) || xlo <= 0.0)) {
        t2d5 q, at;
        if (!t2d5_div(x, y, &q, K)) return 0;
        if (!t2d5_atan(&q, &at, K)) return 0;
        t2d5_scale(&at, ddiv_from_d(-1.0), out, K);
        out->c[0].c[0] = ddiv_sub(out->c[0].c[0], DDIV_PI_2);
        return 1;
    }
    if (xlo > 0.0) {
        t2d5 q;
        if (!t2d5_div(y, x, &q, K)) return 0;
        return t2d5_atan(&q, out, K);
    }
    if (ylo > 0.0) {
        t2d5 q, at;
        if (!t2d5_div(x, y, &q, K)) return 0;
        if (!t2d5_atan(&q, &at, K)) return 0;
        t2d5_scale(&at, ddiv_from_d(-1.0), out, K);
        out->c[0].c[0] = ddiv_add(out->c[0].c[0], DDIV_PI_2);
        return 1;
    }
    if (yhi < 0.0) {
        t2d5 q, at;
        if (!t2d5_div(x, y, &q, K)) return 0;
        if (!t2d5_atan(&q, &at, K)) return 0;
        t2d5_scale(&at, ddiv_from_d(-1.0), out, K);
        out->c[0].c[0] = ddiv_sub(out->c[0].c[0], DDIV_PI_2);
        return 1;
    }
    return 0;
}

static inline void t2d5_build_polar_jets(const tm2d *xi_tm, const tm2d *r_tm, const tm2d *inv_r,
                                         const tm2d *th_tm, const tm2d *ct, const tm2d *st,
                                         int K,
                                         t2d5 *txi_out, t2d5 *tth_out, t2d5 *tr_out) {
    int P = r_tm->P;
    t2d5 dxi, dth;
    t2d5_zero(&dxi, K, P);
    t2d5_zero(&dth, K, P);
    if (K >= 1) {
        t2d5 wR, wI, pR, pI;
        t2d5_zero(&wR, K, P);
        t2d5_zero(&wI, K, P);
        tm2d_mul(ct, inv_r, &wR.c[1]);
        tm2d_mul(st, inv_r, &wR.c[2]);
        tm2d_neg(&wR.c[2], &wI.c[1]);
        wI.c[2] = wR.c[1];
        pR = wR; pI = wI;
        for (int k = 1; k <= K; k++) {
            ddiv sc = ddiv_div(ddiv_from_d((k % 2 == 1) ? 1.0 : -1.0), ddiv_from_d((double)k));
            int s0 = t2d5_len(k - 1), s1 = t2d5_len(k);
            for (int i = s0; i < s1; i++) {
                tm2d_axpy(&dxi.c[i], &pR.c[i], sc);
                tm2d_axpy(&dth.c[i], &pI.c[i], sc);
            }
            if (k < K) {
                t2d5 nR, nI, t1, t2;
                t2d5_mul(&pR, &wR, &t1, K);
                t2d5_mul(&pI, &wI, &t2, K);
                t2d5_sub(&t1, &t2, &nR, K);
                t2d5_mul(&pR, &wI, &t1, K);
                t2d5_mul(&pI, &wR, &t2, K);
                t2d5_add(&t1, &t2, &nI, K);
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
        t2d5 exp_dxi, pw;
        t2d5_const_ddiv(&exp_dxi, ddiv_one(), K, P);
        pw = dxi;
        ddiv fact = ddiv_one();
        int lenK = t2d5_len(K);
        for (int k = 1; k <= K; k++) {
            fact = ddiv_mul_d(fact, (double)k);
            ddiv invf = ddiv_inv(fact);
            int s0 = t2d5_len(k - 1);
            for (int i = s0; i < lenK; i++) tm2d_axpy(&exp_dxi.c[i], &pw.c[i], invf);
            if (k < K) {
                t2d5 nxt;
                t2d5_mul(&pw, &dxi, &nxt, K);
                pw = nxt;
            }
        }
        tr_out->K = K; tr_out->P = P;
        for (int i = 0; i < lenK; i++) tm2d_mul(r_tm, &exp_dxi.c[i], &tr_out->c[i]);
    }
}

static inline ddiv ddiv_hull_with_val(ddiv v, double target) {
    double h_lo = mind(target, ddiv_lo_d(v));
    double h_hi = maxd(target, ddiv_hi_d(v));
    double m = 0.5 * (h_lo + h_hi);
    double r = ddiv_up_add(maxd(ddiv_up_add(h_hi, -m), ddiv_up_add(m, -h_lo)), 1e-300);
    return ddiv_make(m, 0.0, r);
}

static void t2d5_smoothstep5(const t2d5 *t, t2d5 *out, int K) {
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
    static const double bin9[10][6] = {
        {1,0,0,0,0,0}, {1,1,0,0,0,0}, {1,2,1,0,0,0}, {1,3,3,1,0,0}, {1,4,6,4,1,0},
        {1,5,10,10,5,1}, {1,6,15,20,15,6}, {1,7,21,35,35,21}, {1,8,28,56,70,56}, {1,9,36,84,126,126}
    };
    tm2d dt = t->c[0];
    dt.c[0] = ddiv_sub(dt.c[0], t0);
    tm2d gk[T2D5_MAX_K + 1];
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
    t2d5_compose_1d(t, gk, out, K);
}

static void t2d5_smoothstep6(const t2d5 *t, t2d5 *out, int K) {
    int P = t->P;
    ddiv t0 = ddiv_make(t->c[0].c[0].hi, t->c[0].c[0].lo, 0.0);
    ddiv a[12] = {
        ddiv_zero(), ddiv_zero(), ddiv_zero(), ddiv_zero(), ddiv_zero(), ddiv_zero(),
        ddiv_from_d(462.0), ddiv_from_d(-1980.0), ddiv_from_d(3465.0),
        ddiv_from_d(-3080.0), ddiv_from_d(1386.0), ddiv_from_d(-252.0)
    };
    for (int j = 0; j < 11; j++) {
        for (int i = 10; i >= j; i--) {
            a[i] = ddiv_add(a[i], ddiv_mul(a[i + 1], t0));
        }
    }
    static const double bin11[12][6] = {
        {1,0,0,0,0,0}, {1,1,0,0,0,0}, {1,2,1,0,0,0}, {1,3,3,1,0,0},
        {1,4,6,4,1,0}, {1,5,10,10,5,1}, {1,6,15,20,15,6}, {1,7,21,35,35,21},
        {1,8,28,56,70,56}, {1,9,36,84,126,126}, {1,10,45,120,210,252}, {1,11,55,165,330,462}
    };
    tm2d dt = t->c[0];
    dt.c[0] = ddiv_sub(dt.c[0], t0);
    tm2d gk[T2D5_MAX_K + 1];
    for (int k = 0; k <= K; k++) {
        tm2d acc;
        tm2d_const(&acc, ddiv_mul_d(a[11], bin11[11][k]), P);
        for (int j = 10; j >= k; j--) {
            tm2d tmp;
            tm2d_mul(&acc, &dt, &tmp);
            tmp.c[0] = ddiv_add(tmp.c[0], ddiv_mul_d(a[j], bin11[j][k]));
            acc = tmp;
        }
        gk[k] = acc;
    }
    t2d5_compose_1d(t, gk, out, K);
}

static void ddiv_s5_derivs_on_0_hi_k5(double hi, ddiv out_dk_over_fact[6]) {
    ddiv_s5_derivs_on_0_hi(hi, out_dk_over_fact);
    double mid = 0.5 * hi;
    double rad = ddiv_up_add(maxd(ddiv_up_add(hi, -mid), mid), 1e-300);
    ddiv t = ddiv_make(mid, 0.0, rad);
    /* S_5^{(5)}(t) / 5! = 126 - 2520 t + 11340 t^2 - 17640 t^3 + 8820 t^4 */
    out_dk_over_fact[5] = ddiv_add(ddiv_from_d(126.0), ddiv_mul(t, ddiv_add(ddiv_from_d(-2520.0),
                          ddiv_mul(t, ddiv_add(ddiv_from_d(11340.0), ddiv_mul(t,
                          ddiv_add(ddiv_from_d(-17640.0), ddiv_mul_d(t, 8820.0))))))));
}

static void ddiv_s6_derivs_on_0_hi_k5(double hi, ddiv out_dk_over_fact[6]) {
    ddiv_s6_derivs_on_0_hi(hi, out_dk_over_fact);
    double mid = 0.5 * hi;
    double rad = ddiv_up_add(maxd(ddiv_up_add(hi, -mid), mid), 1e-300);
    ddiv t = ddiv_make(mid, 0.0, rad);
    /* S_6^{(5)}(t) / 5! = t * (2772 - 41580 t + 194040 t^2 - 388080 t^3 + 349272 t^4 - 116424 t^5) */
    ddiv p5 = ddiv_add(ddiv_from_d(2772.0), ddiv_mul(t, ddiv_add(ddiv_from_d(-41580.0),
              ddiv_mul(t, ddiv_add(ddiv_from_d(194040.0), ddiv_mul(t, ddiv_add(ddiv_from_d(-388080.0),
              ddiv_mul(t, ddiv_add(ddiv_from_d(349272.0), ddiv_mul_d(t, -116424.0))))))))));
    out_dk_over_fact[5] = ddiv_mul(t, p5);
}

static int t2d5_clamped_smoothstep5(const t2d5 *tt, t2d5 *out, int K) {
    int P = tt->P;
    ddiv rng = tm2d_range(&tt->c[0]);
    double lo = ddiv_lo_d(rng), hi = ddiv_hi_d(rng);
    if (hi <= 0.0) { t2d5_zero(out, K, P); return 1; }
    if (lo >= 1.0) { t2d5_const_ddiv(out, ddiv_one(), K, P); return 1; }
    if (lo >= 0.0 && hi <= 1.0) { t2d5_smoothstep5(tt, out, K); return 1; }
    if (lo < 0.0 && hi > 0.0) {
        double neg_lo = ddiv_up_add(0.0, -lo);
        if (neg_lo < hi && neg_lo <= 1e-9 && hi <= 1.0) {
            /* Box lies in [0, 1] with microscopic <= 1e-9 rounding overhang below 0:
             * orders 0..4 use exact C^4 polynomial + overhang radius; order 5 hulls with 0! */
            t2d5 poly;
            t2d5_smoothstep5(tt, &poly, K);
            ddiv dk[6];
            ddiv_s5_derivs_on_0_hi_k5(neg_lo, dk);
            tm2d ek[T2D5_MAX_K + 1];
            int k4 = (K <= 4) ? K : 4;
            for (int k = 0; k <= k4; k++) {
                double eb = ddiv_up_mul(2.0, ddiv_abs_ub(dk[k]));
                tm2d_const(&ek[k], ddiv_make(0.0, 0.0, eb), P);
            }
            if (K == 5) tm2d_zero(&ek[5], P);
            t2d5 err_j;
            t2d5_compose_1d(tt, ek, &err_j, K);
            t2d5_add(&poly, &err_j, out, K);
            if (K == 5) {
                for (int i = 15; i < 21; i++) {
                    tm2d_const(&out->c[i], ddiv_hull_with_val(tm2d_range(&poly.c[i]), 0.0), P);
                }
            }
            return 1;
        }
        if (hi <= 0.01 && (hi - lo) <= 0.02) {
            ddiv dk[6];
            ddiv_s5_derivs_on_0_hi_k5(hi, dk);
            tm2d gk[T2D5_MAX_K + 1];
            for (int k = 0; k <= K; k++) tm2d_const(&gk[k], ddiv_hull_with_val(dk[k], 0.0), P);
            t2d5_compose_1d(tt, gk, out, K);
            return 1;
        }
        return 0;
    }
    if (lo < 1.0 && hi > 1.0) {
        double s_hi = ddiv_up_add(1.0, -lo);
        double over = ddiv_up_add(hi, -1.0);
        if (over < s_hi && over <= 1e-9 && lo >= 0.0) {
            t2d5 poly;
            t2d5_smoothstep5(tt, &poly, K);
            ddiv dk[6];
            ddiv_s5_derivs_on_0_hi_k5(over, dk);
            tm2d ek[T2D5_MAX_K + 1];
            int k4 = (K <= 4) ? K : 4;
            for (int k = 0; k <= k4; k++) {
                double eb = ddiv_up_mul(2.0, ddiv_abs_ub(dk[k]));
                tm2d_const(&ek[k], ddiv_make(0.0, 0.0, eb), P);
            }
            if (K == 5) tm2d_zero(&ek[5], P);
            t2d5 err_j;
            t2d5_compose_1d(tt, ek, &err_j, K);
            t2d5_add(&poly, &err_j, out, K);
            if (K == 5) {
                for (int i = 15; i < 21; i++) {
                    tm2d_const(&out->c[i], ddiv_hull_with_val(tm2d_range(&poly.c[i]), 0.0), P);
                }
            }
            return 1;
        }
        if (s_hi <= 0.01 && (hi - lo) <= 0.02) {
            ddiv dk[6];
            ddiv_s5_derivs_on_0_hi_k5(s_hi, dk);
            tm2d gk[T2D5_MAX_K + 1];
            for (int k = 0; k <= K; k++) {
                ddiv v = (k == 0) ? ddiv_sub(ddiv_one(), dk[0])
                                  : ((k % 2 == 1) ? dk[k] : ddiv_neg(dk[k]));
                tm2d_const(&gk[k], ddiv_hull_with_val(v, (k == 0) ? 1.0 : 0.0), P);
            }
            t2d5_compose_1d(tt, gk, out, K);
            return 1;
        }
        return 0;
    }
    return 0;
}

static int t2d5_clamped_smoothstep6(const t2d5 *tt, t2d5 *out, int K) {
    int P = tt->P;
    ddiv rng = tm2d_range(&tt->c[0]);
    double lo = ddiv_lo_d(rng), hi = ddiv_hi_d(rng);
    if (hi <= 0.0) { t2d5_zero(out, K, P); return 1; }
    if (lo >= 1.0) { t2d5_const_ddiv(out, ddiv_one(), K, P); return 1; }
    if (lo >= 0.0 && hi <= 1.0) { t2d5_smoothstep6(tt, out, K); return 1; }
    if (lo < 0.0 && hi > 0.0) {
        double neg_lo = ddiv_up_add(0.0, -lo);
        if (neg_lo < hi && neg_lo <= 1e-9 && hi <= 1.0) {
            /* S_6 is globally C^{5,1}: S_6^{(0..5)}(0) == 0, so overhang radius applies through K=5! */
            t2d5_smoothstep6(tt, out, K);
            ddiv dk[6];
            ddiv_s6_derivs_on_0_hi_k5(neg_lo, dk);
            tm2d ek[T2D5_MAX_K + 1];
            for (int k = 0; k <= K; k++) {
                double eb = ddiv_up_mul(2.0, ddiv_abs_ub(dk[k]));
                tm2d_const(&ek[k], ddiv_make(0.0, 0.0, eb), P);
            }
            t2d5 err_j;
            t2d5_compose_1d(tt, ek, &err_j, K);
            t2d5_add(out, &err_j, out, K);
            return 1;
        }
        if (hi <= 0.01 && (hi - lo) <= 0.02) {
            ddiv dk[6];
            ddiv_s6_derivs_on_0_hi_k5(hi, dk);
            tm2d gk[T2D5_MAX_K + 1];
            for (int k = 0; k <= K; k++) tm2d_const(&gk[k], ddiv_hull_with_val(dk[k], 0.0), P);
            t2d5_compose_1d(tt, gk, out, K);
            return 1;
        }
        return 0;
    }
    if (lo < 1.0 && hi > 1.0) {
        double s_hi = ddiv_up_add(1.0, -lo);
        double over = ddiv_up_add(hi, -1.0);
        if (over < s_hi && over <= 1e-9 && lo >= 0.0) {
            t2d5_smoothstep6(tt, out, K);
            ddiv dk[6];
            ddiv_s6_derivs_on_0_hi_k5(over, dk);
            tm2d ek[T2D5_MAX_K + 1];
            for (int k = 0; k <= K; k++) {
                double eb = ddiv_up_mul(2.0, ddiv_abs_ub(dk[k]));
                tm2d_const(&ek[k], ddiv_make(0.0, 0.0, eb), P);
            }
            t2d5 err_j;
            t2d5_compose_1d(tt, ek, &err_j, K);
            t2d5_add(out, &err_j, out, K);
            return 1;
        }
        if (s_hi <= 0.01 && (hi - lo) <= 0.02) {
            ddiv dk[6];
            ddiv_s6_derivs_on_0_hi_k5(s_hi, dk);
            tm2d gk[T2D5_MAX_K + 1];
            for (int k = 0; k <= K; k++) {
                ddiv v = (k == 0) ? ddiv_sub(ddiv_one(), dk[0])
                                  : ((k % 2 == 1) ? dk[k] : ddiv_neg(dk[k]));
                tm2d_const(&gk[k], ddiv_hull_with_val(v, (k == 0) ? 1.0 : 0.0), P);
            }
            t2d5_compose_1d(tt, gk, out, K);
            return 1;
        }
        return 0;
    }
    return 0;
}

static void eval_cheb2d_shifted_t2d5(int n_terms, const int *idx_i, const int *idx_j,
                                     const ddiv *coeffs, int mi, int mj,
                                     const tm2d *su, const tm2d *sv,
                                     ddiv inv_ur, ddiv inv_vr, int K, t2d5 *out) {
    int P = su->P;
    t2d5_zero(out, K, P);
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
            ddiv sc = ddiv_mul(pu[a], pv[b]);
            tm2d_scale(&acc, sc, &out->c[t2d5_idx(a, b)]);
        }
    }

    free(U); free(V); free(S); free(max_q_i); free(B);
    free(du_pw); free(dv_pw); free(mon); free(Du_pw); free(Dv_pw); free(bin);
}

static void eval_bulk_rect_t2d5(const face_ring_iv_t *cfg, const tm2d *u, const tm2d *v,
                                int K, t2d5 *out) {
    if (cfg->n_bulk == 0) { t2d5_zero(out, K, u->P); return; }
    ddiv inv_ur = ddiv_inv(cfg->u_rad), inv_vr = ddiv_inv(cfg->v_rad);
    tm2d su = *u, sv = *v;
    su.c[0] = ddiv_sub(su.c[0], cfg->u_mid);
    tm2d_scale(&su, inv_ur, &su);
    tm2d_scale(&sv, inv_vr, &sv);
    eval_cheb2d_shifted_t2d5(cfg->n_bulk, cfg->bulk_i, cfg->bulk_j, cfg->coeffs,
                             cfg->max_i, cfg->max_j, &su, &sv, inv_ur, inv_vr, K, out);
}

static void eval_ltps_t2d5_ex(const ltps_iv_t *s, const tm2d *x_in, const tm2d *y_in,
                              const tm2d *scale_xi, const tm2d *r_scale, const tm2d *inv_r_scale,
                              int K, t2d5 *W_out) {
    int P = x_in->P;
    t2d5_zero(W_out, K, P);
    if (s->n_terms == 0) return;

    t2d5 tr, tth;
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
        t2d5_build_polar_jets(&lr, &r_val, &inv_r, &th_v, &ct, &st, K, NULL, &tth, &tr);
    } else {
        t2d5 tx, ty, tx2, ty2, tr2;
        t2d5_var_u(&tx, x_in, K);
        t2d5_var_v(&ty, y_in, K);
        t2d5_mul(&tx, &tx, &tx2, K);
        t2d5_mul(&ty, &ty, &ty2, K);
        t2d5_add(&tx2, &ty2, &tr2, K);
        t2d5_sqrt(&tr2, &tr, K);
        t2d5_atan2(&ty, &tx, &tth, K);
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

    tm2d *cm_c = (tm2d *)malloc((size_t)(s->n_trigs + 1) * sizeof(tm2d));
    tm2d *sm_c = (tm2d *)malloc((size_t)(s->n_trigs + 1) * sizeof(tm2d));
    for (int t = 0; t < s->n_trigs; t++) {
        tm2d mth;
        tm2d_scale(th, iv_ab(s->trig_ma[t], s->trig_mb[t]), &mth);
        tm2d_sincos(&mth, &sm_c[t], &cm_c[t]);
    }
    tm2d one_tm, zero_tm;
    tm2d_const(&one_tm, ddiv_one(), P); tm2d_zero(&zero_tm, P);

    ddiv inv_fact[6];
    inv_fact[0] = ddiv_one();
    for (int k = 1; k <= K; k++) inv_fact[k] = ddiv_div(inv_fact[k - 1], ddiv_from_d((double)k));

    static const double cb_tab[6][6] = {
        {1.0, 0.0, 0.0, 0.0, 0.0, 0.0},
        {1.0, 1.0, 0.0, 0.0, 0.0, 0.0},
        {1.0, 2.0, 1.0, 0.0, 0.0, 0.0},
        {1.0, 3.0, 3.0, 1.0, 0.0, 0.0},
        {1.0, 4.0, 6.0, 4.0, 1.0, 0.0},
        {1.0, 5.0, 10.0, 10.0, 5.0, 1.0}
    };
    t2d5 W_pol, W_harm;
    t2d5_zero(&W_pol, K, P);
    t2d5_zero(&W_harm, K, P);
    int any_nonharm = 0;

    int prev_na = 99999, prev_nb = 99999;
    tm2d rn_drv_cache[T2D5_MAX_K + 1];

    for (int gi = 0; gi < s->n_groups; gi++) {
        const ltps_iv_grp_t *gr = &s->grps[gi];

        tm2d T_sum[T2D5_MAX_K + 1];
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
            ddiv cc[T2D5_MAX_K + 1][IV_LUT_MAX_Q + 1], cs_c[T2D5_MAX_K + 1][IV_LUT_MAX_Q + 1];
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
                    int idx = t2d5_idx(s_deg - b, b);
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

        int p0 = gr->p;
        ddiv rc[T2D5_MAX_K + 1][IV_LUT_MAX_P + 1];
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
        tm2d R_drv[T2D5_MAX_K + 1];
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
                int idx = t2d5_idx(a, b);
                tm2d_add(&W_pol.c[idx], &prod, &sum);
                W_pol.c[idx] = sum;
            }
        }
    }

    if (any_nonharm) {
        t2d5 dr = tr, dth = tth;
        tm2d_zero(&dr.c[0], P);
        tm2d_zero(&dth.c[0], P);
        t2d5_compose_2d(&W_pol, &dr, &dth, K, W_out);
        t2d5_add(W_out, &W_harm, W_out, K);
    } else {
        *W_out = W_harm;
    }

    free(cm_c); free(sm_c);
}

static int eval_corner_so3_t2d5_ex(const corner_so3_iv_t *cs,
                                   const tm2d *u, const tm2d *v,
                                   const polar_hint_t *hint, int K,
                                   t2d5 *h_out) {
    int P = u->P;
    tm2d du, dv, p1, p2, tx, ty;
    if (hint) {
        tm2d_mul(hint->r_tm, hint->ct, &du);
        tm2d_mul(hint->r_tm, hint->st, &dv);
        tm2d_scale(hint->ct, cs->M[0][0], &p1); tm2d_scale(hint->st, cs->M[0][1], &p2); tm2d_add(&p1, &p2, &tx);
        tm2d_scale(hint->ct, cs->M[1][0], &p1); tm2d_scale(hint->st, cs->M[1][1], &p2); tm2d_add(&p1, &p2, &ty);
    } else {
        du = *u; dv = *v;
        du.c[0] = ddiv_sub(du.c[0], cs->u0);
        dv.c[0] = ddiv_sub(dv.c[0], cs->v0);
        tm2d_scale(&du, cs->M[0][0], &p1); tm2d_scale(&dv, cs->M[0][1], &p2); tm2d_add(&p1, &p2, &tx);
        tm2d_scale(&du, cs->M[1][0], &p1); tm2d_scale(&dv, cs->M[1][1], &p2); tm2d_add(&p1, &p2, &ty);
    }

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
            double v_c = ddiv_abs_ub(step.c[i]);
            if (v_c > max_c) max_c = v_c;
        }
        if (max_c < 1e-26) break;
    }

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
                s_cert.rem = req;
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
        t2d5_zero(h_out, 0, P);
        tm2d lin, tmp;
        tm2d_scale(&du, cs->gu, &p1); tm2d_scale(&dv, cs->gv, &p2); tm2d_add(&p1, &p2, &lin);
        lin.c[0] = ddiv_add(lin.c[0], cs->h0);
        tm2d_scale(&s_phys, cs->inv_c0, &tmp);
        tm2d_add(&lin, &tmp, &h_out->c[0]);
        return 1;
    }

    tm2d ax_sc, ay_sc, x_cert, y_cert;
    tm2d_scale(&s_cert, cs->ax, &ax_sc); tm2d_sub(&tx, &ax_sc, &x_cert);
    tm2d_scale(&s_cert, cs->ay, &ay_sc); tm2d_sub(&ty, &ay_sc, &y_cert);
    t2d5 W;
    if (hint) eval_ltps_t2d5_ex(cs->w_sec, &x_cert, &y_cert, hint->xi_tm, hint->r_tm, hint->inv_r, K, &W);
    else      eval_ltps_t2d5_ex(cs->w_sec, &x_cert, &y_cert, NULL, NULL, NULL, K, &W);

    tm2d D, inv_D;
    tm2d_scale(&W.c[1], cs->ax, &p1); tm2d_scale(&W.c[2], cs->ay, &p2); tm2d_add(&p1, &p2, &D);
    D.c[0] = ddiv_add(D.c[0], ddiv_one());
    if (!tm2d_nonzero(&D)) return 0;
    tm2d_inv(&D, &inv_D);

    t2d5 ds, dtx, dty;
    t2d5_zero(&ds, K, P);
    t2d5_zero(&dtx, K, P); tm2d_const(&dtx.c[1], cs->M[0][0], P); tm2d_const(&dtx.c[2], cs->M[0][1], P);
    t2d5_zero(&dty, K, P); tm2d_const(&dty.c[1], cs->M[1][0], P); tm2d_const(&dty.c[2], cs->M[1][1], P);

    {
        tm2d nu, nv;
        tm2d_scale(&W.c[1], cs->M[0][0], &p1); tm2d_scale(&W.c[2], cs->M[1][0], &p2); tm2d_add(&p1, &p2, &nu);
        tm2d_scale(&W.c[1], cs->M[0][1], &p1); tm2d_scale(&W.c[2], cs->M[1][1], &p2); tm2d_add(&p1, &p2, &nv);
        tm2d_mul(&nu, &inv_D, &ds.c[1]);
        tm2d_mul(&nv, &inv_D, &ds.c[2]);
    }
    for (int k = 2; k <= K; k++) {
        t2d5 dx, dy, dxp[T2D5_MAX_K + 1], dyp[T2D5_MAX_K + 1];
        t2d5 t1, t2;
        t2d5_scale(&ds, ddiv_neg(cs->ax), &t1, k - 1);
        t2d5_add(&dtx, &t1, &dx, k - 1);
        t2d5_scale(&ds, ddiv_neg(cs->ay), &t2, k - 1);
        t2d5_add(&dty, &t2, &dy, k - 1);
        dx.K = k; dy.K = k;
        for (int b = 0; b <= k; b++) {
            tm2d_zero(&dx.c[t2d5_idx(k - b, b)], P);
            tm2d_zero(&dy.c[t2d5_idx(k - b, b)], P);
        }
        t2d5_const_ddiv(&dxp[0], ddiv_one(), k, P);
        t2d5_const_ddiv(&dyp[0], ddiv_one(), k, P);
        for (int m = 1; m <= k; m++) {
            t2d5_mul(&dxp[m - 1], &dx, &dxp[m], k);
            t2d5_mul(&dyp[m - 1], &dy, &dyp[m], k);
        }
        tm2d rhs_k[T2D5_MAX_K + 1];
        for (int b = 0; b <= k; b++) tm2d_zero(&rhs_k[b], P);
        for (int s = 2; s <= k; s++) {
            for (int bb = 0; bb <= s; bb++) {
                int aa = s - bb;
                const tm2d *wc = &W.c[t2d5_idx(aa, bb)];
                if (bb == 0) {
                    for (int b = 0; b <= k; b++) {
                        tm2d term, sum;
                        tm2d_mul(wc, &dxp[aa].c[t2d5_idx(k - b, b)], &term);
                        tm2d_add(&rhs_k[b], &term, &sum);
                        rhs_k[b] = sum;
                    }
                } else if (aa == 0) {
                    for (int b = 0; b <= k; b++) {
                        tm2d term, sum;
                        tm2d_mul(wc, &dyp[bb].c[t2d5_idx(k - b, b)], &term);
                        tm2d_add(&rhs_k[b], &term, &sum);
                        rhs_k[b] = sum;
                    }
                } else {
                    tm2d degk[T2D5_MAX_K + 1];
                    for (int b = 0; b <= k; b++) tm2d_zero(&degk[b], P);
                    for (int s1 = aa; s1 <= k - bb; s1++) {
                        int s2 = k - s1;
                        for (int b1 = 0; b1 <= s1; b1++) {
                            const tm2d *ca = &dxp[aa].c[t2d5_idx(s1 - b1, b1)];
                            for (int b2 = 0; b2 <= s2; b2++) {
                                tm2d prod, sum;
                                tm2d_mul(ca, &dyp[bb].c[t2d5_idx(s2 - b2, b2)], &prod);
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
            tm2d_mul(&rhs_k[b], &inv_D, &ds.c[t2d5_idx(k - b, b)]);
        }
    }

    t2d5_scale(&ds, cs->inv_c0, h_out, K);
    tm2d lin, sc_s;
    tm2d_scale(&du, cs->gu, &p1); tm2d_scale(&dv, cs->gv, &p2); tm2d_add(&p1, &p2, &lin);
    lin.c[0] = ddiv_add(lin.c[0], cs->h0);
    tm2d_scale(&s_phys, cs->inv_c0, &sc_s);
    tm2d_add(&lin, &sc_s, &h_out->c[0]);
    h_out->c[1].c[0] = ddiv_add(h_out->c[1].c[0], cs->gu);
    h_out->c[2].c[0] = ddiv_add(h_out->c[2].c[0], cs->gv);
    return 1;
}

static double jet5_frob_norm_ub(const t2d5 *h, int k) {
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
    if (k == 4) {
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
    /* k == 5: c[15..20] = (1/((5-b)!b!)) d_u^{5-b} d_v^b h */
    static const double f5[6] = {120.0, 24.0, 12.0, 12.0, 24.0, 120.0};
    static const double c5[6] = {1.0, 5.0, 10.0, 10.0, 5.0, 1.0};
    double s = 0.0;
    for (int b = 0; b <= 5; b++) {
        double v = ddiv_up_mul(f5[b], tm2d_abs_ub(&h->c[15 + b]));
        s = ddiv_up_add(s, ddiv_up_mul(c5[b], ddiv_up_mul(v, v)));
    }
    return (s > 0.0) ? ddiv_hi_d(ddiv_sqrt(ddiv_from_d(s))) : 0.0;
}

/* Unified K <= 5 face evaluator:
 *   - h0_out receives exact S_5 surrogate jet h_f(u, v) of order K <= 5.
 *   - When hsm_out != NULL && dh_out != NULL: also evaluates exact S_6 smooth-frame jet
 *     h_sm(u, v) and cancellation-preserving difference dh = h_0 - h_sm of order K <= 5! */
static int eval_h_face_s5_s6_diff_k5(const g20a2a_ctx_t *ctx, int face_id,
                                     const tm2d *u, const tm2d *v,
                                     const polar_hint_t *hint, int K,
                                     t2d5 *h0_out, t2d5 *hsm_out, t2d5 *dh_out) {
    const face_ring_iv_t *cfg = &ctx->fspec[face_id];
    const corner_so3_iv_t *cs = (face_id == 0) ? ctx->f1_c : ctx->f2_c;
    double mir_sgn = (face_id == 0) ? 1.0 : -1.0;
    int P = u->P;
    int want_s6 = (hsm_out != NULL && dh_out != NULL);

    t2d5 tu, tv;
    t2d5_var_u(&tu, u, K);
    t2d5_var_v(&tv, v, K);

    int active_corner = -1;
    int regime = 0;
    t2d5 tr_act, txi_act, tth_act, tdx_act, tdy_act;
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
            t2d5_build_polar_jets(hint->xi_tm, hint->r_tm, hint->inv_r,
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
        t2d5 dx2t, dy2t, r2t;
        t2d5_mul(&tdx_act, &tdx_act, &dx2t, K);
        t2d5_mul(&tdy_act, &tdy_act, &dy2t, K);
        t2d5_add(&dx2t, &dy2t, &r2t, K);
        if (!t2d5_sqrt(&r2t, &tr_act, K)) return 0;
        if (!t2d5_log(&tr_act, &txi_act, K)) return 0;
    }

    t2d5_zero(h0_out, K, P);
    if (want_s6) {
        t2d5_zero(hsm_out, K, P);
        t2d5_zero(dh_out, K, P);
    }

    t2d5 chi_s5, chi_s6, chi_diff;
    if (regime == 0) {
        t2d5_const_ddiv(&chi_s5, ddiv_one(), K, P);
        if (want_s6) {
            t2d5_const_ddiv(&chi_s6, ddiv_one(), K, P);
            t2d5_zero(&chi_diff, K, P);
        }
    } else if (regime == 1) {
        t2d5 tt = txi_act;
        tt.c[0].c[0] = ddiv_sub(tt.c[0].c[0], cfg->bulk_a);
        t2d5_scale(&tt, cfg->inv_2delta, &tt, K);
        if (!t2d5_clamped_smoothstep5(&tt, &chi_s5, K)) return 0;
        if (want_s6) {
            if (!t2d5_clamped_smoothstep6(&tt, &chi_s6, K)) return 0;
            t2d5_sub(&chi_s5, &chi_s6, &chi_diff, K);
        }
    }

    if (regime == 2) {
        t2d5 s_act;
        if (!eval_corner_so3_t2d5_ex(&cs[active_corner], u, v, has_polar_act ? hint : NULL, K, &s_act)) return 0;
        *h0_out = s_act;
        if (want_s6) *hsm_out = s_act;
    } else {
        t2d5 s_other;
        t2d5_zero(&s_other, K, P);
        tm2d neg_v;
        tm2d_neg(v, &neg_v);
        for (int c = 0; c < 3; c++) {
            t2d5 sc;
            const polar_hint_t *ch = (has_polar_act && c == active_corner) ? hint : NULL;
            if (!eval_corner_so3_t2d5_ex(&cs[c], u, v, ch, K, &sc)) return 0;
            if (regime == 1 && c == active_corner) {
                t2d5_add(h0_out, &sc, h0_out, K);
                if (want_s6) t2d5_add(hsm_out, &sc, hsm_out, K);
            } else {
                t2d5_add(&s_other, &sc, &s_other, K);
            }

            if (c >= 1) {
                t2d5 sm;
                if (!eval_corner_so3_t2d5_ex(&cs[c], u, &neg_v, NULL, K, &sm)) return 0;
                for (int s = 0; s <= K; s++) {
                    for (int b = 0; b <= s; b++) {
                        int idx = t2d5_idx(s - b, b);
                        double sgn = (b % 2 == 1) ? -mir_sgn : mir_sgn;
                        tm2d_axpy(&s_other.c[idx], &sm.c[idx], ddiv_from_d(sgn));
                    }
                }
            }
        }
        t2d5 pb, bdiff;
        eval_bulk_rect_t2d5(cfg, u, v, K, &pb);
        t2d5_add(&s_other, &pb, &bdiff, K);
        if (regime == 0) {
            t2d5_add(h0_out, &bdiff, h0_out, K);
            if (want_s6) t2d5_add(hsm_out, &bdiff, hsm_out, K);
        } else {
            t2d5 p5;
            t2d5_mul(&chi_s5, &bdiff, &p5, K);
            t2d5_add(h0_out, &p5, h0_out, K);
            if (want_s6) {
                t2d5 p6, pd;
                t2d5_mul(&chi_s6, &bdiff, &p6, K);
                t2d5_mul(&chi_diff, &bdiff, &pd, K);
                t2d5_add(hsm_out, &p6, hsm_out, K);
                t2d5_add(dh_out, &pd, dh_out, K);
            }
        }
    }

    if (active_corner >= 0) {
        int c = active_corner;
        int M = cfg->n_rings;
        int act_k[4], act_tr[4], n_act = 0;
        t2d5 act_phi5[4], act_phi6[4], act_phid[4];
        for (int k = 0; k < M; k++) {
            ddiv alo, ahi, blo, bhi;
            iv_ring_bounds(cfg, k, &alo, &ahi, &blo, &bhi);
            if (xi_hi_act <= ddiv_lo_d(alo) || xi_lo_act >= ddiv_hi_d(bhi)) continue;
            t2d5 p5, p6, pd;
            int has_up = (xi_lo_act < ddiv_hi_d(ahi));
            int has_dn = (xi_hi_act > ddiv_lo_d(blo));
            if (has_up && has_dn) return 0;
            if (has_up) {
                t2d5 tt = txi_act;
                tt.c[0].c[0] = ddiv_sub(tt.c[0].c[0], alo);
                t2d5_scale(&tt, cfg->inv_2delta, &tt, K);
                if (!t2d5_clamped_smoothstep5(&tt, &p5, K)) return 0;
                if (want_s6) {
                    if (!t2d5_clamped_smoothstep6(&tt, &p6, K)) return 0;
                    t2d5_sub(&p5, &p6, &pd, K);
                }
            } else if (has_dn) {
                t2d5 tt = txi_act, s5, s6;
                tt.c[0].c[0] = ddiv_sub(tt.c[0].c[0], blo);
                t2d5_scale(&tt, cfg->inv_2delta, &tt, K);
                if (!t2d5_clamped_smoothstep5(&tt, &s5, K)) return 0;
                t2d5_scale(&s5, ddiv_from_d(-1.0), &p5, K);
                p5.c[0].c[0] = ddiv_add(p5.c[0].c[0], ddiv_one());
                if (want_s6) {
                    if (!t2d5_clamped_smoothstep6(&tt, &s6, K)) return 0;
                    t2d5_scale(&s6, ddiv_from_d(-1.0), &p6, K);
                    p6.c[0].c[0] = ddiv_add(p6.c[0].c[0], ddiv_one());
                    t2d5_sub(&s6, &s5, &pd, K);
                }
            } else {
                t2d5_const_ddiv(&p5, ddiv_one(), K, P);
                if (want_s6) {
                    t2d5_const_ddiv(&p6, ddiv_one(), K, P);
                    t2d5_zero(&pd, K, P);
                }
            }
            act_k[n_act] = k;
            act_tr[n_act] = (has_up || has_dn) ? 1 : 0;
            act_phi5[n_act] = p5;
            if (want_s6) {
                act_phi6[n_act] = p6;
                act_phid[n_act] = pd;
            }
            n_act++;
        }
        if (n_act > 0) {
            t2d5 hat_th, odd_pref;
            int has_odd = 0;
            if (c == 0 && face_id == 0) {
                t2d5 cth, tmp;
                if (has_polar_act) {
                    tm2d gkc[T2D5_MAX_K + 1];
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
                    t2d5_compose_1d(&tth_act, gkc, &cth, K);
                } else {
                    t2d5 inv_r;
                    if (!t2d5_inv(&tr_act, &inv_r, K)) return 0;
                    t2d5_mul(&tdx_act, &inv_r, &cth, K);
                }
                ddiv sc = ddiv_div(ddiv_from_d(2.0), ddiv_sub(ddiv_one(), cfg->c0_param));
                tmp = cth; tmp.c[0].c[0] = ddiv_sub(tmp.c[0].c[0], cfg->c0_param);
                t2d5_scale(&tmp, sc, &hat_th, K);
                hat_th.c[0].c[0] = ddiv_sub(hat_th.c[0].c[0], ddiv_one());
            } else if (c == 0 && face_id == 1) {
                t2d5 sth, sth2;
                if (has_polar_act) {
                    tm2d gks[T2D5_MAX_K + 1];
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
                    t2d5_compose_1d(&tth_act, gks, &sth, K);
                } else {
                    t2d5 inv_r;
                    if (!t2d5_inv(&tr_act, &inv_r, K)) return 0;
                    t2d5_mul(&tdy_act, &inv_r, &sth, K);
                }
                t2d5_scale(&sth, ddiv_inv(cfg->c0_param), &odd_pref, K);
                t2d5_mul(&odd_pref, &odd_pref, &sth2, K);
                t2d5_scale(&sth2, ddiv_from_d(2.0), &hat_th, K);
                hat_th.c[0].c[0] = ddiv_sub(hat_th.c[0].c[0], ddiv_one());
                has_odd = 1;
            } else {
                t2d5 th;
                if (has_polar_act) {
                    tm2d p1, p2, xl_h, yl_h;
                    tm2d_scale(hint->ct, cfg->rot_c[c], &p1);
                    tm2d_scale(hint->st, cfg->rot_s[c], &p2);
                    tm2d_sub(&p1, &p2, &xl_h);
                    tm2d_scale(hint->ct, cfg->rot_s[c], &p1);
                    tm2d_scale(hint->st, cfg->rot_c[c], &p2);
                    tm2d_add(&p1, &p2, &yl_h);
                    ddiv xl_r = tm2d_range(&xl_h), yl_r = tm2d_range(&yl_h);
                    if (!(ddiv_lo_d(xl_r) > 0.0 || ddiv_lo_d(yl_r) > 0.0 || ddiv_hi_d(yl_r) < 0.0)) return 0;
                    th = tth_act;
                    tm2d_atan2(&yl_h, &xl_h, &th.c[0]);
                } else {
                    t2d5 p1, p2, xl, yl;
                    t2d5_scale(&tdx_act, cfg->rot_c[c], &p1, K);
                    t2d5_scale(&tdy_act, cfg->rot_s[c], &p2, K);
                    t2d5_sub(&p1, &p2, &xl, K);
                    t2d5_scale(&tdx_act, cfg->rot_s[c], &p1, K);
                    t2d5_scale(&tdy_act, cfg->rot_c[c], &p2, K);
                    t2d5_add(&p1, &p2, &yl, K);
                    if (!t2d5_atan2(&yl, &xl, &th, K)) return 0;
                }
                t2d5_scale(&th, ddiv_inv(cfg->th_half[c]), &hat_th, K);
            }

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
                t2d5 r_hat, r_pow_t, W_unbl;
                t2d5_scale(&tr_act, ddiv_inv(r_mid), &r_hat, K);
                t2d5_const_ddiv(&r_pow_t, ddiv_one(), K, P);
                for (int pw = 0; pw < cfg->r_pow; pw++) {
                    t2d5 tmp; t2d5_mul(&r_pow_t, &r_hat, &tmp, K); r_pow_t = tmp;
                }
                W_unbl = r_pow_t;
                if (has_odd) {
                    t2d5 tmp; t2d5_mul(&W_unbl, &odd_pref, &tmp, K); W_unbl = tmp;
                }
                t2d5_scale(&W_unbl, r_sc, &W_unbl, K);

                t2d5 hat_xi = txi_act;
                hat_xi.c[0].c[0] = ddiv_sub(hat_xi.c[0].c[0], xi_mid);
                t2d5_scale(&hat_xi, ddiv_inv(xi_half), &hat_xi, K);

                int max_a = 0, max_b_k = 0;
                for (int m = 0; m < cnt; m++) {
                    if (cfg->ring_a[off + m] > max_a) max_a = cfg->ring_a[off + m];
                    if (cfg->ring_b[off + m] > max_b_k) max_b_k = cfg->ring_b[off + m];
                }
                int col_base = cfg->n_bulk + off;
                t2d5 P_loc, d_hxi = hat_xi, d_hth = hat_th, psum;
                tm2d_zero(&d_hxi.c[0], P); tm2d_zero(&d_hth.c[0], P);
                eval_cheb2d_shifted_t2d5(cnt, cfg->ring_a + off, cfg->ring_b + off, cfg->coeffs + col_base,
                                         max_a, max_b_k, &hat_xi.c[0], &hat_th.c[0],
                                         ddiv_one(), ddiv_one(), K, &P_loc);
                t2d5_compose_2d(&P_loc, &d_hxi, &d_hth, K, &psum);

                t2d5 w_unbl, c5;
                t2d5_mul(&W_unbl, &psum, &w_unbl, K);
                t2d5_mul(&act_phi5[ai], &w_unbl, &c5, K);
                t2d5_add(h0_out, &c5, h0_out, K);
                if (want_s6) {
                    t2d5 c6;
                    t2d5_mul(&act_phi6[ai], &w_unbl, &c6, K);
                    t2d5_add(hsm_out, &c6, hsm_out, K);
                    if (act_tr[ai]) {
                        t2d5 cd;
                        t2d5_mul(&act_phid[ai], &w_unbl, &cd, K);
                        t2d5_add(dh_out, &cd, dh_out, K);
                    }
                }
            }
        }
    }
    return 1;
}

static inline int eval_h_face_t2d5(const g20a2a_ctx_t *ctx, int face_id,
                                   const tm2d *u, const tm2d *v, int K,
                                   t2d5 *h_out) {
    return eval_h_face_s5_s6_diff_k5(ctx, face_id, u, v, NULL, K, h_out, NULL, NULL);
}

/* ============================================================================
 * 6A. K = 5 Smoothstep5/6 & C^4 Physical (u, v) Ring/Bulk Knot Continuity Test
 * ============================================================================ */

static void ref_s5_s6_derivs_k5_at_point(double tv, ddiv ref_s5[6], ddiv ref_s6[6]) {
    ref_s6_derivs_at_point(tv, ref_s6);
    ddiv x = ddiv_from_d(tv);
    ddiv p5_6 = ddiv_add(ddiv_from_d(2772.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-41580.0),
                ddiv_mul(x, ddiv_add(ddiv_from_d(194040.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-388080.0),
                ddiv_mul(x, ddiv_add(ddiv_from_d(349272.0), ddiv_mul_d(x, -116424.0))))))))));
    ref_s6[5] = ddiv_mul(x, p5_6);

    ddiv x2 = ddiv_mul(x, x), x3 = ddiv_mul(x2, x), x4 = ddiv_mul(x2, x2), x5 = ddiv_mul(x4, x);
    ddiv omt = ddiv_sub(ddiv_one(), x), omt2 = ddiv_mul(omt, omt), omt3 = ddiv_mul(omt2, omt), omt4 = ddiv_mul(omt2, omt2);
    ddiv om2t = ddiv_sub(ddiv_one(), ddiv_ldexp(x, 1));
    ref_s5[0] = ddiv_mul(x5, ddiv_add(ddiv_from_d(126.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-420.0),
                ddiv_mul(x, ddiv_add(ddiv_from_d(540.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-315.0), ddiv_mul_d(x, 70.0)))))))));
    ref_s5[1] = ddiv_mul_d(ddiv_mul(x4, omt4), 630.0);
    ref_s5[2] = ddiv_mul_d(ddiv_mul(ddiv_mul(x3, omt3), om2t), 1260.0);
    ref_s5[3] = ddiv_mul(x2, ddiv_add(ddiv_from_d(1260.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-8400.0),
                ddiv_mul(x, ddiv_add(ddiv_from_d(18900.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-17640.0), ddiv_mul_d(x, 5880.0)))))))));
    ref_s5[4] = ddiv_mul(x, ddiv_add(ddiv_from_d(630.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-6300.0),
                ddiv_mul(x, ddiv_add(ddiv_from_d(18900.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-22050.0), ddiv_mul_d(x, 8820.0)))))))));
    ref_s5[5] = ddiv_add(ddiv_from_d(126.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-2520.0),
                ddiv_mul(x, ddiv_add(ddiv_from_d(11340.0), ddiv_mul(x, ddiv_add(ddiv_from_d(-17640.0), ddiv_mul_d(x, 8820.0))))))));
}

static int eval_pt_k5_jets_ddiv(const g20a2a_ctx_t *ctx, int fid, ddiv uu, ddiv vv,
                                t2d5 *h0, t2d5 *hsm, t2d5 *dh) {
    tm2d utm, vtm;
    tm2d_const(&utm, uu, 2);
    tm2d_const(&vtm, vv, 2);
    return eval_h_face_s5_s6_diff_k5(ctx, fid, &utm, &vtm, NULL, 5, h0, hsm, dh);
}

int s20v4_c4_knot_continuity_selftest(const void *p) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    static const double pts[7] = {0.05, 0.25, 0.30, 0.50, 0.70, 0.75, 0.95};
    static const int pure_u_idx[6] = {0, 1, 3, 6, 10, 15};

    /* 1. Verify K=5 jets of S_5 and S_6 at 7 interior points, straddle boxes, and clamped branches */
    for (int ip = 0; ip < 7; ip++) {
        ddiv ref5[6], ref6[6];
        ref_s5_s6_derivs_k5_at_point(pts[ip], ref5, ref6);
        tm2d u_pt;
        tm2d_const(&u_pt, ddiv_from_d(pts[ip]), 2);
        t2d5 tt_pt, out5, out6;
        t2d5_var_u(&tt_pt, &u_pt, 5);
        if (!t2d5_clamped_smoothstep5(&tt_pt, &out5, 5)) return -10 - ip;
        if (!t2d5_clamped_smoothstep6(&tt_pt, &out6, 5)) return -20 - ip;
        for (int k = 0; k <= 5; k++) {
            ddiv r5 = tm2d_range(&out5.c[pure_u_idx[k]]);
            ddiv r6 = tm2d_range(&out6.c[pure_u_idx[k]]);
            ddiv d5 = ddiv_sub(r5, ref5[k]);
            ddiv d6 = ddiv_sub(r6, ref6[k]);
            if (!(ddiv_lo_d(d5) <= 0.0 && ddiv_hi_d(d5) >= 0.0)) return -100 - 10 * ip - k;
            if (!(ddiv_lo_d(d6) <= 0.0 && ddiv_hi_d(d6) >= 0.0)) return -200 - 10 * ip - k;
            if ((ddiv_hi_d(r5) - ddiv_lo_d(r5)) > 1e-13 * (1.0 + fabs(ref5[k].hi))) return -300 - 10 * ip - k;
            if ((ddiv_hi_d(r6) - ddiv_lo_d(r6)) > 1e-13 * (1.0 + fabs(ref6[k].hi))) return -400 - 10 * ip - k;
        }
    }
    for (int side = 0; side < 2; side++) {
        double ctr = (side == 0) ? 0.0 : 1.0;
        double probe_in = (side == 0) ? 0.004 : 0.996;
        tm2d u_st;
        tm2d_var_xi(&u_st, ddiv_from_d(ctr), ddiv_from_d(0.005), 2);
        t2d5 tt_st, out5, out6;
        t2d5_var_u(&tt_st, &u_st, 5);
        if (!t2d5_clamped_smoothstep5(&tt_st, &out5, 5)) return -500 - side;
        if (!t2d5_clamped_smoothstep6(&tt_st, &out6, 5)) return -510 - side;
        ddiv ref5[6], ref6[6];
        ref_s5_s6_derivs_k5_at_point(probe_in, ref5, ref6);
        for (int k = 0; k <= 5; k++) {
            ddiv r5 = tm2d_range(&out5.c[pure_u_idx[k]]);
            ddiv r6 = tm2d_range(&out6.c[pure_u_idx[k]]);
            double out_val = (k == 0 && side == 1) ? 1.0 : 0.0;
            if (!(ddiv_lo_d(r5) <= ref5[k].hi && ref5[k].hi <= ddiv_hi_d(r5))) return -520 - 10 * side - k;
            if (!(ddiv_lo_d(r5) <= out_val && out_val <= ddiv_hi_d(r5))) return -540 - 10 * side - k;
            if (!(ddiv_lo_d(r6) <= ref6[k].hi && ref6[k].hi <= ddiv_hi_d(r6))) return -560 - 10 * side - k;
            if (!(ddiv_lo_d(r6) <= out_val && out_val <= ddiv_hi_d(r6))) return -580 - 10 * side - k;
        }
    }

    /* 2. Verify C^0..C^4 physical (u, v) continuity (all 15 partial derivatives of order <= 4!)
     *    of h_0, h_sm, and delta_h = h_0 - h_sm across ALL 14 ring/bulk ramp knots on ALL 6 corners,
     *    using 106-bit ddiv probe separation dxi = +-1e-14 and exact Lipschitz bound from K=5 jet! */
    static const double jet_fact[15] = {
        1.0,
        1.0, 1.0,
        2.0, 1.0, 2.0,
        6.0, 2.0, 2.0, 6.0,
        24.0, 6.0, 4.0, 6.0, 24.0
    };
    static const int jet_ord[15] = {
        0,
        1, 1,
        2, 2, 2,
        3, 3, 3, 3,
        4, 4, 4, 4, 4
    };

    for (int fid = 0; fid < 2; fid++) {
        const face_ring_iv_t *cfg = &ctx->fspec[fid];
        const corner_so3_iv_t *cs = (fid == 0) ? ctx->f1_c : ctx->f2_c;

        ddiv xi_pts[64];
        int n_pts = 0;
        for (int k = 0; k < cfg->n_rings && n_pts + 4 <= 60; k++) {
            ddiv alo, ahi, blo, bhi;
            iv_ring_bounds(cfg, k, &alo, &ahi, &blo, &bhi);
            xi_pts[n_pts++] = alo;
            xi_pts[n_pts++] = ahi;
            xi_pts[n_pts++] = blo;
            xi_pts[n_pts++] = bhi;
        }
        xi_pts[n_pts++] = cfg->bulk_a;
        xi_pts[n_pts++] = cfg->xiM;

        for (int cidx = 0; cidx < 3; cidx++) {
            ddiv dir_u, dir_v;
            if (cidx == 0) {
                double du_d = (fid == 0) ? 1.0 : -1.0;
                double dv_d = 0.25;
                ddiv nrm = ddiv_sqrt(ddiv_add(ddiv_mul_d(ddiv_from_d(du_d), du_d), ddiv_mul_d(ddiv_from_d(dv_d), dv_d)));
                dir_u = ddiv_div(ddiv_from_d(du_d), nrm);
                dir_v = ddiv_div(ddiv_from_d(dv_d), nrm);
            } else {
                /* Exact sector bisector (cos(tmid), sin(tmid)) = (rot_c, -rot_s): xl = r > 0, yl = 0! */
                dir_u = cfg->rot_c[cidx];
                dir_v = ddiv_neg(cfg->rot_s[cidx]);
            }

            for (int idx = 0; idx < n_pts; idx++) {
                ddiv xi_star = ddiv_make(xi_pts[idx].hi, xi_pts[idx].lo, 0.0);
                ddiv eps_xi = ddiv_from_d(1.0e-14);
                ddiv rm = ddiv_exp(ddiv_sub(xi_star, eps_xi));
                ddiv rp = ddiv_exp(ddiv_add(xi_star, eps_xi));
                ddiv dr_step = ddiv_sub(rp, rm);
                double step_ub = ddiv_abs_ub(dr_step);

                ddiv um = ddiv_add(cs[cidx].u0, ddiv_mul(rm, dir_u));
                ddiv vm = ddiv_add(cs[cidx].v0, ddiv_mul(rm, dir_v));
                ddiv up = ddiv_add(cs[cidx].u0, ddiv_mul(rp, dir_u));
                ddiv vp = ddiv_add(cs[cidx].v0, ddiv_mul(rp, dir_v));

                t2d5 h0_m, hsm_m, dh_m, h0_p, hsm_p, dh_p;
                if (!eval_pt_k5_jets_ddiv(ctx, fid, um, vm, &h0_m, &hsm_m, &dh_m)) {
                    return -1000 - 200 * fid - 50 * cidx - idx;
                }
                if (!eval_pt_k5_jets_ddiv(ctx, fid, up, vp, &h0_p, &hsm_p, &dh_p)) {
                    return -2000 - 200 * fid - 50 * cidx - idx;
                }

                for (int m = 0; m < 15; m++) {
                    int k_ord = jet_ord[m];
                    double fm = jet_fact[m];
                    /* Lipschitz bound on order-k_ord derivative across [rm, rp] from order-(k_ord+1) Frobenius norm */
                    double lip_dh  = maxd(jet5_frob_norm_ub(&dh_m,  k_ord + 1), jet5_frob_norm_ub(&dh_p,  k_ord + 1));
                    double lip_h0  = maxd(jet5_frob_norm_ub(&h0_m,  k_ord + 1), jet5_frob_norm_ub(&h0_p,  k_ord + 1));
                    double lip_hsm = maxd(jet5_frob_norm_ub(&hsm_m, k_ord + 1), jet5_frob_norm_ub(&hsm_p, k_ord + 1));

                    ddiv d_dh  = ddiv_mul_d(ddiv_sub(tm2d_range(&dh_p.c[m]),  tm2d_range(&dh_m.c[m])),  fm);
                    ddiv d_h0  = ddiv_mul_d(ddiv_sub(tm2d_range(&h0_p.c[m]),  tm2d_range(&h0_m.c[m])),  fm);
                    ddiv d_hsm = ddiv_mul_d(ddiv_sub(tm2d_range(&hsm_p.c[m]), tm2d_range(&hsm_m.c[m])), fm);

                    double tol_dh  = 2.0 * lip_dh  * step_ub + 1e-12;
                    double tol_h0  = 2.0 * lip_h0  * step_ub + 1e-9;
                    double tol_hsm = 2.0 * lip_hsm * step_ub + 1e-9;

                    if (tol_dh > 1e-3 || !(ddiv_lo_d(d_dh) <= tol_dh && ddiv_hi_d(d_dh) >= -tol_dh)) {
                        return -3000 - 500 * fid - 100 * cidx - m;
                    }
                    if (!(ddiv_lo_d(d_h0) <= tol_h0 && ddiv_hi_d(d_h0) >= -tol_h0)) {
                        return -5000 - 500 * fid - 100 * cidx - m;
                    }
                    if (!(ddiv_lo_d(d_hsm) <= tol_hsm && ddiv_hi_d(d_hsm) >= -tol_hsm)) {
                        return -7000 - 500 * fid - 100 * cidx - m;
                    }
                }
            }

            /* Exact K=5 (all 21 Taylor components!) vanishing of delta_h strictly inside r_core and outside r_out */
            ddiv r_in_p  = ddiv_mul_d(ddiv_exp(cfg->xi0), 0.5);
            ddiv r_out_p = ddiv_add(ddiv_exp(cfg->xiM), ddiv_from_d(1.0e-5));
            t2d5 h0_v, hsm_v, dh_v;
            if (!eval_pt_k5_jets_ddiv(ctx, fid, ddiv_add(cs[cidx].u0, ddiv_mul(r_in_p, dir_u)),
                                      ddiv_add(cs[cidx].v0, ddiv_mul(r_in_p, dir_v)), &h0_v, &hsm_v, &dh_v)) {
                return -9000 - 10 * fid - cidx;
            }
            for (int m = 0; m < 21; m++) {
                if (ddiv_abs_ub(tm2d_range(&dh_v.c[m])) > 1e-15) return -9100 - 100 * fid - 30 * cidx - m;
            }
            if (!eval_pt_k5_jets_ddiv(ctx, fid, ddiv_add(cs[cidx].u0, ddiv_mul(r_out_p, dir_u)),
                                      ddiv_add(cs[cidx].v0, ddiv_mul(r_out_p, dir_v)), &h0_v, &hsm_v, &dh_v)) {
                return -9500 - 10 * fid - cidx;
            }
            for (int m = 0; m < 21; m++) {
                if (ddiv_abs_ub(tm2d_range(&dh_v.c[m])) > 1e-15) return -9600 - 100 * fid - 30 * cidx - m;
            }
        }
    }
    return 1;
}

/* ============================================================================
 * 6B. 16-Thread 106-Bit Polar K = 5 Certifier for delta_h = h_0 - h_sm & D^5 h_sm
 *     Outputs 14 doubles:
 *       [0..5]   max |D^k delta_h|_F (unweighted, k = 0..5)
 *       [6..10]  max r^{k-1} |D^k delta_h|_F (k = 1..5; [10] == r4_D5_dh_ub!)
 *       [11]     max r^{2.36} |D^4 h_0|_F
 *       [12]     max r^{2.36} |D^4 h_sm|_F
 *       [13]     max r^{3.36} |D^5 h_sm|_F
 * ============================================================================ */

typedef struct {
    const g20a2a_ctx_t *ctx;
    int face_id, corner_idx, P, n_rad, n_th;
    const double *xi_knots;
    double th_lo, th_hi;
    int tid, n_threads;
    double out[14];
    int n_fail;
} polar_s6_k5_job_t;

static int eval_polar_s6_k5_box(const g20a2a_ctx_t *ctx, int face_id, int corner_idx, int P,
                                double xia_d, double xib_d, double th_lo, double th_hi, int n_th, int depth,
                                double out[14]) {
    const corner_so3_iv_t *cs_arr = (face_id == 0) ? ctx->f1_c : ctx->f2_c;
    const corner_so3_iv_t *cs = &cs_arr[corner_idx];

    ddiv xia = ddiv_from_d(xia_d), xib = ddiv_from_d(xib_d);
    ddiv xi0 = ddiv_ldexp(ddiv_add(xia, xib), -1);
    ddiv hxi = ddiv_ldexp(ddiv_sub(xib, xia), -1);
    tm2d xi_tm, nxi_tm, r_tm, inv_r_tm;
    tm2d_var_xi(&xi_tm, xi0, hxi, P);
    tm2d_exp(&xi_tm, &r_tm);
    tm2d_neg(&xi_tm, &nxi_tm);
    tm2d_exp(&nxi_tm, &inv_r_tm);

    ddiv r_rng = tm2d_range(&r_tm);
    double r_ub = ddiv_hi_d(r_rng);
    double r1 = r_ub;
    double r2 = ddiv_up_mul(r1, r1);
    double r3 = ddiv_up_mul(r2, r1);
    double r4 = ddiv_up_mul(r2, r2);
    double r236 = ddiv_hi_d(ddiv_pow(ddiv_from_d(r_ub), ddiv_from_d(2.36)));
    double r336 = ddiv_up_mul(r236, r1);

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
            t2d5 h0, hsm, dh;
            int ok_both = eval_h_face_s5_s6_diff_k5(ctx, face_id, &u, &v, &hint, 5, &h0, &hsm, &dh);
            if (!ok_both) {
                if (depth < 7 && ab.dep == 0) {
                    double xm = 0.5 * (xia_d + xib_d);
                    return eval_polar_s6_k5_box(ctx, face_id, corner_idx, P, xia_d, xm, th_lo, th_hi, n_th, depth + 1, out)
                        && eval_polar_s6_k5_box(ctx, face_id, corner_idx, P, xm, xib_d, th_lo, th_hi, n_th, depth + 1, out);
                }
                if (ab.dep < 5 && sp + 2 <= 64) {
                    double tm = 0.5 * (ab.t0 + ab.t1);
                    stk[sp++] = (ang_box_t){ ab.t0, tm, ab.dep + 1 };
                    stk[sp++] = (ang_box_t){ tm, ab.t1, ab.dep + 1 };
                    continue;
                }
                return 0;
            }
            double dhk[6];
            for (int k = 0; k <= 5; k++) {
                dhk[k] = jet5_frob_norm_ub(&dh, k);
                out[k] = maxd(out[k], dhk[k]);
            }
            out[6]  = maxd(out[6],  dhk[1]);
            out[7]  = maxd(out[7],  ddiv_up_mul(r1, dhk[2]));
            out[8]  = maxd(out[8],  ddiv_up_mul(r2, dhk[3]));
            out[9]  = maxd(out[9],  ddiv_up_mul(r3, dhk[4]));
            out[10] = maxd(out[10], ddiv_up_mul(r4, dhk[5]));
            out[11] = maxd(out[11], ddiv_up_mul(r236, jet5_frob_norm_ub(&h0,  4)));
            out[12] = maxd(out[12], ddiv_up_mul(r236, jet5_frob_norm_ub(&hsm, 4)));
            out[13] = maxd(out[13], ddiv_up_mul(r336, jet5_frob_norm_ub(&hsm, 5)));
        }
    }
    return 1;
}

static void *polar_s6_k5_worker(void *arg) {
    polar_s6_k5_job_t *j = (polar_s6_k5_job_t *)arg;
    for (int m = 0; m < 14; m++) j->out[m] = 0.0;
    j->n_fail = 0;
    for (int ir = j->tid; ir < j->n_rad; ir += j->n_threads) {
        if (!eval_polar_s6_k5_box(j->ctx, j->face_id, j->corner_idx, j->P,
                                   j->xi_knots[ir], j->xi_knots[ir + 1], j->th_lo, j->th_hi, j->n_th, 0,
                                   j->out)) {
            j->n_fail++;
        }
    }
    return NULL;
}

int s20v4_certify_polar_s6_k5_zone(const void *p, int face_id, int corner_idx, int P,
                                   int n_rad, const double *xi_knots, double th_lo, double th_hi, int n_th,
                                   int n_threads, double *out_14) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    if (n_threads < 1) n_threads = 1;
    if (n_threads > n_rad) n_threads = (n_rad > 0) ? n_rad : 1;
    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 16 * 1024 * 1024);
    pthread_t *ths = (pthread_t *)malloc((size_t)n_threads * sizeof(pthread_t));
    polar_s6_k5_job_t *jobs = (polar_s6_k5_job_t *)malloc((size_t)n_threads * sizeof(polar_s6_k5_job_t));
    for (int t = 0; t < n_threads; t++) {
        jobs[t] = (polar_s6_k5_job_t){ctx, face_id, corner_idx, P, n_rad, n_th, xi_knots, th_lo, th_hi, t, n_threads, {0}, 0};
        pthread_create(&ths[t], &attr, polar_s6_k5_worker, &jobs[t]);
    }
    pthread_attr_destroy(&attr);
    for (int m = 0; m < 14; m++) out_14[m] = 0.0;
    int n_fail = 0;
    for (int t = 0; t < n_threads; t++) {
        pthread_join(ths[t], NULL);
        for (int m = 0; m < 14; m++) out_14[m] = maxd(out_14[m], jobs[t].out[m]);
        n_fail += jobs[t].n_fail;
    }
    free(ths); free(jobs);
    return n_fail;
}

/* ============================================================================
 * 6C. K = 5 -> D^3 r_{int,0} Polar & Coons PDE Residual Certifiers
 *     Outputs 10 doubles:
 *       [0] y3_sq_ub
 *       [1] y4_sq_ub
 *       [2] R_int_j3_rho125_sq  = int R0^8 rho^{+2.5} |D^3 F|_F^2 dA
 *       [3] grad_F_y4_j0_sq     = int R0^2 rho^{-3.5} |DF|_2^2 dA
 *       [4] grad_F_y4_j1_sq     = int R0^4 rho^{-1.5} |D^2 F|_F^2 dA
 *       [5] grad_F_y4_j2_sq     = int R0^6 rho^{+0.5} |D^3 F|_F^2 dA
 *       [6] max_R02_rho2_grad_F = sup R0^2 rho^{+2.0} |DF|_2
 *       [7] max_R0_rho1_grad_F  = sup R0^1 rho^{+1.0} |DF|_2
 *       [8] max_grad_F_unwt     = sup |DF|_2
 *       [9] min_J_lb
 * ============================================================================ */

static int t2d5_eval_pde_k3(const t2d5 *h, ddiv dp, t2d5 *F_out) {
    int P = h->P;
    t2d5 hu, hv, huu, huv, hvv;
    t2d5_zero(&hu, 3, P);
    t2d5_zero(&hv, 3, P);
    t2d5_zero(&huu, 3, P);
    t2d5_zero(&huv, 3, P);
    t2d5_zero(&hvv, 3, P);

    for (int s = 0; s <= 3; s++) {
        for (int b = 0; b <= s; b++) {
            int a = s - b;
            int dst = t2d5_idx(a, b);
            tm2d_scale(&h->c[t2d5_idx(a + 1, b)], ddiv_from_d((double)(a + 1)), &hu.c[dst]);
            tm2d_scale(&h->c[t2d5_idx(a, b + 1)], ddiv_from_d((double)(b + 1)), &hv.c[dst]);
            tm2d_scale(&h->c[t2d5_idx(a + 2, b)], ddiv_from_d((double)((a + 2) * (a + 1))), &huu.c[dst]);
            tm2d_scale(&h->c[t2d5_idx(a + 1, b + 1)], ddiv_from_d((double)((a + 1) * (b + 1))), &huv.c[dst]);
            tm2d_scale(&h->c[t2d5_idx(a, b + 2)], ddiv_from_d((double)((b + 2) * (b + 1))), &hvv.c[dst]);
        }
    }
    t2d5 hu2, hv2, g, op_hv2, op_hu2, t1, t2, t3, huhv, num, gm32;
    t2d5_mul(&hu, &hu, &hu2, 3);
    t2d5_mul(&hv, &hv, &hv2, 3);
    t2d5_add(&hu2, &hv2, &g, 3);
    g.c[0].c[0] = ddiv_add(g.c[0].c[0], ddiv_one());

    op_hv2 = hv2; op_hv2.c[0].c[0] = ddiv_add(op_hv2.c[0].c[0], ddiv_one());
    op_hu2 = hu2; op_hu2.c[0].c[0] = ddiv_add(op_hu2.c[0].c[0], ddiv_one());

    t2d5_mul(&op_hv2, &huu, &t1, 3);
    t2d5_mul(&hu, &hv, &huhv, 3);
    t2d5_mul(&huhv, &huv, &t2, 3);
    t2d5_scale(&t2, ddiv_from_d(-2.0), &t2, 3);
    t2d5_mul(&op_hu2, &hvv, &t3, 3);
    t2d5_add(&t1, &t2, &num, 3);
    t2d5_add(&num, &t3, &num, 3);

    {
        if (!(ddiv_lo_d(tm2d_range(&g.c[0])) > 0.0)) return 0;
        tm2d s0, is0, ig0, gk[T2D5_MAX_K + 1];
        tm2d_sqrt(&g.c[0], &s0);
        if (!tm2d_nonzero(&s0)) return 0;
        tm2d_inv(&s0, &is0);
        tm2d_inv(&g.c[0], &ig0);
        tm2d_mul(&ig0, &is0, &gk[0]);
        for (int k = 1; k <= 3; k++) {
            ddiv fac = ddiv_div(ddiv_from_d(-1.5 - (double)(k - 1)), ddiv_from_d((double)k));
            tm2d prod;
            tm2d_mul(&gk[k - 1], &ig0, &prod);
            tm2d_scale(&prod, fac, &gk[k]);
        }
        t2d5_compose_1d(&g, gk, &gm32, 3);
    }
    t2d5_mul(&num, &gm32, F_out, 3);
    F_out->c[0].c[0] = ddiv_sub(F_out->c[0].c[0], dp);
    return 1;
}

typedef struct {
    double out[10];
    int n_fail;
} pde_k5_accum_t;

static void pde_k5_accum_init(pde_k5_accum_t *a) {
    for (int m = 0; m < 9; m++) a->out[m] = 0.0;
    a->out[9] = 1e30;
    a->n_fail = 0;
}

static void pde_k5_accum_merge(pde_k5_accum_t *dst, const pde_k5_accum_t *src) {
    for (int m = 0; m < 6; m++) dst->out[m] = ddiv_up_add(dst->out[m], src->out[m]);
    for (int m = 6; m < 9; m++) dst->out[m] = maxd(dst->out[m], src->out[m]);
    dst->out[9] = mind(dst->out[9], src->out[9]);
    dst->n_fail += src->n_fail;
}

static void certify_pde_k5_cell(const g20a2a_ctx_t *ctx, int face_id,
                                const tm2d *u, const tm2d *v, const tm2d *J,
                                const polar_hint_t *hint,
                                pde_k5_accum_t *acc) {
    ddiv J_rng = tm2d_range(J);
    double J_lo = ddiv_lo_d(J_rng), J_ub = ddiv_hi_d(J_rng);
    if (!(J_lo > 0.0)) { acc->n_fail++; return; }
    acc->out[9] = mind(acc->out[9], J_lo);

    t2d5 h, F;
    if (!eval_h_face_s5_s6_diff_k5(ctx, face_id, u, v, hint, 5, &h, NULL, NULL)) {
        acc->n_fail++;
        return;
    }
    ddiv dp_f = (face_id == 0) ? ddiv_neg(ctx->dp) : ddiv_zero();
    if (!t2d5_eval_pde_k3(&h, dp_f, &F)) {
        acc->n_fail++;
        return;
    }

    const corner_so3_iv_t *cs = (face_id == 0) ? ctx->f1_c : ctx->f2_c;
    double r_lb = 1e30, r_ub = 0.0;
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
        if (lo < r_lb) { r_lb = lo; r_ub = hi; }
    }

    ddiv R0_iv = ddiv_from_d(0.14);
    ddiv rho_lb_iv = ddiv_div(ddiv_from_d(r_lb), R0_iv);
    ddiv rho_ub_iv = ddiv_div(ddiv_from_d(r_ub), R0_iv);
    if (ddiv_lo_d(rho_lb_iv) > 1.0) rho_lb_iv = ddiv_one();
    if (ddiv_hi_d(rho_ub_iv) > 1.0) rho_ub_iv = ddiv_one();
    double r0_2 = ddiv_up_mul(0.14, 0.14);
    double r0_4 = ddiv_up_mul(r0_2, r0_2);
    double r0_6 = ddiv_up_mul(r0_4, r0_2);
    double r0_8 = ddiv_up_mul(r0_4, r0_4);

    double w_m35 = ddiv_hi_d(ddiv_pow(rho_lb_iv, ddiv_from_d(-3.5)));
    double w_m15 = ddiv_hi_d(ddiv_pow(rho_lb_iv, ddiv_from_d(-1.5)));
    double w_p05 = ddiv_hi_d(ddiv_pow(rho_ub_iv, ddiv_from_d(0.5)));
    double w_p25 = ddiv_hi_d(ddiv_pow(rho_ub_iv, ddiv_from_d(2.5)));

    double f0_l2 = tm2d_l2_sq_ub(&F.c[0]);
    double f1_l2 = ddiv_up_add(tm2d_l2_sq_ub(&F.c[1]), tm2d_l2_sq_ub(&F.c[2]));
    double f2_l2 = ddiv_up_add(
        ddiv_up_add(ddiv_up_mul(4.0, tm2d_l2_sq_ub(&F.c[3])), ddiv_up_mul(2.0, tm2d_l2_sq_ub(&F.c[4]))),
        ddiv_up_mul(4.0, tm2d_l2_sq_ub(&F.c[5]))
    );
    double f3_l2 = ddiv_up_add(
        ddiv_up_add(ddiv_up_mul(36.0, tm2d_l2_sq_ub(&F.c[6])), ddiv_up_mul(12.0, tm2d_l2_sq_ub(&F.c[7]))),
        ddiv_up_add(ddiv_up_mul(12.0, tm2d_l2_sq_ub(&F.c[8])), ddiv_up_mul(36.0, tm2d_l2_sq_ub(&F.c[9])))
    );

    double e0 = ddiv_up_mul(ddiv_up_mul(ddiv_up_mul(w_m35, r0_2), J_ub), f0_l2);
    double e1 = ddiv_up_mul(ddiv_up_mul(ddiv_up_mul(w_m15, r0_4), J_ub), f1_l2);
    double e2 = ddiv_up_mul(ddiv_up_mul(ddiv_up_mul(w_p05, r0_6), J_ub), f2_l2);
    double e3 = ddiv_up_mul(ddiv_up_mul(ddiv_up_mul(w_p25, r0_8), J_ub), f3_l2);

    double g_j0 = ddiv_up_mul(ddiv_up_mul(ddiv_up_mul(w_m35, r0_2), J_ub), f1_l2);
    double g_j1 = ddiv_up_mul(ddiv_up_mul(ddiv_up_mul(w_m15, r0_4), J_ub), f2_l2);
    double g_j2 = ddiv_up_mul(ddiv_up_mul(ddiv_up_mul(w_p05, r0_6), J_ub), f3_l2);

    double y3_c = ddiv_up_add(e0, e1);
    double y4_c = ddiv_up_add(y3_c, e2);
    acc->out[0] = ddiv_up_add(acc->out[0], y3_c);
    acc->out[1] = ddiv_up_add(acc->out[1], y4_c);
    acc->out[2] = ddiv_up_add(acc->out[2], e3);
    acc->out[3] = ddiv_up_add(acc->out[3], g_j0);
    acc->out[4] = ddiv_up_add(acc->out[4], g_j1);
    acc->out[5] = ddiv_up_add(acc->out[5], g_j2);

    double df_ub = jet5_frob_norm_ub(&F, 1);
    double rho_ub = ddiv_hi_d(rho_ub_iv);
    double r0_rho = ddiv_up_mul(0.14, rho_ub);
    double r02_rho2 = ddiv_up_mul(r0_rho, r0_rho);
    acc->out[6] = maxd(acc->out[6], ddiv_up_mul(r02_rho2, df_ub));
    acc->out[7] = maxd(acc->out[7], ddiv_up_mul(r0_rho, df_ub));
    acc->out[8] = maxd(acc->out[8], df_ub);
}

static void tm1d_to_tm2d_xi_trunc(const tm1d *a, int P_dst, tm2d *out) {
    tm2d_zero(out, P_dst);
    int k_top = (a->P < P_dst) ? a->P : P_dst;
    for (int k = 0; k <= k_top; k++) out->c[tm2d_idx(k, 0)] = a->c[k];
    double rem = a->rem;
    for (int k = k_top + 1; k <= a->P; k++) rem = ddiv_up_add(rem, ddiv_abs_ub(a->c[k]));
    out->rem = rem;
}

typedef struct {
    const g20a2a_ctx_t *ctx;
    int face_id, corner_idx, P, n_rad;
    const double *xi_knots;
    const int *n_th_per_strip;
    const tm1d *th_minus_arr;
    const tm1d *th_plus_arr;
    int tid, n_threads;
    pde_k5_accum_t acc;
} polar_pde_k5_job_t;

static void *polar_pde_k5_worker(void *arg) {
    polar_pde_k5_job_t *j = (polar_pde_k5_job_t *)arg;
    pde_k5_accum_init(&j->acc);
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

            tm1d_to_tm2d_xi_trunc(&j->th_minus_arr[ir], P, &thm2);
            tm1d_to_tm2d_xi_trunc(&j->th_plus_arr[ir],  P, &thp2);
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

            tm2d_mul(&r2_tm, &hth, &J);
            tm2d_scale(&J, hxi, &J);

            polar_hint_t hint = { j->corner_idx, &xi_tm, &th, &r_tm, &inv_r_tm, &ct, &st };
            certify_pde_k5_cell(j->ctx, j->face_id, &u, &v, &J, &hint, &j->acc);
        }
    }
    return NULL;
}

int s20v4_certify_polar_pde_k5_zone(const void *p, int face_id, int corner_idx, int P,
                                    int n_rad, const double *xi_knots, const int *n_th_per_strip,
                                    int n_threads, double *out_10) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    tm1d *thm = (tm1d *)malloc((size_t)n_rad * sizeof(tm1d));
    tm1d *thp = (tm1d *)malloc((size_t)n_rad * sizeof(tm1d));
    int *ok_arr = (int *)calloc((size_t)n_rad, sizeof(int));
    if (n_threads < 1) n_threads = 1;
    int nt_b = (n_threads > n_rad) ? ((n_rad > 0) ? n_rad : 1) : n_threads;
    int P_bdry = (P < 12) ? 12 : P;

    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 16 * 1024 * 1024);
    pthread_t *ths_b = (pthread_t *)malloc((size_t)nt_b * sizeof(pthread_t));
    polar_bdry_job_t *bjobs = (polar_bdry_job_t *)malloc((size_t)nt_b * sizeof(polar_bdry_job_t));
    for (int t = 0; t < nt_b; t++) {
        bjobs[t] = (polar_bdry_job_t){ctx, face_id, corner_idx, P_bdry, n_rad, xi_knots, NULL, 1e-17,
                                      thm, thp, ok_arr, ddiv_zero(), ddiv_zero(), t, nt_b};
        pthread_create(&ths_b[t], &attr, polar_bdry_worker, &bjobs[t]);
    }
    for (int t = 0; t < nt_b; t++) pthread_join(ths_b[t], NULL);
    free(ths_b); free(bjobs);
    int bdry_fail = 0;
    for (int ir = 0; ir < n_rad; ir++) if (!ok_arr[ir]) bdry_fail++;
    free(ok_arr);
    if (bdry_fail > 0) {
        pthread_attr_destroy(&attr);
        free(thm); free(thp);
        return bdry_fail;
    }

    pthread_t *ths = (pthread_t *)malloc((size_t)n_threads * sizeof(pthread_t));
    polar_pde_k5_job_t *jobs = (polar_pde_k5_job_t *)malloc((size_t)n_threads * sizeof(polar_pde_k5_job_t));
    for (int t = 0; t < n_threads; t++) {
        jobs[t] = (polar_pde_k5_job_t){ctx, face_id, corner_idx, P, n_rad, xi_knots, n_th_per_strip, thm, thp, t, n_threads, {{0}, 0}};
        pthread_create(&ths[t], &attr, polar_pde_k5_worker, &jobs[t]);
    }
    pthread_attr_destroy(&attr);
    pde_k5_accum_t tot;
    pde_k5_accum_init(&tot);
    for (int t = 0; t < n_threads; t++) {
        pthread_join(ths[t], NULL);
        pde_k5_accum_merge(&tot, &jobs[t].acc);
    }
    free(ths); free(jobs); free(thm); free(thp);
    for (int m = 0; m < 10; m++) out_10[m] = tot.out[m];
    return tot.n_fail;
}

typedef struct {
    const g20a2a_ctx_t *ctx;
    int face_id, P, Ns, Nt;
    const double *s_knots, *t_knots;
    const double *bot_4tm, *top_4tm, *left_4tm, *right_4tm;
    ddiv P00[2], P10[2], P01[2], P11[2];
    int tid, n_threads;
    pde_k5_accum_t acc;
} coons_pde_k5_job_t;

static void *coons_pde_k5_worker(void *arg) {
    coons_pde_k5_job_t *j = (coons_pde_k5_job_t *)arg;
    pde_k5_accum_init(&j->acc);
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

        certify_pde_k5_cell(j->ctx, j->face_id, &phi[0], &phi[1], &J, NULL, &j->acc);
    }
    return NULL;
}

int s20v4_certify_coons_pde_k5_grid(const void *p, int face_id, int P, int Ns, int Nt,
                                    const double *s_knots, const double *t_knots,
                                    const double *bot_4tm, const double *top_4tm,
                                    const double *left_4tm, const double *right_4tm,
                                    const double *corners_ddiv24, int n_threads,
                                    double *out_10) {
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
    coons_pde_k5_job_t *jobs = (coons_pde_k5_job_t *)malloc((size_t)n_threads * sizeof(coons_pde_k5_job_t));
    for (int t = 0; t < n_threads; t++) {
        memset(&jobs[t], 0, sizeof(coons_pde_k5_job_t));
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
        pthread_create(&ths[t], &attr, coons_pde_k5_worker, &jobs[t]);
    }
    pthread_attr_destroy(&attr);
    pde_k5_accum_t tot;
    pde_k5_accum_init(&tot);
    for (int t = 0; t < n_threads; t++) {
        pthread_join(ths[t], NULL);
        pde_k5_accum_merge(&tot, &jobs[t].acc);
    }
    free(ths); free(jobs);
    for (int m = 0; m < 10; m++) out_10[m] = tot.out[m];
    return tot.n_fail;
}

/* ============================================================================
 * 6D. 16-Thread 106-Bit K = 5 Edge Arclength Derivative Certifier (`t1d5`)
 *     Outputs 20 doubles per segment:
 *       [0]      ok (1.0 / 0.0)
 *       [1..6]   by_ord_sq[0..5]   (e_0..e_5 for inc48/e8; e_0..e_4 + 0 for e12/e24)
 *       [7..11]  ang_ord_sq[0..4]  (e_0..e_4 for ang48 on edge_id == 3)
 *       [12..15] gp_ang_ord_sq[0..3] (exact Y_{4,ang} e_0..e_3 of g_{ang}' on e48, e12, e24!)
 *       [16]     max_rho1_R0_gp_ang (sup R0 * rho * |g_{ang}'(s)|_2)
 *       [17]     max_gp_inc_abs     (sup |g_{inc}'(s)|)
 *       [18]     max_r3_d3kap2d_48b (sup (R0 * rho)^3 |kap_{2D,1b}^{(3)}(s_2d)| on e48)
 *       [19]     r_lb               (min distance to nearest endpoint corner)
 * ============================================================================ */

typedef struct {
    int K, P;
    tm1d c[6];
} t1d5;

static inline void t1d5_zero(t1d5 *x, int K, int P) {
    x->K = K; x->P = P;
    for (int k = 0; k <= K; k++) tm1d_zero(&x->c[k], P);
}

static inline void t1d5_add(const t1d5 *a, const t1d5 *b, t1d5 *out, int K) {
    out->K = K; out->P = a->P;
    for (int k = 0; k <= K; k++) tm1d_add(&a->c[k], &b->c[k], &out->c[k]);
}

static inline void t1d5_sub(const t1d5 *a, const t1d5 *b, t1d5 *out, int K) {
    out->K = K; out->P = a->P;
    for (int k = 0; k <= K; k++) tm1d_sub(&a->c[k], &b->c[k], &out->c[k]);
}

static inline void t1d5_scale(const t1d5 *a, ddiv s, t1d5 *out, int K) {
    out->K = K; out->P = a->P;
    for (int k = 0; k <= K; k++) tm1d_scale(&a->c[k], s, &out->c[k]);
}

static inline void t1d5_mul(const t1d5 *a, const t1d5 *b, t1d5 *out, int K) {
    t1d5 res; t1d5_zero(&res, K, a->P);
    for (int i = 0; i <= K; i++) {
        for (int j = 0; j <= K - i; j++) {
            tm1d prod, sum;
            tm1d_mul(&a->c[i], &b->c[j], &prod);
            tm1d_add(&res.c[i + j], &prod, &sum);
            res.c[i + j] = sum;
        }
    }
    *out = res;
}

static int t1d5_inv(const t1d5 *a, t1d5 *out, int K) {
    if (!tm1d_nonzero(&a->c[0])) return 0;
    t1d5 res; t1d5_zero(&res, K, a->P);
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
    return 1;
}

static int t1d5_sqrt(const t1d5 *a, t1d5 *out, int K) {
    if (!tm1d_pos(&a->c[0])) return 0;
    t1d5 res; t1d5_zero(&res, K, a->P);
    tm1d s0, inv2s0;
    tm1d_sqrt_via_tm2d(&a->c[0], &s0);
    if (!tm1d_pos(&s0)) return 0;
    tm1d_scale(&s0, ddiv_from_d(2.0), &inv2s0);
    if (!tm1d_nonzero(&inv2s0)) return 0;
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
    return 1;
}

static void compose_t2d5_along_1d(const t2d5 *h2, const t1d5 *du, const t1d5 *dv, int K, t1d5 *out) {
    int P = du->P;
    t1d5 dup[6], dvp[6];
    t1d5_zero(&dup[0], K, P); tm1d_const(&dup[0].c[0], ddiv_one(), P);
    t1d5_zero(&dvp[0], K, P); tm1d_const(&dvp[0].c[0], ddiv_one(), P);
    for (int m = 1; m <= K; m++) {
        t1d5_mul(&dup[m - 1], du, &dup[m], K);
        t1d5_mul(&dvp[m - 1], dv, &dvp[m], K);
    }
    t1d5_zero(out, K, P);
    for (int s = 0; s <= K; s++) {
        for (int b = 0; b <= s; b++) {
            int a = s - b;
            tm1d hc;
            tm2d_to_tm1d_xi(&h2->c[t2d5_idx(a, b)], &hc);
            t1d5 mon;
            t1d5_mul(&dup[a], &dvp[b], &mon, K);
            for (int k = s; k <= K; k++) {
                tm1d prod, sum;
                tm1d_mul(&hc, &mon.c[k], &prod);
                tm1d_add(&out->c[k], &prod, &sum);
                out->c[k] = sum;
            }
        }
    }
}

static int t1d5_to_arclength_derivs(const t1d5 *f_t, const t1d5 *spd_t, int K, tm1d ds_out[6]) {
    t1d5 inv_spd;
    if (!t1d5_inv(spd_t, &inv_spd, (K > 0) ? (K - 1) : 0)) return 0;

    t1d5 cur = *f_t;
    ds_out[0] = cur.c[0];
    for (int j = 1; j <= K; j++) {
        int km = K - j;
        t1d5 df_dt, next;
        t1d5_zero(&df_dt, km, cur.P);
        for (int m = 0; m <= km; m++) {
            tm1d_scale(&cur.c[m + 1], ddiv_from_d((double)(m + 1)), &df_dt.c[m]);
        }
        t1d5_mul(&inv_spd, &df_dt, &next, km);
        ds_out[j] = next.c[0];
        cur = next;
    }
    return 1;
}

static int eval_normal_1d5_jet(const g20a2a_ctx_t *ctx, int face_id,
                               const t2d5 *h2, const t1d5 *du, const t1d5 *dv, int K,
                               t1d5 N_out[3]) {
    t2d5 hu2, hv2;
    t2d5_zero(&hu2, K, h2->P);
    t2d5_zero(&hv2, K, h2->P);
    for (int s = 0; s <= K; s++) {
        for (int b = 0; b <= s; b++) {
            int a = s - b, dst = t2d5_idx(a, b);
            tm2d_scale(&h2->c[t2d5_idx(a + 1, b)], ddiv_from_d((double)(a + 1)), &hu2.c[dst]);
            tm2d_scale(&h2->c[t2d5_idx(a, b + 1)], ddiv_from_d((double)(b + 1)), &hv2.c[dst]);
        }
    }
    t1d5 hu, hv;
    compose_t2d5_along_1d(&hu2, du, dv, K, &hu);
    compose_t2d5_along_1d(&hv2, du, dv, K, &hv);

    t1d5 hu2t, hv2t, g, sqg, ig;
    t1d5_mul(&hu, &hu, &hu2t, K);
    t1d5_mul(&hv, &hv, &hv2t, K);
    t1d5_add(&hu2t, &hv2t, &g, K);
    g.c[0].c[0] = ddiv_add(g.c[0].c[0], ddiv_one());
    if (!t1d5_sqrt(&g, &sqg, K)) return 0;
    if (!t1d5_inv(&sqg, &ig, K)) return 0;

    const ddiv *Eu = (face_id == 0) ? ctx->E1_U : ctx->E2_U;
    const ddiv *Ev = (face_id == 0) ? ctx->E1_V : ctx->E2_V;
    const ddiv *N0 = (face_id == 0) ? ctx->N1_0 : ctx->N2_0;
    for (int m = 0; m < 3; m++) {
        t1d5 p1, p2, num;
        t1d5_scale(&hu, ddiv_neg(Eu[m]), &p1, K);
        t1d5_scale(&hv, ddiv_neg(Ev[m]), &p2, K);
        t1d5_add(&p1, &p2, &num, K);
        num.c[0].c[0] = ddiv_add(num.c[0].c[0], N0[m]);
        t1d5_mul(&num, &ig, &N_out[m], K);
    }
    return 1;
}

static void accum_edge_deriv_norms_k5(const tm1d ds_g[6], int kb, int max_j,
                                      double r_lb, double r_ub, double spd_ub,
                                      double *by_ord_sq) {
    ddiv R0_iv = ddiv_from_d(0.14);
    ddiv rho_lb_iv = ddiv_div(ddiv_from_d(r_lb), R0_iv);
    ddiv rho_ub_iv = ddiv_div(ddiv_from_d(r_ub), R0_iv);
    if (ddiv_lo_d(rho_lb_iv) > 1.0) rho_lb_iv = ddiv_one();
    if (ddiv_hi_d(rho_ub_iv) > 1.0) rho_ub_iv = ddiv_one();

    for (int j = 0; j <= max_j; j++) {
        double p_rho = 2.0 * ((double)(j + kb) - 2.75) - 1.0;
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

static int certify_edge_seg_k5(const g20a2a_ctx_t *ctx, int edge_id, int P,
                               ddiv t0, ddiv ht, double out20[20]) {
    for (int m = 0; m < 20; m++) out20[m] = 0.0;
    tm1d t_tm;
    tm1d_var(&t_tm, t0, ht, P);

    if (edge_id == 0) {
        /* e12 on F1: y(xi) = bk * t(xi), solve h_1(u, y) - 2*u = 0 for u(xi) */
        tm1d y_tm;
        tm1d_scale(&t_tm, ctx->bk, &y_tm);
        tm2d y2; tm1d_to_tm2d_xi(&y_tm, &y2);

        tm2d u0;
        tm2d_const(&u0, ddiv_from_d(0.289), P);
        for (int it = 0; it < 7; it++) {
            t2d_tm h1_k1;
            if (!eval_h_face_t2d_tm(ctx, 0, &u0, &y2, 1, &h1_k1)) return 0;
            tm2d two_u, f, fp, inv_fp, step, un;
            tm2d_scale(&u0, ddiv_from_d(2.0), &two_u);
            tm2d_sub(&h1_k1.c[0], &two_u, &f);
            fp = h1_k1.c[1]; fp.c[0] = ddiv_sub(fp.c[0], ddiv_from_d(2.0));
            if (!tm2d_nonzero(&fp)) return 0;
            tm2d_inv(&fp, &inv_fp);
            tm2d_mul(&f, &inv_fp, &step);
            tm2d_sub(&u0, &step, &un);
            tm2d_midpoint_poly(&un, &u0);
            if (tm2d_abs_ub(&step) < 1e-26) break;
        }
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

        t2d5 h1;
        if (!eval_h_face_t2d5(ctx, 0, &u_cert, &y2, 5, &h1)) return 0;

        ddiv dy_dxi = ddiv_mul(ctx->bk, ht);
        t1d5 du, dv;
        t1d5_zero(&du, 5, P); t1d5_zero(&dv, 5, P);
        tm1d_const(&dv.c[1], dy_dxi, P);
        tm1d h1u_0, h1v_0, den, inv_den;
        tm2d_to_tm1d_xi(&h1.c[1], &h1u_0);
        tm2d_to_tm1d_xi(&h1.c[2], &h1v_0);
        den = h1u_0; den.c[0] = ddiv_sub(den.c[0], ddiv_from_d(2.0));
        if (!tm1d_nonzero(&den)) return 0;
        tm1d_inv_via_tm2d(&den, &inv_den);
        tm1d_scale(&h1v_0, ddiv_neg(dy_dxi), &du.c[1]);
        tm1d_mul(&du.c[1], &inv_den, &du.c[1]);
        for (int k = 2; k <= 5; k++) {
            t1d5 comp;
            tm1d_zero(&du.c[k], P);
            compose_t2d5_along_1d(&h1, &du, &dv, k, &comp);
            tm1d neg_rhs;
            tm1d_scale(&comp.c[k], ddiv_from_d(-1.0), &neg_rhs);
            tm1d_mul(&neg_rhs, &inv_den, &du.c[k]);
        }

        t1d5 u_pr, y_pr, u_pr2, y_pr2, spd2, spd;
        t1d5_zero(&u_pr, 4, P); t1d5_zero(&y_pr, 4, P);
        for (int m = 0; m <= 4; m++) tm1d_scale(&du.c[m + 1], ddiv_from_d((double)(m + 1)), &u_pr.c[m]);
        tm1d_const(&y_pr.c[0], dy_dxi, P);
        t1d5_mul(&u_pr, &u_pr, &u_pr2, 4);
        t1d5_scale(&u_pr2, ddiv_from_d(5.0), &u_pr2, 4);
        t1d5_mul(&y_pr, &y_pr, &y_pr2, 4);
        t1d5_add(&u_pr2, &y_pr2, &spd2, 4);
        if (!t1d5_sqrt(&spd2, &spd, 4)) return 0;

        t1d5 N1[3];
        if (!eval_normal_1d5_jet(ctx, 0, &h1, &du, &dv, 4, N1)) return 0;
        t1d5 g_e12 = N1[0];
        g_e12.c[0].c[0] = ddiv_sub(g_e12.c[0].c[0], ddiv_from_d(0.5));
        tm1d ds_g[6];
        if (!t1d5_to_arclength_derivs(&g_e12, &spd, 4, ds_g)) return 0;

        tm2d dx = u_cert, dy = y2, dx2, dy2, r2;
        dx.c[0] = ddiv_sub(dx.c[0], ctx->f1_c[2].u0);
        dy.c[0] = ddiv_sub(dy.c[0], ctx->f1_c[2].v0);
        tm2d_mul(&dx, &dx, &dx2); tm2d_mul(&dy, &dy, &dy2); tm2d_add(&dx2, &dy2, &r2);
        ddiv rr = ddiv_sqrt(tm2d_range(&r2));
        double r_lb = ddiv_lo_d(rr), r_ub = ddiv_hi_d(rr);
        if (!(r_lb > 0.0)) return 0;
        double spd_ub = ddiv_hi_d(tm1d_range(&spd.c[0]));

        accum_edge_deriv_norms_k5(ds_g,     1, 4, r_lb, r_ub, spd_ub, &out20[1]);
        accum_edge_deriv_norms_k5(&ds_g[1], 1, 3, r_lb, r_ub, spd_ub, &out20[12]);
        double rho_ub = mind(1.0, ddiv_up_div(r_ub, 0.14));
        out20[16] = ddiv_up_mul(ddiv_up_mul(0.14, rho_ub), tm1d_abs_ub(&ds_g[1]));
        out20[19] = r_lb;
        out20[0] = 1.0;
        return 1;
    }

    if (edge_id == 1) {
        /* e24 on F2 */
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
            t2d_tm h2_k1;
            if (!eval_h_face_t2d_tm(ctx, 1, &u0, &v2, 1, &h2_k1)) return 0;
            tm2d p1, p2, p3, f, fp, inv_fp, step, un;
            tm2d_scale(&u0, cu, &p1); tm2d_scale(&v2, cv, &p2); tm2d_scale(&h2_k1.c[0], cn, &p3);
            tm2d_add(&p1, &p2, &f); tm2d_add(&f, &p3, &f); f.c[0] = ddiv_add(f.c[0], half);
            tm2d_scale(&h2_k1.c[1], cn, &fp); fp.c[0] = ddiv_add(fp.c[0], cu);
            if (!tm2d_nonzero(&fp)) return 0;
            tm2d_inv(&fp, &inv_fp);
            tm2d_mul(&f, &inv_fp, &step);
            tm2d_sub(&u0, &step, &un);
            tm2d_midpoint_poly(&un, &u0);
            if (tm2d_abs_ub(&step) < 1e-26) break;
        }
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

        t2d5 h2;
        if (!eval_h_face_t2d5(ctx, 1, &u_cert, &v2, 5, &h2)) return 0;

        ddiv dv_dxi = ddiv_mul(dv_dt, ht);
        t1d5 du, dv;
        t1d5_zero(&du, 5, P); t1d5_zero(&dv, 5, P);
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
        for (int k = 2; k <= 5; k++) {
            t1d5 comp;
            tm1d_zero(&du.c[k], P);
            compose_t2d5_along_1d(&h2, &du, &dv, k, &comp);
            tm1d rhs;
            tm1d_scale(&comp.c[k], ddiv_neg(cn), &rhs);
            tm1d_mul(&rhs, &inv_den, &du.c[k]);
        }

        t1d5 dh2;
        compose_t2d5_along_1d(&h2, &du, &dv, 5, &dh2);
        t1d5 X_pr[3], spd2, spd;
        t1d5_zero(&spd2, 4, P);
        for (int m = 0; m < 3; m++) {
            t1d5_zero(&X_pr[m], 4, P);
            for (int k = 0; k <= 4; k++) {
                ddiv sc = ddiv_from_d((double)(k + 1));
                tm1d a1, a2, a3, s1;
                tm1d_scale(&du.c[k + 1], ddiv_mul(sc, ctx->E2_U[m]), &a1);
                tm1d_scale(&dv.c[k + 1], ddiv_mul(sc, ctx->E2_V[m]), &a2);
                tm1d_scale(&dh2.c[k + 1], ddiv_mul(sc, ctx->N2_0[m]), &a3);
                tm1d_add(&a1, &a2, &s1); tm1d_add(&s1, &a3, &X_pr[m].c[k]);
            }
            t1d5 sq; t1d5_mul(&X_pr[m], &X_pr[m], &sq, 4);
            t1d5_add(&spd2, &sq, &spd2, 4);
        }
        if (!t1d5_sqrt(&spd2, &spd, 4)) return 0;

        t1d5 N2[3];
        if (!eval_normal_1d5_jet(ctx, 1, &h2, &du, &dv, 4, N2)) return 0;
        t1d5 g_e24 = N2[0];
        g_e24.c[0].c[0] = ddiv_add(g_e24.c[0].c[0], ddiv_from_d(0.5));
        tm1d ds_g[6];
        if (!t1d5_to_arclength_derivs(&g_e24, &spd, 4, ds_g)) return 0;

        double r_lb = 1e30, r_ub = 0.0;
        for (int c = 0; c < 2; c++) {
            tm2d dx = u_cert, dy = v2, dx2, dy2, r2;
            dx.c[0] = ddiv_sub(dx.c[0], ctx->f2_c[c].u0);
            dy.c[0] = ddiv_sub(dy.c[0], ctx->f2_c[c].v0);
            tm2d_mul(&dx, &dx, &dx2); tm2d_mul(&dy, &dy, &dy2); tm2d_add(&dx2, &dy2, &r2);
            ddiv rr = ddiv_sqrt(tm2d_range(&r2));
            double lo = ddiv_lo_d(rr), hi = ddiv_hi_d(rr);
            if (lo < r_lb) { r_lb = lo; r_ub = hi; }
        }
        if (!(r_lb > 0.0)) return 0;
        double spd_ub = ddiv_hi_d(tm1d_range(&spd.c[0]));

        accum_edge_deriv_norms_k5(ds_g,     1, 4, r_lb, r_ub, spd_ub, &out20[1]);
        accum_edge_deriv_norms_k5(&ds_g[1], 1, 3, r_lb, r_ub, spd_ub, &out20[12]);
        double rho_ub = mind(1.0, ddiv_up_div(r_ub, 0.14));
        out20[16] = ddiv_up_mul(ddiv_up_mul(0.14, rho_ub), tm1d_abs_ub(&ds_g[1]));
        out20[19] = r_lb;
        out20[0] = 1.0;
        return 1;
    }

    if (edge_id == 2) {
        /* e8 on F2: u === 0, v(xi) = v22 * t(xi) */
        ddiv v22 = ctx->f2_c[2].v0;
        tm1d v_tm; tm1d_scale(&t_tm, v22, &v_tm);
        tm2d u2, v2;
        tm2d_zero(&u2, P); tm1d_to_tm2d_xi(&v_tm, &v2);
        t2d5 h2;
        if (!eval_h_face_t2d5(ctx, 1, &u2, &v2, 5, &h2)) return 0;

        tm1d ds_g[6];
        static const double fact6[6] = {1.0, 1.0, 2.0, 6.0, 24.0, 120.0};
        for (int j = 0; j <= 5; j++) {
            tm1d tmp; tm2d_to_tm1d_xi(&h2.c[t2d5_idx(0, j)], &tmp);
            tm1d_scale(&tmp, ddiv_from_d(fact6[j]), &ds_g[j]);
        }
        ddiv r_iv = ddiv_sub(v22, tm1d_range(&v_tm));
        double r_lb = ddiv_lo_d(r_iv), r_ub = ddiv_hi_d(r_iv);
        if (!(r_lb > 0.0)) return 0;
        double spd_ub = ddiv_abs_ub(ddiv_mul(v22, ht));
        accum_edge_deriv_norms_k5(ds_g, 0, 5, r_lb, r_ub, spd_ub, &out20[1]);
        out20[19] = r_lb;
        out20[0] = 1.0;
        return 1;
    }

    if (edge_id == 3) {
        /* e48: 3D intersection of F1b and C3(F1a) */
        ddiv p0[3] = {ddiv_zero(), ctx->bk, ctx->ak};
        ddiv p1[3] = {ctx->si, ctx->si, ctx->si};
        ddiv dch[3] = {ddiv_sub(p1[0], p0[0]), ddiv_sub(p1[1], p0[1]), ddiv_sub(p1[2], p0[2])};
        ddiv ech[3] = {dch[0], dch[1], dch[2]}; ddiv_vec3_unit(ech);
        ddiv tmpv[3] = {ddiv_one(), ddiv_zero(), ddiv_zero()};
        if (ddiv_abs_ub(ech[0]) >= 0.8) { tmpv[0] = ddiv_zero(); tmpv[1] = ddiv_one(); }
        ddiv q1[3], q2[3];
        ddiv_vec3_cross(ech, tmpv, q1); ddiv_vec3_unit(q1);
        ddiv_vec3_cross(ech, q1, q2); ddiv_vec3_unit(q2);

        ddiv q1_c3[3] = {q1[2], q1[0], q1[1]}, q2_c3[3] = {q2[2], q2[0], q2[1]};
        ddiv dch_c3[3] = {dch[2], dch[0], dch[1]};

        tm2d t2; tm1d_to_tm2d_xi(&t_tm, &t2);
        tm2d a0, b0;
        tm2d_zero(&a0, P); tm2d_zero(&b0, P);
        tm2d Jinv[2][2];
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
            t2d_tm hb_k1, ha_k1;
            if (!eval_h_face_t2d_tm(ctx, 0, &u1b, &v1b, 1, &hb_k1)) return 0;
            if (!eval_h_face_t2d_tm(ctx, 0, &u1a, &v1a, 1, &ha_k1)) return 0;
            tm2d r1, r2, g1[3], g2[3], j11, j12, j21, j22, p1t, p2t, det, idet;
            tm2d_sub(&hb_k1.c[0], &h1bt, &r1);
            tm2d_sub(&ha_k1.c[0], &h1at, &r2);
            for (int m = 0; m < 3; m++) {
                tm2d_scale(&hb_k1.c[1], ctx->E1_U[m], &p1t); tm2d_scale(&hb_k1.c[2], ctx->E1_V[m], &p2t);
                tm2d_add(&p1t, &p2t, &g1[m]); g1[m].c[0] = ddiv_sub(g1[m].c[0], ctx->N1_0[m]);
                tm2d_scale(&ha_k1.c[1], ctx->E1_U[m], &p1t); tm2d_scale(&ha_k1.c[2], ctx->E1_V[m], &p2t);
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

        t2d5 hb, ha, h2f;
        if (!eval_h_face_t2d5(ctx, 0, &u1b, &v1b, 5, &hb)) return 0;
        if (!eval_h_face_t2d5(ctx, 0, &u1a, &v1a, 5, &ha)) return 0;
        if (!eval_h_face_t2d5(ctx, 1, &u2,  &v2,  5, &h2f)) return 0;

        ddiv dch_xi[3] = {ddiv_mul(dch[0], ht), ddiv_mul(dch[1], ht), ddiv_mul(dch[2], ht)};
        ddiv dch_c3_xi[3] = {ddiv_mul(dch_c3[0], ht), ddiv_mul(dch_c3[1], ht), ddiv_mul(dch_c3[2], ht)};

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

        t1d5 da_j, db_j, du1b, dv1b, du1a, dv1a;
        t1d5_zero(&da_j, 5, P); t1d5_zero(&db_j, 5, P);
        t1d5_zero(&du1b, 5, P); t1d5_zero(&dv1b, 5, P);
        t1d5_zero(&du1a, 5, P); t1d5_zero(&dv1a, 5, P);

        {
            tm1d r1, r2, a1, a2;
            tm1d_scale(&hbu, u1b_t, &a1); tm1d_scale(&hbv, v1b_t, &a2); tm1d_add(&a1, &a2, &r1); r1.c[0] = ddiv_sub(r1.c[0], h1b_t);
            tm1d_scale(&hau, u1a_t, &a1); tm1d_scale(&hav, v1a_t, &a2); tm1d_add(&a1, &a2, &r2); r2.c[0] = ddiv_sub(r2.c[0], h1a_t);
            tm1d_scale(&r1, ddiv_from_d(-1.0), &r1); tm1d_scale(&r2, ddiv_from_d(-1.0), &r2);
            tm1d_mul(&ji[0][0], &r1, &a1); tm1d_mul(&ji[0][1], &r2, &a2); tm1d_add(&a1, &a2, &da_j.c[1]);
            tm1d_mul(&ji[1][0], &r1, &a1); tm1d_mul(&ji[1][1], &r2, &a2); tm1d_add(&a1, &a2, &db_j.c[1]);
        }
        for (int k = 1; k <= 5; k++) {
            if (k >= 2) {
                tm1d_zero(&du1b.c[k], P); tm1d_zero(&dv1b.c[k], P);
                tm1d_zero(&du1a.c[k], P); tm1d_zero(&dv1a.c[k], P);
                t1d5 cb, ca;
                compose_t2d5_along_1d(&hb, &du1b, &dv1b, k, &cb);
                compose_t2d5_along_1d(&ha, &du1a, &dv1a, k, &ca);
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

        t1d5 X_j[3], X_pr[3], spd2, spd, du2, dv2, dh2t;
        t1d5_zero(&du2, 5, P); t1d5_zero(&dv2, 5, P); t1d5_zero(&dh2t, 5, P);
        t1d5_zero(&spd2, 4, P);
        for (int m = 0; m < 3; m++) {
            t1d5_zero(&X_j[m], 5, P);
            tm2d_to_tm1d_xi(&Xb[m], &X_j[m].c[0]);
            for (int k = 1; k <= 5; k++) {
                tm1d a1, a2;
                tm1d_scale(&da_j.c[k], q1[m], &a1); tm1d_scale(&db_j.c[k], q2[m], &a2);
                tm1d_add(&a1, &a2, &X_j[m].c[k]);
                if (k == 1) X_j[m].c[1].c[0] = ddiv_add(X_j[m].c[1].c[0], dch_xi[m]);
            }
            t1d5_zero(&X_pr[m], 4, P);
            for (int k = 0; k <= 4; k++) tm1d_scale(&X_j[m].c[k + 1], ddiv_from_d((double)(k + 1)), &X_pr[m].c[k]);
            t1d5 sq; t1d5_mul(&X_pr[m], &X_pr[m], &sq, 4);
            t1d5_add(&spd2, &sq, &spd2, 4);
            for (int k = 1; k <= 5; k++) {
                tm1d a1, s1;
                tm1d_scale(&X_j[m].c[k], ctx->E2_U[m], &a1); tm1d_add(&du2.c[k], &a1, &s1); du2.c[k] = s1;
                tm1d_scale(&X_j[m].c[k], ctx->E2_V[m], &a1); tm1d_add(&dv2.c[k], &a1, &s1); dv2.c[k] = s1;
                tm1d_scale(&X_j[m].c[k], ctx->N2_0[m], &a1); tm1d_add(&dh2t.c[k], &a1, &s1); dh2t.c[k] = s1;
            }
        }
        if (!t1d5_sqrt(&spd2, &spd, 4)) return 0;
        tm2d_to_tm1d_xi(&h2t, &dh2t.c[0]);

        t1d5 h2_on_e, g_inc;
        compose_t2d5_along_1d(&h2f, &du2, &dv2, 5, &h2_on_e);
        t1d5_sub(&h2_on_e, &dh2t, &g_inc, 5);
        tm1d ds_inc[6];
        if (!t1d5_to_arclength_derivs(&g_inc, &spd, 5, ds_inc)) return 0;

        double r_lb = 1e30, r_ub = 0.0;
        for (int ep = 0; ep < 2; ep++) {
            const ddiv *pe = (ep == 0) ? p0 : p1;
            tm1d d2; tm1d_zero(&d2, P);
            for (int m = 0; m < 3; m++) {
                tm1d dm = X_j[m].c[0], dms, sm;
                dm.c[0] = ddiv_sub(dm.c[0], pe[m]);
                tm1d_mul(&dm, &dm, &dms); tm1d_add(&d2, &dms, &sm); d2 = sm;
            }
            ddiv d2r = tm1d_range(&d2);
            if (!(ddiv_lo_d(d2r) > 0.0)) return 0;
            ddiv rr = ddiv_sqrt(d2r);
            double lo = ddiv_lo_d(rr), hi = ddiv_hi_d(rr);
            if (lo < r_lb) { r_lb = lo; r_ub = hi; }
        }
        if (!(r_lb > 0.0)) return 0;
        double spd_ub = ddiv_hi_d(tm1d_range(&spd.c[0]));

        accum_edge_deriv_norms_k5(ds_inc, 0, 5, r_lb, r_ub, spd_ub, &out20[1]);
        out20[17] = tm1d_abs_ub(&ds_inc[1]);

        t1d5 N1b[3], N1a_raw[3], N1a[3], N2[3];
        if (!eval_normal_1d5_jet(ctx, 0, &hb,  &du1b, &dv1b, 4, N1b)) return 0;
        if (!eval_normal_1d5_jet(ctx, 0, &ha,  &du1a, &dv1a, 4, N1a_raw)) return 0;
        if (!eval_normal_1d5_jet(ctx, 1, &h2f, &du2,  &dv2,  4, N2)) return 0;
        t1d5_scale(&N1a_raw[1], ddiv_from_d(-1.0), &N1a[0], 4);
        t1d5_scale(&N1a_raw[2], ddiv_from_d(-1.0), &N1a[1], 4);
        t1d5_scale(&N1a_raw[0], ddiv_from_d(-1.0), &N1a[2], 4);

        double gp_ang_sq_ub = 0.0;
        for (int m = 0; m < 3; m++) {
            t1d5 s1, ang;
            t1d5_add(&N1b[m], &N1a[m], &s1, 4);
            t1d5_add(&s1, &N2[m], &ang, 4);
            tm1d ds_ang[6];
            if (!t1d5_to_arclength_derivs(&ang, &spd, 4, ds_ang)) return 0;
            accum_edge_deriv_norms_k5(ds_ang,     1, 4, r_lb, r_ub, spd_ub, &out20[7]);
            accum_edge_deriv_norms_k5(&ds_ang[1], 1, 3, r_lb, r_ub, spd_ub, &out20[12]);
            double gpm = tm1d_abs_ub(&ds_ang[1]);
            gp_ang_sq_ub = ddiv_up_add(gp_ang_sq_ub, ddiv_up_mul(gpm, gpm));
        }
        double rho_ub = mind(1.0, ddiv_up_div(r_ub, 0.14));
        double r0_rho = ddiv_up_mul(0.14, rho_ub);
        double gp_ang_norm = (gp_ang_sq_ub > 0.0) ? ddiv_hi_d(ddiv_sqrt(ddiv_from_d(gp_ang_sq_ub))) : 0.0;
        out20[16] = ddiv_up_mul(r0_rho, gp_ang_norm);

        /* Exact 2D planar curvature 3rd arclength derivative kap_{2D,1b}^{(3)}(s_2d) on F1b along e48b */
        {
            t1d5 up, vp, upp, vpp, up2, vp2, spd2d_sq, spd2d, spd2d_3, inv_spd2d_3, p1t, p2t, num_k, kap2d;
            t1d5_zero(&up, 4, P); t1d5_zero(&vp, 4, P);
            for (int k = 0; k <= 4; k++) {
                ddiv sc = ddiv_from_d((double)(k + 1));
                tm1d_scale(&du1b.c[k + 1], sc, &up.c[k]);
                tm1d_scale(&dv1b.c[k + 1], sc, &vp.c[k]);
            }
            t1d5_zero(&upp, 3, P); t1d5_zero(&vpp, 3, P);
            for (int k = 0; k <= 3; k++) {
                ddiv sc = ddiv_from_d((double)(k + 1));
                tm1d_scale(&up.c[k + 1], sc, &upp.c[k]);
                tm1d_scale(&vp.c[k + 1], sc, &vpp.c[k]);
            }
            t1d5_mul(&up, &up, &up2, 4);
            t1d5_mul(&vp, &vp, &vp2, 4);
            t1d5_add(&up2, &vp2, &spd2d_sq, 4);
            if (!t1d5_sqrt(&spd2d_sq, &spd2d, 4)) return 0;
            t1d5_mul(&spd2d_sq, &spd2d, &spd2d_3, 3);
            if (!t1d5_inv(&spd2d_3, &inv_spd2d_3, 3)) return 0;
            t1d5_mul(&up, &vpp, &p1t, 3);
            t1d5_mul(&vp, &upp, &p2t, 3);
            t1d5_sub(&p1t, &p2t, &num_k, 3);
            t1d5_mul(&num_k, &inv_spd2d_3, &kap2d, 3);
            tm1d ds_kap[6];
            if (!t1d5_to_arclength_derivs(&kap2d, &spd2d, 3, ds_kap)) return 0;
            /* Bound c_ang * (R0*rho)^4 * |kap_{2D,1b}^{(3)}| (O(r^{+0.64}) at corners!) */
            double r0_rho3 = ddiv_up_mul(ddiv_up_mul(r0_rho, r0_rho), r0_rho);
            double r0_rho4 = ddiv_up_mul(0.95, ddiv_up_mul(r0_rho3, r0_rho));
            out20[18] = ddiv_up_mul(r0_rho4, tm1d_abs_ub(&ds_kap[3]));
        }

        out20[19] = r_lb;
        out20[0] = 1.0;
        return 1;
    }

    return 0;
}

typedef struct {
    const g20a2a_ctx_t *ctx;
    int edge_id, P, n_seg, tid, n_threads;
    const double *t_ab_ddiv6;
    double *seg_out20;
    int n_fail;
} s20v4_edge_k5_job_t;

static void *s20v4_edge_k5_worker(void *arg) {
    s20v4_edge_k5_job_t *j = (s20v4_edge_k5_job_t *)arg;
    j->n_fail = 0;
    for (int i = j->tid; i < j->n_seg; i += j->n_threads) {
        ddiv ta = ddiv_make(j->t_ab_ddiv6[6 * i + 0], j->t_ab_ddiv6[6 * i + 1], j->t_ab_ddiv6[6 * i + 2]);
        ddiv tb = ddiv_make(j->t_ab_ddiv6[6 * i + 3], j->t_ab_ddiv6[6 * i + 4], j->t_ab_ddiv6[6 * i + 5]);
        ddiv t0 = ddiv_ldexp(ddiv_add(ta, tb), -1);
        ddiv ht = ddiv_ldexp(ddiv_sub(tb, ta), -1);
        double *o = j->seg_out20 + (size_t)i * 20;
        int ok = certify_edge_seg_k5(j->ctx, j->edge_id, j->P, t0, ht, o);
        if (!ok) {
            for (int m = 0; m < 20; m++) o[m] = (m == 0) ? 0.0 : -1.0;
            j->n_fail++;
        }
    }
    return NULL;
}

int s20v4_certify_edges_k5_per_seg_ddiv(const void *p, int edge_id, int P, int n_seg,
                                        const double *t_ab_ddiv6, int n_threads,
                                        double *seg_out20) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    if (n_threads < 1) n_threads = 1;
    if (n_threads > n_seg) n_threads = (n_seg > 0) ? n_seg : 1;
    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 16 * 1024 * 1024);
    pthread_t *ths = (pthread_t *)malloc((size_t)n_threads * sizeof(pthread_t));
    s20v4_edge_k5_job_t *jobs = (s20v4_edge_k5_job_t *)malloc((size_t)n_threads * sizeof(s20v4_edge_k5_job_t));
    for (int t = 0; t < n_threads; t++) {
        jobs[t] = (s20v4_edge_k5_job_t){ctx, edge_id, P, n_seg, t, n_threads, t_ab_ddiv6, seg_out20, 0};
        pthread_create(&ths[t], &attr, s20v4_edge_k5_worker, &jobs[t]);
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

