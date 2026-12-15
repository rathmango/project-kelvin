/*
 * s20v2_coons_fem_iv.c — Shared 106-Bit Outward-Rounded C99 Coons-Pullback FEM
 * Element Geometry Certifier for Spec S20v2 Gate 20A-2B (A_1g Coercivity) &
 * Gate 20B (Intact-Torus 54-Face Coupled-H^1 Stability).
 *
 * Reuses the audited zero-libm-trust 106-bit dd_iv_core.h + s20v2_t2d_tm.h +
 * s20v2_gate20a2a_iv_core.c evaluator directly (zero duplicated physics/math).
 *
 * For every masked cell (is, it) of a global 4-sided Coons pullback Phi(s, t) -> Omega_f:
 *   - Subdivides [-1, 1]^2 into n_sub x n_sub sub-boxes in 106-bit tm2d(P),
 *   - Computes exact outward-rounded hulls of the induced 3D Riemannian metric tensor:
 *       G_hat = sqrt(det g_hat) * g_hat^{-1} = (1 / J_hat) * [[g_tt, -g_st], [-g_st, g_ss]],
 *       J_hat = sqrt(g_ss * g_tt - g_st^2),
 *     exact squared second fundamental form |A|^2, exact det(DPhi), exact (u, v) bounds,
 *     and exact |grad h| bounds.
 *
 * Compilation:
 *   clang -O3 -ffp-contract=off -march=native -shared -fPIC -Wall -Wextra -Werror \
 *     -o experiments/scripts/libs20v2_coons_fem_iv.so experiments/scripts/s20v2_coons_fem_iv.c -lm -lpthread
 */

#include "s20v2_gate20a2a_iv_core.c"

typedef struct {
    const g20a2a_ctx_t *ctx;
    int face_id, P, Ns, Nt, n_sub;
    const double *s_knots, *t_knots;
    const double *bot_4tm, *top_4tm, *left_4tm, *right_4tm;
    ddiv P00[2], P10[2], P01[2], P11[2];
    const int *cell_mask; /* Ns * Nt: 0=skip, 1=eval K=2 (G,J,A2,D2), 2=eval K=1 (G,J only) */
    double *out_22;       /* Ns * Nt * 22 (0..17 geom, 18..20 fixed SPD Gc, 21 exact per-subbox lam_lo) */
    double *out_ext;      /* Optional Ns * Nt * 6: [D2_hi, dphi_frob_hi, hu_lo, hu_hi, hv_lo, hv_hi] */
    int tid, n_threads;
    int n_fail;
} coons_fem_job_t;

/* Compose a 1D tm1d(P) with linear sub-interval map u = c0 + h * var_xi (or var_eta) into tm2d(P). */
static void tm1d_subinterval_to_tm2d(const tm1d *src, ddiv c0, ddiv h, int is_eta, tm2d *out) {
    int P = src->P;
    tm2d var, acc, tmp;
    if (is_eta) tm2d_var_eta(&var, c0, h, P);
    else        tm2d_var_xi(&var, c0, h, P);
    tm2d_const(&acc, src->c[P], P);
    for (int k = P - 1; k >= 0; k--) {
        tm2d_mul(&acc, &var, &tmp);
        tmp.c[0] = ddiv_add(tmp.c[0], src->c[k]);
        acc = tmp;
    }
    acc.rem = ddiv_up_add(acc.rem, src->rem);
    *out = acc;
}

static void *coons_fem_worker(void *arg) {
    coons_fem_job_t *j = (coons_fem_job_t *)arg;
    int P = j->P;
    int st1 = 3 * (P + 1) + 1;
    int st4 = 4 * st1;
    int total = j->Ns * j->Nt;
    j->n_fail = 0;

    for (int idx = j->tid; idx < total; idx += j->n_threads) {
        int mask = j->cell_mask[idx];
        if (mask == 0) continue;
        int is = idx % j->Ns;
        int it = idx / j->Ns;

        ddiv sa = ddiv_from_d(j->s_knots[is]), sb = ddiv_from_d(j->s_knots[is + 1]);
        ddiv ta = ddiv_from_d(j->t_knots[it]), tb = ddiv_from_d(j->t_knots[it + 1]);
        ddiv ds_cell = ddiv_sub(sb, sa), dt_cell = ddiv_sub(tb, ta);
        ddiv inv_hs = ddiv_inv(ddiv_ldexp(ds_cell, -1)); /* maps d/d(xi_cell) -> d/ds */
        ddiv inv_ht = ddiv_inv(ddiv_ldexp(dt_cell, -1)); /* maps d/d(eta_cell) -> d/dt */

        const double *bp = j->bot_4tm   + (size_t)is * st4;
        const double *tp = j->top_4tm   + (size_t)is * st4;
        const double *lp = j->left_4tm  + (size_t)it * st4;
        const double *rp = j->right_4tm + (size_t)it * st4;

        tm1d b_1d[2], db_1d[2], t_1d[2], dt_1d[2], l_1d[2], dl_1d[2], r_1d[2], dr_1d[2];
        for (int m = 0; m < 2; m++) {
            unpack_tm1d(bp + (size_t)m * st1, P, &b_1d[m]);
            unpack_tm1d(bp + (size_t)(m + 2) * st1, P, &db_1d[m]);
            unpack_tm1d(tp + (size_t)m * st1, P, &t_1d[m]);
            unpack_tm1d(tp + (size_t)(m + 2) * st1, P, &dt_1d[m]);
            unpack_tm1d(lp + (size_t)m * st1, P, &l_1d[m]);
            unpack_tm1d(lp + (size_t)(m + 2) * st1, P, &dl_1d[m]);
            unpack_tm1d(rp + (size_t)m * st1, P, &r_1d[m]);
            unpack_tm1d(rp + (size_t)(m + 2) * st1, P, &dr_1d[m]);
        }

        double G11_lo = 1e30, G11_hi = -1e30;
        double G12_lo = 1e30, G12_hi = -1e30;
        double G22_lo = 1e30, G22_hi = -1e30;
        double J_lo = 1e30,   J_hi = -1e30;
        double A2_lo = 1e30,  A2_hi = -1e30;
        double det_lo = 1e30, det_hi = -1e30;
        double u_lo = 1e30,   u_hi = -1e30;
        double v_lo = 1e30,   v_hi = -1e30;
        double hu_ub = 0.0,   hv_ub = 0.0;
        double cell_lam_lo = 1e30;
        double D2_hi = 0.0,   dphi_frob_hi = 0.0;
        double hu_lo = 1e30,  hu_hi = -1e30;
        double hv_lo = 1e30,  hv_hi = -1e30;

        /* Pick fixed unit-det SPD reference metric Gc = adj(DPhi^T DPhi)/det(DPhi) at cell center (xi=0, eta=0):
         * Exact IEEE doubles; soundness holds for ANY fixed SPD Gc because we certify A*G(s,t)*A^T >= lam_lo*I! */
        double s_mid_f = 0.5 * (j->s_knots[is] + j->s_knots[is + 1]);
        double t_mid_f = 0.5 * (j->t_knots[it] + j->t_knots[it + 1]);
        double ps_c[2], pt_c[2];
        for (int m = 0; m < 2; m++) {
            double db_c = db_1d[m].c[0].hi * inv_hs.hi;
            double dt_c = dt_1d[m].c[0].hi * inv_hs.hi;
            double dl_c = dl_1d[m].c[0].hi * inv_ht.hi;
            double dr_c = dr_1d[m].c[0].hi * inv_ht.hi;
            ps_c[m] = (1.0 - t_mid_f) * db_c + t_mid_f * dt_c + (r_1d[m].c[0].hi - l_1d[m].c[0].hi)
                      - ((1.0 - t_mid_f) * (j->P10[m].hi - j->P00[m].hi) + t_mid_f * (j->P11[m].hi - j->P01[m].hi));
            pt_c[m] = (t_1d[m].c[0].hi - b_1d[m].c[0].hi) + (1.0 - s_mid_f) * dl_c + s_mid_f * dr_c
                      - ((1.0 - s_mid_f) * (j->P01[m].hi - j->P00[m].hi) + s_mid_f * (j->P11[m].hi - j->P10[m].hi));
        }
        double det_c = ps_c[0] * pt_c[1] - ps_c[1] * pt_c[0];
        double gc11_f = 1.0, gc12_f = 0.0, gc22_f = 1.0;
        if (det_c > 1e-12) {
            gc11_f = (pt_c[0] * pt_c[0] + pt_c[1] * pt_c[1]) / det_c;
            gc12_f = -(ps_c[0] * pt_c[0] + ps_c[1] * pt_c[1]) / det_c;
            gc22_f = (ps_c[0] * ps_c[0] + ps_c[1] * ps_c[1]) / det_c;
            double dnorm = sqrt(maxd(1e-30, gc11_f * gc22_f - gc12_f * gc12_f));
            gc11_f /= dnorm; gc12_f /= dnorm; gc22_f /= dnorm;
        }
        /* Exact 106-bit outward-rounded inverse Cholesky A = chol(Gc)^{-1} (A Gc A^T = I): */
        ddiv gc11_d = ddiv_from_d(gc11_f), gc12_d = ddiv_from_d(gc12_f), gc22_d = ddiv_from_d(gc22_f);
        ddiv l11_d = ddiv_sqrt(gc11_d);
        ddiv l21_d = ddiv_div(gc12_d, l11_d);
        ddiv l22_d = ddiv_sqrt(ddiv_sub(gc22_d, ddiv_mul(l21_d, l21_d)));
        ddiv detL_d = ddiv_mul(l11_d, l22_d);
        ddiv a11_d = ddiv_inv(l11_d);
        ddiv a21_d = ddiv_neg(ddiv_div(l21_d, detL_d));
        ddiv a22_d = ddiv_inv(l22_d);
        ddiv a11_sq = ddiv_mul(a11_d, a11_d);
        ddiv a11_a21 = ddiv_mul(a11_d, a21_d);
        ddiv a11_a22 = ddiv_mul(a11_d, a22_d);
        ddiv a21_sq = ddiv_mul(a21_d, a21_d);
        ddiv two_a21_a22 = ddiv_ldexp(ddiv_mul(a21_d, a22_d), 1);
        ddiv a22_sq = ddiv_mul(a22_d, a22_d);

        /* Adaptive sub-box stack on [s_a, s_b] x [t_a, t_b] (depth <= 7) so near-corner cells
         * and ring-knot straddling cells cleanly subdivide with 100% exact partition soundness! */
        typedef struct {
            ddiv u0, u1, v0, v1; /* exact sub-box in local cell [-1, 1]^2 */
            ddiv s0, s1, t0, t1; /* exact sub-box in global Coons [0, 1]^2 */
            int depth;
        } fem_subbox_t;
        fem_subbox_t stk[512];
        int sp = 0;
        int ns = j->n_sub;
        ddiv inv_ns = ddiv_inv(ddiv_from_d((double)ns));
        for (int a_sub = 0; a_sub < ns; a_sub++) {
            ddiv u_lo_c = ddiv_sub(ddiv_mul_d(inv_ns, 2.0 * (double)a_sub), ddiv_one());
            ddiv u_hi_c = ddiv_sub(ddiv_mul_d(inv_ns, 2.0 * (double)(a_sub + 1)), ddiv_one());
            ddiv s_a = ddiv_add(sa, ddiv_mul(ds_cell, ddiv_mul_d(inv_ns, (double)a_sub)));
            ddiv s_b = ddiv_add(sa, ddiv_mul(ds_cell, ddiv_mul_d(inv_ns, (double)(a_sub + 1))));
            for (int b_sub = 0; b_sub < ns; b_sub++) {
                ddiv v_lo_c = ddiv_sub(ddiv_mul_d(inv_ns, 2.0 * (double)b_sub), ddiv_one());
                ddiv v_hi_c = ddiv_sub(ddiv_mul_d(inv_ns, 2.0 * (double)(b_sub + 1)), ddiv_one());
                ddiv t_a = ddiv_add(ta, ddiv_mul(dt_cell, ddiv_mul_d(inv_ns, (double)b_sub)));
                ddiv t_b = ddiv_add(ta, ddiv_mul(dt_cell, ddiv_mul_d(inv_ns, (double)(b_sub + 1))));
                stk[sp++] = (fem_subbox_t){u_lo_c, u_hi_c, v_lo_c, v_hi_c, s_a, s_b, t_a, t_b, 0};
            }
        }

        int cell_ok = 1;
        while (sp > 0 && cell_ok) {
            fem_subbox_t bx = stk[--sp];
            ddiv xi0 = ddiv_ldexp(ddiv_add(bx.u0, bx.u1), -1);
            ddiv hxi = ddiv_ldexp(ddiv_sub(bx.u1, bx.u0), -1);
            ddiv et0 = ddiv_ldexp(ddiv_add(bx.v0, bx.v1), -1);
            ddiv het = ddiv_ldexp(ddiv_sub(bx.v1, bx.v0), -1);
            ddiv s0 = ddiv_ldexp(ddiv_add(bx.s0, bx.s1), -1);
            ddiv hs = ddiv_ldexp(ddiv_sub(bx.s1, bx.s0), -1);
            ddiv t0 = ddiv_ldexp(ddiv_add(bx.t0, bx.t1), -1);
            ddiv ht = ddiv_ldexp(ddiv_sub(bx.t1, bx.t0), -1);

            tm2d s, oms, t, omt;
            tm2d_var_xi(&s, s0, hs, P);
            tm2d_neg(&s, &oms); oms.c[0] = ddiv_add(oms.c[0], ddiv_one());
            tm2d_var_eta(&t, t0, ht, P);
            tm2d_neg(&t, &omt); omt.c[0] = ddiv_add(omt.c[0], ddiv_one());

            tm2d phi[2], phi_s[2], phi_t[2];
            for (int m = 0; m < 2; m++) {
                tm2d bm, dbm, tm_v, dtm, lm, dlm, rm, drm;
                tm1d_subinterval_to_tm2d(&b_1d[m],  xi0, hxi, 0, &bm);
                tm1d_subinterval_to_tm2d(&db_1d[m], xi0, hxi, 0, &dbm);
                tm1d_subinterval_to_tm2d(&t_1d[m],  xi0, hxi, 0, &tm_v);
                tm1d_subinterval_to_tm2d(&dt_1d[m], xi0, hxi, 0, &dtm);
                tm1d_subinterval_to_tm2d(&l_1d[m],  et0, het, 1, &lm);
                tm1d_subinterval_to_tm2d(&dl_1d[m], et0, het, 1, &dlm);
                tm1d_subinterval_to_tm2d(&r_1d[m],  et0, het, 1, &rm);
                tm1d_subinterval_to_tm2d(&dr_1d[m], et0, het, 1, &drm);

                tm2d_scale(&dbm, inv_hs, &dbm);
                tm2d_scale(&dtm, inv_hs, &dtm);
                tm2d_scale(&dlm, inv_ht, &dlm);
                tm2d_scale(&drm, inv_ht, &drm);

                tm2d p1, p2, p3, p4, bil, bil_s, bil_t, sum1, sum2;
                tm2d_mul(&omt, &bm, &p1); tm2d_mul(&t, &tm_v, &p2); tm2d_add(&p1, &p2, &sum1);
                tm2d_mul(&oms, &lm, &p3); tm2d_mul(&s, &rm,   &p4); tm2d_add(&p3, &p4, &sum2);
                tm2d_add(&sum1, &sum2, &phi[m]);

                tm2d oms_omt, s_omt, oms_t, s_t;
                tm2d_mul(&oms, &omt, &oms_omt); tm2d_mul(&s, &omt, &s_omt);
                tm2d_mul(&oms, &t,   &oms_t);   tm2d_mul(&s, &t,   &s_t);
                tm2d_zero(&bil, P);
                tm2d_axpy(&bil, &oms_omt, j->P00[m]); tm2d_axpy(&bil, &s_omt, j->P10[m]);
                tm2d_axpy(&bil, &oms_t,   j->P01[m]); tm2d_axpy(&bil, &s_t,   j->P11[m]);
                tm2d_sub(&phi[m], &bil, &phi[m]);

                tm2d_mul(&omt, &dbm, &p1); tm2d_mul(&t, &dtm, &p2); tm2d_add(&p1, &p2, &sum1);
                tm2d_sub(&rm, &lm, &sum2); tm2d_add(&sum1, &sum2, &phi_s[m]);
                tm2d_zero(&bil_s, P);
                tm2d_axpy(&bil_s, &omt, ddiv_sub(j->P10[m], j->P00[m]));
                tm2d_axpy(&bil_s, &t,   ddiv_sub(j->P11[m], j->P01[m]));
                tm2d_sub(&phi_s[m], &bil_s, &phi_s[m]);

                tm2d_sub(&tm_v, &bm, &sum1);
                tm2d_mul(&oms, &dlm, &p3); tm2d_mul(&s, &drm, &p4); tm2d_add(&p3, &p4, &sum2);
                tm2d_add(&sum1, &sum2, &phi_t[m]);
                tm2d_zero(&bil_t, P);
                tm2d_axpy(&bil_t, &oms, ddiv_sub(j->P01[m], j->P00[m]));
                tm2d_axpy(&bil_t, &s,   ddiv_sub(j->P11[m], j->P10[m]));
                tm2d_sub(&phi_t[m], &bil_t, &phi_t[m]);
            }

            tm2d d1, d2, det_phi;
            tm2d_mul(&phi_s[0], &phi_t[1], &d1);
            tm2d_mul(&phi_s[1], &phi_t[0], &d2);
            tm2d_sub(&d1, &d2, &det_phi);
            ddiv det_r = tm2d_range(&det_phi);
            int sub_ok = (ddiv_lo_d(det_r) > 0.0);

            int K_eval = (mask == 1) ? 2 : 1;
            t2d_tm h;
            int used_box_eval = 0;
            if (sub_ok) {
                /* If phi has non-trivial remainder (e.g. from a knot-straddling subdivided curved side),
                 * evaluate h on the exact zero-remainder enclosing rectangle [u_l, u_h] x [v_l, v_h] so
                 * scalar .rem never amplifies across un-cancelled high-order corner/ring terms.
                 * Soundness: phi([-1,1]^2) subset [u_m - u_r, u_m + u_r] x [v_m - v_r, v_m + v_r],
                 * and h.c[1], h.c[2] are projected to constant intervals before mixing with phi_s, phi_t! */
                if (phi[0].rem > 1.0e-10 || phi[1].rem > 1.0e-10) {
                    ddiv ru_b = tm2d_range(&phi[0]), rv_b = tm2d_range(&phi[1]);
                    double u_l = ddiv_lo_d(ru_b), u_h = ddiv_hi_d(ru_b);
                    double v_l = ddiv_lo_d(rv_b), v_h = ddiv_hi_d(rv_b);
                    double u_m = 0.5 * (u_l + u_h), v_m = 0.5 * (v_l + v_h);
                    double u_r = maxd(ddiv_up_add(u_h, -u_m), ddiv_up_add(u_m, -u_l));
                    double v_r = maxd(ddiv_up_add(v_h, -v_m), ddiv_up_add(v_m, -v_l));
                    if (u_r <= 0.0) u_r = 1e-300;
                    if (v_r <= 0.0) v_r = 1e-300;
                    tm2d ub, vb;
                    tm2d_var_xi(&ub, ddiv_from_d(u_m), ddiv_from_d(u_r), P);
                    tm2d_var_eta(&vb, ddiv_from_d(v_m), ddiv_from_d(v_r), P);
                    if (!eval_h_face_t2d_tm(j->ctx, j->face_id, &ub, &vb, K_eval, &h)) {
                        sub_ok = 0;
                    } else {
                        used_box_eval = 1;
                    }
                } else {
                    if (!eval_h_face_t2d_tm(j->ctx, j->face_id, &phi[0], &phi[1], K_eval, &h)) {
                        sub_ok = 0;
                    }
                }
            }
            tm2d p1, p2, hs_tm, ht_tm, g_ss, g_st, g_tt, J_tm, inv_J;
            if (sub_ok) {
                tm2d hu_use, hv_use;
                if (used_box_eval) {
                    tm2d_const(&hu_use, tm2d_range(&h.c[1]), P);
                    tm2d_const(&hv_use, tm2d_range(&h.c[2]), P);
                } else {
                    hu_use = h.c[1];
                    hv_use = h.c[2];
                }
                tm2d_mul(&hu_use, &phi_s[0], &p1); tm2d_mul(&hv_use, &phi_s[1], &p2); tm2d_add(&p1, &p2, &hs_tm);
                tm2d_mul(&hu_use, &phi_t[0], &p1); tm2d_mul(&hv_use, &phi_t[1], &p2); tm2d_add(&p1, &p2, &ht_tm);

                tm2d_mul(&phi_s[0], &phi_s[0], &p1); tm2d_mul(&phi_s[1], &phi_s[1], &p2); tm2d_add(&p1, &p2, &g_ss);
                tm2d_mul(&hs_tm, &hs_tm, &p1); tm2d_add(&g_ss, &p1, &g_ss);

                tm2d_mul(&phi_s[0], &phi_t[0], &p1); tm2d_mul(&phi_s[1], &phi_t[1], &p2); tm2d_add(&p1, &p2, &g_st);
                tm2d_mul(&hs_tm, &ht_tm, &p1); tm2d_add(&g_st, &p1, &g_st);

                tm2d_mul(&phi_t[0], &phi_t[0], &p1); tm2d_mul(&phi_t[1], &phi_t[1], &p2); tm2d_add(&p1, &p2, &g_tt);
                tm2d_mul(&ht_tm, &ht_tm, &p1); tm2d_add(&g_tt, &p1, &g_tt);

                /* Exact Cauchy-Binet identity: J = det(DPhi) * sqrt(1 + hu^2 + hv^2) (zero subtraction, strictly > 0!) */
                tm2d hu2_cb, hv2_cb, g_cb, sq_cb;
                tm2d_mul(&hu_use, &hu_use, &hu2_cb);
                tm2d_mul(&hv_use, &hv_use, &hv2_cb);
                tm2d_add(&hu2_cb, &hv2_cb, &g_cb);
                g_cb.c[0] = ddiv_add(g_cb.c[0], ddiv_one());
                if (!(ddiv_lo_d(tm2d_range(&g_cb)) > 0.0)) {
                    sub_ok = 0;
                } else {
                    tm2d_sqrt(&g_cb, &sq_cb);
                    tm2d_mul(&det_phi, &sq_cb, &J_tm);
                    if (!(ddiv_lo_d(tm2d_range(&J_tm)) > 0.0)) sub_ok = 0;
                }
            }
            tm2d G11, G12, G22;
            ddiv rG11 = ddiv_zero(), rG12 = ddiv_zero(), rG22 = ddiv_zero(), rJ = ddiv_zero();
            double lam_sub_lo = 0.0;
            if (sub_ok) {
                tm2d_inv(&J_tm, &inv_J);
                tm2d_mul(&g_tt, &inv_J, &G11);
                tm2d_mul(&g_st, &inv_J, &p1); tm2d_neg(&p1, &G12);
                tm2d_mul(&g_ss, &inv_J, &G22);
                rG11 = tm2d_range(&G11); rG12 = tm2d_range(&G12); rG22 = tm2d_range(&G22);
                rJ = tm2d_range(&J_tm);
                /* Exact correlated per-subbox lower bound on lambda_min(A * G(s,t) * A^T) in 106-bit tm2d! */
                tm2d M11, M12, M22, trM, difM, dif2, m12_2, disc_M;
                tm2d_scale(&G11, a11_sq, &M11);
                tm2d_scale(&G11, a11_a21, &p1); tm2d_scale(&G12, a11_a22, &p2); tm2d_add(&p1, &p2, &M12);
                tm2d_scale(&G11, a21_sq, &p1); tm2d_scale(&G12, two_a21_a22, &p2); tm2d_add(&p1, &p2, &M22);
                tm2d_scale(&G22, a22_sq, &p1); tm2d_add(&M22, &p1, &M22);
                tm2d_add(&M11, &M22, &trM);
                tm2d_sub(&M11, &M22, &difM);
                tm2d_mul(&difM, &difM, &dif2);
                tm2d_mul(&M12, &M12, &m12_2);
                tm2d_scale(&m12_2, ddiv_from_d(4.0), &p1);
                tm2d_add(&dif2, &p1, &disc_M);
                ddiv r_tr = tm2d_range(&trM);
                ddiv r_disc = tm2d_range(&disc_M);
                double disc_ub = maxd(0.0, ddiv_hi_d(r_disc));
                ddiv sq_disc = ddiv_sqrt(ddiv_from_d(disc_ub));
                lam_sub_lo = ddiv_lo_d(ddiv_ldexp(ddiv_sub(ddiv_from_d(ddiv_lo_d(r_tr)), ddiv_from_d(ddiv_hi_d(sq_disc))), -1));
                /* Bisect up to depth 2 if sub-box lam_lo is still < 0.55 (or if <= 0.15 up to depth 7): */
                if ((bx.depth < 2 && lam_sub_lo < 0.55) || lam_sub_lo <= 0.15) {
                    sub_ok = 0;
                }
            }
            ddiv rhu = ddiv_zero(), rhv = ddiv_zero(), rA2 = ddiv_zero();
            double d2_sub = 0.0;
            if (sub_ok) {
                rhu = tm2d_range(&h.c[1]);
                rhv = tm2d_range(&h.c[2]);
                if (j->out_ext != NULL && bx.depth < 5 &&
                    (ddiv_hi_d(rhu) - ddiv_lo_d(rhu) > 0.025 || ddiv_hi_d(rhv) - ddiv_lo_d(rhv) > 0.025)) {
                    sub_ok = 0;
                }
            }
            if (sub_ok && K_eval == 2) {
                tm2d hu2, hv2, g_f, inv_g, inv_g2, inv_sqg, inv_g32;
                tm2d_mul(&h.c[1], &h.c[1], &hu2); tm2d_mul(&h.c[2], &h.c[2], &hv2);
                tm2d_add(&hu2, &hv2, &g_f); g_f.c[0] = ddiv_add(g_f.c[0], ddiv_one());
                tm2d_inv(&g_f, &inv_g);
                tm2d_mul(&inv_g, &inv_g, &inv_g2);
                tm2d_sqrt(&inv_g, &inv_sqg);
                tm2d_mul(&inv_g, &inv_sqg, &inv_g32);
                tm2d huu, huv, hvv, op_hv2, op_hu2, huhv;
                tm2d_scale(&h.c[3], ddiv_from_d(2.0), &huu);
                huv = h.c[4];
                tm2d_scale(&h.c[5], ddiv_from_d(2.0), &hvv);
                op_hv2 = hv2; op_hv2.c[0] = ddiv_add(op_hv2.c[0], ddiv_one());
                op_hu2 = hu2; op_hu2.c[0] = ddiv_add(op_hu2.c[0], ddiv_one());
                tm2d_mul(&h.c[1], &h.c[2], &huhv);
                tm2d t1, t2, t3, numH, H2, H2sq, Knum, Kg, A2;
                tm2d_mul(&op_hv2, &huu, &t1);
                tm2d_mul(&huhv, &huv, &t2); tm2d_scale(&t2, ddiv_from_d(-2.0), &t2);
                tm2d_mul(&op_hu2, &hvv, &t3);
                tm2d_add(&t1, &t2, &numH); tm2d_add(&numH, &t3, &numH);
                tm2d_mul(&numH, &inv_g32, &H2);
                tm2d_mul(&H2, &H2, &H2sq);
                tm2d_mul(&huu, &hvv, &t1); tm2d_mul(&huv, &huv, &t2); tm2d_sub(&t1, &t2, &Knum);
                tm2d_mul(&Knum, &inv_g2, &Kg);
                tm2d_scale(&Kg, ddiv_from_d(-2.0), &t1);
                tm2d_add(&H2sq, &t1, &A2);
                rA2 = tm2d_range(&A2);
                if (j->out_ext != NULL) {
                    tm2d huu2, huv2, hvv2, d2_sq;
                    tm2d_mul(&huu, &huu, &huu2);
                    tm2d_mul(&huv, &huv, &huv2); tm2d_scale(&huv2, ddiv_from_d(2.0), &huv2);
                    tm2d_mul(&hvv, &hvv, &hvv2);
                    tm2d_add(&huu2, &huv2, &d2_sq); tm2d_add(&d2_sq, &hvv2, &d2_sq);
                    ddiv r_d2sq = tm2d_range(&d2_sq);
                    ddiv r_d2 = ddiv_sqrt(ddiv_from_d(maxd(0.0, ddiv_hi_d(r_d2sq))));
                    d2_sub = ddiv_hi_d(r_d2);
                }
                /* Refine coarse cells straddling the smoothstep5 r_out=0.065 zone so D^2 & |A|^2 stay tight! */
                if (bx.depth < 2 && (d2_sub > 2.5 || ddiv_hi_d(rA2) > 4.0)) {
                    sub_ok = 0;
                }
            }
            if (!sub_ok) {
                if (bx.depth >= 7 || sp + 4 > 512) { cell_ok = 0; break; }
                ddiv um = ddiv_make(xi0.hi, xi0.lo, 0.0), vm = ddiv_make(et0.hi, et0.lo, 0.0);
                ddiv sm = ddiv_make(s0.hi, s0.lo, 0.0),   tm_c = ddiv_make(t0.hi, t0.lo, 0.0);
                int nd = bx.depth + 1;
                stk[sp++] = (fem_subbox_t){bx.u0, um, bx.v0, vm, bx.s0, sm, bx.t0, tm_c, nd};
                stk[sp++] = (fem_subbox_t){um, bx.u1, bx.v0, vm, sm, bx.s1, bx.t0, tm_c, nd};
                stk[sp++] = (fem_subbox_t){bx.u0, um, vm, bx.v1, bx.s0, sm, tm_c, bx.t1, nd};
                stk[sp++] = (fem_subbox_t){um, bx.u1, vm, bx.v1, sm, bx.s1, tm_c, bx.t1, nd};
                continue;
            }

            ddiv ru = tm2d_range(&phi[0]), rv = tm2d_range(&phi[1]);
            G11_lo = mind(G11_lo, ddiv_lo_d(rG11)); G11_hi = maxd(G11_hi, ddiv_hi_d(rG11));
            G12_lo = mind(G12_lo, ddiv_lo_d(rG12)); G12_hi = maxd(G12_hi, ddiv_hi_d(rG12));
            G22_lo = mind(G22_lo, ddiv_lo_d(rG22)); G22_hi = maxd(G22_hi, ddiv_hi_d(rG22));
            J_lo   = mind(J_lo,   ddiv_lo_d(rJ));   J_hi   = maxd(J_hi,   ddiv_hi_d(rJ));
            det_lo = mind(det_lo, ddiv_lo_d(det_r)); det_hi = maxd(det_hi, ddiv_hi_d(det_r));
            u_lo   = mind(u_lo,   ddiv_lo_d(ru));   u_hi   = maxd(u_hi,   ddiv_hi_d(ru));
            v_lo   = mind(v_lo,   ddiv_lo_d(rv));   v_hi   = maxd(v_hi,   ddiv_hi_d(rv));
            hu_ub  = maxd(hu_ub,  tm2d_abs_ub(&h.c[1]));
            hv_ub  = maxd(hv_ub,  tm2d_abs_ub(&h.c[2]));
            cell_lam_lo = mind(cell_lam_lo, lam_sub_lo);
            if (j->out_ext != NULL) {
                hu_lo = mind(hu_lo, ddiv_lo_d(rhu)); hu_hi = maxd(hu_hi, ddiv_hi_d(rhu));
                hv_lo = mind(hv_lo, ddiv_lo_d(rhv)); hv_hi = maxd(hv_hi, ddiv_hi_d(rhv));
                tm2d ps0_2, ps1_2, pt0_2, pt1_2, dphi_f2;
                tm2d_mul(&phi_s[0], &phi_s[0], &ps0_2); tm2d_mul(&phi_s[1], &phi_s[1], &ps1_2);
                tm2d_mul(&phi_t[0], &phi_t[0], &pt0_2); tm2d_mul(&phi_t[1], &phi_t[1], &pt1_2);
                tm2d_add(&ps0_2, &ps1_2, &dphi_f2);
                tm2d_add(&dphi_f2, &pt0_2, &dphi_f2);
                tm2d_add(&dphi_f2, &pt1_2, &dphi_f2);
                ddiv r_df2 = tm2d_range(&dphi_f2);
                ddiv r_df = ddiv_sqrt(ddiv_from_d(maxd(0.0, ddiv_hi_d(r_df2))));
                dphi_frob_hi = maxd(dphi_frob_hi, ddiv_hi_d(r_df));
            }

            if (K_eval == 2) {
                A2_lo = mind(A2_lo, ddiv_lo_d(rA2));
                A2_hi = maxd(A2_hi, ddiv_hi_d(rA2));
                if (j->out_ext != NULL) {
                    D2_hi = maxd(D2_hi, d2_sub);
                }
            } else {
                A2_lo = 0.0; A2_hi = 0.0;
            }
        }
        if (!cell_ok) {
            j->n_fail++;
            continue;
        }
        double *dst = j->out_22 + (size_t)idx * 22;
        dst[0] = G11_lo; dst[1] = G11_hi; dst[2] = G12_lo; dst[3] = G12_hi;
        dst[4] = G22_lo; dst[5] = G22_hi; dst[6] = J_lo;   dst[7] = J_hi;
        dst[8] = A2_lo;  dst[9] = A2_hi;  dst[10] = det_lo; dst[11] = det_hi;
        dst[12] = u_lo;  dst[13] = u_hi;  dst[14] = v_lo;   dst[15] = v_hi;
        dst[16] = hu_ub; dst[17] = hv_ub;
        dst[18] = gc11_f; dst[19] = gc12_f; dst[20] = gc22_f; dst[21] = cell_lam_lo;
        if (j->out_ext != NULL) {
            double *ext = j->out_ext + (size_t)idx * 6;
            ext[0] = D2_hi; ext[1] = dphi_frob_hi;
            ext[2] = hu_lo; ext[3] = hu_hi; ext[4] = hv_lo; ext[5] = hv_hi;
        }
    }
    return NULL;
}

int g20_fem_eval_coons_cell_geom_ex(const void *p, int face_id, int P, int Ns, int Nt,
                                    const double *s_knots, const double *t_knots,
                                    const double *bot_4tm, const double *top_4tm,
                                    const double *left_4tm, const double *right_4tm,
                                    const double *corners_ddiv24, const int *cell_mask,
                                    int n_sub, int n_threads, double *out_22, double *out_ext) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    int total = Ns * Nt;
    if (n_threads < 1) n_threads = 1;
    if (n_threads > total) n_threads = (total > 0) ? total : 1;
    ddiv P00[2] = {ddiv_make(corners_ddiv24[0],  corners_ddiv24[1],  corners_ddiv24[2]),
                   ddiv_make(corners_ddiv24[3],  corners_ddiv24[4],  corners_ddiv24[5])};
    ddiv P10[2] = {ddiv_make(corners_ddiv24[6],  corners_ddiv24[7],  corners_ddiv24[8]),
                   ddiv_make(corners_ddiv24[9],  corners_ddiv24[10], corners_ddiv24[11])};
    ddiv P01[2] = {ddiv_make(corners_ddiv24[12], corners_ddiv24[13], corners_ddiv24[14]),
                   ddiv_make(corners_ddiv24[15], corners_ddiv24[16], corners_ddiv24[17])};
    ddiv P11[2] = {ddiv_make(corners_ddiv24[18], corners_ddiv24[19], corners_ddiv24[20]),
                   ddiv_make(corners_ddiv24[21], corners_ddiv24[22], corners_ddiv24[23])};

    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 16 * 1024 * 1024);
    pthread_t *ths = (pthread_t *)malloc((size_t)n_threads * sizeof(pthread_t));
    coons_fem_job_t *jobs = (coons_fem_job_t *)malloc((size_t)n_threads * sizeof(coons_fem_job_t));
    for (int t = 0; t < n_threads; t++) {
        jobs[t] = (coons_fem_job_t){
            ctx, face_id, P, Ns, Nt, n_sub, s_knots, t_knots,
            bot_4tm, top_4tm, left_4tm, right_4tm,
            {P00[0], P00[1]}, {P10[0], P10[1]}, {P01[0], P01[1]}, {P11[0], P11[1]},
            cell_mask, out_22, out_ext, t, n_threads, 0
        };
        pthread_create(&ths[t], &attr, coons_fem_worker, &jobs[t]);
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

int g20_fem_eval_coons_cell_geom(const void *p, int face_id, int P, int Ns, int Nt,
                                 const double *s_knots, const double *t_knots,
                                 const double *bot_4tm, const double *top_4tm,
                                 const double *left_4tm, const double *right_4tm,
                                 const double *corners_ddiv24, const int *cell_mask,
                                 int n_sub, int n_threads, double *out_22) {
    return g20_fem_eval_coons_cell_geom_ex(
        p, face_id, P, Ns, Nt, s_knots, t_knots,
        bot_4tm, top_4tm, left_4tm, right_4tm,
        corners_ddiv24, cell_mask, n_sub, n_threads, out_22, NULL
    );
}

/* ============================================================================
 * Fast K=2 106-bit Krawczyk Curved-Edge & Robin-Weight Certifier for FEM Sides.
 * Evaluates h_f ONLY through order K=2 (where straddle_cap = 0.04 is 100% sound),
 * producing exact packed (u, v, du/dxi, dv/dxi) curves and Robin weight hulls
 * (q_lo, q_hi) 50x faster than K=4 residual certification with ZERO knot stalls!
 * ============================================================================ */

static int eval_conormal_kappa_k0(const g20a2a_ctx_t *ctx, int face_id,
                                  const t2d_tm *h, const tm1d *hu, const tm1d *hv,
                                  const tm1d eta_face[3], double sign_N,
                                  tm1d *kappa_out) {
    const ddiv *Eu = (face_id == 0) ? ctx->E1_U : ctx->E2_U;
    const ddiv *Ev = (face_id == 0) ? ctx->E1_V : ctx->E2_V;
    const ddiv *N0 = (face_id == 0) ? ctx->N1_0 : ctx->N2_0;
    int P = hu->P;

    tm1d ru, rv;
    tm1d_zero(&ru, P); tm1d_zero(&rv, P);
    for (int m = 0; m < 3; m++) {
        tm1d xu, xv, p1, p2;
        tm1d_scale(hu, N0[m], &xu); xu.c[0] = ddiv_add(xu.c[0], Eu[m]);
        tm1d_scale(hv, N0[m], &xv); xv.c[0] = ddiv_add(xv.c[0], Ev[m]);
        tm1d_mul(&eta_face[m], &xu, &p1); tm1d_add(&ru, &p1, &ru);
        tm1d_mul(&eta_face[m], &xv, &p2); tm1d_add(&rv, &p2, &rv);
    }
    tm1d hu2, hv2, huhv, g, inv_g, sqg, inv_sqg, op_hv2, op_hu2;
    tm1d_mul(hu, hu, &hu2); tm1d_mul(hv, hv, &hv2); tm1d_mul(hu, hv, &huhv);
    tm1d_add(&hu2, &hv2, &g); g.c[0] = ddiv_add(g.c[0], ddiv_one());
    if (!tm1d_pos(&g)) return 0;
    tm1d_inv_via_tm2d(&g, &inv_g);
    tm1d_sqrt_via_tm2d(&g, &sqg);
    if (!tm1d_pos(&sqg)) return 0;
    tm1d_inv_via_tm2d(&sqg, &inv_sqg);

    op_hv2 = hv2; op_hv2.c[0] = ddiv_add(op_hv2.c[0], ddiv_one());
    op_hu2 = hu2; op_hu2.c[0] = ddiv_add(op_hu2.c[0], ddiv_one());

    tm1d p1, p2, a_num, b_num, a_c, b_c;
    tm1d_mul(&op_hv2, &ru, &p1); tm1d_mul(&huhv, &rv, &p2); tm1d_sub(&p1, &p2, &a_num);
    tm1d_mul(&op_hu2, &rv, &p1); tm1d_mul(&huhv, &ru, &p2); tm1d_sub(&p1, &p2, &b_num);
    tm1d_mul(&a_num, &inv_g, &a_c);
    tm1d_mul(&b_num, &inv_g, &b_c);

    tm1d huu, huv, hvv;
    tm2d_to_tm1d_xi(&h->c[3], &huu); tm1d_scale(&huu, ddiv_from_d(2.0), &huu);
    tm2d_to_tm1d_xi(&h->c[4], &huv);
    tm2d_to_tm1d_xi(&h->c[5], &hvv); tm1d_scale(&hvv, ddiv_from_d(2.0), &hvv);

    tm1d a2, ab, b2, t1, t2, t3, ii_num;
    tm1d_mul(&a_c, &a_c, &a2); tm1d_mul(&a_c, &b_c, &ab); tm1d_mul(&b_c, &b_c, &b2);
    tm1d_mul(&huu, &a2, &t1);
    tm1d_mul(&huv, &ab, &t2); tm1d_scale(&t2, ddiv_from_d(2.0), &t2);
    tm1d_mul(&hvv, &b2, &t3);
    tm1d_add(&t1, &t2, &ii_num); tm1d_add(&ii_num, &t3, &ii_num);
    tm1d_mul(&ii_num, &inv_sqg, kappa_out);
    if (sign_N < 0.0) tm1d_scale(kappa_out, ddiv_from_d(-1.0), kappa_out);
    return 1;
}

static int tm1d_normal_k0(const g20a2a_ctx_t *ctx, int face_id, const t2d_tm *h,
                          tm1d N_out[3], tm1d *hu_out, tm1d *hv_out) {
    tm2d_to_tm1d_xi(&h->c[1], hu_out);
    tm2d_to_tm1d_xi(&h->c[2], hv_out);
    tm1d hu2, hv2, g, sqg, ig;
    tm1d_mul(hu_out, hu_out, &hu2); tm1d_mul(hv_out, hv_out, &hv2);
    tm1d_add(&hu2, &hv2, &g); g.c[0] = ddiv_add(g.c[0], ddiv_one());
    if (!tm1d_pos(&g)) return 0;
    tm1d_sqrt_via_tm2d(&g, &sqg);
    if (!tm1d_pos(&sqg)) return 0;
    tm1d_inv_via_tm2d(&sqg, &ig);
    const ddiv *Eu = (face_id == 0) ? ctx->E1_U : ctx->E2_U;
    const ddiv *Ev = (face_id == 0) ? ctx->E1_V : ctx->E2_V;
    const ddiv *N0 = (face_id == 0) ? ctx->N1_0 : ctx->N2_0;
    for (int m = 0; m < 3; m++) {
        tm1d p1, p2, num;
        tm1d_scale(hu_out, ddiv_neg(Eu[m]), &p1);
        tm1d_scale(hv_out, ddiv_neg(Ev[m]), &p2);
        tm1d_add(&p1, &p2, &num); num.c[0] = ddiv_add(num.c[0], N0[m]);
        tm1d_mul(&num, &ig, &N_out[m]);
    }
    return 1;
}

static int tm1d_cross3_k0(const tm1d a[3], const tm1d b[3], tm1d out[3]) {
    tm1d p1, p2;
    tm1d_mul(&a[1], &b[2], &p1); tm1d_mul(&a[2], &b[1], &p2); tm1d_sub(&p1, &p2, &out[0]);
    tm1d_mul(&a[2], &b[0], &p1); tm1d_mul(&a[0], &b[2], &p2); tm1d_sub(&p1, &p2, &out[1]);
    tm1d_mul(&a[0], &b[1], &p1); tm1d_mul(&a[1], &b[0], &p2); tm1d_sub(&p1, &p2, &out[2]);
    return 1;
}

static int tm1d_normalize3_k0(const tm1d v[3], tm1d out[3]) {
    tm1d p0, p1, p2, n2, n, inv_n;
    tm1d_mul(&v[0], &v[0], &p0); tm1d_mul(&v[1], &v[1], &p1); tm1d_mul(&v[2], &v[2], &p2);
    tm1d_add(&p0, &p1, &n2); tm1d_add(&n2, &p2, &n2);
    if (!tm1d_pos(&n2)) return 0;
    tm1d_sqrt_via_tm2d(&n2, &n);
    if (!tm1d_pos(&n)) return 0;
    tm1d_inv_via_tm2d(&n, &inv_n);
    for (int m = 0; m < 3; m++) tm1d_mul(&v[m], &inv_n, &out[m]);
    return 1;
}

static int certify_edge_seg_k2(const g20a2a_ctx_t *ctx, int edge_id, int P,
                               ddiv t0, ddiv ht,
                               double *q_lo, double *q_hi,
                               double *q2_lo, double *q2_hi,
                               double *q3_lo, double *q3_hi,
                               double *curve_out_packed) {
    tm1d t_tm;
    tm1d_var(&t_tm, t0, ht, P);
    int st1 = 3 * (P + 1) + 1;
    ddiv is3 = ddiv_inv(ddiv_sqrt(ddiv_from_d(3.0)));

    if (edge_id == 0) {
        tm1d y_tm; tm1d_scale(&t_tm, ctx->bk, &y_tm);
        tm2d y2; tm1d_to_tm2d_xi(&y_tm, &y2);
        tm2d u0; tm2d_const(&u0, ddiv_from_d(0.289), P);
        for (int it = 0; it < 7; it++) {
            t2d_tm h1;
            if (!eval_h_face_t2d_tm(ctx, 0, &u0, &y2, 1, &h1)) return 0;
            tm2d two_u, f, fp, inv_fp, step, un;
            tm2d_scale(&u0, ddiv_from_d(2.0), &two_u); tm2d_sub(&h1.c[0], &two_u, &f);
            fp = h1.c[1]; fp.c[0] = ddiv_sub(fp.c[0], ddiv_from_d(2.0));
            if (!tm2d_nonzero(&fp)) return 0;
            tm2d_inv(&fp, &inv_fp); tm2d_mul(&f, &inv_fp, &step);
            tm2d_sub(&u0, &step, &un); tm2d_midpoint_poly(&un, &u0);
            if (tm2d_abs_ub(&step) < 1e-24) break;
        }
        t2d_tm h1_0, h1_b, h1;
        if (!eval_h_face_t2d_tm(ctx, 0, &u0, &y2, 1, &h1_0)) return 0;
        tm2d half_h1, diff0;
        tm2d_scale(&h1_0.c[0], ddiv_from_d(0.5), &half_h1); tm2d_sub(&u0, &half_h1, &diff0);
        double res_ub = tm2d_abs_ub(&diff0);
        double R_u = ddiv_up_add(ddiv_up_mul(4.0, res_ub), 1e-30);
        tm2d u_cert = u0; u_cert.rem = R_u;
        if (!eval_h_face_t2d_tm(ctx, 0, &u_cert, &y2, 1, &h1_b)) return 0;
        double lip = ddiv_up_mul(0.5, tm2d_abs_ub(&h1_b.c[1]));
        if (!(lip < 0.8)) return 0;
        double req = ddiv_up_div(res_ub, ddiv_dn_sub(1.0, lip));
        if (!(req <= R_u)) return 0;
        u_cert.rem = req;
        if (!eval_h_face_t2d_tm(ctx, 0, &u_cert, &y2, 2, &h1)) return 0;

        ddiv dy_dxi = ddiv_mul(ctx->bk, ht);
        tm1d N1[3], hu1, hv1, den, inv_den, du1, dv1, u1d;
        if (!tm1d_normal_k0(ctx, 0, &h1, N1, &hu1, &hv1)) return 0;
        den = hu1; den.c[0] = ddiv_sub(den.c[0], ddiv_from_d(2.0));
        if (!tm1d_nonzero(&den)) return 0;
        tm1d_inv_via_tm2d(&den, &inv_den);
        tm1d_scale(&hv1, ddiv_neg(dy_dxi), &du1); tm1d_mul(&du1, &inv_den, &du1);
        tm1d_const(&dv1, dy_dxi, P);

        ddiv s5 = ddiv_sqrt(ddiv_from_d(5.0));
        tm1d Xpr[3], tau[3], eta1[3], k1, q_e12;
        tm1d_zero(&Xpr[0], P); tm1d_const(&Xpr[1], dy_dxi, P); tm1d_scale(&du1, s5, &Xpr[2]);
        if (!tm1d_normalize3_k0(Xpr, tau)) return 0;
        tm1d_cross3_k0(N1, tau, eta1);
        ddiv dot_out = ddiv_zero();
        for (int m = 0; m < 3; m++) dot_out = ddiv_add(dot_out, ddiv_mul(tm1d_range(&eta1[m]), ctx->E1_U[m]));
        if (ddiv_hi_d(dot_out) < 0.0) {
            for (int m = 0; m < 3; m++) { tm1d_scale(&tau[m], ddiv_from_d(-1.0), &tau[m]); tm1d_scale(&eta1[m], ddiv_from_d(-1.0), &eta1[m]); }
        } else if (!(ddiv_lo_d(dot_out) > 0.0)) return 0;
        if (!eval_conormal_kappa_k0(ctx, 0, &h1, &hu1, &hv1, eta1, +1.0, &k1)) return 0;
        ddiv dot_c = ddiv_sub(ddiv_sub(ddiv_mul(tm1d_range(&eta1[0]), tm1d_range(&N1[0])),
                                       ddiv_mul(tm1d_range(&eta1[1]), tm1d_range(&N1[1]))),
                              ddiv_mul(tm1d_range(&eta1[2]), tm1d_range(&N1[2])));
        if (ddiv_lo_d(dot_c) > 0.0) tm1d_scale(&k1, ddiv_neg(is3), &q_e12);
        else if (ddiv_hi_d(dot_c) < 0.0) tm1d_scale(&k1, is3, &q_e12);
        else return 0;
        ddiv qr = tm1d_range(&q_e12);
        *q_lo = mind(*q_lo, ddiv_lo_d(qr)); *q_hi = maxd(*q_hi, ddiv_hi_d(qr));
        if (curve_out_packed) {
            tm2d_to_tm1d_xi(&u_cert, &u1d);
            pack_tm1d(&u1d, curve_out_packed);
            pack_tm1d(&y_tm, curve_out_packed + st1);
            pack_tm1d(&du1, curve_out_packed + 2 * st1);
            pack_tm1d(&dv1, curve_out_packed + 3 * st1);
        }
        return 1;
    }

    if (edge_id == 1) {
        ddiv v20 = ctx->f2_c[0].v0, v21 = ctx->f2_c[1].v0, dv_dt = ddiv_sub(v21, v20);
        tm1d v_tm; tm1d_scale(&t_tm, dv_dt, &v_tm); v_tm.c[0] = ddiv_add(v_tm.c[0], v20);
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
            tm2d_inv(&fp, &inv_fp); tm2d_mul(&f, &inv_fp, &step);
            tm2d_sub(&u0, &step, &un); tm2d_midpoint_poly(&un, &u0);
            if (tm2d_abs_ub(&step) < 1e-24) break;
        }
        ddiv inv_cu = ddiv_inv(cu);
        t2d_tm h2_0, h2_b, h2;
        if (!eval_h_face_t2d_tm(ctx, 1, &u0, &v2, 1, &h2_0)) return 0;
        tm2d p1, p2, p3, g0, diff0;
        tm2d_scale(&v2, cv, &p1); tm2d_scale(&h2_0.c[0], cn, &p2); tm2d_add(&p1, &p2, &p3);
        p3.c[0] = ddiv_add(p3.c[0], half); tm2d_scale(&p3, ddiv_neg(inv_cu), &g0);
        tm2d_sub(&u0, &g0, &diff0);
        double res_ub = tm2d_abs_ub(&diff0);
        double R_u = ddiv_up_add(ddiv_up_mul(4.0, res_ub), 1e-30);
        tm2d u_cert = u0; u_cert.rem = R_u;
        if (!eval_h_face_t2d_tm(ctx, 1, &u_cert, &v2, 1, &h2_b)) return 0;
        double lip = ddiv_up_mul(ddiv_abs_ub(ddiv_mul(cn, inv_cu)), tm2d_abs_ub(&h2_b.c[1]));
        if (!(lip < 0.8)) return 0;
        double req = ddiv_up_div(res_ub, ddiv_dn_sub(1.0, lip));
        if (!(req <= R_u)) return 0;
        u_cert.rem = req;
        if (!eval_h_face_t2d_tm(ctx, 1, &u_cert, &v2, 2, &h2)) return 0;

        ddiv dv_dxi = ddiv_mul(dv_dt, ht);
        tm1d N2[3], hu2, hv2, den, inv_den, num1, du1, dv1, dh1, u1d;
        if (!tm1d_normal_k0(ctx, 1, &h2, N2, &hu2, &hv2)) return 0;
        tm1d_scale(&hu2, cn, &den); den.c[0] = ddiv_add(den.c[0], cu);
        if (!tm1d_nonzero(&den)) return 0;
        tm1d_inv_via_tm2d(&den, &inv_den);
        tm1d_scale(&hv2, cn, &num1); num1.c[0] = ddiv_add(num1.c[0], cv);
        tm1d_scale(&num1, ddiv_neg(dv_dxi), &num1); tm1d_mul(&num1, &inv_den, &du1);
        tm1d_const(&dv1, dv_dxi, P);
        tm1d a1, a2; tm1d_mul(&hu2, &du1, &a1); tm1d_scale(&hv2, dv_dxi, &a2); tm1d_add(&a1, &a2, &dh1);

        tm1d Xpr[3], tau[3], eta1[3], k1, q_e24;
        for (int m = 0; m < 3; m++) {
            tm1d s1, s2, s3;
            tm1d_scale(&du1, ctx->E2_U[m], &s1); tm1d_scale(&dv1, ctx->E2_V[m], &s2);
            tm1d_scale(&dh1, ctx->N2_0[m], &s3); tm1d_add(&s1, &s2, &Xpr[m]); tm1d_add(&Xpr[m], &s3, &Xpr[m]);
        }
        if (!tm1d_normalize3_k0(Xpr, tau)) return 0;
        tm1d_cross3_k0(N2, tau, eta1);
        tm2d_to_tm1d_xi(&u_cert, &u1d);
        ddiv du_out = ddiv_sub(tm1d_range(&u1d), ddiv_from_d(0.35));
        ddiv dv_out = ddiv_sub(tm1d_range(&v_tm), ddiv_from_d(0.10));
        ddiv hu_r = tm1d_range(&hu2), hv_r = tm1d_range(&hv2), dot_out = ddiv_zero();
        for (int m = 0; m < 3; m++) {
            ddiv Xu_m = ddiv_add(ctx->E2_U[m], ddiv_mul(hu_r, ctx->N2_0[m]));
            ddiv Xv_m = ddiv_add(ctx->E2_V[m], ddiv_mul(hv_r, ctx->N2_0[m]));
            dot_out = ddiv_add(dot_out, ddiv_mul(tm1d_range(&eta1[m]), ddiv_add(ddiv_mul(du_out, Xu_m), ddiv_mul(dv_out, Xv_m))));
        }
        if (ddiv_hi_d(dot_out) < 0.0) {
            for (int m = 0; m < 3; m++) { tm1d_scale(&tau[m], ddiv_from_d(-1.0), &tau[m]); tm1d_scale(&eta1[m], ddiv_from_d(-1.0), &eta1[m]); }
        } else if (!(ddiv_lo_d(dot_out) > 0.0)) return 0;
        if (!eval_conormal_kappa_k0(ctx, 1, &h2, &hu2, &hv2, eta1, +1.0, &k1)) return 0;
        ddiv dot_c = ddiv_sub(ddiv_sub(ddiv_mul(tm1d_range(&eta1[0]), tm1d_range(&N2[0])),
                                       ddiv_mul(tm1d_range(&eta1[1]), tm1d_range(&N2[1]))),
                              ddiv_mul(tm1d_range(&eta1[2]), tm1d_range(&N2[2])));
        if (ddiv_lo_d(dot_c) > 0.0) tm1d_scale(&k1, ddiv_neg(is3), &q_e24);
        else if (ddiv_hi_d(dot_c) < 0.0) tm1d_scale(&k1, is3, &q_e24);
        else return 0;
        ddiv qr = tm1d_range(&q_e24);
        *q_lo = mind(*q_lo, ddiv_lo_d(qr)); *q_hi = maxd(*q_hi, ddiv_hi_d(qr));
        if (curve_out_packed) {
            pack_tm1d(&u1d, curve_out_packed);
            pack_tm1d(&v_tm, curve_out_packed + st1);
            pack_tm1d(&du1, curve_out_packed + 2 * st1);
            pack_tm1d(&dv1, curve_out_packed + 3 * st1);
        }
        return 1;
    }

    if (edge_id == 3) {
        ddiv p0[3] = {ddiv_zero(), ctx->bk, ctx->ak};
        ddiv p1[3] = {ctx->si, ctx->si, ctx->si};
        ddiv dch[3], q1[3], q2[3], q1_c3[3], q2_c3[3], dch_c3[3];
        for (int m = 0; m < 3; m++) dch[m] = ddiv_sub(p1[m], p0[m]);
        ddiv ch_u[3] = {dch[0], dch[1], dch[2]};
        ddiv_vec3_unit(ch_u);
        ddiv ref[3] = {ddiv_one(), ddiv_zero(), ddiv_zero()};
        ddiv dot_r = ddiv_vec3_dot(ref, ch_u);
        for (int m = 0; m < 3; m++) q1[m] = ddiv_sub(ref[m], ddiv_mul(dot_r, ch_u[m]));
        ddiv_vec3_unit(q1);
        ddiv_vec3_cross(ch_u, q1, q2); ddiv_vec3_unit(q2);
        q1_c3[0] = q1[2]; q1_c3[1] = q1[0]; q1_c3[2] = q1[1];
        q2_c3[0] = q2[2]; q2_c3[1] = q2[0]; q2_c3[2] = q2[1];
        dch_c3[0] = dch[2]; dch_c3[1] = dch[0]; dch_c3[2] = dch[1];

        tm2d t2; tm1d_to_tm2d_xi(&t_tm, &t2);
        tm2d a0, b0; tm2d_zero(&a0, P); tm2d_zero(&b0, P);
        tm2d Jinv[2][2];
        for (int it = 0; it < 7; it++) {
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
            tm2d_sub(&hb.c[0], &h1bt, &r1); tm2d_sub(&ha.c[0], &h1at, &r2);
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
            if (maxd(tm2d_abs_ub(&da), tm2d_abs_ub(&db)) < 1e-24) break;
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
        tm2d a_cert = a0, b_cert = b0; a_cert.rem = R_ab; b_cert.rem = R_ab;

        tm2d Xb[3], Xcb[3], u1b, v1b, u1a, v1a, u2, v2;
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
                tm2d_add(&p1t, &p2t, &mrc); tm2d_neg(&mrc, &mrc);
                if (r == c) mrc.c[0] = ddiv_add(mrc.c[0], ddiv_one());
                row_s = ddiv_up_add(row_s, tm2d_abs_ub(&mrc));
            }
            M_inf = maxd(M_inf, row_s);
        }
        if (!(M_inf < 0.85)) return 0;
        double req = ddiv_up_div(res_ub, ddiv_dn_sub(1.0, M_inf));
        if (!(req <= R_ab)) return 0;
        a_cert.rem = req; b_cert.rem = req;

        for (int m = 0; m < 3; m++) {
            tm2d s1, s2, s3, sm;
            tm2d_scale(&t2, dch[m], &s1); tm2d_scale(&a_cert, q1[m], &s2); tm2d_scale(&b_cert, q2[m], &s3);
            tm2d_add(&s1, &s2, &sm); tm2d_add(&sm, &s3, &Xb[m]); Xb[m].c[0] = ddiv_add(Xb[m].c[0], p0[m]);
        }
        Xcb[0] = Xb[2]; Xcb[1] = Xb[0]; Xcb[2] = Xb[1];
        tm2d_zero(&u1b, P); tm2d_zero(&v1b, P); tm2d_zero(&u1a, P); tm2d_zero(&v1a, P);
        tm2d_zero(&u2, P); tm2d_zero(&v2, P);
        for (int m = 0; m < 3; m++) {
            tm2d_axpy(&u1b, &Xb[m], ctx->E1_U[m]); tm2d_axpy(&v1b, &Xb[m], ctx->E1_V[m]);
            tm2d_axpy(&u1a, &Xcb[m], ctx->E1_U[m]); tm2d_axpy(&v1a, &Xcb[m], ctx->E1_V[m]);
            tm2d xm = Xb[m]; xm.c[0] = ddiv_sub(xm.c[0], ctx->O2[m]);
            tm2d_axpy(&u2, &xm, ctx->E2_U[m]); tm2d_axpy(&v2, &xm, ctx->E2_V[m]);
        }
        t2d_tm hb, ha, h2f;
        if (!eval_h_face_t2d_tm(ctx, 0, &u1b, &v1b, 2, &hb)) return 0;
        if (!eval_h_face_t2d_tm(ctx, 0, &u1a, &v1a, 2, &ha)) return 0;
        if (!eval_h_face_t2d_tm(ctx, 1, &u2,  &v2,  2, &h2f)) return 0;

        ddiv dch_xi[3] = {ddiv_mul(dch[0], ht), ddiv_mul(dch[1], ht), ddiv_mul(dch[2], ht)};
        ddiv dch_c3_xi[3] = {ddiv_mul(dch_c3[0], ht), ddiv_mul(dch_c3[1], ht), ddiv_mul(dch_c3[2], ht)};
        tm1d N1b[3], N2[3], N1a_loc[3], N1a[3], hub, hvb, hu2_f, hv2_f, hua, hva;
        if (!tm1d_normal_k0(ctx, 0, &hb,  N1b,     &hub,   &hvb))   return 0;
        if (!tm1d_normal_k0(ctx, 1, &h2f, N2,      &hu2_f, &hv2_f)) return 0;
        if (!tm1d_normal_k0(ctx, 0, &ha,  N1a_loc, &hua,   &hva))   return 0;
        /* Pull N1a_loc back from F1a to 3D via C3^T: (v0,v1,v2)->(v1,v2,v0) and negate! */
        tm1d_scale(&N1a_loc[1], ddiv_from_d(-1.0), &N1a[0]);
        tm1d_scale(&N1a_loc[2], ddiv_from_d(-1.0), &N1a[1]);
        tm1d_scale(&N1a_loc[0], ddiv_from_d(-1.0), &N1a[2]);

        ddiv u1b_q1 = ddiv_vec3_dot(q1, ctx->E1_U), v1b_q1 = ddiv_vec3_dot(q1, ctx->E1_V), h1b_q1 = ddiv_vec3_dot(q1, ctx->N1_0);
        ddiv u1b_q2 = ddiv_vec3_dot(q2, ctx->E1_U), v1b_q2 = ddiv_vec3_dot(q2, ctx->E1_V), h1b_q2 = ddiv_vec3_dot(q2, ctx->N1_0);
        ddiv u1b_t  = ddiv_vec3_dot(dch_xi, ctx->E1_U), v1b_t = ddiv_vec3_dot(dch_xi, ctx->E1_V), h1b_t = ddiv_vec3_dot(dch_xi, ctx->N1_0);
        ddiv u1a_q1 = ddiv_vec3_dot(q1_c3, ctx->E1_U), v1a_q1 = ddiv_vec3_dot(q1_c3, ctx->E1_V), h1a_q1 = ddiv_vec3_dot(q1_c3, ctx->N1_0);
        ddiv u1a_q2 = ddiv_vec3_dot(q2_c3, ctx->E1_U), v1a_q2 = ddiv_vec3_dot(q2_c3, ctx->E1_V), h1a_q2 = ddiv_vec3_dot(q2_c3, ctx->N1_0);
        ddiv u1a_t  = ddiv_vec3_dot(dch_c3_xi, ctx->E1_U), v1a_t = ddiv_vec3_dot(dch_c3_xi, ctx->E1_V), h1a_t = ddiv_vec3_dot(dch_c3_xi, ctx->N1_0);

        tm1d j00, j01, j10, j11, det1, idet1, ji[2][2], a1, a2, r1, r2, da1, db1;
        tm1d_scale(&hub, u1b_q1, &a1); tm1d_scale(&hvb, v1b_q1, &a2); tm1d_add(&a1, &a2, &j00); j00.c[0] = ddiv_sub(j00.c[0], h1b_q1);
        tm1d_scale(&hub, u1b_q2, &a1); tm1d_scale(&hvb, v1b_q2, &a2); tm1d_add(&a1, &a2, &j01); j01.c[0] = ddiv_sub(j01.c[0], h1b_q2);
        tm1d_scale(&hua, u1a_q1, &a1); tm1d_scale(&hva, v1a_q1, &a2); tm1d_add(&a1, &a2, &j10); j10.c[0] = ddiv_sub(j10.c[0], h1a_q1);
        tm1d_scale(&hua, u1a_q2, &a1); tm1d_scale(&hva, v1a_q2, &a2); tm1d_add(&a1, &a2, &j11); j11.c[0] = ddiv_sub(j11.c[0], h1a_q2);
        tm1d_mul(&j00, &j11, &a1); tm1d_mul(&j01, &j10, &a2); tm1d_sub(&a1, &a2, &det1);
        if (!tm1d_nonzero(&det1)) return 0;
        tm1d_inv_via_tm2d(&det1, &idet1);
        tm1d_mul(&j11, &idet1, &ji[0][0]);
        tm1d_mul(&j01, &idet1, &a1); tm1d_scale(&a1, ddiv_from_d(-1.0), &ji[0][1]);
        tm1d_mul(&j10, &idet1, &a1); tm1d_scale(&a1, ddiv_from_d(-1.0), &ji[1][0]);
        tm1d_mul(&j00, &idet1, &ji[1][1]);
        tm1d_scale(&hub, u1b_t, &a1); tm1d_scale(&hvb, v1b_t, &a2); tm1d_add(&a1, &a2, &r1); r1.c[0] = ddiv_sub(r1.c[0], h1b_t);
        tm1d_scale(&hua, u1a_t, &a1); tm1d_scale(&hva, v1a_t, &a2); tm1d_add(&a1, &a2, &r2); r2.c[0] = ddiv_sub(r2.c[0], h1a_t);
        tm1d_scale(&r1, ddiv_from_d(-1.0), &r1); tm1d_scale(&r2, ddiv_from_d(-1.0), &r2);
        tm1d_mul(&ji[0][0], &r1, &a1); tm1d_mul(&ji[0][1], &r2, &a2); tm1d_add(&a1, &a2, &da1);
        tm1d_mul(&ji[1][0], &r1, &a1); tm1d_mul(&ji[1][1], &r2, &a2); tm1d_add(&a1, &a2, &db1);

        tm1d du1b, dv1b, du1a, dv1a, du2, dv2, Xpr[3];
        tm1d_scale(&da1, u1b_q1, &a1); tm1d_scale(&db1, u1b_q2, &a2); tm1d_add(&a1, &a2, &du1b); du1b.c[0] = ddiv_add(du1b.c[0], u1b_t);
        tm1d_scale(&da1, v1b_q1, &a1); tm1d_scale(&db1, v1b_q2, &a2); tm1d_add(&a1, &a2, &dv1b); dv1b.c[0] = ddiv_add(dv1b.c[0], v1b_t);
        tm1d_scale(&da1, u1a_q1, &a1); tm1d_scale(&db1, u1a_q2, &a2); tm1d_add(&a1, &a2, &du1a); du1a.c[0] = ddiv_add(du1a.c[0], u1a_t);
        tm1d_scale(&da1, v1a_q1, &a1); tm1d_scale(&db1, v1a_q2, &a2); tm1d_add(&a1, &a2, &dv1a); dv1a.c[0] = ddiv_add(dv1a.c[0], v1a_t);
        tm1d_zero(&du2, P); tm1d_zero(&dv2, P);
        for (int m = 0; m < 3; m++) {
            tm1d_scale(&da1, q1[m], &a1); tm1d_scale(&db1, q2[m], &a2); tm1d_add(&a1, &a2, &Xpr[m]);
            Xpr[m].c[0] = ddiv_add(Xpr[m].c[0], dch_xi[m]);
            tm1d_scale(&Xpr[m], ctx->E2_U[m], &a1); tm1d_add(&du2, &a1, &du2);
            tm1d_scale(&Xpr[m], ctx->E2_V[m], &a1); tm1d_add(&dv2, &a1, &dv2);
        }
        tm1d tau[3], eA[3], eB[3], eC[3], eC_1a[3];
        if (!tm1d_normalize3_k0(Xpr, tau)) return 0;
        tm1d_cross3_k0(N1b, tau, eA);
        ddiv duA = ddiv_add(tm2d_range(&u1b), ddiv_from_d(0.04)), dvA = ddiv_sub(tm2d_range(&v1b), ddiv_from_d(0.14));
        ddiv hub_r = tm1d_range(&hub), hvb_r = tm1d_range(&hvb), dotA = ddiv_zero();
        for (int m = 0; m < 3; m++) {
            ddiv XuA = ddiv_add(ctx->E1_U[m], ddiv_mul(hub_r, ctx->N1_0[m]));
            ddiv XvA = ddiv_add(ctx->E1_V[m], ddiv_mul(hvb_r, ctx->N1_0[m]));
            dotA = ddiv_add(dotA, ddiv_mul(tm1d_range(&eA[m]), ddiv_add(ddiv_mul(duA, XuA), ddiv_mul(dvA, XvA))));
        }
        if (ddiv_hi_d(dotA) < 0.0) {
            for (int m = 0; m < 3; m++) { tm1d_scale(&tau[m], ddiv_from_d(-1.0), &tau[m]); tm1d_scale(&eA[m], ddiv_from_d(-1.0), &eA[m]); }
        } else if (!(ddiv_lo_d(dotA) > 0.0)) return 0;

        if (!tm1d_normalize3_k0(eA, eA)) return 0;
        tm1d_cross3_k0(N2, tau, eB); if (!tm1d_normalize3_k0(eB, eB)) return 0;
        tm1d_cross3_k0(N1a, tau, eC); if (!tm1d_normalize3_k0(eC, eC)) return 0;
        ddiv duB = ddiv_sub(tm2d_range(&u2), ddiv_from_d(0.35)), dvB = ddiv_sub(tm2d_range(&v2), ddiv_from_d(0.10));
        ddiv hu2_r = tm1d_range(&hu2_f), hv2_r = tm1d_range(&hv2_f);
        ddiv duC = ddiv_add(tm2d_range(&u1a), ddiv_from_d(0.04)), dvC = ddiv_sub(tm2d_range(&v1a), ddiv_from_d(0.14));
        ddiv hua_r = tm1d_range(&hua), hva_r = tm1d_range(&hva);
        ddiv dotB = ddiv_zero(), dotC = ddiv_zero(), oC_1a[3];
        for (int m = 0; m < 3; m++) {
            ddiv XuB = ddiv_add(ctx->E2_U[m], ddiv_mul(hu2_r, ctx->N2_0[m]));
            ddiv XvB = ddiv_add(ctx->E2_V[m], ddiv_mul(hv2_r, ctx->N2_0[m]));
            dotB = ddiv_add(dotB, ddiv_mul(tm1d_range(&eB[m]), ddiv_add(ddiv_mul(duB, XuB), ddiv_mul(dvB, XvB))));
            ddiv XuC = ddiv_add(ctx->E1_U[m], ddiv_mul(hua_r, ctx->N1_0[m]));
            ddiv XvC = ddiv_add(ctx->E1_V[m], ddiv_mul(hva_r, ctx->N1_0[m]));
            oC_1a[m] = ddiv_add(ddiv_mul(duC, XuC), ddiv_mul(dvC, XvC));
        }
        dotC = ddiv_add(ddiv_add(ddiv_mul(tm1d_range(&eC[0]), oC_1a[1]), ddiv_mul(tm1d_range(&eC[1]), oC_1a[2])),
                        ddiv_mul(tm1d_range(&eC[2]), oC_1a[0]));
        if (!(ddiv_lo_d(dotB) > 0.0 && ddiv_lo_d(dotC) > 0.0)) return 0;

        eC_1a[0] = eC[2]; eC_1a[1] = eC[0]; eC_1a[2] = eC[1];
        tm1d kA, kB, kC, qA, qB, qC, d1, d2, d3;
        if (!eval_conormal_kappa_k0(ctx, 0, &hb,  &hub,   &hvb,   eA,    +1.0, &kA)) return 0;
        if (!eval_conormal_kappa_k0(ctx, 1, &h2f, &hu2_f, &hv2_f, eB,    +1.0, &kB)) return 0;
        if (!eval_conormal_kappa_k0(ctx, 0, &ha,  &hua,   &hva,   eC_1a, -1.0, &kC)) return 0;
        ddiv dot_AB = ddiv_zero();
        for (int m = 0; m < 3; m++) dot_AB = ddiv_add(dot_AB, ddiv_mul(tm1d_range(&eA[m]), tm1d_range(&N2[m])));
        if (ddiv_lo_d(dot_AB) > 0.0) {
            tm1d_sub(&kB, &kC, &d1); tm1d_scale(&d1, is3, &qA);
            tm1d_sub(&kC, &kA, &d2); tm1d_scale(&d2, is3, &qB);
            tm1d_sub(&kA, &kB, &d3); tm1d_scale(&d3, is3, &qC);
        } else if (ddiv_hi_d(dot_AB) < 0.0) {
            tm1d_sub(&kC, &kB, &d1); tm1d_scale(&d1, is3, &qA);
            tm1d_sub(&kA, &kC, &d2); tm1d_scale(&d2, is3, &qB);
            tm1d_sub(&kB, &kA, &d3); tm1d_scale(&d3, is3, &qC);
        } else return 0;

        ddiv qrA = tm1d_range(&qA), qrB = tm1d_range(&qB), qrC = tm1d_range(&qC);
        *q_lo  = mind(*q_lo,  ddiv_lo_d(qrA)); *q_hi  = maxd(*q_hi,  ddiv_hi_d(qrA));
        *q2_lo = mind(*q2_lo, ddiv_lo_d(qrB)); *q2_hi = maxd(*q2_hi, ddiv_hi_d(qrB));
        *q3_lo = mind(*q3_lo, ddiv_lo_d(qrC)); *q3_hi = maxd(*q3_hi, ddiv_hi_d(qrC));
        if (curve_out_packed) {
            tm1d u1b_1, v1b_1, u1a_1, v1a_1, u2_1, v2_1;
            tm2d_to_tm1d_xi(&u1b, &u1b_1); tm2d_to_tm1d_xi(&v1b, &v1b_1);
            tm2d_to_tm1d_xi(&u1a, &u1a_1); tm2d_to_tm1d_xi(&v1a, &v1a_1);
            tm2d_to_tm1d_xi(&u2,  &u2_1);  tm2d_to_tm1d_xi(&v2,  &v2_1);
            pack_tm1d(&u1b_1, curve_out_packed +  0 * st1); pack_tm1d(&v1b_1, curve_out_packed +  1 * st1);
            pack_tm1d(&du1b,  curve_out_packed +  2 * st1); pack_tm1d(&dv1b,  curve_out_packed +  3 * st1);
            pack_tm1d(&u1a_1, curve_out_packed +  4 * st1); pack_tm1d(&v1a_1, curve_out_packed +  5 * st1);
            pack_tm1d(&du1a,  curve_out_packed +  6 * st1); pack_tm1d(&dv1a,  curve_out_packed +  7 * st1);
            pack_tm1d(&u2_1,  curve_out_packed +  8 * st1); pack_tm1d(&v2_1,  curve_out_packed +  9 * st1);
            pack_tm1d(&du2,   curve_out_packed + 10 * st1); pack_tm1d(&dv2,   curve_out_packed + 11 * st1);
        }
        return 1;
    }
    return 0;
}

typedef struct {
    const g20a2a_ctx_t *ctx;
    int edge_id, P, n_seg, nc, tid, n_threads;
    const double *t_ab_ddiv6;
    double *curves_out;
    int *ok_out;
    double q_lo, q_hi, q2_lo, q2_hi, q3_lo, q3_hi;
    int n_fail;
} fem_edge_k2_job_t;

static void *fem_edge_k2_worker(void *arg) {
    fem_edge_k2_job_t *j = (fem_edge_k2_job_t *)arg;
    j->q_lo = j->q2_lo = j->q3_lo = 1e30;
    j->q_hi = j->q2_hi = j->q3_hi = -1e30;
    j->n_fail = 0;
    int stride = j->nc * (3 * (j->P + 1) + 1);
    for (int i = j->tid; i < j->n_seg; i += j->n_threads) {
        ddiv ta = ddiv_make(j->t_ab_ddiv6[6 * i + 0], j->t_ab_ddiv6[6 * i + 1], j->t_ab_ddiv6[6 * i + 2]);
        ddiv tb = ddiv_make(j->t_ab_ddiv6[6 * i + 3], j->t_ab_ddiv6[6 * i + 4], j->t_ab_ddiv6[6 * i + 5]);
        ddiv t0 = ddiv_ldexp(ddiv_add(ta, tb), -1);
        ddiv ht = ddiv_ldexp(ddiv_sub(tb, ta), -1);
        double *cp = j->curves_out ? (j->curves_out + (size_t)i * stride) : NULL;
        int ok = certify_edge_seg_k2(j->ctx, j->edge_id, j->P, t0, ht,
                                     &j->q_lo, &j->q_hi, &j->q2_lo, &j->q2_hi, &j->q3_lo, &j->q3_hi, cp);
        if (j->ok_out) j->ok_out[i] = ok;
        if (!ok) j->n_fail++;
    }
    return NULL;
}

int g20_fem_certify_edges_k2_batch(const void *p, int edge_id, int P, int n_seg,
                                   const double *t_ab_ddiv6, int n_threads,
                                   double *out_q6, double *curves_out, int *ok_out) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    int nc = (edge_id == 3) ? 12 : 4;
    if (n_threads < 1) n_threads = 1;
    if (n_threads > n_seg) n_threads = (n_seg > 0) ? n_seg : 1;
    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 16 * 1024 * 1024);
    pthread_t *ths = (pthread_t *)malloc((size_t)n_threads * sizeof(pthread_t));
    fem_edge_k2_job_t *jobs = (fem_edge_k2_job_t *)malloc((size_t)n_threads * sizeof(fem_edge_k2_job_t));
    for (int t = 0; t < n_threads; t++) {
        jobs[t] = (fem_edge_k2_job_t){ctx, edge_id, P, n_seg, nc, t, n_threads,
                                      t_ab_ddiv6, curves_out, ok_out, 1e30, -1e30, 1e30, -1e30, 1e30, -1e30, 0};
        pthread_create(&ths[t], &attr, fem_edge_k2_worker, &jobs[t]);
    }
    pthread_attr_destroy(&attr);
    double qlo = 1e30, qhi = -1e30, q2lo = 1e30, q2hi = -1e30, q3lo = 1e30, q3hi = -1e30;
    int n_fail = 0;
    for (int t = 0; t < n_threads; t++) {
        pthread_join(ths[t], NULL);
        qlo = mind(qlo, jobs[t].q_lo); qhi = maxd(qhi, jobs[t].q_hi);
        q2lo = mind(q2lo, jobs[t].q2_lo); q2hi = maxd(q2hi, jobs[t].q2_hi);
        q3lo = mind(q3lo, jobs[t].q3_lo); q3hi = maxd(q3hi, jobs[t].q3_hi);
        n_fail += jobs[t].n_fail;
    }
    free(ths); free(jobs);
    out_q6[0] = qlo; out_q6[1] = qhi;
    out_q6[2] = q2lo; out_q6[3] = q2hi;
    out_q6[4] = q3lo; out_q6[5] = q3hi;
    return n_fail;
}

/* ============================================================================
 * Fast 16-Thread 106-Bit Polar K=3 Certifier for sup r^{1.36} |D^3 h|_F and
 * sup r^{0.72} |D^3 h|_F on r_uv in [r_lo, r_hi] around any corner!
 * Reuses exact `solve_corner_edge_theta_1d` + `eval_h_face_t2d_tm_ex(..., K=3)`
 * with adaptive radial/angular subdivision (depth <= 6) across ring knots!
 * ============================================================================ */

typedef struct {
    const g20a2a_ctx_t *ctx;
    int face_id, corner_idx, P, n_rad, n_th;
    const double *xi_knots;
    double th_lo, th_hi;
    int tid, n_threads;
    double max_r136_d3;
    double max_r072_d3;
    int n_fail;
} polar_d3_job_t;

static int eval_polar_d3_box(const g20a2a_ctx_t *ctx, int face_id, int corner_idx, int P,
                             double xia_d, double xib_d, double th_lo, double th_hi, int n_th, int depth,
                             double *max_r136_d3, double *max_r072_d3) {
    const corner_so3_iv_t *cs = (face_id == 0) ? &ctx->f1_c[corner_idx] : &ctx->f2_c[corner_idx];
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
    double r136 = ddiv_hi_d(ddiv_pow(ddiv_from_d(r_ub), ddiv_from_d(1.36)));
    double r072 = ddiv_hi_d(ddiv_pow(ddiv_from_d(r_ub), ddiv_from_d(0.72)));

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
            t2d_tm h;
            int ok_h = eval_h_face_t2d_tm_ex(ctx, face_id, &u, &v, &hint, 3, &h);
            if (!ok_h) {
                if (depth < 6 && ab.dep == 0) {
                    double xm = 0.5 * (xia_d + xib_d);
                    return eval_polar_d3_box(ctx, face_id, corner_idx, P, xia_d, xm, th_lo, th_hi, n_th, depth + 1, max_r136_d3, max_r072_d3)
                        && eval_polar_d3_box(ctx, face_id, corner_idx, P, xm, xib_d, th_lo, th_hi, n_th, depth + 1, max_r136_d3, max_r072_d3);
                }
                if (ab.dep < 5 && sp + 2 <= 64) {
                    double tm = 0.5 * (ab.t0 + ab.t1);
                    stk[sp++] = (ang_box_t){ ab.t0, tm, ab.dep + 1 };
                    stk[sp++] = (ang_box_t){ tm, ab.t1, ab.dep + 1 };
                    continue;
                }
                return 0;
            }
            double h30 = ddiv_up_mul(6.0, tm2d_abs_ub(&h.c[6]));
            double h21 = ddiv_up_mul(2.0, tm2d_abs_ub(&h.c[7]));
            double h12 = ddiv_up_mul(2.0, tm2d_abs_ub(&h.c[8]));
            double h03 = ddiv_up_mul(6.0, tm2d_abs_ub(&h.c[9]));
            double d3_sq = ddiv_up_add(
                ddiv_up_add(ddiv_up_mul(h30, h30), ddiv_up_mul(3.0, ddiv_up_mul(h21, h21))),
                ddiv_up_add(ddiv_up_mul(3.0, ddiv_up_mul(h12, h12)), ddiv_up_mul(h03, h03))
            );
            double d3_ub = (d3_sq > 0.0) ? ddiv_hi_d(ddiv_sqrt(ddiv_from_d(d3_sq))) : 0.0;
            double v136 = ddiv_up_mul(r136, d3_ub);
            double v072 = ddiv_up_mul(r072, d3_ub);
            *max_r136_d3 = maxd(*max_r136_d3, v136);
            *max_r072_d3 = maxd(*max_r072_d3, v072);
        }
    }
    return 1;
}

static void *polar_d3_worker(void *arg) {
    polar_d3_job_t *j = (polar_d3_job_t *)arg;
    j->max_r136_d3 = 0.0;
    j->max_r072_d3 = 0.0;
    j->n_fail = 0;
    for (int ir = j->tid; ir < j->n_rad; ir += j->n_threads) {
        if (!eval_polar_d3_box(j->ctx, j->face_id, j->corner_idx, j->P,
                               j->xi_knots[ir], j->xi_knots[ir + 1], j->th_lo, j->th_hi, j->n_th, 0,
                               &j->max_r136_d3, &j->max_r072_d3)) {
            j->n_fail++;
        }
    }
    return NULL;
}

int g20_fem_certify_polar_d3_zone(const void *p, int face_id, int corner_idx, int P,
                                  int n_rad, const double *xi_knots, double th_lo, double th_hi, int n_th,
                                  int n_threads, double *out_2) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    if (n_threads < 1) n_threads = 1;
    if (n_threads > n_rad) n_threads = (n_rad > 0) ? n_rad : 1;
    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 16 * 1024 * 1024);
    pthread_t *ths = (pthread_t *)malloc((size_t)n_threads * sizeof(pthread_t));
    polar_d3_job_t *jobs = (polar_d3_job_t *)malloc((size_t)n_threads * sizeof(polar_d3_job_t));
    for (int t = 0; t < n_threads; t++) {
        jobs[t] = (polar_d3_job_t){ctx, face_id, corner_idx, P, n_rad, n_th, xi_knots, th_lo, th_hi, t, n_threads, 0.0, 0.0, 0};
        pthread_create(&ths[t], &attr, polar_d3_worker, &jobs[t]);
    }
    pthread_attr_destroy(&attr);
    double m136 = 0.0, m072 = 0.0;
    int n_fail = 0;
    for (int t = 0; t < n_threads; t++) {
        pthread_join(ths[t], NULL);
        m136 = maxd(m136, jobs[t].max_r136_d3);
        m072 = maxd(m072, jobs[t].max_r072_d3);
        n_fail += jobs[t].n_fail;
    }
    free(ths); free(jobs);
    out_2[0] = m136;
    out_2[1] = m072;
    return n_fail;
}

/* Fast 106-bit K=3 D3 certifier on rectangles strictly outside r_out=0.065 (evaluates FULL h_0)! */
int g20_fem_certify_bulk_d3_boxes(const void *p, int face_id, int P, int n_boxes,
                                  const double *uv_boxes4, double *out_d3_ub) {
    const g20a2a_ctx_t *ctx = (const g20a2a_ctx_t *)p;
    double max_d3 = 0.0;
    int n_fail = 0;
    for (int i = 0; i < n_boxes; i++) {
        double ul = uv_boxes4[4 * i + 0], uh = uv_boxes4[4 * i + 1];
        double vl = uv_boxes4[4 * i + 2], vh = uv_boxes4[4 * i + 3];
        double um = 0.5 * (ul + uh), vm = 0.5 * (vl + vh);
        double ur = maxd(ddiv_up_add(uh, -um), ddiv_up_add(um, -ul));
        double vr = maxd(ddiv_up_add(vh, -vm), ddiv_up_add(vm, -vl));
        if (ur <= 0.0) ur = 1e-300;
        if (vr <= 0.0) vr = 1e-300;
        tm2d ub, vb;
        tm2d_var_xi(&ub, ddiv_from_d(um), ddiv_from_d(ur), P);
        tm2d_var_eta(&vb, ddiv_from_d(vm), ddiv_from_d(vr), P);
        t2d_tm h;
        if (!eval_h_face_t2d_tm(ctx, face_id, &ub, &vb, 3, &h)) {
            n_fail++;
            continue;
        }
        double h30 = ddiv_up_mul(6.0, tm2d_abs_ub(&h.c[6]));
        double h21 = ddiv_up_mul(2.0, tm2d_abs_ub(&h.c[7]));
        double h12 = ddiv_up_mul(2.0, tm2d_abs_ub(&h.c[8]));
        double h03 = ddiv_up_mul(6.0, tm2d_abs_ub(&h.c[9]));
        double d3_sq = ddiv_up_add(
            ddiv_up_add(ddiv_up_mul(h30, h30), ddiv_up_mul(3.0, ddiv_up_mul(h21, h21))),
            ddiv_up_add(ddiv_up_mul(3.0, ddiv_up_mul(h12, h12)), ddiv_up_mul(h03, h03))
        );
        double d3_ub = (d3_sq > 0.0) ? ddiv_hi_d(ddiv_sqrt(ddiv_from_d(d3_sq))) : 0.0;
        max_d3 = maxd(max_d3, d3_ub);
    }
    *out_d3_ub = max_d3;
    return n_fail;
}
