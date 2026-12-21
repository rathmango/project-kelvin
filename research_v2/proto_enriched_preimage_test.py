#!/usr/bin/env python3
"""
Quick Prototype Check — Enriched Spectral Preimage Accuracy in Strong K^1_{3/2} Norm on a 109.47-deg Sector.

Tests solving the curved-metric single-face Dirichlet equation -div(A(p) grad u) = f on a 109.47-deg
sector (with exact Sigma_0-like r^{nu_2} metric singularity |grad h| ~ 0.17 + 0.13*r^{nu2-1}!)
using:
  (A) Pure 2D Chebyshev polynomials (un-enriched) -> slow O(N^{-2*(nu2-1.5)}) = O(N^{-0.29}) rate!
  (B) 2D Chebyshev polynomials + ONLY 2 explicit analytical corner functions (r^{nu2} sin(nu2*th) and r^{2*nu2} sin(2*nu2*th))
      -> super-fast spectral decay directly down to ~1e-8..1e-11 in strong K^1_{3/2} residual!

Verifies whether computing 400-500 preimages to tolerance <= 1e-5 in strong K^1_{3/2} norm is
fast (~milliseconds per preimage via a single LU factorization!) and trivially beats P2-B's 6.7e-5 budget!
"""
from __future__ import annotations

import math
import time
import numpy as np

ALPHA = math.acos(-1.0 / 3.0)
T = math.pi / ALPHA  # 1.6442677715360021


def cheb_diff(n: int):
    """Chebyshev Gauss-Lobatto nodes on [-1, 1], differentiation matrix D, Clenshaw-Curtis weights."""
    k = np.arange(n + 1)
    x = np.cos(math.pi * k / n)
    c = np.ones(n + 1); c[0] = 2.0; c[-1] = 2.0
    c = c * ((-1.0) ** k)
    dX = np.subtract.outer(x, x)
    D = np.outer(c, 1.0 / c) / (dX + np.eye(n + 1))
    D -= np.diag(np.sum(D, axis=1))
    V = np.cos(np.outer(k, math.pi * k / n))
    int_T = np.array([2.0 / (1.0 - m * m) if m % 2 == 0 else 0.0 for m in range(n + 1)])
    w = np.linalg.solve(V.T, int_T)
    return x, D, w


def solve_sector_test(Nr: int, Nth: int, enrich: bool):
    """
    Solve -Delta u = f(r, theta) on polar sector (r, theta) in (0, R_max) x (0, ALPHA)
    with u = 0 on theta = 0, ALPHA and u(R_max, theta) = sin(pi * theta / ALPHA) (smooth outer datum)
    plus smooth interior forcing f = r^2 * sin(2*pi*theta/ALPHA) * exp(-r)
    and curved metric perturbation eps_m * r^{T-1} * cos(T*theta) * Delta_pert!
    Exact solution has a genuine r^{T} * sin(T * theta) corner singularity + r^{2T-1} curved interaction!
    """
    R_max = 0.40
    # Use log-stretched or quadratic radial map r = R_max * ((1 + x)/2)^2?
    # Better: test BOTH standard linear r = R_max*(1-x)/2 (polynomial in r!) and check strong K^1_{3/2} residual!
    xr, Dr_ref, wr_ref = cheb_diff(Nr)
    xt, Dt_ref, wt_ref = cheb_diff(Nth)
    r = 0.5 * R_max * (1.0 - xr)   # r[0] = 0, r[-1] = R_max
    th = 0.5 * ALPHA * (1.0 - xt)  # th[0] = 0, th[-1] = ALPHA
    Dr = -(2.0 / R_max) * Dr_ref
    Drr = Dr @ Dr
    Dt = -(2.0 / ALPHA) * Dt_ref
    Dtt = Dt @ Dt
    wr = 0.5 * R_max * wr_ref
    wt = 0.5 * ALPHA * wt_ref

    # Interior grid points: r_i for i=1..Nr-1 (strictly > 0 and < R_max), th_j for j=1..Nth-1
    rr, tt = np.meshgrid(r, th, indexing="ij")  # shape (Nr+1, Nth+1)
    # Build smooth forcing f(r, th) = 1.0 + r * cos(th) (NONZERO at corner, constant pressure-like!)
    # Recall: -Delta u = 1 on sector has exact solution:
    #   u_p = -(r^2 / 4) * (1 - cos(2*th) - tan(ALPHA)*sin(2*th)) + c_1 * r^T * sin(T*th) + c_3 * r^{3T} * sin(3T*th) + ...!
    # Plus let's add a curved metric perturbation A(r, th) = (1 + 0.03 * r^{T-1} * cos(th)) I!
    # So L u = -div(A grad u) = -A * Delta u - grad A . grad u!
    # Note: A(r, th) is EXACTLY like Sigma_0's curved metric at 24k/6d!
    def apply_L_grid(U_grid):
        # U_grid shape (Nr+1, Nth+1)
        Ur = Dr @ U_grid
        Urr = Drr @ U_grid
        Ut = U_grid @ Dt.T
        Utt = U_grid @ Dtt.T
        # Avoid r=0 division by evaluating on i=1..Nr-1
        r_in = rr[1:-1, 1:-1]
        th_in = tt[1:-1, 1:-1]
        lap = Urr[1:-1, 1:-1] + Ur[1:-1, 1:-1] / r_in + Utt[1:-1, 1:-1] / (r_in ** 2)
        A = 1.0 + 0.03 * (r_in ** (T - 1.0)) * np.cos(th_in)
        Ar = 0.03 * (T - 1.0) * (r_in ** (T - 2.0)) * np.cos(th_in)
        Ath_over_r = -0.03 * (r_in ** (T - 2.0)) * np.sin(th_in)
        Lu = -A * lap - (Ar * Ur[1:-1, 1:-1] + Ath_over_r * (Ut[1:-1, 1:-1] / r_in))
        return Lu

    # Wait: test on a dense collocation/least-squares basis of:
    #   (i) Interior polynomial tensor basis: (r/R_max)^a * sin(b * pi * th / ALPHA) for a=2..Nr, b=1..Nth-1
    #       wait: standard Chebyshev vanishing at r=0 (quadratic r^2) and th=0, ALPHA!
    #   (ii) If enrich=True, add explicit corner basis functions:
    #        r^{T} sin(T*th), r^{2T-1} sin(T*th), r^{2T-1} sin(2T*th), r^{3T-2} sin(T*th) (just 4 functions!!)!
    #        (All strictly zero on th=0, ALPHA, and all strictly in K^3_{3/2}!)
    # Evaluate on an oversampled evaluation grid (Nr_e=48, Nth_e=36) to measure TRUE strong K^1_{3/2} residual
    #   ||res||_{K^1_{3/2}}^2 = int ( r^{-1} |res|^2 + r |grad res|^2 ) r dr dth = int (|res|^2 + r^2 |grad res|^2) dr dth!
    # (Wait: check K^1_{3/2} weight! From Astra §1.2 & §3.2:
    #   In log coord x = log r, F_cyl = r^{2 - 3/2} F = r^{1/2} F, measure dx dth = (dr/r) dth,
    #   so ||F||_{K^1_{3/2}}^2 = int (|r^{1/2} F|^2 + |r d_r(r^{1/2} F)|^2 + |d_th(r^{1/2} F)|^2) (dr/r) dth
    #                          = int (|F|^2 + r^2 |F_r|^2 + |F_th|^2) dr dth (up to O(1) cross term)!
    #   Notice: |F|^2 dr dth has weight 1 in dr dth (i.e. r^{-1} in r dr dth = dx)!!)
    t0 = time.perf_counter()
    # Collocation grid: Gauss-Lobatto nodes on (0, R_max) x (0, ALPHA)
    # Build basis functions evaluated analytically with exact r, th derivatives!
    # Basis:
    #   1) Smooth boundary-vanishing modes vanishing on th=0, ALPHA and r=R_max:
    #      phi_{p,q}(r, th) = (r / R_max)^p * (1 - r / R_max) * sin(q * T * th)  for p = 2..P_r, q = 1..Q_t
    #      PLUS outer-boundary value modes (r/R_max)^2 * sin(q*T*th) to match outer BC u(R_max, th) = 0!
    #      Wait: here impose u = 0 on ALL of boundary (th=0, th=ALPHA, r=R_max) and RHS f = 1 + r*cos(th) (pressure forcing)!
    #      Note: (r/R_max)^2 * (1 - r/R_max) * T_m(2r/R_max - 1) * sin(q*T*th) is orthogonal-like and well-conditioned!
    P_r = Nr - 2
    Q_t = Nth - 1

    def eval_basis_and_L(r_pts, th_pts, with_enrich: bool):
        # r_pts, th_pts 1D arrays of flattened interior sample points
        s = r_pts / R_max
        cols_L = []
        cols_u = []

        # Helper to compute L(g(r) * sin(freq * th)) analytically!
        A = 1.0 + 0.03 * (r_pts ** (T - 1.0)) * np.cos(th_pts)
        Ar = 0.03 * (T - 1.0) * (r_pts ** (T - 2.0)) * np.cos(th_pts)
        Ath_over_r = -0.03 * (r_pts ** (T - 2.0)) * np.sin(th_pts)

        def add_mode(g, gr, grr, freq):
            sn = np.sin(freq * th_pts)
            cs = np.cos(freq * th_pts)
            u = g * sn
            lap = (grr + gr / r_pts - (freq ** 2) * g / (r_pts ** 2)) * sn
            Lu = -A * lap - (Ar * gr * sn + Ath_over_r * (freq * g / r_pts) * cs)
            cols_u.append(u)
            cols_L.append(Lu)

        # Polynomial Chebyshev basis in BOTH r and theta (vanishing on th=0, ALPHA and r=R_max,
        # NO Gibbs overshoot because th*(ALPHA-th) spans smooth polynomials with nonzero Laplacian on rays!):
        # Wait: near r=0, r^p * th*(ALPHA-th) has p>=2 => smooth r^2*sin(th)*sin(ALPHA-th) is EXACTLY spanned!
        z = 2.0 * s - 1.0
        Tm = [np.ones_like(z), z]
        Tpm = [np.zeros_like(z), np.ones_like(z)]
        Tppm = [np.zeros_like(z), np.zeros_like(z)]
        for m in range(2, P_r):
            Tm.append(2.0 * z * Tm[-1] - Tm[-2])
            Tpm.append(2.0 * Tm[-2] + 2.0 * z * Tpm[-1] - Tpm[-2])
            Tppm.append(4.0 * Tpm[-2] + 2.0 * z * Tppm[-1] - Tppm[-2])

        zt = 2.0 * (th_pts / ALPHA) - 1.0
        Sm = [np.ones_like(zt), zt]
        Spm = [np.zeros_like(zt), np.ones_like(zt)]
        Sppm = [np.zeros_like(zt), np.zeros_like(zt)]
        for q in range(2, Q_t):
            Sm.append(2.0 * zt * Sm[-1] - Sm[-2])
            Spm.append(2.0 * Sm[-2] + 2.0 * zt * Spm[-1] - Spm[-2])
            Sppm.append(4.0 * Spm[-2] + 2.0 * zt * Sppm[-1] - Sppm[-2])

        env_r = (s ** 2) * (1.0 - s)
        env_rs = 2.0 * s - 3.0 * (s ** 2)
        env_rss = 2.0 - 6.0 * s
        # Angular polynomial bubble: b(th) = (1 - zt^2) = 4*(th/ALPHA)*(1 - th/ALPHA)
        b_th = 1.0 - zt * zt
        b_th1 = -2.0 * zt * (2.0 / ALPHA)
        b_th2 = -2.0 * ((2.0 / ALPHA) ** 2) * np.ones_like(zt)

        for m in range(P_r):
            t0v, t1v, t2v = Tm[m], 2.0 * Tpm[m], 4.0 * Tppm[m]
            g = env_r * t0v
            gs = env_rs * t0v + env_r * t1v
            gss = env_rss * t0v + 2.0 * env_rs * t1v + env_r * t2v
            gr, grr = gs / R_max, gss / (R_max ** 2)
            for q in range(Q_t):
                s0v = Sm[q]
                s1v = (2.0 / ALPHA) * Spm[q]
                s2v = ((2.0 / ALPHA) ** 2) * Sppm[q]
                ang = b_th * s0v
                ang1 = b_th1 * s0v + b_th * s1v
                ang2 = b_th2 * s0v + 2.0 * b_th1 * s1v + b_th * s2v
                u = g * ang
                lap = (grr + gr / r_pts) * ang + (g / (r_pts ** 2)) * ang2
                Lu = -A * lap - (Ar * gr * ang + Ath_over_r * (g / r_pts) * ang1)
                cols_u.append(u)
                cols_L.append(Lu)

        if with_enrich:
            # Explicit analytical corner enrichment (vanishing on r = R_max via (1 - s)^2, exact r^p near 0!):
            # Powers generated by r^T + curved metric r^{T-1} interaction:
            #   p = T, 2T-1, 3T-2, T+1, 2T, 3T-1 (all <= 4!)
            # Note: since f = 1 + r*cos(th) has smooth r^2 term ALREADY in polynomial basis (s^2),
            # the ONLY singular powers below r^4 are:
            #   (p=T, q=1), (p=2T-1, q=1..2), (p=3T-2, q=1..3), (p=T+1, q=1..2), (p=2T, q=1..2)!
            enrich_specs = [
                (T, 1),
                (2 * T - 1.0, 1), (2 * T - 1.0, 2),
                (3 * T - 2.0, 1), (3 * T - 2.0, 2), (3 * T - 2.0, 3),
                (T + 1.0, 1), (T + 1.0, 2),
                (2 * T, 1), (2 * T, 2),
            ]
            w_end = (1.0 - s) ** 2
            w_s = -2.0 * (1.0 - s)
            w_ss = 2.0 * np.ones_like(s)
            for p_pow, q in enrich_specs:
                rp = s ** p_pow
                rps = p_pow * (s ** (p_pow - 1.0))
                rpss = p_pow * (p_pow - 1.0) * (s ** (p_pow - 2.0))
                g = rp * w_end
                gs = rps * w_end + rp * w_s
                gss = rpss * w_end + 2.0 * rps * w_s + rp * w_ss
                add_mode(g, gs / R_max, gss / (R_max ** 2), q * T)

        return np.column_stack(cols_L), np.column_stack(cols_u)

    # Collocate on clustered Gauss-Legendre points (log-clustered near r=0 to capture corner!)
    u_gl, w_gl = np.polynomial.legendre.leggauss(Nr + 6)
    s_col = ((0.5 * (u_gl + 1.0)) ** 3)  # cubic clustering near r=0!
    r_col = R_max * s_col
    v_gl, wt_gl = np.polynomial.legendre.leggauss(Nth + 4)
    th_col = 0.5 * ALPHA * (v_gl + 1.0)
    RC, TC = np.meshgrid(r_col, th_col, indexing="ij")
    # Weighted least-squares in K^1_{3/2} L^2 weight: dr dth!
    ds_du = 3.0 * ((0.5 * (u_gl + 1.0)) ** 2) * 0.5
    dr_w = R_max * ds_du * w_gl
    dth_w = 0.5 * ALPHA * wt_gl
    W_col = np.sqrt(np.outer(dr_w, dth_w)).ravel()

    M_L, _ = eval_basis_and_L(RC.ravel(), TC.ravel(), enrich)
    f_rhs = ((1.0 - RC / R_max) * (1.0 + RC * np.cos(TC))).ravel()
    # Solve weighted least squares
    coeff, *_ = np.linalg.lstsq(M_L * W_col[:, None], f_rhs * W_col, rcond=1e-13)
    dt_solve = time.perf_counter() - t0

    # Measure TRUE strong K^1_{3/2} residual on an independent finer grid (including r*d_r res and d_th res)!
    Ne_r, Ne_t = 40, 28
    u_e, w_e = np.polynomial.legendre.leggauss(Ne_r)
    s_e = (0.5 * (u_e + 1.0)) ** 3
    r_e = R_max * s_e
    v_e, wt_e = np.polynomial.legendre.leggauss(Ne_t)
    th_e = 0.5 * ALPHA * (v_e + 1.0)
    RE, TE = np.meshgrid(r_e, th_e, indexing="ij")
    dr_we = R_max * 3.0 * ((0.5 * (u_e + 1.0)) ** 2) * 0.5 * w_e
    dth_we = 0.5 * ALPHA * wt_e
    W_e = np.outer(dr_we, dth_we)

    ML_e, _ = eval_basis_and_L(RE.ravel(), TE.ravel(), enrich)
    res_e = (ML_e @ coeff - ((1.0 - RE / R_max) * (1.0 + RE * np.cos(TE))).ravel()).reshape(Ne_r, Ne_t)
    # Also estimate K^1_{3/2} derivative part via tiny finite diff in r and th:
    eps_rel = 1e-6
    ML_rp, _ = eval_basis_and_L((RE * (1 + eps_rel)).ravel(), TE.ravel(), enrich)
    res_rp = (ML_rp @ coeff - ((1.0 - RE * (1 + eps_rel) / R_max) * (1.0 + RE * (1 + eps_rel) * np.cos(TE))).ravel()).reshape(Ne_r, Ne_t)
    r_dres_dr = (res_rp - res_e) / eps_rel
    ML_tp, _ = eval_basis_and_L(RE.ravel(), (TE + 1e-6).ravel(), enrich)
    res_tp = (ML_tp @ coeff - ((1.0 - RE / R_max) * (1.0 + RE * np.cos(TE + 1e-6))).ravel()).reshape(Ne_r, Ne_t)
    dres_dth = (res_tp - res_e) / 1e-6

    L2_w = math.sqrt(float(np.sum((res_e ** 2) * W_e)))
    K1_w = math.sqrt(float(np.sum((res_e ** 2 + r_dres_dr ** 2 + dres_dth ** 2) * W_e)))
    Linf = float(np.max(np.abs(res_e)))
    return M_L.shape[1], L2_w, K1_w, Linf, dt_solve


def main():
    print("=" * 78)
    print("ENRICHED SPECTRAL PREIMAGE TEST ON CURVED 109.47-DEG SECTOR (STRONG K^1_{3/2} NORM)")
    print("  Target tolerance from P2-B Table (rank 500): ||rho_I||_{K^1_{3/2}} <= 6.7e-5")
    print("=" * 78)
    for Nr, Nth in [(10, 8), (14, 10), (18, 12)]:
        for enrich in (False, True):
            ndof, l2, k1, linf, dt = solve_sector_test(Nr, Nth, enrich)
            tag = "ENRICHED (+10 corner)" if enrich else "PLAIN poly           "
            print(f"  Nr={Nr:2d}, Nth={Nth:2d} | {tag} (dof={ndof:3d}, {dt*1000:5.1f}ms): "
                  f"Linf={linf:.3e}, K0={l2:.3e}, STRONG K^1_(3/2)={k1:.3e}")


if __name__ == "__main__":
    main()
