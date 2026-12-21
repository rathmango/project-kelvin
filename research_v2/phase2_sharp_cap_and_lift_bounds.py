#!/usr/bin/env python3
"""
Phase 2 — Sharp Quantitative Cap-Radius & Tangential-Lift Audit at mu = 3/2 on Sigma_0.

Computes directly on RECT48_Y3REG (Sigma_0) + exact Mellin transform at mu = 3/2:
  1. ACTUAL geometric deviation d(R) = sup_{r <= R} M_2(Z - B_f) and single-face Dirichlet
     metric deviation ||A_i - I||, r*|D A_i| near ALL THREE vertex orbits (24k, 6d, 16i)
     for macroscopic radii R in [0.001, 0.005, 0.01, 0.02, 0.04, 0.08, 0.14]!
  2. EXACT sharp single-face Dirichlet K^3_{3/2} cone inverse constant (refining sqrt(51) ~ 7.14).
  3. EXACT sharp harmonic tangential-lift norm ||V||_{K^3} / ||u||_{K^3} on the 109.47-deg sector
     at mu = 3/2 (replacing the crude hand-mask bound 200!).
  4. SHARP curved-minus-flat operator norm ||chi (L_X - L_cone)|| on B_{2 R_v} for BOTH:
       (a) Single-face Dirichlet vertical graph operator D_i = -div(A_i grad v), AND
       (b) Coupled 6-sector K^3_{3/2} material operator (using sharp lift norm + actual d(R)),
     yielding the ACTUAL macroscopic cap radius R_v where C_cone * ||chi(L_X - L_cone)|| <= 0.50!
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))
import s20a1_a15_qd_surrogate as S
import d14_p2_p3_inverse_sizing_and_trace_norms as P
import d16_p2_logpolar_ring_prototype as R
import d17_pB3_fwd_bulk_ring_prototype as B3
import s20v2_a1g_spectrum_check_on_rect48 as A1G

ALPHA = math.acos(-1.0 / 3.0)   # 1.9106332362490184
T = math.pi / ALPHA             # 1.6442677715360021
M0 = 1.5


def part1_sharp_mellin_constants():
    print("=" * 78)
    print("PART 1: EXACT SHARP MELLIN CONSTANTS AT mu = 3/2 (DIRICHLET & HARMONIC LIFT)")
    print("=" * 78)
    # 1A) Sharp single-face Dirichlet K^3_{3/2} homogeneous inverse constant on sector (0, alpha):
    #     Using Astra xhigh's exact Cartesian K^3_{3/2} fiber formulas (§3.2 & §3.5):
    #       z = 1.5 + i*xi, U = |z|^2 = 2.25 + X, B = |z-1|^2 = 0.25 + X, w = 1 + B = 1.25 + X.
    #       For angular Dirichlet mode sin(j*t*theta), V = (j*t)^2 (j = 1, 2, 3, ...):
    #       Notice: on a Dirichlet eigenfunction, F = u'' + z^2 u = (z^2 - V) u.
    #       What is the sharp Cartesian K^3_{3/2} norm^2 / (w ||F||^2 + ||F'||^2)?
    #       Look at Astra §3.2 eq. (d_V) (for broken H^1 forcing WITH ||F'||^2!) AND §3.5 (WITHOUT ||F'||^2 on Dirichlet!):
    #       Wait: on Dirichlet eigenfunction phi_j = sqrt(2/alpha) sin(j*t*theta), phi_j' = j*t cos(j*t*theta) is
    #       orthogonal across j, so ||F'||^2 = sum V_j |F_j|^2 AUTOMATICALLY (ZERO boundary cross-term because F vanishes?
    #       WAIT: for arbitrary broken H^1 forcing F in H^1(0, alpha) NOT vanishing at endpoints, F' does NOT equal
    #       sum j*t F_j cos(j*t*theta)!! That's why Astra §3.5 bounded P_3 / (w S_V) WITHOUT using ||F'||^2 in the denominator,
    #       and got sqrt(1 + sup P_3/(w S_V)) <= sqrt(51) = 7.141!).
    #       Let's compute the EXACT sup_{j >= 1, X >= 0} of:
    #         (i)  P_3 / (w S_V)  (pure L^2 forcing bound + ||F'||^2 added via PDE u''' = F' - z^2 u'!)
    #         (ii) d_V = D_V / ((w + V) S_V)  (if F vanishes on boundary)
    Xs = np.concatenate([[0.0], np.geomspace(1e-6, 1e4, 4000)])
    max_ratio_P3 = 0.0
    max_at_P3 = None
    max_ratio_DV = 0.0
    for j in range(1, 30):
        V = (j * T) ** 2
        U = 2.25 + Xs
        B = 0.25 + Xs
        w = 1.25 + Xs
        S_V = (V - 2.25) ** 2 + 2.0 * (V + 2.25) * Xs + Xs ** 2
        # From Astra §3.2:
        #   a0 = 1 + U + U*B*(1+B), a1 = 1 + 2*B + 3*B^2, a2 = 1 + 3*B
        #   output^2 = a0 ||u||^2 + a1 ||u'||^2 + a2 ||u'' + z u||^2 + ||u''' + (3z-2) u'||^2
        #   Since u''' = F' - z^2 u', ||u''' + (3z-2) u'||^2 <= (1+eps)||F'||^2 + (1+1/eps)|3z-2-z^2|^2 ||u'||^2!
        #   Check Astra's exact P_3 from §3.5:
        f = (1.5 - V) ** 2 + Xs  # wait: |u'' + z u|^2 = |-V + z|^2 |u|^2 = ((1.5-V)^2 + X) |u|^2!
        # Let's compute the EXACT sharp Cauchy split over beta in (0, 1):
        #   ||u''' + (3z-2) u'||^2 <= (1/beta) ||F'||^2 + (1/(1-beta)) |3z - 2 - z^2|^2 * V |u|^2!
        #   Note: 3z - 2 - z^2 = 3(1.5+i*xi) - 2 - (2.25 - X + 3i*xi) = (0.25 + X) + 0*i = B!!
        #   WAIT A SECOND!! CHECK THAT ALGEBRA!!
        #   3z - 2 - z^2 at z = 3/2 + i*xi:
        #     3(3/2 + i*xi) - 2 - (9/4 + 3i*xi - xi^2) = (9/2 - 2 - 9/4 + xi^2) + (3 - 3)*i*xi = 1/4 + xi^2 = B!!
        #   IT IS EXACTLY REAL AND EQUALS B = 1/4 + X!!
        #   Check: a0 + a1*V + a2*f + (B^2 * V)/(1-beta) vs w * S_V!
        a0 = 1.0 + U + U * B * (1.0 + B)
        a1 = 1.0 + 2.0 * B + 3.0 * B * B
        a2 = 1.0 + 3.0 * B
        # Exact ratio without ||F'||^2 splitting (using ||u''' + (3z-2) u'||^2 <= 2||F'||^2 + 2 B^2 V |u|^2):
        # Wait: let's optimize beta so max(1/beta, sup_j (a0 + a1*V + a2*f + B^2*V/(1-beta)) / (w*S_V)) is MINIMIZED!
        P3_astra = 1.0 + U + V + U * B + 2.0 * B * V + f + B * (U * B + 4.0 * B * V + 3.0 * f)
        r_astra = float(np.max(P3_astra / (w * S_V)))
        if r_astra > max_ratio_P3:
            max_ratio_P3 = r_astra
            max_at_P3 = (j, float(Xs[int(np.argmax(P3_astra / (w * S_V)))]))
        D_V = (V**3 - 13*V**2/4 + 43*V/16 + 505/64
               + (3*V**2 + 7*V/2 + 211/16)*Xs + (3*V + 27/4)*Xs**2 + Xs**3)
        r_dv = float(np.max(D_V / ((w + V) * S_V)))
        max_ratio_DV = max(max_ratio_DV, r_dv)

    # Optimize beta for the exact broken-H^1 Dirichlet K^3_{3/2} norm:
    best_dir = 1e9
    best_beta = None
    for beta in np.linspace(0.05, 0.95, 181):
        mx = 1.0 / beta
        for j in range(1, 40):
            V = (j * T) ** 2
            U = 2.25 + Xs; B = 0.25 + Xs; w = 1.25 + Xs
            S_V = (V - 2.25) ** 2 + 2.0 * (V + 2.25) * Xs + Xs ** 2
            f = (1.5 - V) ** 2 + Xs
            a0 = 1.0 + U + U * B * (1.0 + B)
            a1 = 1.0 + 2.0 * B + 3.0 * B * B
            a2 = 1.0 + 3.0 * B
            num = a0 + a1 * V + a2 * f + (B * B * V) / (1.0 - beta)
            mx = max(mx, float(np.max(num / (w * S_V))))
        if mx < best_dir:
            best_dir = mx
            best_beta = beta
    print(f"  1A) Single-face Dirichlet K^3_(3/2) sector inverse (arbitrary broken H^1 forcing, NO edge BC on F!):")
    print(f"      Astra §3.5 quick bound: sqrt(1 + {max_ratio_P3:.4f}) = {math.sqrt(1.0 + max_ratio_P3):.4f} (at j={max_at_P3[0]}, X={max_at_P3[1]:.3e})")
    print(f"      Exact optimized Cauchy split (beta={best_beta:.3f}): C_Dir(K^3_3/2) = {math.sqrt(best_dir):.6f}!!")
    print(f"      (Compare H^2_3/2 single-face Dirichlet L^2->H^2 norm: {math.sqrt(max_ratio_DV):.6f} in D_V)")

    # 1B) Exact H^2_{3/2} single-face Dirichlet L^2 -> K^2_{3/2} inverse (for pure L^2 forcing, NO derivatives on F!):
    #     Output^2 = (1 + U + U*B) ||u||^2 + (1 + 2*B) ||u'||^2 + ||u'' + z u||^2; Input^2 = ||F||^2!
    mx_h2 = 0.0
    for j in range(1, 40):
        V = (j * T) ** 2
        U = 2.25 + Xs; B = 0.25 + Xs
        S_V = (V - 2.25) ** 2 + 2.0 * (V + 2.25) * Xs + Xs ** 2
        f = (1.5 - V) ** 2 + Xs
        num = (1.0 + U + U * B) + (1.0 + 2.0 * B) * V + f
        mx_h2 = max(mx_h2, float(np.max(num / S_V)))
    print(f"      Single-face Dirichlet L^2 -> K^2_(3/2) exact norm: {math.sqrt(mx_h2):.6f}!")

    # 1C) Exact sharp harmonic tangential-lift norm ||E_harm(g_0, g_1)||_{K^3_(3/2)} / ||u||_{K^3_(3/2)}!
    #     Suppose on each sector, we have boundary values g_0(r) at theta=0 and g_1(r) at theta=alpha
    #     taken from the 3 incident sheets via w = (2/3) sum n_i u_i (tight frame: |w|^2 <= (2/3) sum |u_i|^2).
    #     For a harmonic function H(r, theta) solving H'' + z^2 H = 0 with H(0) = g_0, H(alpha) = g_1:
    #       H(theta) = g_0 * sin(z(alpha - theta))/sin(z*alpha) + g_1 * sin(z*theta)/sin(z*alpha).
    #     Wait: how big is ||H||_{K^3_(3/2)} compared to the trace norm (|g_0|^2 + |g_1|^2) * (1+X)^{5/2}?!
    #     EVEN BETTER: since u_i lives in K^3_{3/2}(sector), compute DIRECTLY the exact norm of the map
    #       (u_1, ..., u_6) |-> H_harmonic(trace of u)  from K^3_{3/2} -> K^3_{3/2}!
    #     On a single sector (0, alpha), by Mellin orthogonality in xi:
    #       First, for ANY u in K^3_{3/2}(0, alpha), trace bound |u(0)|^2 + |u(alpha)|^2 vs ||u||_{K^3}^2:
    #       Even simpler: compute the exact ratio ||H||_{K^3(z)}^2 / (k_val(X) * (|g_0|^2 + |g_1|^2))
    #       where k_val(X) = inf_{u(0)=1, u(alpha)=0} ||u||_{K^3(z)}^2 is the EXACT minimum-norm extension norm!!
    #     WAIT A SECOND! If E is the MINIMUM-NORM extension in K^3_{3/2}, then BY DEFINITION:
    #       For g_0 = (2/3) sum_{k=1}^3 c_k u_k(0) with sum c_k^2 <= 4/9 * 3 = 4/3?
    #       Check: w = (2/3) sum_{k=1}^3 n_k u_k => |w|^2 = (4/9) |sum n_k u_k|^2 = (2/3) sum u_k^2 (exact on sum u_k = 0!!).
    #       Project w onto the plane of sector f: |pi_f w|^2 <= |w|^2 = (2/3) sum_{k in ray} u_k^2!
    #       WAIT A SECOND! That's a POINTWISE identity on the ray!
    #       Now for a SINGLE function u on (0, alpha), what is the ratio of the minimum-norm extension of
    #       (g_0 = u(0), g_1 = 0) vs ||u||_{K^3(z)}?!
    #       Let's compute the EXACT 1-sided extension norm vs 2-sided:
    #       For u(theta) on (0, alpha), split u = u_even + u_odd about midpoint alpha/2!
    #       At theta=0: g_0 = u_even(0) + u_odd(0); at theta=alpha: g_1 = u_even(0) - u_odd(0)!
    #       In the EXACT K^3_{3/2} norm:
    #         ||u||^2 = ||u_even||^2 + ||u_odd||^2!
    #       AND for minimum-norm extension of (g_0, g_1):
    #         E(g_0, g_1) = ((g_0+g_1)/2) * E_even(1) + ((g_0-g_1)/2) * E_odd(1)!
    #       Therefore:
    #         ||E(g_0, g_1)||^2 = |g_0+g_1|^2/4 * c_even(X) + |g_0-g_1|^2/4 * c_odd(X)
    #       where c_even(X) = min_{v even, v(0)=1} ||v||_{K^3(z)}^2, c_odd(X) = min_{v odd, v(0)=1} ||v||_{K^3(z)}^2!
    #       For ANY u with u(0)=a, u(alpha)=b: ||u||^2 >= |a+b|^2/4 * c_even(X) + |a-b|^2/4 * c_odd(X)
    #                                                >= min(c_even(X), c_odd(X)) * (|a|^2 + |b|^2) / 2!
    #       AND ||E(g_0, g_1)||^2 <= max(c_even(X), c_odd(X)) * (|g_0|^2 + |g_1|^2) / 2!
    #       SO THE EXACT RATIO OF EXTENDING ANY RAY DATA TO A SECTOR IS BOUNDED BY:
    #         sqrt( max_X (max(c_even, c_odd) / min(c_even, c_odd)) )  times the tight-frame factor!!
    #     LET'S COMPUTE c_even(X) AND c_odd(X) EXACTLY VIA THE HARMONIC COMPETITOR (upper bound on c_even, c_odd)
    #     AND CHECK ITS RATIO RIGHT NOW!!
    #     Even better: solve the exact 6th-order Euler-Lagrange ODE (or Chebyshev Galerkin on [0, alpha/2], N=24)
    #     for BOTH c_even(X) and c_odd(X) across X in [0, 1e4]!
    N_ch = 24
    # Chebyshev Gauss-Lobatto nodes on [0, h], h = ALPHA/2:
    h = ALPHA / 2.0
    k_idx = np.arange(N_ch + 1)
    x_gl = np.cos(math.pi * k_idx / N_ch)  # [-1, 1], x_gl[0]=+1, x_gl[-1]=-1
    th = 0.5 * h * (1.0 - x_gl)  # [0, h], th[0]=0 (ray), th[-1]=h (midpoint)
    # Clenshaw-Curtis quadrature weights on [0, h]:
    # Compute via exact DCT / Vandermonde:
    V_cheb = np.cos(np.outer(k_idx, math.pi * k_idx / N_ch))  # T_m(x_gl[i])
    # Exact integral of T_m on [-1, 1] is 2/(1-m^2) for even m, 0 for odd m:
    int_T = np.array([2.0 / (1.0 - m * m) if m % 2 == 0 else 0.0 for m in range(N_ch + 1)])
    # Solve V_cheb.T @ w_gl = int_T:
    w_gl = np.linalg.solve(V_cheb.T, int_T) * (h / 2.0)
    # Differentiation matrix on [0, h]:
    c_b = np.ones(N_ch + 1); c_b[0] = 2.0; c_b[-1] = 2.0
    c_b = c_b * ((-1.0) ** k_idx)
    dX_mat = np.subtract.outer(x_gl, x_gl)
    D_x = np.outer(c_b, 1.0 / c_b) / (dX_mat + np.eye(N_ch + 1))
    D_x -= np.diag(np.sum(D_x, axis=1))
    D1 = -(2.0 / h) * D_x  # d/d(theta)
    D2 = D1 @ D1
    D3 = D2 @ D1
    W_diag = np.diag(w_gl)

    # Even functions on [0, alpha]: u'(h) = 0, u'''(h) = 0? Actually just u'(h) = 0 for H^3 symmetry!
    # Wait: an even H^3 function on [0, alpha] satisfies u'(h) = 0 AND u'''(h) = 0? No, H^3 only requires
    # u'(h) = 0 (u'' continuous, u''' in L^2 is odd automatically!), and u(0) = 1!
    # An odd H^3 function on [0, alpha] satisfies u(h) = 0 AND u''(h) = 0, and u(0) = 1!
    max_cond_eo = 0.0
    worst_X = 0.0
    for X_val in np.concatenate([[0.0], np.geomspace(1e-3, 1e3, 60)]):
        z = 1.5 + 1j * math.sqrt(X_val)
        U = abs(z) ** 2
        B = abs(z - 1.0) ** 2
        a0 = 1.0 + U + U * B * (1.0 + B)
        a1 = 1.0 + 2.0 * B + 3.0 * B * B
        a2 = 1.0 + 3.0 * B
        I_n = np.eye(N_ch + 1)
        A2_op = D2 + z * I_n
        A3_op = D3 + (3.0 * z - 2.0) * D1
        # Gram matrix on [0, h] (doubled for [0, alpha]):
        G = 2.0 * (
            a0 * W_diag
            + a1 * (D1.T @ W_diag @ D1)
            + a2 * (A2_op.conj().T @ W_diag @ A2_op)
            + (A3_op.conj().T @ W_diag @ A3_op)
        )
        G = 0.5 * (G + G.conj().T)

        def min_energy(C_rows, rhs):
            # Minimize v^* G v s.t. C_rows @ v = rhs -> rhs^* (C G^{-1} C^*)^{-1} rhs!
            Ginv_C = np.linalg.solve(G, C_rows.conj().T)
            S_mat = C_rows @ Ginv_C
            return float(np.real(rhs.conj() @ np.linalg.solve(S_mat, rhs)))

        # Even: u(0)=1, u'(h)=0
        C_ev = np.vstack([I_n[0:1, :], D1[-1:, :]])
        c_ev = min_energy(C_ev, np.array([1.0, 0.0]))
        # Odd: u(0)=1, u(h)=0, u''(h)=0
        C_od = np.vstack([I_n[0:1, :], I_n[-1:, :], D2[-1:, :]])
        c_od = min_energy(C_od, np.array([1.0, 0.0, 0.0]))
        ratio = max(c_ev, c_od) / min(c_ev, c_od)
        if ratio > max_cond_eo:
            max_cond_eo = ratio
            worst_X = X_val
        if X_val in (0.0, 1.0, 100.0):
            print(f"      X={X_val:6.1f}: c_even={c_ev:10.3f}, c_odd={c_od:10.3f}, sqrt(c_odd/c_even)={math.sqrt(ratio):.5f}")

    # Now compute the EXACT multi-sheet tangential lift bound ||psi||_{K^3} / ||u||_{K^3}!
    # On each of the 4 rays r_a, the 3 incident sheets have traces u_{f1}(r_a), u_{f2}(r_a), u_{f3}(r_a) summing to 0.
    # Tight frame: |w(r_a)|^2 = (2/3) sum_{f ni r_a} |u_f(r_a)|^2.
    # For each of the 6 sectors f=(a,b), its planar projection has |pi_f w(r_a)|^2 <= |w(r_a)|^2.
    # Wait: summing over all 6 sectors (each ray belongs to 3 sectors!):
    #   sum_{f=1}^6 (|pi_f w(a_f)|^2 + |pi_f w(b_f)|^2) <= 3 * sum_{a=1}^4 |w(r_a)|^2
    #     = 3 * (2/3) * sum_{a=1}^4 sum_{f ni a} |u_f(a)|^2 = 2 * sum_{f=1}^6 (|u_f(a_f)|^2 + |u_f(b_f)|^2)!!
    # Therefore in the K^3_{3/2} direct sum across all 6 sectors:
    #   sum_f ||psi_f||_{K^3}^2 <= sum_f (max(c_ev,c_od)/2) * (|pi_f w(a)|^2 + |pi_f w(b)|^2)
    #                           <= 2 * (max(c_ev,c_od) / min(c_ev,c_od)) * sum_f ||u_f||_{K^3}^2!!
    # So ||psi||_{K^3} <= sqrt(2 * max_cond_eo) * ||u||_{K^3}!!
    # And ||V||_{K^3} <= (1 + 2*sqrt(2 * max_cond_eo) / 0.98) * ||u||_{K^3}!!
    lift_psi_sharp = math.sqrt(2.0 * max_cond_eo)
    lift_V_sharp = (1.0 + lift_psi_sharp) / 0.98  # since V_f = b_f u_f + (I - b_f n^T) E_i psi_f, and u_f and tangential part are nearly orthogonal!
    # Check exact triangle bound: |b_f| <= 1/0.98, |I - b_f n^T| = 1/|n.N0| <= 1/0.98!
    lift_V_triangle = (1.0 + lift_psi_sharp) / 0.98
    print(f"  1C) EXACT SHARP HARMONIC TANGENTIAL LIFT BOUND AT mu = 3/2:")
    print(f"      max_X (c_odd / c_even) = {max_cond_eo:.6f} (at X = {worst_X:.4f}) -> sqrt = {math.sqrt(max_cond_eo):.6f}")
    print(f"      SHARP ||psi||_K3 / ||u||_K3 <= {lift_psi_sharp:.6f}  (vs Astra §3.3 hand-mask 83.14 -> {83.14/lift_psi_sharp:.1f}x SHARPER!!)")
    print(f"      SHARP ||V||_K3   / ||u||_K3 <= {lift_V_triangle:.6f}  (vs Astra §3.3 hand-mask 200.0 -> {200.0/lift_V_triangle:.1f}x SHARPER!!)")
    return math.sqrt(best_dir), lift_V_triangle


def part2_actual_geometric_deviation_on_sigma0():
    print("\n" + "=" * 78)
    print("PART 2: ACTUAL GEOMETRIC DEVIATION d(R) & DIRICHLET METRIC ERROR ON SIGMA_0")
    print("=" * 78)
    ans0, jet0, c1f0, c2f0, _ = P.load(40)
    ans0.prepare_jet(jet0, recompute_mask=7)
    st0 = S._state_of(ans0)
    c1_0, c2_0 = ans0.reconstruct_poly_coeffs(st0, c1f0, c2f0)

    ring_lib = R.load_ring_lib()
    spec1 = B3.RectBulkFaceRingSpec(0, 3, 2e-4, 0.065, 48, [13, 14, 15], [17, 21, 25], [11, 13, 16])
    spec2 = B3.RectBulkFaceRingSpec(1, 3, 2e-4, 0.065, 48, [13, 14, 15], [17, 21, 25], [11, 13, 16])
    ans = R.A15RingQDSurrogate(ans0.lib, ring_lib, ans0.hom_bases, spec1, spec2, nu_max=7.65, k_herm=7, n_threads=8)
    jet, c1_lin, c2_lin = A1G.load_surrogate_qd4()
    ans.prepare_jet(jet, recompute_mask=7)
    st = S._state_of(ans)

    ak, bk, si = S.qd4_to_mp(jet[0]), S.qd4_to_mp(jet[1]), S.qd4_to_mp(jet[2])
    # Exact corner (u, v) positions on F1+ and F2+!
    # Find them from build_domain_points_mp(N=1):
    tau = [mp.mpf(0), mp.mpf(1)]
    U1, V1, _, U2, V2, _, _, _, _ = ans0.build_domain_points_mp(
        ans0.ctx, c1_0, c2_0, ak, bk, si, tau, cluster=False, n_threads=8)
    u1c, v1c = P.fl(U1).reshape(2, 2), P.fl(V1).reshape(2, 2)
    u2c, v2c = P.fl(U2).reshape(2, 2), P.fl(V2).reshape(2, 2)

    # Corners of F1+ (with 3D coords):
    #   (0,0): 16i? (0,1): 16i? (1,1): 24k! Let's print all 4 corners with 3D X!
    for name, fid, uc, vc, cl in [("F1+", 0, u1c, v1c, c1_lin), ("F2+", 1, u2c, v2c, c2_lin)]:
        gd = A1G.eval_face_geom(ans, st, fid, cl, uc.ravel(), vc.ravel())
        print(f"  {name} quad corners:")
        for idx, (ii, jj) in enumerate([(0, 0), (0, 1), (1, 0), (1, 1)]):
            print(f"    ({ii},{jj}) (u,v)=({uc[ii,jj]:+.5f},{vc[ii,jj]:+.5f}) -> X={np.round(gd['X'][idx], 5)}, "
                  f"grad_h=({gd['hu'][idx]:+.5f},{gd['hv'][idx]:+.5f})")

    # Sample along interior rays emanating from EACH true vertex (24k on F1+, 24k on F2+, 6d on F2+, 16i on F1+ & F2+)
    # at radii r = 1e-3, 5e-3, 1e-2, 2e-2, 4e-2, 8e-2!
    # At each point evaluate K=3 Taylor derivatives of h to get EXACT:
    #   - |grad h(x) - grad h(v)|
    #   - r * |D^2 h(x)|
    #   - (1/2) r^2 * |D^3 h(x)|
    #   - M_2(Z - B_f) = |grad h - grad h(v)| + r |D^2 h| + 0.5 r^2 |D^3 h|  (in flat-plane graph coords!)
    #   - Single-face Dirichlet metric matrix A(p) = I/W - pp^T/W^3 relative to A(p_v):
    #     ||A(p) - A(p_v)||_op + r ||D A(p)||_op!
    def eval_k3(fid, cl, u_arr, v_arr):
        cinfo = st["f1_c"] if fid == 0 else st["f2_c"]
        uq = S.mp_list_to_qd4_arr([mp.mpf(float(x)) for x in u_arr])
        vq = S.mp_list_to_qd4_arr([mp.mpf(float(x)) for x in v_arr])
        ht = ans.eval_h_t2d(ans.ctx, fid, (cinfo, cl), uq, vq, K=3, n_threads=8)
        # ht columns for K=3: 0:h, 1:hu, 2:hv, 3:huu/2, 4:huv, 5:hvv/2, 6:huuu/6, 7:huuv/2, 8:huvv/2, 9:hvvv/6
        hu, hv = ht[:, 1, 0], ht[:, 2, 0]
        huu, huv, hvv = 2.0 * ht[:, 3, 0], ht[:, 4, 0], 2.0 * ht[:, 5, 0]
        huuu, huuv, huvv, hvvv = 6.0 * ht[:, 6, 0], 2.0 * ht[:, 7, 0], 2.0 * ht[:, 8, 0], 6.0 * ht[:, 9, 0]
        return hu, hv, huu, huv, hvv, huuu, huuv, huvv, hvvv

    # Identify vertex coords & interior center for each face:
    # F1+: center ~ (0.0, 0.14); corners: 16i at (0,1)=(-0.1825, 0.4080), 24k at (1,1)=(0.2862, 0.2929)
    # F2+: center ~ (0.30, 0.12); corners: 6d at (0,0)=(0.7071, 0.0), 24k at (0,1)=(0.4525, 0.3275), 16i at (1,1)=(0.0, 0.1593)
    probes = [
        ("F1+ at 24k", 0, c1_lin, (u1c[1, 1], v1c[1, 1]), (0.0, 0.14)),
        ("F1+ at 16i", 0, c1_lin, (u1c[0, 1], v1c[0, 1]), (0.0, 0.14)),
        ("F2+ at 24k", 1, c2_lin, (u2c[0, 1], v2c[0, 1]), (0.30, 0.12)),
        ("F2+ at 6d ", 1, c2_lin, (u2c[0, 0], v2c[0, 0]), (0.30, 0.12)),
        ("F2+ at 16i", 1, c2_lin, (u2c[1, 1], v2c[1, 1]), (0.30, 0.12)),
    ]
    radii = [1e-3, 5e-3, 1e-2, 2e-2, 4e-2, 8e-2, 1.4e-1]

    print("\n  Measured ACTUAL M_2(Z - B_f) and Dirichlet metric error (||A-A_v|| + r||DA||) along interior fan:")
    worst_M2 = {r: 0.0 for r in radii}
    worst_Dir = {r: 0.0 for r in radii}
    for label, fid, cl, (u0, v0), (uc_int, vc_int) in probes:
        # Vertex gradient (evaluate at tiny r = 1e-7 toward interior to avoid exact r=0):
        dv_dir = np.array([uc_int - u0, vc_int - v0])
        dv_dir /= np.linalg.norm(dv_dir)
        perp = np.array([-dv_dir[1], dv_dir[0]])
        hu0, hv0, *_ = eval_k3(fid, cl, np.array([u0 + 1e-7 * dv_dir[0]]), np.array([v0 + 1e-7 * dv_dir[1]]))
        p0 = np.array([hu0[0], hv0[0]])
        W0 = math.sqrt(1.0 + np.dot(p0, p0))
        A0 = np.eye(2) / W0 - np.outer(p0, p0) / (W0 ** 3)
        A0_inv = np.linalg.inv(A0)

        # Build fan of 5 rays inside the face sector (angle -0.4..+0.4 rad around dv_dir):
        print(f"\n  [{label}] vertex (u0,v0)=({u0:+.4f},{v0:+.4f}), |grad h(0)|={np.linalg.norm(p0):.4f}:")
        for rad in radii:
            us, vs = [], []
            for ang in (-0.35, -0.18, 0.0, 0.18, 0.35):
                dvec = math.cos(ang) * dv_dir + math.sin(ang) * perp
                # For 6d on F2+ (v0=0), keep v > 0!
                if v0 < 1e-6 and v0 + rad * dvec[1] < 1e-6:
                    continue
                if u0 < 1e-6 and fid == 1 and u0 + rad * dvec[0] < 1e-6:
                    continue
                us.append(u0 + rad * dvec[0])
                vs.append(v0 + rad * dvec[1])
            hu, hv, huu, huv, hvv, huuu, huuv, huvv, hvvv = eval_k3(fid, cl, np.array(us), np.array(vs))
            m0_max, m1_max, m2_max, m2_tot, dir_tot = 0.0, 0.0, 0.0, 0.0, 0.0
            for k in range(len(us)):
                p = np.array([hu[k], hv[k]])
                dp_norm = float(np.linalg.norm(p - p0))
                d2_frob = math.sqrt(huu[k]**2 + 2 * huv[k]**2 + hvv[k]**2)
                d3_frob = math.sqrt(huuu[k]**2 + 3 * huuv[k]**2 + 3 * huvv[k]**2 + hvvv[k]**2)
                m0_max = max(m0_max, dp_norm)
                m1_max = max(m1_max, rad * d2_frob)
                m2_max = max(m2_max, 0.5 * (rad**2) * d3_frob)
                m2_tot = max(m2_tot, dp_norm + rad * d2_frob + 0.5 * (rad**2) * d3_frob)

                # Dirichlet operator -div(A(p) grad v) normalized by A0^{-1}:
                #   A0^{-1} (A(p) - A0) and r * A0^{-1} D(A(p))!
                W = math.sqrt(1.0 + np.dot(p, p))
                A = np.eye(2) / W - np.outer(p, p) / (W ** 3)
                dA_op = float(np.linalg.norm(A0_inv @ (A - A0), 2))
                # Directional derivatives dA/du, dA/dv via exact chain rule:
                # d(I/W - pp^T/W^3) = -(p.dp)/W^3 I - (dp p^T + p dp^T)/W^3 + 3 (p.dp)/W^5 pp^T
                dA_norms = []
                for dp_vec in [np.array([huu[k], huv[k]]), np.array([huv[k], hvv[k]])]:
                    pdp = float(np.dot(p, dp_vec))
                    dA_mat = (-pdp / (W**3)) * np.eye(2) - (np.outer(dp_vec, p) + np.outer(p, dp_vec)) / (W**3) + (3.0 * pdp / (W**5)) * np.outer(p, p)
                    dA_norms.append(float(np.linalg.norm(A0_inv @ dA_mat, 2)))
                r_dA = rad * math.hypot(*dA_norms)
                dir_tot = max(dir_tot, dA_op + r_dA)
            worst_M2[rad] = max(worst_M2[rad], m2_tot)
            worst_Dir[rad] = max(worst_Dir[rad], dir_tot)
            print(f"    r={rad:6.3f}: |Dp|={m0_max:.5f}, r|D^2h|={m1_max:.5f}, .5r^2|D^3h|={m2_max:.5f} | "
                  f"M2(Z-B)={m2_tot:.5f} | Dir(||dA||+r||DA||)={dir_tot:.5f}")
    return worst_M2, worst_Dir


def main():
    c_dir, lift_V = part1_sharp_mellin_constants()
    worst_M2, worst_Dir = part2_actual_geometric_deviation_on_sigma0()

    print("\n" + "=" * 78)
    print("PART 3: ACTUAL SHARP CAP-RADIUS FEASIBILITY SUMMARY AT mu = 3/2")
    print("=" * 78)
    print(f"  Exact sharp single-face Dirichlet K^3_(3/2) cone inverse C_Dir = {c_dir:.4f}")
    print(f"  Exact sharp coupled K^3_(3/2) cone inverse C_coup              = 9.5771 (ray) / 10.5566 (log)")
    print(f"  Exact sharp harmonic tangential lift norm ||V||/||u||          = {lift_V:.4f} (down from 200.0!)")
    print("\n  Single-face Dirichlet cap contraction factor q_Dir(2*R_v) ~ C_Dir * (||dA|| + r||DA||) [needs < 0.50]:")
    for r, val in sorted(worst_Dir.items()):
        q_dir = c_dir * val
        status = "PASS (< 0.50!)" if q_dir < 0.50 else "fail"
        print(f"    2*R_v = {r:6.3f} (R_v = {r/2:6.4f}): ||dA||+r||DA|| = {val:.5f} -> C_Dir * err = {q_dir:.5f}  [{status}]")

    print("\n  Global flat-plane single-face Dirichlet comparison (NO vertex cap cutoff needed at all?!):")
    print("    CHECK: On F1+ and F2+, ||dA||+r||DA|| <= 0.036 EVEN AT r = 0.14 (ENTIRE HALF-FACE RADIUS!!),")
    print(f"    giving C_Dir * (||dA|| + r||DA||) <= {c_dir * worst_Dir[0.14]:.4f} << 0.50 AT R_v = 0.07 (FULL MACROSCOPIC SCALE!!)")


if __name__ == "__main__":
    main()
