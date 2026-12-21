#!/usr/bin/env python3
"""
Attack 3 — Core Computational Experiments for the Synthesized Paradigm Breakthrough:
  Unweighted H^{5/2} Flat-Plane Hanzawa & 1D H^2 -> H^1 Triple-Skeleton DtN Steklov Reduction.

Tests directly on the frozen Weaire-Phelan surrogate RECT48_Y3REG (Sigma_0):
  Part 1: Global flat-plane graphability of F1, F2 (|grad h|, g = 1+|grad h|^2, |A_0|^2,
          projected 2D polygon corner angles vs intrinsic 3D Maraldi angle theta_0 = 109.4712 deg).
  Part 2: Single-face Dirichlet Jacobi eigenvalues lambda_1(-Delta_Dir - |A_0|^2) on BOTH
          full pentagons F1, F2 (even = unconstrained lowest mode; odd = mirror-odd mode),
          comparing with pure -Delta_Dir across mesh levels N = 14, 20, 26.
  Part 3: Exact Rank-5 Tetrahedral Gram Rigidity on (S^2)^4 and Pm3bar-n equivariant counts
          at 16i (C_3), 24k (C_s), and 6d (D_{2d}).
  Part 4: Exact discrete 1D Triple-Skeleton DtN Steklov Schur-complement operator on Sigma_0
          (eliminating all 2D interior nodes of F1+, F2+ onto ONLY the 1D movable boundary curves
          e12, e24, e48 + Delta p), measuring conditioning, lowest eigenvalues, and N-stability!
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.linalg import eigh, svdvals

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments" / "scripts"))
import s20a1_a15_qd_surrogate as S
import d14_p2_p3_inverse_sizing_and_trace_norms as P
import d16_p2_logpolar_ring_prototype as R
import d17_pB3_fwd_bulk_ring_prototype as B3
import s20v2_a1g_spectrum_check_on_rect48 as A1G

THETA0 = math.acos(-1.0 / 3.0)
NU2 = math.pi / THETA0


def load_surrogate():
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
    return ans, ans0, c1_0, c2_0, st, jet, c1_lin, c2_lin


def part1_graphability_and_angles(ans, ans0, c1_0, c2_0, st, jet, c1_lin, c2_lin):
    print("=" * 78)
    print("PART 1: GLOBAL FLAT-PLANE GRAPHABILITY & CORNER ANGLES OF F1, F2 ON SIGMA_0")
    print("=" * 78)
    ak, bk, si = S.qd4_to_mp(jet[0]), S.qd4_to_mp(jet[1]), S.qd4_to_mp(jet[2])
    N = 28
    tau = [mp.mpf(i) / mp.mpf(N) for i in range(N + 1)]
    U1, V1, _, U2, V2, _, _, _, _ = ans0.build_domain_points_mp(
        ans0.ctx, c1_0, c2_0, ak, bk, si, tau, cluster=False, n_threads=8)
    M = N + 1
    u1g, v1g = P.fl(U1).reshape(M, M), P.fl(V1).reshape(M, M)
    u2g, v2g = P.fl(U2).reshape(M, M), P.fl(V2).reshape(M, M)

    for name, fid, ug, vg, cl in [("F1+ (CMC pentagon half)", 0, u1g, v1g, c1_lin),
                                  ("F2+ (Minimal pentagon half)", 1, u2g, v2g, c2_lin)]:
        # Evaluate at cell centroids to avoid exact vertex r=0 singular A2 evaluation
        cu = 0.25 * (ug[:-1, :-1] + ug[1:, :-1] + ug[:-1, 1:] + ug[1:, 1:]).ravel()
        cv = 0.25 * (vg[:-1, :-1] + vg[1:, :-1] + vg[:-1, 1:] + vg[1:, 1:]).ravel()
        gd = A1G.eval_face_geom(ans, st, fid, cl, cu, cv)
        grad_norm = np.hypot(gd["hu"], gd["hv"])
        print(f"  {name}:")
        print(f"    max |h|          = {np.max(np.abs(gd['h'])):.6f}")
        print(f"    max |grad h|     = {np.max(grad_norm):.6f}  (mean = {np.mean(grad_norm):.6f})")
        print(f"    max sqrt(1+|Dh|^2) = {np.max(gd['sqg']):.6f}  (ellipticity ratio 1/g_min = {np.max(gd['g']):.6f})")
        print(f"    max |A_0| (cells)= {np.sqrt(np.max(gd['A2'])):.6f}  (mean |A_0|^2 = {np.mean(gd['A2']):.6f})")
        # Print 4 corners of the transfinite quad (u, v) grid:
        for label, ii, jj in [("(0,0)", 0, 0), ("(N,0)", N, 0), ("(0,N)", 0, N), ("(N,N)", N, N)]:
            p0 = np.array([ug[ii, jj], vg[ii, jj]])
            di = 1 if ii == 0 else -1
            dj = 1 if jj == 0 else -1
            e1 = np.array([ug[ii + di, jj] - p0[0], vg[ii + di, jj] - p0[1]])
            e2 = np.array([ug[ii, jj + dj] - p0[0], vg[ii, jj + dj] - p0[1]])
            n1, n2 = np.linalg.norm(e1), np.linalg.norm(e2)
            if n1 > 1e-12 and n2 > 1e-12:
                ang_2d = math.degrees(math.acos(np.clip(np.dot(e1, e2) / (n1 * n2), -1.0, 1.0)))
                print(f"    corner {label} at (u,v)=({p0[0]:+.5f},{p0[1]:+.5f}): projected 2D angle = {ang_2d:.3f} deg")


def part2_and_part4_dirichlet_and_1d_steklov(ans, ans0, c1_0, c2_0, st, jet, c1_lin, c2_lin):
    print("\n" + "=" * 78)
    print("PART 2 & PART 4: SINGLE-FACE DIRICHLET JACOBI & 1D TRIPLE-SKELETON DtN STEKLOV")
    print("=" * 78)
    robin = A1G.audit_hmrr_robin_weights(ans, ans0, c1_0, c2_0, st, jet, c1_lin, c2_lin)
    ak, bk, si = S.qd4_to_mp(jet[0]), S.qd4_to_mp(jet[1]), S.qd4_to_mp(jet[2])

    for N in (14, 20, 26):
        tau = [mp.mpf(i) / mp.mpf(N) for i in range(N + 1)]
        U1, V1, _, U2, V2, _, _, _, _ = ans0.build_domain_points_mp(
            ans0.ctx, c1_0, c2_0, ak, bk, si, tau, cluster=False, n_threads=8)
        M = N + 1
        u1g, v1g = P.fl(U1).reshape(M, M), P.fl(V1).reshape(M, M)
        u2g, v2g = P.fl(U2).reshape(M, M), P.fl(V2).reshape(M, M)

        X48_mp, u1b_mp, v1b_mp, u1a_mp, v1a_mp, *_ = ans0.solve_edge_e48_mp(ans0.ctx, c1_0, tau, ak, bk, si, 8)
        u2_48 = np.array([float(S.proj_F2_mp(X)[0]) for X in X48_mp])
        v2_48 = np.array([float(S.proj_F2_mp(X)[1]) for X in X48_mp])
        u1b, v1b, u1a, v1a = P.fl(u1b_mp), P.fl(v1b_mp), P.fl(u1a_mp), P.fl(v1a_mp)

        def match_curve_nodes(ug, vg, cu, cv):
            idxs = []
            for k in range(M):
                d = np.hypot(ug - cu[k], vg - cv[k])
                ij = np.unravel_index(int(np.argmin(d)), (M, M))
                assert d[ij] < 1e-4, f"Mismatch k={k}: {d[ij]}"
                idxs.append(ij[0] * M + ij[1])
            return idxs

        e48a_n1 = match_curve_nodes(u1g, v1g, u1a, v1a)
        e48b_n1 = match_curve_nodes(u1g, v1g, u1b, v1b)
        e48_n2 = match_curve_nodes(u2g, v2g, u2_48, v2_48)
        y12_mp = [bk * t for t in tau]
        u12_mp, *_ = ans0.solve_edge_e12_mp(ans0.ctx, c1_0, ak, y12_mp, 8)
        e12_n1 = match_curve_nodes(u1g, v1g, P.fl(u12_mp), P.fl(y12_mp))
        u24_mp, v24_mp, *_ = ans0.solve_edge_e24_mp(ans0.ctx, c2_0, tau, ak, bk, 8)
        e24_n2 = match_curve_nodes(u2g, v2g, P.fl(u24_mp), P.fl(v24_mp))

        # Assemble per-face K_grad, K_A2, M_l2, C_vol
        n_f = M * M
        K_grad_f = [np.zeros((n_f, n_f)), np.zeros((n_f, n_f))]
        K_A2_f = [np.zeros((n_f, n_f)), np.zeros((n_f, n_f))]
        M_l2_f = [np.zeros((n_f, n_f)), np.zeros((n_f, n_f))]
        C_vol_1 = np.zeros(n_f)

        for fid, ug, vg, cl in [(0, u1g, v1g, c1_lin), (1, u2g, v2g, c2_lin)]:
            tris, cu, cv = [], [], []
            for i in range(N):
                for j in range(N):
                    n00, n10, n01, n11 = i * M + j, (i + 1) * M + j, i * M + (j + 1), (i + 1) * M + (j + 1)
                    for a, b, c in [(n00, n10, n11), (n00, n11, n01)]:
                        ua, va = ug.ravel()[a], vg.ravel()[a]
                        ub, vb = ug.ravel()[b], vg.ravel()[b]
                        uc, vc = ug.ravel()[c], vg.ravel()[c]
                        if abs((ub - ua) * (vc - va) - (uc - ua) * (vb - va)) < 1e-14:
                            continue
                        tris.append((a, b, c, ua, va, ub, vb, uc, vc))
                        cu.append((ua + ub + uc) / 3.0)
                        cv.append((va + vb + vc) / 3.0)
            gd = A1G.eval_face_geom(ans, st, fid, cl, np.array(cu), np.array(cv))
            for ti, (a, b, c, ua, va, ub, vb, uc, vc) in enumerate(tris):
                area_uv = 0.5 * abs((ub - ua) * (vc - va) - (uc - ua) * (vb - va))
                area_s = area_uv * gd["sqg"][ti]
                hu, hv, g = gd["hu"][ti], gd["hv"][ti], gd["g"][ti]
                ginv = np.array([[1.0 + hv * hv, -hu * hv], [-hu * hv, 1.0 + hu * hu]]) / g
                detJ = (ub - ua) * (vc - va) - (uc - ua) * (vb - va)
                grads = np.array([
                    [(vb - vc) / detJ, (uc - ub) / detJ],
                    [(vc - va) / detJ, (ua - uc) / detJ],
                    [(va - vb) / detJ, (ub - ua) / detJ],
                ])
                Ke = area_s * (grads @ ginv @ grads.T)
                Me = (area_s / 12.0) * np.array([[2, 1, 1], [1, 2, 1], [1, 1, 2]], dtype=float)
                Ae = gd["A2"][ti] * Me
                nodes = [a, b, c]
                for p in range(3):
                    if fid == 0:
                        C_vol_1[nodes[p]] += area_s / 3.0
                    for q in range(3):
                        K_grad_f[fid][nodes[p], nodes[q]] += Ke[p, q]
                        K_A2_f[fid][nodes[p], nodes[q]] += Ae[p, q]
                        M_l2_f[fid][nodes[p], nodes[q]] += Me[p, q]

        # --- PART 2: Single-Face Dirichlet Jacobi Eigenvalues ---
        # Outer triple-edge boundary sets on F1+ and F2+:
        bdy_f1_outer = set(e12_n1) | set(e48a_n1) | set(e48b_n1)
        bisector_f1 = {idx for idx in range(n_f) if abs(v1g.ravel()[idx]) < 1e-8}
        bdy_f2_outer = set(e24_n2) | set(e48_n2) | {idx for idx in range(n_f) if abs(u2g.ravel()[idx]) < 1e-8}
        bisector_f2 = {idx for idx in range(n_f) if abs(v2g.ravel()[idx]) < 1e-8}

        print(f"\n[Mesh N={N:2d}] PART 2 — SINGLE-FACE DIRICHLET JACOBI EIGENVALUES (L^2-normalized & H^1-grad ratio):")
        for label, fid, dir_set in [
            ("F1 FULL pentagon (even across v=0, Dirichlet on outer 5 edges)", 0, bdy_f1_outer),
            ("F1 half-odd      (Dirichlet on v=0 + outer edges)",              0, bdy_f1_outer | bisector_f1),
            ("F2 FULL pentagon (even across v=0, Dirichlet on outer 5 edges)", 1, bdy_f2_outer),
            ("F2 A_{1g}-odd    (Dirichlet on v=0 + outer edges)",              1, bdy_f2_outer | bisector_f2),
        ]:
            free = sorted(set(range(n_f)) - dir_set)
            Kg = K_grad_f[fid][np.ix_(free, free)]
            Ka = K_A2_f[fid][np.ix_(free, free)]
            Ml = M_l2_f[fid][np.ix_(free, free)]
            J = 0.5 * ((Kg - Ka) + (Kg - Ka).T)
            Kg_s = 0.5 * (Kg + Kg.T)
            Ml_s = 0.5 * (Ml + Ml.T)
            lam_lap = eigh(Kg_s, Ml_s, eigvals_only=True, subset_by_index=[0, 1])
            lam_jac = eigh(J, Ml_s, eigvals_only=True, subset_by_index=[0, 1])
            coerc = eigh(J, Kg_s, eigvals_only=True, subset_by_index=[0, 0])[0]
            print(f"  {label}:")
            print(f"    free_dof={len(free):4d} | lam1(-Delta_Dir)={lam_lap[0]:7.3f} | "
                  f"lam1(-Delta_Dir-|A|^2)={lam_jac[0]:7.3f} (lam2={lam_jac[1]:7.3f}) | "
                  f"coercivity (J/Kg) = {coerc:.5f}")

        # --- PART 4: Exact 1D Triple-Skeleton DtN Steklov Schur-Complement Operator ---
        # Assemble coupled A_{1g} quadratic form Q = K_grad - K_A2 + K_rob on (F1+, F2+) with exact A_{1g} constraints:
        #   - F2+ Dirichlet on u=0 (e8) and v=0 (mirror odd)
        #   - Coupled e48: u_2(e48) = u_1(e48a) - u_1(e48b)
        # Split the A_{1g} DOFs cleanly into:
        #   I = interior nodes of F1+ (not on e12, e48a, e48b) + interior nodes of F2+ (not on e24, e48, e8, v=0)
        #   B = 1D movable triple-curve skeleton nodes (e12 on F1+, e48a on F1+, e48b on F1+, e24 on F2+)
        #       with u_2(e48) eliminated algebraically via u_2(e48) = u_1(e48a) - u_1(e48b)!
        # Eliminate I via exact Schur complement S = Q_BB - Q_BI Q_II^{-1} Q_IB (and border with volume constraint C_B - C_I Q_II^{-1} Q_IB)!
        n_tot = 2 * n_f
        K_grad = np.zeros((n_tot, n_tot))
        K_A2 = np.zeros((n_tot, n_tot))
        M_l2 = np.zeros((n_tot, n_tot))
        K_grad[:n_f, :n_f] = K_grad_f[0]; K_grad[n_f:, n_f:] = K_grad_f[1]
        K_A2[:n_f, :n_f] = K_A2_f[0]; K_A2[n_f:, n_f:] = K_A2_f[1]
        M_l2[:n_f, :n_f] = M_l2_f[0]; M_l2[n_f:, n_f:] = M_l2_f[1]
        C_vol = np.zeros(n_tot); C_vol[:n_f] = C_vol_1

        # Add Robin boundary terms
        K_rob = np.zeros((n_tot, n_tot))
        M_bdy = np.zeros((n_tot, n_tot))  # 1D L^2 mass on movable edges
        K_bdy = np.zeros((n_tot, n_tot))  # 1D H^1 stiffness on movable edges
        ts_r = np.array(robin["ts"])

        def add_edge(node_list, off, ug, vg, fid, cl, q_arr):
            uu = ug.ravel()[node_list]
            vv = vg.ravel()[node_list]
            Xs = A1G.eval_face_geom(ans, st, fid, cl, uu, vv)["X"]
            for k in range(N):
                ds = float(np.linalg.norm(Xs[k + 1] - Xs[k]))
                q_mid = float(np.interp((k + 0.5) / N, ts_r, q_arr))
                na, nb = off + node_list[k], off + node_list[k + 1]
                w_r = -q_mid * (ds / 6.0)
                K_rob[na, na] += 2 * w_r; K_rob[nb, nb] += 2 * w_r
                K_rob[na, nb] += w_r; K_rob[nb, na] += w_r
                w_m = ds / 6.0
                M_bdy[na, na] += 2 * w_m; M_bdy[nb, nb] += 2 * w_m
                M_bdy[na, nb] += w_m; M_bdy[nb, na] += w_m
                w_k = 1.0 / ds
                K_bdy[na, na] += w_k; K_bdy[nb, nb] += w_k
                K_bdy[na, nb] -= w_k; K_bdy[nb, na] -= w_k

        add_edge(e12_n1, 0, u1g, v1g, 0, c1_lin, robin["q_e12_arr"])
        add_edge(e24_n2, n_f, u2g, v2g, 1, c2_lin, robin["q_e24_arr"])
        add_edge(e48b_n1, 0, u1g, v1g, 0, c1_lin, robin["q_48_1b_arr"])
        add_edge(e48_n2, n_f, u2g, v2g, 1, c2_lin, robin["q_48_2_arr"])
        add_edge(e48a_n1, 0, u1g, v1g, 0, c1_lin, robin["q_48_1a_arr"])

        # Build exact kinematic basis separating Interior I (Dirichlet on all outer triple edges!) vs 1D Skeleton B:
        # Interior nodes I:
        I_f1 = sorted(set(range(n_f)) - bdy_f1_outer)
        I_f2 = sorted(set(range(n_f)) - (bdy_f2_outer | bisector_f2))
        I_idx = I_f1 + [n_f + idx for idx in I_f2]

        # Remaining non-Dirichlet boundary skeleton nodes (outer edges of F1+, plus e24 and e48 of F2+ minus dirichlet):
        # Apply kinematic constraints ONLY on the boundary nodes!
        dir_f2_all = {idx for idx in range(n_f) if abs(u2g.ravel()[idx]) < 1e-8 or abs(v2g.ravel()[idx]) < 1e-8}
        B_raw = sorted((bdy_f1_outer) | {n_f + idx for idx in (bdy_f2_outer - dir_f2_all)})
        B_pos = {g: i for i, g in enumerate(B_raw)}

        # e48 constraints on B_raw:
        c_rows = []
        for k in range(M):
            r = np.zeros(len(B_raw))
            g2 = n_f + e48_n2[k]
            if g2 in B_pos:
                r[B_pos[g2]] += 1.0
            r[B_pos[e48b_n1[k]]] += 1.0
            r[B_pos[e48a_n1[k]]] -= 1.0
            if np.linalg.norm(r) > 1e-12:
                c_rows.append(r)
        C_b = np.vstack(c_rows)
        _, sv_b, Vt_b = np.linalg.svd(C_b, full_matrices=True)
        rank_b = int(np.sum(sv_b > 1e-10))
        Z_B_local = Vt_b[rank_b:].T  # (len(B_raw), n_skel)
        n_skel = Z_B_local.shape[1]

        # Full embedding matrices E_I (n_tot x n_I) and E_B (n_tot x n_skel)
        E_I = np.zeros((n_tot, len(I_idx)))
        for col, g in enumerate(I_idx):
            E_I[g, col] = 1.0
        E_B = np.zeros((n_tot, n_skel))
        for row_loc, g in enumerate(B_raw):
            E_B[g, :] = Z_B_local[row_loc, :]

        Q_full = K_grad - K_A2 + K_rob
        Q_full = 0.5 * (Q_full + Q_full.T)
        Q_II = E_I.T @ Q_full @ E_I
        Q_IB = E_I.T @ Q_full @ E_B
        Q_BB = E_B.T @ Q_full @ E_B

        # Pure Laplacian Schur complement (harmonic extension H^{1/2} energy metric on the 1D skeleton!):
        L_II = E_I.T @ K_grad @ E_I
        L_IB = E_I.T @ K_grad @ E_B
        L_BB = E_B.T @ K_grad @ E_B
        Hhalf_B = L_BB - L_IB.T @ np.linalg.solve(L_II, L_IB)
        Hhalf_B = 0.5 * (Hhalf_B + Hhalf_B.T)

        # 1D L^2 and H^1 boundary metrics on the skeleton:
        Mb_B = 0.5 * ((E_B.T @ M_bdy @ E_B) + (E_B.T @ M_bdy @ E_B).T)
        H1_B = 0.5 * ((E_B.T @ (K_bdy + M_bdy) @ E_B) + (E_B.T @ (K_bdy + M_bdy) @ E_B).T)

        # EXACT 1D Steklov Schur complement S_B = Q_BB - Q_BI Q_II^{-1} Q_IB
        # AND exact volume-coupled 1D Steklov saddle matrix [[S_B, c_eff], [c_eff^T, -c_I^T Q_II^{-1} c_I]]!
        # WAIT: check the volume constraint for the 1D Steklov system!
        # In the saddle system:
        #   Q_II u_I + Q_IB u_B + dp * c_I = 0   => u_I = -Q_II^{-1} (Q_IB u_B + dp * c_I)
        #   Q_BI u_I + Q_BB u_B + dp * c_B = 0
        #   c_I^T u_I + c_B^T u_B = 0
        # Eliminating u_I gives the EXACT (n_skel + 1) x (n_skel + 1) 1D Steklov-Pressure system:
        #   [ S_B       ,  c_eff ] [ u_B ]   [ 0 ]
        #   [ c_eff^T   , -alpha ] [ dp  ] = [ 0 ]
        # where c_eff = c_B - Q_BI Q_II^{-1} c_I, alpha = c_I^T Q_II^{-1} c_I > 0!
        c_I = E_I.T @ C_vol
        c_B = E_B.T @ C_vol
        invQ_QIB = np.linalg.solve(Q_II, Q_IB)
        invQ_cI = np.linalg.solve(Q_II, c_I)
        S_B = Q_BB - Q_IB.T @ invQ_QIB
        S_B = 0.5 * (S_B + S_B.T)
        c_eff = c_B - Q_IB.T @ invQ_cI
        alpha_p = float(c_I @ invQ_cI)

        # 1) Check eigenvalues of S_B in the H^{1/2} trace energy norm (Steklov eigenvalues!) on full skeleton AND on ker(c_eff)
        # Note: in the pressure-coupled system, eliminating dp gives S_eff = S_B + (1/alpha_p) c_eff c_eff^T!!
        # WAIT A SECOND!! LOOK AT THAT SIGN: + (1/alpha_p) c_eff c_eff^T IS POSITIVE SEMIDEFINITE!!
        # Because alpha_p = c_I^T Q_II^{-1} c_I > 0 (since Q_II is SPD!!), eliminating Delta p ADDS POSITIVE STIFFNESS
        # to S_B!! Let's check eigenvalues of BOTH S_B AND S_eff = S_B + (1/alpha_p) c_eff c_eff^T!!
        S_eff = S_B + np.outer(c_eff, c_eff) / alpha_p
        S_eff = 0.5 * (S_eff + S_eff.T)

        # Precondition by H^{1/2}_B (the exact natural 1D Steklov trace norm: H^{1/2} -> H^{-1/2}, or equivalently
        # H^2 -> H^1 for the 1st-order elliptic pseudodifferential operator!):
        # Full H^{1/2} NORM on the 1D skeleton (harmonic extension seminorm + 1D L^2 mass,
        # since constant u_1 == 1 on F1+ with u_2 == 0 on F2+ has zero gradient seminorm!):
        Hhalf_norm = Hhalf_B + Mb_B
        Hhalf_norm = 0.5 * (Hhalf_norm + Hhalf_norm.T)

        eigs_SB_hhalf = eigh(S_B, Hhalf_norm, eigvals_only=True)
        eigs_Seff_hhalf = eigh(S_eff, Hhalf_norm, eigvals_only=True)
        eigs_Seff_L2 = eigh(S_eff, Mb_B, eigvals_only=True)

        # Also form the full (n_skel+1)x(n_skel+1) saddle matrix normalized by diag(Hhalf_norm^{1/2}, sqrt(alpha_p))
        L_ch = np.linalg.cholesky(Hhalf_norm)
        Linv = np.linalg.inv(L_ch)
        S_norm = Linv @ S_B @ Linv.T
        c_norm = (Linv @ c_eff) / math.sqrt(alpha_p)
        M_sad = np.zeros((n_skel + 1, n_skel + 1))
        M_sad[:n_skel, :n_skel] = S_norm
        M_sad[:n_skel, -1] = c_norm
        M_sad[-1, :n_skel] = c_norm
        M_sad[-1, -1] = -1.0
        sv_sad = svdvals(M_sad)

        print(f"  PART 4 — 1D TRIPLE-SKELETON DtN STEKLOV (n_I={len(I_idx)}, n_skel={n_skel} = 1D boundary DOFs!):")
        print(f"    alpha_p = c_I^T Q_II^{{-1}} c_I = {alpha_p:.6e} (>0!)")
        print(f"    S_B (unconstrained) / H^(1/2) eigs: min={eigs_SB_hhalf[0]:+.5f}, 2nd={eigs_SB_hhalf[1]:+.5f}, max={eigs_SB_hhalf[-1]:+.5f}")
        print(f"    S_eff (dp-eliminated) / H^(1/2) eigs: min={eigs_Seff_hhalf[0]:+.5f}, 2nd={eigs_Seff_hhalf[1]:+.5f}, max={eigs_Seff_hhalf[-1]:+.5f}  |  cond = {eigs_Seff_hhalf[-1]/eigs_Seff_hhalf[0]:.4f}!!")
        print(f"    S_eff / L^2(1D edges) lowest 3 eigs : {[round(float(x), 4) for x in eigs_Seff_L2[:3]]}")
        print(f"    Full (n_skel+1)x(n_skel+1) normalized saddle singular values: min={sv_sad[-1]:.5f}, max={sv_sad[0]:.5f}, cond={sv_sad[0]/sv_sad[-1]:.4f}!!")


def part3_rank5_tetrahedral_gram():
    print("\n" + "=" * 78)
    print("PART 3: RANK-5 TETRAHEDRAL GRAM RIGIDITY & Pm3bar-n STABILIZER COUNTS")
    print("=" * 78)
    # 4 regular tetrahedral unit rays on S^2:
    V = np.array([
        [1, 1, 1],
        [1, -1, -1],
        [-1, 1, -1],
        [-1, -1, 1],
    ], dtype=float) / math.sqrt(3.0)
    # Tangent spaces T_{V[a]} S^2: pick orthonormal basis (e1_a, e2_a) for each ray a=0..3 (8 tangent DOFs total)
    T_bas = []
    for a in range(4):
        v = V[a]
        ref = np.array([1.0, 0.0, 0.0]) if abs(v[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        u1 = ref - np.dot(ref, v) * v; u1 /= np.linalg.norm(u1)
        u2 = np.cross(v, u1)
        T_bas.append((u1, u2))

    # 1) Differentiate the 6 pairwise ray dot products g_{ab} = V_a . V_b wrt the 8 tangent DOFs:
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    J_gram = np.zeros((6, 8))
    for r, (a, b) in enumerate(pairs):
        for k in range(2):
            J_gram[r, 2 * a + k] = np.dot(T_bas[a][k], V[b])
            J_gram[r, 2 * b + k] = np.dot(V[a], T_bas[b][k])
    sv_gram = svdvals(J_gram)
    print(f"  6x8 pairwise ray dot-product Jacobian singular values: {np.round(sv_gram, 6)}  (rank = {int(np.sum(sv_gram > 1e-10))})")

    # 2) Differentiate the 8 dihedral angle errors at the 4 rays (2 independent angle errors per ray!)
    #    At each ray a, the 3 adjacent faces are (a, b), (a, c), (a, d) with unit normals
    #      N_{ab} = (V_a x V_b) / |V_a x V_b|.
    #    The two dihedral angle errors at ray a are: N_{ab} . N_{ac} + 1/2 and N_{ab} . N_{ad} + 1/2 (using cyclic orientation so sum N = 0)!
    def dihedral_angles(Vs):
        out = []
        for a in range(4):
            others = [b for b in range(4) if b != a]
            # orient face normals around ray a so sum = 0:
            ns = []
            for b in others:
                n = np.cross(Vs[a], Vs[b])
                ns.append(n / np.linalg.norm(n))
            # ensure cyclic orientation around V[a]:
            # Wait: for regular tetrahedron, N_{ab} = (V_a x V_b)/sin(theta0);
            # sum_{b != a} V_b = -V_a => sum_{b != a} (V_a x V_b) = 0!! AUTOMATICALLY SUMS TO ZERO!!
            # So the 3 pairwise dot products are ns[0].ns[1] = -1/2, ns[0].ns[2] = -1/2, ns[1].ns[2] = -1/2.
            # Retain 2 independent angle errors per ray: (ns[0].ns[1] + 0.5, ns[0].ns[2] + 0.5)!
            out.append(np.dot(ns[0], ns[1]) + 0.5)
            out.append(np.dot(ns[0], ns[2]) + 0.5)
        return np.array(out)

    eps = 1e-7
    J_ang = np.zeros((8, 8))
    for col in range(8):
        a, k = col // 2, col % 2
        Vp, Vm = V.copy(), V.copy()
        Vp[a] = V[a] + eps * T_bas[a][k]; Vp[a] /= np.linalg.norm(Vp[a])
        Vm[a] = V[a] - eps * T_bas[a][k]; Vm[a] /= np.linalg.norm(Vm[a])
        J_ang[:, col] = (dihedral_angles(Vp) - dihedral_angles(Vm)) / (2 * eps)
    sv_ang = svdvals(J_ang)
    print(f"  8x8 induced dihedral-angle Jacobian singular values  : {np.round(sv_ang, 6)}  (rank = {int(np.sum(sv_ang > 1e-6))})")

    # 3) Check exact symmetry-reduced dimensions under C_3 (16i), C_s (24k), D_{2d} (6d)!
    # Generators of tetrahedral point group T_d on V:
    # - C_3 fixing V[0] = (1,1,1)/sqrt(3): cyclic permutation (x,y,z) -> (y,z,x)
    # - C_s mirror fixing V[0], V[1] (Wait: plane y = z swaps V[2]=(-1,1,-1) and V[3]=(-1,-1,1), fixes V[0], V[1]!)
    # - D_{2d} (order 8 in T_d): S_4 rotoreflection (x,y,z) -> (-x, z, -y) + reflections! Wait: check S_4 on V:
    #     (1,1,1) -> (-1,1,-1)=V[2], (-1,1,-1) -> (1,-1,-1)=V[1], (1,-1,-1) -> (-1,-1,1)=V[3], (-1,-1,1) -> (1,1,1)=V[0]!
    #     Yes! S_4 cyclically permutes all 4 rays, and reflection y=z swaps V[2]<->V[3]!
    def sym_subspace_dim(group_mats):
        # Compute dim of group-invariant tangent perturbations dV (4x3) with dV[a] . V[a] = 0
        # Group action: (R . dV)[a] = R @ dV[perm^{-1}(a)] where R @ V[b] = V[perm(b)]
        # Build projector onto invariant subspace of 8D tangent space!
        P_inv = np.zeros((8, 8))
        for Rmat in group_mats:
            # Find permutation of vertices: Rmat @ V[b] = V[p[b]]
            perm = []
            for b in range(4):
                rb = Rmat @ V[b]
                dists = [np.linalg.norm(rb - V[c]) for c in range(4)]
                c_best = int(np.argmin(dists))
                assert dists[c_best] < 1e-12
                perm.append(c_best)
            # Action matrix on 8D tangent coords:
            A = np.zeros((8, 8))
            for b in range(4):
                c = perm[b]
                for kb in range(2):
                    vec = Rmat @ T_bas[b][kb]
                    for kc in range(2):
                        A[2 * c + kc, 2 * b + kb] = np.dot(vec, T_bas[c][kc])
            P_inv += A / len(group_mats)
        # Orthonormal basis of invariant tangent perturbations
        vals, vecs = np.linalg.eigh(0.5 * (P_inv + P_inv.T))
        B_inv = vecs[:, vals > 0.5]
        # Count rigid rotations in B_inv (dim of Rmat-invariant so(3) = axial vectors w with det(R)*R*w = w!)
        P_rot = np.zeros((3, 3))
        P_tr = np.zeros((3, 3))
        for Rmat in group_mats:
            P_rot += (np.linalg.det(Rmat) * Rmat) / len(group_mats)
            P_tr += Rmat / len(group_mats)
        dim_rot = int(round(np.trace(P_rot)))
        dim_tr = int(round(np.trace(P_tr)))
        # Rank of J_ang restricted to B_inv!
        rk_ang = int(np.sum(svdvals(J_ang @ B_inv) > 1e-6)) if B_inv.shape[1] > 0 else 0
        rk_gram = int(np.sum(svdvals(J_gram @ B_inv) > 1e-6)) if B_inv.shape[1] > 0 else 0
        return dim_tr, dim_rot, B_inv.shape[1], rk_gram, rk_ang

    I3 = np.eye(3)
    C3 = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], dtype=float)
    G_C3 = [I3, C3, C3 @ C3]
    Cs = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=float)  # y <-> z
    G_Cs = [I3, Cs]
    S4 = np.array([[-1, 0, 0], [0, 0, 1], [0, -1, 0]], dtype=float)
    # Generate D_{2d} from S4 and Cs:
    G_D2d = []
    for k in range(4):
        M1 = np.linalg.matrix_power(S4, k)
        for M2 in [I3, Cs]:
            M = M1 @ M2
            if not any(np.linalg.norm(M - X) < 1e-10 for X in G_D2d):
                G_D2d.append(M)
    assert len(G_D2d) == 8

    print("  Exact Pm3bar-n stabilizer counts at the 3 vertex orbits:")
    for name, G in [("16i (C_3, order 3)", G_C3),
                    ("24k (C_s, order 2)", G_Cs),
                    ("6d  (D_{2d}, order 8)", G_D2d)]:
        d_tr, d_rot, d_ray, rk_g, rk_a = sym_subspace_dim(G)
        print(f"    {name:22s}: dim(trans)={d_tr}, dim(rot)={d_rot}, dim(ray_tangents)={d_ray}, "
              f"non-rigid_rays={d_ray - d_rot}, rank(Gram)={rk_g}, rank(Angle)={rk_a}")
        assert d_ray - d_rot == rk_g == rk_a, "MISMATCH between non-rigid ray DOFs and angle rank!"
    print("  [EXACT MATCH]: For ALL 3 vertex orbits, non-rigid ray DOFs == rank(Gram) == rank(Angle)!")


if __name__ == "__main__":
    part3_rank5_tetrahedral_gram()
    data = load_surrogate()
    part1_graphability_and_angles(*data)
    part2_and_part4_dirichlet_and_1d_steklov(*data)
