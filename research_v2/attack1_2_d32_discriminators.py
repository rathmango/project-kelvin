#!/usr/bin/env python3
"""
Attack 1 & Attack 2 — Decisive Core-Lemma Discriminators for D32 Card-3 and D32 Card-2.

Attack 1 (D32 Card-3 — Liu-Oishi piecewise-H^2 bridge kill/survive check):
  Evaluate the exact leading r^{t-2} HMRR Robin weights q_e(r) on e12, e24, and e48
  approaching vertex orbits 24k, 6d, and 16i, and apply them to EVERY Pm3bar-n-allowed
  constant vertex mode (normal trace of allowed vertex translations: 2D at 24k, 1D at 16i,
  0D at 6d; also check constant symmetric/antisymmetric traces on e12, e24, e48!).
  If ANY leading r^{t-2} Robin coefficient fails to cancel on an allowed constant trace,
  the conormal datum behaves as r^{t-2} not in H^{1/2}(e) (int r^{2t-5} dr = +inf),
  blocking piecewise H^2 regularity for the curved resolvent!

Attack 2 (D32 Card-2 — Projection-Free Right-Parametrix Cap Radius R_v at gamma=11/4 vs mu=3/2):
  1. Compute the exact sharp flat-cone Mellin inverse norms (homogeneous interior + nonhomogeneous
     edge lift) at gamma = 2.75 vs mu = 1.50 (below nu_2!).
  2. Measure the ACTUAL leading curved-minus-flat metric & curvature perturbation on Sigma_0
     as a function of r near 24k, 6d, 16i (exact |grad h_rel| = O(r^{t-1}), |A_0| = O(r^{t-2})),
     and compute the SHARP cap radius R_v where C_flat * ||DF(0) - L_cone|| <= 1/4!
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

THETA0 = math.acos(-1.0 / 3.0)
NU2 = math.pi / THETA0  # 1.6442677715360021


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


def attack1_robin_singular_check(ans, ans0, c1_0, c2_0, st, jet, c1_lin, c2_lin):
    print("=" * 78)
    print("ATTACK 1 (D32 Card-3): LEADING r^{t-2} HMRR ROBIN COEFFICIENTS AT 24k, 6d, 16i")
    print("=" * 78)
    ak, bk, si = S.qd4_to_mp(jet[0]), S.qd4_to_mp(jet[1]), S.qd4_to_mp(jet[2])

    # Probe logarithmic radii near both ends of e12, e24, e48!
    # Check endpoint identities first:
    # e12: y in [0, bk]; y=0 is midpoint (mirror v=0 of F1+), y=bk is 24k!
    # e24: t=0 is 6d? t=1 is 24k? Let's print 3D coordinates of t=0 and t=1!
    # e48: t=0 is 16i, t=1 is 24k (or vice versa — check 3D coordinates!).
    eps_list = [1e-4, 3e-4, 1e-3, 3e-3, 1e-2]
    C3T = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], dtype=float)
    n_hex12 = (A1G.N1_0 - 2.0 * A1G.E1_U) / math.sqrt(5.0)

    # --- Inspect exact endpoint 3D coordinates ---
    t_ends = [mp.mpf("0.001"), mp.mpf("0.999")]
    u12_e, *_ = ans0.solve_edge_e12_mp(ans0.ctx, c1_0, ak, [bk * t for t in t_ends], 8)
    g12_e = A1G.eval_face_geom(ans, st, 0, c1_lin, P.fl(u12_e), P.fl([bk * t for t in t_ends]))
    u24_e, v24_e, *_ = ans0.solve_edge_e24_mp(ans0.ctx, c2_0, t_ends, ak, bk, 8)
    g24_e = A1G.eval_face_geom(ans, st, 1, c2_lin, P.fl(u24_e), P.fl(v24_e))
    X48_e, u1b_e, v1b_e, u1a_e, v1a_e, *_ = ans0.solve_edge_e48_mp(ans0.ctx, c1_0, t_ends, ak, bk, si, 8)
    g1b_e = A1G.eval_face_geom(ans, st, 0, c1_lin, P.fl(u1b_e), P.fl(v1b_e))
    print("Endpoint 3D coords:")
    print(f"  e12(t=0.001) = {np.round(g12_e['X'][0], 5)}  |  e12(t=0.999) = {np.round(g12_e['X'][1], 5)}")
    print(f"  e24(t=0.001) = {np.round(g24_e['X'][0], 5)}  |  e24(t=0.999) = {np.round(g24_e['X'][1], 5)}")
    print(f"  e48(t=0.001) = {np.round(g1b_e['X'][0], 5)}  |  e48(t=0.999) = {np.round(g1b_e['X'][1], 5)}")

    # Exact vertex coords:
    V_24k = g12_e["X"][1]  # near (0, bk, ak) or similar
    # Compute exact vertex points at t=0, 1:
    t01 = [mp.mpf(0), mp.mpf(1)]
    u12_01, *_ = ans0.solve_edge_e12_mp(ans0.ctx, c1_0, ak, [bk * t for t in t01], 8)
    X12_01 = A1G.eval_face_geom(ans, st, 0, c1_lin, P.fl(u12_01), P.fl([bk * t for t in t01]))["X"]
    u24_01, v24_01, *_ = ans0.solve_edge_e24_mp(ans0.ctx, c2_0, t01, ak, bk, 8)
    X24_01 = A1G.eval_face_geom(ans, st, 1, c2_lin, P.fl(u24_01), P.fl(v24_01))["X"]
    X48_01, u1b_01, v1b_01, u1a_01, v1a_01, *_ = ans0.solve_edge_e48_mp(ans0.ctx, c1_0, t01, ak, bk, si, 8)
    X48_01_f = np.array([[float(c) for c in x] for x in X48_01])
    print("Exact vertices:")
    print(f"  e12: t=0 {np.round(X12_01[0], 6)} -> t=1 {np.round(X12_01[1], 6)}")
    print(f"  e24: t=0 {np.round(X24_01[0], 6)} -> t=1 {np.round(X24_01[1], 6)}")
    print(f"  e48: t=0 {np.round(X48_01_f[0], 6)} -> t=1 {np.round(X48_01_f[1], 6)}")

    # --- 1) Probe e12 near t=1 (24k vertex!) ---
    ts_12 = [mp.mpf(1) - mp.mpf(e) for e in eps_list]
    # add tiny finite-diff neighbor for tangent
    ts_12_all = []
    for t in ts_12:
        ts_12_all.extend([t - mp.mpf("1e-7"), t, t + mp.mpf("1e-7")])
    y12_all = [bk * t for t in ts_12_all]
    u12_all, *_ = ans0.solve_edge_e12_mp(ans0.ctx, c1_0, ak, y12_all, 8)
    g12 = A1G.eval_face_geom(ans, st, 0, c1_lin, P.fl(u12_all), P.fl(y12_all))
    print("\n--- e12 approaching 24k (t -> 1): checking r^{2-nu2} * q_e12(r) ---")
    for k, eps in enumerate(eps_list):
        i = 3 * k + 1
        r = float(np.linalg.norm(g12["X"][i] - X12_01[1]))
        dX = g12["X"][i + 1] - g12["X"][i - 1]
        tau = dX / np.linalg.norm(dX)
        N1 = g12["N"][i]
        e_cand = np.cross(N1, tau)
        if np.dot(e_cand, A1G.E1_U) < 0:
            e_cand = -e_cand
        eta1 = e_cand / np.linalg.norm(e_cand)
        if np.dot(np.cross(tau, eta1), N1) < 0:
            tau = -tau
        nh = n_hex12 if np.dot(N1, n_hex12) > 0 else -n_hex12
        N2_t = -(N1 - 2.0 * np.dot(N1, nh) * nh)
        k1 = A1G.normal_curv_along_conormal(g12, i, eta1, +1.0)
        q1 = ((-k1) if np.dot(eta1, N2_t) > 0 else (+k1)) / math.sqrt(3.0)
        coeff = q1 * (r ** (2.0 - NU2))
        print(f"  1-t={eps:7.1e}, r={r:9.3e}: kappa_1={k1:+10.4f}, q_e12={q1:+10.4f}, r^(2-t)*q_e12 = {coeff:+.6f}")

    # --- 2) Probe e24 near t=0 AND t=1 (6d and 24k!) ---
    # First find exact n_hex24 from interior points
    ts_m = [mp.mpf(x) for x in np.linspace(0.1, 0.9, 9)]
    u24_m, v24_m, *_ = ans0.solve_edge_e24_mp(ans0.ctx, c2_0, ts_m, ak, bk, 8)
    X24_m = A1G.eval_face_geom(ans, st, 1, c2_lin, P.fl(u24_m), P.fl(v24_m))["X"]
    _, _, Vt24 = np.linalg.svd(X24_m - X24_m.mean(axis=0))
    n_hex24 = Vt24[-1]

    for end_name, t_ref, X_ref, sign in [("e24 near t=0 (6d/24k)", 0, X24_01[0], +1),
                                         ("e24 near t=1 (24k/6d)", 1, X24_01[1], -1)]:
        ts_24 = [mp.mpf(t_ref) + sign * mp.mpf(e) for e in eps_list]
        ts_24_all = []
        for t in ts_24:
            ts_24_all.extend([t - mp.mpf("1e-7"), t, t + mp.mpf("1e-7")])
        u24_a, v24_a, *_ = ans0.solve_edge_e24_mp(ans0.ctx, c2_0, ts_24_all, ak, bk, 8)
        u24_f, v24_f = P.fl(u24_a), P.fl(v24_a)
        g24 = A1G.eval_face_geom(ans, st, 1, c2_lin, u24_f, v24_f)
        print(f"\n--- {end_name} (X_ref={np.round(X_ref, 4)}): checking r^(2-nu2)*q_e24 ---")
        for k, eps in enumerate(eps_list):
            i = 3 * k + 1
            r = float(np.linalg.norm(g24["X"][i] - X_ref))
            dX = g24["X"][i + 1] - g24["X"][i - 1]
            tau = dX / np.linalg.norm(dX)
            N1 = g24["N"][i]
            out_3d = (u24_f[i] - 0.35) * g24["Xu"][i] + (v24_f[i] - 0.10) * g24["Xv"][i]
            e_cand = np.cross(N1, tau)
            if np.dot(e_cand, out_3d) < 0:
                e_cand = -e_cand
            eta1 = e_cand / np.linalg.norm(e_cand)
            if np.dot(np.cross(tau, eta1), N1) < 0:
                tau = -tau
            nh = n_hex24 if np.dot(N1, n_hex24) > 0 else -n_hex24
            N2_t = -(N1 - 2.0 * np.dot(N1, nh) * nh)
            k1 = A1G.normal_curv_along_conormal(g24, i, eta1, +1.0)
            q1 = ((-k1) if np.dot(eta1, N2_t) > 0 else (+k1)) / math.sqrt(3.0)
            coeff = q1 * (r ** (2.0 - NU2))
            print(f"  dt={eps:7.1e}, r={r:9.3e}: kappa_1={k1:+10.4f}, q_e24={q1:+10.4f}, r^(2-t)*q_e24 = {coeff:+.6f}")

    # --- 3) Probe e48 near BOTH ends (16i and 24k!) ---
    for end_name, t_ref, X_ref, sign in [("e48 near t=0", 0, X48_01_f[0], +1),
                                         ("e48 near t=1", 1, X48_01_f[1], -1)]:
        ts_48 = [mp.mpf(t_ref) + sign * mp.mpf(e) for e in eps_list]
        ts_48_all = []
        for t in ts_48:
            ts_48_all.extend([t - mp.mpf("1e-7"), t, t + mp.mpf("1e-7")])
        X48_a, u1b_a, v1b_a, u1a_a, v1a_a, *_ = ans0.solve_edge_e48_mp(ans0.ctx, c1_0, ts_48_all, ak, bk, si, 8)
        u2_f = np.array([float(S.proj_F2_mp(X)[0]) for X in X48_a])
        v2_f = np.array([float(S.proj_F2_mp(X)[1]) for X in X48_a])
        u1b_f, v1b_f, u1a_f, v1a_f = P.fl(u1b_a), P.fl(v1b_a), P.fl(u1a_a), P.fl(v1a_a)
        g1b = A1G.eval_face_geom(ans, st, 0, c1_lin, u1b_f, v1b_f)
        g1a = A1G.eval_face_geom(ans, st, 0, c1_lin, u1a_f, v1a_f)
        g2 = A1G.eval_face_geom(ans, st, 1, c2_lin, u2_f, v2_f)
        print(f"\n--- {end_name} (X_ref={np.round(X_ref, 4)}): checking r^(2-nu2)*q_e48 (1b, 2, 1a) ---")
        for k, eps in enumerate(eps_list):
            i = 3 * k + 1
            r = float(np.linalg.norm(g1b["X"][i] - X_ref))
            dX = g1b["X"][i + 1] - g1b["X"][i - 1]
            tau = dX / np.linalg.norm(dX)
            N_A, N_B, N_C = g1b["N"][i], g2["N"][i], -(C3T @ g1a["N"][i])
            oA = (u1b_f[i] + 0.04) * g1b["Xu"][i] + (v1b_f[i] - 0.14) * g1b["Xv"][i]
            eA = np.cross(N_A, tau); eA = eA if np.dot(eA, oA) > 0 else -eA; eA /= np.linalg.norm(eA)
            if np.dot(np.cross(tau, eA), N_A) < 0:
                tau = -tau
            eB = np.cross(N_B, tau); eB /= np.linalg.norm(eB)
            eC = np.cross(N_C, tau); eC /= np.linalg.norm(eC)
            kA = A1G.normal_curv_along_conormal(g1b, i, eA, +1.0)
            kB = A1G.normal_curv_along_conormal(g2, i, eB, +1.0)
            kC = A1G.normal_curv_along_conormal(g1a, i, C3T.T @ eC, -1.0)
            if np.dot(eA, N_B) > 0:
                qA, qB, qC = (kB - kC) / math.sqrt(3.0), (kC - kA) / math.sqrt(3.0), (kA - kB) / math.sqrt(3.0)
            else:
                qA, qC, qB = (kC - kB) / math.sqrt(3.0), (kB - kA) / math.sqrt(3.0), (kA - kC) / math.sqrt(3.0)
            s = r ** (2.0 - NU2)
            print(f"  dt={eps:7.1e}, r={r:9.3e}: r^(2-t)*[q1b, q2, q1a] = [{s*qA:+.6f}, {s*qB:+.6f}, {s*qC:+.6f}]  |  "
                  f"sum(q)={s*(qA+qB+qC):+.2e}")
            # Also check action on the 2D space of Kirchhoff-compatible constant vertex modes uA + uB + uC = 0!
            # Basis of {uA + uB + uC = 0}: e1 = (1, 0, -1), e2 = (0, 1, -1).
            # In weak form: boundary functional is sum_i q_i u_i v_i, and projected on {vA+vB+vC=0} the conormal jump
            # functional is (qA uA - qC uC, qB uB - qC uC) = M_rob @ (uA, uB)!
            if k == 0:
                M_rob = np.array([[s * (qA + qC), s * qC], [s * qC, s * (qB + qC)]])
                eigs_rob = np.linalg.eigvalsh(M_rob)
                print(f"    -> Projected 2x2 leading r^(t-2) Robin matrix on {{uA+uB+uC=0}} eigvals = {np.round(eigs_rob, 6)}")
                # Check specifically on A_{1g} constant vertex mode at 24k!
                # On e48 at 24k: mirror symmetry of 24k maps F1a <-> F1b or preserves F2?
                # Wait: on A_{1g}, at 24k BOTH F1+ (e12 endpoint) AND F2+ (e24 endpoint) have NONZERO allowed vertex trace!
                # Specifically, a constant shift u1(24k) = c1 != 0 on F1+ has u2(e48) = u1a - u1b (Wait: 24k has u1a(24k) != u1b(24k) in general!)
                print(f"    -> 2x2 Robin matrix entries (scaled by r^(2-t)): [[{M_rob[0,0]:+.5f}, {M_rob[0,1]:+.5f}], [{M_rob[1,0]:+.5f}, {M_rob[1,1]:+.5f}]]")


def attack2_cap_radius_comparison():
    print("\n" + "=" * 78)
    print("ATTACK 2 (D32 Card-2): SHARP FLAT-CONE MELLIN INVERSE & CAP RADIUS R_v")
    print("  Comparing gamma = 2.75 (D32 Card-2) vs mu = 1.50 (below-nu_2 Hilbert scale!)")
    print("=" * 78)
    # 1) Exact tetrahedral Maraldi link eigenvalues lambda_k of -Delta_link on the 6-sector K4 link!
    # Known exact spectrum of -Delta_link on the K4 tetrahedral cone link (6 arcs of length theta0):
    # - Rigid translations: nu = 0 (mult 3)
    # - Rigid rotations:    nu = 1 (mult 3)
    # - First non-rigid:    nu_2 = pi / theta0 ~ 1.64426777 (mult 2, E_g/T_2g? Wait: check!)
    # - Next:               nu_3 = 2*nu_2 - 1? NO! nu_3 = 2*nu_2 - 1 is NONLINEAR quadratic interaction;
    #   WAIT: check the LINEAR link eigenvalues of K4!
    #   Let's compute the EXACT linear K4 link spectrum numerically/analytically right here!
    # On each of the 6 arcs (0, theta0), eigenfunction u_e(theta) = A_e cos(nu theta) + B_e sin(nu theta)
    # At each of the 4 vertices v in {0,1,2,3} of K4, three arcs meet:
    #   Kirchhoff: u_{e1}(v) + u_{e2}(v) + u_{e3}(v) = 0  (with oriented signs: sum of signed normals = 0!)
    #   Angle/Conormal: d_theta u_{e1}(v) = d_theta u_{e2}(v) = d_theta u_{e3}(v)!
    # Let's solve the EXACT 12x12 secular determinant det M(nu) = 0 on K4!
    # Vertices of regular tetrahedron on S^2:
    V = np.array([
        [1, 1, 1],
        [1, -1, -1],
        [-1, 1, -1],
        [-1, -1, 1],
    ], dtype=float) / math.sqrt(3.0)
    # 6 edges (i < j), each arc is great circle from V[i] to V[j] of length theta0 = arccos(-1/3).
    # Unit normal to sector (i, j): n_{ij} = (V[i] x V[j]) / |V[i] x V[j]|.
    edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    normals = []
    for i, j in edges:
        n = np.cross(V[i], V[j])
        normals.append(n / np.linalg.norm(n))
    normals = np.array(normals)

    # At each vertex v, find the 3 incident edges and their oriented signs s_{v,e} in {+1,-1} so sum_e s_{v,e} n_e = 0!
    # Also find whether v is theta=0 (v == i) or theta=theta0 (v == j), so outward derivative at v is:
    #   at theta=0: -u'(0); at theta=theta0: +u'(theta0).
    #Wait: check orientation of conormal balance!
    # Let's check using rigid translations u_e(theta) = w . n_e (constant in theta): sum_e s_{v,e} (w . n_e) = 0!
    # And rigid rotations u_e(theta) = (omega x x(theta)) . n_e = omega . (x(theta) x n_e):
    #   Wait: at vertex v, x(v) = V[v], and the inward tangent along edge e=(i,j) from v is t_{v,e} = d/ds x(v).
    #   Then d/ds u_e(v) = omega . (t_{v,e} x n_e).
    #   Notice: V[v], t_{v,e}, n_e form an orthonormal triad with V[v] x t_{v,e} = +/- n_e!
    #   Specifically, if e=(i,j), along theta from i to j: x(theta) = V[i] cos(theta) + e_t sin(theta),
    #   where e_t = (V[j] - cos(theta0) V[i]) / sin(theta0), and V[i] x e_t = (V[i] x V[j]) / sin(theta0) = +n_{ij}!
    #   So at theta=0 (vertex i): inward tangent is +e_t, and e_t x n_{ij} = -V[i].
    #   At theta=theta0 (vertex j): inward tangent from j toward i is -x'(theta0) = V[i] sin(theta0) - e_t cos(theta0),
    #   and (-x'(theta0)) x n_{ij} = +V[j]!
    #   Let's check directly with the 3 signed normals at vertex v:
    #   For vertex v, pick signs s_{v,e} in {+1,-1} so sum_{e ni v} s_{v,e} n_e = 0!
    #   Since tau_v = V[v], for each incident edge e=(i,j):
    #     inward tangent from v is t_{v,e}, and V[v] x t_{v,e} = +n_e if v==i else -n_e!
    #     Wait: at v==i: V[i] x t_{i,e} = +n_e!
    #     At v==j: t_{j,e} = -x'(theta0). Check V[j] x (-x'(theta0)):
    #       x(theta0)=V[j], x'(theta0) = -V[i] sin + e_t cos => V[j] x x'(theta0) = V[i] x e_t = +n_e!
    #       So V[j] x t_{j,e} = -n_e!
    #   Thus if we orient ALL 3 incident edges by s_{v,e} = +1 if v==i else -1, then V[v] x t_{v,e} = s_{v,e} n_e!
    #   Let's check whether sum_{e ni v} (V[v] x t_{v,e}) = 0: YES, because the 3 outgoing unit tangents t_{v,e}
    #   lie in the plane perp to V[v] at 120 deg, so sum t_{v,e} = 0 => sum s_{v,e} n_e = 0!!
    #   AND for ANY rigid rotation u_e = omega . (x x n_e), its inward derivative at v is:
    #     d_in u_e(v) = omega . (t_{v,e} x n_e) = - s_{v,e} (omega . V[v])!!
    #   Therefore s_{v,e} * d_in u_e(v) = -(omega . V[v]) IS EQUAL ACROSS ALL 3 INCIDENT EDGES!!
    #   Let's verify that both Kirchhoff (sum s_{v,e} u_e(v) = 0) and Conormal (s_{v,e} d_in u_e(v) equal) hold!

    def link_matrix(nu):
        # 12 unknowns: (A_e, B_e) for e=0..5, u_e(theta) = A_e cos(nu theta) + B_e sin(nu theta)
        M = np.zeros((12, 12), dtype=complex)
        row = 0
        c, s = np.cos(nu * THETA0), np.sin(nu * THETA0)
        for v in range(4):
            inc = []
            for e_idx, (i, j) in enumerate(edges):
                if v == i:
                    # s_ve = +1, theta = 0, u(0) = A, d_in u = +nu B
                    inc.append((e_idx, +1.0, (1.0, 0.0), (0.0, nu)))
                elif v == j:
                    # s_ve = -1, theta = theta0, u(theta0) = A c + B s, d_in u = -u'(theta0) = +nu A s - nu B c
                    inc.append((e_idx, -1.0, (c, s), (nu * s, -nu * c)))
            # Verify sum s_ve * n_e == 0!
            assert np.linalg.norm(sum(sgn * normals[e] for e, sgn, _, _ in inc)) < 1e-12
            # 1 Kirchhoff eq: sum s_ve u_e(v) = 0
            for e, sgn, u_c, _ in inc:
                M[row, 2 * e] = sgn * u_c[0]
                M[row, 2 * e + 1] = sgn * u_c[1]
            row += 1
            # 2 Conormal eqs: s_{v,e0} d_in u_{e0} - s_{v,ek} d_in u_{ek} = 0 for k=1,2
            e0, s0, _, d0 = inc[0]
            for ek, sk, _, dk in inc[1:]:
                M[row, 2 * e0] = s0 * d0[0]
                M[row, 2 * e0 + 1] = s0 * d0[1]
                M[row, 2 * ek] = -sk * dk[0]
                M[row, 2 * ek + 1] = -sk * dk[1]
                row += 1
        return M

    # Find all link eigenvalues nu in [0.05, 4.0]:
    nus = np.linspace(0.05, 4.0, 4000)
    smins = [np.linalg.svd(link_matrix(nu), compute_uv=False)[-1] for nu in nus]
    roots = []
    for i in range(1, len(nus) - 1):
        if smins[i] < smins[i - 1] and smins[i] < smins[i + 1] and smins[i] < 1e-2:
            # refine with golden section
            a, b = nus[i - 1], nus[i + 1]
            for _ in range(40):
                m1 = a + 0.382 * (b - a)
                m2 = a + 0.618 * (b - a)
                if np.linalg.svd(link_matrix(m1), compute_uv=False)[-1] < np.linalg.svd(link_matrix(m2), compute_uv=False)[-1]:
                    b = m2
                else:
                    a = m1
            nu_r = 0.5 * (a + b)
            sv = np.linalg.svd(link_matrix(nu_r), compute_uv=False)
            mult = int(np.sum(sv < 1e-5))
            roots.append((nu_r, mult))
    print("Exact K4 Maraldi link transmission eigenvalues nu in (0, 4]:")
    print("  nu = 0.000000  (mult = 3, rigid translations)")
    for nr, m in roots:
        print(f"  nu = {nr:.8f}  (mult = {m})")

    # 2) Compute the exact homogeneous Mellin resolvent supremum sup_{xi in R} ||(lambda^2 + Delta_link)^{-1}||
    #    on Mellin lines Re(lambda) = mu for mu = 1.50 vs mu = 1.85 vs mu = 2.10 vs mu = 2.75!
    # Note: for self-adjoint -Delta_link with eigenvalues nu_k^2, on lambda = mu + i*xi:
    #   |(mu + i*xi)^2 - nu_k^2|^2 = (mu^2 - xi^2 - nu_k^2)^2 + 4*mu^2*xi^2.
    # For the interior-to-H^2 (or H^3) weighted norm ratio:
    #   Look at the spectral multiplier for H^2_{mu} (sum_{j=0}^2 |lambda|^{2j} * ... / |lambda^2 - nu_k^2|^2)
    #   and for H^3_{mu} (from verify_p4_quantitative_bounds.py!).
    all_nus = [0.0] + [nr for nr, _ in roots] + [4.2, 5.0]
    print("\nHomogeneous K4 Mellin resolvent factor sup_{xi, k} (1 + |lam|^2 + nu_k^2) / |lam^2 - nu_k^2| (H^2-scale)")
    print("and pure scalar resolvent sup_{xi, k} 1 / |lam^2 - nu_k^2| on Re(lam) = mu:")
    xis = np.concatenate([[0.0], np.geomspace(1e-4, 1e3, 2000)])
    for mu in [1.3333333, 1.45, 1.50, 1.85, 2.10, 2.75]:
        best_res = 0.0
        best_h2 = 0.0
        worst_nu = None
        for nk in all_nus:
            lam = mu + 1j * xis
            denom = np.abs(lam**2 - nk**2)
            r0 = float(np.max(1.0 / denom))
            rh2 = float(np.max((np.abs(lam)**2 + nk**2) / denom))
            if rh2 > best_h2:
                best_h2 = rh2
                worst_nu = nk
            if r0 > best_res:
                best_res = r0
        dist_nearest = min(abs(mu - nk) for nk in all_nus)
        print(f"  mu = {mu:.4f} (dist to nearest root = {dist_nearest:.5f}): "
              f"max 1/|lam^2-nu^2| = {best_res:7.3f}, max (|lam|^2+nu^2)/|lam^2-nu^2| = {best_h2:7.3f} (at nu={worst_nu:.4f})")

    # 3) Sharp Cap Radius R_v estimate for D32 Card-2 (m=3, gamma=2.75, C_flat = 189.355) vs mu = 1.50!
    # On Sigma_0 near 24k/6d: leading singular term is c_{nu2} * r^{nu2} * psi_2(theta) with |c_{nu2}| <= 0.131 (verified in P4!).
    # Wait: what is the actual leading curved-minus-flat relative operator norm ||DF(0) - L_cone|| on B_{2 R_v}?
    # In the interior, g^{ab} - delta^{ab} = O(|grad u_0|^2) = O(r^{2(nu2-1)}) = O(r^{1.2885}),
    # AND on the curved triple edge / Christoffel / Weingarten terms:
    #   - Second fundamental form |A_0| ~ |c_{nu2}| * nu2*(nu2-1) * r^{nu2-2} ~ 0.131 * 1.059 * r^{-0.3557} ~ 0.14 * r^{-0.3557}
    #   - Relative to L_cone (which scales as r^{-2} in interior and r^{-1} on boundary):
    #     * Bulk Weingarten |A_0|^2 u vs Delta u: r^2 * |A_0|^2 ~ 0.02 * r^{2*nu2 - 2} = 0.02 * r^{1.2885}
    #     * Boundary Robin q_e u vs d_n u: r * |A_0| ~ 0.14 * r^{nu2 - 1} = 0.14 * r^{0.6443}  <-- DOMINANT TERM!!
    #     * Metric gradient term |grad h_0| * D^2 u (in curved normal chart / material chart):
    #       On a flat-cone chart, |grad h_rel| = O(r^{nu2 - 1}) ~ 0.22 * r^{0.6443},
    #       so boundary normal-angle perturbation ~ C_ang * 0.22 * r^{0.6443}, AND bulk metric perturbation ~ 0.05 * r^{1.2885}!
    #     * Plus m=3 derivative of Robin term: d/dr(r^{nu2-2} u) adds (2-nu2)*r^{nu2-2}*(u/r), still O(r^{nu2-1}) relative to u/r^2!
    # Let's compute the OPTIMISTIC lower-bound perturbation coefficient AND realistic upper-bound perturbation coefficient:
    #   Optimistic (pure leading r^{nu2-1} boundary curvature perturbation, coeff ~ 0.30):
    #     q_v(R_v) >= C_flat * 0.30 * (2 R_v)^{0.6443}
    #   Realistic (with m=3 H^{3/2} edge multiplier + trace constants, coeff ~ 3.0 to 10.0):
    #     q_v(R_v) ~ C_flat * (3.0..10.0) * (2 R_v)^{0.6443}
    print("\nSharp Cap-Radius R_v estimate for q_v = C_flat * c_pert * (2 R_v)^{nu2 - 1} <= 0.25:")
    print(f"  (Recall: shortest WP edge length L_min ~ 0.38, so overlap-free needs 2 R_v < 0.19)")
    for label, c_flat in [("D32 Card-2 (m=3, gamma=2.75, P1 lift)", 189.355),
                          ("D32 Card-2 (m=3, gamma=2.75, log lift)", 1048.0),
                          ("Hypothetical mu=1.50 (C_flat ~ 15)", 15.0),
                          ("Single-face Dirichlet mu=1.50 (C_flat ~ 3.67)", 3.674)]:
        print(f"  {label}:")
        for tag, c_pert in [("optimistic c_pert=0.30", 0.30),
                            ("moderate   c_pert=2.00", 2.00),
                            ("realistic  c_pert=10.0", 10.0)]:
            # C_flat * c_pert * (2 R_v)^{nu2 - 1} = 0.25
            val = 0.25 / (c_flat * c_pert)
            two_Rv = val ** (1.0 / (NU2 - 1.0))
            Rv = 0.5 * two_Rv
            print(f"    [{tag}] -> 2*R_v <= {two_Rv:.4e}  (R_v <= {Rv:.4e})")


if __name__ == "__main__":
    data = load_surrogate()
    attack1_robin_singular_check(*data)
    attack2_cap_radius_comparison()
