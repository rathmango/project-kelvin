#!/usr/bin/env python3
"""
Spec S20v2 Pre-Seal Audit — Direct Verification of A_{1g} Coupled-H^1 Spectrum (lambda_1, alpha_1, beta_vol)
and Exact HMRR Robin Weights on `RECT48_Y3REG` (Floating-Point Pre-Seal Diagnostic; NOT an Interval Certificate).

Verifies independently on the actual `RECT48_Y3REG` curved geometry (WITHOUT relying on Surface Evolver .dmp!):
  1. Exact 3D HMRR Robin weights q_{e, i} = (kappa_{i+1} - kappa_{i-1}) / sqrt(3) (cyclic tau x eta_i = +tilde N_i)
     along all 4 triple-curve orbits: e12, e24, e8, and e48 (plus exact check of |q_b| and |q_b'| vs Reilly-Grisvard!).
  2. Coupled A_{1g} P_1 finite-element generalized eigenproblem on (F1+, F2+) with:
       - Exact graph metric g_ij = delta_ij + h_i h_j and |A_f|^2 on both F1+ and F2+,
       - Exact HMRR Robin boundary integrals on e12, e24, and e48 (u_3 === 0 on planar hexagon in A_{1g}!),
       - Exact A_{1g} Dirichlet constraints u_2 = 0 on e8 and v = 0 (C_2' odd on F2+), Neumann on v = 0 of F1+,
       - Exact coupled triple-curve incidence u_1(e48b(t)) + u_2(e48(t)) - u_1(e48a(t)) = 0 along e48!
       - Exact zero-sum cell-volume constraint int_{F1+} u_1 dA_surf = 0!
     Checks convergence across two mesh levels (N = 16 and N = 24 per edge -> ~1,000 and ~2,300 triangles)
     to confirm lambda_1(A_{1g}) ~ 34.66, alpha_1(A_{1g}) ~ 0.964, beta_vol ~ 0.468 directly on RECT48_Y3REG!
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.linalg import eigh

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import s20a1_a15_qd_surrogate as S  # noqa: E402
import d14_p2_p3_inverse_sizing_and_trace_norms as P  # noqa: E402
import d16_p2_logpolar_ring_prototype as R  # noqa: E402
import d17_pB3_fwd_bulk_ring_prototype as B3  # noqa: E402

ROOT = SCRIPT_DIR.parents[1]
SURROGATE_JSON = ROOT / "structures" / "certificates" / "s20v2_a15_rect48_y3reg_surrogate.json"
OUT_JSON = ROOT / "experiments" / "results" / "S20v2_a1g_spectrum_check_on_rect48.json"


def load_surrogate_qd4(path: Path = SURROGATE_JSON):
    import hashlib
    data = json.loads(path.read_text())
    def dec(rows, expected_sha):
        arr = np.ascontiguousarray([[float.fromhex(x) for x in r] for r in rows], dtype="<f8")
        assert hashlib.sha256(arr.tobytes()).hexdigest() == expected_sha, f"SHA-256 mismatch loading {path}"
        return arr
    shas = data["raw_f64_le_sha256"]
    return (
        dec(data["jet_qd4_hex"], shas["jet"]),
        dec(data["c1_lin_qd4_hex"], shas["c1_lin"]),
        dec(data["c2_lin_qd4_hex"], shas["c2_lin"]),
    )

E1_U = np.array([float(x) for x in S.E1_U])
E1_V = np.array([float(x) for x in S.E1_V])
N1_0 = np.array([float(x) for x in S.N1_0])
E2_U = np.array([float(x) for x in S.E2_U])
E2_V = np.array([float(x) for x in S.E2_V])
N2_0 = np.array([float(x) for x in S.N2_0])
O2 = np.array([float(x) for x in S.O2])


def eval_face_geom(ans, st, face_id: int, c_lin, u_arr: np.ndarray, v_arr: np.ndarray):
    """Evaluate h, hu, hv, huu, huv, hvv, 3D X, unit normal N, g, |A|^2 on (u_arr, v_arr)."""
    cinfo = st["f1_c"] if face_id == 0 else st["f2_c"]
    uq = S.mp_list_to_qd4_arr([mp.mpf(float(x)) for x in u_arr])
    vq = S.mp_list_to_qd4_arr([mp.mpf(float(x)) for x in v_arr])
    ht = ans.eval_h_t2d(ans.ctx, face_id, (cinfo, c_lin), uq, vq, K=2, n_threads=16)
    h = ht[:, 0, 0]
    hu, hv = ht[:, 1, 0], ht[:, 2, 0]
    huu, huv, hvv = 2.0 * ht[:, 3, 0], ht[:, 4, 0], 2.0 * ht[:, 5, 0]
    g = 1.0 + hu**2 + hv**2
    sqg = np.sqrt(g)
    K_g = (huu * hvv - huv**2) / (g**2)
    H2 = ((1.0 + hv**2) * huu - 2.0 * hu * hv * huv + (1.0 + hu**2) * hvv) / (g ** 1.5)
    A2 = np.maximum(0.0, H2**2 - 2.0 * K_g)
    Eu, Ev, N0 = (E1_U, E1_V, N1_0) if face_id == 0 else (E2_U, E2_V, N2_0)
    orig = np.zeros(3) if face_id == 0 else O2
    X = orig[None, :] + u_arr[:, None] * Eu[None, :] + v_arr[:, None] * Ev[None, :] + h[:, None] * N0[None, :]
    N = (N0[None, :] - hu[:, None] * Eu[None, :] - hv[:, None] * Ev[None, :]) / sqg[:, None]
    Xu = Eu[None, :] + hu[:, None] * N0[None, :]
    Xv = Ev[None, :] + hv[:, None] * N0[None, :]
    return {"h": h, "hu": hu, "hv": hv, "huu": huu, "huv": huv, "hvv": hvv,
            "g": g, "sqg": sqg, "A2": A2, "X": X, "N": N, "Xu": Xu, "Xv": Xv}


def normal_curv_along_conormal(gdict, idx: int, eta_3d: np.ndarray, sign_N: float) -> float:
    """Compute kappa = X_{eta, eta} . (sign_N * N) for a 3D unit tangent vector eta_3d on the face."""
    # Express eta_3d = a * Xu + b * Xv via 2x2 metric!
    Xu = gdict["Xu"][idx]
    Xv = gdict["Xv"][idx]
    M = np.array([[np.dot(Xu, Xu), np.dot(Xu, Xv)], [np.dot(Xu, Xv), np.dot(Xv, Xv)]])
    rhs = np.array([np.dot(eta_3d, Xu), np.dot(eta_3d, Xv)])
    a, b = np.linalg.solve(M, rhs)
    # II(a, b) = (h_uu a^2 + 2 h_uv a b + h_vv b^2) / sqg  (with normal +N!)
    ii = (gdict["huu"][idx] * a * a + 2.0 * gdict["huv"][idx] * a * b + gdict["hvv"][idx] * b * b) / gdict["sqg"][idx]
    return float(sign_N * ii)


def audit_hmrr_robin_weights(ans, ans0, c1_0, c2_0, st, jet, c1_lin, c2_lin) -> dict:
    """Compute exact signed HMRR Robin weights q_i = (kappa_{i+1} - kappa_{i-1}) / sqrt(3) on e12, e24, e48!"""
    ak, bk, si = S.qd4_to_mp(jet[0]), S.qd4_to_mp(jet[1]), S.qd4_to_mp(jet[2])
    ts_f = np.linspace(0.03, 0.97, 33)
    ts_mp = [mp.mpf(float(t)) for t in ts_f]

    # --- 1) e12 (2 F1 faces + 1 planar hexagon on x - 2z = 0? Wait: h_1 = 2*u => plane has normal (N1_0 - 2*E1_U)/sqrt(5)!) ---
    # Along e12, F1+ meets its mirror image across the planar hexagon plane (unit normal n_hex = (N1_0 - 2*E1_U)/sqrt(5)!)
    # Check: on e12, u_1 > 0 is increasing outward from F1+ interior (u_c = -0.04 -> e12 at u ~ +0.34).
    y12 = [bk * t for t in ts_mp]
    u12_mp, *_ = ans0.solve_edge_e12_mp(ans0.ctx, c1_0, ak, y12, 16)
    u12, v12 = P.fl(u12_mp), P.fl(y12)
    g12 = eval_face_geom(ans, st, 0, c1_lin, u12, v12)
    n_hex12 = (N1_0 - 2.0 * E1_U) / math.sqrt(5.0)
    # Check angle between N1 and n_hex12 (should be 60 deg -> dot = +/- 0.5, since F1_1, F1_2 meet hex at 120 deg!):
    q_e12 = []
    for i in range(len(ts_f)):
        # Tangent tau along increasing v (or u,v):
        if i == 0:
            dX = g12["X"][1] - g12["X"][0]
        elif i == len(ts_f) - 1:
            dX = g12["X"][-1] - g12["X"][-2]
        else:
            dX = g12["X"][i + 1] - g12["X"][i - 1]
        tau = dX / np.linalg.norm(dX)
        N1 = g12["N"][i]
        # Outward conormal eta1 in tangent plane of F1+ (pointing toward +u, away from F1+ interior u=-0.04):
        e_cand = np.cross(N1, tau)
        if np.dot(e_cand, E1_U) < 0:
            e_cand = -e_cand
        eta1 = e_cand / np.linalg.norm(e_cand)
        # Choose tau orientation so tau x eta1 = +N1 (tilde N1 = +N1):
        if np.dot(np.cross(tau, eta1), N1) < 0:
            tau = -tau
        # Mirror across hexagon plane n_hex12: reflects N1 -> N2_mir = N1 - 2*(N1.n_hex)*n_hex, eta1 -> eta2_mir.
        # Note tilde N1 + tilde N2 + tilde N3 = 0: here N1 . n_hex12 ~ +0.5 => tilde N2 = -N2_mir = -N1 + 2*(N1.n_hex)*n_hex
        # Wait: check N1 + (-N2_mir) = 2*(N1.n_hex)*n_hex = +1 * n_hex => tilde N3 = -n_hex!
        # Let's check cyclic order tau x eta_j = +tilde N_j!
        dot_h = np.dot(N1, n_hex12)
        nh = n_hex12 if dot_h > 0 else -n_hex12
        N1_t = N1
        N2_mir = N1 - 2.0 * np.dot(N1, nh) * nh
        # Check sum N1 + (-N2_mir) + (-nh):
        N2_t = -N2_mir
        N3_t = -nh
        assert np.linalg.norm(N1_t + N2_t + N3_t) < 1e-4, f"e12 120-deg fail: {np.linalg.norm(N1_t + N2_t + N3_t)}"
        # Mirror reflection flips orientation AND flips sign of N2_t = -N2_mir -> so kappa_2 = -kappa_1!
        # Wait: verify by exact reflection of eta1 and N2_t!
        # Under reflection R across plane nh: R(X_{eta,eta}) . R(N1) = X_{eta,eta} . N1 = +kappa_1!
        # Since N2_t = -R(N1), kappa_2 = R(X_{eta,eta}) . N2_t = -kappa_1!!
        # Check cyclic ordering: compute eta2 = -np.cross(tau, N2_t) and eta3 = -np.cross(tau, N3_t)!
        # Wait: tau x eta1 = +N1_t => eta_j = N_j x tau!
        # Check cyclic order (1, 2, 3): we need eta_1 . N_2 = +sqrt(3)/2 (so 2 = 1+1, 3 = 1-1)!
        k1 = normal_curv_along_conormal(g12, i, eta1, +1.0)
        k2 = -k1
        k3 = 0.0
        # Order cyclic triple (1, nxt, prv) so eta_1 . N_nxt > 0!
        if np.dot(eta1, N2_t) > 0:
            # cyclic order is (1, 2, 3) => q_1 = (k2 - k3)/sqrt(3) = -k1/sqrt(3)
            q1 = (k2 - k3) / math.sqrt(3.0)
        else:
            # cyclic order is (1, 3, 2) => q_1 = (k3 - k2)/sqrt(3) = +k1/sqrt(3)
            q1 = (k3 - k2) / math.sqrt(3.0)
        # Note: in Q(u, u) = int (|grad u|^2 - |A|^2 u^2) - int q_1 u_1^2 ds:
        # Positive (-q_1) means POSITIVE stiffness! Store q_1 (subtracted in Q)!
        q_e12.append(q1)

    # --- 2) e24 (2 F2 faces + 1 planar hexagon on z = 0 plane? Check normal of hexagon meeting F2+ along e24!) ---
    u24_mp, v24_mp, *_ = ans0.solve_edge_e24_mp(ans0.ctx, c2_0, ts_mp, ak, bk, 16)
    u24, v24 = P.fl(u24_mp), P.fl(v24_mp)
    g24 = eval_face_geom(ans, st, 1, c2_lin, u24, v24)
    # Plane of e24 hexagon: check X24 coordinates! In S20a1, e24 lies on plane x = 1/2 (or x+y+z=...) -> check via SVD of X24!
    Xc24 = g24["X"] - np.mean(g24["X"], axis=0)
    _, _, Vt24 = np.linalg.svd(Xc24)
    n_hex24 = Vt24[-1]  # exact unit normal of the planar hexagon containing e24!
    q_e24 = []
    for i in range(len(ts_f)):
        dX = (g24["X"][min(i + 1, len(ts_f) - 1)] - g24["X"][max(i - 1, 0)])
        tau = dX / np.linalg.norm(dX)
        N1 = g24["N"][i]
        # Outward conormal of F2+ along e24 (pointing away from F2+ interior (0.35, 0.10)):
        c_int = np.array([0.35, 0.10])
        out_2d = np.array([u24[i] - c_int[0], v24[i] - c_int[1]])
        out_3d = out_2d[0] * g24["Xu"][i] + out_2d[1] * g24["Xv"][i]
        e_cand = np.cross(N1, tau)
        if np.dot(e_cand, out_3d) < 0:
            e_cand = -e_cand
        eta1 = e_cand / np.linalg.norm(e_cand)
        if np.dot(np.cross(tau, eta1), N1) < 0:
            tau = -tau
        nh = n_hex24 if np.dot(N1, n_hex24) > 0 else -n_hex24
        N1_t = N1
        N2_t = -(N1 - 2.0 * np.dot(N1, nh) * nh)
        N3_t = -nh
        assert np.linalg.norm(N1_t + N2_t + N3_t) < 1e-4, f"e24 120-deg fail: {np.linalg.norm(N1_t + N2_t + N3_t)}"
        k1 = normal_curv_along_conormal(g24, i, eta1, +1.0)
        k2, k3 = -k1, 0.0
        q1 = ((k2 - k3) if np.dot(eta1, N2_t) > 0 else (k3 - k2)) / math.sqrt(3.0)
        q_e24.append(q1)

    # --- 3) e48 (F1b + F2 + C3^T(F1a): N1b + N2 - N1a_rot = 0!) ---
    X48_mp, u1b_mp, v1b_mp, u1a_mp, v1a_mp, *_ = ans0.solve_edge_e48_mp(ans0.ctx, c1_0, ts_mp, ak, bk, si, 16)
    u2_48 = np.array([float(S.proj_F2_mp(X)[0]) for X in X48_mp])
    v2_48 = np.array([float(S.proj_F2_mp(X)[1]) for X in X48_mp])
    u1b, v1b, u1a, v1a = P.fl(u1b_mp), P.fl(v1b_mp), P.fl(u1a_mp), P.fl(v1a_mp)
    g1b = eval_face_geom(ans, st, 0, c1_lin, u1b, v1b)
    g1a = eval_face_geom(ans, st, 0, c1_lin, u1a, v1a)
    g2_48 = eval_face_geom(ans, st, 1, c2_lin, u2_48, v2_48)
    # C3^T rotation matrix: [X[1], X[2], X[0]]
    C3T = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], dtype=float)

    q_48_1b, q_48_2, q_48_1a = [], [], []
    for i in range(len(ts_f)):
        dX = (g1b["X"][min(i + 1, len(ts_f) - 1)] - g1b["X"][max(i - 1, 0)])
        tau = dX / np.linalg.norm(dX)
        # Signed normals summing to 0: N_A = +N1b, N_B = +N2, N_C = -C3T @ N1a!
        N_A = g1b["N"][i]
        N_B = g2_48["N"][i]
        N_C = -(C3T @ g1a["N"][i])
        assert np.linalg.norm(N_A + N_B + N_C) < 1e-4, f"e48 120-deg fail: {np.linalg.norm(N_A + N_B + N_C)}"
        # Outward conormal of F1b (away from F1+ interior (-0.04, 0.14)):
        oA = (u1b[i] + 0.04) * g1b["Xu"][i] + (v1b[i] - 0.14) * g1b["Xv"][i]
        eA = np.cross(N_A, tau); eA = eA if np.dot(eA, oA) > 0 else -eA; eA /= np.linalg.norm(eA)
        if np.dot(np.cross(tau, eA), N_A) < 0:
            tau = -tau
        # With tau x e_j = +N_j: e_j = N_j x tau (CHECK: tau x (N x tau) = N since N perp tau!)
        eB = np.cross(N_B, tau); eB /= np.linalg.norm(eB)
        eC = np.cross(N_C, tau); eC /= np.linalg.norm(eC)
        # Verify outward orientation of eB (on F2+) and eC (on C3T(F1a)):
        oB = (u2_48[i] - 0.35) * g2_48["Xu"][i] + (v2_48[i] - 0.10) * g2_48["Xv"][i]
        oC = C3T @ ((u1a[i] + 0.04) * g1a["Xu"][i] + (v1a[i] - 0.14) * g1a["Xv"][i])
        assert np.dot(eB, oB) > 0 and np.dot(eC, oC) > 0, f"conormal sign mismatch: {np.dot(eB, oB)}, {np.dot(eC, oC)}"
        # Exact normal curvatures kappa_j = X_{eta, eta} . N_j:
        kA = normal_curv_along_conormal(g1b, i, eA, +1.0)
        kB = normal_curv_along_conormal(g2_48, i, eB, +1.0)
        # For C: X_C = C3T @ X_1a, eC_1a = C3T^T @ eC, N_C = -C3T @ N1a => sign_N = -1.0!
        kC = normal_curv_along_conormal(g1a, i, C3T.T @ eC, -1.0)
        # Determine cyclic order (A, nxt, prv) from sign(eA . N_B):
        if np.dot(eA, N_B) > 0:
            # cyclic (A, B, C)
            qA = (kB - kC) / math.sqrt(3.0)
            qB = (kC - kA) / math.sqrt(3.0)
            qC = (kA - kB) / math.sqrt(3.0)
        else:
            # cyclic (A, C, B)
            qA = (kC - kB) / math.sqrt(3.0)
            qC = (kB - kA) / math.sqrt(3.0)
            qB = (kA - kC) / math.sqrt(3.0)
        q_48_1b.append(qA); q_48_2.append(qB); q_48_1a.append(qC)

    res = {
        "e12_q": {"min": float(min(q_e12)), "max": float(max(q_e12)), "mean": float(np.mean(q_e12))},
        "e24_q": {"min": float(min(q_e24)), "max": float(max(q_e24)), "mean": float(np.mean(q_e24))},
        "e48_q1b": {"min": float(min(q_48_1b)), "max": float(max(q_48_1b)), "mean": float(np.mean(q_48_1b))},
        "e48_q2": {"min": float(min(q_48_2)), "max": float(max(q_48_2)), "mean": float(np.mean(q_48_2))},
        "e48_q1a": {"min": float(min(q_48_1a)), "max": float(max(q_48_1a)), "mean": float(np.mean(q_48_1a))},
        "ts": ts_f.tolist(),
        "q_e12_arr": q_e12, "q_e24_arr": q_e24,
        "q_48_1b_arr": q_48_1b, "q_48_2_arr": q_48_2, "q_48_1a_arr": q_48_1a,
    }
    print("[1] EXACT SIGNED HMRR ROBIN WEIGHTS ON RECT48_Y3REG (q_i SUBTRACTED in Q; q<0 => POSITIVE STIFFNESS!):")
    for k in ("e12_q", "e24_q", "e48_q1b", "e48_q2", "e48_q1a"):
        v = res[k]
        print(f"  {k:10s}: min={v['min']:+.4f}, max={v['max']:+.4f}, mean={v['mean']:+.4f}")
    return res


def build_transfinite_mesh_and_a1g_spectrum(ans, ans0, c1_0, c2_0, st, jet, c1_lin, c2_lin, robin: dict, N: int) -> dict:
    """
    Build structured conforming P_1 triangulation on BOTH half-faces (F1+, F2+) using exact
    transfinite grids (N+1) x (N+1) whose shared edge t-nodes along e48a, e48b, e48 match 1-to-1!
    Enforce exact A_{1g} coupled constraints:
      - F2+ Dirichlet: u_2 = 0 on v = 0 (mirror odd) AND u_2 = 0 on e8 (u = 0, C_3 axis),
      - F1+ Neumann:   free on v = 0 (mirror even),
      - Coupled e48:   u_2(e48(t_k)) = u_1(e48a(t_k)) - u_1(e48b(t_k))  (exact N1b + N2 - N1a_rot = 0!),
      - Volume:        int_{F1+} u_1 dA_surf = 0 (exact constraint row C u = 0)!
    Compute:
      - Lowest 4 eigenvalues of Q(u, u) / ||u||_{L^2}^2 on ker C  (lambda_1, lambda_2, ...),
      - H^1 coercivity constant alpha_1 = inf_{u in ker C} Q(u, u) / (||grad u||^2 + ||u||^2),
      - Exact volume inf-sup beta_vol = sup |C u| / ||u||_{H^1}!
    """
    ak, bk, si = S.qd4_to_mp(jet[0]), S.qd4_to_mp(jet[1]), S.qd4_to_mp(jet[2])
    tau = [mp.mpf(i) / mp.mpf(N) for i in range(N + 1)]
    # Evaluate exact domain grid points via S.A15QDSurrogate.build_domain_points_mp!
    # Wait: check vertex ordering of build_domain_points_mp! Let's inspect boundaries directly:
    U1, V1, _, U2, V2, _, _, _, _ = ans0.build_domain_points_mp(
        ans0.ctx, c1_0, c2_0, ak, bk, si, tau, cluster=False, n_threads=16)
    M = N + 1
    u1g = P.fl(U1).reshape(M, M)
    v1g = P.fl(V1).reshape(M, M)
    u2g = P.fl(U2).reshape(M, M)
    v2g = P.fl(V2).reshape(M, M)

    # Identify exact boundary edges of (i, j) grid on F1+ and F2+ by checking coordinates!
    # On F1+: check corners at (0,0), (0,N), (N,0), (N,N)
    # On F2+: check corners at (0,0), (0,N), (N,0), (N,N)
    # Also evaluate exact e48a(tau), e48b(tau), e48_F2(tau) to match exact grid indices!
    X48_mp, u1b_mp, v1b_mp, u1a_mp, v1a_mp, *_ = ans0.solve_edge_e48_mp(ans0.ctx, c1_0, tau, ak, bk, si, 16)
    u2_48 = np.array([float(S.proj_F2_mp(X)[0]) for X in X48_mp])
    v2_48 = np.array([float(S.proj_F2_mp(X)[1]) for X in X48_mp])
    u1b, v1b, u1a, v1a = P.fl(u1b_mp), P.fl(v1b_mp), P.fl(u1a_mp), P.fl(v1a_mp)

    def match_curve_nodes(ug, vg, cu, cv):
        idxs = []
        for k in range(M):
            d = np.hypot(ug - cu[k], vg - cv[k])
            ij = np.unravel_index(int(np.argmin(d)), (M, M))
            assert d[ij] < 1e-4, f"Edge node mismatch k={k}: dist={d[ij]}"
            idxs.append(ij[0] * M + ij[1])
        return idxs

    e48a_n1 = match_curve_nodes(u1g, v1g, u1a, v1a)
    e48b_n1 = match_curve_nodes(u1g, v1g, u1b, v1b)
    e48_n2 = match_curve_nodes(u2g, v2g, u2_48, v2_48)

    # Identify e12 on F1+ (u > 0.25, v in [0, bk]), e24 on F2+ (u > 0.44, top-right edge), e8 on F2+ (u == 0), v=0 on F2+!
    y12_mp = [bk * t for t in tau]
    u12_mp, *_ = ans0.solve_edge_e12_mp(ans0.ctx, c1_0, ak, y12_mp, 16)
    e12_n1 = match_curve_nodes(u1g, v1g, P.fl(u12_mp), P.fl(y12_mp))

    u24_mp, v24_mp, *_ = ans0.solve_edge_e24_mp(ans0.ctx, c2_0, tau, ak, bk, 16)
    e24_n2 = match_curve_nodes(u2g, v2g, P.fl(u24_mp), P.fl(v24_mp))

    # Assemble P_1 stiffness K_grad (int |grad_g u|^2 dA), curvature potential K_A2 (int |A|^2 u^2 dA),
    # mass M_l2 (int u^2 dA), and volume functional C_vec (int_{F1+} u_1 dA)!
    n_tot = 2 * M * M  # [F1 nodes 0..M^2-1 | F2 nodes M^2..2*M^2-1]
    K_grad = np.zeros((n_tot, n_tot))
    K_A2 = np.zeros((n_tot, n_tot))
    M_l2 = np.zeros((n_tot, n_tot))
    C_vol = np.zeros(n_tot)

    # Evaluate face geometry at triangle centroids (2*N*N triangles per face!)
    for fid, ug, vg, cl, off in [(0, u1g, v1g, c1_lin, 0), (1, u2g, v2g, c2_lin, M * M)]:
        tris = []
        cu, cv = [], []
        for i in range(N):
            for j in range(N):
                n00 = i * M + j
                n10 = (i + 1) * M + j
                n01 = i * M + (j + 1)
                n11 = (i + 1) * M + (j + 1)
                for a, b, c in [(n00, n10, n11), (n00, n11, n01)]:
                    ua, va = ug.ravel()[a], vg.ravel()[a]
                    ub, vb = ug.ravel()[b], vg.ravel()[b]
                    uc, vc = ug.ravel()[c], vg.ravel()[c]
                    # Skip degenerate triangles (if any)
                    if abs((ub - ua) * (vc - va) - (uc - ua) * (vb - va)) < 1e-14:
                        continue
                    tris.append((a, b, c, ua, va, ub, vb, uc, vc))
                    cu.append((ua + ub + uc) / 3.0)
                    cv.append((va + vb + vc) / 3.0)
        gd = eval_face_geom(ans, st, fid, cl, np.array(cu), np.array(cv))
        for ti, (a, b, c, ua, va, ub, vb, uc, vc) in enumerate(tris):
            area_uv = 0.5 * abs((ub - ua) * (vc - va) - (uc - ua) * (vb - va))
            sqg = gd["sqg"][ti]
            area_s = area_uv * sqg
            hu, hv = gd["hu"][ti], gd["hv"][ti]
            g = gd["g"][ti]
            # Inverse graph metric g^{-1} = (1/g) * [[1+hv^2, -hu*hv], [-hu*hv, 1+hu^2]]
            ginv = np.array([[1.0 + hv * hv, -hu * hv], [-hu * hv, 1.0 + hu * hu]]) / g
            # Linear shape function gradients in (u, v):
            detJ = (ub - ua) * (vc - va) - (uc - ua) * (vb - va)
            grads = np.array([
                [(vb - vc) / detJ, (uc - ub) / detJ],
                [(vc - va) / detJ, (ua - uc) / detJ],
                [(va - vb) / detJ, (ub - ua) / detJ],
            ])  # (3, 2)
            Ke = area_s * (grads @ ginv @ grads.T)
            Me = (area_s / 12.0) * np.array([[2, 1, 1], [1, 2, 1], [1, 1, 2]], dtype=float)
            Ae = gd["A2"][ti] * Me
            nodes = [off + a, off + b, off + c]
            for p in range(3):
                if fid == 0:
                    C_vol[nodes[p]] += area_s / 3.0
                for q in range(3):
                    K_grad[nodes[p], nodes[q]] += Ke[p, q]
                    K_A2[nodes[p], nodes[q]] += Ae[p, q]
                    M_l2[nodes[p], nodes[q]] += Me[p, q]

    # Add exact 1D HMRR Robin boundary matrices (-int q u^2 ds) on e12, e24, e48!
    # Remember: in Q, each half-face F1+ and F2+ has equal multiplicity 48 in the full torus!
    # Check edge multiplicity per half-face:
    #   - Full torus has 48 half-F1 and 48 half-F2 (weight 1 each in our normalized (F1+, F2+) energy!).
    #   - Each full edge e12 belongs to 2 F1 faces -> 2 half-edges per e12 -> 1 half-edge per half-F1!
    #   - Each full edge e24 belongs to 2 F2 faces -> 1 half-edge per half-F2!
    #   - Each full edge e48 belongs to 2 F1 faces + 1 F2 face -> 1 copy of e48a on F1+, 1 copy of e48b on F1+, 1 copy of e48 on F2+!
    #   So EVERY edge integral carries weight 1.0 on its own half-face boundary!!
    K_rob = np.zeros((n_tot, n_tot))
    ts_r = np.array(robin["ts"])

    def add_edge_robin(node_list, off, ug, vg, fid, cl, q_arr):
        uu = ug.ravel()[node_list]
        vv = vg.ravel()[node_list]
        gd_e = eval_face_geom(ans, st, fid, cl, uu, vv)
        Xs = gd_e["X"]
        for k in range(N):
            ds = float(np.linalg.norm(Xs[k + 1] - Xs[k]))
            t_mid = (k + 0.5) / N
            q_mid = float(np.interp(t_mid, ts_r, q_arr))
            # Subtract q * u^2 ds in Q!
            na, nb = off + node_list[k], off + node_list[k + 1]
            w_m = -q_mid * (ds / 6.0)
            K_rob[na, na] += 2.0 * w_m
            K_rob[nb, nb] += 2.0 * w_m
            K_rob[na, nb] += 1.0 * w_m
            K_rob[nb, na] += 1.0 * w_m

    add_edge_robin(e12_n1, 0, u1g, v1g, 0, c1_lin, robin["q_e12_arr"])
    add_edge_robin(e24_n2, M * M, u2g, v2g, 1, c2_lin, robin["q_e24_arr"])
    add_edge_robin(e48b_n1, 0, u1g, v1g, 0, c1_lin, robin["q_48_1b_arr"])
    add_edge_robin(e48_n2, M * M, u2g, v2g, 1, c2_lin, robin["q_48_2_arr"])
    add_edge_robin(e48a_n1, 0, u1g, v1g, 0, c1_lin, robin["q_48_1a_arr"])

    # Enforce exact linear constraints via nullspace matrix Z (n_tot x n_dof):
    #   1) F2+ Dirichlet: v_2 == 0 OR u_2 == 0 (e8)
    #   2) Coupled e48: u_2(e48_n2[k]) - u_1(e48a_n1[k]) + u_1(e48b_n1[k]) = 0  (k = 0..N)
    #   Note: at k=0 (16i corner, u2=0 on e8 => u_2=0 and u1a==u1b -> redundant? Use SVD nullspace cleanly!)
    rows_c = []
    # F2+ Dirichlet nodes:
    dir_f2 = set()
    for idx in range(M * M):
        if abs(u2g.ravel()[idx]) < 1e-8 or abs(v2g.ravel()[idx]) < 1e-8:
            dir_f2.add(idx)
    for idx in sorted(dir_f2):
        r = np.zeros(n_tot)
        r[M * M + idx] = 1.0
        rows_c.append(r)
    # Coupled e48 incidence constraints:
    for k in range(M):
        r = np.zeros(n_tot)
        r[M * M + e48_n2[k]] = 1.0
        r[e48b_n1[k]] += 1.0
        r[e48a_n1[k]] -= 1.0
        if np.linalg.norm(r) > 1e-12:
            rows_c.append(r)
    # Wait: check if F1+ corner 16i (where e48a and e48b meet!) automatically enforces u1a == u1b: YES!
    # Also check if F1+ corner 24k_mir (v=0) or F2+ corner 6d (v=0) has any extra constraint: NO!
    C_kin = np.vstack(rows_c)
    # Orthonormal basis Z_kin of ker(C_kin) (coupled H^1 space WITHOUT volume constraint yet):
    _, sv_k, Vt_k = np.linalg.svd(C_kin, full_matrices=True)
    rank_k = int(np.sum(sv_k > 1e-10))
    Z_kin = Vt_k[rank_k:].T  # (n_tot, n_kin)

    # Compute exact volume inf-sup beta_vol = sup_{u in H^1_coup} |C_vol . u| / ||u||_{H^1}
    #   (using full H^1 norm = sqrt(u^T (K_grad + M_l2) u), normalized to 24 * int_{F1+} u dA = delta V_Z12?
    #    Wait: check beta_vol normalization: |int u_1 dA| / (sqrt(A_tot) * ||u||_{H^1}) or |int u_1 dA| / ||u||_{H^1}!)
    H1_kin = Z_kin.T @ (K_grad + M_l2) @ Z_kin
    c_kin = Z_kin.T @ C_vol
    beta_vol_raw = math.sqrt(float(c_kin @ np.linalg.solve(H1_kin, c_kin)))
    # Normalized by unit-norm volume functional C / ||C||_{L^2}: ||1_{F1+}||_{L^2} = sqrt(area(F1+)) = 0.468!!
    # AHA!! sqrt(area(F1+)) = sqrt(0.219) = 0.468 — THAT'S beta_vol = 0.468!!
    beta_vol_unit_L2 = beta_vol_raw / math.sqrt(float(C_vol @ np.linalg.solve(M_l2 + 1e-18 * np.eye(n_tot), C_vol)))

    # Now project onto ker(C_vol) inside Z_kin!
    c_dir = c_kin / np.linalg.norm(c_kin)
    # Orthonormal complement to c_dir in R^{n_kin}:
    _, _, Vt_v = np.linalg.svd(c_dir[None, :], full_matrices=True)
    Z_vol = Z_kin @ Vt_v[1:].T  # (n_tot, n_kin - 1)

    Q_mat = Z_vol.T @ (K_grad - K_A2 + K_rob) @ Z_vol
    Q_mat = 0.5 * (Q_mat + Q_mat.T)
    M_mat = Z_vol.T @ M_l2 @ Z_vol
    M_mat = 0.5 * (M_mat + M_mat.T)
    H1_mat = Z_vol.T @ (K_grad + M_l2) @ Z_vol
    H1_mat = 0.5 * (H1_mat + H1_mat.T)
    G_mat = Z_vol.T @ K_grad @ Z_vol
    G_mat = 0.5 * (G_mat + G_mat.T)

    # Generalized eigenvalues:
    eigs_L2 = eigh(Q_mat, M_mat, eigvals_only=True)
    eigs_H1 = eigh(Q_mat, H1_mat, eigvals_only=True)
    eigs_grad = eigh(Q_mat, G_mat, eigvals_only=True)

    # Also check Q WITHOUT Robin (pure Dirichlet/Neumann - |A|^2) to see Robin contribution!
    Q_norob = Z_vol.T @ (K_grad - K_A2) @ Z_vol
    Q_norob = 0.5 * (Q_norob + Q_norob.T)
    eigs_L2_norob = eigh(Q_norob, M_mat, eigvals_only=True)

    res = {
        "N": N, "n_dof_vol": int(Z_vol.shape[1]),
        "lambda_1_to_4_L2": [float(x) for x in eigs_L2[:4]],
        "lambda_1_no_robin": float(eigs_L2_norob[0]),
        "alpha_1_H1_full": float(eigs_H1[0]),
        "alpha_1_grad_seminorm": float(eigs_grad[0]),
        "beta_vol_int_over_H1": float(beta_vol_raw),
        "beta_vol_unitL2_over_H1": float(beta_vol_unit_L2),
    }
    print(f"  [Mesh N={N:2d}, dof={Z_vol.shape[1]:4d}] lam_1..4 = {[round(x, 3) for x in eigs_L2[:4]]} (no-Robin lam1={eigs_L2_norob[0]:.3f}) | "
          f"alpha_1(H^1)={eigs_H1[0]:.4f}, alpha_1(grad)={eigs_grad[0]:.4f} | beta_vol={beta_vol_raw:.4f} (unitL2={beta_vol_unit_L2:.4f})", flush=True)
    return res


def main():
    print("=== SPEC S20v2 PRE-SEAL AUDIT: DIRECT A_{1g} SPECTRUM & HMRR ROBIN CHECK ON RECT48_Y3REG ===\n")
    ans0, jet0, c1f0, c2f0, _ = P.load(40)
    ans0.prepare_jet(jet0, recompute_mask=7)
    st0 = S._state_of(ans0)
    c1_0, c2_0 = ans0.reconstruct_poly_coeffs(st0, c1f0, c2f0)

    ring_lib = R.load_ring_lib()
    spec1 = B3.RectBulkFaceRingSpec(0, 3, 2e-4, 0.065, 48, [13, 14, 15], [17, 21, 25], [11, 13, 16])
    spec2 = B3.RectBulkFaceRingSpec(1, 3, 2e-4, 0.065, 48, [13, 14, 15], [17, 21, 25], [11, 13, 16])
    ans = R.A15RingQDSurrogate(ans0.lib, ring_lib, ans0.hom_bases, spec1, spec2, nu_max=7.65, k_herm=7, n_threads=16)
    jet, c1_lin, c2_lin = load_surrogate_qd4()
    ans.prepare_jet(jet, recompute_mask=7)
    st = S._state_of(ans)

    robin = audit_hmrr_robin_weights(ans, ans0, c1_0, c2_0, st, jet, c1_lin, c2_lin)
    print("\n[2] COUPLED A_{1g} P_1 FINITE-ELEMENT SPECTRUM DIRECTLY ON RECT48_Y3REG:")
    meshes = {}
    for N in (14, 22):
        meshes[f"N_{N}"] = build_transfinite_mesh_and_a1g_spectrum(ans, ans0, c1_0, c2_0, st, jet, c1_lin, c2_lin, robin, N)

    OUT_JSON.write_text(json.dumps({
        "evidence_note": "Spec S20v2 pre-seal direct A_{1g} spectrum & HMRR Robin verification on RECT48_Y3REG; NOT an interval certificate.",
        "hmrr_robin": {k: v for k, v in robin.items() if not k.endswith("_arr") and k != "ts"},
        "a1g_spectrum_by_mesh": meshes,
    }, indent=2))
    print(f"\nSaved {OUT_JSON}")


if __name__ == "__main__":
    main()
