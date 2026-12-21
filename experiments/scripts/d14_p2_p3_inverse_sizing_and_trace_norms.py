#!/usr/bin/env python3
"""
Round D14 prerequisite checks P2 + P3 (floating-point / quad-double DIAGNOSTICS ONLY; never a certificate).

Conventions (identical to the evaluated a-priori chain, r0 = 0.14, gamma = 2.75, rho = min(r/r0, 1)):
  ||u||_X^2      = sum_{k<=4} int rho^(2k-2-2g) r0^(2k-2) |D^k u|^2 dA            (H^4_g(cyl), both half-faces)
  ||f||_Yint^2   = sum_{j<=2} int rho^(2j+2-2g) r0^(2j+2) |D^j f|^2 dA            (H^2_{g-2}(cyl) interior data)
  ||g||_Ytr,s^2  = sum_{j<=s} int rho^(2(j+kb)-1-2g) r0^(2(j+kb)-1) |d_s^j g|^2 ds (edge data of order kb)
  The sharp trace index is 4 - kb - 1/2; it is bracketed by the integer indices
      "lo" = floor (smaller data norm -> LARGER inverse estimate)  and  "hi" = ceil (larger data norm).
  kb = 1 for the three angle channels (e12, e24, ang48 x 3 components), kb = 0 for e8 and the e48 incidence.

P3  Weighted data norms of ALL residual channels of the stored surrogate (interior + edges + volume).
P2  Discrete lower bound for the inverse of the linearization DF(u0): X -> Y,
        K_poly(deg) = sup { ||du||_X / ||DF du||_Y : du in the Hermite-locked polynomial directions of degree deg },
    jets, frame scalars and Delta p frozen.  A sup over a subspace is a LOWER bound for the true inverse norm.
    The maximiser found in float64 is re-evaluated with quad-double accurate sums (exact discrete ratio).
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import s20a1_a15_qd_surrogate as S  # noqa: E402

ROOT = SCRIPT_DIR.parents[1]
SURR_JSON = ROOT / "experiments" / "results" / "S20a1_qd_surrogate.json"
OUT_JSON = ROOT / "experiments" / "results" / "D14_p2_p3_inverse_sizing_and_trace_norms.json"

R0, GAMMA = 0.14, 2.75
EPS = 2.0 ** -120
T15 = [(s - b, b) for s in range(5) for b in range(s + 1)]          # Taylor index -> (a, b), t2d_idx order
FAC15 = np.array([math.factorial(a) * math.factorial(b) * math.sqrt(math.comb(a + b, a)) for a, b in T15])
ORD15 = np.array([a + b for a, b in T15])
ROW_W = {"e12": 3.0, "e24": 3.0, "e8": 10.0, "inc48": 10.0, "ang48": 3.0, "vol": 20.0}
CHANNELS = [("e12", 1), ("e24", 1), ("e8", 0), ("inc48", 0), ("ang48_x", 1), ("ang48_y", 1), ("ang48_z", 1)]


def fl(xs):
    return np.array([float(x) for x in xs])


def qd_from_f64(a: np.ndarray) -> np.ndarray:
    out = np.zeros(a.shape + (4,), dtype=np.float64)
    out[..., 0] = a
    return np.ascontiguousarray(out)


def matmul_qd(lib, A, B, nthreads=16):
    m, k = A.shape[0], A.shape[1]
    n = B.shape[1]
    out = np.empty((m, n, 4), dtype=np.float64)
    lib.a15_qd_matmul(m, k, n, S.dp_ptr(np.ascontiguousarray(A)), S.dp_ptr(np.ascontiguousarray(B)), S.dp_ptr(out), nthreads)
    return out


def load(deg: int):
    data = json.loads(SURR_JSON.read_text())
    lib = S.load_qd_lib()
    hom = S.compute_exact_homogeneous_bases(data["nu_max"])
    e = data["ladder"][f"deg_{deg}"]
    ans = S.A15QDSurrogate(lib, hom, nu_max=data["nu_max"], k_herm=data["k_herm"], deg=deg)
    return (ans, np.array(e["jet_qd4"], dtype=np.float64), np.array(e["c1_free_qd4"], dtype=np.float64),
            np.array(e["c2_free_qd4"], dtype=np.float64), e)


# ----------------------------------------------------------------------------------------------------------------
# Interior: X samples of the basis, linearised PDE samples (value + 1st + 2nd derivatives), residual norm
# ----------------------------------------------------------------------------------------------------------------
def interior(ans, jet, c1f, c2f, n_gl: int, want_ops: bool):
    lib = ans.lib
    ans.prepare_jet(jet, recompute_mask=7)
    state = S._state_of(ans)
    c1_full, c2_full = ans.reconstruct_poly_coeffs(state, c1f, c2f)
    ak, bk, si, dp = (S.qd4_to_mp(jet[0]), S.qd4_to_mp(jet[1]), S.qd4_to_mp(jet[2]), S.qd4_to_mp(jet[5]))
    tau, w_tau = S.leggauss_mp(n_gl)
    U1, V1, J1, U2, V2, J2, _, _, _ = ans.build_domain_points_mp(
        ans.ctx, c1_full, c2_full, ak, bk, si, tau, cluster=True, n_threads=ans.n_threads)
    W2d = np.array([float(w_tau[i] * w_tau[j]) for i in range(n_gl) for j in range(n_gl)])
    npts = n_gl * n_gl
    faces = []
    for face, (U, V, J, cfull, cinfo, dpq) in enumerate([
            (U1, V1, J1, c1_full, ans.f1_cinfo, np.array(S.mp_to_qd4(dp), dtype=np.float64)),
            (U2, V2, J2, c2_full, ans.f2_cinfo, np.zeros(4, dtype=np.float64))]):
        uq, vq = S.mp_list_to_qd4_arr(U), S.mp_list_to_qd4_arr(V)
        h_t4 = ans.eval_h_t2d(ans.ctx, face, cfull, uq, vq, K=4, n_threads=ans.n_threads)
        pde0 = np.empty((npts, 6, 4), dtype=np.float64)
        lib.a15_eval_pde_t2d2_from_h_t2d4(npts, S.dp_ptr(h_t4), S.dp_ptr(dpq), S.dp_ptr(pde0))
        hu, hv = h_t4[:, 1, 0], h_t4[:, 2, 0]
        dA = W2d * np.sqrt(1.0 + hu * hu + hv * hv) * fl(J)
        uf, vf = fl(U), fl(V)
        corners = [(float(cinfo[c][0]), float(cinfo[c][1])) for c in range(3)]
        r = np.min(np.stack([np.hypot(uf - uc, vf - vc) for uc, vc in corners], axis=1), axis=1)
        rho = np.minimum(r / R0, 1.0)
        wx = np.stack([np.sqrt(rho ** (2 * k - 2 - 2 * GAMMA) * R0 ** (2 * k - 2) * dA) for k in range(5)])
        wy = np.stack([np.sqrt(rho ** (2 * j + 2 - 2 * GAMMA) * R0 ** (2 * j + 2) * dA) for j in range(3)])
        res_s = (pde0[:, :, 0] * FAC15[:6]) * wy[ORD15[:6]].T                      # (npts, 6)
        fd = {"npts": npts, "r": r, "h_t4": h_t4, "pde0": pde0, "dpq": dpq, "wx": wx, "wy": wy, "uq": uq, "vq": vq,
              "res_Yint": float(np.linalg.norm(res_s)), "corners": corners}
        if want_ops:
            t0 = time.time()
            P = ans._project_cheb_basis(face, state, U, V, K=4, n_threads=ans.n_threads)   # (15, npts, nfree, 4)
            P[3] *= 0.5
            P[5] *= 0.5                                                              # back to Taylor coefficients
            nfree = P.shape[2]
            fd.update({"P": P, "nfree": nfree})
            print(f"    face {face + 1}: projected basis T2D(4) in {time.time() - t0:.1f}s "
                  f"(npts={npts}, nfree={nfree})", flush=True)
        faces.append(fd)
    return faces


def lin_pde_samples(lib, fd) -> np.ndarray:
    """Weighted samples (6 * npts, nfree) of D^j [DF_int dh_k], j <= 2, for the current basis fd["P"],
    by an exact-to-2^-120 forward difference of the quad-double PDE kernel."""
    P, npts, nfree = fd["P"], fd["npts"], fd["nfree"]
    Ai = np.empty((6, npts, nfree))
    hp = np.empty_like(fd["h_t4"])
    pp = np.empty_like(fd["pde0"])
    dd = np.empty_like(fd["pde0"])
    for k in range(nfree):
        arr = np.ascontiguousarray(np.transpose(P[:, :, k, :], (1, 0, 2))) * EPS
        lib.a15_qd_add_arr(npts * 15, S.dp_ptr(fd["h_t4"]), S.dp_ptr(arr), S.dp_ptr(hp))
        lib.a15_eval_pde_t2d2_from_h_t2d4(npts, S.dp_ptr(hp), S.dp_ptr(fd["dpq"]), S.dp_ptr(pp))
        lib.a15_qd_sub_arr(npts * 6, S.dp_ptr(pp), S.dp_ptr(fd["pde0"]), S.dp_ptr(dd))
        Ai[:, :, k] = ((dd[:, :, 0] / EPS) * FAC15[:6]).T * fd["wy"][ORD15[:6]]
    return Ai.reshape(6 * npts, nfree)


def orthonormalise_face(lib, fd, max_pass: int = 4) -> tuple[np.ndarray, list]:
    """Change of basis T (quad-double) making the X-norm samples of the face basis orthonormal.
    Each pass: float64 QR of the current (quad-double accurate) samples, T <- T * D^-1 R^-1 accumulated in
    quad-double, basis recomputed from the ORIGINAL basis as P0 * T in quad-double.  The X-Gram defect drops by
    ~1e-16 * cond per pass, so cond(B) up to ~1e30 is handled in 2-3 passes."""
    npts, nfree = fd["npts"], fd["nfree"]
    P0 = np.ascontiguousarray(fd["P"].reshape(15 * npts, nfree, 4))
    wrow = (FAC15[:, None] * fd["wx"][ORD15]).reshape(15 * npts)
    T = qd_from_f64(np.eye(nfree))
    Pc = P0
    hist = []
    for it in range(max_pass + 1):
        Bf = Pc[:, :, 0] * wrow[:, None]
        cn = np.linalg.norm(Bf, axis=0)
        G = (Bf / cn).T @ (Bf / cn)
        defect = float(np.linalg.norm(G - np.eye(nfree), 2))
        sv = np.linalg.svd(Bf / cn, compute_uv=False)
        hist.append({"pass": it, "gram_defect_colscaled": defect, "cond_colscaled": float(sv[0] / max(sv[-1], 1e-300)),
                     "max_abs_colnorm_minus_1": float(np.max(np.abs(cn - 1.0)))})
        if it > 0 and defect < 1e-11 and hist[-1]["max_abs_colnorm_minus_1"] < 1e-11:
            break
        if it == max_pass:
            break
        _, R = np.linalg.qr(Bf / cn)
        step = np.linalg.solve(R, np.eye(nfree)) / cn[:, None]
        T = matmul_qd(lib, T, qd_from_f64(step))
        Pc = matmul_qd(lib, P0, T)
    fd["P"] = np.ascontiguousarray(Pc.reshape(15, npts, nfree, 4))
    fd["Bx"] = Pc[:, :, 0] * wrow[:, None]
    return T, hist


# ----------------------------------------------------------------------------------------------------------------
# Edges + volume: residual, analytic bulk Jacobian rows, tangential derivative chains, weighted trace samples
# ----------------------------------------------------------------------------------------------------------------
def edges(ans, jet, c1f, c2f, m_e: int, need_jac: bool, all_cols: bool = False):
    """all_cols=False (Round D14 P2): Jacobian chains for the polynomial columns only.
    all_cols=True  (Round D15 extension): also the n_jet parameter columns (64-digit forward differences),
    column order [jets | c1_free | c2_free]."""
    lib = ans.lib
    tau, w = S.leggauss_mp(m_e)                 # unclustered Gauss-Legendre nodes on [0, 1]
    D = S.gl_diff_matrix_mp(tau)
    gv, u1, v1, u2, v2 = S.build_collocation_points_mp(ans, jet, c1f, c2f, 4)
    pre = {"u1_int_qd4": S.mp_list_to_qd4_arr(u1), "v1_int_qd4": S.mp_list_to_qd4_arr(v1),
           "u2_int_qd4": S.mp_list_to_qd4_arr(u2), "v2_int_qd4": S.mp_list_to_qd4_arr(v2),
           "t_edg": list(tau), "t_edg_qd4": S.mp_list_to_qd4_arr(list(tau)), "w_edg_qd4": S.mp_list_to_qd4_arr(list(w)),
           "D_gl_qd4": S.mp_list_to_qd4_arr([D[i][j] for i in range(m_e) for j in range(m_e)])}
    r_vec, J = ans.eval_res_and_jac_qd(jet, c1f, c2f, u1, v1, u2, v2, tau, w, D, gv, need_jac, 7,
                                       pre_qd4=pre, jet_fd=all_cols)
    state = S._state_of(ans)
    _, aux = ans._eval_res_on_ctx(ans.ctx, state, jet, c1f, c2f, u1, v1, u2, v2, tau, w, D, gv,
                                  n_threads=ans.n_threads, return_aux=True, pre_qd4=pre)
    n1, n2, m = len(u1), len(u2), m_e
    off = n1 + n2
    rows = {"e12": list(range(off, off + m)), "e24": list(range(off + m, off + 2 * m)),
            "e8": list(range(off + 2 * m, off + 3 * m)), "inc48": list(range(off + 3 * m, off + 4 * m))}
    for c, nm in enumerate(("ang48_x", "ang48_y", "ang48_z")):
        rows[nm] = [off + 4 * m + 3 * i + c for i in range(m)]
    row_vol = off + 7 * m
    assert len(r_vec) == row_vol + 1
    zero = [mp.mpf(0)] * m
    geo = {"e12": (aux["u1_12"], aux["y_12"], ans.f1_cinfo), "e24": (aux["u2_24"], aux["v2_24"], ans.f2_cinfo),
           "e8": (zero, aux["v_e8"], ans.f2_cinfo), "inc48": (aux["u2_48"], aux["v2_48"], ans.f2_cinfo)}
    for nm in ("ang48_x", "ang48_y", "ang48_z"):
        geo[nm] = geo["inc48"]
    wq = fl(w)
    out = {"m": m, "channels": {}, "res_vol": float(r_vec[row_vol]) / ROW_W["vol"],
           "r_vec": r_vec, "rows": rows, "row_vol": row_vol}
    nj = 0 if all_cols else ans.n_jet
    if need_jac:
        out["J_vol_qd"] = np.ascontiguousarray(J[nj:, row_vol, :][None, :, :])            # (1, ncols, 4), x20
    for nm, kb in CHANNELS:
        uu, vv, cinfo = geo[nm]
        du = [sum(D[i][k] * uu[k] for k in range(m)) for i in range(m)]
        dv = [sum(D[i][k] * vv[k] for k in range(m)) for i in range(m)]
        sp = [mp.sqrt(du[i] ** 2 + dv[i] ** 2) for i in range(m)]                        # ds/dtau (planar)
        E = [[D[i][j] / sp[i] for j in range(m)] for i in range(m)]                      # d/ds
        corners = [(float(cinfo[c][0]), float(cinfo[c][1])) for c in range(3)]
        uf, vf, spf = fl(uu), fl(vv), fl(sp)
        r = np.min(np.stack([np.hypot(uf - uc, vf - vc) for uc, vc in corners], axis=1), axis=1)
        rho = np.minimum(r / R0, 1.0)
        s_hi = 4 - kb
        wt = np.stack([np.sqrt(wq * spf * rho ** (2 * (j + kb) - 1 - 2 * GAMMA) * R0 ** (2 * (j + kb) - 1))
                       for j in range(s_hi + 1)])                                         # (s_hi+1, m)
        key = nm.split("_")[0]
        g = [r_vec[i] / mp.mpf(ROW_W[key]) for i in rows[nm]]
        res_j = []
        for j in range(s_hi + 1):
            res_j.append(float(np.linalg.norm(fl(g) * wt[j])))
            g = [sum(E[i][k] * g[k] for k in range(m)) for i in range(m)]
        ch = {"kb": kb, "s_lo": s_hi - 1, "s_hi": s_hi, "wt": wt, "E_mp": E, "length": float(np.sum(wq * spf)),
              "min_r": float(np.min(r)), "res_by_order": res_j,
              "res_lo": float(np.linalg.norm(res_j[:s_hi])), "res_hi": float(np.linalg.norm(res_j))}
        if need_jac:
            Eq = S.mp_list_to_qd4_arr([E[i][j] for i in range(m) for j in range(m)]).reshape(m, m, 4)
            Gq = np.ascontiguousarray(np.transpose(J[nj:, rows[nm], :], (1, 0, 2)))       # (m, ncols, 4), x ROW_W
            chain = []
            for j in range(s_hi + 1):
                chain.append(Gq)
                if j < s_hi:
                    Gq = matmul_qd(lib, Eq, Gq)
            ch["chain_qd"] = chain
        out["channels"][nm] = ch
    return out


# ----------------------------------------------------------------------------------------------------------------
def p3_report(faces, ed, v_err_accurate: float) -> dict:
    """Volume channel: the stored accurate-quadrature |V(Z12) - 1| is the residual; the value of the discrete
    volume functional on THIS script's unclustered edge grid differs from it by quadrature error only."""
    yint = math.sqrt(faces[0]["res_Yint"] ** 2 + faces[1]["res_Yint"] ** 2)
    rep = {"interior_H2cyl": yint, "interior_F1": faces[0]["res_Yint"], "interior_F2": faces[1]["res_Yint"],
           "volume_abs": v_err_accurate, "volume_discrete_functional_on_this_grid_quadrature_artifact": abs(ed["res_vol"]),
           "edge_channels": {}}
    lo = hi = 0.0
    for nm, ch in ed["channels"].items():
        rep["edge_channels"][nm] = {"kb": ch["kb"], "trace_lo": ch["res_lo"], "trace_hi": ch["res_hi"],
                                    "by_derivative_order": ch["res_by_order"], "edge_length": ch["length"],
                                    "min_r_node": ch["min_r"]}
        lo += ch["res_lo"] ** 2
        hi += ch["res_hi"] ** 2
    rep["edges_total_lo"], rep["edges_total_hi"] = math.sqrt(lo), math.sqrt(hi)
    rep["Y0_total_lo"] = math.sqrt(yint ** 2 + lo + v_err_accurate ** 2)
    rep["Y0_total_hi"] = math.sqrt(yint ** 2 + hi + v_err_accurate ** 2)
    for tag in ("lo", "hi"):
        y0 = rep[f"Y0_total_{tag}"]
        rep[f"K_max_closing_test_lt_1_{tag}"] = math.sqrt(1.0 / (4.0 * y0 * 25.0))
        rep[f"K_max_closing_test_lt_0p01_{tag}"] = math.sqrt(0.01 / (4.0 * y0 * 25.0))
    return rep


def p2_sizing(ans, faces, ed) -> dict:
    lib = ans.lib
    n1f, n2f = faces[0]["nfree"], faces[1]["nfree"]
    nc = n1f + n2f
    t0 = time.time()
    T1, h1 = orthonormalise_face(lib, faces[0])
    T2, h2 = orthonormalise_face(lib, faces[1])
    d1 = ["%.1e" % h["gram_defect_colscaled"] for h in h1]
    d2 = ["%.1e" % h["gram_defect_colscaled"] for h in h2]
    print(f"    X-orthonormalisation (quad-double): Gram defect per pass F1 {d1} F2 {d2} "
          f"(initial cond {h1[0]['cond_colscaled']:.1e} / {h2[0]['cond_colscaled']:.1e}) in {time.time() - t0:.1f}s", flush=True)
    Tfull = np.zeros((nc, nc, 4), dtype=np.float64)
    Tfull[:n1f, :n1f] = T1
    Tfull[n1f:, n1f:] = T2
    for ch in ed["channels"].values():
        ch["chain_qd"] = [matmul_qd(lib, g, Tfull) for g in ch["chain_qd"]]
    ed["J_vol_qd"] = matmul_qd(lib, ed["J_vol_qd"], Tfull)
    t0 = time.time()
    for fd in faces:
        fd["Ai"] = lin_pde_samples(lib, fd)
    print(f"    linearised PDE samples in the orthonormal basis in {time.time() - t0:.1f}s", flush=True)
    nB1, nB2 = faces[0]["Bx"].shape[0], faces[1]["Bx"].shape[0]
    B = np.zeros((nB1 + nB2, nc))
    B[:nB1, :n1f] = faces[0]["Bx"]
    B[nB1:, n1f:] = faces[1]["Bx"]
    nA1, nA2 = faces[0]["Ai"].shape[0], faces[1]["Ai"].shape[0]
    A_int = np.zeros((nA1 + nA2, nc))
    A_int[:nA1, :n1f] = faces[0]["Ai"]
    A_int[nA1:, n1f:] = faces[1]["Ai"]

    def edge_rows(bracket: str):
        parts, names = [], []
        for nm, ch in ed["channels"].items():
            s = ch["s_lo"] if bracket == "lo" else ch["s_hi"]
            key = nm.split("_")[0]
            for j in range(s + 1):
                parts.append(ch["chain_qd"][j][:, :, 0] / ROW_W[key] * ch["wt"][j][:, None])
                names.append(nm)
        return np.vstack(parts), names

    vol_row = ed["J_vol_qd"][:, :, 0] / ROW_W["vol"]
    cn = np.linalg.norm(B, axis=0)
    Bs = B / cn
    sB = np.linalg.svd(Bs, compute_uv=False)
    Qb, Rb = np.linalg.qr(Bs)
    out = {"n_cols": nc, "n1_free": n1f, "n2_free": n2f, "cond_B_after_orthonormalisation": float(sB[0] / sB[-1]),
           "orthonormalisation_history": {"F1": h1, "F2": h2}}

    def solve(bracket: str, vol_w: float, with_edges: bool = True):
        A_e, names = edge_rows(bracket)
        A = np.vstack([A_int, A_e, vol_w * vol_row]) if with_edges else np.vstack([A_int])
        M = np.linalg.solve(Rb.T, (A / cn).T).T                    # A * D^-1 * Rb^-1
        Uw, sv, Vt = np.linalg.svd(M, full_matrices=False)
        z = Vt[-1]
        v = np.linalg.solve(Rb, z) / cn                            # coefficient vector, ||B v|| = 1
        Av = A @ v
        tot = float(Av @ Av)
        shares = {"PDE1": float(Av[:nA1] @ Av[:nA1]) / tot, "PDE2": float(Av[nA1:nA1 + nA2] @ Av[nA1:nA1 + nA2]) / tot}
        if with_edges:
            o = nA1 + nA2
            m = ed["m"]
            for nm in names:
                shares[nm] = shares.get(nm, 0.0) + float(Av[o:o + m] @ Av[o:o + m]) / tot
                o += m
            shares["vol"] = float(Av[o] ** 2) / tot
        Bv = B @ v
        xs = {"F1": float(Bv[:nB1] @ Bv[:nB1]), "F2": float(Bv[nB1:] @ Bv[nB1:])}
        return {"K_poly": float(1.0 / sv[-1]), "norm_DF_poly": float(sv[0]),
                "smallest_singular_values": [float(x) for x in sv[-6:][::-1]],
                "K_from_2nd_to_6th_directions": [float(1.0 / x) for x in sv[-6:-1][::-1]],
                "worst_direction_Y_shares": shares, "worst_direction_X_shares": xs,
                "float64_ratio_check": float(np.linalg.norm(Bv) / np.linalg.norm(Av))}, v

    res = {}
    for bracket in ("lo", "hi"):
        res[f"trace_{bracket}"], v = solve(bracket, 1.0)
        res[f"trace_{bracket}"]["qd_verified_ratio"] = verify_qd(ans, faces, ed, v, bracket, 1.0)
    for vw in (0.1, 10.0):
        res[f"trace_lo_volw_{vw}"], _ = solve("lo", vw)
    out["variants"] = res
    return out


def verify_qd(ans, faces, ed, v: np.ndarray, bracket: str, vol_w: float) -> dict:
    """Re-evaluate ||B v|| / ||A v|| for the float64 coefficient vector v with quad-double accurate sums."""
    lib = ans.lib
    n1f = faces[0]["nfree"]
    vq_all = qd_from_f64(v.reshape(-1, 1))
    x2 = y2 = 0.0
    for face, fd in enumerate(faces):
        vq = np.ascontiguousarray(vq_all[:n1f] if face == 0 else vq_all[n1f:])
        npts = fd["npts"]
        P = fd["P"]
        dlt = matmul_qd(lib, P.reshape(15 * npts, P.shape[2], 4), vq).reshape(15, npts, 4)
        xs = (dlt[:, :, 0] * FAC15[:, None]) * fd["wx"][ORD15]
        x2 += float(np.sum(xs * xs))
        arr = np.ascontiguousarray(np.transpose(dlt, (1, 0, 2))) * EPS
        hp = np.empty_like(fd["h_t4"])
        pp = np.empty_like(fd["pde0"])
        dd = np.empty_like(fd["pde0"])
        lib.a15_qd_add_arr(npts * 15, S.dp_ptr(fd["h_t4"]), S.dp_ptr(arr), S.dp_ptr(hp))
        lib.a15_eval_pde_t2d2_from_h_t2d4(npts, S.dp_ptr(hp), S.dp_ptr(fd["dpq"]), S.dp_ptr(pp))
        lib.a15_qd_sub_arr(npts * 6, S.dp_ptr(pp), S.dp_ptr(fd["pde0"]), S.dp_ptr(dd))
        ys = ((dd[:, :, 0] / EPS) * FAC15[:6]).T * fd["wy"][ORD15[:6]]
        y2 += float(np.sum(ys * ys))
    y_int2 = y2
    for nm, ch in ed["channels"].items():
        s = ch["s_lo"] if bracket == "lo" else ch["s_hi"]
        key = nm.split("_")[0]
        for j in range(s + 1):
            g = matmul_qd(lib, ch["chain_qd"][j], vq_all)[:, 0, 0] / ROW_W[key] * ch["wt"][j]
            y2 += float(g @ g)
    gv = matmul_qd(lib, ed["J_vol_qd"], vq_all)[0, 0, 0] / ROW_W["vol"] * vol_w
    y2 += float(gv * gv)
    return {"norm_Bv": math.sqrt(x2), "norm_Av": math.sqrt(y2), "ratio": math.sqrt(x2 / y2),
            "interior_share_of_Av_sq": y_int2 / y2}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p3-degs", type=str, default="28,34,40")
    ap.add_argument("--p2-degs", type=str, default="28,34")
    ap.add_argument("--n-gl", type=int, default=48)
    ap.add_argument("--m-edge", type=int, default=72)
    ap.add_argument("--out", type=str, default=str(OUT_JSON))
    args = ap.parse_args()
    p3_degs = [int(x) for x in args.p3_degs.split(",") if x]
    p2_degs = [int(x) for x in args.p2_degs.split(",") if x]
    out = {"evidence_note": "floating-point / quad-double diagnostics on the stored surrogate; NOT interval-certified; "
                            "K_poly is a subspace sup, i.e. a LOWER bound for the true inverse norm",
           "r0": R0, "gamma": GAMMA, "n_gl": args.n_gl, "m_edge": args.m_edge, "P3_residual_data_norms": {},
           "P2_inverse_lower_bound": {}}
    if Path(args.out).exists():
        old = json.loads(Path(args.out).read_text())
        if old.get("n_gl") == args.n_gl and old.get("m_edge") == args.m_edge:
            out["P3_residual_data_norms"] = old.get("P3_residual_data_norms", {})
            out["P2_inverse_lower_bound"] = old.get("P2_inverse_lower_bound", {})
    for deg in sorted(set(p3_degs) | set(p2_degs)):
        t0 = time.time()
        do_p2 = deg in p2_degs
        ans, jet, c1f, c2f, entry = load(deg)
        print(f"[deg {deg}] n1_free={ans.n1_free} n2_free={ans.n2_free} (P2={'yes' if do_p2 else 'no'})", flush=True)
        ed = edges(ans, jet, c1f, c2f, args.m_edge, need_jac=do_p2)
        print(f"    edges done at {time.time() - t0:.1f}s", flush=True)
        faces = interior(ans, jet, c1f, c2f, args.n_gl, want_ops=do_p2)
        rep = p3_report(faces, ed, float(entry["diag"]["V_Z12_err"]))
        out["P3_residual_data_norms"][f"deg_{deg}"] = rep
        print(f"    P3: interior H2cyl={rep['interior_H2cyl']:.3e} | edges lo/hi={rep['edges_total_lo']:.3e}/"
              f"{rep['edges_total_hi']:.3e} | vol={rep['volume_abs']:.2e} | Y0 total lo/hi="
              f"{rep['Y0_total_lo']:.3e}/{rep['Y0_total_hi']:.3e} | K closing (<1) lo/hi="
              f"{rep['K_max_closing_test_lt_1_lo']:.3e}/{rep['K_max_closing_test_lt_1_hi']:.3e}", flush=True)
        for nm, c in rep["edge_channels"].items():
            print(f"        {nm:8s} kb={c['kb']} lo={c['trace_lo']:.3e} hi={c['trace_hi']:.3e} "
                  f"by order={[f'{x:.1e}' for x in c['by_derivative_order']]}", flush=True)
        if do_p2:
            sz = p2_sizing(ans, faces, ed)
            out["P2_inverse_lower_bound"][f"deg_{deg}"] = sz
            print(f"    P2: n_cols={sz['n_cols']} cond(B) after orthonormalisation={sz['cond_B_after_orthonormalisation']:.6f}", flush=True)
            for nm, v in sz["variants"].items():
                extra = f" qd-ratio={v['qd_verified_ratio']['ratio']:.4e}" if "qd_verified_ratio" in v else ""
                print(f"        {nm:42s} K_poly={v['K_poly']:.4e} ||DF||={v['norm_DF_poly']:.3e}{extra}", flush=True)
                print(f"            next K: {[f'{x:.2e}' for x in v['K_from_2nd_to_6th_directions']]}", flush=True)
                print(f"            worst-direction Y shares: "
                      f"{ {k: round(x, 3) for k, x in v['worst_direction_Y_shares'].items()} }", flush=True)
        ans.close()
        Path(args.out).write_text(json.dumps(out, indent=2))
        print(f"[deg {deg}] total {time.time() - t0:.1f}s", flush=True)
    print(f"saved {Path(args.out).name}")


if __name__ == "__main__":
    main()
