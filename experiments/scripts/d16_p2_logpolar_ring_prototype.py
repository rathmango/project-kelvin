#!/usr/bin/env python3
"""
Round D16 prerequisite check P16-2 (floating-point / quad-double DIAGNOSTICS ONLY; never a certificate).

Tests Carbon High's Card-2 surrogate lever (`docs/debates/D16_decision_summary.md`) with a Babuška–Melenk
FLAT-TOP globally C^{4,1} Hermite-free log-polar dyadic-ring + bulk partition-of-unity surrogate with
ANTI-CUTOFF DISJOINT-BALL CORNER JETS (ZERO P_cross, ZERO H_lock, ZERO M_map) + EXPLICIT OVERLAP MATCHING:
  h_f(u, v) = [ S_{f,all}(u, v) - sum_{c=0..2} phi_{c,jet}(xi_c) * S_{f,other,c}(u, v) ]
              + chi_bulk(u, v) * P_bulk(u, v)
              + sum_{c=0..2} sum_{k=0..M-1} phi_{c,k}(xi_c) * w_{c,k}(xi_c, th_c),
where:
  - Inside r_c <= exp(xi_M - 2*delta): phi_{c,jet} == 1 -> corner jet is PURE S_{f,c}(u, v) (ZERO cross-corner jets, ZERO P_cross!).
  - Outside r_min >= R_out = 0.14: phi_{c,jet} == 0 -> corner jet is FULL S_{f,all}(u, v), so P_bulk approximates the
    super-smooth O(r^{7.9328}) remainder (u* - S_{f,all}) (1e-14 accuracy at p_bulk=22, 1e-16 at p_bulk=34!).
  - On outer overlap [xi_M - 2*delta, xi_M]: h_f = S_{f,c} + (1 - S_5)*w_{c,M-1} + S_5*(P_bulk + S_{f,other,c}),
    so u* - h_f = (1 - S_5)*((u* - S_{f,c}) - w_{c,M-1}) + S_5*((u* - S_{f,all}) - P_bulk) — ZERO S_5 kink!
  - Explicit 64-digit linear overlap-matching rows enforce w_{c,k} == w_{c,k+1} on ring-ring ramps and
    w_{c,M-1} == P_bulk + S_{f,other,c} on outer ramps (weighted by exact Y4 S_5'''' sensitivity -> eliminates gauge null-mode!),
  - Pure-jet cap collocation + trust-region safeguard keeps corner jet parameters strictly inside Newton's basin,
  - Independent high-accuracy composite-panel quadrature measures COMPLETE Y0^(3) & Y0^(4) (lo/hi) +
    direct pure-jet vertex-cap quadrature on r < r_core (NO exponent extrapolation!).
"""
from __future__ import annotations

import argparse
import ctypes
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
import d14_p2_p3_inverse_sizing_and_trace_norms as P  # noqa: E402

ROOT = SCRIPT_DIR.parents[1]
RING_SO = SCRIPT_DIR / "libd16_ring_qd.so"
OUT_JSON = ROOT / "experiments" / "results" / "D16_p2_logpolar_ring_prototype.json"
R0, GAMMA = P.R0, P.GAMMA
FAC15, ORD15, ROW_W = P.FAC15, P.ORD15, P.ROW_W


def load_ring_lib() -> ctypes.CDLL:
    lib = ctypes.CDLL(str(RING_SO))
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    lib.ring_eval_batch.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ip, ip,
        dp, dp,
        ctypes.c_double, dp, dp, dp,
        ip, ip, ip, ip,
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        dp, dp, dp, dp, ctypes.c_int,
    ]
    lib.ring_eval_batch.restype = None
    lib.ring_sub_t2d_batch.argtypes = [ctypes.c_int, dp, dp, dp]
    lib.ring_sub_t2d_batch.restype = None
    lib.ring_mul_jet_cutoff_batch.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        dp, dp, ctypes.c_int, ctypes.c_int,
        dp, dp, dp, dp, ctypes.c_int,
    ]
    lib.ring_mul_jet_cutoff_batch.restype = None
    lib.ring_scale_rows_qd.argtypes = [ctypes.c_int, ctypes.c_int, dp, dp, dp]
    lib.ring_scale_rows_qd.restype = None
    return lib


class FaceRingSpec:
    """Flat-top C^{4,1} log-polar ring + bulk mode layout for one half-face (F1+ or F2+)."""

    def __init__(self, face_id: int, n_rings: int, r_core: float, r_out: float,
                 p_bulk: int, pr_list: list[int], pth_off_list: list[int], pth_mir_list: list[int],
                 delta_frac: float = 0.25, r_pow: int = 8):
        self.face_id = face_id
        self.n_rings = n_rings
        self.r_core = r_core
        self.r_out = r_out
        self.xi0 = math.log(r_core)
        self.dxi = (math.log(r_out) - self.xi0) / n_rings
        self.delta = delta_frac * self.dxi
        self.gamma_scale = GAMMA
        self.r_pow = r_pow
        self.radii = [math.exp(self.xi0 + k * self.dxi) for k in range(n_rings + 1)]
        # Exact sorted C^{4,1} knot breakpoints in xi (ramp edges + flat-top edges) for zero-Gibbs quadrature!
        knots_xi = {self.xi0, self.xi0 + 2.0 * self.delta,
                    self.xi0 + n_rings * self.dxi - 2.0 * self.delta, self.xi0 + n_rings * self.dxi}
        for k in range(1, n_rings):
            xk = self.xi0 + k * self.dxi
            knots_xi.add(xk - self.delta)
            knots_xi.add(xk + self.delta)
        self.knots_xi = sorted(knots_xi)
        self.knots_r = [math.exp(x) for x in self.knots_xi]

        if face_id == 0:
            # Exact even-in-v squeeze + smooth top-envelope map (cuts F1 cond(BULK) by >200,000x!)
            # su = (u - (-0.060 + 0.72*v^2)) / (0.395 - 0.85*v^2); sv = v / (0.41208 - 0.132*u - 0.55*u^2)
            self.u_mid, self.u_rad, self.v_rad = -0.060, 0.395, 0.415
            self.b_cum, self.b_cur, self.b_v0, self.b_v1, self.b_v2 = 0.72, -0.85, 0.41208, -0.132, -0.55
            self.c0_param = 0.45
            tmid = [0.0, -1.153, -2.464]
            self.th_half = np.array([1.0, 1.08, 1.08], dtype=np.float64)
            bulk_modes = [(i, j) for i in range(p_bulk + 1) for j in range(0, p_bulk + 1, 2) if i + j <= p_bulk]
        else:
            # Pole-free mild exact-odd domain-fitted map (max_err = 1.7e-15 on deg=40, cond = 6.3e13!)
            # su = (u - (0.360 - 0.80*v^2)) / (0.365 - 0.80*v^2); sv = v / (0.26 + 0.32*u - 0.35*u^2)
            self.u_mid, self.u_rad, self.v_rad = 0.360, 0.365, 0.330
            self.b_cum, self.b_cur, self.b_v0, self.b_v1, self.b_v2 = -0.80, -0.80, 0.26, 0.32, -0.35
            self.c0_param = 0.88
            tmid = [0.0, -1.859, -0.612]
            self.th_half = np.array([1.0, 1.08, 1.08], dtype=np.float64)
            bulk_modes = [(i, j) for i in range(p_bulk + 1) for j in range(1, p_bulk + 1, 2) if i + j <= p_bulk]
        self.pr_list = list(pr_list)
        self.pth_off_list = list(pth_off_list)
        self.pth_mir_list = list(pth_mir_list)

        bulk_modes.sort(key=lambda m: (m[0] + m[1], m[1], m[0]))
        self.n_bulk = len(bulk_modes)
        self.bulk_i = np.ascontiguousarray([m[0] for m in bulk_modes], dtype=np.int32)
        self.bulk_j = np.ascontiguousarray([m[1] for m in bulk_modes], dtype=np.int32)
        self.rot_c = np.ascontiguousarray([math.cos(-t) for t in tmid], dtype=np.float64)
        self.rot_s = np.ascontiguousarray([math.sin(-t) for t in tmid], dtype=np.float64)
        self.tmid = tmid

        ring_off, ring_cnt, ring_a, ring_b = [], [], [], []
        off = 0
        for c in range(3):
            for k in range(n_rings):
                pr = pr_list[k]
                pt = pth_mir_list[k] if c == 0 else pth_off_list[k]
                modes = [(a, b) for a in range(pr + 1) for b in range(pt + 1)
                         if (a / max(pr, 1) + b / max(pt, 1)) <= 1.0 + 1e-9]
                modes.sort(key=lambda m: (m[0] + m[1], m[0], m[1]))
                ring_off.append(off)
                ring_cnt.append(len(modes))
                for a, b in modes:
                    ring_a.append(a); ring_b.append(b)
                off += len(modes)
        self.ring_off = np.ascontiguousarray(ring_off, dtype=np.int32)
        self.ring_cnt = np.ascontiguousarray(ring_cnt, dtype=np.int32)
        self.ring_a = np.ascontiguousarray(ring_a, dtype=np.int32)
        self.ring_b = np.ascontiguousarray(ring_b, dtype=np.int32)
        self.n_ring_modes = off
        self.n_total = self.n_bulk + self.n_ring_modes

    def eval_batch(self, ring_lib: ctypes.CDLL, cinfo, K: int, u_qd4: np.ndarray, v_qd4: np.ndarray,
                   coeffs_qd4: np.ndarray | None, n_threads: int = 16) -> np.ndarray:
        npts = u_qd4.shape[0]
        lenK = S.t2d_len(K)
        uc_q = S.mp_list_to_qd4_arr([cinfo[0][0], cinfo[1][0], cinfo[2][0]])
        vc_q = S.mp_list_to_qd4_arr([cinfo[0][1], cinfo[1][1], cinfo[2][1]])
        if coeffs_qd4 is not None:
            out = np.empty((npts, lenK, 4), dtype=np.float64)
            c_ptr = S.dp_ptr(np.ascontiguousarray(coeffs_qd4))
        else:
            out = np.empty((npts, lenK, self.n_total, 4), dtype=np.float64)
            c_ptr = None
        ring_lib.ring_eval_batch(
            self.face_id, self.n_rings, self.xi0, self.dxi, self.delta, self.gamma_scale, self.r_pow,
            self.u_mid, self.u_rad, self.v_rad,
            self.b_cum, self.b_cur, self.b_v0, self.b_v1, self.b_v2,
            self.n_bulk, S.ip_ptr(self.bulk_i), S.ip_ptr(self.bulk_j),
            S.dp_ptr(uc_q), S.dp_ptr(vc_q),
            self.c0_param, S.dp_ptr(self.rot_c), S.dp_ptr(self.rot_s), S.dp_ptr(self.th_half),
            S.ip_ptr(self.ring_off), S.ip_ptr(self.ring_cnt), S.ip_ptr(self.ring_a), S.ip_ptr(self.ring_b),
            self.n_total, K, npts,
            S.dp_ptr(np.ascontiguousarray(u_qd4)), S.dp_ptr(np.ascontiguousarray(v_qd4)),
            c_ptr, S.dp_ptr(out), n_threads,
        )
        return out


class A15RingQDSurrogate(S.A15QDSurrogate):
    """Anti-cutoff disjoint-ball corner-jet + flat-top log-polar ring + bulk POU surrogate (ZERO P_cross/H_lock/M_map!)."""

    def __init__(self, lib: ctypes.CDLL, ring_lib: ctypes.CDLL, hom_bases: dict,
                 spec1: FaceRingSpec, spec2: FaceRingSpec,
                 nu_max: float = 7.65, k_herm: int = 7, n_threads: int = 16):
        super().__init__(lib, hom_bases, nu_max=nu_max, k_herm=k_herm, deg=20, n_threads=n_threads)
        self.ring_lib = ring_lib
        self.specs = [spec1, spec2]
        self.n1_free = spec1.n_total
        self.n2_free = spec2.n_total
        self.n_tot = self.n_jet + self.n1_free + self.n2_free
        self._ring_cache = {}

    def _prepare_jet_on_ctx(self, ctx, jet_qd4: np.ndarray, recompute_mask: int = 7, n_threads: int = 1):
        self.lib.a15_ctx_update_jet(ctx, S.dp_ptr(jet_qd4), self.n_jet, recompute_mask)
        f1_c, f2_c = [], []
        for ci in range(3):
            buf = np.empty((7, 4), dtype=np.float64)
            self.lib.a15_ctx_get_corner_info(ctx, 0, ci, S.dp_ptr(buf))
            f1_c.append(S.qd4_arr_to_mp_list(buf))
            self.lib.a15_ctx_get_corner_info(ctx, 1, ci, S.dp_ptr(buf))
            f2_c.append(S.qd4_arr_to_mp_list(buf))
        return {"f1_c": f1_c, "f2_c": f2_c, "c1_rhs": None, "M1_map": None, "c2_rhs": None, "M2_map": None}

    def reconstruct_poly_coeffs(self, state: dict, c1_free_qd4: np.ndarray, c2_free_qd4: np.ndarray):
        return (state["f1_c"], c1_free_qd4), (state["f2_c"], c2_free_qd4)

    def eval_single_corner_jet_t2d(self, ctx, face_id: int, c_idx: int,
                                   u_qd4: np.ndarray, v_qd4: np.ndarray,
                                   K: int = 2, n_threads: int = 16) -> np.ndarray:
        """Exact 64-digit Taylor2D(K) of single primary corner jet S_{f,c_idx}(u, v) (no other corners or mirrors)."""
        npts = u_qd4.shape[0]
        lenK = S.t2d_len(K)
        if npts == 0:
            return np.empty((0, lenK, 4), dtype=np.float64)
        uq = np.ascontiguousarray(u_qd4)
        vq = np.ascontiguousarray(v_qd4)
        out_all = np.empty((npts, lenK, 4), dtype=np.float64)
        out_exc = np.empty((npts, lenK, 4), dtype=np.float64)
        out_sc = np.empty((npts, lenK, 4), dtype=np.float64)
        self.lib.a15_eval_corners_batch(ctx, face_id, K, -1, npts,
                                        S.dp_ptr(uq), S.dp_ptr(vq), S.dp_ptr(out_all), n_threads)
        self.lib.a15_eval_corners_batch(ctx, face_id, K, c_idx, npts,
                                        S.dp_ptr(uq), S.dp_ptr(vq), S.dp_ptr(out_exc), n_threads)
        self.ring_lib.ring_sub_t2d_batch(npts * lenK, S.dp_ptr(out_all), S.dp_ptr(out_exc), S.dp_ptr(out_sc))
        return out_sc

    def _eval_ring_cached(self, face_id: int, cinfo, K: int, uq: np.ndarray, vq: np.ndarray,
                          c_lin: np.ndarray, n_threads: int) -> np.ndarray:
        """Bit-for-bit verified cache for spec.eval_batch (avoids 21 redundant ring evals during jetFD!)."""
        c_key = tuple((cinfo[c][0], cinfo[c][1]) for c in range(3))
        slot = (face_id, K, uq.shape[0], c_key)
        ent = self._ring_cache.get(slot)
        if (ent is not None
                and np.array_equal(ent[0], uq) and np.array_equal(ent[1], vq)
                and np.array_equal(ent[2], c_lin)):
            return ent[3].copy()
        val = self.specs[face_id].eval_batch(self.ring_lib, cinfo, K, uq, vq, c_lin, n_threads)
        if uq.shape[0] >= 500:
            if len(self._ring_cache) > 12:
                self._ring_cache.clear()
            self._ring_cache[slot] = (uq.copy(), vq.copy(), c_lin.copy(), val.copy())
        return val

    def eval_h_t2d(self, ctx, face_id: int, c_pack, u_qd4: np.ndarray, v_qd4: np.ndarray,
                   K: int = 2, n_threads: int = 16) -> np.ndarray:
        """h_f = [S_all - sum_c phi_{c,jet} * S_{other,c}] + chi_bulk * P_bulk + sum_{c,k} phi_{c,k} * w_{c,k}."""
        cinfo, c_lin = c_pack
        spec = self.specs[face_id]
        npts = u_qd4.shape[0]
        lenK = S.t2d_len(K)
        uq = np.ascontiguousarray(u_qd4)
        vq = np.ascontiguousarray(v_qd4)

        # 1) Full corner sum S_{f,all} everywhere
        out_j = np.empty((npts, lenK, 4), dtype=np.float64)
        self.lib.a15_eval_corners_batch(ctx, face_id, K, -1, npts,
                                        S.dp_ptr(uq), S.dp_ptr(vq), S.dp_ptr(out_j), n_threads)

        # 2) Anti-cutoff subtraction: inside disjoint ball r_c < R_out, subtract phi_{c,jet}(xi_c) * S_{f,other,c}
        xiM = spec.xi0 + spec.n_rings * spec.dxi
        bulk_a = xiM - 2.0 * spec.delta
        uf, vf = uq[:, 0], vq[:, 0]
        for c in range(3):
            uc_f, vc_f = float(cinfo[c][0]), float(cinfo[c][1])
            rc = np.hypot(uf - uc_f, vf - vc_f)
            idx = np.nonzero(rc < spec.r_out)[0]
            if idx.size == 0:
                continue
            u_sub = np.ascontiguousarray(uq[idx])
            v_sub = np.ascontiguousarray(vq[idx])
            s_other = np.empty((int(idx.size), lenK, 4), dtype=np.float64)
            self.lib.a15_eval_corners_batch(ctx, face_id, K, c, int(idx.size),
                                            S.dp_ptr(u_sub), S.dp_ptr(v_sub), S.dp_ptr(s_other), n_threads)
            s_cut = np.empty_like(s_other)
            uc_q = np.array(S.mp_to_qd4(cinfo[c][0]), dtype=np.float64)
            vc_q = np.array(S.mp_to_qd4(cinfo[c][1]), dtype=np.float64)
            self.ring_lib.ring_mul_jet_cutoff_batch(
                bulk_a, xiM, spec.delta, S.dp_ptr(uc_q), S.dp_ptr(vc_q),
                K, int(idx.size), S.dp_ptr(u_sub), S.dp_ptr(v_sub),
                S.dp_ptr(s_other), S.dp_ptr(s_cut), n_threads,
            )
            cur_sub = np.ascontiguousarray(out_j[idx])
            diff_sub = np.empty_like(cur_sub)
            self.ring_lib.ring_sub_t2d_batch(int(idx.size) * lenK, S.dp_ptr(cur_sub), S.dp_ptr(s_cut), S.dp_ptr(diff_sub))
            out_j[idx] = diff_sub

        # 3) Add flat-top rings + bulk contribution
        out_r = self._eval_ring_cached(face_id, cinfo, K, uq, vq, c_lin, n_threads)
        res = np.empty_like(out_j)
        self.lib.a15_qd_add_arr(npts * lenK, S.dp_ptr(out_j), S.dp_ptr(out_r), S.dp_ptr(res))
        return res

    def _project_cheb_basis(self, face_id: int, state: dict, u_l: list[mp.mpf], v_l: list[mp.mpf],
                            K: int = 2, n_threads: int = 16) -> np.ndarray:
        uq, vq = S.mp_list_to_qd4_arr(u_l), S.mp_list_to_qd4_arr(v_l)
        cinfo = state["f1_c"] if face_id == 0 else state["f2_c"]
        B = self.specs[face_id].eval_batch(self.ring_lib, cinfo, K, uq, vq, None, n_threads)
        out = np.ascontiguousarray(np.transpose(B, (1, 0, 2, 3)))
        if K >= 2:
            out[3] *= 2.0
            out[5] *= 2.0
        return out


def selftest_ring_t2d(ans: A15RingQDSurrogate, jet0: np.ndarray):
    """Verify 64-digit Taylor2D(4) of BOTH the ring/bulk POU basis AND the compactly supported jet cutoff phi_{c,jet}*S_{f,c}."""
    ans.prepare_jet(jet0, recompute_mask=7)
    st = S._state_of(ans)
    rng = np.random.default_rng(42)
    eps = mp.mpf("1e-12")
    max_err = 0.0
    for face_id in (0, 1):
        spec = ans.specs[face_id]
        cinfo = st["f1_c"] if face_id == 0 else st["f2_c"]
        coeffs = np.zeros((spec.n_total, 4), dtype=np.float64)
        coeffs[:, 0] = rng.standard_normal(spec.n_total) * 1e-2
        c_pack = (cinfo, coeffs)
        pts = []
        for c in range(3):
            uc, vc = float(cinfo[c][0]), float(cinfo[c][1])
            th_t = 0.35 if (c == 0 and face_id == 0) else (math.pi - 0.35 if c == 0 else spec.tmid[c] + 0.2)
            # Explicitly test pure-cap, inner ramp, flat-top, outer jet+bulk ramp, pure-bulk!
            for r_test in (0.5 * spec.r_core,
                           math.exp(0.5 * (spec.knots_xi[0] + spec.knots_xi[1])),
                           math.exp(0.5 * (spec.knots_xi[-2] + spec.knots_xi[-1]))):
                pts.append((mp.mpf(uc) + mp.mpf(r_test * math.cos(th_t)), mp.mpf(vc) + mp.mpf(r_test * math.sin(th_t))))
        pts.append((mp.mpf(spec.u_mid), mp.mpf(0.18)))
        for u0, v0 in pts:
            val_t4 = ans.eval_h_t2d(ans.ctx, face_id, c_pack, S.mp_list_to_qd4_arr([u0]), S.mp_list_to_qd4_arr([v0]), 4, 1)[0]
            us = [u0 + k * eps for k in (-2, -1, 0, 1, 2)]
            fvals = ans.eval_h_t2d(ans.ctx, face_id, c_pack, S.mp_list_to_qd4_arr(us), S.mp_list_to_qd4_arr([v0] * 5), 0, 1)[:, 0]
            fv = [S.qd4_to_mp(fvals[k]) for k in range(5)]
            d1_fd = (fv[0] - 8 * fv[1] + 8 * fv[3] - fv[4]) / (12 * eps)
            d2_fd = (-fv[0] + 16 * fv[1] - 30 * fv[2] + 16 * fv[3] - fv[4]) / (12 * eps ** 2)
            d3_fd = (-fv[0] + 2 * fv[1] - 2 * fv[3] + fv[4]) / (2 * eps ** 3)
            d4_fd = (fv[0] - 4 * fv[1] + 6 * fv[2] - 4 * fv[3] + fv[4]) / (eps ** 4)
            for fd, ad, tol in ((d1_fd, S.qd4_to_mp(val_t4[1]), 1e-18),
                                (d2_fd, 2 * S.qd4_to_mp(val_t4[3]), 1e-15),
                                (d3_fd, 6 * S.qd4_to_mp(val_t4[6]), 1e-10),
                                (d4_fd, 24 * S.qd4_to_mp(val_t4[10]), 1e-7)):
                rel = float(abs(fd - ad) / max(abs(ad), mp.mpf("1e-30")))
                max_err = max(max_err, rel)
                assert rel < tol, f"T2D mismatch face={face_id} rel={rel:.2e}"
    print(f"  [selftest] full h_f (anti-cutoff S_all - phi_jet*S_other + flat-top rings + bulk) Taylor2D(4) verified (max rel err: {max_err:.2e})", flush=True)


def boundary_theta_bracket(ans0, c1_0, c2_0, jet0, face_id: int, c_idx: int):
    ak, bk, si = S.qd4_to_mp(jet0[0]), S.qd4_to_mp(jet0[1]), S.qd4_to_mp(jet0[2])
    cinfo = ans0.f1_cinfo if face_id == 0 else ans0.f2_cinfo
    uc, vc = float(cinfo[c_idx][0]), float(cinfo[c_idx][1])
    ts_f = np.concatenate([np.geomspace(1e-6, 0.45, 90), np.linspace(0.46, 0.65, 20)])
    ts_mp = [mp.mpf(float(t)) for t in ts_f]

    def sample_curve(tag):
        if tag == "F1_v0":
            return [(uc + float(t), 0.0) for t in ts_f]
        elif tag == "F1_e48a":
            X, u1b, v1b, u1a, v1a, *_ = ans0.solve_edge_e48_mp(ans0.ctx, c1_0, ts_mp, ak, bk, si, 16)
            return [(float(u), float(v)) for u, v in zip(u1a, v1a)]
        elif tag == "F1_e48a_rev":
            X, u1b, v1b, u1a, v1a, *_ = ans0.solve_edge_e48_mp(ans0.ctx, c1_0, [1 - t for t in ts_mp], ak, bk, si, 16)
            return [(float(u), float(v)) for u, v in zip(u1a, v1a)]
        elif tag == "F1_e48b":
            X, u1b, v1b, u1a, v1a, *_ = ans0.solve_edge_e48_mp(ans0.ctx, c1_0, ts_mp, ak, bk, si, 16)
            return [(float(u), float(v)) for u, v in zip(u1b, v1b)]
        elif tag == "F1_e48b_rev":
            X, u1b, v1b, u1a, v1a, *_ = ans0.solve_edge_e48_mp(ans0.ctx, c1_0, [1 - t for t in ts_mp], ak, bk, si, 16)
            return [(float(u), float(v)) for u, v in zip(u1b, v1b)]
        elif tag == "F1_e12_top":
            u12, *_, X12 = ans0.solve_edge_e12_mp(ans0.ctx, c1_0, ak, [bk * (1 - t) for t in ts_mp], 16)
            return [(float(S.proj_F1_mp(x)[0]), float(S.proj_F1_mp(x)[1])) for x in X12]
        elif tag == "F2_v0":
            return [(uc - float(t), 0.0) for t in ts_f]
        elif tag == "F2_e24_start":
            u24, v24, *_ = ans0.solve_edge_e24_mp(ans0.ctx, c2_0, ts_mp, ak, bk, 16)
            return [(float(u), float(v)) for u, v in zip(u24, v24)]
        elif tag == "F2_e24_end":
            u24, v24, *_ = ans0.solve_edge_e24_mp(ans0.ctx, c2_0, [1 - t for t in ts_mp], ak, bk, 16)
            return [(float(u), float(v)) for u, v in zip(u24, v24)]
        elif tag == "F2_e48_start":
            X, *_ = ans0.solve_edge_e48_mp(ans0.ctx, c1_0, ts_mp, ak, bk, si, 16)
            return [(float(S.proj_F2_mp(x)[0]), float(S.proj_F2_mp(x)[1])) for x in X]
        elif tag == "F2_e48_end":
            X, *_ = ans0.solve_edge_e48_mp(ans0.ctx, c1_0, [1 - t for t in ts_mp], ak, bk, si, 16)
            return [(float(S.proj_F2_mp(x)[0]), float(S.proj_F2_mp(x)[1])) for x in X]
        elif tag == "F2_e8_top":
            _, v22, _ = S.proj_F2_mp([si, si, si])
            return [(0.0, float(v22 * (1 - t))) for t in ts_f]
        raise ValueError(tag)

    incident = {
        (0, 0): ("F1_v0", "F1_e48a"),
        (0, 1): ("F1_e48a_rev", "F1_e48b_rev"),
        (0, 2): ("F1_e48b", "F1_e12_top"),
        (1, 0): ("F2_v0", "F2_e24_start"),
        (1, 1): ("F2_e24_end", "F2_e48_start"),
        (1, 2): ("F2_e48_end", "F2_e8_top"),
    }[(face_id, c_idx)]

    curves = []
    for tag in incident:
        pts = sample_curve(tag)
        rs = np.array([math.hypot(u - uc, v - vc) for u, v in pts])
        ths = np.unwrap(np.array([math.atan2(v - vc, u - uc) for u, v in pts]))
        assert rs[0] < 1e-4, f"Edge {tag} start r0={rs[0]:.3e}"
        order = np.argsort(rs)
        curves.append((rs[order], ths[order]))
    rA, thA = curves[0]
    rB, thB = curves[1]
    thB = thB - 2 * math.pi * round((thB[0] - thA[0]) / (2 * math.pi))
    if thB[0] < thA[0]:
        rA, thA, rB, thB = rB, thB, rA, thA

    def eval_bounds(r_val: float) -> tuple[float, float]:
        return float(np.interp(r_val, rA, thA)), float(np.interp(r_val, rB, thB))

    return uc, vc, eval_bounds


def build_composite_edge_grid(knots_r: list[float], edge_len: float, n_pan: int, two_sided: bool,
                              n_bulk_pan: int = 50):
    """Composite GL edge panels aligned to all C^{4,1} knots_r, using n_bulk_pan (>= p_bulk + 12) nodes
    on wide bulk panels (h > 0.20) so high-degree P_bulk is ALWAYS strictly overdetermined along every edge!"""
    fracs = sorted(set(r / edge_len for r in knots_r if 0.0 < r / edge_len < (0.46 if two_sided else 0.88)))
    if two_sided:
        knots = [0.0] + fracs + [1.0 - f for f in reversed(fracs)] + [1.0]
    else:
        knots = [0.0] + [1.0 - f for f in reversed(fracs)] + [1.0]
    clean = [knots[0]]
    for x in knots[1:]:
        if x - clean[-1] > 1e-9:
            clean.append(x)
    clean[-1] = 1.0
    gl_cache = {}
    def get_gl(n):
        if n not in gl_cache:
            tau, w = S.leggauss_mp(n)
            gl_cache[n] = (tau, w, S.gl_diff_matrix_mp(tau))
        return gl_cache[n]
    pan_ns = [n_bulk_pan if (clean[pi + 1] - clean[pi]) > 0.20 else n_pan for pi in range(len(clean) - 1)]
    n_tot = sum(pan_ns)
    t_all, w_all, panels = [], [], []
    D_full = [[mp.mpf(0)] * n_tot for _ in range(n_tot)]
    off = 0
    for pi in range(len(clean) - 1):
        np_k = pan_ns[pi]
        tau_p, w_p, D_p = get_gl(np_k)
        a, b = mp.mpf(clean[pi]), mp.mpf(clean[pi + 1])
        h = b - a
        for i in range(np_k):
            t_all.append(a + h * tau_p[i])
            w_all.append(h * w_p[i])
            for j in range(np_k):
                D_full[off + i][off + j] = D_p[i][j] / h
        panels.append((float(a), float(b), off, np_k))
        off += np_k
    return t_all, w_all, D_full, panels


def build_collocation_grids(ans0, c1_0, c2_0, jet0, spec1: FaceRingSpec, spec2: FaceRingSpec,
                            n_xi_sub: int, n_th_pad: int, n_bulk_col: int, n_ov_xi: int = 7):
    """Place GL collocation nodes inside pure-jet cap + EVERY flat-top and ramp sub-interval + bulk,
    PLUS explicit overlap-matching points on EVERY ring-ring and outer ring-bulk overlap ramp!"""
    ak, bk, si = S.qd4_to_mp(jet0[0]), S.qd4_to_mp(jet0[1]), S.qd4_to_mp(jet0[2])
    tau_xi, w_xi = S.leggauss_mp(n_xi_sub)
    tau_ov, w_ov = S.leggauss_mp(n_ov_xi)
    tau_cap, w_cap = S.leggauss_mp(3)
    # Chebyshev-clustered bulk nodes (just like deg=40!) so slanted edges e48a & e24 have dense boundary anchoring!
    tau_b = [(mp.mpf(1) - mp.cos((k + mp.mpf("0.5")) * mp.pi / n_bulk_col)) / 2 for k in range(n_bulk_col)]
    gl_cache = {}
    def get_gl(n):
        if n not in gl_cache:
            gl_cache[n] = S.leggauss_mp(n)
        return gl_cache[n]

    U1b, V1b, J1b, U2b, V2b, J2b, *_ = ans0.build_domain_points_mp(
        ans0.ctx, c1_0, c2_0, ak, bk, si, tau_b, cluster=False, n_threads=16)

    out_faces = []
    ov_specs = []
    for face_id, (spec, Ub, Vb, Jb, cinfo) in enumerate([
            (spec1, U1b, V1b, J1b, ans0.f1_cinfo),
            (spec2, U2b, V2b, J2b, ans0.f2_cinfo)]):
        u_pts, v_pts, row_w = [], [], []
        ov_u, ov_v, ov_w, ov_meta = [], [], [], []
        # Match Y2 dimensional units of PDE rows: Delta(S_5 * e) ~ (5.0 / (2*delta)^2) * r^{-2} * e
        # (avoids 10^8x overweighting overlap rows relative to bulk PDE rows!)
        s5_scale = 5.0 / ((2.0 * spec.delta) ** 2)
        for c in range(3):
            uc, vc, th_bnd = boundary_theta_bracket(ans0, c1_0, c2_0, jet0, face_id, c)
            # (a) Pure-jet cap collocation on [0.15*r_core, 0.95*r_core] (pins corner jet parameters directly!)
            tau_cth, w_cth = get_gl(8)
            r_a, r_b = 0.15 * spec.r_core, 0.95 * spec.r_core
            for i in range(len(tau_cap)):
                r = r_a + float(tau_cap[i]) * (r_b - r_a)
                t_lo, t_hi = th_bnd(r)
                t0, t1 = t_lo + 1e-3 * (t_hi - t_lo), t_hi - 1e-3 * (t_hi - t_lo)
                rho = min(r / R0, 1.0)
                for j in range(len(tau_cth)):
                    th = t0 + float(tau_cth[j]) * (t1 - t0)
                    dA = r * (r_b - r_a) * float(w_cap[i]) * (t1 - t0) * float(w_cth[j])
                    wt = (rho ** (1.0 - GAMMA)) * R0 * math.sqrt(dA)
                    u_pts.append(mp.mpf(uc) + mp.mpf(r * math.cos(th)))
                    v_pts.append(mp.mpf(vc) + mp.mpf(r * math.sin(th)))
                    row_w.append(wt)
            # (b) Ring flat-top (n_xi_sub-1) & ramp (n_xi_sub) sub-intervals
            for k in range(len(spec.knots_xi) - 1):
                xa, xb = spec.knots_xi[k], spec.knots_xi[k + 1]
                xmid = 0.5 * (xa + xb)
                rk_hi = min(spec.n_rings - 1, max(0, int((xmid - spec.xi0) / spec.dxi + 0.5)))
                pt_req = (spec.pth_mir_list[rk_hi] if c == 0 else spec.pth_off_list[rk_hi]) + n_th_pad
                tau_th, w_th = get_gl(pt_req)
                n_xi_k = n_xi_sub if (k % 2 == 0) else max(5, n_xi_sub - 2)
                tau_xik, w_xik = get_gl(n_xi_k)
                for i in range(n_xi_k):
                    xi = xa + float(tau_xik[i]) * (xb - xa)
                    r = math.exp(xi)
                    t_lo, t_hi = th_bnd(r)
                    span = t_hi - t_lo
                    t0, t1 = t_lo + 1e-3 * span, t_hi - 1e-3 * span
                    rho = min(r / R0, 1.0)
                    for j in range(pt_req):
                        th = t0 + float(tau_th[j]) * (t1 - t0)
                        u = mp.mpf(uc) + mp.mpf(r * math.cos(th))
                        v = mp.mpf(vc) + mp.mpf(r * math.sin(th))
                        dA = (r * r) * (xb - xa) * float(w_xik[i]) * (t1 - t0) * float(w_th[j])
                        wt = (rho ** (1.0 - GAMMA)) * R0 * math.sqrt(dA)
                        u_pts.append(u); v_pts.append(v); row_w.append(wt)
            # (c) Explicit linear overlap-matching points on EVERY overlap ramp (ring-ring + outer ring-bulk)!
            # Ring-to-ring ramps: k = 0 .. M-2, interval [x_{k+1} - d, x_{k+1} + d]
            for k in range(spec.n_rings - 1):
                xk1 = spec.xi0 + (k + 1) * spec.dxi
                xa, xb = xk1 - spec.delta, xk1 + spec.delta
                pt_req = (spec.pth_mir_list[k + 1] if c == 0 else spec.pth_off_list[k + 1]) + 2
                tau_th, w_th = get_gl(pt_req)
                for i in range(n_ov_xi):
                    xi = xa + float(tau_ov[i]) * (xb - xa)
                    r = math.exp(xi)
                    t_lo, t_hi = th_bnd(r)
                    t0, t1 = t_lo + 1e-3 * (t_hi - t_lo), t_hi - 1e-3 * (t_hi - t_lo)
                    rho = min(r / R0, 1.0)
                    for j in range(pt_req):
                        th = t0 + float(tau_th[j]) * (t1 - t0)
                        dA = (r * r) * (xb - xa) * float(w_ov[i]) * (t1 - t0) * float(w_th[j])
                        wt = s5_scale * (rho ** (-1.0 - GAMMA)) / R0 * math.sqrt(dA)
                        ov_u.append(mp.mpf(uc) + mp.mpf(r * math.cos(th)))
                        ov_v.append(mp.mpf(vc) + mp.mpf(r * math.sin(th)))
                        ov_w.append(wt)
                        ov_meta.append((c, k, k + 1, xa))
            # Outer ring-to-bulk ramp: interval [xi_M - 2*d, xi_M]
            xiM = spec.xi0 + spec.n_rings * spec.dxi
            xa, xb = xiM - 2.0 * spec.delta, xiM
            pt_req = (spec.pth_mir_list[-1] if c == 0 else spec.pth_off_list[-1]) + 2
            tau_th, w_th = get_gl(pt_req)
            for i in range(n_ov_xi):
                xi = xa + float(tau_ov[i]) * (xb - xa)
                r = math.exp(xi)
                t_lo, t_hi = th_bnd(r)
                t0, t1 = t_lo + 1e-3 * (t_hi - t_lo), t_hi - 1e-3 * (t_hi - t_lo)
                rho = min(r / R0, 1.0)
                for j in range(pt_req):
                    th = t0 + float(tau_th[j]) * (t1 - t0)
                    dA = (r * r) * (xb - xa) * float(w_ov[i]) * (t1 - t0) * float(w_th[j])
                    wt = s5_scale * (rho ** (-1.0 - GAMMA)) / R0 * math.sqrt(dA)
                    ov_u.append(mp.mpf(uc) + mp.mpf(r * math.cos(th)))
                    ov_v.append(mp.mpf(vc) + mp.mpf(r * math.sin(th)))
                    ov_w.append(wt)
                    ov_meta.append((c, spec.n_rings - 1, -1, xa))
        corners = [(float(cinfo[c][0]), float(cinfo[c][1])) for c in range(3)]
        bulk_idx = []
        for idx in range(len(Ub)):
            uf, vf = float(Ub[idx]), float(Vb[idx])
            rmin = min(math.hypot(uf - uc, vf - vc) for uc, vc in corners)
            if rmin >= spec.r_out:
                bulk_idx.append(idx)
        nb_keep = len(bulk_idx)
        # Uniform bulk weight (never down-weighting slanted boundary edges e48a/e24 by GL edge weights!)
        area_bulk_approx = 0.16 if face_id == 0 else 0.12
        wt_bulk_unif = R0 * math.sqrt(area_bulk_approx / max(nb_keep, 1))
        for idx in bulk_idx:
            u_pts.append(Ub[idx]); v_pts.append(Vb[idx]); row_w.append(wt_bulk_unif)
        print(f"  [colloc F{face_id+1}] cap+ring pts={len(u_pts)-nb_keep}, bulk pts={nb_keep}, "
              f"overlap-match rows={len(ov_u)}, total_int={len(u_pts)}", flush=True)
        out_faces.append((u_pts, v_pts, row_w))
        ov_specs.append({
            "u": ov_u, "v": ov_v, "w": ov_w, "meta": ov_meta,
            "u_qd4": S.mp_list_to_qd4_arr(ov_u), "v_qd4": S.mp_list_to_qd4_arr(ov_v),
        })
    return out_faces, ov_specs


def s5_mp(t: mp.mpf) -> mp.mpf:
    return (t ** 5) * (mp.mpf(126) + t * (mp.mpf(-420) + t * (mp.mpf(540) + t * (mp.mpf(-315) + mp.mpf(70) * t))))


def eval_overlap_rows_qd(ans: A15RingQDSurrogate, ctx, state: dict,
                         c1_lin: np.ndarray, c2_lin: np.ndarray,
                         ov_specs: list[dict], need_cjac: bool = False,
                         outer_only_sother: bool = False):
    """Exact 64-digit overlap-matching residuals (w_{c,k} - w_{c,k+1} on ring-ring;
    w_{c,M-1} - P_bulk - S_{other,c} on outer ramp) and optional exact 64-digit linear c-Jacobian!
    If outer_only_sother=True, returns ONLY the -S_{other,c} contribution (fast path for jetFD j >= 5!)."""
    r_ov: list[mp.mpf] = []
    n_ov_tot = len(ov_specs[0]["u"]) + len(ov_specs[1]["u"])
    n_c = ans.n1_free + ans.n2_free
    Jc_ov = np.zeros((n_c, n_ov_tot, 4), dtype=np.float64) if need_cjac else None
    row_cursor = 0
    for face_id, (ov, c_lin, c_col_off) in enumerate([
            (ov_specs[0], c1_lin, 0), (ov_specs[1], c2_lin, ans.n1_free)]):
        spec = ans.specs[face_id]
        cinfo = state["f1_c"] if face_id == 0 else state["f2_c"]
        npts = len(ov["u"])
        if npts == 0:
            continue
        # Pre-evaluate S_{f,other,c} for outer-ramp points per corner
        s_other_map = {}
        for c in range(3):
            idx_o = [i for i, m in enumerate(ov["meta"]) if m[0] == c and m[2] == -1]
            if idx_o:
                u_s = np.ascontiguousarray(ov["u_qd4"][idx_o])
                v_s = np.ascontiguousarray(ov["v_qd4"][idx_o])
                out_o = np.empty((len(idx_o), 1, 4), dtype=np.float64)
                ans.lib.a15_eval_corners_batch(ctx, face_id, 0, c, len(idx_o),
                                               S.dp_ptr(u_s), S.dp_ptr(v_s), S.dp_ptr(out_o), 16)
                for j_pos, i_pt in enumerate(idx_o):
                    s_other_map[i_pt] = S.qd4_to_mp(out_o[j_pos, 0])
        if outer_only_sother:
            for i in range(npts):
                r_ov.append(-s_other_map[i] if ov["meta"][i][2] == -1 else mp.mpf(0))
            continue
        inv_2d = mp.mpf(1) / mp.mpf(2.0 * spec.delta)
        # Basis matrix B at K=0: shape [npts, 1, n_total, 4]
        B = spec.eval_batch(ans.ring_lib, cinfo, 0, ov["u_qd4"], ov["v_qd4"], None, 16)[:, 0]
        c_mp = [S.qd4_to_mp(c_lin[j]) for j in range(spec.n_total)]
        for i in range(npts):
            c, k_lo, k_hi, xa = ov["meta"][i]
            dx = ov["u"][i] - cinfo[c][0]
            dy = ov["v"][i] - cinfo[c][1]
            xi = mp.log(mp.sqrt(dx * dx + dy * dy))
            t = (xi - mp.mpf(xa)) * inv_2d
            s5_v = s5_mp(t)
            phi_lo = mp.mpf(1) - s5_v
            phi_hi = s5_v
            inv_lo = mp.mpf(1) / phi_lo
            inv_hi = mp.mpf(1) / phi_hi

            rk_lo = c * spec.n_rings + k_lo
            off_lo = spec.n_bulk + int(spec.ring_off[rk_lo])
            cnt_lo = int(spec.ring_cnt[rk_lo])
            val_lo = mp.mpf(0)
            for j in range(off_lo, off_lo + cnt_lo):
                bj = S.qd4_to_mp(B[i, j]) * inv_lo
                val_lo += bj * c_mp[j]
                if need_cjac:
                    Jc_ov[c_col_off + j, row_cursor] = S.mp_to_qd4(bj)

            val_hi = mp.mpf(0)
            if k_hi >= 0:
                rk_hi = c * spec.n_rings + k_hi
                off_hi = spec.n_bulk + int(spec.ring_off[rk_hi])
                cnt_hi = int(spec.ring_cnt[rk_hi])
                for j in range(off_hi, off_hi + cnt_hi):
                    bj = S.qd4_to_mp(B[i, j]) * inv_hi
                    val_hi += bj * c_mp[j]
                    if need_cjac:
                        Jc_ov[c_col_off + j, row_cursor] = S.mp_to_qd4(-bj)
                r_ov.append(val_lo - val_hi)
            else:
                for j in range(spec.n_bulk):
                    bj = S.qd4_to_mp(B[i, j]) * inv_hi
                    val_hi += bj * c_mp[j]
                    if need_cjac:
                        Jc_ov[c_col_off + j, row_cursor] = S.mp_to_qd4(-bj)
                r_ov.append(val_lo - val_hi - s_other_map[i])
            row_cursor += 1
    return r_ov, Jc_ov


def l2_warmstart_from_deg40(ans: A15RingQDSurrogate, ans0, c1_0, c2_0, jet0,
                            u1_int, v1_int, u2_int, v2_int) -> tuple[np.ndarray, np.ndarray]:
    """Exact patch-by-patch POU L^2 fit of P_bulk ~= h_40 - S_all and w_{c,k} ~= h_40 - S_{f,c}!
    Because h_f = S_{f,c} + (1 - S_5)*w_{c,M-1} + S_5*(P_bulk + S_{f,other,c}) on the outer ramp,
    BOTH targets are super-smooth O(r^{7.9328}) (1e-14 bulk fit!) with ZERO P_cross and ZERO S_5 kink!"""
    t0 = time.time()
    ans.prepare_jet(jet0, recompute_mask=7)
    st = S._state_of(ans)
    out_c = []
    for face_id, (u_l, v_l, c0_full) in enumerate([(u1_int, v1_int, c1_0), (u2_int, v2_int, c2_0)]):
        spec = ans.specs[face_id]
        uq, vq = S.mp_list_to_qd4_arr(u_l), S.mp_list_to_qd4_arr(v_l)
        h40_q = ans0.eval_h_t2d(ans0.ctx, face_id, c0_full, uq, vq, K=0, n_threads=16)[:, 0]
        s_all_q = np.empty((len(u_l), 1, 4), dtype=np.float64)
        ans.lib.a15_eval_corners_batch(ans.ctx, face_id, 0, -1, len(u_l),
                                       S.dp_ptr(uq), S.dp_ptr(vq), S.dp_ptr(s_all_q), 16)
        p40_f = np.array([float(S.qd4_to_mp(h40_q[i]) - S.qd4_to_mp(s_all_q[i, 0]))
                          for i in range(len(u_l))], dtype=np.float64)
        B = ans._project_cheb_basis(face_id, st, u_l, v_l, K=0, n_threads=16)[0, :, :, 0]
        cinfo = st["f1_c"] if face_id == 0 else st["f2_c"]
        corners = [(float(cinfo[c][0]), float(cinfo[c][1])) for c in range(3)]
        uf, vf = P.fl(u_l), P.fl(v_l)
        r_by_c = [np.hypot(uf - uc, vf - vc) for uc, vc in corners]
        rmin = np.min(np.stack(r_by_c, axis=1), axis=1)
        coef = np.zeros(spec.n_total, dtype=np.float64)

        xiM = spec.xi0 + spec.n_rings * spec.dxi
        bulk_a = xiM - 2.0 * spec.delta
        def s5_np(x):
            t = np.clip(x, 0.0, 1.0)
            return (t ** 5) * (126.0 - 420.0 * t + 540.0 * (t ** 2) - 315.0 * (t ** 3) + 70.0 * (t ** 4))

        # 1) Fit BULK P_bulk(u, v) ~= h_40(u, v) - S_{f,all}(u, v) on chi_bulk > 1e-3 (super-smooth O(r^{7.93})!)
        chi_b = np.ones(len(u_l), dtype=np.float64)
        for rc in r_by_c:
            xi_c = np.log(np.maximum(rc, 1e-300))
            chi_b *= s5_np((xi_c - bulk_a) / (2.0 * spec.delta))
        mb = chi_b > 1e-3
        Bb = B[mb, :spec.n_bulk] / chi_b[mb, None]
        cb_n = np.linalg.norm(Bb, axis=0)
        cb_n = np.where(cb_n > 1e-30, cb_n, 1.0)
        c_b_eq, *_ = np.linalg.lstsq(Bb / cb_n, p40_f[mb], rcond=1e-15)
        coef[:spec.n_bulk] = c_b_eq / cb_n
        rel_b = float(np.linalg.norm(Bb @ coef[:spec.n_bulk] - p40_f[mb]) / max(np.linalg.norm(p40_f[mb]), 1e-30))

        # 2) Fit EACH RING (c, k) to the smooth single-corner remainder h_40 - S_{f,c} (exact 64-digit subtraction!)
        worst_ring_rel = 0.0
        for c in range(3):
            idx_c = np.nonzero(r_by_c[c] < spec.r_out)[0]
            s_c_q = ans.eval_single_corner_jet_t2d(ans.ctx, face_id, c, uq[idx_c], vq[idx_c], K=0, n_threads=16)[:, 0]
            rem_c = np.zeros(len(u_l), dtype=np.float64)
            for j_pos, i_pt in enumerate(idx_c):
                rem_c[i_pt] = float(S.qd4_to_mp(h40_q[i_pt]) - S.qd4_to_mp(s_c_q[j_pos]))
            xi_c = np.log(np.maximum(r_by_c[c], 1e-300))
            for k in range(spec.n_rings):
                rk = c * spec.n_rings + k
                off = spec.n_bulk + spec.ring_off[rk]
                cnt = spec.ring_cnt[rk]
                xk = spec.xi0 + k * spec.dxi
                xk1 = spec.xi0 + (k + 1) * spec.dxi
                d = spec.delta
                alo = xk if k == 0 else xk - d
                ahi = (xk + 2.0 * d) if k == 0 else (xk + d)
                blo = (xk1 - 2.0 * d) if k == spec.n_rings - 1 else (xk1 - d)
                bhi = xk1 if k == spec.n_rings - 1 else (xk1 + d)
                phi = np.where(xi_c <= alo, 0.0,
                      np.where(xi_c < ahi, s5_np((xi_c - alo) / (2.0 * d)),
                      np.where(xi_c <= blo, 1.0,
                      np.where(xi_c < bhi, 1.0 - s5_np((xi_c - blo) / (2.0 * d)), 0.0))))
                xi_mid = 0.5 * (alo + bhi)
                r_mid = math.exp(xi_mid)
                scale_r = ((r_by_c[c] / r_mid) ** spec.r_pow) * (r_mid ** spec.gamma_scale)
                W = phi * scale_r
                mr = phi > 1e-3
                Br = B[mr, off:off + cnt] / W[mr, None]
                tr = rem_c[mr] / scale_r[mr]
                cr_n = np.linalg.norm(Br, axis=0)
                cr_n = np.where(cr_n > 1e-30, cr_n, 1.0)
                c_r_eq, *_ = np.linalg.lstsq(Br / cr_n, tr, rcond=1e-14)
                coef[off:off + cnt] = c_r_eq / cr_n
                rel_r = float(np.linalg.norm(Br @ coef[off:off + cnt] - tr) / max(np.linalg.norm(tr), 1e-30))
                worst_ring_rel = max(worst_ring_rel, rel_r)

        cq = np.zeros((len(coef), 4), dtype=np.float64)
        cq[:, 0] = coef
        h_ring_q = ans.eval_h_t2d(ans.ctx, face_id, (cinfo, cq), uq, vq, K=0, n_threads=16)[:, 0]
        m_all = rmin >= math.exp(spec.xi0 + 2.0 * spec.delta)
        max_abs_err = float(max(abs(S.qd4_to_mp(h_ring_q[i]) - S.qd4_to_mp(h40_q[i]))
                                for i in np.nonzero(m_all)[0]))
        print(f"  [POU patch warmstart F{face_id+1}] bulk_rel={rel_b:.2e}, worst_ring_rel={worst_ring_rel:.2e}, "
              f"global_max_abs_err={max_abs_err:.2e}, max|c|={float(np.max(np.abs(coef))):.2e}", flush=True)
        out_c.append(cq)
    print(f"  [POU patch warmstart] done in {time.time() - t0:.1f}s", flush=True)
    return out_c[0], out_c[1]


def audit_ring_surrogate(ans_ring: A15RingQDSurrogate, ans0, c1_0, c2_0, jet0,
                         jet, c1_lin, c2_lin, n_xi_q: int = 14, n_th_q: int = 20,
                         n_bulk_q: int = 48, n_ep_q: int = 14) -> dict:
    """Independent high-accuracy composite-panel quadrature (aligned to ALL C^{4,1} knots!) of Y0^(3), Y0^(4), cap."""
    t0 = time.time()
    ans_ring.prepare_jet(jet, recompute_mask=7)
    st = S._state_of(ans_ring)
    c_packs = ans_ring.reconstruct_poly_coeffs(st, c1_lin, c2_lin)
    ak, bk, si, dp = (S.qd4_to_mp(jet[0]), S.qd4_to_mp(jet[1]), S.qd4_to_mp(jet[2]), S.qd4_to_mp(jet[5]))
    dp_arr = [np.array(S.mp_to_qd4(dp), dtype=np.float64), np.zeros(4, dtype=np.float64)]

    tau_xi, w_xi = S.leggauss_mp(n_xi_q)
    tau_th, w_th = S.leggauss_mp(n_th_q)
    tau_cap, w_cap = S.leggauss_mp(20)
    tau_b, w_b = S.leggauss_mp(n_bulk_q)
    U1b, V1b, J1b, U2b, V2b, J2b, *_ = ans0.build_domain_points_mp(
        ans0.ctx, c1_0, c2_0, ak, bk, si, tau_b, cluster=False, n_threads=16)

    def eval_int_chunk(face_id, u_l, v_l, dA_flat, r_flat):
        if not u_l:
            return 0.0, 0.0, 0.0
        npts = len(u_l)
        uq, vq = S.mp_list_to_qd4_arr(u_l), S.mp_list_to_qd4_arr(v_l)
        h_t4 = ans_ring.eval_h_t2d(ans_ring.ctx, face_id, c_packs[face_id], uq, vq, K=4, n_threads=16)
        pde = np.empty((npts, 6, 4), dtype=np.float64)
        ans_ring.lib.a15_eval_pde_t2d2_from_h_t2d4(npts, S.dp_ptr(h_t4), S.dp_ptr(dp_arr[face_id]), S.dp_ptr(pde))
        hu, hv = h_t4[:, 1, 0], h_t4[:, 2, 0]
        dA_surf = np.array(dA_flat) * np.sqrt(1.0 + hu * hu + hv * hv)
        r_a = np.array(r_flat)
        rho = np.minimum(r_a / R0, 1.0)
        wy = np.stack([np.sqrt(rho ** (2 * j + 2 - 2 * GAMMA) * R0 ** (2 * j + 2) * dA_surf) for j in range(3)])
        res_s = (pde[:, :, 0] * FAC15[:6]) * wy[ORD15[:6]].T
        return float(np.sum(res_s[:, :3] ** 2)), float(np.sum(res_s ** 2)), float(np.max(np.abs(pde[:, 0, 0])))

    int_rep = {}
    tot_y3_sq = tot_y4_sq = cap_y3_sq = cap_y4_sq = ring_y4_sq = bulk_y4_sq = 0.0
    max_pde_linf = 0.0

    for face_id, (spec, Ub, Vb, Jb, cinfo) in enumerate([
            (ans_ring.specs[0], U1b, V1b, J1b, st["f1_c"]),
            (ans_ring.specs[1], U2b, V2b, J2b, st["f2_c"])]):
        f_cap3 = f_cap4 = f_ring3 = f_ring4 = 0.0
        n_sub = len(spec.knots_xi) - 1
        per_sub_y4 = [0.0] * n_sub
        for c in range(3):
            uc, vc, th_bnd = boundary_theta_bracket(ans0, c1_0, c2_0, jet0, face_id, c)
            # (a) Pure-jet cap r in (0, r_core]
            u_c, v_c, dA_c, r_c = [], [], [], []
            for i in range(len(tau_cap)):
                t = float(tau_cap[i])
                r = spec.r_core * (t * t)
                dr_dt = 2.0 * spec.r_core * t
                t_lo, t_hi = th_bnd(r)
                for j in range(n_th_q):
                    th = t_lo + float(tau_th[j]) * (t_hi - t_lo)
                    u_c.append(mp.mpf(uc) + mp.mpf(r * math.cos(th)))
                    v_c.append(mp.mpf(vc) + mp.mpf(r * math.sin(th)))
                    dA_c.append(r * dr_dt * float(w_cap[i]) * (t_hi - t_lo) * float(w_th[j]))
                    r_c.append(r)
            c3, c4, cl = eval_int_chunk(face_id, u_c, v_c, dA_c, r_c)
            f_cap3 += c3; f_cap4 += c4; max_pde_linf = max(max_pde_linf, cl)

            # (b) Analytic sub-intervals [knots_xi[k], knots_xi[k+1]]
            for k in range(n_sub):
                xa, xb = spec.knots_xi[k], spec.knots_xi[k + 1]
                u_r, v_r, dA_r, r_r = [], [], [], []
                for i in range(n_xi_q):
                    xi = xa + float(tau_xi[i]) * (xb - xa)
                    r = math.exp(xi)
                    t_lo, t_hi = th_bnd(r)
                    for j in range(n_th_q):
                        th = t_lo + float(tau_th[j]) * (t_hi - t_lo)
                        u_r.append(mp.mpf(uc) + mp.mpf(r * math.cos(th)))
                        v_r.append(mp.mpf(vc) + mp.mpf(r * math.sin(th)))
                        dA_r.append((r * r) * (xb - xa) * float(w_xi[i]) * (t_hi - t_lo) * float(w_th[j]))
                        r_r.append(r)
                r3, r4, rl = eval_int_chunk(face_id, u_r, v_r, dA_r, r_r)
                f_ring3 += r3; f_ring4 += r4; per_sub_y4[k] += r4; max_pde_linf = max(max_pde_linf, rl)

        corners = [(float(cinfo[c][0]), float(cinfo[c][1])) for c in range(3)]
        u_bk, v_bk, dA_bk, r_bk = [], [], [], []
        for idx in range(len(Ub)):
            i, j = divmod(idx, n_bulk_q)
            uf, vf = float(Ub[idx]), float(Vb[idx])
            rmin = min(math.hypot(uf - uc, vf - vc) for uc, vc in corners)
            if rmin >= spec.r_out:
                u_bk.append(Ub[idx]); v_bk.append(Vb[idx])
                dA_bk.append(float(w_b[i] * w_b[j] * Jb[idx])); r_bk.append(rmin)
        b3, b4, bl = eval_int_chunk(face_id, u_bk, v_bk, dA_bk, r_bk)
        max_pde_linf = max(max_pde_linf, bl)

        int_rep[f"F{face_id+1}"] = {
            "cap_Y3": math.sqrt(f_cap3), "cap_Y4": math.sqrt(f_cap4),
            "rings_Y3": math.sqrt(f_ring3), "rings_Y4": math.sqrt(f_ring4),
            "bulk_Y3": math.sqrt(b3), "bulk_Y4": math.sqrt(b4),
            "per_subinterval_Y4": [math.sqrt(x) for x in per_sub_y4],
            "total_Y3": math.sqrt(f_cap3 + f_ring3 + b3),
            "total_Y4": math.sqrt(f_cap4 + f_ring4 + b4),
        }
        tot_y3_sq += f_cap3 + f_ring3 + b3
        tot_y4_sq += f_cap4 + f_ring4 + b4
        cap_y3_sq += f_cap3; cap_y4_sq += f_cap4
        ring_y4_sq += f_ring4; bulk_y4_sq += b4

    # 2) Composite-panel edge trace norms aligned to ALL C^{4,1} knots_r!
    def eval_edge_channel_panels(kb, g_vals, u_vals, v_vals, cinfo, w_pan, D_pan):
        m = len(g_vals)
        du = [sum(D_pan[i][k] * u_vals[k] for k in range(m)) for i in range(m)]
        dv = [sum(D_pan[i][k] * v_vals[k] for k in range(m)) for i in range(m)]
        sp = [mp.sqrt(du[i] ** 2 + dv[i] ** 2) for i in range(m)]
        E = [[D_pan[i][j] / sp[i] for j in range(m)] for i in range(m)]
        corners = [(float(cinfo[c][0]), float(cinfo[c][1])) for c in range(3)]
        uf, vf, spf, wqf = P.fl(u_vals), P.fl(v_vals), P.fl(sp), P.fl(w_pan)
        r = np.min(np.stack([np.hypot(uf - uc, vf - vc) for uc, vc in corners], axis=1), axis=1)
        rho = np.minimum(r / R0, 1.0)
        s_max = 4 - kb
        res_j = []
        g = list(g_vals)
        for j in range(s_max + 1):
            wt = np.sqrt(wqf * spf * rho ** (2 * (j + kb) - 1 - 2 * GAMMA) * R0 ** (2 * (j + kb) - 1))
            res_j.append(float(np.linalg.norm(P.fl(g) * wt)))
            if j < s_max:
                g = [sum(E[i][k] * g[k] for k in range(m)) for i in range(m)]
        return {
            "kb": kb, "linf": float(max(abs(x) for x in g_vals)), "by_order": res_j,
            "Y3_lo": float(np.linalg.norm(res_j[:3 - kb])),
            "Y3_hi": float(np.linalg.norm(res_j[:4 - kb])),
            "Y4_lo": float(np.linalg.norm(res_j[:4 - kb])),
            "Y4_hi": float(np.linalg.norm(res_j[:5 - kb])),
        }

    knots_r = ans_ring.specs[0].knots_r
    e_rep = {}
    t12, w12, D12, _ = build_composite_edge_grid(knots_r, 0.30, n_ep_q, two_sided=False)
    y12 = [bk * t for t in t12]
    u12, _, hu12, hv12, _, _, _ = ans_ring.solve_edge_e12_mp(ans_ring.ctx, c_packs[0], ak, y12, 16)
    g12 = [ans_ring.normal_F1_mp(hu12[i], hv12[i])[0] - mp.mpf("0.5") for i in range(len(t12))]
    e_rep["e12"] = eval_edge_channel_panels(1, g12, u12, y12, st["f1_c"], w12, D12)

    t24, w24, D24, _ = build_composite_edge_grid(knots_r, 0.415, n_ep_q, two_sided=True)
    u24, v24, hu24, hv24, _, _, _ = ans_ring.solve_edge_e24_mp(ans_ring.ctx, c_packs[1], t24, ak, bk, 16)
    g24 = [ans_ring.normal_F2_mp(hu24[i], hv24[i])[0] + mp.mpf("0.5") for i in range(len(t24))]
    e_rep["e24"] = eval_edge_channel_panels(1, g24, u24, v24, st["f2_c"], w24, D24)

    t8, w8, D8, _ = build_composite_edge_grid(knots_r, 0.159, n_ep_q, two_sided=False)
    _, v22, _ = S.proj_F2_mp([si, si, si])
    ve8 = [v22 * t for t in t8]
    g8 = ans_ring.eval_h_vals_mp(ans_ring.ctx, 1, c_packs[1], [mp.mpf(0)] * len(t8), ve8, K=0, n_threads=16)[0]
    e_rep["e8"] = eval_edge_channel_panels(0, g8, [mp.mpf(0)] * len(t8), ve8, st["f2_c"], w8, D8)

    t48, w48, D48, _ = build_composite_edge_grid(knots_r, 0.483, n_ep_q, two_sided=True)
    X48, u1b, v1b, u1a, v1a, *_ = ans_ring.solve_edge_e48_mp(ans_ring.ctx, c_packs[0], t48, ak, bk, si, 16)
    u2_48 = [S.proj_F2_mp(X)[0] for X in X48]
    v2_48 = [S.proj_F2_mp(X)[1] for X in X48]
    h2_t = [S.proj_F2_mp(X)[2] for X in X48]
    h2_v, hu2_v, hv2_v = ans_ring.eval_h_vals_mp(ans_ring.ctx, 1, c_packs[1], u2_48, v2_48, K=1, n_threads=16)
    _, hu1b, hv1b = ans_ring.eval_h_vals_mp(ans_ring.ctx, 0, c_packs[0], u1b, v1b, K=1, n_threads=16)
    _, hu1a, hv1a = ans_ring.eval_h_vals_mp(ans_ring.ctx, 0, c_packs[0], u1a, v1a, K=1, n_threads=16)
    e_rep["inc48"] = eval_edge_channel_panels(0, [h2_v[i] - h2_t[i] for i in range(len(t48))], u2_48, v2_48, st["f2_c"], w48, D48)
    g_ang = [[], [], []]
    for i in range(len(t48)):
        Nb = ans_ring.normal_F1_mp(hu1b[i], hv1b[i])
        Na = S.apply_c3T_mp(ans_ring.normal_F1_mp(hu1a[i], hv1a[i]))
        N2 = ans_ring.normal_F2_mp(hu2_v[i], hv2_v[i])
        for c in range(3):
            g_ang[c].append(Nb[c] + N2[c] - Na[c])
    for c, nm in enumerate(("ang48_x", "ang48_y", "ang48_z")):
        e_rep[nm] = eval_edge_channel_panels(1, g_ang[c], u2_48, v2_48, st["f2_c"], w48, D48)

    e3_lo_sq = sum(ch["Y3_lo"] ** 2 for ch in e_rep.values())
    e3_hi_sq = sum(ch["Y3_hi"] ** 2 for ch in e_rep.values())
    e4_lo_sq = sum(ch["Y4_lo"] ** 2 for ch in e_rep.values())
    e4_hi_sq = sum(ch["Y4_hi"] ** 2 for ch in e_rep.values())
    max_edge_linf = max(ch["linf"] for ch in e_rep.values())

    # 3) Accurate Volume V(Z12)
    tau_v, w_v = S.leggauss_mp(48)
    U1v, V1v, J1v, *_ = ans_ring.build_domain_points_mp(
        ans_ring.ctx, c_packs[0], c_packs[1], ak, bk, si, tau_v, cluster=True, n_threads=16)
    h1v = ans_ring.eval_h_t2d(ans_ring.ctx, 0, c_packs[0], S.mp_list_to_qd4_arr(U1v), S.mp_list_to_qd4_arr(V1v), K=1, n_threads=16)
    vol_z12 = mp.mpf(8) * sum(w_v[k // 48] * w_v[k % 48] * J1v[k] *
                              (S.qd4_to_mp(h1v[k, 0]) - U1v[k] * S.qd4_to_mp(h1v[k, 1]) - V1v[k] * S.qd4_to_mp(h1v[k, 2]))
                              for k in range(len(U1v)))
    v_err = float(abs(vol_z12 - mp.mpf(1)))

    return {
        "audit_seconds": time.time() - t0,
        "interior": int_rep,
        "interior_total_Y3": math.sqrt(tot_y3_sq),
        "interior_total_Y4": math.sqrt(tot_y4_sq),
        "cap_total_Y3": math.sqrt(cap_y3_sq),
        "cap_total_Y4": math.sqrt(cap_y4_sq),
        "rings_total_Y4": math.sqrt(ring_y4_sq),
        "bulk_total_Y4": math.sqrt(bulk_y4_sq),
        "edges": e_rep,
        "edges_total_Y3_lo": math.sqrt(e3_lo_sq),
        "edges_total_Y3_hi": math.sqrt(e3_hi_sq),
        "edges_total_Y4_lo": math.sqrt(e4_lo_sq),
        "edges_total_Y4_hi": math.sqrt(e4_hi_sq),
        "V_Z12_err": v_err,
        "max_pde_Linf": max_pde_linf,
        "max_edge_Linf": max_edge_linf,
        "Y0_3_lo": math.sqrt(tot_y3_sq + e3_lo_sq + v_err ** 2),
        "Y0_3_hi": math.sqrt(tot_y3_sq + e3_hi_sq + v_err ** 2),
        "Y0_4_lo": math.sqrt(tot_y4_sq + e4_lo_sq + v_err ** 2),
        "Y0_4_hi": math.sqrt(tot_y4_sq + e4_hi_sq + v_err ** 2),
        "dp": float(dp), "ak": float(ak), "bk": float(bk), "si": float(si),
    }


def solve_ring_surrogate(n_rings: int, r_core: float, p_bulk: int, pr_list: list[int],
                         pth_off_list: list[int], pth_mir_list: list[int],
                         n_xi_sub: int, n_th_col: int, n_bulk_col: int,
                         n_ep_col: int, n_iters: int, r_pow: int = 8, r_out: float = 0.08,
                         resume_ckpt: str | None = None) -> dict:
    t_start = time.time()
    ans0, jet0, c1f0, c2f0, _ = P.load(40)
    ans0.prepare_jet(jet0, recompute_mask=7)
    st0 = S._state_of(ans0)
    c1_0, c2_0 = ans0.reconstruct_poly_coeffs(st0, c1f0, c2f0)

    ring_lib = load_ring_lib()
    spec1 = FaceRingSpec(0, n_rings, r_core, r_out, p_bulk, pr_list, pth_off_list, pth_mir_list, r_pow=r_pow)
    spec2 = FaceRingSpec(1, n_rings, r_core, r_out, p_bulk, pr_list, pth_off_list, pth_mir_list, r_pow=r_pow)
    print(f"\n=== P16-2 FLAT-TOP LOG-POLAR RING SURROGATE (n_rings={n_rings}, r_core={r_core:.1e}, r_out={r_out:.3f}, r_pow={r_pow}) ===", flush=True)
    print(f"  radii: {[f'{r:.3e}' for r in spec1.radii]} (n_sub={len(spec1.knots_xi)-1})", flush=True)
    print(f"  F1 modes: bulk={spec1.n_bulk}, rings={spec1.n_ring_modes}, total={spec1.n_total}", flush=True)
    print(f"  F2 modes: bulk={spec2.n_bulk}, rings={spec2.n_ring_modes}, total={spec2.n_total} "
          f"(grand total linear={spec1.n_total + spec2.n_total}, +26 jets={spec1.n_total + spec2.n_total + 26})", flush=True)

    ans = A15RingQDSurrogate(ans0.lib, ring_lib, ans0.hom_bases, spec1, spec2, nu_max=7.65, k_herm=7, n_threads=16)
    selftest_ring_t2d(ans, jet0)
    ((u1_int, v1_int, w1_int), (u2_int, v2_int, w2_int)), ov_specs = build_collocation_grids(
        ans0, c1_0, c2_0, jet0, spec1, spec2, n_xi_sub, n_th_col, n_bulk_col, n_ov_xi=max(pr_list) + 3)

    # Composite-panel edge collocation aligned to ALL C^{4,1} knots_r (with p_bulk+12 nodes on bulk edge panel!)
    t_edg, w_edg, D_gl, e_panels = build_composite_edge_grid(spec1.knots_r, 0.415, n_ep_col, two_sided=True,
                                                             n_bulk_pan=max(n_ep_col, p_bulk + 12))
    m = len(t_edg)
    gv = (S.qd4_to_mp(jet0[0]), S.qd4_to_mp(jet0[1]), S.qd4_to_mp(jet0[2]))
    pre = {
        "u1_int_qd4": S.mp_list_to_qd4_arr(u1_int),
        "v1_int_qd4": S.mp_list_to_qd4_arr(v1_int),
        "u2_int_qd4": S.mp_list_to_qd4_arr(u2_int),
        "v2_int_qd4": S.mp_list_to_qd4_arr(v2_int),
        "t_edg": t_edg,
        "t_edg_qd4": S.mp_list_to_qd4_arr(t_edg),
        "w_edg_qd4": S.mp_list_to_qd4_arr(w_edg),
        "D_gl_qd4": S.mp_list_to_qd4_arr([D_gl[i][j] for i in range(m) for j in range(m)]),
    }
    print(f"  composite edge collocation: m={m} ({len(e_panels)} panels x {n_ep_col}), t_min={float(t_edg[0]):.2e}", flush=True)

    # Scale-invariant row weights matching Y^(4) + exact Y4-scaled overlap-matching rows!
    n1, n2 = len(u1_int), len(u2_int)
    m_base = n1 + n2 + 7 * m + 1
    n_ov = len(ov_specs[0]["u"]) + len(ov_specs[1]["u"])
    m_rows = m_base + n_ov
    row_scale = np.ones(m_rows, dtype=np.float64)
    row_scale[:n1] = np.array(w1_int)
    row_scale[n1:n1 + n2] = np.array(w2_int)
    off = n1 + n2
    ak0, bk0, si0 = gv
    y12 = [bk0 * t for t in t_edg]
    u12, *_ = ans0.solve_edge_e12_mp(ans0.ctx, c1_0, ak0, y12, 16)
    u24, v24, *_ = ans0.solve_edge_e24_mp(ans0.ctx, c2_0, t_edg, ak0, bk0, 16)
    _, v22, _ = S.proj_F2_mp([si0, si0, si0])
    ve8 = [v22 * t for t in t_edg]
    X48, *_ = ans0.solve_edge_e48_mp(ans0.ctx, c1_0, t_edg, ak0, bk0, si0, 16)
    u2_48 = [S.proj_F2_mp(X)[0] for X in X48]
    v2_48 = [S.proj_F2_mp(X)[1] for X in X48]
    f1_c_f = [(float(st0["f1_c"][c][0]), float(st0["f1_c"][c][1])) for c in range(3)]
    f2_c_f = [(float(st0["f2_c"][c][0]), float(st0["f2_c"][c][1])) for c in range(3)]

    def edge_w(u_l, v_l, c_f, kb, raw_w, L_approx):
        ds = np.array([float(w_edg[i]) * L_approx for i in range(m)])
        uf, vf = P.fl(u_l), P.fl(v_l)
        r = np.min(np.stack([np.hypot(uf - uc, vf - vc) for uc, vc in c_f], axis=1), axis=1)
        rho = np.minimum(r / R0, 1.0)
        return (rho ** (kb - 0.5 - GAMMA)) * (R0 ** (kb - 0.5)) * np.sqrt(ds) / raw_w

    row_scale[off:off + m] = edge_w(u12, y12, f1_c_f, 1, ROW_W["e12"], 0.30)
    row_scale[off + m:off + 2 * m] = edge_w(u24, v24, f2_c_f, 1, ROW_W["e24"], 0.415)
    row_scale[off + 2 * m:off + 3 * m] = edge_w([mp.mpf(0)] * m, ve8, f2_c_f, 0, ROW_W["e8"], 0.159)
    row_scale[off + 3 * m:off + 4 * m] = edge_w(u2_48, v2_48, f2_c_f, 0, ROW_W["inc48"], 0.483)
    w_ang_arr = edge_w(u2_48, v2_48, f2_c_f, 1, ROW_W["ang48"], 0.483)
    for i in range(m):
        for c in range(3):
            row_scale[off + 4 * m + 3 * i + c] = w_ang_arr[i]
    row_scale[m_base - 1] = 1.0
    row_scale[m_base:] = np.array(ov_specs[0]["w"] + ov_specs[1]["w"], dtype=np.float64)

    # Step 0: Load checkpoint if resuming, else instant linear L^2 warm-start from deg=40 + 1 linear polish!
    hist = []
    cond_Jc_eq = None
    if resume_ckpt:
        ck = np.load(resume_ckpt)
        jet, c1_lin, c2_lin = ck["jet"].copy(), ck["c1_lin"].copy(), ck["c2_lin"].copy()
        print(f"  [resume] loaded {resume_ckpt} (max|c1|={float(np.max(np.abs(c1_lin[:,0]))):.2e}, "
              f"max|c2|={float(np.max(np.abs(c2_lin[:,0]))):.2e})", flush=True)
    else:
        jet = jet0.copy()
        c1_lin, c2_lin = l2_warmstart_from_deg40(ans, ans0, c1_0, c2_0, jet0, u1_int, v1_int, u2_int, v2_int)

    n_c = ans.n1_free + ans.n2_free
    n_j = ans.n_jet

    def eval_full_res_and_jac(jet_v, c1_v, c2_v, need_jac: bool = True, jet_fd: bool = False):
        r_base, J_base = ans.eval_res_and_jac_qd(jet_v, c1_v, c2_v, u1_int, v1_int, u2_int, v2_int,
                                                 t_edg, w_edg, D_gl, gv, need_jac=need_jac, jet_fd=jet_fd, pre_qd4=pre)
        st_cur = S._state_of(ans)
        r_ov, Jc_ov = eval_overlap_rows_qd(ans, ans.ctx, st_cur, c1_v, c2_v, ov_specs, need_cjac=need_jac)
        r_full = r_base + r_ov
        if not need_jac:
            return r_full, None
        J_ov = np.zeros((n_j + n_c, n_ov, 4), dtype=np.float64)
        J_ov[n_j:] = Jc_ov
        if jet_fd:
            eps_j = mp.mpf("1e-24")
            inv_eps = mp.mpf(1) / eps_j
            def mask_for_j(k: int) -> int:
                if k < 5:
                    return 0
                if k == 5:
                    return 3
                if k < 6 + ans.n_h24:
                    return 1
                if k < 6 + ans.n_h24 + ans.n_h16:
                    return 2
                return 4
            # Base -S_{other,c} vector for fast path (j >= 5 does not move corner centers!)
            r_so_base, _ = eval_overlap_rows_qd(ans, ans.ctx, st_cur, c1_v, c2_v, ov_specs,
                                                need_cjac=False, outer_only_sother=True)
            w_ctx = ans._make_ctx()
            try:
                for j in range(n_j):
                    ans.lib.a15_ctx_clone_series(w_ctx, ans.ctx)
                    jp = jet_v.copy()
                    jp[j] = S.mp_to_qd4(S.qd4_to_mp(jet_v[j]) + eps_j)
                    st_p = ans._prepare_jet_on_ctx(w_ctx, jp, recompute_mask=mask_for_j(j), n_threads=1)
                    if j < 5:
                        r_ov_p, _ = eval_overlap_rows_qd(ans, w_ctx, st_p, c1_v, c2_v, ov_specs, need_cjac=False)
                        for i in range(n_ov):
                            J_ov[j, i] = S.mp_to_qd4((r_ov_p[i] - r_ov[i]) * inv_eps)
                    else:
                        r_so_p, _ = eval_overlap_rows_qd(ans, w_ctx, st_p, c1_v, c2_v, ov_specs,
                                                         need_cjac=False, outer_only_sother=True)
                        for i in range(n_ov):
                            d = r_so_p[i] - r_so_base[i]
                            if d != 0:
                                J_ov[j, i] = S.mp_to_qd4(d * inv_eps)
            finally:
                ans.lib.a15_ctx_destroy(w_ctx)
        J_full = np.ascontiguousarray(np.concatenate([J_base, J_ov], axis=1))
        return r_full, J_full

    row_scale_c = np.ascontiguousarray(row_scale, dtype=np.float64)

    def apply_row_weights(r_vec, J_col):
        b_q = S.mp_list_to_qd4_arr([-mp.mpf(float(row_scale_c[i])) * r_vec[i] for i in range(m_rows)])
        J_src = np.ascontiguousarray(J_col)
        J_w = np.empty_like(J_src)
        ans.ring_lib.ring_scale_rows_qd(J_src.shape[0], m_rows, S.dp_ptr(J_src), S.dp_ptr(row_scale_c), S.dp_ptr(J_w))
        return b_q, J_w

    def weighted_norm(r_vec) -> float:
        return math.sqrt(sum((float(r_vec[i]) * row_scale[i]) ** 2 for i in range(m_rows)))

    def weighted_parts(r_vec) -> tuple[float, float, float]:
        w_int = math.sqrt(sum((float(r_vec[i]) * row_scale[i]) ** 2 for i in range(n1 + n2)))
        w_edg_v = math.sqrt(sum((float(r_vec[i]) * row_scale[i]) ** 2 for i in range(n1 + n2, m_base)))
        w_ov_v = math.sqrt(sum((float(r_vec[i]) * row_scale[i]) ** 2 for i in range(m_base, m_rows)))
        return w_int, w_edg_v, w_ov_v

    # 1 linear-only polish step with jet fixed at jet0 (skip if resuming from checkpoint!)
    for lin_it in ([] if resume_ckpt else [1]):
        r_vec, J_col = eval_full_res_and_jac(jet, c1_lin, c2_lin, need_jac=True, jet_fd=False)
        wn0 = weighted_norm(r_vec)
        wi0, we0, wov0 = weighted_parts(r_vec)
        b_q, J_w = apply_row_weights(r_vec, J_col)
        Jc = np.ascontiguousarray(J_w[n_j:])
        if lin_it == 1:
            Jf = Jc[:, :, 0].T
            cn = np.linalg.norm(Jf, axis=0)
            cn = np.where(cn > 1e-45, cn, 1.0)
            sv = np.linalg.svd(Jf / cn, compute_uv=False)
            cond_Jc_eq = float(sv[0] / max(sv[-1], 1e-300))
            print(f"  [cond diagnostic] flat-top + overlap-match column-equilibrated J_c cond={cond_Jc_eq:.3e} "
                  f"(sv_max={sv[0]:.3e}, sv_min={sv[-1]:.3e}, rows={m_rows}, cols={n_c})", flush=True)
        dc_q = np.empty((n_c, 4), dtype=np.float64)
        wn_best = wn0
        for lam_lin in (0.0, 1e-16, 1e-12, 1e-8):
            ans.lib.a15_qd_qr_ls(m_rows, n_c, S.dp_ptr(Jc), S.dp_ptr(b_q), S.dp_ptr(dc_q), lam_lin, 16)
            c1_t = S.mp_list_to_qd4_arr([S.qd4_to_mp(c1_lin[i]) + S.qd4_to_mp(dc_q[i]) for i in range(ans.n1_free)])
            c2_t = S.mp_list_to_qd4_arr([S.qd4_to_mp(c2_lin[i]) + S.qd4_to_mp(dc_q[ans.n1_free + i]) for i in range(ans.n2_free)])
            r_new, _ = eval_full_res_and_jac(jet, c1_t, c2_t, need_jac=False)
            wn_t = weighted_norm(r_new)
            if wn_t < wn_best:
                c1_lin, c2_lin, wn_best = c1_t, c2_t, wn_t
                wi1, we1, wov1 = weighted_parts(r_new)
                print(f"  [linear polish {lin_it} lam={lam_lin:.0e}] res {wn0:.3e} -> {wn_best:.3e} "
                      f"(int={wi1:.2e}, edg={we1:.2e}, ov={wov1:.2e}, max|c1|={float(np.max(np.abs(c1_lin[:,0]))):.2e}, "
                      f"max|c2|={float(np.max(np.abs(c2_lin[:,0]))):.2e})", flush=True)
                break
        else:
            print(f"  [linear polish {lin_it}] settled at res={wn0:.3e} (int={wi0:.2e}, edg={we0:.2e}, ov={wov0:.2e})", flush=True)
            break

    # Full joint Variable-Projection Gauss-Newton / LM iterations with |dj| trust-region guard
    lam = 1e-18
    for it in range(1, n_iters + 1):
        t_it = time.time()
        # Calibrate exact 48x48 volume offset on EVERY iteration so V_err tracks residual to machine precision!
        ans.prepare_jet(jet, recompute_mask=7)
        st_c = S._state_of(ans)
        cp_c = ans.reconstruct_poly_coeffs(st_c, c1_lin, c2_lin)
        ak_c, bk_c, si_c = S.qd4_to_mp(jet[0]), S.qd4_to_mp(jet[1]), S.qd4_to_mp(jet[2])
        tau_v, w_v = S.leggauss_mp(48)
        U1v, V1v, J1v, *_ = ans.build_domain_points_mp(ans.ctx, cp_c[0], cp_c[1], ak_c, bk_c, si_c, tau_v, cluster=True, n_threads=16)
        h1v = ans.eval_h_t2d(ans.ctx, 0, cp_c[0], S.mp_list_to_qd4_arr(U1v), S.mp_list_to_qd4_arr(V1v), K=1, n_threads=16)
        vol_48 = mp.mpf(8) * sum(w_v[k // 48] * w_v[k % 48] * J1v[k] *
                                 (S.qd4_to_mp(h1v[k, 0]) - U1v[k] * S.qd4_to_mp(h1v[k, 1]) - V1v[k] * S.qd4_to_mp(h1v[k, 2]))
                                 for k in range(len(U1v)))
        r_tmp, _ = eval_full_res_and_jac(jet, c1_lin, c2_lin, need_jac=False)
        vol_disc = r_tmp[m_base - 1] / mp.mpf(ROW_W["vol"]) + ans.vol_target
        ans.vol_target = mp.mpf(1) + (vol_disc - vol_48)
        print(f"    [vol cal] vol_48-1={float(vol_48 - 1):.3e}, disc_offset={float(vol_disc - vol_48):.3e}", flush=True)

        r_vec, J_col = eval_full_res_and_jac(jet, c1_lin, c2_lin, need_jac=True, jet_fd=True)
        wn_cur = weighted_norm(r_vec)
        b_q, J_w = apply_row_weights(r_vec, J_col)
        A_red = np.ascontiguousarray(np.concatenate([J_w[n_j:], J_w[:n_j]], axis=0))
        Rjj = np.empty((n_j, n_j, 4), dtype=np.float64)
        yj = np.empty((n_j, 4), dtype=np.float64)
        G = np.empty((n_c, 4), dtype=np.float64)
        H = np.empty((n_c, n_j, 4), dtype=np.float64)
        res2 = np.empty(4, dtype=np.float64)
        t_qr = time.time()
        ans.lib.a15_qd_qr_reduce(m_rows, n_c, n_j, S.dp_ptr(A_red), S.dp_ptr(b_q),
                                 S.dp_ptr(Rjj), S.dp_ptr(yj), S.dp_ptr(G), S.dp_ptr(H), S.dp_ptr(res2), 16)
        qr_sec = time.time() - t_qr

        Rjj_mp = [[S.qd4_to_mp(Rjj[i, j]) for j in range(n_j)] for i in range(n_j)]
        yj_mp = [S.qd4_to_mp(yj[i]) for i in range(n_j)]
        G_mp = [S.qd4_to_mp(G[i]) for i in range(n_c)]
        H_mp = [[S.qd4_to_mp(H[i, j]) for j in range(n_j)] for i in range(n_c)]
        pred_floor = float(mp.sqrt(max(S.qd4_to_mp(res2), mp.mpf(0))))

        # Exact 64-digit SVD of 26x26 reduced jet matrix Rjj = U * diag(S_sv) * V!
        Rjj_mat = mp.matrix(n_j, n_j)
        for i in range(n_j):
            for j in range(n_j):
                Rjj_mat[i, j] = Rjj_mp[i][j]
        U_sv, S_sv, V_sv = mp.svd_r(Rjj_mat)
        ut_y = [sum(U_sv[i, k] * yj_mp[i] for i in range(n_j)) for k in range(n_j)]
        raw_step = [ut_y[k] / S_sv[k] if S_sv[k] > mp.mpf("1e-55") else mp.mpf(0) for k in range(n_j)]
        if it == 1:
            print("    [Rjj 26-mode SVD spectrum (k: sv | |u^T y| | |step|)]:", flush=True)
            for k0 in range(0, n_j, 4):
                seg = "  ".join(f"{k:2d}:{float(S_sv[k]):.1e}|{float(abs(ut_y[k])):.1e}|{float(abs(raw_step[k])):.1e}"
                                for k in range(k0, min(k0 + 4, n_j)))
                print("      " + seg, flush=True)

        # Build clean SVD singular-value truncation candidates (keep ONLY well-conditioned non-collinear modes!)
        # Dropping collinear modes (sv < sv_cut) eliminates O(300 * dj_h^2) quadratic K4 blowup while keeping <1% of residual!
        candidates = []
        for tag, sv_cut in [("sv_1e-8", 1e-8), ("sv_1e-7", 1e-7), ("sv_1e-6", 1e-6),
                            ("sv_1e-9", 1e-9), ("sv_1e-5", 1e-5), ("pure_c", 1e30)]:
            st_k = [raw_step[k] if float(S_sv[k]) >= sv_cut else mp.mpf(0) for k in range(n_j)]
            rem_sq = sum((S_sv[k] * st_k[k] - ut_y[k]) ** 2 for k in range(n_j))
            dj_l = [sum(V_sv[k, j] * st_k[k] for k in range(n_j)) for j in range(n_j)]
            pred_tot = float(mp.sqrt(max(S.qd4_to_mp(res2), mp.mpf(0)) + rem_sq))
            dj_geom = max(float(abs(dj_l[k])) for k in range(6))
            dj_hom = max(float(abs(dj_l[k])) for k in range(6, n_j))
            candidates.append((tag, pred_tot, dj_geom, dj_hom, dj_l))
        # Also add tiny-cap per-mode clipping fallback
        for tag, cap_s in [("cap_1e-6", 1e-6), ("cap_1e-7", 1e-7)]:
            st_k = []
            rem_sq = mp.mpf(0)
            for k in range(n_j):
                rk = raw_step[k]
                if abs(rk) > mp.mpf(cap_s):
                    rk = mp.mpf(cap_s) if rk > 0 else -mp.mpf(cap_s)
                st_k.append(rk)
                rem_sq += (S_sv[k] * rk - ut_y[k]) ** 2
            dj_l = [sum(V_sv[k, j] * st_k[k] for k in range(n_j)) for j in range(n_j)]
            pred_tot = float(mp.sqrt(max(S.qd4_to_mp(res2), mp.mpf(0)) + rem_sq))
            dj_geom = max(float(abs(dj_l[k])) for k in range(6))
            dj_hom = max(float(abs(dj_l[k])) for k in range(6, n_j))
            candidates.append((tag, pred_tot, dj_geom, dj_hom, dj_l))

        accepted = False
        best_trial = None
        seen_dj = set()
        for tag, pred_tot, dj_geom, dj_hom, dj_l in candidates:
            if dj_geom > 1e-2 or dj_hom > 0.5:
                continue
            key_dj = (round(dj_geom, 14), round(dj_hom, 10))
            if key_dj in seen_dj:
                continue
            seen_dj.add(key_dj)
            dc_l = [G_mp[i] - sum(H_mp[i][j] * dj_l[j] for j in range(n_j)) for i in range(n_c)]
            jet_t = S.mp_list_to_qd4_arr([S.qd4_to_mp(jet[i]) + dj_l[i] for i in range(n_j)])
            c1_t = S.mp_list_to_qd4_arr([S.qd4_to_mp(c1_lin[i]) + dc_l[i] for i in range(ans.n1_free)])
            c2_t = S.mp_list_to_qd4_arr([S.qd4_to_mp(c2_lin[i]) + dc_l[ans.n1_free + i] for i in range(ans.n2_free)])
            r_t, _ = eval_full_res_and_jac(jet_t, c1_t, c2_t, need_jac=False)
            wn_t = weighted_norm(r_t)
            wi_t, we_t, wov_t = weighted_parts(r_t)
            print(f"      [trial {tag:9s}] pred={pred_tot:.2e} actual={wn_t:.2e} "
                  f"(int={wi_t:.2e}, edg={we_t:.2e}, ov={wov_t:.2e}) dj_g={dj_geom:.1e} dj_h={dj_hom:.1e}", flush=True)
            if best_trial is None or wn_t < best_trial[0]:
                best_trial = (wn_t, tag, jet_t, c1_t, c2_t, dj_l, dc_l, r_t)
            if wn_t < wn_cur and wn_t <= 2.0 * max(pred_tot, pred_floor):
                accepted = True
                break
        if best_trial is not None and best_trial[0] < wn_cur:
            accepted = True
        if accepted:
            wn_new, tag_used, jet, c1_lin, c2_lin, dj_l, dc_l, r_acc = best_trial
            wi_a, we_a, wov_a = weighted_parts(r_acc)
        else:
            wn_new, tag_used = wn_cur, "rejected"
            wi_a, we_a, wov_a = weighted_parts(r_vec)
            dj_l, dc_l = [mp.mpf(0)] * n_j, [mp.mpf(0)] * n_c
        dj_nrm = float(math.sqrt(sum(float(x) ** 2 for x in dj_l)))
        dc_nrm = float(math.sqrt(sum(float(x) ** 2 for x in dc_l)))
        rec = {
            "iter": it, "weighted_res_before": wn_cur, "weighted_res_after": wn_new,
            "res_int": wi_a, "res_edg": we_a, "res_ov": wov_a,
            "qr_floor": pred_floor, "step_tag": tag_used, "dj_norm": dj_nrm, "dc_norm": dc_nrm,
            "max_abs_c1": float(np.max(np.abs(c1_lin[:, 0]))), "max_abs_c2": float(np.max(np.abs(c2_lin[:, 0]))),
            "qr_sec": qr_sec, "iter_sec": time.time() - t_it,
        }
        hist.append(rec)
        print(f"  [iter {it}] ({rec['iter_sec']:.1f}s, QR {qr_sec:.1f}s) res {wn_cur:.3e} -> {wn_new:.3e} "
              f"(int={wi_a:.2e}, edg={we_a:.2e}, ov={wov_a:.2e} | floor={pred_floor:.3e}, tag={tag_used}) "
              f"|dj|={dj_nrm:.2e} |dc|={dc_nrm:.2e} max|c|={max(rec['max_abs_c1'], rec['max_abs_c2']):.2e}", flush=True)
        if wn_new < 1.02 * pred_floor and dj_nrm < 1e-22 and dc_nrm < 1e-22:
            print("    converged to QR floor!", flush=True)
            break

    print("  [Audit] Running independent high-accuracy composite-panel quadrature (Y0^(3), Y0^(4), cap)...", flush=True)
    aud = audit_ring_surrogate(ans, ans0, c1_0, c2_0, jet0, jet, c1_lin, c2_lin)
    print(f"  [AUDIT COMPLETE] ({aud['audit_seconds']:.1f}s)", flush=True)
    print(f"    Interior Y3={aud['interior_total_Y3']:.3e} | Y4={aud['interior_total_Y4']:.3e} "
          f"(cap={aud['cap_total_Y4']:.3e}, rings={aud['rings_total_Y4']:.3e}, bulk={aud['bulk_total_Y4']:.3e})", flush=True)
    print(f"    Edges    Y3={aud['edges_total_Y3_lo']:.3e}/{aud['edges_total_Y3_hi']:.3e} | "
          f"Y4={aud['edges_total_Y4_lo']:.3e}/{aud['edges_total_Y4_hi']:.3e} | V_err={aud['V_Z12_err']:.2e}", flush=True)
    print(f"    TOTAL    Y0^(3) lo/hi = {aud['Y0_3_lo']:.3e} / {aud['Y0_3_hi']:.3e}", flush=True)
    print(f"    TOTAL    Y0^(4) lo/hi = {aud['Y0_4_lo']:.3e} / {aud['Y0_4_hi']:.3e}", flush=True)
    print(f"    Linf     PDE={aud['max_pde_Linf']:.3e} | Edge={aud['max_edge_Linf']:.3e} | cond(Jc_eq)={(cond_Jc_eq or 0.0):.3e}", flush=True)
    for fk in ("F1", "F2"):
        fi = aud["interior"][fk]
        print(f"    {fk} Y4 breakdown: cap={fi['cap_Y4']:.2e}, subintervals={[f'{x:.2e}' for x in fi['per_subinterval_Y4']]}, bulk={fi['bulk_Y4']:.2e}", flush=True)
    for nm, ch in aud["edges"].items():
        print(f"    edge {nm:8s} (kb={ch['kb']}) Linf={ch['linf']:.2e} Y3={ch['Y3_lo']:.2e}/{ch['Y3_hi']:.2e} "
              f"Y4={ch['Y4_lo']:.2e}/{ch['Y4_hi']:.2e}", flush=True)

    ckpt_path = ROOT / "scratch" / f"d16_p2_r{n_rings}_pb{p_bulk}_ckpt.npz"
    ckpt_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(ckpt_path, jet=jet, c1_lin=c1_lin, c2_lin=c2_lin)
    print(f"  [ckpt] saved {ckpt_path.name}", flush=True)
    ans.close()
    ans0.close()
    return {
        "config": {
            "n_rings": n_rings, "r_core": r_core, "r_out": r_out, "r_pow": r_pow,
            "p_bulk": p_bulk, "pr_list": pr_list, "pth_off_list": pth_off_list, "pth_mir_list": pth_mir_list,
            "n_lin_F1": spec1.n_total, "n_lin_F2": spec2.n_total, "n_tot": spec1.n_total + spec2.n_total + 26,
            "m_rows": m_rows, "radii": spec1.radii, "knots_r": spec1.knots_r,
        },
        "cond_Jc_equilibrated": cond_Jc_eq,
        "solve_history": hist,
        "audit": aud,
        "total_seconds": time.time() - t_start,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--preset", type=str, default="fast4", choices=["fast4", "small3", "med5", "deep5"])
    ap.add_argument("--iters", type=int, default=5)
    ap.add_argument("--resume", type=str, default=None)
    ap.add_argument("--out", type=str, default=str(OUT_JSON))
    args = ap.parse_args()

    if args.preset == "fast4":
        # 4 flat-top rings on [2e-4, 0.08] (r_out/0.318 = 0.25 -> 1e-14 angular convergence!), p_bulk=30!
        res = solve_ring_surrogate(
            n_rings=4, r_core=2e-4, r_out=0.08, p_bulk=30,
            pr_list=[8, 9, 10, 11],
            pth_off_list=[12, 14, 18, 22],
            pth_mir_list=[7, 8, 10, 12],
            n_xi_sub=7, n_th_col=3, n_bulk_col=46, n_ep_col=7, n_iters=args.iters, r_pow=8,
            resume_ckpt=args.resume,
        )
    elif args.preset == "small3":
        # Compact 3-ring corner sleeve on [2e-4, 0.035] (r_out/0.318 = 0.11 -> 1e-18 angular!) + p_bulk=38 on 96% of face!
        res = solve_ring_surrogate(
            n_rings=3, r_core=2e-4, r_out=0.035, p_bulk=38,
            pr_list=[9, 10, 11],
            pth_off_list=[12, 15, 18],
            pth_mir_list=[7, 9, 11],
            n_xi_sub=9, n_th_col=3, n_bulk_col=54, n_ep_col=8, n_iters=args.iters, r_pow=8,
            resume_ckpt=args.resume,
        )
    elif args.preset == "med5":
        # Balanced 4-ring + p_bulk=38, Chebyshev-clustered n_bulk_col=58 (dense boundary anchoring on e48a & e24!)
        res = solve_ring_surrogate(
            n_rings=4, r_core=2e-4, r_out=0.095, p_bulk=38,
            pr_list=[10, 12, 14, 16],
            pth_off_list=[12, 15, 19, 24],
            pth_mir_list=[7, 9, 11, 14],
            n_xi_sub=7, n_th_col=3, n_bulk_col=58, n_ep_col=8, n_iters=args.iters, r_pow=8,
            resume_ckpt=args.resume,
        )
    else:
        res = solve_ring_surrogate(
            n_rings=5, r_core=1e-4, r_out=0.07, p_bulk=42,
            pr_list=[11, 12, 13, 15, 16],
            pth_off_list=[16, 18, 22, 26, 30],
            pth_mir_list=[10, 12, 14, 16, 18],
            n_xi_sub=9, n_th_col=3, n_bulk_col=48, n_ep_col=9, n_iters=args.iters, r_pow=8,
            resume_ckpt=args.resume,
        )

    out = {"evidence_note": "floating-point / quad-double DIAGNOSTICS ONLY (Round D16 P16-2); NOT interval-certified.",
           "presets": {}}
    if Path(args.out).exists():
        old = json.loads(Path(args.out).read_text())
        out["presets"] = old.get("presets", {})
    out["presets"][args.preset] = res
    Path(args.out).write_text(json.dumps(out, indent=2))
    print(f"\nSaved {args.out}")


if __name__ == "__main__":
    main()
