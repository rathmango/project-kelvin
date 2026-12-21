#!/usr/bin/env python3
"""
Round D17 Step-1 Prototype P17-B3 (64-Digit Quad-Double Diagnostic; NOT an Interval Certificate).

Implements the exact architecture converged on by Round D17 + 0-budget audits P17-A, P17-B1, P17-B2:
  1. POLE-FREE FORWARD POLYNOMIAL PARITY-EXACT BULK MAP (ZERO bulk-to-bulk POU overlaps, ZERO rational poles,
     exact even/odd v-parity identically, det(DM) >= 0.039 everywhere, O(1) bulk coefficients max|c| <= 2.25):
       u(xi, eta) = (a0 + a1*xi) + eta^2 * ((b0 - a0) + (b1 - a1)*xi),
       v(xi, eta) = eta * (c0 + c1*xi + c2*(1 - xi^2)),
     inverted in exact 64-digit Taylor2D(4) via 3-stage quadratic-order Newton lift in `d16_ring_qd_core.c`.
  2. ENRICHED 3-RING LOG-POLAR C^{4,1} POU (fitting strictly inside n <= 4000 total linear DOFs, eliminating
     the 1e-12 inner-ring floor while avoiding Astra High's 1e8 bulk-overlap Leibniz blowup).
  3. CLEAN HIGH-nu MODE FREEZING (freezing the top 6 or 8 collinear high-nu corner modes nu >= 6.58 or 5.58
     at converged deg=40 values, where P17-B1 proved cap+ramp sensitivity <= 1e-17..1e-18 at r_core <= 2e-4,
     eliminating Rjj collinearity WITHOUT fake gauge rows AND WITHOUT trust-region stall).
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
import d14_p2_p3_inverse_sizing_and_trace_norms as P  # noqa: E402
import d16_p2_logpolar_ring_prototype as R  # noqa: E402

ROOT = SCRIPT_DIR.parents[1]
OUT_JSON = ROOT / "experiments" / "results" / "D17_pB3_fwd_bulk_ring_prototype.json"
R0, GAMMA = P.R0, P.GAMMA
ROW_W = P.ROW_W

# Exact high-nu freeze sets (indices in 26-element deg_40 jet vector):
#   0..5:   ak, bk, si, om24, om16, dp (physical scalars — ALWAYS free)
#   6..11:  24k nu <= 4.933; 16..19: 16i nu <= 4.289; 24..25: 6d nu <= 4.933
#   12, 20: 24k/16i 4*nu2 - 1 = 5.577
#   13, 14, 15, 21, 22, 23: 24k/16i 4*nu2 = 6.577 and 4*nu2 + 1 = 7.577
FREEZE_SETS = {
    "none": set(),
    "top6": {13, 14, 15, 21, 22, 23},           # 20 active modes (nu <= 5.58)
    "top8": {12, 13, 14, 15, 20, 21, 22, 23},   # 18 active modes (nu <= 4.93)
    "top12": {10, 11, 12, 13, 14, 15, 19, 20, 21, 22, 23, 25},  # 14 active modes (nu <= 3.29)
}


class RectBulkFaceRingSpec(R.FaceRingSpec):
    """Pure degree-1 affine bounding-rectangle bulk map (ZERO poles, ZERO degree doubling, max|c| = O(1))."""

    def __init__(self, face_id: int, n_rings: int, r_core: float, r_out: float,
                 p_bulk: int, pr_list: list[int], pth_off_list: list[int], pth_mir_list: list[int],
                 delta_frac: float = 0.25, r_pow: int = 8):
        super().__init__(face_id, n_rings, r_core, r_out, p_bulk, pr_list, pth_off_list, pth_mir_list,
                         delta_frac=delta_frac, r_pow=r_pow)
        self.b_cum = 0.0
        self.b_cur = 0.0
        self.b_v1 = 0.0
        self.b_v2 = 0.0
        if face_id == 0:
            self.u_mid, self.u_rad, self.v_rad, self.b_v0 = -0.056, 0.390, 0.415, 0.415
        else:
            self.u_mid, self.u_rad, self.v_rad, self.b_v0 = 0.354, 0.356, 0.335, 0.335


class FwdBulkFaceRingSpec(R.FaceRingSpec):
    """Pole-free forward parity-exact polynomial bulk map (v_rad = -1.0 sentinel in d16_ring_qd_core.c)."""

    def __init__(self, face_id: int, n_rings: int, r_core: float, r_out: float,
                 p_bulk: int, pr_list: list[int], pth_off_list: list[int], pth_mir_list: list[int],
                 delta_frac: float = 0.25, r_pow: int = 8):
        super().__init__(face_id, n_rings, r_core, r_out, p_bulk, pr_list, pth_off_list, pth_mir_list,
                         delta_frac=delta_frac, r_pow=r_pow)
        # Sentinel v_rad = -1.0 activates eval_fwd_parity_inv_t2d in d16_ring_qd_core.c!
        self.v_rad = -1.0
        if face_id == 0:
            # F1+: u_bot = -0.052 + 0.392*xi, u_top = 0.052 + 0.240*xi, v_top = 0.370 - 0.060*xi + 0.012*(1-xi^2)
            self.u_mid, self.u_rad = -0.052, 0.392
            self.b_cum, self.b_cur = 0.052, 0.240
            self.b_v0, self.b_v1, self.b_v2 = 0.370, -0.060, 0.012
        else:
            # F2+: u_bot = 0.356 + 0.356*xi, u_top = 0.228 + 0.228*xi, v_top = 0.260 + 0.088*xi + 0.018*(1-xi^2)
            self.u_mid, self.u_rad = 0.356, 0.356
            self.b_cum, self.b_cur = 0.228, 0.228
            self.b_v0, self.b_v1, self.b_v2 = 0.260, 0.088, 0.018


def selftest_fwd_bulk_t2d4():
    """Exact 64-digit Taylor2D(4) finite-difference verification of the new forward polynomial bulk map!"""
    ans0, jet0, _, _, _ = P.load(40)
    ans0.prepare_jet(jet0, recompute_mask=7)
    st0 = S._state_of(ans0)
    ring_lib = R.load_ring_lib()
    spec1 = FwdBulkFaceRingSpec(0, 3, 2e-4, 0.05, 14, [6, 6, 6], [8, 8, 8], [6, 6, 6])
    spec2 = FwdBulkFaceRingSpec(1, 3, 2e-4, 0.05, 14, [6, 6, 6], [8, 8, 8], [6, 6, 6])

    rng = np.random.default_rng(2026)
    max_err_40 = 0.0
    max_parity_err = 0.0
    eps = mp.mpf("1e-22")

    # Test points: interior bulk + mirror line v = 0 on BOTH F1+ and F2+!
    test_pts = [
        (0, [(mp.mpf("0.04"), mp.mpf("0.18")), (mp.mpf("-0.12"), mp.mpf("0.22")), (mp.mpf("0.05"), mp.mpf("0.0"))]),
        (1, [(mp.mpf("0.28"), mp.mpf("0.12")), (mp.mpf("0.15"), mp.mpf("0.08")), (mp.mpf("0.32"), mp.mpf("0.0"))]),
    ]
    # 15 Taylor2D(4) slots: (0,0), (1,0), (0,1), (2,0), (1,1), (0,2), (3,0), (2,1), (1,2), (0,3), (4,0), (3,1), (2,2), (1,3), (0,4)
    # Check d/du of slot s -> (p+1)*slot(p+1,q), d/dv of slot s -> (q+1)*slot(p,q+1) across ALL orders 0..3 -> 1..4!
    slots = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2),
             (3, 0), (2, 1), (1, 2), (0, 3), (4, 0), (3, 1), (2, 2), (1, 3), (0, 4)]
    s_idx = {pq: i for i, pq in enumerate(slots)}

    for face_id, pts in test_pts:
        spec = spec1 if face_id == 0 else spec2
        cinfo = st0["f1_c"] if face_id == 0 else st0["f2_c"]
        # Random O(1) bulk coefficients (rings zero so we isolate bulk map + chi_bulk!)
        c_qd4 = np.zeros((spec.n_total, 4), dtype=np.float64)
        for m in range(spec.n_bulk):
            c_qd4[m] = S.mp_to_qd4(mp.mpf(float(rng.uniform(-1.0, 1.0))) / mp.mpf(1 + m))

        for u0, v0 in pts:
            u_list = [u0, u0 + eps, u0 - eps, u0, u0]
            v_list = [v0, v0, v0, v0 + eps, v0 - eps]
            vals = spec.eval_batch(ring_lib, cinfo, 4, S.mp_list_to_qd4_arr(u_list),
                                   S.mp_list_to_qd4_arr(v_list), c_qd4, n_threads=1)
            # Check exact central FD for EVERY partial derivative from order 0..3 -> order 1..4!
            for p_o, q_o in slots:
                if p_o + q_o >= 4:
                    continue
                i0 = s_idx[(p_o, q_o)]
                # d/du -> (p_o + 1) * slot(p_o + 1, q_o)
                iu = s_idx[(p_o + 1, q_o)]
                ana_u = mp.mpf(p_o + 1) * S.qd4_to_mp(vals[0, iu])
                fd_u = (S.qd4_to_mp(vals[1, i0]) - S.qd4_to_mp(vals[2, i0])) / (2 * eps)
                err_u = float(abs(ana_u - fd_u) / max(abs(ana_u), mp.mpf(1)))
                max_err_40 = max(max_err_40, err_u)

                # d/dv -> (q_o + 1) * slot(p_o, q_o + 1)
                iv = s_idx[(p_o, q_o + 1)]
                ana_v = mp.mpf(q_o + 1) * S.qd4_to_mp(vals[0, iv])
                fd_v = (S.qd4_to_mp(vals[3, i0]) - S.qd4_to_mp(vals[4, i0])) / (2 * eps)
                err_v = float(abs(ana_v - fd_v) / max(abs(ana_v), mp.mpf(1)))
                max_err_40 = max(max_err_40, err_v)

            # Check EXACT mirror parity on v = 0!
            if v0 == 0:
                for p_o, q_o in slots:
                    # F1 (face_id==0) is EVEN in v -> odd q_o must vanish identically!
                    # F2 (face_id==1) is ODD in v -> even q_o must vanish identically!
                    if (face_id == 0 and (q_o % 2 == 1)) or (face_id == 1 and (q_o % 2 == 0)):
                        val_par = abs(float(S.qd4_to_mp(vals[0, s_idx[(p_o, q_o)]])))
                        max_parity_err = max(max_parity_err, val_par)

    print(f"[SELFTEST PASS] Pole-free forward polynomial bulk map Taylor2D(4): "
          f"max 64-digit FD rel err = {max_err_40:.3e} (req < 1e-18), "
          f"exact v=0 mirror parity err = {max_parity_err:.3e}", flush=True)
    assert max_err_40 < 1e-18, f"Taylor2D(4) FD error too large: {max_err_40}"
    assert max_parity_err < 1e-55, f"Mirror parity broken at v=0: {max_parity_err}"


def solve_fwd_bulk_ring(n_rings: int, r_core: float, r_out: float, p_bulk: int,
                        pr_list: list[int], pth_off_list: list[int], pth_mir_list: list[int],
                        n_xi_sub: int, n_th_col: int, n_bulk_col: int, n_ep_col: int,
                        n_iters: int, freeze_mode: str = "top6", r_pow: int = 8,
                        bulk_map: str = "fwd", init_jet_ckpt: str | None = None,
                        ckpt_path: str | None = None, resume_ckpt: str | None = None) -> dict:
    t_start = time.time()
    ans0, jet0, c1f0, c2f0, _ = P.load(40)
    ans0.prepare_jet(jet0, recompute_mask=7)
    st0 = S._state_of(ans0)
    c1_0, c2_0 = ans0.reconstruct_poly_coeffs(st0, c1f0, c2f0)

    ring_lib = R.load_ring_lib()
    SpecCls = RectBulkFaceRingSpec if bulk_map == "rect" else FwdBulkFaceRingSpec
    spec1 = SpecCls(0, n_rings, r_core, r_out, p_bulk, pr_list, pth_off_list, pth_mir_list, r_pow=r_pow)
    spec2 = SpecCls(1, n_rings, r_core, r_out, p_bulk, pr_list, pth_off_list, pth_mir_list, r_pow=r_pow)

    frozen_set = FREEZE_SETS[freeze_mode]
    active_jet_idx = [j for j in range(26) if j not in frozen_set]
    n_ja = len(active_jet_idx)

    print(f"\n=== P17-B3 POLE-FREE ({bulk_map.upper()}) BULK + ENRICHED LOG-POLAR RING SURROGATE ===", flush=True)
    print(f"  n_rings={n_rings}, r_core={r_core:.1e}, r_out={r_out:.3f}, p_bulk={p_bulk}, freeze={freeze_mode} ({n_ja}/26 active jets)", flush=True)
    print(f"  radii: {[f'{r:.3e}' for r in spec1.radii]} (n_sub={len(spec1.knots_xi)-1})", flush=True)
    print(f"  F1 modes: bulk={spec1.n_bulk}, rings={spec1.n_ring_modes}, total={spec1.n_total}", flush=True)
    print(f"  F2 modes: bulk={spec2.n_bulk}, rings={spec2.n_ring_modes}, total={spec2.n_total} "
          f"(grand total linear={spec1.n_total + spec2.n_total}, +{n_ja} active jets)", flush=True)

    ans = R.A15RingQDSurrogate(ans0.lib, ring_lib, ans0.hom_bases, spec1, spec2, nu_max=7.65, k_herm=7, n_threads=16)
    R.selftest_ring_t2d(ans, jet0)

    ((u1_int, v1_int, w1_int), (u2_int, v2_int, w2_int)), ov_specs = R.build_collocation_grids(
        ans0, c1_0, c2_0, jet0, spec1, spec2, n_xi_sub, n_th_col, n_bulk_col, n_ov_xi=max(pr_list) + 3)

    t_edg, w_edg, D_gl, e_panels = R.build_composite_edge_grid(
        spec1.knots_r, 0.415, n_ep_col, two_sided=True, n_bulk_pan=max(n_ep_col, p_bulk + 14))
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

    # Scale-invariant row weights matching Y^(4) + exact Y2-matched overlap-matching rows (identical to P16-2)!
    n1, n2 = len(u1_int), len(u2_int)
    n_ov = len(ov_specs[0]["w"]) + len(ov_specs[1]["w"])
    m_base = n1 + n2 + 7 * m + 1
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
    row_scale_c = np.ascontiguousarray(row_scale, dtype=np.float64)

    n_c = ans.n1_free + ans.n2_free
    n_j = ans.n_jet

    if resume_ckpt and Path(resume_ckpt).exists():
        ck = np.load(resume_ckpt)
        jet, c1_lin, c2_lin = ck["jet"].copy(), ck["c1_lin"].copy(), ck["c2_lin"].copy()
        print(f"  [resume] loaded {resume_ckpt} (max|c1|={float(np.max(np.abs(c1_lin[:,0]))):.2e}, "
              f"max|c2|={float(np.max(np.abs(c2_lin[:,0]))):.2e})", flush=True)
    else:
        jet = np.load(init_jet_ckpt)["jet"].copy() if (init_jet_ckpt and Path(init_jet_ckpt).exists()) else jet0.copy()
        c1_lin, c2_lin = R.l2_warmstart_from_deg40(ans, ans0, c1_0, c2_0, jet, u1_int, v1_int, u2_int, v2_int)

    def eval_full_res_and_jac(jet_v, c1_v, c2_v, need_jac: bool = True, jet_fd: bool = False):
        r_base, J_base = ans.eval_res_and_jac_qd(jet_v, c1_v, c2_v, u1_int, v1_int, u2_int, v2_int,
                                                 t_edg, w_edg, D_gl, gv, need_jac=need_jac, jet_fd=jet_fd, pre_qd4=pre)
        st_cur = S._state_of(ans)
        r_ov, Jc_ov = R.eval_overlap_rows_qd(ans, ans.ctx, st_cur, c1_v, c2_v, ov_specs, need_cjac=need_jac)
        r_full = r_base + r_ov
        if not need_jac:
            return r_full, None
        J_ov = np.zeros((n_j + n_c, n_ov, 4), dtype=np.float64)
        J_ov[n_j:] = Jc_ov
        if jet_fd:
            eps_j = mp.mpf("1e-24")
            inv_eps = mp.mpf(1) / eps_j
            def mask_for_j(k: int) -> int:
                if k < 5: return 0
                if k == 5: return 3
                if k < 6 + ans.n_h24: return 1
                if k < 6 + ans.n_h24 + ans.n_h16: return 2
                return 4
            r_so_base, _ = R.eval_overlap_rows_qd(ans, ans.ctx, st_cur, c1_v, c2_v, ov_specs,
                                                  need_cjac=False, outer_only_sother=True)
            w_ctx = ans._make_ctx()
            try:
                # Only differentiate ACTIVE jet modes in J_ov!
                for j in active_jet_idx:
                    ans.lib.a15_ctx_clone_series(w_ctx, ans.ctx)
                    jp = jet_v.copy()
                    jp[j] = S.mp_to_qd4(S.qd4_to_mp(jet_v[j]) + eps_j)
                    st_p = ans._prepare_jet_on_ctx(w_ctx, jp, recompute_mask=mask_for_j(j), n_threads=1)
                    if j < 5:
                        r_ov_p, _ = R.eval_overlap_rows_qd(ans, w_ctx, st_p, c1_v, c2_v, ov_specs, need_cjac=False)
                        for i in range(n_ov):
                            J_ov[j, i] = S.mp_to_qd4((r_ov_p[i] - r_ov[i]) * inv_eps)
                    else:
                        r_so_p, _ = R.eval_overlap_rows_qd(ans, w_ctx, st_p, c1_v, c2_v, ov_specs,
                                                           need_cjac=False, outer_only_sother=True)
                        for i in range(n_ov):
                            d = r_so_p[i] - r_so_base[i]
                            if d != 0:
                                J_ov[j, i] = S.mp_to_qd4(d * inv_eps)
            finally:
                ans.lib.a15_ctx_destroy(w_ctx)
        J_full = np.ascontiguousarray(np.concatenate([J_base, J_ov], axis=1))
        return r_full, J_full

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

    # Step 0: Calibrate exact 48x48 volume offset BEFORE linear polish so uncalibrated V_Z12 never distorts F1!
    cond_Jc_eq = None
    if not (resume_ckpt and Path(resume_ckpt).exists()):
        ans.prepare_jet(jet, recompute_mask=7)
        st_c0 = S._state_of(ans)
        cp_c0 = ans.reconstruct_poly_coeffs(st_c0, c1_lin, c2_lin)
        ak_c0, bk_c0, si_c0 = S.qd4_to_mp(jet[0]), S.qd4_to_mp(jet[1]), S.qd4_to_mp(jet[2])
        tau_v0, w_v0 = S.leggauss_mp(48)
        U1v0, V1v0, J1v0, *_ = ans.build_domain_points_mp(ans.ctx, cp_c0[0], cp_c0[1], ak_c0, bk_c0, si_c0, tau_v0, cluster=True, n_threads=16)
        h1v0 = ans.eval_h_t2d(ans.ctx, 0, cp_c0[0], S.mp_list_to_qd4_arr(U1v0), S.mp_list_to_qd4_arr(V1v0), K=1, n_threads=16)
        vol_48_0 = mp.mpf(8) * sum(w_v0[k // 48] * w_v0[k % 48] * J1v0[k] *
                                   (S.qd4_to_mp(h1v0[k, 0]) - U1v0[k] * S.qd4_to_mp(h1v0[k, 1]) - V1v0[k] * S.qd4_to_mp(h1v0[k, 2]))
                                   for k in range(len(U1v0)))
        r_tmp0, _ = eval_full_res_and_jac(jet, c1_lin, c2_lin, need_jac=False)
        vol_disc0 = r_tmp0[m_base - 1] / mp.mpf(ROW_W["vol"]) + ans.vol_target
        ans.vol_target = mp.mpf(1) + (vol_disc0 - vol_48_0)
        print(f"  [vol cal pre-polish] vol_48-1={float(vol_48_0 - 1):.3e}, disc_offset={float(vol_disc0 - vol_48_0):.3e}", flush=True)

        for lin_it in (1, 2):
            t_lp = time.time()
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
                print(f"  [cond diagnostic] pole-free {bulk_map}-bulk + 3-ring column-equilibrated J_c cond={cond_Jc_eq:.3e} "
                      f"(sv_max={sv[0]:.3e}, sv_min={sv[-1]:.3e}, rows={m_rows}, cols={n_c})", flush=True)
            dc_q = np.empty((n_c, 4), dtype=np.float64)
            improved = False
            for lam_lin in (0.0, 1e-16, 1e-12):
                ans.lib.a15_qd_qr_ls(m_rows, n_c, S.dp_ptr(Jc), S.dp_ptr(b_q), S.dp_ptr(dc_q), lam_lin, 16)
                c1_t = S.mp_list_to_qd4_arr([S.qd4_to_mp(c1_lin[i]) + S.qd4_to_mp(dc_q[i]) for i in range(ans.n1_free)])
                c2_t = S.mp_list_to_qd4_arr([S.qd4_to_mp(c2_lin[i]) + S.qd4_to_mp(dc_q[ans.n1_free + i]) for i in range(ans.n2_free)])
                r_new, _ = eval_full_res_and_jac(jet, c1_t, c2_t, need_jac=False)
                wn_t = weighted_norm(r_new)
                if wn_t < wn0:
                    c1_lin, c2_lin = c1_t, c2_t
                    wi1, we1, wov1 = weighted_parts(r_new)
                    print(f"  [linear polish {lin_it} lam={lam_lin:.0e}, {time.time()-t_lp:.1f}s] res {wn0:.3e} -> {wn_t:.3e} "
                          f"(int={wi1:.2e}, edg={we1:.2e}, ov={wov1:.2e}, "
                          f"max|c1_b|={float(np.max(np.abs(c1_lin[:spec1.n_bulk,0]))):.2e}, "
                          f"max|c2_b|={float(np.max(np.abs(c2_lin[:spec2.n_bulk,0]))):.2e})", flush=True)
                    improved = True
                    break
            if ckpt_path:
                np.savez(ckpt_path, jet=jet, c1_lin=c1_lin, c2_lin=c2_lin)
            if (not improved) or (n_iters > 0):
                break

    # Full joint Variable-Projection Gauss-Newton ONLY on active_jet_idx (clean high-nu freeze!)
    hist = []
    for it in range(1, n_iters + 1):
        t_it = time.time()
        # Exact 48x48 volume calibration on every iteration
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
        print(f"    [vol cal it={it}] vol_48-1={float(vol_48 - 1):.3e}, disc_offset={float(vol_disc - vol_48):.3e}", flush=True)

        r_vec, J_col = eval_full_res_and_jac(jet, c1_lin, c2_lin, need_jac=True, jet_fd=True)
        wn_cur = weighted_norm(r_vec)
        b_q, J_w = apply_row_weights(r_vec, J_col)

        # Slice ONLY active_jet_idx columns for QR reduction!
        J_act = np.ascontiguousarray(J_w[active_jet_idx])
        A_red = np.ascontiguousarray(np.concatenate([J_w[n_j:], J_act], axis=0))
        Rjj = np.empty((n_ja, n_ja, 4), dtype=np.float64)
        yj = np.empty((n_ja, 4), dtype=np.float64)
        G = np.empty((n_c, 4), dtype=np.float64)
        H = np.empty((n_c, n_ja, 4), dtype=np.float64)
        res2 = np.empty(4, dtype=np.float64)
        t_qr = time.time()
        ans.lib.a15_qd_qr_reduce(m_rows, n_c, n_ja, S.dp_ptr(A_red), S.dp_ptr(b_q),
                                 S.dp_ptr(Rjj), S.dp_ptr(yj), S.dp_ptr(G), S.dp_ptr(H), S.dp_ptr(res2), 16)
        qr_sec = time.time() - t_qr

        Rjj_mp = [[S.qd4_to_mp(Rjj[i, j]) for j in range(n_ja)] for i in range(n_ja)]
        yj_mp = [S.qd4_to_mp(yj[i]) for i in range(n_ja)]
        G_mp = [S.qd4_to_mp(G[i]) for i in range(n_c)]
        H_mp = [[S.qd4_to_mp(H[i, j]) for j in range(n_ja)] for i in range(n_c)]
        pred_floor = float(mp.sqrt(max(S.qd4_to_mp(res2), mp.mpf(0))))

        # Exact 64-digit SVD of active n_ja x n_ja reduced jet matrix!
        Rjj_mat = mp.matrix(n_ja, n_ja)
        for i in range(n_ja):
            for j in range(n_ja):
                Rjj_mat[i, j] = Rjj_mp[i][j]
        U_sv, S_sv, V_sv = mp.svd_r(Rjj_mat)
        ut_y = [sum(U_sv[i, k] * yj_mp[i] for i in range(n_ja)) for k in range(n_ja)]
        raw_step = [ut_y[k] / S_sv[k] if S_sv[k] > mp.mpf("1e-55") else mp.mpf(0) for k in range(n_ja)]

        if it == 1:
            print(f"    [Rjj {n_ja}-mode active SVD spectrum (k: sv | |u^T y| | |step|)]:", flush=True)
            for k0 in range(0, n_ja, 4):
                seg = "  ".join(f"{k:2d}:{float(S_sv[k]):.1e}|{float(abs(ut_y[k])):.1e}|{float(abs(raw_step[k])):.1e}"
                                for k in range(k0, min(k0 + 4, n_ja)))
                print("      " + seg, flush=True)

        # Try full exact Newton step FIRST (sv_cut=0!), then gentle fallbacks if any active mode still has small sv!
        best = None
        for tag, sv_cut in [("full_GN", 0.0), ("sv_1e-8", 1e-8), ("sv_1e-7", 1e-7), ("sv_1e-6", 1e-6), ("pure_c", 1e30)]:
            st_k = [raw_step[k] if float(S_sv[k]) >= sv_cut else mp.mpf(0) for k in range(n_ja)]
            dj_act = [sum(V_sv[k, j] * st_k[k] for k in range(n_ja)) for j in range(n_ja)]
            dj_max = max(float(abs(x)) for x in dj_act) if dj_act else 0.0
            if dj_max > 0.05:
                continue
            dc_l = [G_mp[i] - sum(H_mp[i][j] * dj_act[j] for j in range(n_ja)) for i in range(n_c)]
            jet_t = jet.copy()
            for a_pos, j_idx in enumerate(active_jet_idx):
                jet_t[j_idx] = S.mp_to_qd4(S.qd4_to_mp(jet[j_idx]) + dj_act[a_pos])
            c1_t = S.mp_list_to_qd4_arr([S.qd4_to_mp(c1_lin[i]) + dc_l[i] for i in range(ans.n1_free)])
            c2_t = S.mp_list_to_qd4_arr([S.qd4_to_mp(c2_lin[i]) + dc_l[ans.n1_free + i] for i in range(ans.n2_free)])
            r_try, _ = eval_full_res_and_jac(jet_t, c1_t, c2_t, need_jac=False)
            wn_try = weighted_norm(r_try)
            wi_t, we_t, wov_t = weighted_parts(r_try)
            dc_nrm = float(mp.sqrt(sum(x * x for x in dc_l)))
            print(f"      trial {tag:8s}: |dj|_max={dj_max:.2e} |dc|={dc_nrm:.2e} | res={wn_try:.3e} "
                  f"(int={wi_t:.2e}, edg={we_t:.2e}, ov={wov_t:.2e})", flush=True)
            if best is None or wn_try < best[0]:
                best = (wn_try, tag, dj_max, dc_nrm, jet_t, c1_t, c2_t, wi_t, we_t, wov_t)
            if tag == "full_GN" and wn_try <= max(1.05 * pred_floor, 0.25 * wn_cur):
                break

        accepted = best is not None and best[0] < wn_cur
        if accepted:
            wn_new, tag, dj_max, dc_nrm, jet, c1_lin, c2_lin, wi_n, we_n, wov_n = best
            if ckpt_path:
                np.savez(ckpt_path, jet=jet, c1_lin=c1_lin, c2_lin=c2_lin)
            print(f"  [iter {it} {tag} ({time.time()-t_it:.1f}s, QR={qr_sec:.1f}s)] res {wn_cur:.3e} -> {wn_new:.3e} "
                  f"(QR floor={pred_floor:.2e}, |dj|={dj_max:.2e}, |dc|={dc_nrm:.2e}, "
                  f"max|c1_b|={float(np.max(np.abs(c1_lin[:spec1.n_bulk,0]))):.2e}, "
                  f"max|c2_b|={float(np.max(np.abs(c2_lin[:spec2.n_bulk,0]))):.2e})", flush=True)
            hist.append({"iter": it, "tag": tag, "res_before": wn_cur, "res_after": wn_new,
                         "qr_floor": pred_floor, "dj_max": dj_max, "dc_norm": dc_nrm,
                         "int": wi_n, "edg": we_n, "ov": wov_n})
            if dj_max < 1e-16 and dc_nrm < 1e-15:
                print(f"  [CONVERGED quadratically at iter {it}!]", flush=True)
                break
        else:
            print(f"  [iter {it}] no further decrease (cur={wn_cur:.3e}, QR floor={pred_floor:.2e}); stopping.", flush=True)
            break

    # Complete independent high-accuracy composite-panel quadrature audit!
    n_bq = max(52, p_bulk + 12)
    print(f"\n  [independent composite-panel quadrature audit (n_xi=16, n_th=24, n_bulk={n_bq}, n_ep=18)]...", flush=True)
    aud = R.audit_ring_surrogate(ans, ans0, c1_0, c2_0, jet0, jet, c1_lin, c2_lin,
                                 n_xi_q=16, n_th_q=24, n_bulk_q=n_bq, n_ep_q=18)
    print(f"  [AUDIT COMPLETE ({time.time()-t_start:.1f}s total)]", flush=True)
    print(f"    V_Z12_err = {aud['V_Z12_err']:.3e} | cap_Y4 = {aud['cap_total_Y4']:.3e} | max_pde_Linf = {aud['max_pde_Linf']:.3e} | max_edge_Linf = {aud['max_edge_Linf']:.3e}", flush=True)
    print(f"    F1 bulk   = {aud['interior']['F1']['bulk_Y4']:.3e} | F2 bulk = {aud['interior']['F2']['bulk_Y4']:.3e}", flush=True)
    print(f"    F1 rings  = {aud['interior']['F1']['rings_Y4']:.3e} (subs: {[f'{x:.2e}' for x in aud['interior']['F1']['per_subinterval_Y4']]})", flush=True)
    print(f"    F2 rings  = {aud['interior']['F2']['rings_Y4']:.3e} (subs: {[f'{x:.2e}' for x in aud['interior']['F2']['per_subinterval_Y4']]})", flush=True)
    print(f"    Edges Y4  = lo {aud['edges_total_Y4_lo']:.3e} / hi {aud['edges_total_Y4_hi']:.3e} | per-edge Y4_hi: " +
          ", ".join(f"{k}={v['Y4_hi']:.2e}" for k, v in aud["edges"].items()), flush=True)
    print(f"    TOTAL Y0_3 = lo {aud['Y0_3_lo']:.3e} / hi {aud['Y0_3_hi']:.3e}", flush=True)
    print(f"    TOTAL Y0_4 = lo {aud['Y0_4_lo']:.3e} / hi {aud['Y0_4_hi']:.3e}", flush=True)
    return {
        "config": {
            "n_rings": n_rings, "r_core": r_core, "r_out": r_out, "p_bulk": p_bulk,
            "pr_list": pr_list, "pth_off_list": pth_off_list, "pth_mir_list": pth_mir_list,
            "freeze_mode": freeze_mode, "n_active_jets": n_ja,
            "n_linear_dofs": spec1.n_total + spec2.n_total,
            "cond_Jc_eq": cond_Jc_eq or 0.0,
        },
        "history": hist,
        "audit": aud,
        "elapsed_s": time.time() - t_start,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--preset", choices=["screen", "rect40_screen", "rect48_r065", "full3_top6", "full3_top8"], default="screen")
    ap.add_argument("--n-iters", type=int, default=None)
    ap.add_argument("--resume", type=str, default=None)
    ap.add_argument("--init-jet-from", type=str, default=None)
    args = ap.parse_args()

    if args.selftest:
        selftest_fwd_bulk_t2d4()
        return

    selftest_fwd_bulk_t2d4()
    if args.preset == "rect48_r065":
        # High-order pole-free RECT bulk (p_bulk=48) + enriched 3 rings on [2e-4, 0.065] (~3,785 linear DOFs < 4000)!
        res = solve_fwd_bulk_ring(
            n_rings=3, r_core=2e-4, r_out=0.065, p_bulk=48,
            pr_list=[13, 14, 15], pth_off_list=[17, 21, 25], pth_mir_list=[11, 13, 16],
            n_xi_sub=9, n_th_col=4, n_bulk_col=60, n_ep_col=10,
            n_iters=(1 if args.n_iters is None else args.n_iters),
            freeze_mode="top6", bulk_map="rect", init_jet_ckpt=args.init_jet_from,
            ckpt_path="scratch/d17_pB3_rect48_r065_ckpt.npz", resume_ckpt=args.resume,
        )
    elif args.preset == "rect40_screen":
        # Pure degree-1 pole-free RECT bulk (p_bulk=40) + 3 rings on [2e-4, 0.05] (~3,143 linear DOFs < 4000)!
        res = solve_fwd_bulk_ring(
            n_rings=3, r_core=2e-4, r_out=0.05, p_bulk=40,
            pr_list=[12, 13, 14], pth_off_list=[16, 19, 22], pth_mir_list=[10, 12, 14],
            n_xi_sub=9, n_th_col=4, n_bulk_col=54, n_ep_col=9,
            n_iters=(0 if args.n_iters is None else args.n_iters),
            freeze_mode="top6", bulk_map="rect", init_jet_ckpt=args.init_jet_from,
            ckpt_path="scratch/d17_pB3_rect40_screen_ckpt.npz", resume_ckpt=args.resume,
        )
    elif args.preset == "screen":
        # Fast ~4-6 min pole-free fwd-bulk + 3-ring screen (~2,850 linear DOFs, 20 active jets, top 6 frozen)
        res = solve_fwd_bulk_ring(
            n_rings=3, r_core=2e-4, r_out=0.05, p_bulk=34,
            pr_list=[12, 13, 14], pth_off_list=[16, 19, 22], pth_mir_list=[10, 12, 14],
            n_xi_sub=9, n_th_col=4, n_bulk_col=50, n_ep_col=9,
            n_iters=(1 if args.n_iters is None else args.n_iters),
            freeze_mode="top6", ckpt_path="scratch/d17_pB3_screen_ckpt.npz", resume_ckpt=args.resume,
        )
    elif args.preset == "full3_top6":
        # Full 64-digit nonlinear solve (~3,600 linear DOFs < 4000, 20 active jets, top 6 frozen)
        res = solve_fwd_bulk_ring(
            n_rings=3, r_core=2e-4, r_out=0.05, p_bulk=36,
            pr_list=[14, 15, 15], pth_off_list=[18, 22, 26], pth_mir_list=[12, 14, 16],
            n_xi_sub=10, n_th_col=4, n_bulk_col=54, n_ep_col=10,
            n_iters=(4 if args.n_iters is None else args.n_iters),
            freeze_mode="top6", ckpt_path="scratch/d17_pB3_full3_top6_ckpt.npz", resume_ckpt=args.resume,
        )
    else:
        res = solve_fwd_bulk_ring(
            n_rings=3, r_core=2e-4, r_out=0.05, p_bulk=36,
            pr_list=[14, 15, 15], pth_off_list=[18, 22, 26], pth_mir_list=[12, 14, 16],
            n_xi_sub=10, n_th_col=4, n_bulk_col=54, n_ep_col=10,
            n_iters=(4 if args.n_iters is None else args.n_iters),
            freeze_mode="top8", ckpt_path="scratch/d17_pB3_full3_top8_ckpt.npz", resume_ckpt=args.resume,
        )

    existing = json.loads(OUT_JSON.read_text()) if OUT_JSON.exists() else {"presets": {}}
    existing["evidence_note"] = "Round D17 P17-B3 64-digit quad-double diagnostic; NOT an interval certificate."
    existing["presets"][args.preset] = res
    OUT_JSON.write_text(json.dumps(existing, indent=2))
    print(f"\nSaved {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
